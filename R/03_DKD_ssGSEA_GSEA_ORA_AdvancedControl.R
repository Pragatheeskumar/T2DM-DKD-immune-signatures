#!/usr/bin/env Rscript
# =============================================================================
# 03_DKD_ssGSEA_GSEA_ORA.R
# T2DM-DKD workflow | Stage 3 (ssGSEA), Stage 4 (GSVA), Stage 5 (ORA + GSEA) for the DKD arm (GSE142025)
# Contrast  : Advanced DKD vs control only (PRIMARY); early-DKD samples are excluded by design.
#             Sample-title suffix meaning remains undocumented and is treated only as a limitation / diagnostic sensitivity.
#
# Reads ONLY outputs of 00_02_DKD_Metadata_QC_DEG.R (no raw data needed):
#   00_metadata/metadata_DKD_analysis_samples.csv
#   02_DEG/expression_matrices/DKD_VST_blind_matrix.csv  (or ..._design_aware_matrix.csv)
#   02_DEG/tables/DKD_<contrast>_full.csv
#   02_DEG/ranked_lists/DKD_<contrast>_ranked_all_genes_Wald_stat.csv
#
# Analyses
#   ssGSEA : sample-level pathway scores (GSVA package) per collection, scored ONCE on all analysed
#            samples, then compared between the two groups of each contrast with limma
#            (score ~ group; sensitivity: ~ suffix + group, only where the suffix is estimable);
#            BH within each collection
#   GSVA   : GSVA algorithm on the same VST matrix and gene sets as ssGSEA; Gaussian kernel; limma per contrast
#   GSEA   : fgsea MULTILEVEL on the full ranked list (signed DESeq2 Wald statistic, all tested genes)
#   ORA    : hypergeometric over-representation of Up / Down / All DEGs; background = all tested genes
# Gene-set collections : MSigDB Hallmark, Reactome, KEGG, GO:BP (msigdbr, or local GMT files)
#                        + an explicitly defined, a-priori immune/inflammatory panel (defined below,
#                        BEFORE any result is examined; edit only before running)
# Significance : BH-adjusted p < 0.05 within each collection (family); a more conservative FDR pooled
#                across collections is reported alongside. Nominal p-values are never used to call
#                significance. If nothing is FDR-significant, tables are kept and the figure is skipped.
# Direction    : positive = higher in the numerator group of the contrast (e.g. Advanced DKD in
#                "Advanced DKD vs control").

# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
.args       <- commandArgs(trailingOnly = TRUE)
OUT_ROOT    <- if (length(.args) >= 1) .args[1] else "DKD_AdvancedControl_Results_Run01"
GENESET_DIR <- if (length(.args) >= 2) .args[2] else NULL

req_cran <- c("ggplot2", "patchwork", "pheatmap", "matrixStats", "scales", "viridisLite")
req_bioc <- c("GSVA", "fgsea", "limma", "BiocParallel")
if (is.null(GENESET_DIR)) req_cran <- c(req_cran, "msigdbr")
all_req <- c(req_cran, req_bioc)
miss <- all_req[!vapply(all_req, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  stop("Missing packages: ", paste(miss, collapse = ", "), "\nInstall with:\n",
       if (length(intersect(miss, req_cran)))
         sprintf("  install.packages(c(%s))\n", paste(sprintf('"%s"', intersect(miss, req_cran)), collapse = ", ")),
       if (length(intersect(miss, req_bioc)))
         sprintf("  BiocManager::install(c(%s))\n", paste(sprintf('"%s"', intersect(miss, req_bioc)), collapse = ", ")),
       "(msigdbr is only needed when no GENESET_DIR with .gmt files is supplied)")
}
has_ragg <- requireNamespace("ragg", quietly = TRUE)
if (.Platform$OS.type == "unix")
  for (lc in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
SEED <- 20261012
set.seed(SEED)

# ---- 1. Configuration -----------------------------------------------------------
CONTRASTS <- data.frame(
  tag   = "advanced_vs_control",
  num   = "Advanced_DN",
  den   = "Control",
  label = "Advanced DKD vs control",
  role  = "Primary",
  stringsAsFactors = FALSE)
MIN_PER_GROUP <- 3              # a contrast is skipped if either group has fewer samples
EXPR_MATRIX <- "design_aware"  # downstream scoring/comparison: use VST with design-aware dispersion estimation; blind VST is mainly for QC when many genes differ
PADJ_CUT    <- 0.05             # pathway significance or primary DEG adjusted-p component
LFC_CUT     <- 0.58             # primary DEG requires both padj < PADJ_CUT and abs(log2FC) >= LFC_CUT
# Gene-set size limits (genes present in the dataset), fixed in advance:
SS_MIN <- 10;   SS_MAX <- 500;  SS_ALPHA <- 0.25      # ssGSEA (alpha = rank weight; the same filtered sets feed independent GSVA)
GSVA_KCDF <- "Gaussian"; GSVA_MAXDIFF <- TRUE
GSEA_MIN <- 15; GSEA_MAX <- 500                       # fgsea
ORA_MIN <- 10;  ORA_MAX <- 500                        # ORA (genes present in the background)
PANEL_MIN <- 5                                        # curated immune panel is small by design
ORA_DEG_DEFS <- c("PRIMARY_DEG")  # ORA uses only genes passing BOTH BH-adjusted p < 0.05 and |log2FC| >= 0.58
N_PLOT <- 15                                          # pathways per direction in bar/dot plots
N_HEATMAP <- 25                                       # pathways per direction in ssGSEA heatmaps
FIG_DPI <- 600
FIG_FORMATS <- c("png", "pdf")                        

# MSigDB collections (msigdbr arguments); first available sub-collection candidate is used
COLLECTIONS <- list(
  Hallmark = list(cat = "H",  subs = NA_character_),
  Reactome = list(cat = "C2", subs = "CP:REACTOME"),
  KEGG     = list(cat = "C2", subs = c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS", "CP:KEGG")),
  GO_BP    = list(cat = "C5", subs = "GO:BP"))
GMT_PATTERNS <- c(Hallmark = "hallmark|^h\\.all", Reactome = "reactome", KEGG = "kegg", GO_BP = "go.*bp|c5\\.go\\.bp|gobp")

# A-priori curated immune/inflammatory panel (HGNC symbols). 
IMMUNE_PANEL <- list(
  Panel_Cytokines_Interleukins = c("IL1A","IL1B","IL1RN","IL1R1","IL1RAP","IL2","IL2RA","IL2RG","IL4","IL4R","IL5","IL6","IL6R","IL6ST","IL7R",
    "IL10","IL10RA","IL12A","IL12B","IL13","IL15","IL17A","IL17F","IL18","IL18R1","IL21","IL23A","IL33","TNF","IFNG","TGFB1","CSF1","CSF2","CSF3","LIF","OSM"),
  Panel_Chemokines_Receptors = c("CCL2","CCL3","CCL4","CCL5","CCL7","CCL8","CCL11","CCL13","CCL19","CCL20","CCL21","CXCL1","CXCL2","CXCL3","CXCL5",
    "CXCL6","CXCL8","CXCL9","CXCL10","CXCL11","CXCL12","CXCL13","CXCL14","CX3CL1","CCR1","CCR2","CCR5","CCR7","CXCR1","CXCR2","CXCR3","CXCR4","ACKR1"),
  Panel_Complement = c("C1QA","C1QB","C1QC","C1R","C1S","C2","C3","C4A","C4B","C5","C6","C7","C8A","C9","CFB","CFD","CFH","CFI","C3AR1","C5AR1",
    "CD55","CD59","CR1","CR2","SERPING1"),
  Panel_TNF_NFkB_signalling = c("NFKB1","NFKB2","RELA","RELB","REL","NFKBIA","NFKBIB","NFKBIE","TNFAIP3","TNFAIP2","IKBKB","IKBKG","CHUK","TRAF1",
    "TRAF2","TRAF6","BIRC3","TNFRSF1A","TNFRSF1B","CD40","ICAM1","VCAM1","PTGS2","SOD2","JUNB"),
  Panel_Interferon_response = c("IFNAR1","IFNAR2","IFNGR1","IFNGR2","STAT1","STAT2","IRF1","IRF7","IRF9","ISG15","IFIT1","IFIT2","IFIT3","IFI6",
    "IFI27","IFI35","IFI44","IFI44L","IFITM1","IFITM3","MX1","MX2","OAS1","OAS2","OAS3","OASL","BST2","GBP1","GBP2","GBP4","GBP5","PSMB8","PSMB9","TAP1"),
  Panel_Antigen_presentation = c("HLA-A","HLA-B","HLA-C","HLA-E","HLA-F","HLA-DMA","HLA-DMB","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","HLA-DRA",
    "HLA-DRB1","B2M","CD74","CIITA","TAP1","TAP2","TAPBP","PSMB8","PSMB9","CTSS","CALR","PDIA3","CD80","CD86"),
  Panel_Innate_sensing_inflammasome = c("TLR1","TLR2","TLR3","TLR4","TLR5","TLR6","TLR7","TLR8","TLR9","MYD88","TICAM1","TIRAP","IRAK1","IRAK4","NLRP1",
    "NLRP3","NLRC4","AIM2","PYCARD","CASP1","IL1B","IL18","CGAS","STING1","DDX58","IFIH1","MAVS","NOD1","NOD2","CD14","LY96","TREM1","TREM2"),
  Panel_Leukocyte_activation = c("PTPRC","CD53","LCP2","SYK","LYN","FCER1G","TYROBP","FCGR1A","FCGR2A","FCGR3A","ITGB2","ITGAM","ITGAL","CD37",
    "CORO1A","SELL","SELP","SELE","CD44","LAPTM5","CD48","CD52"),
  Panel_Adaptive_T_cell = c("CD3D","CD3E","CD3G","CD2","CD4","CD8A","CD8B","ZAP70","LCK","ICOS","CTLA4","PDCD1","CD28","FOXP3","TBX21","GATA3",
    "RORC","GZMA","GZMB","PRF1","IL7R","CD69"),
  Panel_Adaptive_B_cell_Ig = c("CD19","MS4A1","CD79A","CD79B","CD22","BLNK","BTK","IGHM","IGHG1","IGHG2","IGKC","IGLC2","IGLC3","JCHAIN","MZB1","CD40"),
  Panel_Acute_phase_inflammatory_mediators = c("SAA1","SAA2","CRP","ORM1","SERPINA3","LCN2","S100A8","S100A9","S100A12","PTGS2","ALOX5","ALOX5AP",
    "PTGES","LTB4R","IL1R2","PTX3","CEBPB","CEBPD"))

# Keyword annotation (NOT a statistical filter): flags database pathways that are immune/inflammatory
# Token-aware matching: cell-type words are anchored on "_" boundaries, so that e.g. T_CELL does not match FAT_CELL, HOST_CELL, DEPENDENT_CELL or CREST_CELL
IMMUNE_REGEX <- paste0("IMMUN|INFLAM|CYTOKINE|CHEMOKINE|INTERLEUKIN|INTERFERON|LEUKOCYTE|LYMPHOCYTE|(^|_)T_CELLS?(_|$)|(^|_)B_CELLS?(_|$)|(^|_)NK_CELLS?(_|$)|NATURAL_KILLER|MYELOID|",
  "MACROPHAGE|MONOCYTE|NEUTROPHIL|(^|_)MAST_CELLS?(_|$)|DENDRITIC|ANTIGEN|(^|_)MHC(_|$)|COMPLEMENT|NFKB|NF_KB|(^|_)TNF|TOLL_LIKE|INNATE|ADAPTIVE_IMMUNE|PHAGOCYT|ALLOGRAFT|",
  "INFLAMMASOME|JAK_STAT|(^|_)IL[0-9]+|DEFENSE_RESPONSE|HEMATOPOIETIC_CELL|(^|_)CD4(_|$)|(^|_)CD8(_|$)|FC_GAMMA|FC_EPSILON|",
  "RECEPTOR_SIGNALING_IN_IMMUNE|AUTOIMMUNE|RHEUMATOID|GRAFT_VERSUS")

# ---- 2. Folders, logging, plotting helpers ----------------------------------------
if (!dir.exists(OUT_ROOT)) stop("OUT_ROOT '", OUT_ROOT, "' not found. Run 00_02_DKD_Metadata_QC_DEG.R first (or pass its output folder).")
D <- list(
  in_meta = file.path(OUT_ROOT, "00_metadata"), in_deg = file.path(OUT_ROOT, "02_DEG", "tables"),
  in_rank = file.path(OUT_ROOT, "02_DEG", "ranked_lists"), in_expr = file.path(OUT_ROOT, "02_DEG", "expression_matrices"),
  gs = file.path(OUT_ROOT, "05_genesets"),
  ss_tab = file.path(OUT_ROOT, "06_ssGSEA", "tables"), ss_fig = file.path(OUT_ROOT, "06_ssGSEA", "figures"),
  gsea_tab = file.path(OUT_ROOT, "07_GSEA", "tables"), gsea_fig = file.path(OUT_ROOT, "07_GSEA", "figures"),
  ora_tab = file.path(OUT_ROOT, "08_ORA", "tables"), ora_fig = file.path(OUT_ROOT, "08_ORA", "figures"),
  sum = file.path(OUT_ROOT, "09_pathway_summary"),
  gv_tab = file.path(OUT_ROOT, "12_GSVA", "tables"), gv_fig = file.path(OUT_ROOT, "12_GSVA", "figures"),
  logs = file.path(OUT_ROOT, "04_logs"))
invisible(lapply(D[-(1:4)], dir.create, recursive = TRUE, showWarnings = FALSE))
mk_dc <- function(tag) { Dc <- lapply(D[c("ss_tab", "ss_fig", "gv_tab", "gv_fig", "gsea_tab", "gsea_fig", "ora_tab", "ora_fig", "sum")], function(p) file.path(p, tag))
  invisible(lapply(Dc, dir.create, recursive = TRUE, showWarnings = FALSE)); Dc }
LOG_FILE <- file.path(D$logs, "pathway_run_log.txt"); if (file.exists(LOG_FILE)) invisible(file.remove(LOG_FILE))
logmsg <- function(...) {
  m <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...))
  cat(m, "\n", sep = ""); cat(m, "\n", sep = "", file = LOG_FILE, append = TRUE)
}
wcsv <- function(x, dir, name) { utils::write.csv(x, file.path(dir, name), row.names = FALSE, na = "NA"); invisible(file.path(dir, name)) }

use_cairo <- isTRUE(unname(capabilities("cairo")))
png_dev <- function(...) { if (has_ragg) ragg::agg_png(..., res = FIG_DPI, units = "in")
  else grDevices::png(..., res = FIG_DPI, units = "in", type = if (use_cairo) "cairo" else "Xlib") }
tif_dev <- function(...) { if (has_ragg) ragg::agg_tiff(..., res = FIG_DPI, units = "in", compression = "lzw")
  else grDevices::tiff(..., res = FIG_DPI, units = "in", compression = "lzw") }
pdf_dev <- if (use_cairo) grDevices::cairo_pdf else grDevices::pdf
save_gg <- function(p, name, dir, w, h) {
  for (fmt in FIG_FORMATS) {
    f <- file.path(dir, paste0(name, ".", fmt))
    if (fmt == "pdf") ggplot2::ggsave(f, p, device = pdf_dev, width = w, height = h, units = "in")
    else ggplot2::ggsave(f, p, device = if (fmt == "png") png_dev else tif_dev, width = w, height = h, units = "in", dpi = FIG_DPI)
  }
}
save_base <- function(fun, name, dir, w, h) {
  for (fmt in FIG_FORMATS) {
    f <- file.path(dir, paste0(name, ".", fmt))
    switch(fmt, pdf = pdf_dev(f, width = w, height = h), png = png_dev(f, width = w, height = h), tiff = tif_dev(f, width = w, height = h))
    tryCatch(fun(), finally = grDevices::dev.off())
  }
}
draw_gtable <- function(ph) function() { grid::grid.newpage(); grid::grid.draw(ph$gtable) }
if (has_ragg) options(device = function(...) ragg::agg_png(tempfile(fileext = ".png"), width = 7, height = 5, units = "in", res = 72))
FONT <- "sans"
if (requireNamespace("systemfonts", quietly = TRUE)) {
  pick <- intersect(c("Arial", "Helvetica", "Liberation Sans"), unique(systemfonts::system_fonts()$family)); if (length(pick)) FONT <- pick[1]
}
theme_pub <- function(base = 11) {
  theme_classic(base_size = base, base_family = FONT) %+replace%
    theme(axis.line = element_line(colour = "black", linewidth = 0.4), axis.ticks = element_line(colour = "black", linewidth = 0.4),
          axis.text = element_text(colour = "black"), plot.title = element_text(face = "bold", size = base + 1, hjust = 0, margin = margin(b = 4)),
          plot.subtitle = element_text(size = base - 1.5, colour = "grey25", hjust = 0, margin = margin(b = 6)),
          plot.caption = element_text(size = base - 3, colour = "grey30", hjust = 0, margin = margin(t = 8)),
          legend.title = element_text(face = "bold", size = base - 1), legend.text = element_text(size = base - 1.5),
          strip.background = element_blank(), strip.text = element_text(face = "bold", margin = margin(t = 3, b = 6)),
          plot.tag = element_text(face = "bold", size = base + 3))
}
PAL_GROUP <- c(Control = "#0072B2", Advanced_DN = "#D55E00")
group_labels <- c(Control = "Control", Advanced_DN = "Advanced DKD")
pw_label <- function(x) {                                   # readable pathway labels for figures
  l <- gsub("_", " ", sub("^(HALLMARK|REACTOME|KEGG|GOBP|GO)_", "", x))
  ifelse(grepl("^HALLMARK_", x), l, paste0(toupper(substr(l, 1, 1)), tolower(substring(l, 2))))
}
is_immune <- function(x, coll) grepl(IMMUNE_REGEX, toupper(x)) | coll == "Immune_panel"

logmsg("DKD pathway analysis (ssGSEA + GSVA + GSEA + ORA) started; OUT_ROOT = ", normalizePath(OUT_ROOT))

# ---- 3. Inputs (from the DEG script) -----------------------------------------------------
need <- c(file.path(D$in_meta, "metadata_DKD_analysis_samples.csv"),
          file.path(D$in_expr, sprintf("DKD_VST_%s_matrix.csv", EXPR_MATRIX)))
if (any(!file.exists(need))) stop("Missing DEG-script outputs:\n  ", paste(need[!file.exists(need)], collapse = "\n  "))
md_all <- read.csv(need[1], stringsAsFactors = FALSE, check.names = FALSE)
ex     <- read.csv(need[2], stringsAsFactors = FALSE, check.names = FALSE)
for (cl in c("GSM", "group", "sample_id", "title_suffix")) if (!cl %in% names(md_all)) stop("Column '", cl, "' not found in the metadata file")
md_all <- md_all[md_all$group %in% names(group_labels), ]
if (!all(md_all$GSM %in% names(ex))) stop("Samples in metadata are missing from the expression matrix")
md_all$group  <- factor(md_all$group, levels = names(group_labels))
md_all$suffix <- factor(md_all$title_suffix)
md_all$label  <- md_all$sample_id
rownames(md_all) <- md_all$GSM
md_all <- md_all[order(md_all$group, md_all$GSM), ]
mat <- as.matrix(ex[, md_all$GSM]); storage.mode(mat) <- "double"
sym <- ex$symbol
ok  <- !is.na(sym) & nzchar(sym) & !grepl("^GeneID:", sym)
mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
o <- order(rowMeans(mat), decreasing = TRUE); mat <- mat[o, ]; sym <- sym[o]       # duplicate symbols: keep the row with the highest mean VST
dup <- duplicated(sym); mat <- mat[!dup, ]; rownames(mat) <- sym[!dup]
if (any(!is.finite(mat))) stop("Non-finite values in the expression matrix")
logmsg(sprintf("Expression: %d samples (%s); %d genes after symbol mapping (%d rows without symbol dropped, %d duplicate symbols collapsed by highest mean)",
               ncol(mat), paste(sprintf("%d %s", as.integer(table(md_all$group)), names(table(md_all$group))), collapse = ", "), nrow(mat), sum(!ok), sum(dup)))
logmsg("Input matrix: DKD_VST_", EXPR_MATRIX, "_matrix.csv (log2-scale VST; used as is, not re-transformed)")
CON <- CONTRASTS[CONTRASTS$num %in% md_all$group & CONTRASTS$den %in% md_all$group, ]
deg_files  <- file.path(D$in_deg,  sprintf("DKD_%s_full.csv", CON$tag))
rank_files <- file.path(D$in_rank, sprintf("DKD_%s_ranked_all_genes_Wald_stat.csv", CON$tag))
miss_f <- c(deg_files, rank_files)[!file.exists(c(deg_files, rank_files))]
if (length(miss_f)) stop("Missing DEG-script outputs:\n  ", paste(miss_f, collapse = "\n  "))
need <- c(need, deg_files, rank_files)

# ---- 4. Gene-set collections -------------------------------------------------------------------
read_gmt <- function(f) { L <- strsplit(readLines(f, warn = FALSE), "\t"); L <- L[lengths(L) >= 3]
  setNames(lapply(L, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])])), vapply(L, `[`, "", 1)) }
write_gmt <- function(sets, f) writeLines(vapply(names(sets), function(n) paste(c(n, "DKD_pathway_script", sets[[n]]), collapse = "\t"), ""), f)
msig_fetch <- function(cat, sub) {
  fm <- names(formals(msigdbr::msigdbr))
  a <- list(species = "Homo sapiens")
  if ("collection" %in% fm) { a$collection <- cat; if (!is.na(sub)) a$subcollection <- sub }       # msigdbr >= 10
  else { a$category <- cat; if (!is.na(sub)) a$subcategory <- sub }                                  # msigdbr < 10
  x <- tryCatch(do.call(msigdbr::msigdbr, a), error = function(e) NULL)
  if (is.null(x) || !nrow(x)) return(NULL)
  split(x$gene_symbol, x$gs_name)
}
raw_sets <- list(); coll_src <- character(0)
for (cn in names(COLLECTIONS)) {
  s <- NULL
  if (is.null(GENESET_DIR)) {
    for (sb in COLLECTIONS[[cn]]$subs) { s <- msig_fetch(COLLECTIONS[[cn]]$cat, sb); if (!is.null(s)) { coll_src[cn] <- paste0("msigdbr ", packageVersion("msigdbr"), " ", COLLECTIONS[[cn]]$cat, if (!is.na(sb)) paste0(":", sb)); break } }
  } else {
    f <- list.files(GENESET_DIR, pattern = "\\.gmt$", full.names = TRUE, ignore.case = TRUE)
    f <- f[grepl(GMT_PATTERNS[cn], basename(f), ignore.case = TRUE)]
    if (length(f) > 1L) stop("Multiple local GMT files match collection ", cn, ": ", paste(basename(f), collapse = ", "), ". Keep exactly one intended GMT per collection in GENESET_DIR.")
    if (length(f) == 1L) { s <- read_gmt(f[1]); coll_src[cn] <- paste0("GMT: ", basename(f[1])) }
  }
  if (is.null(s)) { logmsg("WARNING: collection ", cn, " not available; skipped"); next }
  s <- lapply(s, function(g) unique(g[!is.na(g) & nzchar(g)]))
  raw_sets[[cn]] <- s
  logmsg(sprintf("Collection %-9s %5d sets  [%s]", cn, length(s), coll_src[cn]))
}
if (!length(raw_sets)) stop("No MSigDB collection could be loaded (check msigdbr installation or GENESET_DIR)")
raw_sets[["Immune_panel"]] <- IMMUNE_PANEL; coll_src["Immune_panel"] <- "curated in script (a priori)"
for (cn in names(raw_sets)) write_gmt(raw_sets[[cn]], file.path(D$gs, paste0(cn, ".gmt")))


# restrict to the genes available in each analysis and apply the size limits fixed above
prep_sets <- function(sets, universe, mn, mx) { s <- lapply(sets, function(g) intersect(g, universe)); s[lengths(s) >= mn & lengths(s) <= mx] }
lim <- function(cn, mn) if (cn == "Immune_panel") PANEL_MIN else mn
sets_ss <- Map(function(s, cn) prep_sets(s, rownames(mat), lim(cn, SS_MIN), SS_MAX), raw_sets, names(raw_sets))
gs_sum <- data.frame(collection = names(raw_sets), source = unname(coll_src[names(raw_sets)]), sets_in_collection = lengths(raw_sets),
                     sets_ssGSEA = lengths(sets_ss), size_limits_ssGSEA = vapply(names(raw_sets), function(cn) sprintf("%d-%d", lim(cn, SS_MIN), SS_MAX), ""), row.names = NULL)
wcsv(gs_sum, D$gs, "genesets_summary.csv")
panel_cov <- data.frame(panel = names(IMMUNE_PANEL), genes_defined = lengths(IMMUNE_PANEL),
                        genes_in_expression = vapply(IMMUNE_PANEL, function(g) sum(g %in% rownames(mat)), 1L),
                        genes_missing = vapply(IMMUNE_PANEL, function(g) paste(setdiff(g, rownames(mat)), collapse = ";"), ""), row.names = NULL)
wcsv(panel_cov, D$gs, "immune_panel_gene_coverage.csv")
colls <- names(raw_sets)
suffix_pal <- setNames(viridisLite::viridis(nlevels(md_all$suffix), end = 0.92), levels(md_all$suffix))

# ---- 5. ssGSEA scoring (once, all included advanced-DKD and control samples) ------------------------------------------------------
logmsg("ssGSEA started (per-collection scoring on all samples; scores are comparable across samples within a collection only)")
run_ssgsea <- function(m, sets) {
  if (exists("ssgseaParam", envir = asNamespace("GSVA"), inherits = FALSE)) {          # GSVA >= 1.50
    p <- GSVA::ssgseaParam(exprData = m, geneSets = sets, alpha = SS_ALPHA, normalize = TRUE)
    GSVA::gsva(p, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  } else GSVA::gsva(m, sets, method = "ssgsea", tau = SS_ALPHA, ssgsea.norm = TRUE, verbose = FALSE)   # older GSVA
}
score_all <- list()
for (cn in colls) {
  logmsg(sprintf("  ssGSEA %s: %d sets", cn, length(sets_ss[[cn]])))
  sc <- run_ssgsea(mat, sets_ss[[cn]]); score_all[[cn]] <- sc[, md_all$GSM, drop = FALSE]
}
wcsv(do.call(rbind, lapply(colls, function(cn) data.frame(collection = cn, pathway = rownames(score_all[[cn]]), round(score_all[[cn]], 5), check.names = FALSE))),
     D$ss_tab, "DKD_ssGSEA_scores.csv")

# ---- 5b. Independent GSVA scoring (same matrix and filtered gene sets) -----------------------------------
logmsg("GSVA started (", GSVA_KCDF, " kernel, maxDiff = ", GSVA_MAXDIFF, "; scoring all samples before contrast testing)")
run_gsva <- function(m, sets) {
  if (!length(sets)) return(matrix(numeric(0), nrow = 0, ncol = ncol(m), dimnames = list(character(0), colnames(m))))
  if (exists("gsvaParam", envir = asNamespace("GSVA"), inherits = FALSE)) {
    p <- GSVA::gsvaParam(exprData = m, geneSets = sets, minSize = 1, maxSize = Inf,
                         kcdf = GSVA_KCDF, maxDiff = GSVA_MAXDIFF)
    GSVA::gsva(p, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  } else {
    GSVA::gsva(m, sets, method = "gsva", kcdf = GSVA_KCDF, min.sz = 1,
               max.sz = Inf, mx.diff = GSVA_MAXDIFF, verbose = FALSE)
  }
}
gv_score_all <- list()
for (cn in colls) {
  t0 <- Sys.time()
  sc <- run_gsva(mat, sets_ss[[cn]])
  gv_score_all[[cn]] <- sc[, md_all$GSM, drop = FALSE]
  logmsg(sprintf("  GSVA %s: %d sets (%.1f min)", cn, nrow(gv_score_all[[cn]]), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
wcsv(do.call(rbind, lapply(colls, function(cn) data.frame(collection = cn, pathway = rownames(gv_score_all[[cn]]), round(gv_score_all[[cn]], 5), check.names = FALSE))),
     D$gv_tab, "DKD_GSVA_scores.csv")

# ---- 6-8. Per-contrast analyses: ssGSEA, GSVA, GSEA, ORA -----------------------------------------------
sm_all <- list(); cc_all <- list(); gvcc_all <- list(); gvcmp_all <- list(); ora_files <- character(0)
for (ci in seq_len(nrow(CON))) {
  tag <- CON$tag[ci]; CASE <- CON$num[ci]; CTRL <- CON$den[ci]; CT_LAB <- CON$label[ci]; CT_ROLE <- CON$role[ci]
  PFX <- paste0("DKD_", tag, "_"); Dc <- mk_dc(tag)
  DIR_HI <- paste("Higher in", group_labels[[CASE]]); DIR_LO <- paste("Lower in", group_labels[[CASE]])
  UP_LAB <- sprintf("Up-regulated DEGs (higher in %s)", group_labels[[CASE]]); DN_LAB <- sprintf("Down-regulated DEGs (lower in %s)", group_labels[[CASE]])
  PAL_DIR <- setNames(c("#D55E00", "#0072B2"), c(DIR_HI, DIR_LO))
  PAL_GRP_C <- setNames(PAL_GROUP[c(CTRL, CASE)], group_labels[c(CTRL, CASE)])
  logmsg(strrep("=", 20), " Contrast: ", CT_LAB, " [", CT_ROLE, "]")
  md <- md_all[md_all$group %in% c(CTRL, CASE), ]; md$group <- factor(as.character(md$group), levels = c(CTRL, CASE)); md$suffix <- droplevels(md$suffix)
  if (any(table(md$group) < MIN_PER_GROUP)) { logmsg("  contrast skipped: fewer than ", MIN_PER_GROUP, " samples in a group"); next }
  score_mats <- lapply(score_all, function(s) s[, md$GSM, drop = FALSE])
  cov_ann <- data.frame(group = factor(group_labels[as.character(md$group)], levels = group_labels[c(CTRL, CASE)]), suffix = md$suffix, row.names = md$GSM)
  ann_cols <- list(group = PAL_GRP_C, suffix = suffix_pal[levels(md$suffix)])

  deg <- read.csv(file.path(D$in_deg, sprintf("DKD_%s_full.csv", tag)), stringsAsFactors = FALSE, check.names = FALSE)
  rk  <- read.csv(file.path(D$in_rank, sprintf("DKD_%s_ranked_all_genes_Wald_stat.csv", tag)), stringsAsFactors = FALSE, check.names = FALSE)
  tested <- deg[!is.na(deg$pvalue) & is.finite(deg$stat) & !is.na(deg$symbol) & nzchar(deg$symbol) & !grepl("^GeneID:", deg$symbol), ]  # tested, rankable rows with official symbols
  tested <- tested[order(-abs(tested$stat)), ]
  tested <- tested[!duplicated(tested$symbol), ]  # one canonical row per symbol, matching the GSEA duplicate policy
  if (!"DEG_primary" %in% names(tested)) stop("The DEG table lacks DEG_primary. Rerun Stage 00 using the strict primary DEG definition.")
  tested$PRIMARY_DEG <- tested$DEG_primary %in% TRUE
  expected_primary <- !is.na(tested$padj) & tested$padj < PADJ_CUT & is.finite(tested$log2FoldChange) & abs(tested$log2FoldChange) >= LFC_CUT
  if (any(tested$PRIMARY_DEG != expected_primary)) stop("DEG_primary flags disagree with the required combined p-adjusted/fold-change rule. Rerun Stage 00 before pathway analysis.")
  bg <- tested$symbol  # unique canonical symbols; same universe as the ORA gene lists
  rk <- rk[!is.na(rk$stat) & is.finite(rk$stat) & !is.na(rk$symbol) & nzchar(rk$symbol) & !grepl("^GeneID:", rk$symbol), ]
  rk <- rk[order(-abs(rk$stat)), ]; rk <- rk[!duplicated(rk$symbol), ]; rk <- rk[order(-rk$stat), ]   # duplicate rule: keep largest |Wald|
  stats_v <- setNames(rk$stat, rk$symbol)
  logmsg(sprintf("ORA background = %d tested genes with symbols; GSEA ranked list = %d genes (signed Wald statistic)", length(bg), length(stats_v)))
  sets_gsea <- Map(function(s, cn) prep_sets(s, names(stats_v), lim(cn, GSEA_MIN), GSEA_MAX), raw_sets, names(raw_sets))
  sets_ora  <- Map(function(s, cn) prep_sets(s, bg, lim(cn, ORA_MIN), ORA_MAX), raw_sets, names(raw_sets))
  wcsv(data.frame(collection = colls, sets_ssGSEA = lengths(sets_ss), sets_GSVA = lengths(sets_ss), sets_GSEA = lengths(sets_gsea), sets_ORA = lengths(sets_ora), row.names = NULL), Dc$sum, paste0(PFX, "genesets_used.csv"))

  compare_scores <- function(sc, formula_terms) {
    des <- model.matrix(as.formula(paste("~", paste(formula_terms, collapse = " + "))), md)
    if (qr(des)$rank < ncol(des)) return(NULL)
    fit <- limma::eBayes(limma::lmFit(sc, des)); cf <- paste0("group", CASE)
    tt <- limma::topTable(fit, coef = cf, number = Inf, sort.by = "none")
    data.frame(pathway = rownames(tt), mean_score_den = rowMeans(sc[, md$group == CTRL, drop = FALSE]), mean_score_num = rowMeans(sc[, md$group == CASE, drop = FALSE]),
               score_diff = tt$logFC, t_statistic = tt$t, pvalue = tt$P.Value, row.names = NULL, stringsAsFactors = FALSE)
  }
  finish_cmp <- function(df, cn) {
    df$collection <- cn; df$n_genes_in_set <- lengths(sets_ss[[cn]])[df$pathway]
    df$padj_BH <- p.adjust(df$pvalue, "BH")
    df$direction <- ifelse(df$padj_BH < PADJ_CUT, ifelse(df$score_diff > 0, DIR_HI, DIR_LO), "NS")
    df$immune_related <- is_immune(df$pathway, cn); df
  }
  ss_cmp <- do.call(rbind, lapply(colls, function(cn) finish_cmp(compare_scores(score_mats[[cn]], "group"), cn)))
  ss_cmp$padj_BH_pooled <- p.adjust(ss_cmp$pvalue, "BH")
  ss_cmp <- ss_cmp[, c("collection", "pathway", "n_genes_in_set", "mean_score_den", "mean_score_num", "score_diff", "t_statistic", "pvalue",
                       "padj_BH", "padj_BH_pooled", "direction", "immune_related")]
  ss_cmp <- ss_cmp[order(ss_cmp$collection, ss_cmp$pvalue), ]
  wcsv(ss_cmp, Dc$ss_tab, paste0(PFX, "ssGSEA_comparison.csv"))
  wcsv(ss_cmp[ss_cmp$padj_BH < PADJ_CUT & ss_cmp$immune_related, ], Dc$ss_tab, paste0(PFX, "ssGSEA_comparison_immune_inflammatory_FDR05.csv"))
  # sensitivity: title-suffix-adjusted model (only if estimable)
  ss_sens <- do.call(rbind, lapply(colls, function(cn) { r <- compare_scores(score_mats[[cn]], c("suffix", "group")); if (is.null(r)) NULL else finish_cmp(r, cn) }))
  if (!is.null(ss_sens)) { ss_sens$padj_BH_pooled <- p.adjust(ss_sens$pvalue, "BH"); wcsv(ss_sens, Dc$ss_tab, paste0(PFX, "ssGSEA_comparison_sensitivity_suffix_adjusted.csv")) } else logmsg("Suffix-adjusted ssGSEA model not estimable for this contrast (suffix confounded with group): skipped")
  for (cn in colls) { x <- ss_cmp[ss_cmp$collection == cn, ]
    logmsg(sprintf("  ssGSEA %-12s tested %5d | FDR<%g: %d higher / %d lower in numerator group", cn, nrow(x), PADJ_CUT, sum(x$direction == DIR_HI), sum(x$direction == DIR_LO))) }

  # GSVA comparison: score matrices were generated once on all samples, matching the ssGSEA design.
  gv_mats <- lapply(gv_score_all, function(s) s[, md$GSM, drop = FALSE])
  gv_cmp <- do.call(rbind, lapply(colls, function(cn) finish_cmp(compare_scores(gv_mats[[cn]], "group"), cn)))
  gv_cmp$padj_BH_pooled <- p.adjust(gv_cmp$pvalue, "BH")
  gv_cmp <- gv_cmp[, c("collection", "pathway", "n_genes_in_set", "mean_score_den", "mean_score_num", "score_diff", "t_statistic", "pvalue",
                       "padj_BH", "padj_BH_pooled", "direction", "immune_related")]
  gv_cmp <- gv_cmp[order(gv_cmp$collection, gv_cmp$pvalue), ]
  wcsv(gv_cmp, Dc$gv_tab, paste0(PFX, "GSVA_comparison.csv"))
  wcsv(gv_cmp[gv_cmp$padj_BH < PADJ_CUT & gv_cmp$immune_related, ], Dc$gv_tab, paste0(PFX, "GSVA_comparison_immune_inflammatory_FDR05.csv"))
  gv_sens <- do.call(rbind, lapply(colls, function(cn) { r <- compare_scores(gv_mats[[cn]], c("suffix", "group")); if (is.null(r)) NULL else finish_cmp(r, cn) }))
  if (!is.null(gv_sens) && nrow(gv_sens)) { gv_sens$padj_BH_pooled <- p.adjust(gv_sens$pvalue, "BH"); wcsv(gv_sens, Dc$gv_tab, paste0(PFX, "GSVA_comparison_sensitivity_suffix_adjusted.csv")) }
  else logmsg("Suffix-adjusted GSVA model not estimable for this contrast: skipped")
  for (cn in colls) { x <- gv_cmp[gv_cmp$collection == cn, ]
    logmsg(sprintf("  GSVA   %-12s tested %5d | FDR<%g: %d higher / %d lower in numerator group", cn, nrow(x), PADJ_CUT, sum(x$direction == DIR_HI), sum(x$direction == DIR_LO))) }


  gv_cc <- merge(ss_cmp[, c("collection", "pathway", "score_diff", "t_statistic", "padj_BH", "immune_related")],
                 gv_cmp[, c("collection", "pathway", "score_diff", "t_statistic", "padj_BH")],
                 by = c("collection", "pathway"), suffixes = c("_ssGSEA", "_GSVA"))
  gv_cc$significant_ssGSEA <- !is.na(gv_cc$padj_BH_ssGSEA) & gv_cc$padj_BH_ssGSEA < PADJ_CUT
  gv_cc$significant_GSVA <- !is.na(gv_cc$padj_BH_GSVA) & gv_cc$padj_BH_GSVA < PADJ_CUT
  gv_cc$concordance <- ifelse(gv_cc$significant_ssGSEA & gv_cc$significant_GSVA,
    ifelse(sign(gv_cc$score_diff_ssGSEA) == sign(gv_cc$score_diff_GSVA), "both significant, same direction", "both significant, opposite direction"),
    ifelse(gv_cc$significant_ssGSEA, "ssGSEA only", ifelse(gv_cc$significant_GSVA, "GSVA only", "neither")))
  gv_cc <- cbind(contrast = tag, gv_cc)
  wcsv(gv_cc[order(gv_cc$collection, gv_cc$padj_BH_GSVA), ], Dc$sum, paste0(PFX, "ssGSEA_GSVA_concordance.csv"))
  gvcc_all[[tag]] <- gv_cc
  gvcmp_all[[tag]] <- cbind(contrast = tag, gv_cmp)

  # ssGSEA figures
  cap_ss <- sprintf("ssGSEA (GSVA, alpha = %g) on %s VST; limma score ~ group; %s; n = %d %s, %d %s; BH within collection.", SS_ALPHA, EXPR_MATRIX, CT_LAB, sum(md$group == CASE), group_labels[[CASE]], sum(md$group == CTRL), group_labels[[CTRL]])
  bar_plot <- function(d, xcol, xlab, title, caption, fillcol = "direction") {
    d$lab <- factor(pw_label(d$pathway), levels = unique(pw_label(d$pathway[order(d[[xcol]])])))
    ggplot(d, aes(.data[[xcol]], lab, fill = .data[[fillcol]])) + geom_col(width = 0.75) + geom_vline(xintercept = 0, linewidth = 0.4) +
      scale_fill_manual(values = PAL_DIR, name = NULL, drop = FALSE) + scale_y_discrete(labels = scales::label_wrap(55)) +
      labs(x = xlab, y = NULL, title = title, caption = caption) + theme_pub(10) + theme(legend.position = "bottom")
  }
  top_both <- function(d, n, order_col) { up <- d[d$direction == DIR_HI, ]; dn <- d[d$direction == DIR_LO, ]
    rbind(head(up[order(up[[order_col]]), ], n), head(dn[order(dn[[order_col]]), ], n)) }
  for (cn in colls) {
    x <- ss_cmp[ss_cmp$collection == cn & ss_cmp$padj_BH < PADJ_CUT, ]
    if (!nrow(x)) { logmsg("  ssGSEA ", cn, ": no FDR-significant pathway; figures skipped (tables retained)"); next }
    top <- if (cn == "Immune_panel") x else top_both(x, N_PLOT, "padj_BH")
    save_gg(bar_plot(top, "score_diff", sprintf("Mean ssGSEA score difference (%s − %s)", group_labels[[CASE]], group_labels[[CTRL]]),
                     sprintf("ssGSEA: %s pathways, %s", cn, CT_LAB), paste0(sprintf("%d of %d tested pathways FDR < %g; showing up to %d per direction.\n", nrow(x), sum(ss_cmp$collection == cn), PADJ_CUT, N_PLOT), cap_ss)),
            paste0("SS01_bar_", cn), Dc$ss_fig, 8.5, 1.6 + 0.24 * nrow(top))
    sel <- if (cn == "Immune_panel") x else top_both(x, N_HEATMAP, "padj_BH")
    if (nrow(sel) >= 2) {
      z <- t(scale(t(score_mats[[cn]][sel$pathway, md$GSM, drop = FALSE]))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
      arow <- data.frame(Direction = factor(sel$direction, levels = names(PAL_DIR)), row.names = sel$pathway)
      ph <- pheatmap::pheatmap(z, color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100), breaks = seq(-2.5, 2.5, length.out = 101),
                               annotation_col = cov_ann, annotation_row = arow, annotation_colors = c(ann_cols, list(Direction = PAL_DIR)),
                               labels_row = pw_label(sel$pathway), labels_col = md$label, clustering_method = "ward.D2", border_color = NA, fontsize = 8,
                               fontsize_row = 6.5, fontsize_col = 4.5, treeheight_row = 18, treeheight_col = 18,
                               main = sprintf("%s: significant ssGSEA pathways (row z-score)", cn), silent = TRUE)
      save_base(draw_gtable(ph), paste0("SS02_heatmap_", cn), Dc$ss_fig, 9, 2.8 + 0.17 * nrow(sel))
    }
  }
  logmsg("ssGSEA figures written")

  # GSVA figures: same plotting logic as ssGSEA, but based on GSVA scores.
  cap_gv <- sprintf("GSVA (%s kernel, maxDiff = %s) on %s VST; limma score ~ group; %s; n = %d %s, %d %s; BH within collection.",
                    GSVA_KCDF, GSVA_MAXDIFF, EXPR_MATRIX, CT_LAB, sum(md$group == CASE), group_labels[[CASE]], sum(md$group == CTRL), group_labels[[CTRL]])
  for (cn in colls) {
    x <- gv_cmp[gv_cmp$collection == cn & gv_cmp$padj_BH < PADJ_CUT, ]
    if (!nrow(x)) { logmsg("  GSVA ", cn, ": no FDR-significant pathway; figures skipped (tables retained)"); next }
    top <- if (cn == "Immune_panel") x else top_both(x, N_PLOT, "padj_BH")
    save_gg(bar_plot(top, "score_diff", sprintf("Mean GSVA score difference (%s − %s)", group_labels[[CASE]], group_labels[[CTRL]]),
                     sprintf("GSVA: %s pathways, %s", cn, CT_LAB), paste0(sprintf("%d of %d tested pathways FDR < %g; showing up to %d per direction.\n", nrow(x), sum(gv_cmp$collection == cn), PADJ_CUT, N_PLOT), cap_gv)),
            paste0("GV01_bar_", cn), Dc$gv_fig, 8.5, 1.6 + 0.24 * nrow(top))
    sel <- if (cn == "Immune_panel") x else top_both(x, N_HEATMAP, "padj_BH")
    if (nrow(sel) >= 2) {
      z <- t(scale(t(gv_mats[[cn]][sel$pathway, md$GSM, drop = FALSE]))); z[!is.finite(z)] <- 0; z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
      arow <- data.frame(Direction = factor(sel$direction, levels = names(PAL_DIR)), row.names = sel$pathway)
      ph <- pheatmap::pheatmap(z, color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100), breaks = seq(-2.5, 2.5, length.out = 101),
                               annotation_col = cov_ann, annotation_row = arow, annotation_colors = c(ann_cols, list(Direction = PAL_DIR)),
                               labels_row = pw_label(sel$pathway), labels_col = md$label, clustering_method = "ward.D2", border_color = NA, fontsize = 8,
                               fontsize_row = 6.5, fontsize_col = 4.5, treeheight_row = 18, treeheight_col = 18,
                               main = sprintf("%s: significant GSVA pathways (row z-score)", cn), silent = TRUE)
      save_base(draw_gtable(ph), paste0("GV02_heatmap_", cn), Dc$gv_fig, 9, 2.8 + 0.17 * nrow(sel))
    }
  }


  # ---- 6. GSEA (fgsea multilevel) -----------------------------------------------------------------------
  logmsg(sprintf("GSEA (fgseaMultilevel) on %d ranked genes; set sizes %d-%d", length(stats_v), GSEA_MIN, GSEA_MAX))
  gsea_list <- list()
  for (cn in colls) {
    set.seed(SEED)
    r <- fgsea::fgseaMultilevel(pathways = sets_gsea[[cn]], stats = stats_v, minSize = lim(cn, GSEA_MIN), maxSize = GSEA_MAX, BPPARAM = BiocParallel::SerialParam())
    r <- as.data.frame(r); r$collection <- cn
    r$padj_BH <- p.adjust(r$pval, "BH")
    r$direction <- ifelse(!is.na(r$padj_BH) & r$padj_BH < PADJ_CUT, ifelse(r$NES > 0, DIR_HI, DIR_LO), "NS")
    r$leading_edge_n <- lengths(r$leadingEdge); r$leading_edge <- vapply(r$leadingEdge, paste, "", collapse = ";")
    r$immune_related <- is_immune(r$pathway, cn); r$leadingEdge <- NULL
    gsea_list[[cn]] <- r
    logmsg(sprintf("  GSEA %-12s tested %5d | FDR<%g: %d positive NES (higher in numerator) / %d negative NES", cn, nrow(r), PADJ_CUT, sum(r$direction == DIR_HI), sum(r$direction == DIR_LO)))
  }
  gsea <- do.call(rbind, gsea_list); gsea$padj_BH_pooled <- p.adjust(gsea$pval, "BH")
  gsea <- gsea[, c("collection", "pathway", "size", "ES", "NES", "pval", "padj_BH", "padj_BH_pooled", "log2err", "direction", "leading_edge_n", "leading_edge", "immune_related")]
  gsea <- gsea[order(gsea$collection, gsea$pval), ]
  wcsv(gsea, Dc$gsea_tab, paste0(PFX, "GSEA_all_results.csv"))
  for (cn in colls) wcsv(gsea[gsea$collection == cn, ], Dc$gsea_tab, paste0(paste0(PFX, "GSEA_"), cn, ".csv"))
  wcsv(gsea[!is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT, ], Dc$gsea_tab, paste0(PFX, "GSEA_FDR05.csv"))
  wcsv(gsea[!is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT & gsea$immune_related, ], Dc$gsea_tab, paste0(PFX, "GSEA_immune_inflammatory_FDR05.csv"))

  cap_gs <- sprintf("fgsea multilevel on the full DESeq2 Wald-statistic ranking (%s genes); %s; BH within collection.", format(length(stats_v), big.mark = ","), CT_LAB)
  for (cn in colls) {
    x <- gsea[gsea$collection == cn & !is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT, ]
    if (!nrow(x)) { logmsg("  GSEA ", cn, ": no FDR-significant pathway; figures skipped (full table retained for exploratory interpretation)"); next }
    top <- if (cn == "Immune_panel") x else top_both(x, N_PLOT, "padj_BH")
    save_gg(bar_plot(top, "NES", sprintf("Normalised enrichment score (NES; positive = higher in %s)", group_labels[[CASE]]), sprintf("GSEA: %s pathways, %s", cn, CT_LAB),
                     paste0(sprintf("%d of %d tested pathways FDR < %g; showing up to %d per direction.\n", nrow(x), sum(gsea$collection == cn), PADJ_CUT, N_PLOT), cap_gs)),
            paste0("GSEA01_NES_bar_", cn), Dc$gsea_fig, 8.5, 1.6 + 0.24 * nrow(top))
  }
  curve_fig <- function(cn, name, n_each = 3) {
    x <- gsea[gsea$collection == cn & !is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT, ]; if (!nrow(x)) return(invisible(NULL))
    sel <- rbind(head(x[x$NES > 0, ][order(x$padj_BH[x$NES > 0]), ], n_each), head(x[x$NES < 0, ][order(x$padj_BH[x$NES < 0]), ], n_each))
    ps <- lapply(seq_len(nrow(sel)), function(i) fgsea::plotEnrichment(sets_gsea[[cn]][[sel$pathway[i]]], stats_v) +
      labs(title = pw_label(sel$pathway[i]), subtitle = sprintf("NES = %.2f, FDR = %.1e", sel$NES[i], sel$padj_BH[i]), x = "Rank", y = "Enrichment score") + theme_pub(9) +
      theme(plot.title = element_text(size = 8.5, face = "bold")))
    save_gg(wrap_plots(ps, ncol = 3) + plot_annotation(tag_levels = "A", title = sprintf("GSEA enrichment curves: %s", cn), caption = cap_gs, theme = theme_pub(10)),
            name, Dc$gsea_fig, 10.5, 1.2 + 2.6 * ceiling(nrow(sel) / 3))
  }
  curve_fig("Hallmark", "GSEA02_enrichment_curves_Hallmark"); curve_fig("Immune_panel", "GSEA02_enrichment_curves_Immune_panel", 3)
  logmsg("GSEA figures written")

  # ---- 7. ORA (hypergeometric; background = all tested genes) --------------------------------------------
  logmsg("ORA started: background = all genes with a DESeq2 test; sets restricted to the background; BH within collection")
  ora_core <- function(genes, sets, N) {
    n <- length(genes); K <- lengths(sets); k <- vapply(sets, function(s) sum(s %in% genes), 1L)
    p <- phyper(k - 1L, K, N - K, n, lower.tail = FALSE)
    or <- ((k + 0.5) * (N - K - n + k + 0.5)) / ((K - k + 0.5) * (n - k + 0.5))           # Haldane-corrected odds ratio
    ov <- character(length(sets)); pos <- which(k > 0); ov[pos] <- vapply(sets[pos], function(s) paste(sort(intersect(s, genes)), collapse = ";"), "")
    data.frame(pathway = names(sets), set_size = K, overlap = k, list_size = n, background_size = N, gene_ratio = k / n, bg_ratio = K / N,
               fold_enrichment = (k / n) / (K / N), odds_ratio = or, pvalue = p, genes = ov, stringsAsFactors = FALSE)
  }
  lists <- list()
  for (def in ORA_DEG_DEFS) {
    s <- tested[tested[[def]] %in% TRUE, ]  # canonical symbol table prevents one symbol appearing in both Up and Down lists
    lists[[paste(def, "Up", sep = "|")]]   <- unique(s$symbol[s$log2FoldChange > 0])
    lists[[paste(def, "Down", sep = "|")]] <- unique(s$symbol[s$log2FoldChange < 0])
    lists[[paste(def, "All", sep = "|")]]  <- unique(s$symbol)
  }
  logmsg("ORA input lists: ", paste(sprintf("%s=%d", names(lists), lengths(lists)), collapse = "; "))
  ora_all <- list()
  for (ln in names(lists)) {
    g <- intersect(lists[[ln]], bg); parts <- strsplit(ln, "|", fixed = TRUE)[[1]]
    if (length(g) < 5) { logmsg("  ORA list ", ln, " has < 5 genes: skipped"); next }
    res <- lapply(colls, function(cn) { r <- ora_core(g, sets_ora[[cn]], length(bg)); r$collection <- cn; r$padj_BH <- p.adjust(r$pvalue, "BH"); r })
    r <- do.call(rbind, res); r$padj_BH_pooled <- p.adjust(r$pvalue, "BH")
    r$deg_definition <- parts[1]; r$input_set <- parts[2]; r$immune_related <- is_immune(r$pathway, r$collection)
    r$significant <- r$padj_BH < PADJ_CUT & r$overlap > 0
    ora_all[[ln]] <- r
  }
  if (length(ora_all)) { ora <- do.call(rbind, ora_all); rownames(ora) <- NULL } else {      # every DEG list too short (e.g. few DEGs in a secondary contrast)
    logmsg("  ORA: no DEG list with >= 5 genes for this contrast; empty ORA tables written")
    ora <- data.frame(deg_definition = character(), input_set = character(), collection = character(), pathway = character(), set_size = integer(), overlap = integer(),
                      list_size = integer(), background_size = integer(), gene_ratio = numeric(), bg_ratio = numeric(), fold_enrichment = numeric(), odds_ratio = numeric(),
                      pvalue = numeric(), padj_BH = numeric(), padj_BH_pooled = numeric(), significant = logical(), immune_related = logical(), genes = character(), stringsAsFactors = FALSE)
  }
  ora <- ora[, c("deg_definition", "input_set", "collection", "pathway", "set_size", "overlap", "list_size", "background_size", "gene_ratio", "bg_ratio",
                 "fold_enrichment", "odds_ratio", "pvalue", "padj_BH", "padj_BH_pooled", "significant", "immune_related", "genes")]
  ora <- ora[order(ora$deg_definition, ora$input_set, ora$collection, ora$pvalue), ]
  for (cn in colls) wcsv(ora[ora$collection == cn, ], Dc$ora_tab, paste0(paste0(PFX, "ORA_"), cn, "_all_tested.csv"))
  wcsv(ora[ora$significant, ], Dc$ora_tab, paste0(PFX, "ORA_FDR05.csv"))
  wcsv(ora[ora$significant & ora$immune_related, ], Dc$ora_tab, paste0(PFX, "ORA_immune_inflammatory_FDR05.csv"))
  for (def in ORA_DEG_DEFS) for (is_ in c("Up", "Down", "All")) { x <- ora[ora$deg_definition == def & ora$input_set == is_, ]
    if (nrow(x)) logmsg(sprintf("  ORA %-13s %-4s: %s", def, is_, paste(sprintf("%s %d/%d", unique(x$collection), vapply(unique(x$collection), function(cn) sum(x$significant[x$collection == cn]), 1L),
                                                                                    vapply(unique(x$collection), function(cn) sum(x$collection == cn), 1L)), collapse = " | "))) }

  PRIM_DEF <- ORA_DEG_DEFS[1]
  cap_o <- sprintf("Hypergeometric ORA; %s; DEGs = %s; background = %s tested genes; BH within collection.", CT_LAB, PRIM_DEF, format(length(bg), big.mark = ","))
  for (cn in colls) {
    x <- ora[ora$deg_definition == PRIM_DEF & ora$collection == cn & ora$significant & ora$input_set %in% c("Up", "Down"), ]
    if (!nrow(x)) { logmsg("  ORA ", cn, ": no FDR-significant pathway in Up/Down lists; figure skipped"); next }
    x$panel <- factor(ifelse(x$input_set == "Up", UP_LAB, DN_LAB),
                      levels = c(UP_LAB, DN_LAB))
    x <- do.call(rbind, lapply(split(x, x$panel), function(d) head(d[order(d$padj_BH, -d$fold_enrichment), ], N_PLOT)))
    x$lab <- pw_label(x$pathway); x$lab_f <- factor(paste(x$lab, x$panel, sep = "___"), levels = unique(paste(x$lab, x$panel, sep = "___")[order(x$panel, x$fold_enrichment)]))
    p <- ggplot(x, aes(fold_enrichment, lab_f, size = overlap, colour = -log10(padj_BH))) + geom_point() +
      facet_wrap(~ panel, ncol = 1, scales = "free_y", strip.position = "top") +
      scale_y_discrete(labels = function(v) scales::label_wrap(50)(sub("___.*$", "", v))) +
      scale_colour_viridis_c(option = "plasma", end = 0.9, name = expression(-log[10]~"(BH FDR)")) + scale_size_continuous(range = c(1.5, 6), name = "Overlap (genes)") +
      labs(x = "Fold enrichment (observed / expected overlap)", y = NULL, title = sprintf("ORA: %s pathways over-represented among DEGs, %s", cn, CT_LAB),
           subtitle = sprintf("Up to %d most significant pathways per direction; DEG definition: %s", N_PLOT, PRIM_DEF), caption = cap_o) + theme_pub(10)
    save_gg(p, paste0("ORA01_dotplot_", cn), Dc$ora_fig, 8.5, 2.2 + 0.22 * nrow(x))
  }
  logmsg("ORA figures written")

  # ---- 8. Cross-method summary -----------------------------------------------------------------------------
  sm <- rbind(
    do.call(rbind, lapply(colls, function(cn) { x <- ss_cmp[ss_cmp$collection == cn, ]
      data.frame(method = "ssGSEA (limma)", analysis_set = CT_LAB, collection = cn, tested = nrow(x), FDR05_higher_in_numerator = sum(x$direction == DIR_HI),
                 FDR05_lower_in_numerator = sum(x$direction == DIR_LO), FDR05_pooled = sum(x$padj_BH_pooled < PADJ_CUT), FDR05 = NA_integer_) })),
    do.call(rbind, lapply(colls, function(cn) { x <- gv_cmp[gv_cmp$collection == cn, ]
      data.frame(method = "GSVA (limma)", analysis_set = CT_LAB, collection = cn, tested = nrow(x), FDR05_higher_in_numerator = sum(x$direction == DIR_HI),
                 FDR05_lower_in_numerator = sum(x$direction == DIR_LO), FDR05_pooled = sum(!is.na(x$padj_BH_pooled) & x$padj_BH_pooled < PADJ_CUT), FDR05 = NA_integer_) })),
    do.call(rbind, lapply(colls, function(cn) { x <- gsea[gsea$collection == cn, ]
      data.frame(method = "GSEA (fgsea multilevel)", analysis_set = "Wald-ranked genes", collection = cn, tested = nrow(x), FDR05_higher_in_numerator = sum(x$direction == DIR_HI),
                 FDR05_lower_in_numerator = sum(x$direction == DIR_LO), FDR05_pooled = sum(!is.na(x$padj_BH_pooled) & x$padj_BH_pooled < PADJ_CUT), FDR05 = NA_integer_) })),
    do.call(rbind, lapply(split(ora, list(ora$deg_definition, ora$input_set, ora$collection), drop = TRUE), function(x)
      data.frame(method = "ORA (hypergeometric)", analysis_set = paste(x$deg_definition[1], x$input_set[1]), collection = x$collection[1], tested = nrow(x),
                 FDR05_higher_in_numerator = NA_integer_, FDR05_lower_in_numerator = NA_integer_, FDR05_pooled = sum(x$padj_BH_pooled < PADJ_CUT & x$overlap > 0),
                 FDR05 = sum(x$significant)))))
  sm$FDR05[sm$method != "ORA (hypergeometric)"] <- (sm$FDR05_higher_in_numerator + sm$FDR05_lower_in_numerator)[sm$method != "ORA (hypergeometric)"]
  rownames(sm) <- NULL; sm <- cbind(contrast = tag, contrast_label = CT_LAB, contrast_role = CT_ROLE, sm); wcsv(sm, Dc$sum, paste0(PFX, "pathway_analysis_summary.csv"))

  cc <- merge(ss_cmp[, c("collection", "pathway", "score_diff", "padj_BH", "immune_related")],
              gsea[, c("collection", "pathway", "NES", "padj_BH", "leading_edge_n")], by = c("collection", "pathway"), suffixes = c("_ssGSEA", "_GSEA"))
  cc$significant_ssGSEA <- cc$padj_BH_ssGSEA < PADJ_CUT; cc$significant_GSEA <- !is.na(cc$padj_BH_GSEA) & cc$padj_BH_GSEA < PADJ_CUT
  cc$concordance <- ifelse(cc$significant_ssGSEA & cc$significant_GSEA, ifelse(sign(cc$score_diff) == sign(cc$NES), "both significant, same direction", "both significant, opposite direction"),
                    ifelse(cc$significant_ssGSEA, "ssGSEA only", ifelse(cc$significant_GSEA, "GSEA only", "neither")))
  cc <- cbind(contrast = tag, cc); wcsv(cc[order(cc$collection, cc$padj_BH_GSEA), ], Dc$sum, paste0(PFX, "ssGSEA_GSEA_concordance.csv"))
  logmsg("ssGSEA-GSEA agreement (FDR-significant in both, same direction): ", paste(sprintf("%s %d", names(table(cc$collection[cc$concordance == "both significant, same direction"])),
         as.integer(table(cc$collection[cc$concordance == "both significant, same direction"]))), collapse = " | "))

  sm_all[[tag]] <- sm; cc_all[[tag]] <- cc
  if (grepl("confounded", CT_ROLE)) logmsg("  NOTE: ", CT_LAB, " is completely confounded with the sample-title suffix; interpret as exploratory only")
}
if (!length(sm_all)) stop("No contrast could be analysed")
wcsv(do.call(rbind, sm_all), D$sum, "DKD_pathway_analysis_summary_all_contrasts.csv")
wcsv(do.call(rbind, cc_all), D$sum, "DKD_ssGSEA_GSEA_concordance_all_contrasts.csv")
wcsv(do.call(rbind, gvcc_all), D$sum, "DKD_ssGSEA_GSVA_concordance_all_contrasts.csv")
wcsv(do.call(rbind, gvcmp_all), D$gv_tab, "DKD_GSVA_comparison_all_contrasts.csv")


# ---- 9. Reproducibility record ------------------------------------------------------------------------------
wcsv(data.frame(parameter = c("expression_matrix", "contrasts", "ssGSEA_alpha", "ssGSEA_normalize", "ssGSEA_set_size", "GSVA_kcdf", "GSVA_maxDiff", "GSVA_gene_sets", "GSEA_method", "GSEA_set_size", "GSEA_ranking", "ORA_set_size",
                              "ORA_DEG_definitions", "ORA_background", "padj_cutoff", "multiple_testing", "panel_min_size", "min_samples_per_group", "seed", "collections"),
                value = c(paste0("DKD_VST_", EXPR_MATRIX, "_matrix.csv"), paste(CON$tag, collapse = ","), SS_ALPHA, "TRUE (GSVA ssGSEA, per collection, all samples scored together)", sprintf("%d-%d", SS_MIN, SS_MAX), GSVA_KCDF, GSVA_MAXDIFF, "same filtered gene sets as ssGSEA", "fgseaMultilevel (default eps)",
                          sprintf("%d-%d", GSEA_MIN, GSEA_MAX), "signed DESeq2 Wald statistic, duplicate symbols: largest |stat|", sprintf("%d-%d", ORA_MIN, ORA_MAX),
                          paste(ORA_DEG_DEFS, collapse = ","), "all genes with a DESeq2 test and a symbol, per contrast", PADJ_CUT, "BH within collection (+ pooled BH reported)", PANEL_MIN, MIN_PER_GROUP, SEED,
                          paste(sprintf("%s [%s]", colls, coll_src[colls]), collapse = "; "))), D$logs, "pathway_analysis_parameters.csv")
pk <- c(all_req, "msigdbr", "ragg", "BiocParallel")
wcsv(data.frame(package = unique(pk), version = vapply(unique(pk), function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", "")), D$logs, "pathway_package_versions.csv")
md5 <- tools::md5sum(need); wcsv(data.frame(file = sub(paste0("^", OUT_ROOT, "/?"), "", names(md5)), md5 = unname(md5)), D$logs, "pathway_input_checksums_md5.csv")
writeLines(capture.output(sessionInfo()), file.path(D$logs, "sessionInfo_pathway.txt"))
writeLines(c(paste0(basename(OUT_ROOT), "/ (new folders added by 03_DKD_ssGSEA_GSEA_ORA.R; tables/ and figures/ hold one sub-folder per contrast: ", paste(CON$tag, collapse = ", "), ")"),
  "  05_genesets/          gene sets used (.gmt per collection, incl. the curated immune panel), size summary, immune-panel gene coverage",
  "  06_ssGSEA/tables/     DKD_ssGSEA_scores.csv (all samples); <contrast>/DKD_<contrast>_ssGSEA_comparison.csv (+ immune subset, suffix-adjusted sensitivity)",
  "  06_ssGSEA/figures/    <contrast>/SS01 bar plots, SS02 heatmaps of significant pathways (per collection)",
  "  12_GSVA/tables/       DKD_GSVA_scores.csv; <contrast>/DKD_<contrast>_GSVA_comparison.csv (+ immune subset, suffix-adjusted sensitivity); primary-contrast comparison and ssGSEA/GSVA concordance",
  "  12_GSVA/figures/      <contrast>/GV01 bar plots and GV02 heatmaps of significant GSVA pathways",
  "  07_GSEA/tables/       <contrast>/DKD_<contrast>_GSEA_all_results.csv, per collection, FDR05, immune/inflammatory FDR05 (leading-edge genes included)",
  "  07_GSEA/figures/      <contrast>/GSEA01 NES bars, GSEA02 enrichment curves",
  "  08_ORA/tables/        <contrast>/DKD_<contrast>_ORA_<collection>_all_tested.csv (Up/Down/All using the combined primary DEG definition only), pathway-level FDR05 and immune subset",
  "  08_ORA/figures/       <contrast>/ORA01 dot plots",
  "  09_pathway_summary/   DKD_pathway_analysis_summary_all_contrasts.csv, ssGSEA/GSEA and ssGSEA/GSVA concordance tables, per-contrast copies",
  "  04_logs/              pathway_run_log.txt, parameters, package versions, input checksums, sessionInfo",
  "  Primary pathway scoring uses only advanced DKD (n = 21) and controls (n = 9). Early-DKD samples are excluded by design.",
  "  Sample-title suffix meaning is undocumented; any suffix-adjusted analysis is diagnostic sensitivity only, not proof of a batch effect."), file.path(OUT_ROOT, "README_pathway_outputs.txt"))
logmsg("Done. Outputs are in: ", normalizePath(OUT_ROOT))
