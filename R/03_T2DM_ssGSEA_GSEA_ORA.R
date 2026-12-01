#!/usr/bin/env Rscript
# =============================================================================
# 03_T2DM_ssGSEA_GSEA_ORA.R
# T2DM-DKD workflow | Stage 3 (ssGSEA), Stage 4 (GSVA), Stage 5 (ORA + GSEA) for the T2DM arm (GSE164416)
# Contrast : T2DM (T2D) vs non-diabetic (ND), human pancreatic islets
#
# Reads ONLY outputs of 00_01_T2DM_Metadata_QC_DEG.R (no raw data needed):
#   00_metadata/metadata_primary_T2DM_vs_ND.csv
#   02_DEG/expression_matrices/T2DM_VST_blind_matrix.csv  (or ..._design_aware_matrix.csv)
#   02_DEG/tables/T2DM_DEG_full.csv
#   02_DEG/ranked_lists/T2DM_ranked_all_genes_Wald_stat.csv
#
# Analyses 
#   ssGSEA : sample-level pathway scores (GSVA package) per collection, compared T2D vs ND with
#            limma (score ~ group; sensitivity: ~ batch + group); BH within each collection
#   GSVA   : independent pathway-activity scoring (GSVA algorithm, Gaussian kernel for the continuous VST data) on the
#            SAME matrix and SAME gene sets as ssGSEA; same limma comparison, BH within collection; ssGSEA-GSVA
#            concordance table (methodological consistency, not independent biological validation)
#   GSEA   : fgsea MULTILEVEL on the full ranked list (signed DESeq2 Wald statistic, all tested genes)
#   ORA    : hypergeometric over-representation of Up / Down / All DEGs; background = all tested genes
# Gene-set collections : MSigDB Hallmark, Reactome, KEGG, GO:BP (msigdbr, or local GMT files)
#                        + an explicitly defined, a-priori immune/inflammatory panel (defined below,
#                        BEFORE any result is examined; edit only before running)
# Significance : BH-adjusted p < 0.05 within each collection (family); a more conservative FDR pooled
#                across collections is reported alongside. Nominal p-values are never used to call
#                significance. If nothing is FDR-significant, tables are kept and the figure is skipped.

# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
.args       <- commandArgs(trailingOnly = TRUE)
OUT_ROOT    <- if (length(.args) >= 1) .args[1] else "T2DM_DEG_Results"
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
CASE <- "T2D"; CTRL <- "ND"
EXPR_MATRIX <- "design_aware"  # downstream scoring/comparison: use VST with design-aware dispersion estimation; blind VST is mainly for QC when many genes differ
PADJ_CUT    <- 0.05             # pathway significance or primary DEG adjusted-p component
LFC_CUT     <- 0.58             # primary DEG requires both padj < PADJ_CUT and abs(log2FC) >= LFC_CUT
# Gene-set size limits (genes present in the dataset), fixed in advance:
SS_MIN <- 10;   SS_MAX <- 500;  SS_ALPHA <- 0.25      # ssGSEA (alpha = rank weight, GSVA default); GSVA uses the same sets
GSVA_KCDF <- "Gaussian"; GSVA_MAXDIFF <- TRUE          # GSVA: Gaussian kernel (continuous log-scale VST), max-diff enrichment statistic
GSEA_MIN <- 15; GSEA_MAX <- 500                       # fgsea
ORA_MIN <- 10;  ORA_MAX <- 500                        # ORA (genes present in the background)
PANEL_MIN <- 5                                        # curated immune panel is small by design
ORA_DEG_DEFS <- c("PRIMARY_DEG")  # the ONLY ORA gene list: both BH-adjusted p and effect-size cutoffs must pass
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

# A-priori curated immune/inflammatory panel (HGNC symbols). Specified here, before inspecting any
# disease difference, as required by the workflow.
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
if (!dir.exists(OUT_ROOT)) stop("OUT_ROOT '", OUT_ROOT, "' not found. Run 00_01_T2DM_Metadata_QC_DEG.R first (or pass its output folder).")
D <- list(
  in_meta = file.path(OUT_ROOT, "00_metadata"), in_deg = file.path(OUT_ROOT, "02_DEG", "tables"),
  in_rank = file.path(OUT_ROOT, "02_DEG", "ranked_lists"), in_expr = file.path(OUT_ROOT, "02_DEG", "expression_matrices"),
  gs = file.path(OUT_ROOT, "05_genesets"),
  ss_tab = file.path(OUT_ROOT, "06_ssGSEA", "tables"), ss_fig = file.path(OUT_ROOT, "06_ssGSEA", "figures"),
  gsea_tab = file.path(OUT_ROOT, "07_GSEA", "tables"), gsea_fig = file.path(OUT_ROOT, "07_GSEA", "figures"),
  ora_tab = file.path(OUT_ROOT, "08_ORA", "tables"), ora_fig = file.path(OUT_ROOT, "08_ORA", "figures"),
  gv_tab = file.path(OUT_ROOT, "12_GSVA", "tables"), gv_fig = file.path(OUT_ROOT, "12_GSVA", "figures"),
  sum = file.path(OUT_ROOT, "09_pathway_summary"), logs = file.path(OUT_ROOT, "04_logs"))
invisible(lapply(D[-(1:4)], dir.create, recursive = TRUE, showWarnings = FALSE))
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
PAL_GROUP <- setNames(c("#0072B2", "#D55E00"), c(CTRL, CASE))
group_labels <- setNames(c("Non-diabetic (ND)", "Type 2 diabetes (T2D)"), c(CTRL, CASE))
PAL_DIR <- c(`Higher in T2D` = "#D55E00", `Lower in T2D` = "#0072B2")
pw_label <- function(x) {                                   # readable pathway labels for figures
  l <- gsub("_", " ", sub("^(HALLMARK|REACTOME|KEGG|GOBP|GO)_", "", x))
  ifelse(grepl("^HALLMARK_", x), l, paste0(toupper(substr(l, 1, 1)), tolower(substring(l, 2))))
}
is_immune <- function(x, coll) grepl(IMMUNE_REGEX, toupper(x)) | coll == "Immune_panel"

logmsg("T2DM pathway analysis (ssGSEA + GSVA + GSEA + ORA) started; OUT_ROOT = ", normalizePath(OUT_ROOT))

# ---- 3. Inputs (from the DEG script) -----------------------------------------------------
need <- c(file.path(D$in_meta, "metadata_primary_T2DM_vs_ND.csv"),
          file.path(D$in_expr, sprintf("T2DM_VST_%s_matrix.csv", EXPR_MATRIX)),
          file.path(D$in_deg, "T2DM_DEG_full.csv"), file.path(D$in_rank, "T2DM_ranked_all_genes_Wald_stat.csv"))
if (any(!file.exists(need))) stop("Missing DEG-script outputs:\n  ", paste(need[!file.exists(need)], collapse = "\n  "))
md  <- read.csv(need[1], stringsAsFactors = FALSE, check.names = FALSE)
ex  <- read.csv(need[2], stringsAsFactors = FALSE, check.names = FALSE)
deg <- read.csv(need[3], stringsAsFactors = FALSE, check.names = FALSE)
rk  <- read.csv(need[4], stringsAsFactors = FALSE, check.names = FALSE)

md <- md[md$group %in% c(CTRL, CASE), ]
if (!all(md$GSM %in% names(ex))) stop("Samples in metadata are missing from the expression matrix")
md$group <- factor(md$group, levels = c(CTRL, CASE))
md$batch <- factor(md$batch)
rownames(md) <- md$GSM
mat <- as.matrix(ex[, md$GSM]); storage.mode(mat) <- "double"
sym <- ex$symbol
ok  <- !is.na(sym) & nzchar(sym) & !grepl("^GeneID:", sym)
mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
o <- order(rowMeans(mat), decreasing = TRUE); mat <- mat[o, ]; sym <- sym[o]       # duplicate symbols: keep the row with the highest mean VST
dup <- duplicated(sym); mat <- mat[!dup, ]; rownames(mat) <- sym[!dup]
if (any(!is.finite(mat))) stop("Non-finite values in the expression matrix")
logmsg(sprintf("Expression: %d samples (%d %s, %d %s); %d genes after symbol mapping (%d rows without symbol dropped, %d duplicate symbols collapsed by highest mean)",
               ncol(mat), sum(md$group == CASE), CASE, sum(md$group == CTRL), CTRL, nrow(mat), sum(!ok), sum(dup)))
logmsg("Input matrix: T2DM_VST_", EXPR_MATRIX, "_matrix.csv (log2-scale VST; used as is, not re-transformed)")

tested <- deg[!is.na(deg$pvalue) & is.finite(deg$stat) & !is.na(deg$symbol) & nzchar(deg$symbol) & !grepl("^GeneID:", deg$symbol), ]  # tested, rankable rows with official symbols
tested <- tested[order(-abs(tested$stat)), ]
tested <- tested[!duplicated(tested$symbol), ]  # one canonical row per symbol, matching the GSEA tie/duplicate policy
if (!"DEG_primary" %in% names(tested)) stop("The DEG table lacks DEG_primary. Rerun Stage 00 using the strict primary DEG definition.")
tested$PRIMARY_DEG <- tested$DEG_primary %in% TRUE
expected_primary <- !is.na(tested$padj) & tested$padj < PADJ_CUT & is.finite(tested$log2FoldChange) & abs(tested$log2FoldChange) >= LFC_CUT
if (any(tested$PRIMARY_DEG != expected_primary)) stop("DEG_primary flags disagree with the required combined p-adjusted/fold-change rule. Rerun Stage 00 before pathway analysis.")
bg <- tested$symbol  # unique canonical symbols; same universe as the ORA gene lists
rk <- rk[!is.na(rk$stat) & is.finite(rk$stat) & !is.na(rk$symbol) & nzchar(rk$symbol) & !grepl("^GeneID:", rk$symbol), ]
rk <- rk[order(-abs(rk$stat)), ]; rk <- rk[!duplicated(rk$symbol), ]; rk <- rk[order(-rk$stat), ]   # duplicate rule: keep largest |Wald|
stats_v <- setNames(rk$stat, rk$symbol)
logmsg(sprintf("ORA background = %d tested genes with symbols; GSEA ranked list = %d genes (signed Wald statistic)", length(bg), length(stats_v)))

# ---- 4. Gene-set collections -------------------------------------------------------------------
read_gmt <- function(f) { L <- strsplit(readLines(f, warn = FALSE), "\t"); L <- L[lengths(L) >= 3]
  setNames(lapply(L, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])])), vapply(L, `[`, "", 1)) }
write_gmt <- function(sets, f) writeLines(vapply(names(sets), function(n) paste(c(n, "T2DM_pathway_script", sets[[n]]), collapse = "\t"), ""), f)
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
sets_ss   <- Map(function(s, cn) prep_sets(s, rownames(mat), lim(cn, SS_MIN), SS_MAX), raw_sets, names(raw_sets))
sets_gsea <- Map(function(s, cn) prep_sets(s, names(stats_v), lim(cn, GSEA_MIN), GSEA_MAX), raw_sets, names(raw_sets))
sets_ora  <- Map(function(s, cn) prep_sets(s, bg, lim(cn, ORA_MIN), ORA_MAX), raw_sets, names(raw_sets))
gs_sum <- data.frame(collection = names(raw_sets), source = unname(coll_src[names(raw_sets)]), sets_in_collection = lengths(raw_sets),
                     sets_ssGSEA = lengths(sets_ss), sets_GSEA = lengths(sets_gsea), sets_ORA = lengths(sets_ora),
                     size_limits_ssGSEA = vapply(names(raw_sets), function(cn) sprintf("%d-%d", lim(cn, SS_MIN), SS_MAX), ""),
                     size_limits_GSEA = vapply(names(raw_sets), function(cn) sprintf("%d-%d", lim(cn, GSEA_MIN), GSEA_MAX), ""),
                     size_limits_ORA = vapply(names(raw_sets), function(cn) sprintf("%d-%d", lim(cn, ORA_MIN), ORA_MAX), ""), row.names = NULL)
wcsv(gs_sum, D$gs, "genesets_summary.csv")
panel_cov <- data.frame(panel = names(IMMUNE_PANEL), genes_defined = lengths(IMMUNE_PANEL),
                        genes_in_expression = vapply(IMMUNE_PANEL, function(g) sum(g %in% rownames(mat)), 1L),
                        genes_missing = vapply(IMMUNE_PANEL, function(g) paste(setdiff(g, rownames(mat)), collapse = ";"), ""), row.names = NULL)
wcsv(panel_cov, D$gs, "immune_panel_gene_coverage.csv")
colls <- names(raw_sets)
cov_ann <- md[, c("group", "batch")]
cov_ann$group <- factor(group_labels[as.character(cov_ann$group)], levels = group_labels)
batch_pal <- setNames(viridisLite::viridis(nlevels(md$batch), end = 0.92), levels(md$batch))
ann_cols <- list(group = setNames(PAL_GROUP, group_labels), batch = batch_pal)
names(cov_ann) <- c("group", "batch")

# ---- 5. ssGSEA ------------------------------------------------------------------------------------
logmsg("ssGSEA started (per-collection scoring; scores are comparable across samples within a collection only)")
run_ssgsea <- function(m, sets) {
  if (exists("ssgseaParam", envir = asNamespace("GSVA"), inherits = FALSE)) {          # GSVA >= 1.50
    p <- GSVA::ssgseaParam(exprData = m, geneSets = sets, alpha = SS_ALPHA, normalize = TRUE)
    GSVA::gsva(p, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  } else GSVA::gsva(m, sets, method = "ssgsea", tau = SS_ALPHA, ssgsea.norm = TRUE, verbose = FALSE)   # older GSVA
}
score_mats <- list()
for (cn in colls) {
  logmsg(sprintf("  ssGSEA %s: %d sets", cn, length(sets_ss[[cn]])))
  sc <- run_ssgsea(mat, sets_ss[[cn]]); score_mats[[cn]] <- sc[, md$GSM, drop = FALSE]
}
compare_scores <- function(sc, formula_terms) {
  des <- model.matrix(as.formula(paste("~", paste(formula_terms, collapse = " + "))), md)
  if (qr(des)$rank < ncol(des)) return(NULL)
  fit <- limma::eBayes(limma::lmFit(sc, des)); cf <- paste0("group", CASE)
  tt <- limma::topTable(fit, coef = cf, number = Inf, sort.by = "none")
  data.frame(pathway = rownames(tt), mean_score_ND = rowMeans(sc[, md$group == CTRL, drop = FALSE]), mean_score_T2D = rowMeans(sc[, md$group == CASE, drop = FALSE]),
             score_diff_T2D_minus_ND = tt$logFC, t_statistic = tt$t, pvalue = tt$P.Value, row.names = NULL, stringsAsFactors = FALSE)
}
finish_cmp <- function(df, cn) {
  df$collection <- cn; df$n_genes_in_set <- lengths(sets_ss[[cn]])[df$pathway]
  df$padj_BH <- p.adjust(df$pvalue, "BH")
  df$direction <- ifelse(df$padj_BH < PADJ_CUT, ifelse(df$score_diff_T2D_minus_ND > 0, "Higher in T2D", "Lower in T2D"), "NS")
  df$immune_related <- is_immune(df$pathway, cn); df
}
ss_cmp <- do.call(rbind, lapply(colls, function(cn) finish_cmp(compare_scores(score_mats[[cn]], "group"), cn)))
ss_cmp$padj_BH_pooled <- p.adjust(ss_cmp$pvalue, "BH")
ss_cmp <- ss_cmp[, c("collection", "pathway", "n_genes_in_set", "mean_score_ND", "mean_score_T2D", "score_diff_T2D_minus_ND", "t_statistic", "pvalue",
                     "padj_BH", "padj_BH_pooled", "direction", "immune_related")]
ss_cmp <- ss_cmp[order(ss_cmp$collection, ss_cmp$pvalue), ]
ss_scores <- do.call(rbind, lapply(colls, function(cn) data.frame(collection = cn, pathway = rownames(score_mats[[cn]]), round(score_mats[[cn]], 5), check.names = FALSE)))
wcsv(ss_scores, D$ss_tab, "T2DM_ssGSEA_scores.csv")
wcsv(ss_cmp, D$ss_tab, "T2DM_ssGSEA_comparison.csv")
wcsv(ss_cmp[ss_cmp$padj_BH < PADJ_CUT & ss_cmp$immune_related, ], D$ss_tab, "T2DM_ssGSEA_comparison_immune_inflammatory_FDR05.csv")
# sensitivity: library-prep batch-adjusted model (only if estimable)
ss_sens <- do.call(rbind, lapply(colls, function(cn) { r <- compare_scores(score_mats[[cn]], c("batch", "group")); if (is.null(r)) NULL else finish_cmp(r, cn) }))
if (!is.null(ss_sens)) { ss_sens$padj_BH_pooled <- p.adjust(ss_sens$pvalue, "BH"); wcsv(ss_sens, D$ss_tab, "T2DM_ssGSEA_comparison_sensitivity_batch_adjusted.csv") } else logmsg("Batch-adjusted ssGSEA model not estimable: skipped")
for (cn in colls) { x <- ss_cmp[ss_cmp$collection == cn, ]
  logmsg(sprintf("  ssGSEA %-12s tested %5d | FDR<%g: %d higher / %d lower in T2D", cn, nrow(x), PADJ_CUT, sum(x$direction == "Higher in T2D"), sum(x$direction == "Lower in T2D"))) }

# ---- 5b. GSVA (same matrix, same gene sets, same comparison) --------------------------------------------
logmsg("GSVA started (", GSVA_KCDF, " kernel, maxDiff = ", GSVA_MAXDIFF, "; per collection; same sets as ssGSEA)")
run_gsva <- function(m, sets) {
  if (exists("gsvaParam", envir = asNamespace("GSVA"), inherits = FALSE)) {            # GSVA >= 1.50
    p <- GSVA::gsvaParam(exprData = m, geneSets = sets, minSize = 1, maxSize = Inf, kcdf = GSVA_KCDF, maxDiff = GSVA_MAXDIFF)
    GSVA::gsva(p, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  } else GSVA::gsva(m, sets, method = "gsva", kcdf = GSVA_KCDF, min.sz = 1, max.sz = Inf, mx.diff = GSVA_MAXDIFF, verbose = FALSE)   # older GSVA
}
gv_mats <- list()
for (cn in colls) {
  t0 <- Sys.time(); sc <- run_gsva(mat, sets_ss[[cn]]); gv_mats[[cn]] <- sc[, md$GSM, drop = FALSE]
  logmsg(sprintf("  GSVA %s: %d sets (%.1f min)", cn, length(sets_ss[[cn]]), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
gv_cmp <- do.call(rbind, lapply(colls, function(cn) finish_cmp(compare_scores(gv_mats[[cn]], "group"), cn)))
gv_cmp$padj_BH_pooled <- p.adjust(gv_cmp$pvalue, "BH")
gv_cmp <- gv_cmp[, c("collection", "pathway", "n_genes_in_set", "mean_score_ND", "mean_score_T2D", "score_diff_T2D_minus_ND", "t_statistic", "pvalue",
                     "padj_BH", "padj_BH_pooled", "direction", "immune_related")]
gv_cmp <- gv_cmp[order(gv_cmp$collection, gv_cmp$pvalue), ]
wcsv(do.call(rbind, lapply(colls, function(cn) data.frame(collection = cn, pathway = rownames(gv_mats[[cn]]), round(gv_mats[[cn]], 5), check.names = FALSE))), D$gv_tab, "T2DM_GSVA_scores.csv")
wcsv(gv_cmp, D$gv_tab, "T2DM_GSVA_comparison.csv")
wcsv(gv_cmp[gv_cmp$padj_BH < PADJ_CUT & gv_cmp$immune_related, ], D$gv_tab, "T2DM_GSVA_comparison_immune_inflammatory_FDR05.csv")
gv_sens <- do.call(rbind, lapply(colls, function(cn) { r <- compare_scores(gv_mats[[cn]], c("batch", "group")); if (is.null(r)) NULL else finish_cmp(r, cn) }))
if (!is.null(gv_sens)) { gv_sens$padj_BH_pooled <- p.adjust(gv_sens$pvalue, "BH"); wcsv(gv_sens, D$gv_tab, "T2DM_GSVA_comparison_sensitivity_batch_adjusted.csv") } else logmsg("Batch-adjusted GSVA model not estimable: skipped")
for (cn in colls) { x <- gv_cmp[gv_cmp$collection == cn, ]
  logmsg(sprintf("  GSVA   %-12s tested %5d | FDR<%g: %d higher / %d lower in T2D", cn, nrow(x), PADJ_CUT, sum(x$direction == "Higher in T2D"), sum(x$direction == "Lower in T2D"))) }

# ssGSEA-GSVA concordance (methodological consistency)
cg <- merge(ss_cmp[, c("collection", "pathway", "score_diff_T2D_minus_ND", "t_statistic", "padj_BH", "immune_related")],
            gv_cmp[, c("collection", "pathway", "score_diff_T2D_minus_ND", "t_statistic", "padj_BH")], by = c("collection", "pathway"), suffixes = c("_ssGSEA", "_GSVA"))
cg$significant_ssGSEA <- cg$padj_BH_ssGSEA < PADJ_CUT; cg$significant_GSVA <- cg$padj_BH_GSVA < PADJ_CUT
cg$concordance <- ifelse(cg$significant_ssGSEA & cg$significant_GSVA, ifelse(sign(cg$score_diff_T2D_minus_ND_ssGSEA) == sign(cg$score_diff_T2D_minus_ND_GSVA), "both significant, same direction", "both significant, opposite direction"),
                  ifelse(cg$significant_ssGSEA, "ssGSEA only", ifelse(cg$significant_GSVA, "GSVA only", "neither")))
cg <- cg[order(cg$collection, cg$padj_BH_GSVA), ]
wcsv(cg, D$gv_tab, "T2DM_ssGSEA_GSVA_concordance.csv")
wcsv(cg[cg$immune_related & cg$concordance != "neither", ], D$gv_tab, "T2DM_ssGSEA_GSVA_concordance_immune_inflammatory.csv")
cg_sum <- do.call(rbind, lapply(c(colls, "ALL"), function(cn) { x <- if (cn == "ALL") cg else cg[cg$collection == cn, ]
  data.frame(collection = cn, pathways_compared = nrow(x), both_same_direction = sum(x$concordance == "both significant, same direction"), both_opposite_direction = sum(x$concordance == "both significant, opposite direction"),
             ssGSEA_only = sum(x$concordance == "ssGSEA only"), GSVA_only = sum(x$concordance == "GSVA only"), neither = sum(x$concordance == "neither"),
             spearman_t_statistic = suppressWarnings(cor(x$t_statistic_ssGSEA, x$t_statistic_GSVA, method = "spearman")),
             immune_both_same_direction = sum(x$immune_related & x$concordance == "both significant, same direction")) }))
wcsv(cg_sum, D$gv_tab, "T2DM_ssGSEA_GSVA_concordance_summary.csv")
logmsg("ssGSEA-GSVA concordance (both FDR-significant, same direction / ssGSEA only / GSVA only; Spearman of t): ", paste(sprintf("%s %d/%d/%d (%.2f)", cg_sum$collection, cg_sum$both_same_direction, cg_sum$ssGSEA_only, cg_sum$GSVA_only, cg_sum$spearman_t_statistic), collapse = " | "))

# ssGSEA / GSVA figures (same layout for both scoring methods)
cap_ss <- sprintf("ssGSEA (GSVA package, alpha = %g) on %s VST; limma score ~ group; n = %d T2D, %d ND; BH within collection.", SS_ALPHA, EXPR_MATRIX, sum(md$group == CASE), sum(md$group == CTRL))
cap_gv <- sprintf("GSVA (%s kernel, maxDiff = %s) on %s VST; limma score ~ group; n = %d T2D, %d ND; BH within collection.", GSVA_KCDF, GSVA_MAXDIFF, EXPR_MATRIX, sum(md$group == CASE), sum(md$group == CTRL))
bar_plot <- function(d, xcol, xlab, title, caption, fillcol = "direction") {
  d$lab <- factor(pw_label(d$pathway), levels = unique(pw_label(d$pathway[order(d[[xcol]])])))
  ggplot(d, aes(.data[[xcol]], lab, fill = .data[[fillcol]])) + geom_col(width = 0.75) + geom_vline(xintercept = 0, linewidth = 0.4) +
    scale_fill_manual(values = PAL_DIR, name = NULL, drop = FALSE) + scale_y_discrete(labels = scales::label_wrap(55)) +
    labs(x = xlab, y = NULL, title = title, caption = caption) + theme_pub(10) + theme(legend.position = "bottom")
}
top_both <- function(d, n, order_col) { up <- d[d$direction == "Higher in T2D", ]; dn <- d[d$direction == "Lower in T2D", ]
  rbind(head(up[order(up[[order_col]]), ], n), head(dn[order(dn[[order_col]]), ], n)) }
score_figs <- function(cmp, mats, tag, label, dir, cap) {
  for (cn in colls) {
    x <- cmp[cmp$collection == cn & cmp$padj_BH < PADJ_CUT, ]
    if (!nrow(x)) { logmsg("  ", label, " ", cn, ": no FDR-significant pathway; figures skipped (tables retained)"); next }
    top <- if (cn == "Immune_panel") x else top_both(x, N_PLOT, "padj_BH")
    save_gg(bar_plot(top, "score_diff_T2D_minus_ND", sprintf("Mean %s score difference (T2D − ND)", label),
                     sprintf("%s: %s pathways altered in T2D islets", label, cn), paste0(sprintf("%d of %d tested pathways FDR < %g; showing up to %d per direction.\n", nrow(x), sum(cmp$collection == cn), PADJ_CUT, N_PLOT), cap)),
            paste0(tag, "01_bar_", cn), dir, 8.5, 1.6 + 0.24 * nrow(top))
    sel <- if (cn == "Immune_panel") x else top_both(x, N_HEATMAP, "padj_BH")
    if (nrow(sel) >= 2) {
      z <- t(scale(t(mats[[cn]][sel$pathway, md$GSM, drop = FALSE]))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
      arow <- data.frame(Direction = factor(sel$direction, levels = names(PAL_DIR)), row.names = sel$pathway)
      ph <- pheatmap::pheatmap(z, color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100), breaks = seq(-2.5, 2.5, length.out = 101),
                               annotation_col = cov_ann, annotation_row = arow, annotation_colors = c(ann_cols, list(Direction = PAL_DIR)),
                               labels_row = pw_label(sel$pathway), labels_col = md$label, clustering_method = "ward.D2", border_color = NA, fontsize = 8,
                               fontsize_row = 6.5, fontsize_col = 4.5, treeheight_row = 18, treeheight_col = 18,
                               main = sprintf("%s: significant %s pathways (row z-score)", cn, label), silent = TRUE)
      save_base(draw_gtable(ph), paste0(tag, "02_heatmap_", cn), dir, 9, 2.8 + 0.17 * nrow(sel))
    }
  }
}
score_figs(ss_cmp, score_mats, "SS", "ssGSEA", D$ss_fig, cap_ss); logmsg("ssGSEA figures written")
score_figs(gv_cmp, gv_mats, "GV", "GSVA", D$gv_fig, cap_gv); logmsg("GSVA figures written")
# ssGSEA vs GSVA agreement figure
if (nrow(cg)) {
  cg$cls <- factor(cg$concordance, levels = c("both significant, same direction", "both significant, opposite direction", "ssGSEA only", "GSVA only", "neither"))
  save_gg(ggplot(cg, aes(t_statistic_ssGSEA, t_statistic_GSVA, colour = cls)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    geom_point(size = 0.8, alpha = 0.7) + facet_wrap(~ collection, scales = "free", ncol = 3) +
    scale_colour_manual(values = c("#D55E00", "#CC79A7", "#E69F00", "#0072B2", "grey75"), name = NULL, drop = FALSE) + guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1), nrow = 2)) +
    labs(x = "ssGSEA limma t statistic (T2D vs ND)", y = "GSVA limma t statistic (T2D vs ND)", title = "ssGSEA vs GSVA pathway comparisons",
         subtitle = "Each point is a pathway; agreement indicates methodological consistency, not independent validation") + theme_pub(10) + theme(legend.position = "bottom"),
    "GV03_ssGSEA_vs_GSVA_concordance", D$gv_fig, 10, 6.4)
}

# ---- 6. GSEA (fgsea multilevel) -----------------------------------------------------------------------
logmsg(sprintf("GSEA (fgseaMultilevel) on %d ranked genes; set sizes %d-%d", length(stats_v), GSEA_MIN, GSEA_MAX))
gsea_list <- list()
for (cn in colls) {
  set.seed(SEED)
  r <- fgsea::fgseaMultilevel(pathways = sets_gsea[[cn]], stats = stats_v, minSize = lim(cn, GSEA_MIN), maxSize = GSEA_MAX, BPPARAM = BiocParallel::SerialParam())
  r <- as.data.frame(r); r$collection <- cn
  r$padj_BH <- p.adjust(r$pval, "BH")
  r$direction <- ifelse(!is.na(r$padj_BH) & r$padj_BH < PADJ_CUT, ifelse(r$NES > 0, "Higher in T2D", "Lower in T2D"), "NS")
  r$leading_edge_n <- lengths(r$leadingEdge); r$leading_edge <- vapply(r$leadingEdge, paste, "", collapse = ";")
  r$immune_related <- is_immune(r$pathway, cn); r$leadingEdge <- NULL
  gsea_list[[cn]] <- r
  logmsg(sprintf("  GSEA %-12s tested %5d | FDR<%g: %d positive NES (T2D) / %d negative NES (ND)", cn, nrow(r), PADJ_CUT, sum(r$direction == "Higher in T2D"), sum(r$direction == "Lower in T2D")))
}
gsea <- do.call(rbind, gsea_list); gsea$padj_BH_pooled <- p.adjust(gsea$pval, "BH")
gsea <- gsea[, c("collection", "pathway", "size", "ES", "NES", "pval", "padj_BH", "padj_BH_pooled", "log2err", "direction", "leading_edge_n", "leading_edge", "immune_related")]
gsea <- gsea[order(gsea$collection, gsea$pval), ]
wcsv(gsea, D$gsea_tab, "T2DM_GSEA_all_results.csv")
for (cn in colls) wcsv(gsea[gsea$collection == cn, ], D$gsea_tab, paste0("T2DM_GSEA_", cn, ".csv"))
wcsv(gsea[!is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT, ], D$gsea_tab, "T2DM_GSEA_FDR05.csv")
wcsv(gsea[!is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT & gsea$immune_related, ], D$gsea_tab, "T2DM_GSEA_immune_inflammatory_FDR05.csv")

cap_gs <- sprintf("fgsea multilevel on the full DESeq2 Wald-statistic ranking (%s genes); T2D vs ND; BH within collection.", format(length(stats_v), big.mark = ","))
for (cn in colls) {
  x <- gsea[gsea$collection == cn & !is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT, ]
  if (!nrow(x)) { logmsg("  GSEA ", cn, ": no FDR-significant pathway; figures skipped (full table retained for exploratory interpretation)"); next }
  top <- if (cn == "Immune_panel") x else top_both(x, N_PLOT, "padj_BH")
  save_gg(bar_plot(top, "NES", "Normalised enrichment score (NES; positive = higher in T2D)", sprintf("GSEA: %s pathways", cn),
                   paste0(sprintf("%d of %d tested pathways FDR < %g; showing up to %d per direction.\n", nrow(x), sum(gsea$collection == cn), PADJ_CUT, N_PLOT), cap_gs)),
          paste0("GSEA01_NES_bar_", cn), D$gsea_fig, 8.5, 1.6 + 0.24 * nrow(top))
}
curve_fig <- function(cn, name, n_each = 3) {
  x <- gsea[gsea$collection == cn & !is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT, ]; if (!nrow(x)) return(invisible(NULL))
  sel <- rbind(head(x[x$NES > 0, ][order(x$padj_BH[x$NES > 0]), ], n_each), head(x[x$NES < 0, ][order(x$padj_BH[x$NES < 0]), ], n_each))
  ps <- lapply(seq_len(nrow(sel)), function(i) fgsea::plotEnrichment(sets_gsea[[cn]][[sel$pathway[i]]], stats_v) +
    labs(title = pw_label(sel$pathway[i]), subtitle = sprintf("NES = %.2f, FDR = %.1e", sel$NES[i], sel$padj_BH[i]), x = "Rank", y = "Enrichment score") + theme_pub(9) +
    theme(plot.title = element_text(size = 8.5, face = "bold")))
  save_gg(wrap_plots(ps, ncol = 3) + plot_annotation(tag_levels = "A", title = sprintf("GSEA enrichment curves: %s", cn), caption = cap_gs, theme = theme_pub(10)),
          name, D$gsea_fig, 10.5, 1.2 + 2.6 * ceiling(nrow(sel) / 3))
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
ora <- do.call(rbind, ora_all); rownames(ora) <- NULL
ora <- ora[, c("deg_definition", "input_set", "collection", "pathway", "set_size", "overlap", "list_size", "background_size", "gene_ratio", "bg_ratio",
               "fold_enrichment", "odds_ratio", "pvalue", "padj_BH", "padj_BH_pooled", "significant", "immune_related", "genes")]
ora <- ora[order(ora$deg_definition, ora$input_set, ora$collection, ora$pvalue), ]
for (cn in colls) wcsv(ora[ora$collection == cn, ], D$ora_tab, paste0("T2DM_ORA_", cn, "_all_tested.csv"))
wcsv(ora[ora$significant, ], D$ora_tab, "T2DM_ORA_FDR05.csv")
wcsv(ora[ora$significant & ora$immune_related, ], D$ora_tab, "T2DM_ORA_immune_inflammatory_FDR05.csv")
for (def in ORA_DEG_DEFS) for (is_ in c("Up", "Down", "All")) { x <- ora[ora$deg_definition == def & ora$input_set == is_, ]
  if (nrow(x)) logmsg(sprintf("  ORA %-13s %-4s: %s", def, is_, paste(sprintf("%s %d/%d", unique(x$collection), vapply(unique(x$collection), function(cn) sum(x$significant[x$collection == cn]), 1L),
                                                                                  vapply(unique(x$collection), function(cn) sum(x$collection == cn), 1L)), collapse = " | "))) }

PRIM_DEF <- ORA_DEG_DEFS[1]
cap_o <- sprintf("Hypergeometric ORA; DEGs = %s; background = %s tested genes; BH within collection.", PRIM_DEF, format(length(bg), big.mark = ","))
for (cn in colls) {
  x <- ora[ora$deg_definition == PRIM_DEF & ora$collection == cn & ora$significant & ora$input_set %in% c("Up", "Down"), ]
  if (!nrow(x)) { logmsg("  ORA ", cn, ": no FDR-significant pathway in Up/Down lists; figure skipped"); next }
  x$panel <- factor(ifelse(x$input_set == "Up", "Up-regulated DEGs (higher in T2D)", "Down-regulated DEGs (lower in T2D)"),
                    levels = c("Up-regulated DEGs (higher in T2D)", "Down-regulated DEGs (lower in T2D)"))
  x <- do.call(rbind, lapply(split(x, x$panel), function(d) head(d[order(d$padj_BH, -d$fold_enrichment), ], N_PLOT)))
  x$lab <- pw_label(x$pathway); x$lab_f <- factor(paste(x$lab, x$panel, sep = "___"), levels = unique(paste(x$lab, x$panel, sep = "___")[order(x$panel, x$fold_enrichment)]))
  p <- ggplot(x, aes(fold_enrichment, lab_f, size = overlap, colour = -log10(padj_BH))) + geom_point() +
    facet_wrap(~ panel, ncol = 1, scales = "free_y", strip.position = "top") +
    scale_y_discrete(labels = function(v) scales::label_wrap(50)(sub("___.*$", "", v))) +
    scale_colour_viridis_c(option = "plasma", end = 0.9, name = expression(-log[10]~"(BH FDR)")) + scale_size_continuous(range = c(1.5, 6), name = "Overlap (genes)") +
    labs(x = "Fold enrichment (observed / expected overlap)", y = NULL, title = sprintf("ORA: %s pathways over-represented among T2D DEGs", cn),
         subtitle = sprintf("Up to %d most significant pathways per direction; DEG definition: %s", N_PLOT, PRIM_DEF), caption = cap_o) + theme_pub(10)
  save_gg(p, paste0("ORA01_dotplot_", cn), D$ora_fig, 8.5, 2.2 + 0.22 * nrow(x))
}
logmsg("ORA figures written")

# ---- 8. Cross-method summary -----------------------------------------------------------------------------
sm <- rbind(
  do.call(rbind, lapply(colls, function(cn) { x <- ss_cmp[ss_cmp$collection == cn, ]
    data.frame(method = "ssGSEA (limma)", analysis_set = "T2D vs ND", collection = cn, tested = nrow(x), FDR05_higher_in_T2D = sum(x$direction == "Higher in T2D"),
               FDR05_lower_in_T2D = sum(x$direction == "Lower in T2D"), FDR05_pooled = sum(x$padj_BH_pooled < PADJ_CUT), FDR05 = NA_integer_) })),
  do.call(rbind, lapply(colls, function(cn) { x <- gv_cmp[gv_cmp$collection == cn, ]
    data.frame(method = "GSVA (limma)", analysis_set = "T2D vs ND", collection = cn, tested = nrow(x), FDR05_higher_in_T2D = sum(x$direction == "Higher in T2D"),
               FDR05_lower_in_T2D = sum(x$direction == "Lower in T2D"), FDR05_pooled = sum(x$padj_BH_pooled < PADJ_CUT), FDR05 = NA_integer_) })),
  do.call(rbind, lapply(colls, function(cn) { x <- gsea[gsea$collection == cn, ]
    data.frame(method = "GSEA (fgsea multilevel)", analysis_set = "Wald-ranked genes", collection = cn, tested = nrow(x), FDR05_higher_in_T2D = sum(x$direction == "Higher in T2D"),
               FDR05_lower_in_T2D = sum(x$direction == "Lower in T2D"), FDR05_pooled = sum(!is.na(x$padj_BH_pooled) & x$padj_BH_pooled < PADJ_CUT), FDR05 = NA_integer_) })),
  do.call(rbind, lapply(split(ora, list(ora$deg_definition, ora$input_set, ora$collection), drop = TRUE), function(x)
    data.frame(method = "ORA (hypergeometric)", analysis_set = paste(x$deg_definition[1], x$input_set[1]), collection = x$collection[1], tested = nrow(x),
               FDR05_higher_in_T2D = NA_integer_, FDR05_lower_in_T2D = NA_integer_, FDR05_pooled = sum(x$padj_BH_pooled < PADJ_CUT & x$overlap > 0),
               FDR05 = sum(x$significant)))))
sm$FDR05[sm$method != "ORA (hypergeometric)"] <- (sm$FDR05_higher_in_T2D + sm$FDR05_lower_in_T2D)[sm$method != "ORA (hypergeometric)"]
rownames(sm) <- NULL; wcsv(sm, D$sum, "T2DM_pathway_analysis_summary.csv")

cc <- merge(ss_cmp[, c("collection", "pathway", "score_diff_T2D_minus_ND", "padj_BH", "immune_related")],
            gsea[, c("collection", "pathway", "NES", "padj_BH", "leading_edge_n")], by = c("collection", "pathway"), suffixes = c("_ssGSEA", "_GSEA"))
cc$significant_ssGSEA <- cc$padj_BH_ssGSEA < PADJ_CUT; cc$significant_GSEA <- !is.na(cc$padj_BH_GSEA) & cc$padj_BH_GSEA < PADJ_CUT
cc$concordance <- ifelse(cc$significant_ssGSEA & cc$significant_GSEA, ifelse(sign(cc$score_diff_T2D_minus_ND) == sign(cc$NES), "both significant, same direction", "both significant, opposite direction"),
                  ifelse(cc$significant_ssGSEA, "ssGSEA only", ifelse(cc$significant_GSEA, "GSEA only", "neither")))
wcsv(cc[order(cc$collection, cc$padj_BH_GSEA), ], D$sum, "T2DM_ssGSEA_GSEA_concordance.csv")
logmsg("ssGSEA-GSEA agreement (FDR-significant in both, same direction): ", paste(sprintf("%s %d", names(table(cc$collection[cc$concordance == "both significant, same direction"])),
       as.integer(table(cc$collection[cc$concordance == "both significant, same direction"]))), collapse = " | "))

# ---- 9. Reproducibility record ------------------------------------------------------------------------------
wcsv(data.frame(parameter = c("expression_matrix", "ssGSEA_alpha", "ssGSEA_normalize", "ssGSEA_set_size", "GSVA_kcdf", "GSVA_maxDiff", "GSVA_set_size", "GSEA_method", "GSEA_set_size", "GSEA_ranking", "ORA_set_size",
                              "ORA_DEG_definitions", "ORA_background", "padj_cutoff", "multiple_testing", "panel_min_size", "seed", "collections"),
                value = c(paste0("T2DM_VST_", EXPR_MATRIX, "_matrix.csv"), SS_ALPHA, "TRUE (GSVA package ssGSEA, per collection)", sprintf("%d-%d", SS_MIN, SS_MAX), GSVA_KCDF, GSVA_MAXDIFF, sprintf("%d-%d (same sets as ssGSEA)", SS_MIN, SS_MAX), "fgseaMultilevel (default eps)",
                          sprintf("%d-%d", GSEA_MIN, GSEA_MAX), "signed DESeq2 Wald statistic, duplicate symbols: largest |stat|", sprintf("%d-%d", ORA_MIN, ORA_MAX),
                          paste(ORA_DEG_DEFS, collapse = ","), sprintf("%d tested genes with symbols", length(bg)), PADJ_CUT, "BH within collection (+ pooled BH reported)", PANEL_MIN, SEED,
                          paste(sprintf("%s [%s]", colls, coll_src[colls]), collapse = "; "))), D$logs, "pathway_analysis_parameters.csv")
pk <- c(all_req, "msigdbr", "ragg", "BiocParallel")
wcsv(data.frame(package = unique(pk), version = vapply(unique(pk), function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", "")), D$logs, "pathway_package_versions.csv")
md5 <- tools::md5sum(need); wcsv(data.frame(file = sub(paste0("^", OUT_ROOT, "/?"), "", names(md5)), md5 = unname(md5)), D$logs, "pathway_input_checksums_md5.csv")
writeLines(capture.output(sessionInfo()), file.path(D$logs, "sessionInfo_pathway.txt"))
writeLines(c(paste0(basename(OUT_ROOT), "/ (new folders added by 03_T2DM_ssGSEA_GSEA_ORA.R)"),
  "  05_genesets/          gene sets used (.gmt per collection, incl. the curated immune panel), size summary, immune-panel gene coverage",
  "  06_ssGSEA/tables/     T2DM_ssGSEA_scores.csv, T2DM_ssGSEA_comparison.csv (+ immune subset, batch-adjusted sensitivity)",
  "  06_ssGSEA/figures/    SS01 bar plots, SS02 heatmaps of significant pathways (per collection)",
  "  12_GSVA/tables/       T2DM_GSVA_scores.csv, T2DM_GSVA_comparison.csv (+ immune subset, batch-adjusted sensitivity), T2DM_ssGSEA_GSVA_concordance(.csv, _summary, _immune_inflammatory)",
  "  12_GSVA/figures/      GV01 bar plots, GV02 heatmaps of significant pathways, GV03 ssGSEA vs GSVA agreement",
  "  07_GSEA/tables/       T2DM_GSEA_all_results.csv, per collection, FDR05, immune/inflammatory FDR05 (leading-edge genes included)",
  "  07_GSEA/figures/      GSEA01 NES bars, GSEA02 enrichment curves",
  "  08_ORA/tables/        T2DM_ORA_<collection>_all_tested.csv (all tested pathways, Up/Down/All, the combined primary DEG definition only), FDR05, immune subset",
  "  08_ORA/figures/       ORA01 dot plots",
  "  09_pathway_summary/   per-method counts, ssGSEA-GSEA concordance",
  "  04_logs/              pathway_run_log.txt, parameters, package versions, input checksums, sessionInfo"), file.path(OUT_ROOT, "README_pathway_outputs.txt"))
logmsg("Done. Outputs are in: ", normalizePath(OUT_ROOT))
