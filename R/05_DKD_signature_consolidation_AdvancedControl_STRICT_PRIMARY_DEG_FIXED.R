#!/usr/bin/env Rscript
# =============================================================================
# 05_DKD_signature_consolidation.R
# T2DM-DKD workflow | Stage 7: disease-specific signature consolidation, DKD arm (GSE142025, kidney biopsies)
# Integrates, WITHIN DKD only (no cross-disease comparison, no shared signature at this stage):
#   DEG (DESeq2) + ssGSEA + GSVA + ORA + GSEA + WGCNA, all for the PRIMARY contrast Advanced DKD vs control
# Reads ONLY outputs of the earlier DKD scripts:
#   02_DEG/tables/DKD_advanced_vs_control_full.csv (the only primary DEG contrast; early-DKD samples excluded by design)
#   03_sensitivity/tables/DKD_advanced_vs_control_full_S1_*, _S4_*.csv (optional diagnostic sensitivity columns)
#   06_ssGSEA/tables/advanced_vs_control/DKD_advanced_vs_control_ssGSEA_comparison.csv
#   12_GSVA/tables/advanced_vs_control/DKD_advanced_vs_control_GSVA_comparison.csv   (optional)
#   07_GSEA/tables/advanced_vs_control/DKD_advanced_vs_control_GSEA_all_results.csv
#   08_ORA/tables/advanced_vs_control/DKD_advanced_vs_control_ORA_FDR05.csv
#   10_WGCNA/tables/DKD_WGCNA_gene_module_membership_all_genes.csv, DKD_WGCNA_module_summary.csv,
#                   DKD_WGCNA_module_immune_category_enrichment.csv
#   05_genesets/*.gmt (Hallmark, Reactome, KEGG, GO_BP, Immune_panel)
#
# Gene-level evidence matrix (workflow 10.1) and tiers:
#   Tier 1  DEG-supported immune signature : immune/inflammation-related gene passing BOTH BH-adjusted p < 0.05 AND |log2FC| >= 0.58
#   Tier 2  Convergent gene evidence       : Tier 1 gene + (a) BH-adjusted-significant, direction-concordant immune pathway support
#                                            (GSEA leading edge, ORA overlap; ssGSEA/GSVA membership optional, see PATHWAY_METHODS) or
#                                            (b) membership (kME >= MODULE_KME_T2) of an FDR-associated immune-enriched,
#                                            not-unstable WGCNA module
#   Tier 3  Network-supported candidate    : gene in such a WGCNA module with kME >= HUB_KME, not Tier 1/2 (DEG status not required)
#   Pathway-level findings are reported in separate tables and never promote their constituent genes to a tier.
#   "Immune-related gene" = member of the a-priori curated immune panel, or (rule "core", default) of >= 1 immune/inflammatory-
#   annotated set in Hallmark / Reactome / KEGG (rule "broad" adds GO:BP, rule "panel" = curated panel only). The evidence class is recorded.
# DKD-specific additions (columns and flags only; the tier definitions are unchanged):
#   * Suffix sensitivity: the sample-title suffix is unexplained and is NOT established as a technical batch.
#     S1 (~ suffix + group) is a diagnostic sensitivity model; S4 restricts to the shared suffix-A stratum (only 2 controls).
#     "S1_sensitivity_concordant" means the gene passes BOTH primary DEG criteria in S1 and has the primary direction. It does not rule out a batch effect.
#     Effect sizes and primary DEG calls come from the unadjusted two-group primary model.
#   * No early-DKD contrasts are generated or used in this branch; all evidence tiers are defined on
#     the advanced-DKD-vs-control primary contrast only.
#   * The DKD WGCNA network is exploratory and uses only the 30 advanced-DKD/control samples.
# Dysregulated inflammation / immune signatures: category-, panel-, pathway-, module- and gene-level summaries.

# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
.args    <- commandArgs(trailingOnly = TRUE)
OUT_ROOT <- if (length(.args) >= 1) .args[1] else "DKD_AdvancedControl_Results_Run01"
req <- c("ggplot2", "patchwork", "scales", "viridisLite")
miss <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Missing packages: ", paste(miss, collapse = ", "), "\nInstall with: install.packages(c(", paste(sprintf('"%s"', miss), collapse = ", "), "))")
has_ragg <- requireNamespace("ragg", quietly = TRUE)
if (.Platform$OS.type == "unix")
  for (lc in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

# ---- 1. Configuration -----------------------------------------------------------
PRIMARY_TAG <- "advanced_vs_control"   # primary DKD contrast: every tier is defined on this contrast
LAB <- "Advanced DKD"                  # numerator group of the primary contrast
UPL <- paste("Up in", LAB); DNL <- paste("Down in", LAB); HIL <- paste("Higher in", LAB); LOL <- paste("Lower in", LAB)
PADJ_CUT        <- 0.05            # BH criterion everywhere
LFC_CUT         <- 0.58            # required effect-size criterion for every primary DEG flag
PRIMARY_DEF     <- "PRIMARY_DEG"  # The only gene list used by ORA and gene evidence: padj < 0.05 AND |log2FC| >= 0.58
IMMUNE_GENE_RULE <- "core"         # "core": curated panel OR immune-annotated set in Hallmark/KEGG/Reactome; "broad": also GO:BP; "panel": curated panel only
MODULE_KME_T2   <- 0.50            # Tier 2: minimum kME for module support of a Tier 1 gene
HUB_KME         <- 0.70            # Tier 3: minimum kME ("meaningful module membership"); same value as the WGCNA hub rule
STRICT_STABLE_ONLY <- FALSE        # TRUE: only modules classed Stable (not Moderate) support Tier 2/3
REQUIRE_STABLE_MODULES <- TRUE     # TRUE: modules classed Unstable in the WGCNA stability analysis do not support Tier 2/3
PATHWAY_METHODS <- c("GSEA", "ORA")                   # methods whose gene-specific output gives pathway support to a Tier 1 gene (leading edge / overlap);
                                                           # add "ssGSEA", "GSVA" to also count mere membership of a significant set (less specific; still reported as columns)
N_HEAT_GENES    <- 40              # genes in the evidence-matrix figure
N_LABEL         <- 15              # labelled genes in the volcano
FIG_DPI <- 600
FIG_FORMATS <- c("png", "pdf")
GMT_FILES <- c(Hallmark = "Hallmark.gmt", Reactome = "Reactome.gmt", KEGG = "KEGG.gmt", GO_BP = "GO_BP.gmt", Immune_panel = "Immune_panel.gmt")
# Token-aware matching: cell-type words are anchored on "_" boundaries, so that e.g. T_CELL does not match FAT_CELL, HOST_CELL, DEPENDENT_CELL or CREST_CELL
IMMUNE_REGEX <- paste0("IMMUN|INFLAM|CYTOKINE|CHEMOKINE|INTERLEUKIN|INTERFERON|LEUKOCYTE|LYMPHOCYTE|(^|_)T_CELLS?(_|$)|(^|_)B_CELLS?(_|$)|(^|_)NK_CELLS?(_|$)|NATURAL_KILLER|MYELOID|",
  "MACROPHAGE|MONOCYTE|NEUTROPHIL|(^|_)MAST_CELLS?(_|$)|DENDRITIC|ANTIGEN|(^|_)MHC(_|$)|COMPLEMENT|NFKB|NF_KB|(^|_)TNF|TOLL_LIKE|INNATE|ADAPTIVE_IMMUNE|PHAGOCYT|ALLOGRAFT|",
  "INFLAMMASOME|JAK_STAT|(^|_)IL[0-9]+|DEFENSE_RESPONSE|HEMATOPOIETIC_CELL|(^|_)CD4(_|$)|(^|_)CD8(_|$)|FC_GAMMA|FC_EPSILON|",
  "RECEPTOR_SIGNALING_IN_IMMUNE|AUTOIMMUNE|RHEUMATOID|GRAFT_VERSUS")
IMMUNE_CATS <- c(Inflammatory_response = "INFLAM|ACUTE_PHASE|DEFENSE_RESPONSE",
                 Cytokine_chemokine = "CYTOKINE|CHEMOKINE|INTERLEUKIN|(^|_)IL[0-9]+|JAK_STAT",
                 Complement_innate_immunity = "COMPLEMENT|INNATE|TOLL_LIKE|INFLAMMASOME|PHAGOCYT|PATTERN_RECOGNITION",
                 Antigen_presentation = "ANTIGEN|(^|_)MHC(_|$)|(^|_)HLA",
                 Leukocyte_activation = "LEUKOCYTE|LYMPHOCYTE|MYELOID|NEUTROPHIL|MONOCYTE|MACROPHAGE|(^|_)MAST_CELLS?(_|$)|DENDRITIC|(^|_)NK_CELLS?(_|$)|NATURAL_KILLER|HEMATOPOIETIC",
                 Interferon_response = "INTERFERON|_IFN|IFN_",
                 NFkB_TNF = "NFKB|NF_KB|TNF",
                 Adaptive_immune = "ADAPTIVE_IMMUNE|(^|_)T_CELLS?(_|$)|(^|_)B_CELLS?(_|$)|IMMUNOGLOBULIN|ANTIGEN_RECEPTOR|(^|_)CD4(_|$)|(^|_)CD8(_|$)")
PANEL_CAT <- c(Panel_Cytokines_Interleukins = "Cytokine_chemokine", Panel_Chemokines_Receptors = "Cytokine_chemokine", Panel_Complement = "Complement_innate_immunity",
               Panel_TNF_NFkB_signalling = "NFkB_TNF", Panel_Interferon_response = "Interferon_response", Panel_Antigen_presentation = "Antigen_presentation",
               Panel_Innate_sensing_inflammasome = "Complement_innate_immunity", Panel_Leukocyte_activation = "Leukocyte_activation",
               Panel_Adaptive_T_cell = "Adaptive_immune", Panel_Adaptive_B_cell_Ig = "Adaptive_immune", Panel_Acute_phase_inflammatory_mediators = "Inflammatory_response")
ARM <- c(Complement_innate_immunity = "innate", Adaptive_immune = "adaptive", Antigen_presentation = "adaptive", Inflammatory_response = "inflammatory",
         Cytokine_chemokine = "inflammatory", NFkB_TNF = "inflammatory", Interferon_response = "inflammatory", Leukocyte_activation = "general immune")

# ---- 2. Folders, logging, plotting helpers ----------------------------------------
if (!dir.exists(OUT_ROOT)) stop("OUT_ROOT '", OUT_ROOT, "' not found. Pass the output folder of the DKD scripts.")
D <- list(deg = file.path(OUT_ROOT, "02_DEG", "tables"), sens = file.path(OUT_ROOT, "03_sensitivity", "tables"),
          ss = file.path(OUT_ROOT, "06_ssGSEA", "tables", PRIMARY_TAG), gsea = file.path(OUT_ROOT, "07_GSEA", "tables", PRIMARY_TAG),
          ora = file.path(OUT_ROOT, "08_ORA", "tables", PRIMARY_TAG), gv = file.path(OUT_ROOT, "12_GSVA", "tables", PRIMARY_TAG),
          wg = file.path(OUT_ROOT, "10_WGCNA", "tables"), gs = file.path(OUT_ROOT, "05_genesets"),
          tab = file.path(OUT_ROOT, "11_signature", "tables"), fig = file.path(OUT_ROOT, "11_signature", "figures"), logs = file.path(OUT_ROOT, "04_logs"))
invisible(lapply(D[c("tab", "fig", "logs")], dir.create, recursive = TRUE, showWarnings = FALSE))
LOG_FILE <- file.path(D$logs, "signature_run_log.txt"); if (file.exists(LOG_FILE)) invisible(file.remove(LOG_FILE))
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
PAL_DIR <- setNames(c("#D55E00", "#0072B2"), c(HIL, LOL))
PAL_TIER <- c(`Tier 1` = "#E69F00", `Tier 2` = "#D55E00", `Tier 3` = "#009E73")
is_immune <- function(x, coll) grepl(IMMUNE_REGEX, toupper(x)) | coll == "Immune_panel"
pw_label <- function(x) { l <- gsub("_", " ", sub("^(HALLMARK|REACTOME|KEGG|GOBP|GO)_", "", x))
  ifelse(grepl("^HALLMARK_", x), l, paste0(toupper(substr(l, 1, 1)), tolower(substring(l, 2)))) }
logmsg("DKD signature consolidation started (primary contrast: ", PRIMARY_TAG, "); OUT_ROOT = ", normalizePath(OUT_ROOT))

# ---- 3. Inputs --------------------------------------------------------------------------------
rd <- function(f) read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
need <- c(deg = file.path(D$deg, sprintf("DKD_%s_full.csv", PRIMARY_TAG)), ss = file.path(D$ss, sprintf("DKD_%s_ssGSEA_comparison.csv", PRIMARY_TAG)),
          gsea = file.path(D$gsea, sprintf("DKD_%s_GSEA_all_results.csv", PRIMARY_TAG)), ora = file.path(D$ora, sprintf("DKD_%s_ORA_FDR05.csv", PRIMARY_TAG)),
          wg_gene = file.path(D$wg, "DKD_WGCNA_gene_module_membership_all_genes.csv"), wg_mod = file.path(D$wg, "DKD_WGCNA_module_summary.csv"),
          wg_cat = file.path(D$wg, "DKD_WGCNA_module_immune_category_enrichment.csv"))
gmt_f <- file.path(D$gs, GMT_FILES)
if (any(!file.exists(c(need, gmt_f)))) stop("Missing inputs (run scripts 00_02, 03 and 04 first):\n  ", paste(c(need, gmt_f)[!file.exists(c(need, gmt_f))], collapse = "\n  "))
deg <- rd(need["deg"]); ss <- rd(need["ss"]); gsea <- rd(need["gsea"]); ora <- rd(need["ora"])
wg <- rd(need["wg_gene"]); wm <- rd(need["wg_mod"]); wcat <- rd(need["wg_cat"])
chk_cols <- function(x, nm, req, opt = character(0)) {
  m <- setdiff(req, names(x)); if (length(m)) stop("Input '", nm, "' lacks required column(s): ", paste(m, collapse = ", "), "\nColumns present: ", paste(names(x), collapse = ", "))
  for (o in setdiff(opt, names(x))) { logmsg("NOTE: optional column '", o, "' not found in ", nm, "; filled with NA"); x[[o]] <- NA }
  x }
deg  <- chk_cols(deg, "DEG table", c("GeneID", "symbol", "log2FoldChange", "stat", "pvalue", "padj", "DEG_primary"), c("gene_name", "gene_type", "baseMean", "lfcSE"))
ss   <- chk_cols(ss, "ssGSEA comparison", c("collection", "pathway", "score_diff", "padj_BH"), "padj_BH_pooled")
gsea <- chk_cols(gsea, "GSEA results", c("collection", "pathway", "NES", "padj_BH", "leading_edge"), c("padj_BH_pooled", "leading_edge_n"))
ora  <- chk_cols(ora, "ORA FDR05 table", c("deg_definition", "input_set", "collection", "pathway", "padj_BH", "genes", "significant"), "fold_enrichment")
wg   <- chk_cols(wg, "WGCNA gene table", c("gene", "module", "kME_own", "kWithin", "hub_candidate", "hub_tier"), c("module_cor_advanced", "module_padj_BH", "GS_advanced", "GS_advanced_padj_BH"))
wm   <- chk_cols(wm, "WGCNA module summary", c("module", "padj_BH", "immune_inflammatory_module", "stability", "priority_module"), c("best_immune_set"))
wcat <- chk_cols(wcat, "WGCNA immune-category table", c("module", "category", "category_supported"))
read_gmt <- function(f) { L <- strsplit(readLines(f, warn = FALSE), "\t"); L <- L[lengths(L) >= 3]
  setNames(lapply(L, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])])), vapply(L, `[`, "", 1)) }
raw_sets <- setNames(lapply(gmt_f, read_gmt), names(GMT_FILES))
panels <- raw_sets$Immune_panel
# optional GSVA table
gv <- NULL
gv_f <- file.path(D$gv, sprintf("DKD_%s_GSVA_comparison.csv", PRIMARY_TAG)); gv_f <- gv_f[file.exists(gv_f)]

if (length(gv_f)) { g0 <- rd(gv_f[1]); dc <- grep("^score_diff|diff", names(g0), value = TRUE)[1]
  if (all(c("collection", "pathway", "padj_BH") %in% names(g0)) && !is.na(dc)) { gv <- g0; gv$score_diff <- gv[[dc]]; if (!"immune_related" %in% names(gv)) gv$immune_related <- is_immune(gv$pathway, gv$collection)
    if (!"padj_BH_pooled" %in% names(gv)) gv$padj_BH_pooled <- NA_real_; logmsg("GSVA table found and used: ", basename(gv_f[1])) } else logmsg("GSVA file ", basename(gv_f[1]), " lacks the expected columns; GSVA skipped") }
if (is.null(gv)) logmsg("No GSVA comparison table found: GSVA evidence is left out (run 03_DKD_ssGSEA_GSEA_ORA.R, then rerun this script, to include it)")
METHODS <- c("ssGSEA", if (!is.null(gv)) "GSVA", "GSEA", "ORA")
PATHWAY_METHODS <- intersect(PATHWAY_METHODS, METHODS)

deg <- deg[!is.na(deg$symbol) & nzchar(deg$symbol) & !grepl("^GeneID:", deg$symbol), ]; deg <- deg[order(-abs(deg$stat)), ]; deg <- deg[!duplicated(deg$symbol), ]
expected_primary <- !is.na(deg$padj) & deg$padj < PADJ_CUT & is.finite(deg$log2FoldChange) & abs(deg$log2FoldChange) >= LFC_CUT
provided_primary <- as.logical(deg$DEG_primary)
if (anyNA(provided_primary) || any(provided_primary != expected_primary)) stop("The DEG_primary flag in the Stage 00 output does not match the required combined rule. Rerun the updated Stage 00 script.")
deg$DEG_primary <- expected_primary; deg$DEG_primary_strict <- expected_primary; genes <- deg$symbol
if (mean(deg$DEG_primary) > 0.50) logmsg(sprintf("QC NOTE: %.1f%% of tested genes pass the combined primary DEG definition; inspect sample QC/design and biological context", 100 * mean(deg$DEG_primary)))
lfc <- setNames(deg$log2FoldChange, deg$symbol)
logmsg(sprintf("Gene universe: %d tested genes with symbols; %d primary DEGs (padj < %g AND |log2FC| >= %.2f: %d up / %d down)", nrow(deg), sum(deg$DEG_primary), PADJ_CUT, LFC_CUT,
               sum(deg$DEG_primary & deg$log2FoldChange > 0), sum(deg$DEG_primary & deg$log2FoldChange < 0)))


# ---- 3b. Suffix-sensitivity and secondary-contrast columns (context only; tiers are defined on the primary contrast) ------------
rd_opt <- function(f) if (file.exists(f)) { x <- rd(f); x$GeneID <- as.character(x$GeneID); x } else NULL
sx_files <- c(S1 = file.path(D$sens, sprintf("DKD_%s_full_S1_suffix_adjusted.csv", PRIMARY_TAG)),
              S4 = file.path(D$sens, sprintf("DKD_%s_full_S4_suffix_matched_%s.csv", PRIMARY_TAG, PRIMARY_TAG)))
# No early-DKD contrasts are produced in this primary analysis.
sec_files <- character(0)
gid <- as.character(deg$GeneID); SX <- data.frame(row.names = seq_len(nrow(deg)))
for (nm in names(sx_files)) {
  x <- rd_opt(sx_files[[nm]])
  if (is.null(x)) { logmsg("Sensitivity table not found (", nm, "): ", basename(sx_files[[nm]]), "; its columns are left out"); next }
  ii <- match(gid, x$GeneID); hit <- !is.na(ii)
  sens_lfc <- sens_padj <- rep(NA_real_, length(gid))
  sens_lfc[hit] <- x$log2FoldChange[ii[hit]]; sens_padj[hit] <- x$padj[ii[hit]]
  evaluable <- hit & !is.na(sens_padj) & is.finite(sens_lfc) & is.finite(deg$log2FoldChange)
  sig_same <- rep(NA, length(gid))
  sig_same[evaluable] <- sens_padj[evaluable] < PADJ_CUT & abs(sens_lfc[evaluable]) >= LFC_CUT & sign(sens_lfc[evaluable]) == sign(deg$log2FoldChange[evaluable])
  SX[[paste0(nm, "_log2FC")]] <- sens_lfc; SX[[paste0(nm, "_padj")]] <- sens_padj
  # NA means not assessable (gene absent from the filtered model or no usable adjusted p-value), not a failed sensitivity result.
  SX[[paste0(nm, "_sig_same_direction")]] <- sig_same
}
sg_cols <- grep("_sig_same_direction$", names(SX), value = TRUE)
if (length(sg_cols)) {
  SX$n_sensitivity_models_evaluable <- rowSums(!is.na(SX[, sg_cols, drop = FALSE]))
  SX$n_sensitivity_models_supported <- ifelse(SX$n_sensitivity_models_evaluable > 0L,
    rowSums(SX[, sg_cols, drop = FALSE], na.rm = TRUE), NA_integer_)
} else {
  SX$n_sensitivity_models_evaluable <- NA_integer_; SX$n_sensitivity_models_supported <- NA_integer_
}
SX$S1_sensitivity_concordant <- if ("S1_sig_same_direction" %in% names(SX)) SX$S1_sig_same_direction else NA
# Secondary early-DKD contrast columns are intentionally omitted in this advanced-control-only run.
logmsg("No early-DKD contrast/context columns added; primary evidence is advanced DKD vs control only.")
logmsg(sprintf("Primary DEGs also pass both criteria in the same direction in S1 suffix-adjusted sensitivity: %s; S4 suffix-matched subset: %s",
               if ("S1_sig_same_direction" %in% names(SX)) sum(SX$S1_sig_same_direction & deg$DEG_primary, na.rm = TRUE) else "not evaluable",
               if ("S4_sig_same_direction" %in% names(SX)) sum(SX$S4_sig_same_direction & deg$DEG_primary, na.rm = TRUE) else "not evaluable"))

# ---- 4. Immune / inflammatory gene annotation -------------------------------------------------------
db_cols <- c("Hallmark", "Reactome", "KEGG", "GO_BP")
n_db <- setNames(integer(length(genes)), genes)
use_cols <- if (IMMUNE_GENE_RULE == "broad") db_cols else setdiff(db_cols, "GO_BP")
for (cn in use_cols) { nm <- names(raw_sets[[cn]]); fl <- raw_sets[[cn]][grepl(IMMUNE_REGEX, toupper(nm))]
  tb <- table(unlist(lapply(fl, unique))); gg <- intersect(names(tb), genes); n_db[gg] <- n_db[gg] + as.integer(tb[gg]) }
gene_cat <- sapply(names(IMMUNE_CATS), function(ct) { s <- character(0)
  for (cn in use_cols) { nm <- names(raw_sets[[cn]]); s <- c(s, unlist(raw_sets[[cn]][grepl(IMMUNE_CATS[[ct]], toupper(nm))])) }
  pn <- names(PANEL_CAT)[PANEL_CAT == ct]; s <- c(s, unlist(panels[intersect(pn, names(panels))])); genes %in% s })
rownames(gene_cat) <- genes
panel_of <- vapply(genes, function(g) paste(names(panels)[vapply(panels, function(s) g %in% s, TRUE)], collapse = ";"), "")
in_panel <- nzchar(panel_of)
immune_gene <- if (IMMUNE_GENE_RULE == "panel") in_panel else (in_panel | n_db > 0)   # n_db counts GO:BP sets only under rule "broad"
imm_class <- ifelse(in_panel, "Curated immune panel", ifelse(n_db > 0, "Database annotation only", NA))
cats_txt <- apply(gene_cat, 1, function(r) paste(names(IMMUNE_CATS)[r], collapse = ";"))
arm_txt <- apply(gene_cat, 1, function(r) paste(unique(ARM[names(IMMUNE_CATS)[r]]), collapse = ";"))
logmsg(sprintf("Immune-related genes (rule '%s'): %d of %d tested (curated panel %d; database annotation only %d)", IMMUNE_GENE_RULE, sum(immune_gene), length(genes), sum(in_panel), sum(!in_panel & n_db > 0)))

# ---- 5. Pathway-level evidence (kept separate from the gene tiers) ----------------------------------------
key <- function(cn, pw) paste(cn, pw, sep = "\t")
ss$key <- key(ss$collection, ss$pathway); gsea$key <- key(gsea$collection, gsea$pathway); if (!is.null(gv)) gv$key <- key(gv$collection, gv$pathway)
ora_p <- ora[ora$deg_definition == PRIMARY_DEF & ora$significant %in% TRUE, ]; ora_p$key <- key(ora_p$collection, ora_p$pathway)
sig_ss   <- ss[!is.na(ss$padj_BH) & ss$padj_BH < PADJ_CUT, ]
sig_gsea <- gsea[!is.na(gsea$padj_BH) & gsea$padj_BH < PADJ_CUT, ]
sig_gv   <- if (!is.null(gv)) gv[!is.na(gv$padj_BH) & gv$padj_BH < PADJ_CUT, ] else NULL
all_keys <- unique(c(sig_ss$key, sig_gsea$key, sig_gv$key, ora_p$key))
pe <- data.frame(key = all_keys, stringsAsFactors = FALSE); sp <- strsplit(pe$key, "\t", fixed = TRUE); pe$collection <- vapply(sp, `[`, "", 1); pe$pathway <- vapply(sp, `[`, "", 2)
pe$immune_related <- is_immune(pe$pathway, pe$collection)
dsig <- genes[deg$DEG_primary]; upg <- genes[deg$DEG_primary & deg$log2FoldChange > 0]; dng <- genes[deg$DEG_primary & deg$log2FoldChange < 0]
pe$n_genes_tested <- mapply(function(cn, pw) length(intersect(raw_sets[[cn]][[pw]], genes)), pe$collection, pe$pathway)
pe$n_DEG_up   <- mapply(function(cn, pw) length(intersect(raw_sets[[cn]][[pw]], upg)), pe$collection, pe$pathway)
pe$n_DEG_down <- mapply(function(cn, pw) length(intersect(raw_sets[[cn]][[pw]], dng)), pe$collection, pe$pathway)
m1 <- match(pe$key, ss$key); pe$ssGSEA_score_diff <- ss$score_diff[m1]; pe$ssGSEA_padj <- ss$padj_BH[m1]; pe$ssGSEA_padj_pooled <- ss$padj_BH_pooled[m1]
if (!is.null(gv)) { m2 <- match(pe$key, gv$key); pe$GSVA_score_diff <- gv$score_diff[m2]; pe$GSVA_padj <- gv$padj_BH[m2]; pe$GSVA_padj_pooled <- gv$padj_BH_pooled[m2] }
m3 <- match(pe$key, gsea$key); pe$GSEA_NES <- gsea$NES[m3]; pe$GSEA_padj <- gsea$padj_BH[m3]; pe$GSEA_padj_pooled <- gsea$padj_BH_pooled[m3]; pe$GSEA_leading_edge_n <- gsea$leading_edge_n[m3]
for (is_ in c("Up", "Down", "All")) { x <- ora_p[ora_p$input_set == is_, ]; mm <- match(pe$key, x$key)
  pe[[paste0("ORA_", is_, "_padj")]] <- x$padj_BH[mm]; pe[[paste0("ORA_", is_, "_fold_enrichment")]] <- x$fold_enrichment[mm]; pe[[paste0("ORA_", is_, "_overlap")]] <- x$overlap[mm] }
pe$sig_ssGSEA <- !is.na(pe$ssGSEA_padj) & pe$ssGSEA_padj < PADJ_CUT
pe$sig_GSVA   <- if (!is.null(gv)) !is.na(pe$GSVA_padj) & pe$GSVA_padj < PADJ_CUT else FALSE
pe$sig_GSEA   <- !is.na(pe$GSEA_padj) & pe$GSEA_padj < PADJ_CUT
pe$sig_ORA    <- (!is.na(pe$ORA_Up_padj) & pe$ORA_Up_padj < PADJ_CUT) | (!is.na(pe$ORA_Down_padj) & pe$ORA_Down_padj < PADJ_CUT) | (!is.na(pe$ORA_All_padj) & pe$ORA_All_padj < PADJ_CUT)
sg <- function(x) ifelse(is.na(x), 0, sign(x))
sc <- cbind(ssGSEA = ifelse(pe$sig_ssGSEA, sg(pe$ssGSEA_score_diff), 0), GSVA = if (!is.null(gv)) ifelse(pe$sig_GSVA, sg(pe$GSVA_score_diff), 0) else 0,
            GSEA = ifelse(pe$sig_GSEA, sg(pe$GSEA_NES), 0), ORA = ifelse(!is.na(pe$ORA_Up_padj) & pe$ORA_Up_padj < PADJ_CUT, 1, 0) - ifelse(!is.na(pe$ORA_Down_padj) & pe$ORA_Down_padj < PADJ_CUT, 1, 0))
pe$n_methods_significant <- pe$sig_ssGSEA + pe$sig_GSVA + pe$sig_GSEA + pe$sig_ORA
pe$methods_significant <- apply(cbind(ifelse(pe$sig_ssGSEA, "ssGSEA", ""), ifelse(pe$sig_GSVA, "GSVA", ""), ifelse(pe$sig_GSEA, "GSEA", ""), ifelse(pe$sig_ORA, "ORA", "")), 1, function(r) paste(r[nzchar(r)], collapse = ";"))
pe$direction_consensus <- ifelse(rowSums(sc > 0) > 0 & rowSums(sc < 0) == 0, HIL, ifelse(rowSums(sc < 0) > 0 & rowSums(sc > 0) == 0, LOL, ifelse(rowSums(sc != 0) == 0, "ORA All-list only (no direction)", "Mixed")))
pe$evidence_level <- ifelse(pe$n_methods_significant >= 3, "Multi-method (>= 3)", ifelse(pe$n_methods_significant == 2, "Two methods", "Single method"))
pe$min_padj <- apply(cbind(if (!is.null(gv)) pe$GSVA_padj, pe$ssGSEA_padj, pe$GSEA_padj, pe$ORA_Up_padj, pe$ORA_Down_padj, pe$ORA_All_padj), 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE))
pe <- pe[order(-pe$n_methods_significant, pe$min_padj), ]; pe$key <- NULL
wcsv(pe, D$tab, "DKD_pathway_evidence_all_significant.csv")
pei <- pe[pe$immune_related, ]; wcsv(pei, D$tab, "DKD_immune_inflammatory_pathway_findings.csv")
logmsg(sprintf("Pathways significant in >= 1 method: %d (immune/inflammatory %d); immune pathways by number of methods: %s", nrow(pe), nrow(pei),
               paste(sprintf("%s = %d", names(table(pei$n_methods_significant)), as.integer(table(pei$n_methods_significant))), collapse = ", ")))
for (m in METHODS) { col <- paste0("sig_", m); logmsg(sprintf("  immune/inflammatory pathways significant by %-6s: %d", m, sum(pei[[col]]))) }

# ---- 6. Gene-level pathway support (direction-concordant) --------------------------------------------------
long_support <- function(rows, gene_lists, signs, padj, method) {
  empty <- data.frame(gene = character(), pathway = character(), collection = character(), padj = numeric(), method = character(), stringsAsFactors = FALSE)
  if (is.null(rows) || nrow(rows) == 0L) return(empty)
  out <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
    g <- intersect(gene_lists[[i]], genes)
    if (!length(g)) return(NULL)
    if (!is.na(signs[i]) && signs[i] != 0) g <- g[sign(lfc[g]) == signs[i]]
    if (!length(g)) return(NULL)
    data.frame(gene = g, pathway = rows$pathway[i], collection = rows$collection[i], padj = padj[i], method = method, stringsAsFactors = FALSE)
  }))
  if (is.null(out) || nrow(out) == 0L) return(empty)
  rownames(out) <- NULL
  out
}
imm_rows <- function(x) x[is_immune(x$pathway, x$collection), ]
ls_list <- list()
x <- imm_rows(sig_gsea); ls_list$GSEA <- long_support(x, strsplit(x$leading_edge, ";", fixed = TRUE), sign(x$NES), x$padj_BH, "GSEA")
x <- imm_rows(ora_p[ora_p$input_set %in% c("Up", "Down"), ]); ls_list$ORA <- long_support(x, strsplit(x$genes, ";", fixed = TRUE), ifelse(x$input_set == "Up", 1, -1), x$padj_BH, "ORA")
x <- imm_rows(sig_ss); ls_list$ssGSEA <- long_support(x, lapply(seq_len(nrow(x)), function(i) raw_sets[[x$collection[i]]][[x$pathway[i]]]), sign(x$score_diff), x$padj_BH, "ssGSEA")
if (!is.null(gv)) { x <- imm_rows(sig_gv); ls_list$GSVA <- long_support(x, lapply(seq_len(nrow(x)), function(i) raw_sets[[x$collection[i]]][[x$pathway[i]]]), sign(x$score_diff), x$padj_BH, "GSVA") }
sup <- data.frame(gene = genes, stringsAsFactors = FALSE)
for (m in METHODS) { lg <- ls_list[[m]]; lg <- lg[order(lg$padj), ]; cnt <- table(factor(lg$gene, levels = genes)); top <- lg[!duplicated(lg$gene), ]
  sup[[paste0("n_", m, "_immune_pathways")]] <- as.integer(cnt[genes])
  sup[[paste0(m, "_top_pathway")]] <- top$pathway[match(genes, top$gene)] }
sup$pathway_support_methods <- apply(do.call(cbind, lapply(PATHWAY_METHODS, function(m) ifelse(sup[[paste0("n_", m, "_immune_pathways")]] > 0, m, ""))), 1, function(r) paste(r[nzchar(r)], collapse = ";"))
sup$n_pathway_methods <- vapply(strsplit(sup$pathway_support_methods, ";", fixed = TRUE), function(v) sum(nzchar(v)), 1L)
wcsv(do.call(rbind, ls_list), D$tab, "DKD_gene_to_immune_pathway_support_long.csv")


# ---- 7. WGCNA evidence ---------------------------------------------------------------------------------------
mod_ok <- setNames(if (REQUIRE_STABLE_MODULES) wm$priority_module %in% TRUE else (wm$padj_BH < PADJ_CUT & wm$immune_inflammatory_module %in% TRUE), wm$module)
if (STRICT_STABLE_ONLY) mod_ok <- mod_ok & setNames(grepl("^Stable", wm$stability), wm$module)
mj <- match(genes, wg$gene)
W <- data.frame(WGCNA_module = wg$module[mj], WGCNA_module_cor_advanced = wg$module_cor_advanced[mj], WGCNA_module_padj = wg$module_padj_BH[mj], kME = wg$kME_own[mj], kWithin = wg$kWithin[mj],
                GS_advanced = wg$GS_advanced[mj], GS_padj = wg$GS_advanced_padj_BH[mj], WGCNA_hub_candidate = wg$hub_candidate[mj], WGCNA_hub_tier = wg$hub_tier[mj], stringsAsFactors = FALSE)
W$WGCNA_module_immune_enriched <- wm$immune_inflammatory_module[match(W$WGCNA_module, wm$module)]
W$WGCNA_module_stability <- wm$stability[match(W$WGCNA_module, wm$module)]
W$WGCNA_module_best_immune_set <- wm$best_immune_set[match(W$WGCNA_module, wm$module)]
W$WGCNA_module_supported <- ifelse(is.na(W$WGCNA_module), FALSE, mod_ok[W$WGCNA_module] %in% TRUE)
logmsg("WGCNA modules accepted as disease-associated immune modules (FDR-associated, immune-enriched", if (REQUIRE_STABLE_MODULES) ", not unstable", "): ",
       if (any(mod_ok)) paste(names(mod_ok)[mod_ok], collapse = ", ") else "none")

# ---- 8. Evidence matrix and tiers ---------------------------------------------------------------------------------
E <- data.frame(GeneID = deg$GeneID, symbol = genes, gene_name = deg$gene_name, gene_type = deg$gene_type, baseMean = deg$baseMean, log2FC = deg$log2FoldChange, lfcSE = deg$lfcSE, Wald_stat = deg$stat,
                pvalue = deg$pvalue, padj = deg$padj, DEG_primary = deg$DEG_primary, DEG_primary_strict = deg$DEG_primary_strict, DEG_direction = ifelse(deg$DEG_primary, ifelse(deg$log2FoldChange > 0, UPL, DNL), "NS"),
                immune_related_gene = immune_gene, immune_evidence_class = imm_class, in_immune_panel = in_panel, immune_panels = panel_of, immune_categories = cats_txt, immune_arm = arm_txt, n_immune_db_sets = as.integer(n_db), stringsAsFactors = FALSE)
E <- cbind(E, sup[, setdiff(names(sup), "gene")], W, SX)
E$module_support_T2 <- E$WGCNA_module_supported & !is.na(E$kME) & E$kME >= MODULE_KME_T2
E$module_support_T3 <- E$WGCNA_module_supported & !is.na(E$kME) & E$kME >= HUB_KME
E$tier1 <- E$DEG_primary & E$immune_related_gene
E$tier2 <- E$tier1 & (E$n_pathway_methods > 0 | E$module_support_T2)
E$tier3 <- !E$tier1 & E$module_support_T3
E$tier <- ifelse(E$tier2, "Tier 2", ifelse(E$tier1, "Tier 1", ifelse(E$tier3, "Tier 3", NA)))
E$tier_label <- c(`Tier 2` = "Tier 2: convergent gene evidence", `Tier 1` = "Tier 1: DEG-supported immune signature", `Tier 3` = "Tier 3: network-supported candidate")[E$tier]
E$S1_concordant_core <- E$tier1 & E$S1_sensitivity_concordant %in% TRUE
E$support_basis <- NA_character_
E$support_basis[E$tier2] <- ifelse(E$n_pathway_methods[E$tier2] > 0 & E$module_support_T2[E$tier2], "pathway + WGCNA module", ifelse(E$n_pathway_methods[E$tier2] > 0, "pathway", "WGCNA module"))
E$n_evidence_layers <- as.integer(E$DEG_primary) + E$n_pathway_methods + as.integer(E$module_support_T2) + as.integer(E$WGCNA_hub_candidate %in% TRUE)
E <- E[order(match(E$tier, c("Tier 2", "Tier 1", "Tier 3"), nomatch = 9L), -E$n_evidence_layers, E$padj), ]; rownames(E) <- NULL
wcsv(E, D$tab, "DKD_gene_evidence_matrix_all_genes.csv")
Et <- E[!is.na(E$tier), ]
wcsv(Et[Et$tier %in% c("Tier 1", "Tier 2"), ], D$tab, "DKD_immune_signature_genes_tier1_tier2.csv")
wcsv(Et[Et$tier == "Tier 3", ], D$tab, "DKD_network_supported_candidates_tier3.csv")
wcsv(Et[Et$tier %in% c("Tier 1", "Tier 2") & (Et$S1_concordant_core %in% TRUE), ], D$tab, "DKD_immune_signature_genes_tier1_tier2_S1_concordant.csv")
ct <- table(factor(E$tier, levels = c("Tier 1", "Tier 2", "Tier 3")))
tier_dir <- do.call(rbind, lapply(c("Tier 1", "Tier 2", "Tier 3"), function(t) { x <- E[E$tier %in% t, ]
  data.frame(tier = t, n_genes = nrow(x), up_in_advanced_DKD = sum(x$DEG_direction == UPL), down_in_advanced_DKD = sum(x$DEG_direction == DNL), not_primary_DEG = sum(!x$DEG_primary),
             primary_DEGs = sum(x$DEG_primary), curated_panel_genes = sum(x$in_immune_panel), S1_concordant_core = sum(x$S1_concordant_core)) }))
tier_dir$note <- c("Tier 1 = DEG-supported immune genes NOT reaching Tier 2", "Tier 2 = convergent evidence (subset of the Tier 1 definition)", "Tier 3 = module-supported candidates that are not Tier 1/2 (DEG status not required)")
wcsv(tier_dir, D$tab, "DKD_tier_summary.csv")
logmsg(sprintf("Tier 1 (DEG immune, not Tier 2): %d | Tier 2 (convergent): %d | Tier 3 (network-supported): %d | all Tier-1-definition genes: %d", ct[["Tier 1"]], ct[["Tier 2"]], ct[["Tier 3"]], sum(E$tier1)))
logmsg(sprintf("S1-sensitivity-concordant core (primary DEG genes meeting both criteria in the suffix-adjusted model with matching direction; diagnostic only, not proof of batch-independence): %s; count also meeting the primary-model DEG rule: %s",
                if (all(is.na(E$S1_sensitivity_concordant))) "not available" else as.character(sum(E$S1_concordant_core)),
                if (all(is.na(E$S1_sensitivity_concordant))) "not available" else as.character(sum(E$S1_concordant_core & E$DEG_primary_strict))))
logmsg(sprintf("Tier 2 basis: pathway only %d, WGCNA module only %d, both %d", sum(E$support_basis %in% "pathway"), sum(E$support_basis %in% "WGCNA module"), sum(E$support_basis %in% "pathway + WGCNA module")))

# ---- 9. Dysregulated inflammation / immune signatures: category, panel, module summaries ----------------------------
dir_cnt <- function(x) { c(ss_hi = sum(x$sig_ssGSEA & x$ssGSEA_score_diff > 0, na.rm = TRUE), ss_lo = sum(x$sig_ssGSEA & x$ssGSEA_score_diff < 0, na.rm = TRUE),
  gv_hi = if (!is.null(gv)) sum(x$sig_GSVA & x$GSVA_score_diff > 0, na.rm = TRUE) else NA_integer_, gv_lo = if (!is.null(gv)) sum(x$sig_GSVA & x$GSVA_score_diff < 0, na.rm = TRUE) else NA_integer_,
  gs_pos = sum(x$sig_GSEA & x$GSEA_NES > 0, na.rm = TRUE), gs_neg = sum(x$sig_GSEA & x$GSEA_NES < 0, na.rm = TRUE),
  ora_up = sum(!is.na(x$ORA_Up_padj) & x$ORA_Up_padj < PADJ_CUT), ora_down = sum(!is.na(x$ORA_Down_padj) & x$ORA_Down_padj < PADJ_CUT)) }
sig_dir_label <- function(up, down) ifelse(up + down == 0, "No significant change", ifelse(down == 0, UPL, ifelse(up == 0, DNL, ifelse(up >= 3 * down, paste("Predominantly up in", LAB), ifelse(down >= 3 * up, paste("Predominantly down in", LAB), "Mixed")))))
cat_rows <- list()
for (ct_ in c(names(IMMUNE_CATS), "ANY immune/inflammatory")) {
  px <- if (ct_ == "ANY immune/inflammatory") pei else pei[(pei$collection != "Immune_panel" & grepl(IMMUNE_CATS[[ct_]], toupper(pei$pathway))) | (pei$collection == "Immune_panel" & PANEL_CAT[pei$pathway] %in% ct_), ]
  gi <- if (ct_ == "ANY immune/inflammatory") E$immune_related_gene else gene_cat[match(E$symbol, rownames(gene_cat)), ct_]
  dc <- dir_cnt(px); gx <- E[gi, ]; gdeg <- gx[gx$DEG_primary, ]
  up_tot <- sum(dc[c("ss_hi", "gv_hi", "gs_pos", "ora_up")], na.rm = TRUE); dn_tot <- sum(dc[c("ss_lo", "gv_lo", "gs_neg", "ora_down")], na.rm = TRUE)
  mods_c <- if (ct_ == "ANY immune/inflammatory") wm$module[mod_ok[wm$module]] else wcat$module[wcat$category == ct_ & wcat$category_supported %in% TRUE & mod_ok[wcat$module] %in% TRUE]
  top_g <- head(gdeg[order(gdeg$padj), ], 8)
  cat_rows[[ct_]] <- data.frame(category = ct_, n_pathways_significant_any_method = nrow(px), n_pathways_multi_method = sum(px$n_methods_significant >= 2),
    ssGSEA_higher = dc[["ss_hi"]], ssGSEA_lower = dc[["ss_lo"]], GSVA_higher = dc[["gv_hi"]], GSVA_lower = dc[["gv_lo"]], GSEA_positive_NES = dc[["gs_pos"]], GSEA_negative_NES = dc[["gs_neg"]],
    ORA_up_sets = dc[["ora_up"]], ORA_down_sets = dc[["ora_down"]], pathway_level_direction = sig_dir_label(up_tot, dn_tot),
    genes_tested = nrow(gx), DEGs_up = sum(gdeg$DEG_direction == UPL), DEGs_down = sum(gdeg$DEG_direction == DNL), gene_level_direction = sig_dir_label(sum(gdeg$DEG_direction == UPL), sum(gdeg$DEG_direction == DNL)),
    n_tier1_definition = sum(gx$tier1), n_tier2 = sum(gx$tier2), n_tier3 = sum(gx$tier %in% "Tier 3"), supporting_WGCNA_modules = paste(mods_c, collapse = ";"),
    top_DEGs = paste(sprintf("%s (%s%.2f)", top_g$symbol, ifelse(top_g$log2FC > 0, "+", ""), top_g$log2FC), collapse = "; "), stringsAsFactors = FALSE)
}
cat_sum <- do.call(rbind, cat_rows); rownames(cat_sum) <- NULL; wcsv(cat_sum, D$tab, "DKD_immune_inflammatory_category_dysregulation.csv")
pan_rows <- lapply(names(panels), function(pn) { gp <- intersect(panels[[pn]], genes); x <- E[match(gp, E$symbol), ]; px <- pe[pe$collection == "Immune_panel" & pe$pathway == pn, ]
  pfull_ss <- ss[ss$collection == "Immune_panel" & ss$pathway == pn, ]; pfull_gs <- gsea[gsea$collection == "Immune_panel" & gsea$pathway == pn, ]
  data.frame(panel = pn, category = PANEL_CAT[[pn]], genes_defined = length(panels[[pn]]), genes_tested = length(gp), DEGs_up = sum(x$DEG_direction == UPL), DEGs_down = sum(x$DEG_direction == DNL),
             mean_log2FC = mean(x$log2FC), mean_Wald_stat = mean(x$Wald_stat), ssGSEA_score_diff = if (nrow(pfull_ss)) pfull_ss$score_diff else NA_real_, ssGSEA_padj = if (nrow(pfull_ss)) pfull_ss$padj_BH else NA_real_,
             GSVA_score_diff = if (!is.null(gv)) { z <- gv[gv$collection == "Immune_panel" & gv$pathway == pn, ]; if (nrow(z)) z$score_diff else NA_real_ } else NA_real_,
             GSVA_padj = if (!is.null(gv)) { z <- gv[gv$collection == "Immune_panel" & gv$pathway == pn, ]; if (nrow(z)) z$padj_BH else NA_real_ } else NA_real_,
             GSEA_NES = if (nrow(pfull_gs)) pfull_gs$NES else NA_real_, GSEA_padj = if (nrow(pfull_gs)) pfull_gs$padj_BH else NA_real_, GSEA_leading_edge_n = if (nrow(pfull_gs)) pfull_gs$leading_edge_n else NA_integer_,
             ORA_Up_padj = if (nrow(px)) px$ORA_Up_padj else NA_real_, ORA_Down_padj = if (nrow(px)) px$ORA_Down_padj else NA_real_, n_tier1_definition = sum(x$tier1), n_tier2 = sum(x$tier2), stringsAsFactors = FALSE) })
pan <- do.call(rbind, pan_rows); pan$methods_significant <- vapply(pan$panel, function(p) { i <- match(p, pe$pathway[pe$collection == "Immune_panel"]); if (is.na(i)) "" else pe$methods_significant[pe$collection == "Immune_panel"][i] }, "")
pan$panel_direction <- ifelse(!is.na(pan$GSEA_padj) & pan$GSEA_padj < PADJ_CUT, ifelse(pan$GSEA_NES > 0, HIL, LOL),
                       ifelse(!is.na(pan$ssGSEA_padj) & pan$ssGSEA_padj < PADJ_CUT, ifelse(pan$ssGSEA_score_diff > 0, HIL, LOL), "NS"))
wcsv(pan, D$tab, "DKD_immune_panel_dysregulation.csv")
mod_find <- wm[, intersect(c("module", "n_genes", "cor_advanced", "padj_BH", "direction", "padj_BH_suffix_adjusted", "robust_to_suffix_adjustment", "cor_binary_status", "padj_BH_binary_status", "immune_inflammatory_module", "n_significant_immune_sets", "best_immune_set", "categories_supported", "stability", "sub_median_jaccard", "n_hub_candidates", "priority_module"), names(wm))]
mod_find$n_tier1_only <- vapply(mod_find$module, function(m) sum(E$WGCNA_module %in% m & E$tier %in% "Tier 1"), 1L); mod_find$n_tier2 <- vapply(mod_find$module, function(m) sum(E$WGCNA_module %in% m & E$tier %in% "Tier 2"), 1L)
mod_find$n_tier3 <- vapply(mod_find$module, function(m) sum(E$WGCNA_module %in% m & E$tier %in% "Tier 3"), 1L); mod_find$accepted_as_immune_disease_module <- mod_ok[mod_find$module]
mod_find <- mod_find[order(-mod_find$accepted_as_immune_disease_module, mod_find$padj_BH), ]; wcsv(mod_find, D$tab, "DKD_WGCNA_module_level_findings.csv")
anyr <- cat_sum[cat_sum$category == "ANY immune/inflammatory", ]
logmsg("Immune/inflammatory dysregulation (all categories): pathway level = ", anyr$pathway_level_direction, "; gene level = ", anyr$gene_level_direction, sprintf(" (%d DEGs up / %d down among %d tested immune-related genes)", anyr$DEGs_up, anyr$DEGs_down, anyr$genes_tested))
for (i in seq_len(nrow(cat_sum) - 1)) logmsg(sprintf("  %-26s pathways %-24s | genes %-24s | DEG %d up / %d down | Tier-1-definition genes %d (Tier 2: %d)", cat_sum$category[i], cat_sum$pathway_level_direction[i], cat_sum$gene_level_direction[i], cat_sum$DEGs_up[i], cat_sum$DEGs_down[i], cat_sum$n_tier1_definition[i], cat_sum$n_tier2[i]))


# ---- 10. Figures -----------------------------------------------------------------------------------------------------
logmsg("Writing figures")
cap <- sprintf("DKD (GSE142025), advanced vs control: %d tested genes; DEG = DESeq2 BH < %g AND |log2FC| >= %.2f. Immune-related gene rule: %s.", nrow(E), PADJ_CUT, LFC_CUT, IMMUNE_GENE_RULE)
# C01 tier counts
tl <- do.call(rbind, lapply(c("Tier 1", "Tier 2", "Tier 3"), function(t) { x <- E[E$tier %in% t, ]
  data.frame(tier = t, status = c(UPL, DNL, "Not a DEG"), n = c(sum(x$DEG_direction == UPL), sum(x$DEG_direction == DNL), sum(!x$DEG_primary))) }))
tl$status <- factor(tl$status, levels = c(UPL, DNL, "Not a DEG")); tl$tier_lab <- factor(c(`Tier 1` = "Tier 1\nDEG immune", `Tier 2` = "Tier 2\nconvergent", `Tier 3` = "Tier 3\nnetwork-supported")[tl$tier],
  levels = c("Tier 1\nDEG immune", "Tier 2\nconvergent", "Tier 3\nnetwork-supported"))
save_gg(ggplot(tl, aes(tier_lab, n, fill = status)) + geom_col(width = 0.65) + geom_text(aes(label = ifelse(n > 0, n, "")), position = position_stack(vjust = 0.5), size = 3.3, colour = "white") +
  scale_fill_manual(values = setNames(c("#D55E00", "#0072B2", "grey60"), c(UPL, DNL, "Not a DEG")), name = NULL) +
  labs(x = NULL, y = "Genes", title = "DKD immune and inflammatory signature genes by evidence tier", subtitle = "Tier 1 here = DEG-supported genes that did not reach Tier 2; Tier 3 genes are not required to be DEGs", caption = cap) +
  theme_pub(10) + theme(legend.position = "bottom"), "C01_tier_summary", D$fig, 6.5, 4.6)
# C02 category dysregulation (pathway level)
cl <- do.call(rbind, lapply(seq_len(nrow(cat_sum) - 1), function(i) { r <- cat_sum[i, ]
  rbind(data.frame(category = r$category, method = "ssGSEA", dir = c(HIL, LOL), n = c(r$ssGSEA_higher, -r$ssGSEA_lower)),
        if (!is.null(gv)) data.frame(category = r$category, method = "GSVA", dir = c(HIL, LOL), n = c(r$GSVA_higher, -r$GSVA_lower)),
        data.frame(category = r$category, method = "GSEA", dir = c(HIL, LOL), n = c(r$GSEA_positive_NES, -r$GSEA_negative_NES)),
        data.frame(category = r$category, method = "ORA (DEG lists)", dir = c(HIL, LOL), n = c(r$ORA_up_sets, -r$ORA_down_sets))) }))
cl$method <- factor(cl$method, levels = c("ssGSEA", "GSVA", "GSEA", "ORA (DEG lists)")); cl$category <- factor(gsub("_", " ", cl$category), levels = rev(gsub("_", " ", names(IMMUNE_CATS))))
save_gg(ggplot(cl, aes(n, category, fill = dir)) + geom_col(width = 0.7) + geom_vline(xintercept = 0, linewidth = 0.4) + facet_wrap(~ method, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = PAL_DIR, name = NULL) + scale_x_continuous(labels = abs) +
  labs(x = "FDR-significant pathways (count; ORA: Up-list vs Down-list)", y = NULL, title = "Dysregulated immune and inflammatory pathways in DKD kidney biopsies, by category",
       subtitle = "Counts of BH-significant pathways in each method; categories overlap (a pathway can match more than one)", caption = cap) + theme_pub(10) + theme(legend.position = "bottom"),
  "C02_immune_category_pathway_dysregulation", D$fig, 3 + 2.1 * length(unique(cl$method)), 4.6)
# C03 panels
pn <- pan; pn$lab <- factor(sub("^Panel_", "", gsub("_", " ", pn$panel)), levels = rev(sub("^Panel_", "", gsub("_", " ", pn$panel[order(-pn$GSEA_NES)]))))
pn$sig <- ifelse(!is.na(pn$GSEA_padj) & pn$GSEA_padj < PADJ_CUT, "BH < 0.05", "NS")
pA <- ggplot(pn, aes(GSEA_NES, lab, fill = GSEA_NES > 0, alpha = sig)) + geom_col(width = 0.7) + geom_vline(xintercept = 0, linewidth = 0.4) + scale_fill_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "#0072B2"), guide = "none") +
  scale_alpha_manual(values = c(`BH < 0.05` = 1, NS = 0.35), name = NULL) + labs(x = "GSEA NES", y = NULL, title = "GSEA") + theme_pub(10)
pB <- ggplot(pn, aes(ssGSEA_score_diff, lab, fill = ssGSEA_score_diff > 0, alpha = ifelse(!is.na(ssGSEA_padj) & ssGSEA_padj < PADJ_CUT, "BH < 0.05", "NS"))) + geom_col(width = 0.7) + geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "#0072B2"), guide = "none") + scale_alpha_manual(values = c(`BH < 0.05` = 1, NS = 0.35), guide = "none") +
  labs(x = "ssGSEA score difference (Advanced DKD - control)", y = NULL, title = "ssGSEA") + theme_pub(10) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
dl <- rbind(data.frame(lab = pn$lab, dir = UPL, n = pn$DEGs_up), data.frame(lab = pn$lab, dir = DNL, n = -pn$DEGs_down))
pC <- ggplot(dl, aes(n, lab, fill = dir)) + geom_col(width = 0.7) + geom_vline(xintercept = 0, linewidth = 0.4) + scale_x_continuous(labels = abs) +
  scale_fill_manual(values = setNames(c("#D55E00", "#0072B2"), c(UPL, DNL)), name = NULL) + labs(x = "DEGs in panel (count)", y = NULL, title = "DESeq2 DEGs") + theme_pub(10) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom")
save_gg((pA + pB + pC) + plot_layout(widths = c(1.4, 1, 1)) + plot_annotation(tag_levels = "A", title = "Curated immune and inflammatory panels in DKD kidney biopsies", caption = paste0("Faded bars: not significant (BH >= 0.05). ", cap), theme = theme_pub(10)),
  "C03_immune_panel_dysregulation", D$fig, 11, 4.8)
# C04 evidence matrix of the top genes
top <- head(Et[Et$tier %in% c("Tier 1", "Tier 2"), ], N_HEAT_GENES)
if (nrow(top)) {
  ev <- data.frame(gene = top$symbol, DEG = top$DEG_primary, `Pathway: GSEA leading edge` = top$n_GSEA_immune_pathways > 0, `Pathway: ORA overlap` = top$n_ORA_immune_pathways > 0, `Pathway: ssGSEA set` = top$n_ssGSEA_immune_pathways > 0, check.names = FALSE)
  if (!is.null(gv)) ev[["Pathway: GSVA set"]] <- top$n_GSVA_immune_pathways > 0
  ev[["WGCNA immune module"]] <- top$module_support_T2; ev[["WGCNA hub candidate"]] <- top$WGCNA_hub_candidate %in% TRUE
  evl <- do.call(rbind, lapply(names(ev)[-1], function(nm) data.frame(gene = ev$gene, layer = nm, present = ev[[nm]])))
  lv <- paste0(top$symbol, "  (", sub("Tier ", "T", top$tier), ")"); evl$gene_lab <- factor(lv[match(evl$gene, top$symbol)], levels = rev(lv)); evl$layer <- factor(evl$layer, levels = names(ev)[-1])
  pe1 <- ggplot(evl, aes(layer, gene_lab, fill = present)) + geom_tile(colour = "white", linewidth = 0.5) + scale_fill_manual(values = c(`TRUE` = "#333333", `FALSE` = "grey93"), guide = "none") +
    scale_x_discrete(position = "top", labels = scales::label_wrap(12)) + labs(x = NULL, y = NULL) + theme_pub(9) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(size = 7.5))
  lfl <- data.frame(gene_lab = factor(lv, levels = rev(lv)), log2FC = top$log2FC)
  pe2 <- ggplot(lfl, aes("log2FC", gene_lab, fill = log2FC)) + geom_tile(colour = "white", linewidth = 0.5) + geom_text(aes(label = sprintf("%.2f", log2FC)), size = 2.8) +
    scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", name = "log2FC") + scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + theme_pub(9) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank())
  save_gg(pe1 + pe2 + plot_layout(widths = c(1, 0.22)) + plot_annotation(title = sprintf("Evidence matrix: top %d Tier 1/2 immune and inflammatory genes in DKD kidney biopsies", nrow(top)),
    subtitle = "Genes ordered by tier (Tier 2 first), then by number of independent evidence layers, then DEG adjusted p; T1 = Tier 1, T2 = Tier 2", caption = cap, theme = theme_pub(10)), "C04_evidence_matrix_top_genes", D$fig, 9.5, 1.8 + 0.2 * nrow(top))
}
# C05 volcano of immune genes
vd <- E[!is.na(E$padj) & !is.na(E$log2FC), ]; vd$y <- -log10(pmax(vd$padj, 1e-300))
vd$cls <- ifelse(!is.na(vd$tier) & vd$tier == "Tier 2", "Tier 2", ifelse(!is.na(vd$tier) & vd$tier == "Tier 1", "Tier 1", ifelse(!is.na(vd$tier), "Tier 3", ifelse(vd$immune_related_gene, "Immune-related, not tiered", "Other genes"))))
vd$cls <- factor(vd$cls, levels = c("Other genes", "Immune-related, not tiered", "Tier 3", "Tier 1", "Tier 2")); vd <- vd[order(vd$cls), ]
lab <- head(vd[vd$cls %in% c("Tier 1", "Tier 2") & vd$DEG_primary, ][order(-abs(vd$Wald_stat[vd$cls %in% c("Tier 1", "Tier 2") & vd$DEG_primary])), ], N_LABEL)
pv <- ggplot(vd, aes(log2FC, y, colour = cls, size = cls)) + geom_point(alpha = 0.8, stroke = 0) + geom_hline(yintercept = -log10(PADJ_CUT), linetype = 2, colour = "grey50", linewidth = 0.3) +
  scale_colour_manual(values = c(`Other genes` = "grey80", `Immune-related, not tiered` = "grey45", `Tier 3` = unname(PAL_TIER["Tier 3"]), `Tier 1` = unname(PAL_TIER["Tier 1"]), `Tier 2` = unname(PAL_TIER["Tier 2"])), name = NULL) +
  scale_size_manual(values = c(`Other genes` = 0.5, `Immune-related, not tiered` = 0.9, `Tier 3` = 1.1, `Tier 1` = 1.4, `Tier 2` = 1.6), guide = "none") + guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = expression(log[2]~"fold change (Advanced DKD vs control)"), y = expression(-log[10]~"(BH adjusted p)"), title = "DKD kidney biopsies: immune and inflammatory genes by evidence tier", caption = paste0("Dashed line: BH = ", PADJ_CUT, ". Labels: ", N_LABEL, " Tier 1/2 genes with the largest |Wald statistic|. ", cap)) + theme_pub(10)
pv <- if (requireNamespace("ggrepel", quietly = TRUE)) pv + ggrepel::geom_text_repel(data = lab, aes(label = symbol), size = 2.8, colour = "black", max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25, show.legend = FALSE) else pv + geom_text(data = lab, aes(label = symbol), size = 2.6, colour = "black", check_overlap = TRUE, vjust = -0.6, show.legend = FALSE)
save_gg(pv, "C05_volcano_immune_tiers", D$fig, 8, 6)
# C06 multi-method pathway findings
pm <- head(pei[order(-pei$n_methods_significant, pei$min_padj), ], 30)
if (nrow(pm)) {
  pl <- do.call(rbind, lapply(METHODS, function(m) { d <- switch(m, ssGSEA = data.frame(sig = pm$sig_ssGSEA, dir = sg(pm$ssGSEA_score_diff), p = pm$ssGSEA_padj), GSVA = data.frame(sig = pm$sig_GSVA, dir = sg(pm$GSVA_score_diff), p = pm$GSVA_padj),
    GSEA = data.frame(sig = pm$sig_GSEA, dir = sg(pm$GSEA_NES), p = pm$GSEA_padj), ORA = data.frame(sig = pm$sig_ORA, dir = ifelse(!is.na(pm$ORA_Up_padj) & pm$ORA_Up_padj < PADJ_CUT, 1, ifelse(!is.na(pm$ORA_Down_padj) & pm$ORA_Down_padj < PADJ_CUT, -1, 0)),
    p = pmin(pm$ORA_Up_padj, pm$ORA_Down_padj, pm$ORA_All_padj, na.rm = TRUE))); d$method <- m; d$pathway <- paste(pm$collection, pm$pathway, sep = "___"); d }))
  pl <- pl[pl$sig, ]; pl$dirl <- factor(ifelse(pl$dir > 0, HIL, ifelse(pl$dir < 0, LOL, "ORA all-DEG list")), levels = c(HIL, LOL, "ORA all-DEG list"))
  ord <- paste(pm$collection, pm$pathway, sep = "___"); pl$pathway <- factor(pl$pathway, levels = rev(ord)); pl$method <- factor(pl$method, levels = METHODS)
  save_gg(ggplot(pl, aes(method, pathway, colour = dirl, size = pmin(-log10(pmax(p, 1e-30)), 15))) + geom_point() + scale_colour_manual(values = c(PAL_DIR, `ORA all-DEG list` = "grey40"), name = NULL, drop = FALSE) +
    scale_size_continuous(range = c(1.5, 6), name = expression(-log[10]~"(BH FDR)")) + scale_y_discrete(labels = function(v) scales::label_wrap(60)(paste0(sub("___.*$", "", v), ": ", pw_label(sub("^.*___", "", v))))) +
    labs(x = NULL, y = NULL, title = "Immune and inflammatory pathways supported by several methods", subtitle = sprintf("Top %d by number of methods with BH < %g, then smallest adjusted p; blank = not significant in that method", nrow(pm), PADJ_CUT), caption = cap) +
    theme_pub(9) + theme(legend.position = "bottom"), "C06_immune_pathways_multi_method", D$fig, 9, 2.2 + 0.24 * nrow(pm))
}
# C07 S1 suffix-adjusted sensitivity of DEG-supported immune genes (Tier 1 definition)
t1d <- E[E$tier1, ]
if (nrow(t1d) && !all(is.na(E$S1_sensitivity_concordant))) {
  raw_s1 <- if ("S1_sig_same_direction" %in% names(t1d)) t1d$S1_sig_same_direction else rep(NA, nrow(t1d))
  sens_class <- ifelse(is.na(raw_s1), "Not evaluable", ifelse(raw_s1 %in% TRUE, "S1 concordant", "Not concordant"))
  rc <- data.frame(tier = ifelse(t1d$tier2, "Tier 2\\nconvergent", "Tier 1\\nDEG immune"), cls = sens_class)
  rc$cls <- factor(rc$cls, levels = c("S1 concordant", "Not concordant", "Not evaluable"))
  rc$tier <- factor(rc$tier, levels = c("Tier 1\\nDEG immune", "Tier 2\\nconvergent"))
  rcd <- as.data.frame(table(tier = rc$tier, cls = rc$cls), responseName = "n")
  save_gg(ggplot(rcd, aes(tier, n, fill = cls)) + geom_col(width = 0.65) + geom_text(aes(label = ifelse(n > 0, n, "")), position = position_stack(vjust = 0.5), size = 3.3, colour = "white") +
    scale_fill_manual(values = c(`S1 concordant` = "#009E73", `Not concordant` = "#E69F00", `Not evaluable` = "grey80"), name = "Suffix-adjusted diagnostic status", drop = FALSE) +
    labs(x = NULL, y = "DEG-supported immune genes", title = "Sensitivity of DKD immune-signature genes to the unexplained sample-title suffix",
         subtitle = "S1 = suffix-adjusted model; this is a diagnostic sensitivity analysis, not proof that the suffix is a technical batch",
         caption = paste(strwrap(paste0(cap, " The primary analysis includes only advanced DKD and controls. The suffix meaning is undocumented; S1 does not replace the primary model."), width = 110), collapse = "\\n")) +
    theme_pub(10) + theme(legend.position = "bottom"), "C07_S1_suffix_sensitivity_tier_genes", D$fig, 6.5, 4.8)
}
logmsg("Figures written")

# ---- 11. Headline summary and reproducibility record ---------------------------------------------------------------------
t2 <- Et[Et$tier == "Tier 2", ]; t2 <- t2[order(-t2$n_evidence_layers, t2$padj), ]
hl <- c("DKD IMMUNE / INFLAMMATORY SIGNATURE CONSOLIDATION (GSE142025, Advanced DKD vs control)",
  sprintf("Tested genes with symbols: %d; primary DEGs (padj < %g AND |log2FC| >= %.2f): %d (%d up / %d down in Advanced DKD)", nrow(E), PADJ_CUT, LFC_CUT, sum(E$DEG_primary), sum(E$DEG_direction == UPL), sum(E$DEG_direction == DNL)),
  sprintf("Immune-related genes (rule '%s'): %d tested; DEG among them: %d (%d up / %d down)", IMMUNE_GENE_RULE, sum(E$immune_related_gene), sum(E$tier1), sum(E$tier1 & E$DEG_direction == UPL), sum(E$tier1 & E$DEG_direction == DNL)),
  sprintf("Tier 1 definition (DEG-supported immune genes): %d  | of which Tier 2 (convergent): %d  | Tier 3 (network-supported, not Tier 1/2): %d", sum(E$tier1), sum(E$tier2), sum(E$tier %in% "Tier 3")),
  if (all(is.na(E$S1_sensitivity_concordant))) "S1 suffix-adjusted sensitivity table: not available" else sprintf("S1-concordant core (Tier 1-definition genes passing both DEG criteria in the suffix-adjusted sensitivity model with the primary direction; diagnostic only): %d; of which meet the combined DEG criteria: %d", sum(E$S1_concordant_core), sum(E$S1_concordant_core & E$DEG_primary_strict)),
  sprintf("Immune/inflammatory pathways significant in >= 1 method: %d; in >= 2 methods: %d; in >= 3 methods: %d", nrow(pei), sum(pei$n_methods_significant >= 2), sum(pei$n_methods_significant >= 3)),
  sprintf("WGCNA modules accepted as disease-associated immune modules: %s", if (any(mod_ok)) paste(names(mod_ok)[mod_ok], collapse = ", ") else "none"),
  sprintf("Pathway-level direction across all immune categories: %s; gene-level direction: %s", anyr$pathway_level_direction, anyr$gene_level_direction), "",
  "By category (pathway-level / gene-level direction; DEGs up/down):",
  sprintf("  %-26s %-26s %-26s %d / %d", cat_sum$category[-nrow(cat_sum)], cat_sum$pathway_level_direction[-nrow(cat_sum)], cat_sum$gene_level_direction[-nrow(cat_sum)], cat_sum$DEGs_up[-nrow(cat_sum)], cat_sum$DEGs_down[-nrow(cat_sum)]), "",
  "Top Tier 2 genes (by evidence layers, then adjusted p):", sprintf("  %s (log2FC %+.2f; padj %.1e; %s; module %s; %s)", head(t2$symbol, 15), head(t2$log2FC, 15), head(t2$padj, 15), head(t2$support_basis, 15), head(t2$WGCNA_module, 15), head(t2$immune_categories, 15)), "",
  "Pathway-level findings are reported separately (DKD_immune_inflammatory_pathway_findings.csv) and do not promote constituent genes to a tier.",
  "Tiers are defined only on the primary contrast (Advanced DKD vs control). Early-DKD samples and contrasts are excluded by design.",
  "The DKD WGCNA network is exploratory (30 samples: 21 advanced DKD and 9 controls); module support and hub status are not validated disease drivers. The sample-title suffix remains unexplained and is treated as a limitation.",
  "No cross-disease comparison and no shared signature is made at this stage (workflow Stage 7).")
writeLines(hl, file.path(D$tab, "DKD_immune_signature_headline.txt")); invisible(lapply(hl[1:7], logmsg))
wcsv(data.frame(parameter = c("padj_cutoff", "log2FC_absolute_cutoff", "primary_DEG_definition_for_ORA_support", "immune_gene_rule", "module_kME_tier2", "hub_kME_tier3", "require_stable_modules", "pathway_support_methods", "methods_available", "GSVA_used"),
                value = c(PADJ_CUT, LFC_CUT, PRIMARY_DEF, IMMUNE_GENE_RULE, MODULE_KME_T2, HUB_KME, REQUIRE_STABLE_MODULES, paste(PATHWAY_METHODS, collapse = ","), paste(METHODS, collapse = ","), !is.null(gv))), D$logs, "signature_parameters.csv")
md5 <- tools::md5sum(c(need, gmt_f, gv_f[seq_len(!is.null(gv))])); wcsv(data.frame(file = names(md5), md5 = unname(md5)), D$logs, "signature_input_checksums_md5.csv")
wcsv(data.frame(package = c("ggplot2", "patchwork", "ragg", "ggrepel"), version = vapply(c("ggplot2", "patchwork", "ragg", "ggrepel"), function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", "")), D$logs, "signature_package_versions.csv")
writeLines(capture.output(sessionInfo()), file.path(D$logs, "sessionInfo_signature.txt"))
writeLines(c(paste0(basename(OUT_ROOT), "/11_signature/ (added by 05_DKD_signature_consolidation.R)"),
  "  tables/  DKD_gene_evidence_matrix_all_genes.csv      workflow 10.1 evidence matrix for every tested gene (DEG, immune annotation, pathway support, WGCNA, tier)",
  "           DKD_immune_signature_genes_tier1_tier2.csv   Tier 1 / Tier 2 genes (+ _S1_concordant.csv: those also significant in S1);  DKD_network_supported_candidates_tier3.csv  Tier 3 genes;  DKD_tier_summary.csv",
  "           DKD_immune_inflammatory_category_dysregulation.csv  8 workflow categories + overall: pathway- and gene-level direction, counts, top DEGs, supporting modules",
  "           DKD_immune_panel_dysregulation.csv           11 curated panels: DEG counts, ssGSEA, GSEA, ORA",
  "           DKD_immune_inflammatory_pathway_findings.csv (pathway-level findings, kept separate from gene tiers);  DKD_pathway_evidence_all_significant.csv",
  "           DKD_WGCNA_module_level_findings.csv;  DKD_gene_to_immune_pathway_support_long.csv;  DKD_immune_signature_headline.txt",
  "  figures/ C01 tier counts, C02 category dysregulation, C03 panels, C04 evidence matrix, C05 volcano by tier, C06 multi-method pathways, C07 S1 sensitivity of the Tier 1/2 genes",
  "  Tier 1 in the tables = DEG immune genes not reaching Tier 2; every Tier 1/2 gene satisfies the Tier 1 definition (column tier1)."), file.path(OUT_ROOT, "README_signature_outputs.txt"))
logmsg("Done. Outputs are in: ", normalizePath(file.path(OUT_ROOT, "11_signature")))
