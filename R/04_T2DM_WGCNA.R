#!/usr/bin/env Rscript
# =============================================================================
# 04_T2DM_WGCNA.R
# T2DM-DKD workflow | Stage 6 (WGCNA) for the T2DM arm (GSE164416, human pancreatic islets)
# Network  : signed, weighted co-expression network on the 57 islet samples (39 T2D, 18 ND);
#            robust biweight midcorrelation (bicor); soft power from pickSoftThreshold();
#            dynamic tree cut (min module size 30) + eigengene-based merging (cut height 0.25)
# Input    : NOT restricted to DEGs. Genes are filtered by expression (normalised counts) and then
#            the most variable genes (MAD of VST) are kept; goodSamplesGenes() is applied.
#
# Reads ONLY outputs of the earlier scripts (no raw data needed):
#   00_01_T2DM_Metadata_QC_DEG.R : 00_metadata/metadata_primary_T2DM_vs_ND.csv
#                                  01_QC/tables/QC_sample_summary.csv  (optional technical traits)
#                                  02_DEG/expression_matrices/T2DM_VST_blind_matrix.csv, T2DM_normalized_counts.csv
#                                  02_DEG/tables/T2DM_DEG_full.csv     (annotation of hub genes only)
#   03_T2DM_ssGSEA_GSEA_ORA.R    : 05_genesets/*.gmt (Hallmark, Reactome, KEGG, GO_BP, Immune_panel)
#                                  (or pass another folder of .gmt files as GENESET_DIR)
#
# Analyses:
#   9.1 preprocessing   expression + variance filters, sample clustering / outlier flags (Z.k),
#                       technical-variable check (PCs vs group, batch, depth), goodSamplesGenes
#   9.2 network         soft-threshold diagnostics (power not inflated to force the fit), module detection
#   9.3 module-trait    eigengene ~ T2D status (correlation, t statistic, p, BH), batch-adjusted sensitivity,
#                       technical covariates, clinical covariates only if present and complete
#   9.4 enrichment      hypergeometric ORA per module, background = ALL network genes, BH; eight
#                       immune/inflammatory categories + the a-priori immune panel
#   9.5 hub genes       kME, intramodular connectivity, gene significance, immune annotation, tiering
#                       (connectivity alone is never called a disease hub)
#   9.6 stability       alternative gene filters / correlation / merge / min size / deep split / outlier-removed
#                       networks, plus repeated 80 % subsampling; per-module Jaccard recovery and ARI
# Module colours are arbitrary labels: never compare colours between T2DM and DKD networks.

# Memory  : about 1 GB per 5,000 genes during TOM calculation; the 7,500-gene sensitivity network needs ~3 GB.
# =============================================================================


# ---- 0. Packages -------------------------------------------------------------
.args       <- commandArgs(trailingOnly = TRUE)
OUT_ROOT    <- if (length(.args) >= 1) .args[1] else "T2DM_DEG_Results"
N_SUBSAMPLE <- if (length(.args) >= 2) as.integer(.args[2]) else 20L
GENESET_DIR <- if (length(.args) >= 3) .args[3] else file.path(OUT_ROOT, "05_genesets")
if (length(N_SUBSAMPLE) != 1L || is.na(N_SUBSAMPLE) || N_SUBSAMPLE < 0L) stop("N_SUBSAMPLE must be a single non-negative integer (0 skips subsampling).")

req_cran <- c("ggplot2", "patchwork", "pheatmap", "matrixStats", "scales", "viridisLite", "WGCNA")
req_bioc <- c("impute", "preprocessCore")          # required by WGCNA
all_req <- c(req_cran, req_bioc)
miss <- all_req[!vapply(all_req, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  stop("Missing packages: ", paste(miss, collapse = ", "), "\nInstall with:\n",
       if (length(intersect(miss, req_cran)))
         sprintf("  install.packages(c(%s))\n", paste(sprintf('"%s"', intersect(miss, req_cran)), collapse = ", ")),
       if (length(intersect(miss, req_bioc)))
         sprintf("  BiocManager::install(c(%s))\n", paste(sprintf('"%s"', intersect(miss, req_bioc)), collapse = ", ")))
}
has_ragg <- requireNamespace("ragg", quietly = TRUE)
if (.Platform$OS.type == "unix")
  for (lc in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(WGCNA) })
SEED <- 20261012
set.seed(SEED)
options(stringsAsFactors = FALSE)
n_cores <- parallel::detectCores(logical = TRUE)
if (length(n_cores) != 1L || is.na(n_cores) || n_cores < 2L) n_cores <- 2L
N_THREADS <- max(1L, min(4L, as.integer(n_cores) - 1L))
tryCatch(WGCNA::allowWGCNAThreads(nThreads = N_THREADS), error = function(e) { N_THREADS <<- 1L })

# ---- 1. Configuration -----------------------------------------------------------
CASE <- "T2D"; CTRL <- "ND"
EXPR_MATRIX    <- "design_aware"    # downstream network: design-aware VST; blind VST is primarily for QC if many genes differ
EXPR_MIN_COUNT <- 10                 # gene kept if normalised count >= 10 ...
EXPR_MIN_FRAC  <- 0.30               # ... in >= 30 % of samples (removes consistently low-expressed genes)
N_GENES_PRIMARY <- 5000              # most variable genes (MAD of VST) in the primary network
SENS_N_GENES   <- c(3000, 7500)      # alternative variance filters (sensitivity); 7,500 needs ~3 GB RAM
POWERS         <- c(1:10, seq(12, 30, 2))
SFT_R2         <- 0.85               # target signed scale-free fit (SFT.R.sq with negative slope)
POWER_CAP      <- 20                 # never raise the power above this to force the fit
MIN_MODULE     <- 30                 # primary minimum module size
SENS_MIN_MODULE <- c(20, 50)
MERGE_CUT      <- 0.25               # primary merge height (eigengene dissimilarity)
SENS_MERGE     <- c(0.15, 0.35)
DEEP_SPLIT     <- 2                  # primary cutreeDynamic deepSplit
SENS_DEEP      <- c(1, 3)
MAXPO          <- 0.05               # bicor maxPOutliers
OUTLIER_Z      <- -2.5               # sample flagged when standardised connectivity Z.k < this (flag only, not removed)
EXCLUDE_SAMPLES <- character(0)      # GSM ids to drop before the network (default: none)
SUBSAMPLE_FRAC <- 0.80               # fraction of samples kept in each subsampling repeat (stratified by group)
STABLE_JACCARD <- 0.60; STABLE_FRAC <- 0.80      # a module is "Stable" if median Jaccard >= 0.6 and recovered (Jaccard >= 0.5) in >= 80 % of repeats
PADJ_CUT       <- 0.05               # BH criterion for module-trait and enrichment calls
HUB_KME        <- 0.70               # hub candidate: kME >= 0.70 in its own module ...
HUB_GS_PADJ    <- 0.05              # ... and BH-adjusted gene-significance p < 0.05 (same direction as the module)
ORA_MIN <- 10; ORA_MAX <- 500; PANEL_MIN <- 5
N_HUB_TOP      <- 20                 # genes per module in the top-hub table
N_CYTO         <- 30                 # genes per module in the Cytoscape export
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

# ---- 2. Folders, logging, plotting helpers ----------------------------------------
if (!dir.exists(OUT_ROOT)) stop("OUT_ROOT '", OUT_ROOT, "' not found. Run 00_01_T2DM_Metadata_QC_DEG.R first (or pass its output folder).")
D <- list(in_meta = file.path(OUT_ROOT, "00_metadata"), in_qc = file.path(OUT_ROOT, "01_QC", "tables"), in_deg = file.path(OUT_ROOT, "02_DEG", "tables"),
          in_expr = file.path(OUT_ROOT, "02_DEG", "expression_matrices"),
          tab = file.path(OUT_ROOT, "10_WGCNA", "tables"), fig = file.path(OUT_ROOT, "10_WGCNA", "figures"), obj = file.path(OUT_ROOT, "10_WGCNA", "objects"),
          logs = file.path(OUT_ROOT, "04_logs"))
invisible(lapply(D[c("tab", "fig", "obj", "logs")], dir.create, recursive = TRUE, showWarnings = FALSE))
LOG_FILE <- file.path(D$logs, "wgcna_run_log.txt"); if (file.exists(LOG_FILE)) invisible(file.remove(LOG_FILE))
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
is_immune <- function(x, coll) grepl(IMMUNE_REGEX, toupper(x)) | coll == "Immune_panel"
pw_label <- function(x) { l <- gsub("_", " ", sub("^(HALLMARK|REACTOME|KEGG|GOBP|GO)_", "", x))
  ifelse(grepl("^HALLMARK_", x), l, paste0(toupper(substr(l, 1, 1)), tolower(substring(l, 2)))) }
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
logmsg("T2DM WGCNA started; OUT_ROOT = ", normalizePath(OUT_ROOT), "; WGCNA ", as.character(packageVersion("WGCNA")), "; threads = ", N_THREADS)

# ---- 3. Inputs (from the DEG script) and preprocessing -----------------------------------
need <- c(file.path(D$in_meta, "metadata_primary_T2DM_vs_ND.csv"), file.path(D$in_expr, sprintf("T2DM_VST_%s_matrix.csv", EXPR_MATRIX)),
          file.path(D$in_expr, "T2DM_normalized_counts.csv"), file.path(D$in_deg, "T2DM_DEG_full.csv"))
if (any(!file.exists(need))) stop("Missing DEG-script outputs:\n  ", paste(need[!file.exists(need)], collapse = "\n  "))
gmt_f <- file.path(GENESET_DIR, GMT_FILES)
if (any(!file.exists(gmt_f))) stop("Gene-set files not found in '", GENESET_DIR, "': ", paste(GMT_FILES[!file.exists(gmt_f)], collapse = ", "),
                                   "\nRun 03_T2DM_ssGSEA_GSEA_ORA.R first (it writes 05_genesets/*.gmt) or pass a folder with these .gmt files.")
md  <- read.csv(need[1], check.names = FALSE)
ex  <- read.csv(need[2], check.names = FALSE)
nc  <- read.csv(need[3], check.names = FALSE)
deg <- read.csv(need[4], check.names = FALSE)
md <- md[md$group %in% c(CTRL, CASE) & !md$GSM %in% EXCLUDE_SAMPLES, ]
if (!all(md$GSM %in% names(ex)) || !all(md$GSM %in% names(nc))) stop("Samples in metadata are missing from the expression matrices")
md$group <- factor(md$group, levels = c(CTRL, CASE)); md$batch <- factor(md$batch); rownames(md) <- md$GSM
if (file.exists(file.path(D$in_qc, "QC_sample_summary.csv"))) {
  qc <- read.csv(file.path(D$in_qc, "QC_sample_summary.csv"), check.names = FALSE)
  if (!"GSM" %in% names(qc)) {
    logmsg("QC_sample_summary.csv has no GSM column; optional QC traits were skipped")
  } else {
    if ("library_size" %in% names(qc)) {
      lib_size <- suppressWarnings(as.numeric(qc$library_size[match(md$GSM, qc$GSM)]))
      if (all(is.finite(lib_size)) && all(lib_size > 0) && length(unique(lib_size)) > 1L) {
        md$log10_library_size <- log10(lib_size)
      } else {
        logmsg("Optional library-size trait skipped: values are missing, non-positive, or constant after sample matching")
      }
    } else {
      logmsg("Optional QC column 'library_size' not found; library-size trait skipped")
    }
    if ("detected_genes_ge_min_count" %in% names(qc)) {
      detected <- suppressWarnings(as.numeric(qc$detected_genes_ge_min_count[match(md$GSM, qc$GSM)]))
      if (all(is.finite(detected)) && length(unique(detected)) > 1L) {
        md$detected_genes <- detected
      } else {
        logmsg("Optional detected-gene trait skipped: values are missing or constant after sample matching")
      }
    } else {
      logmsg("Optional QC column 'detected_genes_ge_min_count' not found; detected-gene trait skipped")
    }
  }
}
# clinical covariates: used only if present AND complete (GSE164416 deposits none of these)
cov_cols <- names(md)[grepl("^(sm_)?(age|sex|gender|bmi|hba1c|glucose)", names(md), ignore.case = TRUE)]
clin <- character(0)
for (cc in cov_cols) { x <- md[[cc]]; if (anyNA(x) || any(x %in% c("", "NA")) || length(unique(x)) < 2) next
  xn <- suppressWarnings(as.numeric(x)); if (anyNA(xn)) { if (length(unique(x)) != 2) next; xn <- as.numeric(factor(x)) - 1 }; md[[paste0("clin_", cc)]] <- xn; clin <- c(clin, paste0("clin_", cc)) }
logmsg("Clinical covariates available: ", if (length(clin)) paste(clin, collapse = ", ") else "none (age, sex, BMI, HbA1c are not deposited for GSE164416)")

sym <- ex$symbol; gid <- as.character(ex$GeneID)
ok  <- !is.na(sym) & nzchar(sym) & !grepl("^GeneID:", sym)
mat <- as.matrix(ex[ok, md$GSM]); storage.mode(mat) <- "double"; sym <- sym[ok]; gid <- gid[ok]
o <- order(rowMeans(mat), decreasing = TRUE); mat <- mat[o, ]; sym <- sym[o]; gid <- gid[o]       # duplicate symbols: highest mean VST
dup <- duplicated(sym); mat <- mat[!dup, ]; gid <- gid[!dup]; rownames(mat) <- sym[!dup]
ncm <- as.matrix(nc[match(gid, as.character(nc$GeneID)), md$GSM]); rownames(ncm) <- rownames(mat); storage.mode(ncm) <- "double"
if (any(!is.finite(mat))) stop("Non-finite values in the VST matrix")
n_s <- ncol(mat)
keep_expr <- rowSums(ncm >= EXPR_MIN_COUNT, na.rm = TRUE) >= ceiling(EXPR_MIN_FRAC * n_s)
gmad <- matrixStats::rowMads(mat)
pool <- keep_expr & gmad > 0
pool_genes <- rownames(mat)[pool][order(-gmad[pool])]
logmsg(sprintf("Samples: %d (%d %s, %d %s). Genes with symbols: %d; expression filter (>= %g normalised counts in >= %d%% of samples): %d retained; non-zero MAD: %d in the candidate pool",
               n_s, sum(md$group == CASE), CASE, sum(md$group == CTRL), CTRL, nrow(mat), EXPR_MIN_COUNT, round(100 * EXPR_MIN_FRAC), sum(keep_expr), length(pool_genes)))
select_top <- function(n) head(pool_genes, n)
N_PRIM <- min(N_GENES_PRIMARY, length(pool_genes))
dat <- t(mat[select_top(N_PRIM), , drop = FALSE])                     # samples x genes
gsg <- goodSamplesGenes(dat, verbose = 0)
if (!gsg$allOK) { dat <- dat[gsg$goodSamples, gsg$goodGenes]; logmsg("goodSamplesGenes removed ", sum(!gsg$goodGenes), " genes and ", sum(!gsg$goodSamples), " samples") } else logmsg("goodSamplesGenes: all samples and genes pass")
md <- md[rownames(dat), ]; group01 <- as.numeric(md$group == CASE); names(group01) <- md$GSM
logmsg(sprintf("Primary network input: %d samples x %d genes (top %d by MAD of VST%s)", nrow(dat), ncol(dat), N_PRIM, ""))
wcsv(data.frame(gene = colnames(dat), MAD_VST = gmad[colnames(dat)], mean_VST = rowMeans(mat[colnames(dat), ]), row.names = NULL), D$tab, "T2DM_WGCNA_input_genes.csv")

# sample outlier diagnostics (flag only): hierarchical clustering + standardised connectivity Z.k
A_s <- adjacency(t(dat), type = "distance"); kz <- rowSums(A_s) - 1; kz_sd <- sd(kz); Zk <- if (is.finite(kz_sd) && kz_sd > 0) (kz - mean(kz)) / kz_sd else rep(0, length(kz)); names(Zk) <- rownames(dat)
sample_tree <- hclust(dist(dat), method = "average")
flagged <- names(Zk)[Zk < OUTLIER_Z]
logmsg("Sample outlier flags (Z.k < ", OUTLIER_Z, "): ", if (length(flagged)) paste(flagged, collapse = ", ") else "none", " (flagged samples are kept in the primary network and tested in the sensitivity analysis)")
outlier_tab <- data.frame(GSM = md$GSM, label = md$label, group = md$group, batch = md$batch,
                           Z_k = as.numeric(Zk[md$GSM]), flagged_outlier = md$GSM %in% flagged,
                           stringsAsFactors = FALSE)
if ("log10_library_size" %in% names(md)) outlier_tab$log10_library_size <- md$log10_library_size
if ("detected_genes" %in% names(md)) outlier_tab$detected_genes <- md$detected_genes
wcsv(outlier_tab, D$tab, "T2DM_WGCNA_sample_outlier_diagnostics.csv")

# technical variables vs the main axes of variation
pca <- prcomp(dat, center = TRUE, scale. = FALSE); npc <- 5
ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
r2lm <- function(y, x) { f <- lm(y ~ x); s <- summary(f); c(R2 = unname(s$r.squared), p = unname(pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE))) }
tv <- list(Group = md$group, Batch = md$batch)
if ("log10_library_size" %in% names(md)) tv[["Library size (log10)"]] <- md$log10_library_size
if ("detected_genes" %in% names(md)) tv[["Detected genes"]] <- md$detected_genes

# Skip optional PCA traits that are absent, all-missing, constant, or too incomplete to test.
pc_assoc_rows <- list()
for (i in seq_len(min(npc, ncol(pca$x)))) {
  y <- pca$x[, i]
  for (v in names(tv)) {
    x <- tv[[v]]
    if (length(x) != length(y)) next
    ok <- is.finite(y) & !is.na(x)
    if (is.numeric(x)) ok <- ok & is.finite(x)
    if (sum(ok) < 4L) { logmsg("PCA association skipped for ", v, " vs PC", i, ": fewer than 4 complete samples"); next }
    xx <- x[ok]
    if (is.factor(xx)) xx <- droplevels(xx)
    if (length(unique(xx)) < 2L) { logmsg("PCA association skipped for ", v, " vs PC", i, ": variable is constant"); next }
    r <- tryCatch(r2lm(y[ok], xx), error = function(e) c(R2 = NA_real_, p = NA_real_))
    if (!all(is.finite(r))) { logmsg("PCA association failed for ", v, " vs PC", i, ": ", paste(r, collapse = ",")); next }
    pc_assoc_rows[[length(pc_assoc_rows) + 1L]] <- data.frame(
      PC = paste0("PC", i), variance_explained_pct = ve[i], variable = v,
      n_complete = sum(ok), R2 = unname(r[["R2"]]), p = unname(r[["p"]]),
      stringsAsFactors = FALSE)
  }
}
pc_assoc <- if (length(pc_assoc_rows)) do.call(rbind, pc_assoc_rows) else
  data.frame(PC = character(), variance_explained_pct = numeric(), variable = character(),
             n_complete = integer(), R2 = numeric(), p = numeric(), stringsAsFactors = FALSE)
pc_assoc$padj_BH <- p.adjust(pc_assoc$p, "BH")
wcsv(pc_assoc, D$tab, "T2DM_WGCNA_PC_technical_association.csv")
dominant <- pc_assoc[pc_assoc$PC == "PC1" & pc_assoc$variable != "Group" & pc_assoc$R2 > 0.5, ]
if (nrow(dominant)) logmsg("WARNING: PC1 is dominated by a technical variable (R2 > 0.5): ", paste(sprintf("%s R2 = %.2f", dominant$variable, dominant$R2), collapse = "; "), "; module-trait results must be read with the batch sensitivity")
logmsg("PC1-PC5 variance explained: ", paste(sprintf("%.1f%%", ve[1:npc]), collapse = ", "))

# ---- 4. Soft-threshold selection -------------------------------------------------------
logmsg("pickSoftThreshold: signed network, bicor, powers ", min(POWERS), "-", max(POWERS))
invisible(capture.output(sft <- pickSoftThreshold(dat, powerVector = POWERS, networkType = "signed", corFnc = "bicor", corOptions = list(maxPOutliers = MAXPO), verbose = 0)))
fi <- sft$fitIndices; fi$signed_R2 <- -sign(fi$slope) * fi$SFT.R.sq
cand <- fi$Power[fi$signed_R2 >= SFT_R2 & fi$Power <= POWER_CAP]
if (length(cand)) { POWER <- min(cand); power_rule <- sprintf("lowest power with signed scale-free R2 >= %.2f (<= %d)", SFT_R2, POWER_CAP)
} else { POWER <- if (n_s < 20) 18 else if (n_s < 30) 16 else if (n_s < 40) 14 else 12
  power_rule <- sprintf("scale-free R2 >= %.2f not reached at power <= %d; WGCNA default for signed networks with %d samples used (power not raised to force the fit)", SFT_R2, POWER_CAP, n_s) }
logmsg("Soft-threshold power = ", POWER, " [", power_rule, "]; signed R2 at power ", POWER, " = ", round(fi$signed_R2[fi$Power == POWER], 3), ", mean connectivity = ", round(fi$mean.k.[fi$Power == POWER], 1))
fi$selected <- fi$Power == POWER; wcsv(fi, D$tab, "T2DM_WGCNA_soft_threshold.csv")

# ---- 5. Network construction ---------------------------------------------------------------------------
# corFnc: "bicor" (primary) or "cor"; returns module colours (after eigengene merging) and, optionally, the adjacency / tree
build_net <- function(x, power, minMod = MIN_MODULE, mergeCut = MERGE_CUT, deep = DEEP_SPLIT, corFnc = "bicor", keep = FALSE) {
  co <- if (corFnc == "bicor") list(maxPOutliers = MAXPO) else list(use = "p")
  adj <- adjacency(x, power = power, type = "signed", corFnc = corFnc, corOptions = co)
  TOM <- TOMsimilarity(adj, TOMType = "signed", verbose = 0); dissTOM <- 1 - TOM; rm(TOM)
  tree <- hclust(as.dist(dissTOM), method = "average")
  r <- recut(x, tree, dissTOM, minMod, mergeCut, deep)
  if (keep) { r$adj <- adj; r$tree <- tree; r$dissTOM <- dissTOM }
  r
}
recut <- function(x, tree, dissTOM, minMod, mergeCut, deep) {
  dyn <- cutreeDynamic(dendro = tree, distM = dissTOM, deepSplit = deep, pamRespectsDendro = FALSE, minClusterSize = minMod, verbose = 0)
  dynCol <- labels2colors(dyn); names(dynCol) <- colnames(x)
  mg <- mergeCloseModules(x, dynCol, cutHeight = mergeCut, verbose = 0)
  cols <- as.character(mg$colors); names(cols) <- colnames(x)
  list(dyn_colors = dynCol, colors = cols)
}
logmsg("Building the primary network (bicor, signed, power ", POWER, ", min module size ", MIN_MODULE, ", merge cut ", MERGE_CUT, ")")
t0 <- Sys.time()
net <- build_net(dat, POWER, keep = TRUE)
colors <- net$colors
MEall <- orderMEs(moduleEigengenes(dat, colors = colors)$eigengenes)
mods <- setdiff(sub("^ME", "", names(MEall)), "grey")
logmsg(sprintf("Network built in %.1f min: %d modules (%d before merging), %d of %d genes assigned (%d unassigned/grey)", as.numeric(difftime(Sys.time(), t0, units = "mins")),
               length(mods), length(setdiff(unique(net$dyn_colors), "grey")), sum(colors != "grey"), length(colors), sum(colors == "grey")))
mod_size <- table(colors)[mods]
if (!length(mods)) stop("No module detected; check the input")
MEs <- MEall[, paste0("ME", mods), drop = FALSE]; rownames(MEs) <- rownames(dat)
wcsv(data.frame(sample = rownames(MEs), group = md$group, batch = md$batch, MEs, check.names = FALSE), D$tab, "T2DM_WGCNA_module_eigengenes.csv")


# ---- 6. Module-trait associations -----------------------------------------------------------
n <- nrow(dat); batch_ok <- nlevels(md$batch) > 1
mt <- do.call(rbind, lapply(mods, function(m) {
  me <- MEs[[paste0("ME", m)]]; r <- cor(me, group01); tstat <- r * sqrt((n - 2) / (1 - r^2))
  p_adj <- NA_real_
  if (batch_ok) { des <- model.matrix(~ batch + group01, data = data.frame(batch = md$batch, group01 = group01)); if (qr(des)$rank == ncol(des)) p_adj <- summary(lm(me ~ batch + group01, data = data.frame(me, batch = md$batch, group01)))$coefficients["group01", 4] }
  br <- if (batch_ok) r2lm(me, md$batch) else c(R2 = NA_real_, p = NA_real_)
  data.frame(module = m, n_genes = as.integer(mod_size[m]), cor_T2D = r, t_statistic = tstat, pvalue = corPvalueStudent(r, n),
             mean_ME_T2D = mean(me[group01 == 1]), mean_ME_ND = mean(me[group01 == 0]), ME_diff_T2D_minus_ND = mean(me[group01 == 1]) - mean(me[group01 == 0]),
             welch_p = t.test(me[group01 == 1], me[group01 == 0])$p.value, p_batch_adjusted = p_adj, batch_R2 = br[["R2"]], batch_p = br[["p"]])
}))
mt$padj_BH <- p.adjust(mt$pvalue, "BH"); mt$padj_BH_batch_adjusted <- p.adjust(mt$p_batch_adjusted, "BH"); mt$padj_BH_batch <- p.adjust(mt$batch_p, "BH")
mt$direction <- ifelse(mt$padj_BH < PADJ_CUT, ifelse(mt$cor_T2D > 0, "Higher in T2D", "Lower in T2D"), "NS")
mt$robust_to_batch_adjustment <- ifelse(is.na(mt$padj_BH_batch_adjusted), NA, mt$padj_BH < PADJ_CUT & mt$padj_BH_batch_adjusted < PADJ_CUT & sign(mt$cor_T2D) == sign(mt$ME_diff_T2D_minus_ND))
mt <- mt[order(mt$pvalue), ]
sig_mods <- mt$module[mt$padj_BH < PADJ_CUT]
logmsg(sprintf("Module-trait (T2D vs ND): %d modules tested | BH < %g: %d (%d higher / %d lower in T2D): %s", nrow(mt), PADJ_CUT, length(sig_mods), sum(mt$direction == "Higher in T2D"), sum(mt$direction == "Lower in T2D"),
               if (length(sig_mods)) paste(sig_mods, collapse = ", ") else "none"))
# further traits: technical (depth) and clinical covariates, if available
num_tr <- intersect(c("log10_library_size", "detected_genes", clin), names(md))
tr_long <- do.call(rbind, c(list(data.frame(trait = "T2D status (T2D = 1)", type = "binary, Pearson", module = mt$module, estimate = mt$cor_T2D, statistic = mt$t_statistic, pvalue = mt$pvalue, padj_BH = mt$padj_BH)),
  list(if (batch_ok) data.frame(trait = "Library-prep batch (ANOVA R2)", type = "categorical, R2", module = mt$module, estimate = mt$batch_R2, statistic = NA_real_, pvalue = mt$batch_p, padj_BH = mt$padj_BH_batch)),
  lapply(num_tr, function(tn) { x <- md[[tn]]; r <- vapply(mods, function(m) cor(MEs[[paste0("ME", m)]], x), 1); p <- corPvalueStudent(r, n)
    data.frame(trait = tn, type = "continuous, Pearson", module = mods, estimate = r, statistic = r * sqrt((n - 2) / (1 - r^2)), pvalue = p, padj_BH = p.adjust(p, "BH")) })))
wcsv(mt, D$tab, "T2DM_WGCNA_module_T2D_association.csv"); wcsv(tr_long, D$tab, "T2DM_WGCNA_module_trait_all.csv")

# ---- 7. Module enrichment; background = ALL genes supplied to the network ---------------------

read_gmt <- function(f) { L <- strsplit(readLines(f, warn = FALSE), "\t"); L <- L[lengths(L) >= 3]
  setNames(lapply(L, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])])), vapply(L, `[`, "", 1)) }
prep_sets <- function(sets, universe, mn, mx) { s <- lapply(sets, function(g) intersect(g, universe)); s[lengths(s) >= mn & lengths(s) <= mx] }
lim <- function(cn, mn) if (cn == "Immune_panel") PANEL_MIN else mn
ora_core <- function(genes, sets, N) {
  n <- length(genes); K <- lengths(sets); k <- vapply(sets, function(s) sum(s %in% genes), 1L)
  p <- phyper(k - 1L, K, N - K, n, lower.tail = FALSE)
  or <- ((k + 0.5) * (N - K - n + k + 0.5)) / ((K - k + 0.5) * (n - k + 0.5))           # Haldane-corrected odds ratio
  ov <- character(length(sets)); pos <- which(k > 0); ov[pos] <- vapply(sets[pos], function(s) paste(sort(intersect(s, genes)), collapse = ";"), "")
  data.frame(pathway = names(sets), set_size = K, overlap = k, list_size = n, background_size = N, gene_ratio = k / n, bg_ratio = K / N,
             fold_enrichment = (k / n) / (K / N), odds_ratio = or, pvalue = p, genes = ov, stringsAsFactors = FALSE)
}

colls <- names(GMT_FILES)
raw_sets <- setNames(lapply(gmt_f, read_gmt), colls)
bg <- colnames(dat)
sets_ora <- Map(function(s, cn) prep_sets(s, bg, lim(cn, ORA_MIN), ORA_MAX), raw_sets, names(raw_sets))
logmsg("Enrichment background = ", length(bg), " network genes; sets tested: ", paste(sprintf("%s %d", colls, lengths(sets_ora)), collapse = " | "))
ora_list <- list()
for (m in mods) {
  g <- colnames(dat)[colors == m]
  res <- lapply(colls, function(cn) { r <- ora_core(g, sets_ora[[cn]], length(bg)); r$collection <- cn; r$padj_BH <- p.adjust(r$pvalue, "BH"); r })   # BH within module x collection
  r <- do.call(rbind, res); r$module <- m; ora_list[[m]] <- r
}
ora <- do.call(rbind, ora_list); rownames(ora) <- NULL
ora$padj_BH_pooled <- p.adjust(ora$pvalue, "BH")                                   # BH across all modules and collections
ora$immune_related <- is_immune(ora$pathway, ora$collection)
ora$significant <- ora$padj_BH < PADJ_CUT & ora$overlap > 0
ora <- ora[, c("module", "collection", "pathway", "set_size", "overlap", "list_size", "background_size", "gene_ratio", "bg_ratio", "fold_enrichment", "odds_ratio",
               "pvalue", "padj_BH", "padj_BH_pooled", "significant", "immune_related", "genes")]
ora <- ora[order(ora$module, ora$collection, ora$pvalue), ]
wcsv(ora, D$tab, "T2DM_WGCNA_module_enrichment_all_tested.csv")
wcsv(ora[ora$significant, ], D$tab, "T2DM_WGCNA_module_enrichment_FDR05.csv")
wcsv(ora[ora$significant & ora$immune_related, ], D$tab, "T2DM_WGCNA_module_enrichment_immune_inflammatory_FDR05.csv")
cat_tab <- do.call(rbind, lapply(mods, function(m) do.call(rbind, lapply(names(IMMUNE_CATS), function(ct) {
  x <- ora[ora$module == m & ora$collection != "Immune_panel" & grepl(IMMUNE_CATS[[ct]], toupper(ora$pathway)), ]; xs <- x[x$significant, ]
  px <- ora[ora$module == m & ora$collection == "Immune_panel", ]; px <- px[PANEL_CAT[px$pathway] %in% ct, ]
  data.frame(module = m, category = ct, n_pathways_tested = nrow(x), n_significant_pathways = nrow(xs), min_padj_pathways = if (nrow(x)) min(x$padj_BH) else NA_real_,
             top_pathway = if (nrow(xs)) xs$pathway[which.min(xs$padj_BH)] else NA_character_,
             panels_significant = if (sum(px$significant)) paste(px$pathway[px$significant], collapse = ";") else NA_character_, min_padj_panel = if (nrow(px)) min(px$padj_BH) else NA_real_,
             category_supported = nrow(xs) > 0 || sum(px$significant) > 0, stringsAsFactors = FALSE) }))))
wcsv(cat_tab, D$tab, "T2DM_WGCNA_module_immune_category_enrichment.csv")
imm_mod <- do.call(rbind, lapply(mods, function(m) { x <- ora[ora$module == m & ora$significant & ora$immune_related, ]
  data.frame(module = m, n_significant_immune_sets = nrow(x), best_immune_set = if (nrow(x)) x$pathway[which.min(x$padj_BH)] else NA_character_,
             best_immune_padj = if (nrow(x)) min(x$padj_BH) else NA_real_, immune_inflammatory_module = nrow(x) > 0,
             categories_supported = paste(cat_tab$category[cat_tab$module == m & cat_tab$category_supported], collapse = ";")) }))
logmsg("Immune/inflammatory-enriched modules (>= 1 FDR-significant immune set): ", if (any(imm_mod$immune_inflammatory_module)) paste(imm_mod$module[imm_mod$immune_inflammatory_module], collapse = ", ") else "none")

# ---- 8. Gene-level statistics and hub genes ----------------------------------------------------
kME_all <- bicor(dat, as.matrix(MEs), maxPOutliers = MAXPO); colnames(kME_all) <- paste0("kME_", mods)
kME_own <- kME_all[cbind(seq_len(ncol(dat)), match(paste0("kME_", colors), colnames(kME_all)))]
kME_own[colors == "grey"] <- NA
imc <- intramodularConnectivity(net$adj, colors, scaleByMax = FALSE)
gs_r <- as.numeric(cor(dat, group01)); gs_p <- corPvalueStudent(gs_r, n)
du <- deg[order(-abs(deg$stat)), ]; du <- du[!duplicated(du$symbol), ]; mi <- match(colnames(dat), du$symbol)
panel_of <- vapply(colnames(dat), function(g) paste(names(raw_sets$Immune_panel)[vapply(raw_sets$Immune_panel, function(s) g %in% s, TRUE)], collapse = ";"), "")
n_imm_path <- setNames(integer(ncol(dat)), colnames(dat))
for (m in mods) { rows <- ora[ora$module == m & ora$significant & ora$immune_related & ora$collection != "Immune_panel", ]
  if (nrow(rows)) { tb <- table(unlist(strsplit(rows$genes, ";"))); gm <- intersect(names(tb), colnames(dat)[colors == m]); n_imm_path[gm] <- as.integer(tb[gm]) } }
gene_tab <- data.frame(gene = colnames(dat), module = colors, kME_own = kME_own, kME_p = corPvalueStudent(kME_own, n), kME_all, kTotal = imc$kTotal, kWithin = imc$kWithin, kOut = imc$kOut, kDiff = imc$kDiff,
                       GS_T2D = gs_r, GS_p = gs_p, GS_padj_BH = p.adjust(gs_p, "BH"),
                       log2FC_DESeq2 = du$log2FoldChange[mi], padj_DESeq2 = du$padj[mi], DEG_primary = du$DEG_primary[mi],
                       in_immune_panel = nzchar(panel_of), immune_panels = panel_of, n_sig_immune_pathways_in_module = n_imm_path, row.names = NULL)
gene_tab$module_cor_T2D <- mt$cor_T2D[match(gene_tab$module, mt$module)]; gene_tab$module_padj_BH <- mt$padj_BH[match(gene_tab$module, mt$module)]
gene_tab$module_significant <- gene_tab$module %in% sig_mods
gene_tab$hub_candidate <- gene_tab$module_significant & !is.na(gene_tab$kME_own) & gene_tab$kME_own >= HUB_KME & gene_tab$GS_padj_BH < HUB_GS_PADJ & sign(gene_tab$GS_T2D) == sign(gene_tab$module_cor_T2D)
gene_tab$hub_tier <- ifelse(!gene_tab$hub_candidate, NA, ifelse(gene_tab$n_sig_immune_pathways_in_module > 0, "A: hub + member of an FDR-significant immune/inflammatory module pathway",
                     ifelse(gene_tab$in_immune_panel, "B: hub + a-priori immune panel gene", "C: hub, no immune annotation")))
gene_tab <- gene_tab[order(gene_tab$module, -gene_tab$kME_own), ]
wcsv(gene_tab, D$tab, "T2DM_WGCNA_gene_module_membership_all_genes.csv")
hubs <- gene_tab[gene_tab$hub_candidate, ]
wcsv(hubs, D$tab, "T2DM_WGCNA_hub_genes.csv")
top_hubs <- do.call(rbind, lapply(sig_mods, function(m) head(hubs[hubs$module == m, ], N_HUB_TOP)))
wcsv(if (is.null(top_hubs)) hubs else top_hubs, D$tab, "T2DM_WGCNA_top_hubs_per_module.csv")
logmsg(sprintf("Hub candidates (kME >= %.2f, BH GS < %g, same direction as module) in %d significant modules: %d genes (tier A %d, B %d, C %d)", HUB_KME, HUB_GS_PADJ, length(sig_mods), nrow(hubs),
               sum(grepl("^A", hubs$hub_tier)), sum(grepl("^B", hubs$hub_tier)), sum(grepl("^C", hubs$hub_tier))))
# Cytoscape export (top genes by kME in each significant module)
for (m in sig_mods) {
  gm <- gene_tab[gene_tab$module == m, ]; gm <- head(gm[order(-gm$kME_own), ], N_CYTO); g <- gm$gene
  a <- net$adj[g, g]; ed <- which(upper.tri(a), arr.ind = TRUE); e <- data.frame(from = g[ed[, 1]], to = g[ed[, 2]], adjacency = a[ed]); e <- e[e$adjacency >= median(e$adjacency), ]
  wcsv(e, D$tab, paste0("T2DM_WGCNA_cytoscape_edges_", m, ".csv"))
  wcsv(gm[, c("gene", "module", "kME_own", "kWithin", "GS_T2D", "log2FC_DESeq2", "in_immune_panel", "hub_tier")], D$tab, paste0("T2DM_WGCNA_cytoscape_nodes_", m, ".csv"))
}


# ---- 9. Module stability and sensitivity-----------------------------------------------------
ari <- function(a, b) { tb <- table(a, b); nn <- sum(tb); sc <- function(x) sum(choose(x, 2)); si <- sc(rowSums(tb)); sj <- sc(colSums(tb)); e <- si * sj / choose(nn, 2)
  if (isTRUE(all.equal(0.5 * (si + sj), e))) return(NA_real_); (sc(tb) - e) / (0.5 * (si + sj) - e) }
mod_compare <- function(ref_col, new_col, new_dat, new_g01) {
  shared <- intersect(names(ref_col), names(new_col)); rc <- ref_col[shared]; nw <- new_col[shared]
  newm <- setdiff(unique(nw), "grey")
  me_new <- if (length(newm)) moduleEigengenes(new_dat[, shared, drop = FALSE], colors = nw)$eigengenes else NULL
  pm <- do.call(rbind, lapply(mods, function(m) {
    R <- names(rc)[rc == m]
    jj <- vapply(newm, function(mm) { M <- names(nw)[nw == mm]; length(intersect(R, M)) / length(union(R, M)) }, 1)
    b <- if (length(jj)) names(which.max(jj)) else NA_character_
    data.frame(module = m, n_ref_genes_shared = length(R), best_match = b, jaccard = if (length(jj)) max(jj) else 0, frac_assigned = mean(nw[R] != "grey"),
               cor_T2D_in_config = if (!is.na(b)) cor(me_new[[paste0("ME", b)]], new_g01) else NA_real_) }))
  keep <- rc != "grey"
  list(pm = pm, ari = ari(rc[keep], nw[keep]), n_modules = length(newm))
}
cfg_res <- list(); cfg_ari <- list()
add_cfg <- function(name, cols, dd, g01, note) { r <- mod_compare(colors, cols, dd, g01); r$pm$config <- name; r$pm$note <- note; cfg_res[[name]] <<- r$pm
  cfg_ari[[name]] <<- data.frame(config = name, note = note, n_modules = r$n_modules, ARI_vs_primary = r$ari); logmsg(sprintf("  sensitivity [%s]: %d modules, ARI vs primary = %.2f, modules recovered (Jaccard >= 0.5): %d of %d", name, r$n_modules, r$ari, sum(r$pm$jaccard >= 0.5), length(mods))) }
logmsg("Stability: sensitivity configurations")
for (mm in SENS_MIN_MODULE) add_cfg(sprintf("Min module size %d", mm), recut(dat, net$tree, net$dissTOM, mm, MERGE_CUT, DEEP_SPLIT)$colors, dat, group01, "re-cut of the primary tree")
for (mc in SENS_MERGE) add_cfg(sprintf("Merge cut height %.2f", mc), recut(dat, net$tree, net$dissTOM, MIN_MODULE, mc, DEEP_SPLIT)$colors, dat, group01, "re-cut of the primary tree")
for (ds in SENS_DEEP) add_cfg(sprintf("deepSplit %d", ds), recut(dat, net$tree, net$dissTOM, MIN_MODULE, MERGE_CUT, ds)$colors, dat, group01, "re-cut of the primary tree")
invisible(gc())
for (ng in SENS_N_GENES) if (ng != N_PRIM && ng <= length(pool_genes)) {
  d2 <- t(mat[select_top(ng), rownames(dat), drop = FALSE]); add_cfg(sprintf("Top %d variable genes", ng), build_net(d2, POWER)$colors, d2, group01, "network rebuilt, same power"); rm(d2); invisible(gc()) }
add_cfg("Pearson correlation", build_net(dat, POWER, corFnc = "cor")$colors, dat, group01, "network rebuilt with Pearson correlation, same power"); invisible(gc())
if (length(flagged)) { keep_s <- !rownames(dat) %in% flagged; add_cfg("Outlier-flagged samples removed", build_net(dat[keep_s, ], POWER)$colors, dat[keep_s, ], group01[keep_s], paste("removed:", paste(flagged, collapse = ","))); invisible(gc()) }
cfg_tab <- do.call(rbind, cfg_res); rownames(cfg_tab) <- NULL; cfg_ari_tab <- do.call(rbind, cfg_ari); rownames(cfg_ari_tab) <- NULL
wcsv(cfg_tab, D$tab, "T2DM_WGCNA_stability_sensitivity_by_module.csv"); wcsv(cfg_ari_tab, D$tab, "T2DM_WGCNA_stability_sensitivity_global_ARI.csv")

sub_tab <- NULL; sub_ari <- NULL
if (N_SUBSAMPLE > 0) {
  logmsg("Stability: ", N_SUBSAMPLE, " subsampling repeats (", round(100 * SUBSAMPLE_FRAC), "% of samples, stratified by group), network rebuilt each time")
  sl <- list(); sa <- numeric(0)
  for (i in seq_len(N_SUBSAMPLE)) {
    t1 <- Sys.time(); set.seed(SEED + i)
    idx <- sort(unlist(lapply(split(seq_len(n), md$group), function(ii) sample(ii, max(3, round(SUBSAMPLE_FRAC * length(ii)))))))
    r <- mod_compare(colors, build_net(dat[idx, ], POWER)$colors, dat[idx, ], group01[idx])
    r$pm$repeat_id <- i; sl[[i]] <- r$pm; sa[i] <- r$ari; rm(r); invisible(gc())
    logmsg(sprintf("  subsample %d/%d done (%.1f min)", i, N_SUBSAMPLE, as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  }
  sub_tab <- do.call(rbind, sl); sub_ari <- data.frame(repeat_id = seq_along(sa), ARI_vs_primary = sa)
  wcsv(sub_tab, D$tab, "T2DM_WGCNA_stability_subsampling_by_module.csv"); wcsv(sub_ari, D$tab, "T2DM_WGCNA_stability_subsampling_global_ARI.csv")
  logmsg(sprintf("Subsampling: median ARI vs primary = %.2f (range %.2f-%.2f)", median(sa, na.rm = TRUE), min(sa, na.rm = TRUE), max(sa, na.rm = TRUE)))
}
stab <- do.call(rbind, lapply(mods, function(m) {
  cf <- cfg_tab[cfg_tab$module == m, ]
  s <- data.frame(module = m, sens_configs = nrow(cf), sens_recovered = sum(cf$jaccard >= 0.5), sens_min_jaccard = min(cf$jaccard), sens_median_jaccard = median(cf$jaccard))
  if (!is.null(sub_tab)) { x <- sub_tab[sub_tab$module == m, ]; s$sub_median_jaccard <- median(x$jaccard); s$sub_frac_recovered <- mean(x$jaccard >= 0.5)
    s$sub_frac_same_direction <- mean(sign(x$cor_T2D_in_config) == sign(mt$cor_T2D[mt$module == m]), na.rm = TRUE)
    s$stability <- if (s$sub_median_jaccard >= STABLE_JACCARD && s$sub_frac_recovered >= STABLE_FRAC) "Stable" else if (s$sub_median_jaccard >= 0.5) "Moderate" else "Unstable"
  } else { s$sub_median_jaccard <- NA_real_; s$sub_frac_recovered <- NA_real_; s$sub_frac_same_direction <- NA_real_
    fr <- s$sens_recovered / s$sens_configs; s$stability <- if (fr >= 0.8) "Stable (configurations only)" else if (fr >= 0.5) "Moderate (configurations only)" else "Unstable (configurations only)" }
  s }))
wcsv(stab, D$tab, "T2DM_WGCNA_module_stability_summary.csv")
logmsg("Module stability: ", paste(sprintf("%s=%s", stab$module, sub(" \\(.*", "", stab$stability)), collapse = ", "))

# ---- 10. Module summary ----------------------------------------------------------------------------------------
msum <- merge(merge(mt[, c("module", "n_genes", "cor_T2D", "t_statistic", "pvalue", "padj_BH", "direction", "padj_BH_batch_adjusted", "robust_to_batch_adjustment", "batch_R2", "padj_BH_batch")], imm_mod, by = "module"), stab, by = "module")
msum$n_hub_candidates <- vapply(msum$module, function(m) sum(hubs$module == m), 1L)
msum$priority_module <- msum$padj_BH < PADJ_CUT & msum$immune_inflammatory_module & !grepl("^Unstable", msum$stability)
msum <- msum[order(msum$pvalue), ]; wcsv(msum, D$tab, "T2DM_WGCNA_module_summary.csv")
wcsv(data.frame(module = names(colors), gene = names(colors), color = unname(colors))[, c("gene", "color")], D$tab, "T2DM_WGCNA_module_assignments.csv")
logmsg("Priority modules (FDR-associated with T2D, immune/inflammatory-enriched, not unstable): ", if (any(msum$priority_module)) paste(msum$module[msum$priority_module], collapse = ", ") else "none")

# ---- 11. Figures ------------------------------------------------------------------------------------------------------
logmsg("Writing figures")
lab_mod <- setNames(sprintf("%s (n = %d)", mods, as.integer(mod_size[mods])), mods)
bcol <- setNames(viridisLite::viridis(nlevels(md$batch), end = 0.92), levels(md$batch))
cap_net <- sprintf("Signed bicor network, power %d; %d samples (%d T2D, %d ND); %d genes (top %d by MAD of %s VST).", POWER, n, sum(group01 == 1), sum(group01 == 0), ncol(dat), N_PRIM, EXPR_MATRIX)
# W01 sample clustering
save_base(function() { par(mar = c(1, 6, 3, 1)); plotDendroAndColors(sample_tree, data.frame(Group = PAL_GROUP[as.character(md$group)], Batch = bcol[as.character(md$batch)], `Z.k flag` = ifelse(md$GSM %in% flagged, "red", "white"), check.names = FALSE),
    groupLabels = c("Group", "Library-prep batch", sprintf("Z.k < %g", OUTLIER_Z)), dendroLabels = md$label, cex.dendroLabels = 0.45, hang = 0.03, addGuide = FALSE,
    main = "Sample clustering (average linkage, Euclidean distance on network input)", cex.colorLabels = 0.7) }, "W01_sample_clustering_outliers", D$fig, 11, 5.8)
# W02 technical variables vs PCs
pa <- pc_assoc; pa$lab <- sprintf("%.2f%s", pa$R2, star(pa$padj_BH)); pa$PCl <- factor(sprintf("%s (%.1f%%)", pa$PC, pa$variance_explained_pct), levels = unique(sprintf("%s (%.1f%%)", pa$PC, pa$variance_explained_pct)))
pa$variable <- factor(pa$variable, levels = rev(unique(pa$variable)))
save_gg(ggplot(pa, aes(PCl, variable, fill = R2)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = lab), size = 3.2) +
  scale_fill_gradient(low = "white", high = "#CC79A7", limits = c(0, 1), name = expression(R^2)) + labs(x = NULL, y = NULL, title = "Technical and biological variables vs principal components of the network input",
  subtitle = "R2 from a linear model of each PC on the variable; * BH < 0.05, ** < 0.01, *** < 0.001 (across all tests shown)", caption = cap_net) + theme_pub(10) + theme(axis.line = element_blank()), "W02_PC_technical_association", D$fig, 8.5, 3.4)
# W03 soft threshold
sp <- ggplot(fi, aes(Power, signed_R2)) + geom_hline(yintercept = SFT_R2, linetype = 2, colour = "grey50") + geom_line(colour = "grey40") + geom_point(aes(colour = selected, size = selected)) +
  scale_colour_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "black"), guide = "none") + scale_size_manual(values = c(`TRUE` = 3, `FALSE` = 1.6), guide = "none") +
  labs(x = "Soft-thresholding power", y = expression("Signed scale-free fit, -sign(slope) x"~R^2), title = "Scale-free topology fit") + theme_pub(10)
mp <- ggplot(fi, aes(Power, mean.k.)) + geom_line(colour = "grey40") + geom_point(aes(colour = selected, size = selected)) + scale_y_log10() +
  scale_colour_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "black"), guide = "none") + scale_size_manual(values = c(`TRUE` = 3, `FALSE` = 1.6), guide = "none") +
  labs(x = "Soft-thresholding power", y = "Mean connectivity (log scale)", title = "Mean connectivity") + theme_pub(10)
save_gg(sp + mp + plot_annotation(tag_levels = "A", caption = paste0("Selected power ", POWER, ": ", power_rule, ". ", cap_net), theme = theme_pub(10)), "W03_soft_threshold_diagnostics", D$fig, 9, 4.2)
# W04 gene dendrogram
save_base(function() { par(mar = c(1, 6, 3, 1)); plotDendroAndColors(net$tree, cbind(`Dynamic tree cut` = net$dyn_colors, `Merged (cut 0.25)` = colors), c("Dynamic tree cut", sprintf("Merged (cut %.2f)", MERGE_CUT)),
    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05, main = "Gene dendrogram (1 - TOM) and module colours") }, "W04_gene_dendrogram_modules", D$fig, 11, 5.5)
# W05 module-trait heatmap
trn <- tr_long[!grepl("^Library-prep batch", tr_long$trait), ]; trn$module <- factor(trn$module, levels = rev(mods)); trn$lab <- sprintf("%.2f%s", trn$estimate, star(trn$padj_BH))
trn$trait <- sub("^log10_library_size$", "Library size (log10)", sub("^detected_genes$", "Detected genes", trn$trait)); trn$trait <- factor(trn$trait, levels = unique(trn$trait))
p_tr <- ggplot(trn, aes(trait, module, fill = estimate)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = lab), size = 3) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", limits = c(-1, 1), name = "Correlation") + scale_y_discrete(labels = function(v) lab_mod[v]) + scale_x_discrete(labels = scales::label_wrap(14)) +
  labs(x = NULL, y = NULL) + theme_pub(10) + theme(axis.line = element_blank(), axis.text.x = element_text(angle = 0))
p_sw <- ggplot(data.frame(module = factor(mods, levels = rev(mods))), aes(1, module, fill = module)) + geom_tile(colour = "white", linewidth = 0.6) + scale_fill_identity() + theme_void()
pl <- p_sw + p_tr + plot_layout(widths = c(0.04, 1))
if (batch_ok) { bt <- tr_long[grepl("^Library-prep batch", tr_long$trait), ]; bt$module <- factor(bt$module, levels = rev(mods)); bt$lab <- sprintf("%.2f%s", bt$estimate, star(bt$padj_BH))
  p_b <- ggplot(bt, aes("Batch R2", module, fill = estimate)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = lab), size = 3) +
    scale_fill_gradient(low = "white", high = "#CC79A7", limits = c(0, 1), name = expression(R^2)) + labs(x = NULL, y = NULL) + theme_pub(10) + theme(axis.line = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
  pl <- p_sw + p_tr + p_b + plot_layout(widths = c(0.04, 1, 0.35 + 0.0 * length(num_tr))) }
save_gg(pl + plot_annotation(title = "Module eigengene associations with T2D status and technical variables", subtitle = "Pearson correlation of the eigengene with T2D (1) vs ND (0); * BH < 0.05 across modules (within trait), ** < 0.01, *** < 0.001",
  caption = cap_net, theme = theme_pub(10)), "W05_module_trait_heatmap", D$fig, 6.5 + 0.9 * length(num_tr), 1.9 + 0.38 * length(mods))
# W06 eigengene by group
foc <- if (length(sig_mods)) head(sig_mods, 12) else head(mt$module, 6)
el <- do.call(rbind, lapply(foc, function(m) data.frame(module = m, GSM = rownames(MEs), group = md$group, ME = MEs[[paste0("ME", m)]])))
el$panel <- factor(sprintf("%s (n = %d)\nr = %.2f, BH = %.1e", el$module, as.integer(mod_size[el$module]), mt$cor_T2D[match(el$module, mt$module)], mt$padj_BH[match(el$module, mt$module)]),
                   levels = unique(sprintf("%s (n = %d)\nr = %.2f, BH = %.1e", foc, as.integer(mod_size[foc]), mt$cor_T2D[match(foc, mt$module)], mt$padj_BH[match(foc, mt$module)])))
save_gg(ggplot(el, aes(group, ME, fill = group)) + geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.55, linewidth = 0.4) + geom_jitter(width = 0.14, size = 1, alpha = 0.8, shape = 21, colour = "black", stroke = 0.2) +
  facet_wrap(~ panel, scales = "free_y", ncol = min(4, length(foc))) + scale_fill_manual(values = PAL_GROUP, labels = group_labels, name = NULL) + scale_x_discrete(labels = c("ND", "T2D")) +
  labs(x = NULL, y = "Module eigengene", title = if (length(sig_mods)) "Eigengenes of T2D-associated modules" else "Eigengenes of the six modules with the smallest p-values (none FDR-significant)", caption = cap_net) +
  theme_pub(10) + theme(legend.position = "bottom"), "W06_module_eigengenes_by_group", D$fig, 2.2 * min(4, length(foc)) + 1, 1.6 + 2.6 * ceiling(length(foc) / 4))
# W07 eigengene heatmap across samples
ann <- data.frame(Group = factor(group_labels[as.character(md$group)], levels = group_labels), Batch = md$batch, row.names = md$GSM)
ph <- pheatmap::pheatmap(t(as.matrix(MEs)), color = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100), annotation_col = ann, annotation_colors = list(Group = setNames(PAL_GROUP, group_labels), Batch = bcol),
  labels_row = lab_mod[mods], labels_col = md$label, clustering_method = "ward.D2", border_color = NA, fontsize = 8, fontsize_col = 4.5, treeheight_row = 20, treeheight_col = 20,
  main = "Module eigengene expression across samples", silent = TRUE)
save_base(draw_gtable(ph), "W07_module_eigengene_heatmap", D$fig, 10, 2.4 + 0.25 * length(mods))
# W08 kME vs |GS|
fm <- head(if (length(sig_mods)) sig_mods else mt$module, 6)
gp <- gene_tab[gene_tab$module %in% fm, ]; gp$module_f <- factor(gp$module, levels = fm); gp$hub <- ifelse(gp$hub_candidate, "Hub candidate", "Other")
save_gg(ggplot(gp, aes(kME_own, abs(GS_T2D))) + geom_point(aes(colour = hub, size = hub), alpha = 0.7) + geom_vline(xintercept = HUB_KME, linetype = 2, colour = "grey50") +
  facet_wrap(~ module_f, scales = "free", ncol = 3) + scale_colour_manual(values = c(`Hub candidate` = "#D55E00", Other = "grey60"), name = NULL) + scale_size_manual(values = c(`Hub candidate` = 1.6, Other = 0.8), guide = "none") +
  labs(x = "Module membership (kME, bicor)", y = "|Gene significance| for T2D status (|Pearson r|)", title = "Module membership vs gene significance",
       subtitle = sprintf("Dashed line: kME = %.2f. Hub candidates also require BH gene-significance < %g in the direction of the module; high connectivity alone is not a hub call.", HUB_KME, HUB_GS_PADJ), caption = cap_net) +
  theme_pub(10) + theme(legend.position = "bottom"), "W08_kME_vs_gene_significance", D$fig, 9.5, 1.8 + 3 * ceiling(length(fm) / 3))
# W09 enrichment of focus modules
fe <- head(sig_mods, 6)
ex_l <- do.call(rbind, lapply(fe, function(m) { x <- ora[ora$module == m & ora$significant, ]; x <- head(x[order(x$padj_BH, -x$fold_enrichment), ], 8); x }))
if (!is.null(ex_l) && nrow(ex_l)) {
  ex_l$lab <- pw_label(ex_l$pathway); ex_l$module_f <- factor(ex_l$module, levels = fe); ex_l$key <- paste(ex_l$lab, ex_l$module, sep = "___"); ex_l$key <- factor(ex_l$key, levels = unique(ex_l$key[order(ex_l$module_f, ex_l$fold_enrichment)]))
  ex_l$Immune <- ifelse(ex_l$immune_related, "Immune/inflammatory", "Other")
  save_gg(ggplot(ex_l, aes(fold_enrichment, key, size = overlap, colour = -log10(padj_BH), shape = Immune)) + geom_point() + facet_wrap(~ module_f, ncol = 2, scales = "free_y") +
    scale_y_discrete(labels = function(v) scales::label_wrap(45)(sub("___.*$", "", v))) + scale_colour_viridis_c(option = "plasma", end = 0.9, name = expression(-log[10]~"(BH FDR)")) +
    scale_size_continuous(range = c(1.5, 5), name = "Overlap (genes)") + scale_shape_manual(values = c(`Immune/inflammatory` = 17, Other = 16), name = NULL) +
    labs(x = "Fold enrichment", y = NULL, title = "Top enriched pathways of the T2D-associated modules",
         subtitle = "Up to 8 FDR-significant sets per module (all collections incl. the a-priori immune panel)", caption = sprintf("Hypergeometric test; background = %d network genes; BH within module x collection.", length(bg))) +
    theme_pub(9) + theme(legend.position = "bottom"), "W09_module_enrichment_dotplot", D$fig, 11, 1.8 + 2.4 * ceiling(length(fe) / 2))
} else logmsg("W09 skipped: no FDR-significant module with an FDR-significant enriched set")
# W10 stability
st <- cfg_tab[, c("module", "config", "jaccard")]
if (!is.null(sub_tab)) st <- rbind(st, data.frame(module = stab$module, config = sprintf("Subsampling (median of %d)", N_SUBSAMPLE), jaccard = stab$sub_median_jaccard))
st$module <- factor(st$module, levels = rev(mods)); st$config <- factor(st$config, levels = unique(st$config))
st$sig <- ifelse(st$module %in% sig_mods, "*", "")
save_gg(ggplot(st, aes(config, module, fill = jaccard)) + geom_tile(colour = "white", linewidth = 0.5) + geom_text(aes(label = sprintf("%.2f", jaccard), colour = ifelse(jaccard > 0.55, "white", "black")), size = 2.8) + scale_colour_identity() +
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), name = "Jaccard\n(best match)") + scale_y_discrete(labels = function(v) paste0(lab_mod[v], ifelse(v %in% sig_mods, " *", ""))) + scale_x_discrete(labels = scales::label_wrap(16)) +
  labs(x = NULL, y = NULL, title = "Module recovery under alternative settings and subsampling", subtitle = "Jaccard overlap of each primary module with its best-matching module; * = module associated with T2D (BH < 0.05). Jaccard >= 0.5 counts as recovered.",
       caption = cap_net) + theme_pub(10) + theme(axis.line = element_blank(), axis.text.x = element_text(size = 8)), "W10_module_stability", D$fig, 3 + 0.95 * length(unique(st$config)), 1.8 + 0.34 * length(mods))
logmsg("Figures written")

# ---- 12. Reproducibility record -------------------------------------------------------------------------------------------
saveRDS(list(dat = dat, colors = colors, dyn_colors = net$dyn_colors, MEs = MEs, power = POWER, sft = sft, metadata = md, flagged = flagged), file.path(D$obj, "T2DM_WGCNA_network.rds"))
wcsv(data.frame(parameter = c("expression_matrix", "expression_filter", "variance_filter", "primary_n_genes", "sensitivity_n_genes", "correlation", "network_type", "soft_power", "power_rule", "min_module_size",
                              "merge_cut_height", "deepSplit", "bicor_maxPOutliers", "sample_outlier_rule", "excluded_samples", "n_subsample", "subsample_fraction", "stability_rule", "module_trait_test",
                              "enrichment", "hub_rule", "padj_cutoff", "seed", "threads"),
                value = c(paste0("T2DM_VST_", EXPR_MATRIX, "_matrix.csv"), sprintf("normalised count >= %g in >= %d%% of samples", EXPR_MIN_COUNT, round(100 * EXPR_MIN_FRAC)), "top genes by MAD of VST", N_PRIM,
                          paste(SENS_N_GENES, collapse = ","), "bicor (primary); Pearson (sensitivity)", "signed", POWER, power_rule, MIN_MODULE, MERGE_CUT, DEEP_SPLIT, MAXPO, sprintf("Z.k < %g (flag only)", OUTLIER_Z),
                          if (length(EXCLUDE_SAMPLES)) paste(EXCLUDE_SAMPLES, collapse = ",") else "none", N_SUBSAMPLE, SUBSAMPLE_FRAC, sprintf("Stable: median Jaccard >= %.2f and recovered (Jaccard >= 0.5) in >= %d%% of repeats", STABLE_JACCARD, round(100 * STABLE_FRAC)),
                          "eigengene-trait Pearson correlation, Student p, BH across modules", "hypergeometric ORA per module; background = all network genes; BH within module x collection (+ pooled)",
                          sprintf("kME >= %.2f, BH GS < %g, same direction as module", HUB_KME, HUB_GS_PADJ), PADJ_CUT, SEED, N_THREADS)), D$logs, "wgcna_parameters.csv")
pk <- c(all_req, "ragg", "dynamicTreeCut", "fastcluster")
wcsv(data.frame(package = unique(pk), version = vapply(unique(pk), function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", "")), D$logs, "wgcna_package_versions.csv")
md5 <- tools::md5sum(c(need, gmt_f)); wcsv(data.frame(file = names(md5), md5 = unname(md5)), D$logs, "wgcna_input_checksums_md5.csv")
writeLines(capture.output(sessionInfo()), file.path(D$logs, "sessionInfo_wgcna.txt"))
writeLines(c(paste0(basename(OUT_ROOT), "/10_WGCNA/ (added by 04_T2DM_WGCNA.R)"),
  "  tables/   T2DM_WGCNA_input_genes, sample_outlier_diagnostics, PC_technical_association, soft_threshold, module_eigengenes, module_assignments",
  "            module_T2D_association (primary result), module_trait_all, module_summary (association + immune enrichment + stability, priority_module flag)",
  "            module_enrichment_all_tested / _FDR05 / _immune_inflammatory_FDR05, module_immune_category_enrichment (8 workflow categories)",
  "            gene_module_membership_all_genes (kME, kWithin, GS, DEG stats, immune annotation), hub_genes, top_hubs_per_module, cytoscape_nodes/edges per significant module",
  "            stability_sensitivity_by_module / _global_ARI, stability_subsampling_by_module / _global_ARI, module_stability_summary",
  "  figures/  W01 sample clustering, W02 PC-technical association, W03 soft threshold, W04 gene dendrogram, W05 module-trait heatmap, W06 eigengenes by group,",
  "            W07 eigengene heatmap, W08 kME vs gene significance, W09 enrichment dot plot, W10 stability",
  "  objects/  T2DM_WGCNA_network.rds (network input, module colours, eigengenes, power, metadata)",
  "  Module colours are arbitrary labels; do not match colours between the T2DM and DKD networks.",
  "  Hub tiers: A = hub + member of an FDR-significant immune/inflammatory pathway of its module; B = hub + a-priori immune panel gene; C = hub only.",
  "  04_logs/  wgcna_run_log.txt, wgcna_parameters.csv, package versions, input checksums, sessionInfo"), file.path(OUT_ROOT, "README_WGCNA_outputs.txt"))
logmsg("Done. Outputs are in: ", normalizePath(file.path(OUT_ROOT, "10_WGCNA")))
