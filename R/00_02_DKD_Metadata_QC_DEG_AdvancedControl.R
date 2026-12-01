#!/usr/bin/env Rscript
# =============================================================================
# 00_02_DKD_Metadata_QC_DEG.R
# T2DM-DKD workflow | Stage 1 (metadata + QC) and Stage 2 (DKD DEG, DESeq2)
# Dataset  : GSE142025, human kidney biopsies, NCBI raw integer gene counts (GRCh38.p13)
# Primary groups: Control (n = 9) and Advanced_DN (n = 21); Early_DN (n = 6) excluded by design.
# All original GEO samples are still metadata-mapped for provenance, but only the 30 primary samples
# enter DEG, expression matrices and downstream DKD analyses.
# Input    : the NCBI raw counts are modelled with DESeq2
# Contrast : Advanced DKD vs control
# Model    : ~ group on the 30 primary samples (reference = control)
# Sensitivity: S1 ~ suffix + group is diagnostic only because suffix meaning is undocumented; it is not
#            assumed to be a batch and does not replace the primary model. S3 clinical-covariate
#            adjustment runs only if suitable complete covariates exist. S4 compares advanced DKD
#            against the two controls with the shared suffix A; this small subset is diagnostic only.
# Criteria : PRIMARY DEG = BH-adjusted p < 0.05 AND |log2FC| >= 0.58.
#            Full model statistics are retained for transparency/ranking, but no FDR-only DEG list or class is produced.


# ---- 0. Packages -------------------------------------------------------------
req_cran <- c("ggplot2", "ggrepel", "patchwork", "pheatmap", "RColorBrewer",
              "matrixStats", "scales", "viridisLite")
req_bioc <- c("DESeq2", "SummarizedExperiment", "AnnotationDbi", "org.Hs.eg.db")
opt_pkgs <- c("ragg", "ggbeeswarm", "apeglm")      
all_req  <- c(req_cran, req_bioc)
miss <- all_req[!vapply(all_req, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  stop("Missing packages: ", paste(miss, collapse = ", "), "\nInstall with:\n",
       if (length(intersect(miss, req_cran)))
         sprintf("  install.packages(c(%s))\n", paste(sprintf('"%s"', intersect(miss, req_cran)), collapse = ", ")),
       if (length(intersect(miss, req_bioc)))
         sprintf("  BiocManager::install(c(%s))\n", paste(sprintf('"%s"', intersect(miss, req_bioc)), collapse = ", ")),
       "Optional: install.packages(c(\"ragg\", \"ggbeeswarm\")); BiocManager::install(\"apeglm\")  (shrunken log2FC column)")
}
has_ragg  <- requireNamespace("ragg", quietly = TRUE)
has_beesw <- requireNamespace("ggbeeswarm", quietly = TRUE)
has_apeg  <- requireNamespace("apeglm", quietly = TRUE)

# UTF-8 is needed for symbols (>=, subscripts) in figure text when R starts in the C locale
if (.Platform$OS.type == "unix")
  for (lc in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break

suppressPackageStartupMessages({ library(ggplot2); library(DESeq2); library(patchwork) })
SEED <- 20261012
set.seed(SEED)

# ---- 1. Configuration ----------------------------------------------------------
.args     <- commandArgs(trailingOnly = TRUE)
INPUT_DIR <- if (length(.args) >= 1) .args[1] else "."         # folder with the GEO files
OUT_ROOT  <- if (length(.args) >= 2) .args[2] else "DKD_AdvancedControl_Results_Run01"

ACCESSION    <- "GSE142025"
ALL_GROUP_LEVELS <- c("Control", "Early_DN", "Advanced_DN") # metadata validation across all GEO samples
PRIMARY_GROUPS  <- c("Control", "Advanced_DN")
GROUP_LEVELS    <- PRIMARY_GROUPS # only these groups enter the primary DKD analysis
REF_GROUP    <- "Control"
EXPECTED_N   <- c(Control = 9, Advanced_DN = 21) # expected primary analysis sample counts
group_labels <- c(Control = "Control", Advanced_DN = "Advanced DKD")
CONTRASTS <- data.frame(
  tag   = "advanced_vs_control",
  num   = "Advanced_DN",
  den   = "Control",
  label = "Advanced DKD vs control",
  role  = "Primary",
  stringsAsFactors = FALSE)
PRIMARY_TAG <- "advanced_vs_control"
PADJ_CUT  <- 0.05                       # primary significance criterion (BH)
LFC_CUT   <- 0.58                       # stringent effect-size subset (|log2FC| >= 0.58)
MIN_COUNT <- 10                         # low-expression filter: >= MIN_COUNT reads in ...
MIN_SAMPLES <- NULL                     # ... >= this many samples (NULL = size of smallest group)
PCA_TOP_N <- 500                        # most-variable genes used for PCA (DESeq2 default)
QC_Z      <- 3                          # robust-z flag threshold for QC metrics
QC_MAHAL_P <- 0.001                     # Mahalanobis (PC1-5, within-group residuals) flag
# Samples removed from ALL downstream analyses. Left empty on purpose: flagged samples are only
# reported; decide after reviewing 01_QC, then add GSM IDs here and re-run (logged automatically).
EXCLUDE_SAMPLES <- character(0)
N_HEATMAP_PER_DIR <- 25                 # genes per direction in the top-DEG heatmap
N_VOLCANO_LABELS  <- 10                 # labelled genes per direction in the volcano plot
FIG_DPI     <- 600
FIG_FORMATS <- c("png", "pdf")         

# ---- 2. Output folders, logging and plotting helpers -----------------------------
D <- list(
  meta     = file.path(OUT_ROOT, "00_metadata"),
  qc_fig   = file.path(OUT_ROOT, "01_QC", "figures"),
  qc_tab   = file.path(OUT_ROOT, "01_QC", "tables"),
  deg_tab  = file.path(OUT_ROOT, "02_DEG", "tables"),
  deg_fig  = file.path(OUT_ROOT, "02_DEG", "figures"),
  deg_rank = file.path(OUT_ROOT, "02_DEG", "ranked_lists"),
  deg_expr = file.path(OUT_ROOT, "02_DEG", "expression_matrices"),
  deg_obj  = file.path(OUT_ROOT, "02_DEG", "objects"),
  sens_tab = file.path(OUT_ROOT, "03_sensitivity", "tables"),
  sens_fig = file.path(OUT_ROOT, "03_sensitivity", "figures"),
  logs     = file.path(OUT_ROOT, "04_logs")
)
invisible(lapply(D, dir.create, recursive = TRUE, showWarnings = FALSE))

LOG_FILE <- file.path(D$logs, "run_log.txt")
if (file.exists(LOG_FILE)) invisible(file.remove(LOG_FILE))
logmsg <- function(...) {
  m <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...))
  cat(m, "\n", sep = ""); cat(m, "\n", sep = "", file = LOG_FILE, append = TRUE)
}
wcsv <- function(x, dir, name) {
  utils::write.csv(x, file.path(dir, name), row.names = FALSE, na = "NA")
  invisible(file.path(dir, name))
}

use_cairo <- isTRUE(unname(capabilities("cairo")))
png_dev <- function(...) {
  if (has_ragg) ragg::agg_png(..., res = FIG_DPI, units = "in")
  else grDevices::png(..., res = FIG_DPI, units = "in", type = if (use_cairo) "cairo" else "Xlib")
}
tif_dev <- function(...) {
  if (has_ragg) ragg::agg_tiff(..., res = FIG_DPI, units = "in", compression = "lzw")
  else grDevices::tiff(..., res = FIG_DPI, units = "in", compression = "lzw")
}
pdf_dev <- if (use_cairo) grDevices::cairo_pdf else grDevices::pdf

save_gg <- function(p, name, dir, w, h) {
  for (fmt in FIG_FORMATS) {
    f <- file.path(dir, paste0(name, ".", fmt))
    if (fmt == "pdf") ggplot2::ggsave(f, p, device = pdf_dev, width = w, height = h, units = "in")
    else ggplot2::ggsave(f, p, device = if (fmt == "png") png_dev else tif_dev,
                         width = w, height = h, units = "in", dpi = FIG_DPI)
  }
}
save_base <- function(fun, name, dir, w, h) {      # base / grid graphics (pheatmap, dendrogram, ...)
  for (fmt in FIG_FORMATS) {
    f <- file.path(dir, paste0(name, ".", fmt))
    switch(fmt, pdf = pdf_dev(f, width = w, height = h),
           png = png_dev(f, width = w, height = h), tiff = tif_dev(f, width = w, height = h))
    tryCatch(fun(), finally = grDevices::dev.off())
  }
}
draw_gtable <- function(ph) function() { grid::grid.newpage(); grid::grid.draw(ph$gtable) }
if (has_ragg) options(device = function(...) ragg::agg_png(tempfile(fileext = ".png"), width = 7, height = 5, units = "in", res = 72))

FONT <- "sans"
if (requireNamespace("systemfonts", quietly = TRUE)) {
  pick <- intersect(c("Arial", "Helvetica", "Liberation Sans"), unique(systemfonts::system_fonts()$family))
  if (length(pick)) FONT <- pick[1]
}
theme_pub <- function(base = 11) {
  theme_classic(base_size = base, base_family = FONT) %+replace%
    theme(axis.line = element_line(colour = "black", linewidth = 0.4),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(face = "bold", size = base + 1, hjust = 0, margin = margin(b = 4)),
          plot.subtitle = element_text(size = base - 1.5, colour = "grey25", hjust = 0, margin = margin(b = 6)),
          plot.caption = element_text(size = base - 3, colour = "grey30", hjust = 0, margin = margin(t = 8)),
          legend.title = element_text(face = "bold", size = base - 1),
          legend.text = element_text(size = base - 1.5), legend.key.size = unit(0.9, "lines"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", margin = margin(t = 3, b = 6)),
          plot.tag = element_text(face = "bold", size = base + 3))
}
# Colour-blind-safe (Okabe-Ito) palettes
PAL_GROUP  <- c(Control = "#0072B2", Advanced_DN = "#D55E00")
PAL_SUFFIX <- c(A = "#009E73", B = "#CC79A7")
PAL_DEG <- c(Up = "#D55E00", NS = "#BDBDBD", Down = "#0072B2")
cls_lv <- c("Up", "NS", "Down")

robust_z <- function(x) {
  # Return NA for missing observations, zero for a finite constant vector, and finite z-scores otherwise.
  x <- as.numeric(x)
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)
  if (!any(ok)) return(out)
  centre <- median(x[ok])
  scale <- mad(x[ok])
  if (!is.finite(scale) || scale <= .Machine$double.eps) scale <- sd(x[ok])
  if (!is.finite(scale) || scale <= .Machine$double.eps) {
    out[ok] <- 0
    return(out)
  }
  out[ok] <- (x[ok] - centre) / scale
  out
}

logmsg("DKD metadata + QC + DEG pipeline started (", ACCESSION, ")")

# ---- 3. Read inputs and validate ---------------------------------------------------
find_input <- function(pattern, what) {
  f <- list.files(INPUT_DIR, pattern = pattern, full.names = TRUE, ignore.case = TRUE)
  if (!length(f)) stop("Input not found in '", normalizePath(INPUT_DIR), "': ", what, " (pattern ", pattern, ")")
  fa <- f[grepl(ACCESSION, basename(f), fixed = TRUE, ignore.case = TRUE)]
  if (length(fa)) f <- fa
  if (length(f) > 1) {
    stop("Ambiguous input for ", what, ": ", paste(basename(f), collapse = "; "),
         ". Keep only the intended GSE142025 input file in INPUT_DIR or rename/archive duplicates.")
  }
  f[1]
}
F_RUN <- find_input("SraRunTable.*\\.csv$", "SRA run table")
F_CNT <- find_input("raw_counts.*[._]tsv([._]gz)?$", "raw count matrix")
F_MTX <- find_input("series_matrix.*[._]txt([._]gz)?$", "series matrix")
logmsg("Inputs: ", basename(F_RUN), " | ", basename(F_CNT), " | ", basename(F_MTX))

parse_series_matrix <- function(f) {
  L <- readLines(gzfile(f), warn = FALSE)
  L <- L[grepl("^!Sample_", L)]
  rows <- lapply(L, function(x) gsub('^"|"$', "", strsplit(x, "\t", fixed = TRUE)[[1]]))
  keys <- vapply(rows, `[`, "", 1); vals <- lapply(rows, `[`, -1)
  out <- data.frame(GSM = vals[[which(keys == "!Sample_geo_accession")[1]]], stringsAsFactors = FALSE)
  out$series_title <- vals[[which(keys == "!Sample_title")[1]]]
  for (i in which(keys == "!Sample_characteristics_ch1")) {
    v <- vals[[i]]
    out[[paste0("sm_", gsub("[^A-Za-z0-9]+", "_", trimws(sub(":.*$", "", v[1]))))]] <- trimws(sub("^[^:]*:", "", v))
  }
  out
}

run <- read.csv(F_RUN, check.names = FALSE, stringsAsFactors = FALSE)
gsm_col <- if ("GEO_Accession (exp)" %in% names(run)) "GEO_Accession (exp)" else "Sample Name"
sm  <- parse_series_matrix(F_MTX)
cnt_raw <- read.delim(gzfile(F_CNT), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(cnt_raw[[1]]))
cnt <- as.matrix(cnt_raw[, -1, drop = FALSE]); rownames(cnt) <- as.character(cnt_raw[[1]]); rm(cnt_raw)
if (!is.numeric(cnt)) stop("Count matrix contains non-numeric values")

val <- c(genes = nrow(cnt), samples = ncol(cnt), n_NA = sum(is.na(cnt)), n_negative = sum(cnt < 0, na.rm = TRUE),
         n_non_integer = sum(cnt != round(cnt), na.rm = TRUE), duplicated_gene_ids = sum(duplicated(rownames(cnt))),
         duplicated_sample_columns = sum(duplicated(colnames(cnt))))
if (any(val[c("n_NA", "n_negative", "n_non_integer", "duplicated_sample_columns")] > 0))
  stop("Counts must be non-negative integers without NA and unique sample columns: ", paste(names(val), val, collapse = "; "))
storage.mode(cnt) <- "integer"
logmsg(sprintf("Count matrix validated: %d genes x %d samples; all non-negative integers, no NA", nrow(cnt), ncol(cnt)))
writeLines(paste(names(val), val, sep = " = "), file.path(D$meta, "count_matrix_validation.txt"))

# ---- 4. Metadata, mapping, covariates ------------------------------------------------
stopifnot(!anyDuplicated(run[[gsm_col]]), !anyDuplicated(run$Run), !anyDuplicated(sm$GSM))
meta <- merge(sm, data.frame(GSM = run[[gsm_col]], SRA_run = run$Run, BioSample = run$BioSample,
                             SRA_experiment = run$Experiment, instrument = run$Instrument,
                             sequenced_bases = run$Bases, group_raw = run$Group,
                             stringsAsFactors = FALSE), by = "GSM", all = TRUE)
if (anyNA(meta$group_raw) || anyNA(meta$series_title)) stop("SRA run table and series matrix do not cover the same samples")
unknown_group <- setdiff(unique(meta$group_raw), ALL_GROUP_LEVELS)
if (length(unknown_group)) stop("Unexpected group labels (check ALL_GROUP_LEVELS and sample metadata): ", paste(unknown_group, collapse = ", "))

# cross-check the two independent metadata sources
if ("sm_group" %in% names(meta) && any(meta$sm_group != meta$group_raw | is.na(meta$sm_group), na.rm = TRUE))
  stop("Series matrix and SRA run table disagree for the group label")
meta$sample_id <- meta$series_title
if (anyDuplicated(meta$sample_id))
  stop("Duplicated sample identifiers (sample titles): ", paste(unique(meta$sample_id[duplicated(meta$sample_id)]), collapse = ", "))
pref_map <- c(A = "Advanced_DN", B = "Early_DN", N = "Control")
pref <- pref_map[substr(meta$sample_id, 1, 1)]
if (anyNA(pref) || any(unname(pref) != meta$group_raw)) stop("Sample-title prefix (A/B/N) disagrees with the group label")
logmsg("Series-matrix and SRA-run-table group labels agree; sample-title prefix (A/B/N) agrees with the group")

# last letter of the sample title (A or B); its meaning is not documented in GEO, so it is treated as a
# possible technical / cohort label and examined, not assumed to be a batch
meta$title_suffix <- factor(substring(meta$sample_id, nchar(meta$sample_id)))
meta$group <- factor(meta$group_raw, levels = ALL_GROUP_LEVELS)

# mapping: each count-matrix column <-> exactly one metadata row
mapping <- data.frame(GSM = sort(union(meta$GSM, colnames(cnt))), stringsAsFactors = FALSE)
mapping$in_metadata <- mapping$GSM %in% meta$GSM
mapping$in_count_matrix <- mapping$GSM %in% colnames(cnt)
mapping$count_matrix_column <- match(mapping$GSM, colnames(cnt))
mapping$n_matches_in_metadata <- as.integer(table(factor(meta$GSM, levels = mapping$GSM)))
wcsv(mapping, D$meta, "sample_mapping.csv")
if (!all(mapping$in_metadata & mapping$in_count_matrix & mapping$n_matches_in_metadata == 1))
  stop("Sample mapping failed: unmatched or duplicated GSM IDs (see sample_mapping.csv)")

meta_all <- meta[match(colnames(cnt), meta$GSM), ]; rownames(meta_all) <- meta_all$GSM
meta_all <- meta_all[order(meta_all$group, meta_all$GSM), ]
for (v in c("age", "sex", "eGFR", "UACR")) if (!any(grepl(paste0("^sm_", v), names(meta_all), ignore.case = TRUE))) meta_all[[v]] <- NA
if (length(setdiff(EXCLUDE_SAMPLES, meta_all$GSM))) stop("EXCLUDE_SAMPLES not found in the metadata: ", paste(setdiff(EXCLUDE_SAMPLES, meta_all$GSM), collapse = ", "))
meta_all$manual_exclusion <- meta_all$GSM %in% EXCLUDE_SAMPLES
meta_all$included <- !meta_all$manual_exclusion & as.character(meta_all$group_raw) %in% PRIMARY_GROUPS
meta_all$exclusion_reason <- ifelse(meta_all$manual_exclusion, "Manual exclusion after QC review (EXCLUDE_SAMPLES)",
                                    ifelse(!(as.character(meta_all$group_raw) %in% PRIMARY_GROUPS),
                                           "Excluded by primary study design: early-DKD samples not part of the advanced-DKD-vs-control comparison",
                                           "Included in primary analysis"))

ana <- meta_all[meta_all$included, ]
ana$group <- factor(as.character(ana$group), levels = intersect(GROUP_LEVELS, as.character(ana$group)))
ana$title_suffix <- droplevels(ana$title_suffix)
CON <- CONTRASTS[CONTRASTS$num %in% levels(ana$group) & CONTRASTS$den %in% levels(ana$group), ]
if (!PRIMARY_TAG %in% CON$tag) stop("The primary contrast cannot be run: a required group has no samples")
tab_n <- table(ana$group)
logmsg("Samples per group: ", paste(sprintf("%s = %d", names(tab_n), as.integer(tab_n)), collapse = ", "))
if (!identical(as.integer(tab_n[names(EXPECTED_N)]), as.integer(EXPECTED_N))) logmsg("WARNING: primary analysis group sizes differ from expectation (9 controls / 21 advanced DKD)")

# clinical covariates required by workflow Step 1.1: use only if present AND complete
cov_cols <- names(ana)[grepl("^sm_(age|sex|gender|bmi|egfr|uacr|hba1c|creatinine|proteinuria)", names(ana), ignore.case = TRUE)]
cov_terms <- character(0)
for (cc in cov_cols) {
  x <- ana[[cc]]
  if (anyNA(x) || any(x %in% c("", "NA", "N/A")) || length(unique(x)) < 2) next
  xn <- suppressWarnings(as.numeric(x)); ana[[cc]] <- if (!anyNA(xn)) xn else factor(x); cov_terms <- c(cov_terms, cc)
}
logmsg("Clinical covariates available for modelling: ",
       if (length(cov_terms)) paste(cov_terms, collapse = ", ") else "none (only the group label and the sample-title A/B suffix are recorded)")

coldata <- data.frame(GSM = ana$GSM, label = ana$sample_id, group = ana$group, suffix = ana$title_suffix,
                      ana[, cov_terms, drop = FALSE], row.names = ana$GSM, stringsAsFactors = FALSE)
cnt_p <- cnt[, coldata$GSM]

wcsv(meta_all, D$meta, "metadata.csv")
wcsv(ana, D$meta, "metadata_DKD_analysis_samples.csv")
mapping <- merge(mapping, meta_all[, c("GSM", "sample_id", "SRA_run", "BioSample", "group_raw", "included")], by = "GSM", all.x = TRUE)
wcsv(mapping, D$meta, "sample_mapping.csv")
wcsv(data.frame(variable = names(meta_all), n_missing = vapply(meta_all, function(x) sum(is.na(x) | as.character(x) == ""), 1)),
     D$qc_tab, "QC_missing_values_metadata.csv")

# sample-title suffix versus disease group (informs which models can adjust for it)
bt <- table(Suffix = coldata$suffix, Group = coldata$group)
bal_p <- tryCatch(fisher.test(bt)$p.value, error = function(e) NA_real_)
bt_df <- data.frame(title_suffix = rownames(bt), as.data.frame.matrix(bt), check.names = FALSE)
bt_df$groups_present <- rowSums(bt > 0)
wcsv(bt_df, D$qc_tab, "QC_suffix_group_counts.csv")
wcsv(data.frame(variable = "sample-title suffix (A/B) vs group", test = "Fisher exact", p_value = bal_p), D$qc_tab, "QC_covariate_balance_tests.csv")
conf <- do.call(rbind, lapply(seq_len(nrow(CON)), function(i) {
  a <- rownames(bt)[bt[, CON$num[i]] > 0]; b <- rownames(bt)[bt[, CON$den[i]] > 0]
  data.frame(contrast = CON$tag[i], suffix_levels_numerator = paste(a, collapse = ","), suffix_levels_denominator = paste(b, collapse = ","),
             n_shared_suffix_levels = length(intersect(a, b)), stringsAsFactors = FALSE)
}))
wcsv(conf, D$qc_tab, "QC_contrast_suffix_confounding.csv")
logmsg(sprintf("Balance vs group: sample-title suffix Fisher p = %.3g", bal_p))
for (i in seq_len(nrow(conf))) logmsg(sprintf("Suffix check, %s: numerator suffix {%s}, denominator suffix {%s}%s", conf$contrast[i],
       conf$suffix_levels_numerator[i], conf$suffix_levels_denominator[i],
       if (conf$n_shared_suffix_levels[i] == 0) " -> WARNING: completely confounded with the suffix" else ""))
CON$role <- ifelse(conf$n_shared_suffix_levels[match(CON$tag, conf$contrast)] == 0, paste0(CON$role, "; confounded with title suffix"), CON$role)

# ---- 5. Gene annotation and low-expression filter ----------------------------------------
annotate_genes <- function(entrez) {
  one <- function(col) unname(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = entrez, column = col,
                                                                    keytype = "ENTREZID", multiVals = "first"))[entrez])
  a <- data.frame(GeneID = entrez, symbol = one("SYMBOL"), gene_name = one("GENENAME"), gene_type = one("GENETYPE"),
                  ensembl = one("ENSEMBL"), stringsAsFactors = FALSE)
  a$label <- ifelse(is.na(a$symbol), paste0("GeneID:", a$GeneID), a$symbol)
  a
}
ann <- annotate_genes(rownames(cnt))
logmsg(sprintf("Gene annotation (org.Hs.eg.db %s): %d / %d Entrez IDs have an official symbol; others kept as GeneID:xxxx",
               as.character(packageVersion("org.Hs.eg.db")), sum(!is.na(ann$symbol)), nrow(ann)))

filter_genes <- function(counts, group, min_count = MIN_COUNT, min_samples = MIN_SAMPLES) {
  if (is.null(min_samples)) min_samples <- min(table(group))
  keep <- rowSums(counts >= min_count) >= min_samples
  attr(keep, "min_samples") <- min_samples; keep
}
keep <- filter_genes(cnt_p, coldata$group); min_n <- attr(keep, "min_samples")
logmsg(sprintf("Low-expression filter (count >= %d in >= %d samples): %d of %d genes retained", MIN_COUNT, min_n, sum(keep), length(keep)))
wcsv(data.frame(metric = c("Genes in count matrix", "Genes with zero counts in all analysed samples", "Genes failing the expression filter",
                           "Genes passing the expression filter", "Min. samples required", "Min. count required",
                           "Missing values in count matrix", "% of reads in retained genes"),
                value = c(nrow(cnt_p), sum(rowSums(cnt_p) == 0), sum(!keep), sum(keep), min_n, MIN_COUNT, sum(is.na(cnt_p)),
                          round(100 * sum(cnt_p[keep, ]) / sum(cnt_p), 3))), D$qc_tab, "QC_low_expression_summary.csv")
wcsv(do.call(rbind, lapply(c(1, 5, 10, 20, 50), function(th) data.frame(min_count = th,
     genes_retained = sum(rowSums(cnt_p >= th) >= min_n)))), D$qc_tab, "QC_filter_threshold_sweep.csv")

# ---- 6. Sample-level QC ----------------------------------------------------------------------
dds_qc  <- estimateSizeFactors(DESeqDataSetFromMatrix(cnt_p[keep, ], coldata, design = ~ group))
vmat_qc <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds_qc, blind = TRUE))   # blind VST for unbiased QC

do_pca <- function(vmat, top_n) {
  sel <- order(matrixStats::rowVars(vmat), decreasing = TRUE)[seq_len(min(top_n, nrow(vmat)))]
  p <- prcomp(t(vmat[sel, ]), center = TRUE, scale. = FALSE)
  list(x = p$x, ve = p$sdev^2 / sum(p$sdev^2), n_genes = length(sel))
}
pca <- do_pca(vmat_qc, PCA_TOP_N); npc <- min(10, ncol(pca$x))
wcsv(data.frame(PC = paste0("PC", seq_len(npc)), percent_variance = 100 * pca$ve[seq_len(npc)],
                cumulative_percent = 100 * cumsum(pca$ve)[seq_len(npc)]), D$qc_tab, "QC_PCA_variance_explained.csv")
wcsv(data.frame(GSM = rownames(pca$x), pca$x[, seq_len(npc)]), D$qc_tab, "QC_PCA_scores.csv")

# outlier diagnostics: FLAG ONLY, nothing is removed automatically
cmat <- cor(vmat_qc, method = "spearman")
qc <- data.frame(GSM = coldata$GSM, label = coldata$label, group = coldata$group, suffix = coldata$suffix,
                 library_size = colSums(cnt_p), size_factor = sizeFactors(dds_qc)[coldata$GSM], detected_genes_ge1 = colSums(cnt_p >= 1),
                 detected_genes_ge_min_count = colSums(cnt_p >= MIN_COUNT), mean_spearman_vst = (rowSums(cmat) - 1) / (ncol(cmat) - 1),
                 row.names = NULL, stringsAsFactors = FALSE)
qc$z_log2_library_size <- robust_z(log2(qc$library_size))
qc$z_detected_genes    <- robust_z(qc$detected_genes_ge1)
qc$z_mean_correlation  <- robust_z(qc$mean_spearman_vst)
# Mahalanobis distance on PC1-5 residuals after removing group means: a sample is flagged only if it is
# unusual within its own group, so genuine disease-group separation is not flagged
kk <- min(5, ncol(pca$x)); pk <- pca$x[, seq_len(kk), drop = FALSE]
pk_res <- pk - apply(pk, 2, function(cl) ave(cl, coldata$group))
qc$mahalanobis_d2_PC1to5_within_group <- mahalanobis(pk_res, rep(0, kk), cov(pk_res))
qc$mahalanobis_p <- pchisq(qc$mahalanobis_d2_PC1to5_within_group, df = kk, lower.tail = FALSE)
qc$flag_low_library_size <- qc$z_log2_library_size < -QC_Z       # low depth only; high depth is not a quality problem
qc$flag_low_detected_genes <- qc$z_detected_genes < -QC_Z
qc$flag_low_mean_correlation <- qc$z_mean_correlation < -QC_Z
qc$flag_pca_outlier <- qc$mahalanobis_p < QC_MAHAL_P
qc$n_flags <- rowSums(qc[, grep("^flag_", names(qc))])
qc$qc_review <- ifelse(qc$n_flags >= 2, "candidate_for_exclusion", ifelse(qc$n_flags == 1, "watch", "pass"))
wcsv(qc, D$qc_tab, "QC_sample_summary.csv")
logmsg(sprintf("QC flags: %d sample(s) with >= 1 flag, %d with >= 2 flags%s", sum(qc$n_flags >= 1), sum(qc$n_flags >= 2),
               if (any(qc$n_flags >= 1)) paste0(" (", paste(qc$label[qc$n_flags >= 1], collapse = ", "), ")") else ""))
logmsg("Flagged samples are NOT removed automatically; review 01_QC, then set EXCLUDE_SAMPLES and re-run if justified.")

# sample exclusion log: manual exclusions + QC-flagged-but-retained
fl_names <- grep("^flag_", names(qc), value = TRUE)
man <- meta_all[!meta_all$included, ]
excl_out <- data.frame(GSM = man$GSM, sample_id = man$sample_id, group = as.character(man$group_raw),
                       type = ifelse(man$manual_exclusion, "manual_exclusion", "excluded_by_design"),
                       decision = rep("excluded", nrow(man)), reason = man$exclusion_reason,
                       stringsAsFactors = FALSE)
fl <- qc[qc$n_flags >= 1, ]
if (nrow(fl)) {
  fl_out <- data.frame(GSM = fl$GSM, sample_id = fl$label, group = as.character(fl$group), type = "QC_flag", decision = "retained",
                       reason = paste0("Flagged: ", apply(fl[, fl_names, drop = FALSE], 1, function(r) paste(sub("^flag_", "", fl_names[as.logical(r)]), collapse = "; ")),
                                       " (", fl$n_flags, " criterion/criteria); kept pending review"), stringsAsFactors = FALSE)
  excl_out <- rbind(excl_out, fl_out)
}
wcsv(excl_out, D$meta, "sample_exclusion_log.csv")

# PC vs covariate association (R2 and BH-adjusted p across all tests)
covs <- list(`Disease group` = coldata$group, `Title suffix (A/B)` = coldata$suffix,
             `log2 library size` = log2(qc$library_size), `Detected genes` = qc$detected_genes_ge1)
assoc <- do.call(rbind, lapply(seq_len(npc), function(i) do.call(rbind, lapply(names(covs), function(cn) {
  s <- tryCatch(summary(lm(pca$x[, i] ~ covs[[cn]])), error = function(e) NULL)
  if (is.null(s) || is.null(s$fstatistic))
    return(data.frame(PC = paste0("PC", i), covariate = cn, R2 = NA_real_, adj_R2 = NA_real_, p_value = NA_real_))
  data.frame(PC = paste0("PC", i), covariate = cn, R2 = s$r.squared, adj_R2 = s$adj.r.squared,
             p_value = unname(pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)))
}))))
assoc$padj_BH <- p.adjust(assoc$p_value, "BH"); assoc$percent_variance_PC <- 100 * pca$ve[as.integer(sub("PC", "", assoc$PC))]
wcsv(assoc, D$qc_tab, "QC_PC_covariate_association.csv")

# ---- 6a. QC figures --------------------------------------------------------------------------------
grp_lv <- levels(coldata$group)
cap_n <- sprintf("n = %s. NCBI gene counts, GRCh38.p13.", paste(sprintf("%d %s", as.integer(table(coldata$group)), group_labels[grp_lv]), collapse = ", "))
qc$label_f <- factor(qc$label, levels = qc$label[order(qc$group, qc$GSM)])
qc$flagged <- qc$n_flags >= 1
x_theme <- theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6.5), panel.spacing = unit(0.4, "lines"))

# QC01 library size + detected genes
p1a <- ggplot(qc, aes(label_f, library_size / 1e6, fill = group)) + geom_col(width = 0.8) +
  geom_hline(yintercept = median(qc$library_size) / 1e6, linetype = "dashed", linewidth = 0.4) +
  geom_text(data = subset(qc, flagged), aes(label = "*"), vjust = 0.5, size = 5) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x", labeller = labeller(group = group_labels)) +
  scale_fill_manual(values = PAL_GROUP, guide = "none") + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Library size (million reads)", title = "Sequencing depth and gene detection per sample",
       subtitle = "Dashed line = cohort median; * = sample flagged by >= 1 QC criterion") +
  theme_pub() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p1b <- ggplot(qc, aes(label_f, detected_genes_ge1 / 1e3, colour = group)) +
  geom_segment(aes(xend = label_f, y = 0, yend = detected_genes_ge1 / 1e3), linewidth = 0.3) + geom_point(size = 1.8) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") + scale_colour_manual(values = PAL_GROUP, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Sample", y = "Genes with >= 1 read (thousands)", caption = cap_n) + theme_pub() + x_theme + theme(strip.text = element_blank())
save_gg(p1a / p1b + plot_layout(heights = c(1, 0.8)), "QC01_library_size_detected_genes", D$qc_fig, 9, 6.2)

# QC02 expression distributions raw vs VST
box_stats <- function(m, lab) {
  q <- matrixStats::colQuantiles(m, probs = c(0.05, 0.25, 0.5, 0.75, 0.95))
  data.frame(GSM = colnames(m), space = lab, ymin = q[, 1], lower = q[, 2], middle = q[, 3], upper = q[, 4], ymax = q[, 5])
}
bx <- rbind(box_stats(log2(cnt_p[keep, ] + 1), "log2(raw count + 1)"), box_stats(vmat_qc, "VST (blind)"))
bx$label_f <- factor(coldata$label[match(bx$GSM, coldata$GSM)], levels = levels(qc$label_f))
bx$group <- coldata$group[match(bx$GSM, coldata$GSM)]; bx$space <- factor(bx$space, levels = c("log2(raw count + 1)", "VST (blind)"))
p2 <- ggplot(bx, aes(label_f, fill = group)) +
  geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax), stat = "identity", linewidth = 0.25, width = 0.75) +
  facet_grid(space ~ group, scales = "free", space = "free_x", labeller = labeller(group = group_labels)) + scale_fill_manual(values = PAL_GROUP, guide = "none") +
  labs(x = "Sample", y = "Expression value (expressed genes)", title = "Expression distributions before and after variance stabilisation",
       subtitle = "Boxes = IQR, whiskers = 5th-95th percentile; genes passing the expression filter only", caption = cap_n) + theme_pub() + x_theme
save_gg(p2, "QC02_expression_distributions_raw_vs_VST", D$qc_fig, 9, 6)

# QC03 PCA (multi-panel + single-panel journal version)
pdat <- merge(data.frame(GSM = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2], PC3 = pca$x[, 3]),
              qc[, c("GSM", "label", "group", "suffix", "flagged")], by = "GSM")
pclab <- function(i) sprintf("PC%d (%.1f%% variance)", i, 100 * pca$ve[i])
rep_lab <- function(p) p + ggrepel::geom_text_repel(data = subset(pdat, flagged), aes(label = label), size = 2.3, colour = "black",
                                                    max.overlaps = Inf, min.segment.length = 0, seed = 1)
pcaA <- rep_lab(ggplot(pdat, aes(PC1, PC2, colour = group)) +
  stat_ellipse(aes(fill = group), geom = "polygon", alpha = 0.08, level = 0.95, type = "norm", linewidth = 0.3, show.legend = FALSE) +
  geom_point(size = 2.4, alpha = 0.9) + scale_colour_manual(values = PAL_GROUP, labels = group_labels, name = "Group") +
  scale_fill_manual(values = PAL_GROUP, guide = "none") + labs(x = pclab(1), y = pclab(2)) + theme_pub(10))
pcaB <- ggplot(pdat, aes(PC1, PC2, colour = suffix, shape = group)) + geom_point(size = 2.4, alpha = 0.9) +
  scale_colour_manual(values = PAL_SUFFIX, name = "Title suffix") +
  scale_shape_manual(values = c(Control = 16, Advanced_DN = 15), labels = group_labels, name = "Group") +
  labs(x = pclab(1), y = pclab(2)) + theme_pub(10)
pcaC <- ggplot(pdat, aes(PC2, PC3, colour = group)) + geom_point(size = 2.4, alpha = 0.9) +
  scale_colour_manual(values = PAL_GROUP, labels = group_labels, name = "Group") + labs(x = pclab(2), y = pclab(3)) + theme_pub(10)
n_scree <- min(15, length(pca$ve))
pcaD <- ggplot(data.frame(PC = seq_len(n_scree), pve = 100 * pca$ve[seq_len(n_scree)]), aes(PC, pve)) + geom_col(fill = "grey35", width = 0.7) +
  geom_line(aes(group = 1), linewidth = 0.4) + geom_point(size = 1.4) + scale_x_continuous(breaks = seq_len(n_scree)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) + labs(x = "Principal component", y = "% variance explained") + theme_pub(10)
save_gg((pcaA + pcaB) / (pcaC + pcaD) + plot_annotation(tag_levels = "A", title = "Principal component analysis of variance-stabilised expression",
          subtitle = sprintf("Top %d most-variable genes (blind VST); ellipses = 95%% normal confidence region", pca$n_genes), caption = cap_n, theme = theme_pub(11)),
        "QC03_PCA_VST_multipanel", D$qc_fig, 10, 8.4)
save_gg(pcaA + labs(title = sprintf("PCA of VST expression (top %d variable genes)", pca$n_genes)) + theme_pub(10), "QC03b_PCA_group_single_panel", D$qc_fig, 5.5, 4)

# QC04 PC-covariate association heat-tile
assoc$PC <- factor(assoc$PC, levels = paste0("PC", seq_len(npc))); assoc$covariate <- factor(assoc$covariate, levels = rev(names(covs)))
assoc$star <- cut(assoc$padj_BH, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", ""))
p4 <- ggplot(assoc, aes(PC, covariate, fill = R2)) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = paste0(sprintf("%.2f", R2), "\n", star), colour = R2 > 0.5), size = 2.6, lineheight = 0.85) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), name = expression(R^2)) +
  scale_x_discrete(labels = function(x) paste0(x, "\n", sprintf("%.1f%%", 100 * pca$ve[as.integer(sub("PC", "", x))]))) +
  labs(x = NULL, y = NULL, title = "Association of principal components with biological and technical variables",
       subtitle = sprintf("Unadjusted R² from PC ~ covariate (linear model); * / ** / *** = BH-adjusted p < 0.05 / 0.01 / 0.001 across all %d tests", nrow(assoc)), caption = cap_n) +
  theme_pub(10) + theme(axis.line = element_blank(), axis.ticks = element_blank())
save_gg(p4, "QC04_PC_covariate_association", D$qc_fig, 9, 3.6)

# QC05 sample-correlation heatmap + QC06 dendrogram
hc <- hclust(as.dist(1 - cmat), method = "average")
ann_col <- data.frame(Group = factor(unname(group_labels[as.character(coldata$group)]), levels = unname(group_labels[grp_lv])),
                      `Title suffix` = coldata$suffix, row.names = coldata$GSM, check.names = FALSE)
ann_cols <- list(Group = setNames(PAL_GROUP[grp_lv], unname(group_labels[grp_lv])), `Title suffix` = PAL_SUFFIX[levels(coldata$suffix)])
rng_lo <- floor(min(cmat) * 100) / 100
ph_cor <- pheatmap::pheatmap(cmat, color = viridisLite::viridis(100), breaks = seq(rng_lo, 1, length.out = 101), cluster_rows = hc, cluster_cols = hc,
  annotation_col = ann_col, annotation_row = ann_col, annotation_colors = ann_cols, labels_row = coldata$label, labels_col = coldata$label,
  fontsize = 7, fontsize_row = 6, fontsize_col = 6, border_color = NA, treeheight_row = 18, treeheight_col = 18,
  main = "Sample-sample Spearman correlation (VST expression)", silent = TRUE)
save_base(draw_gtable(ph_cor), "QC05_sample_correlation_heatmap", D$qc_fig, 8, 7.4)

hc_l <- hc; hc_l$labels <- coldata$label[match(hc$labels, coldata$GSM)]
col_by_lab <- setNames(PAL_GROUP[as.character(coldata$group)], coldata$label)
save_base(function() {
  dend <- dendrapply(as.dendrogram(hc_l), function(n) { if (is.leaf(n)) attr(n, "nodePar") <- list(lab.col = col_by_lab[[attr(n, "label")]], lab.cex = 0.7, pch = NA); n })
  par(mar = c(5, 4.5, 3.2, 1), family = FONT)
  plot(dend, ylab = "Distance (1 - Spearman r)", main = "", cex.axis = 0.8, cex.lab = 0.9)
  mtext("Hierarchical clustering of samples (average linkage, VST expression)", side = 3, line = 1.4, font = 2, cex = 1)
  mtext(cap_n, side = 3, line = 0.2, cex = 0.7, col = "grey30")
  legend("topright", legend = unname(group_labels[grp_lv]), text.col = PAL_GROUP[grp_lv], bty = "n", cex = 0.85, title = "Leaf label colour")
}, "QC06_hierarchical_clustering", D$qc_fig, 10, 5)

# QC07 outlier diagnostics
mets <- c("Mean inter-sample correlation (robust z)", "log2 library size (robust z)", "Detected genes (robust z)",
          sprintf("Mahalanobis d², PC1-%d (within-group)", kk))
long <- rbind(data.frame(GSM = qc$GSM, label = qc$label, group = qc$group, metric = mets[1], value = qc$z_mean_correlation, thr = -QC_Z, flag = qc$flag_low_mean_correlation),
              data.frame(GSM = qc$GSM, label = qc$label, group = qc$group, metric = mets[2], value = qc$z_log2_library_size, thr = -QC_Z, flag = qc$flag_low_library_size),
              data.frame(GSM = qc$GSM, label = qc$label, group = qc$group, metric = mets[3], value = qc$z_detected_genes, thr = -QC_Z, flag = qc$flag_low_detected_genes),
              data.frame(GSM = qc$GSM, label = qc$label, group = qc$group, metric = mets[4], value = qc$mahalanobis_d2_PC1to5_within_group,
                         thr = qchisq(1 - QC_MAHAL_P, df = kk), flag = qc$flag_pca_outlier))
long$metric <- factor(long$metric, levels = mets); long$label_f <- factor(long$label, levels = levels(qc$label_f))
p7 <- ggplot(long, aes(label_f, value, colour = group)) + geom_hline(aes(yintercept = thr), linetype = "dashed", colour = "firebrick", linewidth = 0.4) +
  geom_point(aes(shape = flag, size = flag)) +
  ggrepel::geom_text_repel(data = subset(long, flag), aes(label = label), size = 2.3, colour = "black", max.overlaps = Inf, min.segment.length = 0, seed = 1) +
  facet_wrap(~ metric, scales = "free_y", ncol = 2) + scale_colour_manual(values = PAL_GROUP, labels = group_labels, name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 8), guide = "none") + scale_size_manual(values = c(`FALSE` = 1.6, `TRUE` = 2.8), guide = "none") +
  labs(x = "Samples (ordered by group)", y = NULL, title = "Sample outlier diagnostics",
       subtitle = sprintf("Dashed red = pre-specified flag threshold (robust z < -%g; Mahalanobis p < %g). Samples are excluded only after manual review.", QC_Z, QC_MAHAL_P), caption = cap_n) +
  theme_pub(10) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
save_gg(p7, "QC07_sample_outlier_diagnostics", D$qc_fig, 9, 6.6)

# QC08 low-expression / missing-value summary
n_ge <- rowSums(cnt_p >= MIN_COUNT)
p8a <- ggplot(data.frame(n = n_ge, pass = keep), aes(n, fill = pass)) +
  geom_histogram(binwidth = 1, boundary = -0.5, colour = "white", linewidth = 0.1) + geom_vline(xintercept = min_n - 0.5, linetype = "dashed") +
  scale_fill_manual(values = c(`TRUE` = "#009E73", `FALSE` = "grey65"), labels = c(`TRUE` = "Retained", `FALSE` = "Removed"), name = NULL) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(0, 10, 100, 1000, 10000), expand = expansion(mult = c(0, 0.05))) +
  labs(x = sprintf("Number of samples with >= %d reads", MIN_COUNT), y = "Genes (pseudo-log scale)", title = "Low-expression filter",
       subtitle = sprintf("Gene kept if >= %d reads in >= %d samples (smallest group size)", MIN_COUNT, min_n)) + theme_pub(10) + theme(legend.position = "inside", legend.position.inside = c(0.75, 0.8))
cat_df <- data.frame(category = factor(c("Zero in all samples", "Low expression (removed)", "Retained for QC/DEG"),
                                       levels = c("Zero in all samples", "Low expression (removed)", "Retained for QC/DEG")),
                     n = c(sum(rowSums(cnt_p) == 0), sum(!keep) - sum(rowSums(cnt_p) == 0), sum(keep)))
p8b <- ggplot(cat_df, aes(category, n, fill = category)) + geom_col(width = 0.65) + geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 3) +
  scale_fill_manual(values = c("grey35", "grey65", "#009E73"), guide = "none") + scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Genes", title = "Gene inventory", subtitle = sprintf("Missing values in count matrix: %d", sum(is.na(cnt_p)))) +
  theme_pub(10) + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_gg(p8a + p8b + plot_annotation(tag_levels = "A", caption = cap_n, theme = theme_pub(10)), "QC08_low_expression_summary", D$qc_fig, 9.5, 4.2)
logmsg("QC figures written")

# ---- 7. DESeq2: primary model (all samples, ~ group) -------------------------------------------------
fit_deseq <- function(cnt, cd, design, label) {
  cd <- droplevels(cd)
  mm <- model.matrix(design, cd)
  if (qr(mm)$rank < ncol(mm)) stop(label, ": design matrix is not full rank")
  kp <- filter_genes(cnt, cd$group)
  logmsg(sprintf("%s: %d samples, %d / %d genes pass the expression filter (>= %d reads in >= %d samples)", label, ncol(cnt), sum(kp), length(kp), MIN_COUNT, attr(kp, "min_samples")))
  list(dds = DESeq(DESeqDataSetFromMatrix(cnt[kp, ], cd, design), test = "Wald", sfType = "poscounts", quiet = TRUE), label = label)
}
get_res <- function(fit, num, den) {
  if (!all(c(num, den) %in% levels(colData(fit$dds)$group))) return(NULL)
  results(fit$dds, contrast = c("group", num, den), alpha = PADJ_CUT)
}
build_table <- function(dds, res, num, den, shrunk = NULL) {
  r <- as.data.frame(res)[, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  a <- ann[match(rownames(r), ann$GeneID), ]
  d <- data.frame(GeneID = rownames(r), symbol = a$symbol, label = a$label, gene_name = a$gene_name, gene_type = a$gene_type,
                  ensembl = a$ensembl, r, row.names = NULL, stringsAsFactors = FALSE)
  if (!is.null(shrunk)) d$log2FC_shrunk_apeglm <- shrunk[d$GeneID, "log2FoldChange"]
  nc <- counts(dds, normalized = TRUE); g <- as.character(colData(dds)$group)
  d[[paste0("mean_norm_count_", num)]] <- rowMeans(nc[d$GeneID, g == num, drop = FALSE])
  d[[paste0("mean_norm_count_", den)]] <- rowMeans(nc[d$GeneID, g == den, drop = FALSE])
  d$DEG_primary <- !is.na(d$padj) & d$padj < PADJ_CUT & is.finite(d$log2FoldChange) & abs(d$log2FoldChange) >= LFC_CUT
  d$direction <- ifelse(d$DEG_primary & d$log2FoldChange > 0, "Up", ifelse(d$DEG_primary & d$log2FoldChange < 0, "Down", "NS"))
  d$deg_class <- d$direction
  d[order(d$padj, d$pvalue, na.last = TRUE), ]
}
summ_row <- function(d, label, fit, tag, role, num, den) {
  primary <- d$DEG_primary %in% TRUE
  g <- as.character(colData(fit$dds)$group)
  data.frame(analysis = label, contrast = tag, role = role, suffix_shared_levels = conf$n_shared_suffix_levels[match(tag, conf$contrast)], design = paste(deparse(design(fit$dds)), collapse = ""),
             n_samples = ncol(fit$dds), n_numerator = sum(g == num), n_denominator = sum(g == den), genes_in_matrix = nrow(cnt),
             genes_tested_after_filter = nrow(d), genes_pvalue_NA = sum(is.na(d$pvalue)), genes_padj_NA = sum(is.na(d$padj)),
             primary_DEG_total = sum(primary), primary_DEG_fraction_of_tested = sum(primary) / max(1, nrow(d)),
             primary_DEG_up = sum(primary & d$log2FoldChange > 0), primary_DEG_down = sum(primary & d$log2FoldChange < 0),
             primary_DEG_LFC1_total = sum(primary & abs(d$log2FoldChange) >= 1), stringsAsFactors = FALSE)
}
# genes with an NA raw p-value (Cook's outlier filter): list them with the result obtained without that filter
cooks_na_table <- function(ft, dS, nu, de, d_primary = NULL) {
  na_ids <- dS$GeneID[is.na(dS$pvalue)]
  if (!length(na_ids)) return(NULL)
  r_off <- as.data.frame(results(ft$dds, contrast = c("group", nu, de), alpha = PADJ_CUT, cooksCutoff = FALSE))
  i <- match(na_ids, dS$GeneID)
  out <- data.frame(GeneID = na_ids, label = dS$label[i], baseMean = dS$baseMean[i], log2FoldChange = dS$log2FoldChange[i], stat = dS$stat[i],
                    max_cooks = mcols(ft$dds)[na_ids, "maxCooks"], padj_independent_filtering = dS$padj[i],
                    pvalue_cooksCutoff_off = r_off[na_ids, "pvalue"], padj_cooksCutoff_off = r_off[na_ids, "padj"], stringsAsFactors = FALSE)
  if (!is.null(d_primary)) { j <- match(na_ids, d_primary$GeneID); out$primary_log2FC <- d_primary$log2FoldChange[j]; out$primary_padj <- d_primary$padj[j] }
  out
}
cooks_note <- function(ck, label, tg) if (!is.null(ck))
  logmsg(sprintf("%s, %s: %d genes have NA raw p-values under the primary Cook's-distance filter; alternate Cook's-cutoff diagnostics written. Only the combined primary DEG rule is used to classify DEGs.",
                 label, tg, nrow(ck)))

logmsg("Fitting primary DESeq2 model: ~ group (reference = ", REF_GROUP, ")")
fit1 <- fit_deseq(cnt_p, coldata, ~ group, "PRIMARY (~ group)")
fit_type <- attr(dispersionFunction(fit1$dds), "fitType")
logmsg("Dispersion fit type: ", fit_type)
if (!has_apeg) logmsg("apeglm not installed: shrunken log2FC column skipped (tests and adjusted p-values are unaffected)")
shrunk_for <- function(num, den) {
  cf <- paste0("group_", num, "_vs_", den)
  if (!has_apeg || !cf %in% resultsNames(fit1$dds)) return(NULL)
  tryCatch(as.data.frame(lfcShrink(fit1$dds, coef = cf, type = "apeglm", quiet = TRUE)),
           error = function(e) { logmsg("LFC shrinkage skipped for ", cf, ": ", conditionMessage(e)); NULL })
}

d1 <- list(); summ <- NULL; shrunk_any <- FALSE
for (i in seq_len(nrow(CON))) {
  tg <- CON$tag[i]; nu <- CON$num[i]; de <- CON$den[i]
  sh <- shrunk_for(nu, de); if (!is.null(sh)) shrunk_any <- TRUE
  d <- build_table(fit1$dds, get_res(fit1, nu, de), nu, de, sh)
  shared_suffix_n <- conf$n_shared_suffix_levels[match(tg, conf$contrast)]
  d$suffix_shared_levels <- shared_suffix_n
  d$contrast_role <- CON$role[i]
  d$interpretation_warning <- if (tg == PRIMARY_TAG) {
    "Primary advanced-DKD-vs-control contrast. Early-DKD samples are excluded by design. Sample-title suffix meaning is undocumented; S1 is diagnostic sensitivity only and is not assumed to represent a batch."
  } else {
    "Non-primary contrast; exploratory only."
  }
  d1[[tg]] <- d
  wcsv(d, D$deg_tab, sprintf("DKD_%s_full.csv", tg))  # all tested-gene statistics; only DEG_primary defines DEG status
  wcsv(d[d$DEG_primary, ], D$deg_tab, sprintf("DKD_%s_DEG_primary.csv", tg))
  summary_model_label <- if (tg == PRIMARY_TAG) {
    "Primary model (~ group)"
  } else if (shared_suffix_n == 0) {
    "Exploratory unadjusted model (~ group; suffix-confounded)"
  } else {
    "Secondary exploratory model (~ group)"
  }
  summ <- rbind(summ, summ_row(d, summary_model_label, fit1, tg, CON$role[i], nu, de))
  logmsg(sprintf("%s [%s; %s]: %d tested; primary DEGs (padj < %g AND |log2FC| >= %.2f): %d (%d up / %d down)", CON$label[i], CON$role[i], summary_model_label, nrow(d), PADJ_CUT, LFC_CUT,
                 sum(d$DEG_primary), sum(d$DEG_primary & d$log2FoldChange > 0), sum(d$DEG_primary & d$log2FoldChange < 0)))
  ck <- cooks_na_table(fit1, d, nu, de)
  if (!is.null(ck)) {
    cook_role <- if (tg == PRIMARY_TAG) "PRIMARY" else if (shared_suffix_n == 0) "EXPLORATORY_CONFOUNDED" else "SECONDARY_EXPLORATORY"
    wcsv(ck, D$deg_tab, sprintf("DKD_cooks_NA_pvalue_genes_%s_%s.csv", cook_role, tg))
    cooks_note(ck, cook_role, tg)
  }

  # full ranked list for GSEA (signed Wald statistic; DESeq2 route of the workflow)
  rk <- d[!is.na(d$stat), c("GeneID", "symbol", "stat", "log2FoldChange", "padj")]; rk <- rk[order(-rk$stat), ]
  wcsv(rk, D$deg_rank, sprintf("DKD_%s_ranked_all_genes_Wald_stat.csv", tg))
  rk_s <- rk[!is.na(rk$symbol), ]; rk_s <- rk_s[order(-abs(rk_s$stat)), ]; rk_s <- rk_s[!duplicated(rk_s$symbol), ]   # duplicate rule: keep largest |Wald|
  write.table(rk_s[order(-rk_s$stat), c("symbol", "stat")], file.path(D$deg_rank, sprintf("DKD_%s_ranked_by_symbol_Wald_stat.rnk", tg)),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  logmsg(sprintf("Ranked list %s: %d genes (%d with unique symbols)", tg, nrow(rk), nrow(rk_s)))
}

# QC review of DEG fractions. The threshold is deliberately a warning only, not an automatic filter.
HIGH_DEG_FRACTION_WARN <- 0.50
rate_review <- do.call(rbind, lapply(names(d1), function(tg) {
  d <- d1[[tg]]
  frac <- sum(d$DEG_primary, na.rm = TRUE) / max(1, nrow(d))
  shared_n <- conf$n_shared_suffix_levels[match(tg, conf$contrast)]
  warn <- frac >= HIGH_DEG_FRACTION_WARN
  note_parts <- character(0)
  if (shared_n == 0) note_parts <- c(note_parts, "Contrast is completely confounded with the undocumented title suffix; exploratory only.")
  if (warn) note_parts <- c(note_parts, "High primary-DEG fraction is not automatically erroneous; verify count provenance, library sizes, QC/PCA, sample mapping, group labels, and model assumptions.")
  if (!length(note_parts)) note_parts <- "No >50% primary-DEG-fraction flag; standard QC and confounding checks still apply."
  note <- paste(note_parts, collapse = " ")
  data.frame(contrast = tg, role = CON$role[match(tg, CON$tag)], genes_after_expression_filter = nrow(d),
             genes_with_nonmissing_pvalue = sum(!is.na(d$pvalue)), genes_with_nonmissing_padj = sum(!is.na(d$padj)),
             primary_DEGs = sum(d$DEG_primary, na.rm = TRUE), primary_DEG_fraction_of_tested = frac,
             review_flag = if (warn) "REVIEW: >50% of filtered genes pass the combined primary DEG definition" else "No >50% primary-DEG-fraction flag",
             note = note, stringsAsFactors = FALSE)
}))
wcsv(rate_review, D$qc_tab, "QC_DEG_rate_review.csv")
for (i in seq_len(nrow(rate_review))) {
  if (rate_review$primary_DEG_fraction_of_tested[i] >= HIGH_DEG_FRACTION_WARN) {
    logmsg(sprintf("WARNING: %s has %.1f%% of expression-filtered genes passing the combined primary DEG definition. Review QC/design; no automatic threshold change.",
                   rate_review$contrast[i], 100 * rate_review$primary_DEG_fraction_of_tested[i]))
  }
}

# expression matrices for downstream ssGSEA / GSVA / WGCNA (all analysed samples)
vmat_deg <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(fit1$dds, blind = FALSE))
nc <- counts(fit1$dds, normalized = TRUE)
dump_mat <- function(m, name, digits = 4) wcsv(data.frame(GeneID = rownames(m), symbol = ann$label[match(rownames(m), ann$GeneID)], round(m, digits), check.names = FALSE, row.names = NULL), D$deg_expr, name)
dump_mat(vmat_qc, "DKD_VST_blind_matrix.csv"); dump_mat(vmat_deg, "DKD_VST_design_aware_matrix.csv"); dump_mat(nc, "DKD_normalized_counts.csv", 3)
saveRDS(fit1$dds, file.path(D$deg_obj, "DKD_dds_primary.rds"))

# ---- 8. DEG figures ---------------------------------------------------------------------------------------
ann_col_deg <- ann_col[coldata$GSM, , drop = FALSE]
hm_pal <- grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(101)
draw_deg_hm <- function(d, ids, title, row_lab) {
  z <- t(scale(t(vmat_deg[ids, coldata$GSM, drop = FALSE]))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
  arow <- data.frame(Direction = factor(ifelse(d$log2FoldChange[match(ids, d$GeneID)] > 0, "Up", "Down"), levels = c("Up", "Down")), row.names = ids)
  ph <- pheatmap::pheatmap(z, color = hm_pal, breaks = seq(-2.5, 2.5, length.out = 101), cluster_rows = TRUE, cluster_cols = TRUE, clustering_method = "ward.D2",
    annotation_col = ann_col_deg, annotation_row = arow, annotation_colors = c(ann_cols, list(Direction = c(Up = PAL_DEG[["Up"]], Down = PAL_DEG[["Down"]]))),
    labels_col = coldata$label, labels_row = if (row_lab) d$label[match(ids, d$GeneID)] else rep("", length(ids)), show_rownames = row_lab,
    fontsize = 8, fontsize_row = 6.5, fontsize_col = 6, border_color = NA, treeheight_row = 20, treeheight_col = 20, main = title, silent = TRUE)
  ph
}

deg_figures <- function(d, tg, lab, role, nu, de) {
  d$deg_class <- factor(d$deg_class, levels = cls_lv)
  nn <- table(d$deg_class); n_nu <- sum(coldata$group == nu); n_de <- sum(coldata$group == de)
  cls_lab <- c(Up = sprintf("Primary DEG: higher (n = %d)", nn["Up"]),
               NS = sprintf("Not a primary DEG (n = %s)", format(nn["NS"], big.mark = ",")),
               Down = sprintf("Primary DEG: lower (n = %d)", nn["Down"]))
  cap <- sprintf("DESeq2 Wald test; primary DEG requires BH-adjusted p < %g AND |log2FC| >= %.2f. %s genes tested; %d %s vs %d %s. Positive log2FC = higher in %s.", PADJ_CUT, LFC_CUT, format(nrow(d), big.mark = ","),
                 n_nu, group_labels[[nu]], n_de, group_labels[[de]], group_labels[[nu]])
  cap <- paste(strwrap(cap, width = 95), collapse = "\n")
  xlab_fc <- bquote(log[2]~"fold change ("*.(group_labels[[nu]])*" / "*.(group_labels[[de]])*")")
  pick <- function(dir, n) { x <- d[d$DEG_primary & d$log2FoldChange * dir > 0, ]; head(x[order(x$padj, -abs(x$stat)), ], n) }
  lab_up <- pick(1, max(N_VOLCANO_LABELS, 6)); lab_dn <- pick(-1, max(N_VOLCANO_LABELS, 6))

  # DEG01 volcano
  vd <- d[!is.na(d$pvalue), ]; xlim <- max(abs(vd$log2FoldChange), na.rm = TRUE) * 1.05
  volc <- ggplot(vd, aes(log2FoldChange, -log10(pmax(pvalue, 1e-300)), colour = deg_class)) +
    geom_point(data = subset(vd, deg_class == "NS"), size = 0.5, alpha = 0.35, stroke = 0) +
    geom_point(data = subset(vd, deg_class != "NS"), size = 0.9, alpha = 0.75, stroke = 0) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    ggrepel::geom_text_repel(data = rbind(head(lab_up, N_VOLCANO_LABELS), head(lab_dn, N_VOLCANO_LABELS)), aes(label = label), colour = "black", size = 2.6,
                             max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25, box.padding = 0.35, seed = 1) +
    scale_colour_manual(values = PAL_DEG, labels = cls_lab, breaks = cls_lv, name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(-xlim, xlim), breaks = scales::breaks_width(1)) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = xlab_fc, y = expression(-log[10]~"(p-value)"), title = sprintf("Differential expression in human kidney biopsies: %s", lab),
         subtitle = paste(strwrap(sprintf("GSE142025 | %s | dashed: |log2FC| = %.2f; point colours use the combined primary DEG rule", role, LFC_CUT), width = 85), collapse = "\n"), caption = cap) +
    theme_pub(11) + theme(legend.position = "bottom", legend.direction = "vertical", legend.box.just = "left")
  save_gg(volc, paste0("DEG01_volcano_", tg), D$deg_fig, 7.4, 7.6)

  # DEG02 MA plot
  ma_d <- d[d$baseMean > 0 & !is.na(d$log2FoldChange), ]
  ma <- ggplot(ma_d, aes(baseMean, log2FoldChange, colour = deg_class)) +
    geom_point(data = subset(ma_d, deg_class == "NS"), size = 0.5, alpha = 0.35, stroke = 0) +
    geom_point(data = subset(ma_d, deg_class != "NS"), size = 0.9, alpha = 0.75, stroke = 0) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.3) + geom_hline(yintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    scale_x_log10(labels = scales::label_log(), breaks = 10^(0:5)) + annotation_logticks(sides = "b", size = 0.3, short = unit(0.08, "cm"), mid = unit(0.14, "cm"), long = unit(0.2, "cm")) +
    scale_colour_manual(values = PAL_DEG, labels = cls_lab, breaks = cls_lv, name = NULL, drop = FALSE) + guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = "Mean of normalised counts", y = bquote(log[2]~"fold change ("*.(group_labels[[nu]])*" / "*.(group_labels[[de]])*")"),
         title = sprintf("MA plot: %s", lab), subtitle = sprintf("GSE142025 | %s", role), caption = cap) +
    theme_pub(11) + theme(legend.position = "bottom", legend.direction = "vertical", legend.box.just = "left")
  save_gg(ma, paste0("DEG02_MA_", tg), D$deg_fig, 7.4, 7.2)

  # DEG04 / DEG05 heatmaps (genes are DEG-selected, so the group separation is circular by construction)
  if (sum(d$DEG_primary, na.rm = TRUE) >= 4) {
    pool_name <- "primary-DEG"; pool <- d[d$DEG_primary, ]
    sel <- rbind(head(pool[pool$log2FoldChange > 0, ], N_HEATMAP_PER_DIR), head(pool[pool$log2FoldChange < 0, ], N_HEATMAP_PER_DIR))
    save_base(draw_gtable(draw_deg_hm(d, sel$GeneID, sprintf("Top %d primary DEGs (up to %d per direction; VST, row z-score)", nrow(sel), N_HEATMAP_PER_DIR), TRUE)),
              paste0("DEG04_heatmap_top_DEGs_", tg), D$deg_fig, 8.4, max(6, 2.6 + 0.13 * nrow(sel)))
    save_base(draw_gtable(draw_deg_hm(d, pool$GeneID, sprintf("All %d primary DEGs (VST, row z-score)", nrow(pool)), FALSE)),
              paste0("DEG05_heatmap_all_primary_DEGs_", tg), D$deg_fig, 8, 7.4)
  }

  # DEG06 top-gene expression (normalised counts)
  top12 <- rbind(head(lab_up, 6), head(lab_dn, 6))
  if (nrow(top12)) {
    tg_lab <- sprintf("%s\nlog2FC = %.2f, FDR = %s", top12$label, top12$log2FoldChange, format(top12$padj, digits = 2, scientific = TRUE))
    tl <- do.call(rbind, lapply(seq_len(nrow(top12)), function(i) data.frame(panel = factor(tg_lab[i], levels = tg_lab), GSM = colnames(nc),
                                value = nc[top12$GeneID[i], ] + 1, group = coldata[colnames(nc), "group"])))
    pt <- ggplot(tl, aes(group, value, fill = group)) + geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.3, alpha = 0.55, colour = "grey20") +
      { if (has_beesw) ggbeeswarm::geom_quasirandom(size = 0.9, width = 0.18, colour = "black", alpha = 0.7) else geom_jitter(size = 0.9, width = 0.12, height = 0, colour = "black", alpha = 0.7) } +
      facet_wrap(~ panel, scales = "free_y", ncol = 4) + scale_fill_manual(values = PAL_GROUP, guide = "none") + scale_y_log10() +
      scale_x_discrete(labels = group_labels) +
      labs(x = NULL, y = "Normalised count + 1 (log10 scale)", title = sprintf("Top differentially expressed genes: %s", lab),
           subtitle = "Strongest stringent DEGs by FDR (up to six per direction); all analysed samples shown", caption = cap) +
      theme_pub(9) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
    save_gg(pt, paste0("DEG06_top_DEG_expression_", tg), D$deg_fig, 9.5, 2.0 + 1.9 * ceiling(nrow(top12) / 4))
  }
  invisible(NULL)
}
for (i in seq_len(nrow(CON))) deg_figures(d1[[CON$tag[i]]], CON$tag[i], CON$label[i], CON$role[i], CON$num[i], CON$den[i])
logmsg("DEG figures written (heatmaps use DEG-selected genes, so group separation there is circular by construction)")

# DEG03 model diagnostics: raw p-value histograms, dispersion trend, Cook's distances
pv <- do.call(rbind, lapply(seq_len(nrow(CON)), function(i) data.frame(contrast = CON$label[i], pvalue = d1[[CON$tag[i]]]$pvalue)))
pv$contrast <- factor(pv$contrast, levels = CON$label); pv <- pv[!is.na(pv$pvalue), ]
ph <- ggplot(pv, aes(pvalue)) + geom_histogram(binwidth = 0.025, boundary = 0, fill = "grey35", colour = "white", linewidth = 0.15) +
  facet_wrap(~ contrast, nrow = 1) + scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Raw p-value", y = "Genes", title = "Raw p-value distributions",
       subtitle = "Distribution of raw p-values for genes tested") + theme_pub(10)
mc <- as.data.frame(mcols(fit1$dds)[, c("baseMean", "dispGeneEst", "dispFit", "dispersion")]); mc <- mc[!is.na(mc$dispGeneEst) & mc$dispGeneEst > 1e-6, ]   # drop genes at the dispersion floor (display only)
dp <- ggplot(mc, aes(baseMean)) + geom_point(aes(y = dispGeneEst, colour = "Gene-wise"), size = 0.3, alpha = 0.3, stroke = 0) +
  geom_point(aes(y = dispersion, colour = "Final (MAP)"), size = 0.3, alpha = 0.3, stroke = 0) +
  geom_line(aes(y = dispFit, colour = "Fitted trend"), data = mc[order(mc$baseMean), ], linewidth = 0.6) +
  scale_x_log10(labels = scales::label_log()) + scale_y_log10(labels = scales::label_log()) +
  scale_colour_manual(values = c(`Gene-wise` = "grey55", `Final (MAP)` = "#0072B2", `Fitted trend` = "#D55E00"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) + labs(x = "Mean of normalised counts", y = "Dispersion", title = "Dispersion estimation") +
  theme_pub(10) + theme(legend.position = "bottom")
ck <- assays(fit1$dds)[["cooks"]]
cstat <- do.call(rbind, lapply(colnames(ck), function(s) { v <- log10(ck[, s] + 1e-6)
  data.frame(GSM = s, ymin = quantile(v, 0.05, na.rm = TRUE), lower = quantile(v, 0.25, na.rm = TRUE), middle = median(v, na.rm = TRUE),
             upper = quantile(v, 0.75, na.rm = TRUE), ymax = max(v, na.rm = TRUE), group = as.character(coldata[s, "group"])) }))
cstat$GSM <- factor(cstat$GSM, levels = coldata$GSM)
cp <- ggplot(cstat, aes(GSM, fill = group)) + geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax), stat = "identity", linewidth = 0.25) +
  scale_fill_manual(values = PAL_GROUP, labels = group_labels, name = NULL) + scale_x_discrete(labels = setNames(coldata$label, coldata$GSM)) +
  labs(x = "Sample", y = expression(log[10]~"(Cook's distance)"), title = "Outlier influence per sample") +
  theme_pub(10) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5), legend.position = "bottom")
save_gg(ph / (dp + cp) + plot_annotation(tag_levels = "A", caption = sprintf("Primary model ~ group, %d samples; whiskers in C: 5th percentile to maximum", ncol(fit1$dds)), theme = theme_pub(10)),
        "DEG03_model_diagnostics", D$deg_fig, 10, 8.4)

# ---- 9. Sensitivity analyses ---------------------------------------------------------------------------------
sens <- list()
s1_tags <- conf$contrast[conf$n_shared_suffix_levels >= 1]
if (length(s1_tags) && nlevels(coldata$suffix) >= 2) {
  sens$S1_suffix_adjusted <- list(label = "S1: title-suffix-adjusted (~ suffix + group)", cd = coldata, design = ~ suffix + group, tags = s1_tags)
  if (length(setdiff(conf$contrast, s1_tags)))
    logmsg("S1 not reported for ", paste(setdiff(conf$contrast, s1_tags), collapse = ", "), ": the two groups share no title-suffix level, so the suffix effect cannot be separated from the group difference")
} else logmsg("S1 skipped: no contrast has two groups that share a title-suffix level")
# The primary model itself is now the advanced-DKD + control-only model; a separate S2
# two-group fit would duplicate the primary result and is therefore not reported as sensitivity.
if (length(cov_terms)) {
  sens$S3_covariate_adjusted <- list(label = "S3: clinical-covariate-adjusted", cd = coldata, design = as.formula(paste("~", paste(c(cov_terms, "group"), collapse = " + "))))
} else logmsg("S3 (age/sex/eGFR/UACR-adjusted model) not run: these variables are absent from the GEO metadata")
# S4: suffix-matched subsets (only samples whose suffix is present in both groups of the contrast)
for (i in seq_len(nrow(CON))) {
  lv <- rownames(bt)[bt[, CON$num[i]] > 0 & bt[, CON$den[i]] > 0]
  if (!length(lv)) next
  sub_m <- coldata[coldata$group %in% c(CON$num[i], CON$den[i]) & coldata$suffix %in% lv, ]
  n_m <- table(factor(sub_m$group, levels = c(CON$den[i], CON$num[i])))
  if (any(n_m < 2)) { logmsg("S4 skipped for ", CON$tag[i], ": fewer than 2 samples in a group within suffix ", paste(lv, collapse = "/")); next }
  sens[[paste0("S4_suffix_matched_", CON$tag[i])]] <- list(
    label = sprintf("S4: suffix-matched, title suffix %s only, %d %s vs %d %s (~ group)", paste(lv, collapse = "/"), n_m[[2]], group_labels[[CON$num[i]]], n_m[[1]], group_labels[[CON$den[i]]]),
    cd = sub_m, design = ~ group, tags = CON$tag[i])
}

conc <- list(); sens_long <- list()
for (nm in names(sens)) {
  s <- sens[[nm]]
  ft <- tryCatch(fit_deseq(cnt_p[, s$cd$GSM], s$cd, s$design, s$label), error = function(e) { logmsg("SKIPPED ", s$label, ": ", conditionMessage(e)); NULL })
  if (is.null(ft)) next
  for (i in seq_len(nrow(CON))) {
    tg <- CON$tag[i]; nu <- CON$num[i]; de <- CON$den[i]
    if (!is.null(s$tags) && !tg %in% s$tags) next
    res <- get_res(ft, nu, de); if (is.null(res)) next
    dS <- build_table(ft$dds, res, nu, de)
    shared_sens <- conf$n_shared_suffix_levels[match(tg, conf$contrast)]
    dS$suffix_shared_levels <- shared_sens
    dS$contrast_role <- CON$role[i]
    dS$interpretation_warning <- if (shared_sens == 0) {
      "EXPLORATORY ONLY: contrast is completely confounded with the undocumented sample-title suffix."
    } else if (tg == PRIMARY_TAG) {
      "Sensitivity comparison for primary advanced-DKD-vs-control contrast; suffix meaning remains undocumented."
    } else {
      "Secondary exploratory sensitivity result; interpret with sample-size and bulk-tissue limitations."
    }
    wcsv(dS, D$sens_tab, sprintf("DKD_%s_full_%s.csv", tg, nm))
    summ <- rbind(summ, summ_row(dS, s$label, ft, tg, CON$role[i], nu, de))
    ck_s <- cooks_na_table(ft, dS, nu, de, d1[[tg]])
    if (!is.null(ck_s)) { wcsv(ck_s, D$sens_tab, sprintf("DKD_cooks_NA_pvalue_genes_%s_%s.csv", nm, tg)); cooks_note(ck_s, s$label, tg) }
    m <- merge(d1[[tg]][, c("GeneID", "log2FoldChange", "stat", "DEG_primary")], dS[, c("GeneID", "log2FoldChange", "stat", "DEG_primary")], by = "GeneID", suffixes = c("_primary", "_sens"))
    panel <- sprintf("%s\n%s", sub(":.*$", "", s$label), CON$label[i])
    conc[[length(conc) + 1]] <- data.frame(analysis = s$label, contrast = tg, genes_in_common = nrow(m),
      pearson_log2FC = cor(m$log2FoldChange_primary, m$log2FoldChange_sens, use = "complete.obs"),
      spearman_wald = cor(m$stat_primary, m$stat_sens, method = "spearman", use = "complete.obs"),
      primary_DEGs = sum(m$DEG_primary_primary), sensitivity_DEGs = sum(m$DEG_primary_sens), DEGs_in_both = sum(m$DEG_primary_primary & m$DEG_primary_sens),
      jaccard_primary_DEGs = sum(m$DEG_primary_primary & m$DEG_primary_sens) / max(1, sum(m$DEG_primary_primary | m$DEG_primary_sens)),
      primary_DEGs_same_direction_in_sensitivity = sum(m$DEG_primary_primary & m$DEG_primary_sens & sign(m$log2FoldChange_primary) == sign(m$log2FoldChange_sens), na.rm = TRUE), stringsAsFactors = FALSE)
    m$panel <- panel; sens_long[[length(sens_long) + 1]] <- m
  }
}
wcsv(summ, D$deg_tab, "DEG_summary.csv")
for (i in seq_len(nrow(summ))) logmsg(sprintf("%s | %s: %d primary DEGs under padj < %g AND |log2FC| >= %.2f (%d up / %d down); NA raw p = %d", summ$analysis[i], summ$contrast[i], summ$primary_DEG_total[i], PADJ_CUT, LFC_CUT,
                                              summ$primary_DEG_up[i], summ$primary_DEG_down[i], summ$genes_pvalue_NA[i]))

if (length(conc)) {
  conc_df <- do.call(rbind, conc); wcsv(conc_df, D$sens_tab, "sensitivity_concordance.csv")
  sl <- do.call(rbind, sens_long)
  sl$cat <- factor(ifelse(sl$DEG_primary_primary & sl$DEG_primary_sens, "Both", ifelse(sl$DEG_primary_primary, "Primary only", ifelse(sl$DEG_primary_sens, "Sensitivity only", "Neither"))),
                   levels = c("Neither", "Primary only", "Sensitivity only", "Both"))
  sl$panel <- factor(sl$panel, levels = unique(sl$panel))
  ann_txt <- data.frame(panel = factor(unique(sl$panel), levels = levels(sl$panel)),
    txt = vapply(unique(as.character(sl$panel)), function(pn) { x <- sl[sl$panel == pn, ]
      sprintf("  r = %.3f\n  Primary DEGs: %s primary, %s here, %s both", cor(x$log2FoldChange_primary, x$log2FoldChange_sens, use = "complete.obs"),
              format(sum(x$DEG_primary_primary), big.mark = ","), format(sum(x$DEG_primary_sens), big.mark = ","), format(sum(x$DEG_primary_primary & x$DEG_primary_sens), big.mark = ",")) }, ""))
  n_pan <- nlevels(sl$panel); ncol_f <- min(3, n_pan); nrow_f <- ceiling(n_pan / ncol_f)
  p_sens <- ggplot(sl[order(sl$cat), ], aes(log2FoldChange_primary, log2FoldChange_sens, colour = cat)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey50", linewidth = 0.3) + geom_point(size = 0.5, alpha = 0.5, stroke = 0) +
    geom_text(data = ann_txt, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = 0, vjust = 1.3, size = 2.7, lineheight = 0.95) +
    facet_wrap(~ panel, ncol = ncol_f) + coord_equal() +
    scale_colour_manual(values = c(Neither = "grey80", `Primary only` = "#0072B2", `Sensitivity only` = "#009E73", Both = "#D55E00"), name = "FDR < 0.05 in") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = expression(log[2]*"FC, primary model (~ group)"), y = expression(log[2]*"FC, sensitivity model"), title = "Concordance of sensitivity analyses with the primary model",
         subtitle = "Each point is a gene tested in both models; grey line = identity",
         caption = paste(strwrap("Primary model uses only 21 advanced-DKD and 9 control samples. S1 adjusts for the unexplained sample-title suffix as diagnostic sensitivity only; S4 fits the shared suffix-A subset (only 2 controls). Neither result establishes that the suffix is a technical batch.", width = 150), collapse = "\n")) + theme_pub(10)
  save_gg(p_sens, "SENS01_concordance_scatter", D$sens_fig, 4.6 * ncol_f + 1, 4.8 * nrow_f + 1.2)
}

# ---- 10. Reproducibility record ------------------------------------------------------------------------------------
pk <- c(all_req, opt_pkgs)
wcsv(data.frame(package = pk, version = vapply(pk, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", ""),
                row.names = NULL), D$logs, "package_versions.csv")
md5 <- tools::md5sum(c(F_RUN, F_CNT, F_MTX))
wcsv(data.frame(file = basename(names(md5)), md5 = unname(md5), accession = ACCESSION), D$logs, "input_checksums.csv")
wcsv(data.frame(parameter = c("accession", "expression_input", "primary_contrast", "contrasts_run", "reference_group", "padj_cutoff", "log2FC_stringent_cutoff", "min_count",
                              "min_samples_for_filter", "genes_retained_primary", "PCA_top_genes", "QC_robust_z", "QC_mahalanobis_p", "DESeq2_test", "size_factor_method", "fitType",
                              "independent_filtering", "figure_dpi", "figure_formats", "seed", "excluded_samples", "apeglm_shrinkage", "high_deg_fraction_warning_threshold", "title_suffix_interpretation"),
                value = c(ACCESSION, "NCBI raw integer counts (GRCh38.p13); deposited log2 matrix not used", "Advanced_DN vs Control", paste(CON$tag, collapse = ";"), REF_GROUP,
                          PADJ_CUT, LFC_CUT, MIN_COUNT, min_n, sum(keep), PCA_TOP_N, QC_Z, QC_MAHAL_P, "Wald", "poscounts (matches supplied GEO2R code)", fit_type, "TRUE (DESeq2 default)", FIG_DPI,
                          paste(FIG_FORMATS, collapse = ","), SEED, if (length(EXCLUDE_SAMPLES)) paste(EXCLUDE_SAMPLES, collapse = ";") else "none",
                          if (shrunk_any) "yes" else "no (apeglm not installed or not applicable)", HIGH_DEG_FRACTION_WARN, "undocumented in GEO; not assumed to be a batch")), D$logs, "analysis_parameters.csv")
writeLines(capture.output(sessionInfo()), file.path(D$logs, "sessionInfo.txt"))
writeLines(c(paste0(basename(OUT_ROOT), "/"),
  " 00_metadata/        metadata.csv, metadata_DKD_analysis_samples.csv, sample_mapping.csv, sample_exclusion_log.csv, count-matrix validation",
  " 01_QC/              figures QC01-QC08 and tables (sample QC summary, PCA, PC-covariate association, suffix-vs-group balance, low-expression summary, QC_DEG_rate_review.csv)",
  " 02_DEG/tables       DKD_advanced_vs_control_full.csv (all tested-gene statistics + DEG_primary flag), DKD_advanced_vs_control_DEG_primary.csv (only padj < 0.05 AND |log2FC| >= 0.58); no FDR-only DEG list or class is produced",
  " 02_DEG/ranked_lists full Wald-statistic rankings (csv + .rnk) for GSEA, one per contrast",
  " 02_DEG/expression_matrices VST (blind and design-aware) and normalised counts for ssGSEA / GSVA / WGCNA",
  " 02_DEG/figures      volcano, MA, model diagnostics, heatmaps, top-gene expression",
  " 03_sensitivity/     S1 suffix-adjusted sensitivity (diagnostic only), S4 suffix-matched subset sensitivity (S3 clinical covariates if available): tables, concordance table + figure, Cook's NA-p-value diagnostics",
  " 04_logs/            run_log.txt, package versions, input checksums, analysis parameters, sessionInfo"),
  file.path(OUT_ROOT, "README_output_structure.txt"))
writeLines(c(
  "Interpretation warnings for GSE142025 ranked lists:",
  "- advanced_vs_control is the primary comparison; the title suffix is undocumented. Report the suffix-adjusted S1 result as a sensitivity analysis, not as proof that the suffix is a batch.",
  "- The six early-DKD samples are excluded by design because the primary question is advanced DKD versus control.",
  "- Do not interpret the high DEG fraction as automatically wrong; review QC, raw-count provenance, group mapping, PCA and model assumptions before final publication."),
  file.path(D$deg_rank, "DKD_ranked_list_interpretation_warnings.txt"))
logmsg("Finished. All outputs written to ", normalizePath(OUT_ROOT))
