#!/usr/bin/env Rscript
# =============================================================================
# 00_01_T2DM_Metadata_QC_DEG.R
# T2DM-DKD workflow | Stage 1 (metadata + QC) and Stage 2 (T2DM DEG, DESeq2)
# Dataset  : GSE164416, human pancreatic islets, NCBI/HTSeq raw gene counts
# Contrast : T2DM (T2D, n = 39) vs non-diabetic (ND, n = 18); IGT, IFG, T3cD are
#            excluded from modelling by design (shown only in a context PCA)
# Models   : primary  ~ group
#            sensitivity S1 ~ batch + group (library-prep date)
#                        S2 ~ group, deposited "in_ins_filtered_data_subset" only
#                        S3 clinical-covariate model, run ONLY if age/sex/BMI/HbA1c
#                           are present and complete in the GEO metadata
# Criteria : primary DEG = BH-adjusted p < 0.05 AND |log2FC| >= 0.58. No FDR-only DEG list is created.

# =============================================================================

# ---- 0. Packages -------------------------------------------------------------
req_cran <- c("ggplot2", "ggrepel", "patchwork", "pheatmap", "RColorBrewer",
              "matrixStats", "scales", "viridisLite")
req_bioc <- c("DESeq2", "SummarizedExperiment", "AnnotationDbi", "org.Hs.eg.db")
opt_pkgs <- c("ragg", "ggbeeswarm", "apeglm")      # optional: nicer output only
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
OUT_ROOT  <- if (length(.args) >= 2) .args[2] else "T2DM_DEG_Results"

CASE <- "T2D";  CTRL <- "ND"            # labels as in GEO "diabetes_status"
STATUS_LEVELS <- c("ND", "T2D", "IFG", "IGT", "T3cD")   # all diagnostic groups in the series
EXPECTED_N <- c(T2D = 39, ND = 18)      # from the workflow document
PADJ_CUT  <- 0.05                       # required BH-adjusted p-value criterion
LFC_CUT   <- 0.58                       # required effect-size criterion (|log2FC| >= 0.58)
DEG_DEFINITION <- "padj < 0.05 AND abs(log2FoldChange) >= 0.58"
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
PAL_GROUP <- setNames(c("#0072B2", "#D55E00"), c(CTRL, CASE))
group_labels <- setNames(c("Non-diabetic (ND)", "Type 2 diabetes (T2D)"), c(CTRL, CASE))
PAL_DEG <- c(Up = "#D55E00", Down = "#0072B2", NS = "#BDBDBD")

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

logmsg("T2DM metadata + QC + DEG pipeline started (GSE164416)")

# ---- 3. Read inputs and validate ---------------------------------------------------
find_input <- function(pattern, what) {
  f <- list.files(INPUT_DIR, pattern = pattern, full.names = TRUE, ignore.case = TRUE)
  if (!length(f)) stop("Input not found in '", normalizePath(INPUT_DIR), "': ", what, " (pattern ", pattern, ")")
  f_acc <- f[grepl("GSE164416", basename(f), fixed = TRUE, ignore.case = TRUE)]
  if (length(f_acc)) f <- f_acc
  if (length(f) > 1) {
    stop("Ambiguous input for ", what, ": ", paste(basename(f), collapse = "; "),
         ". Keep only the intended GSE164416 input file in INPUT_DIR or rename/archive duplicates.")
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
                             sequenced_bases = run$Bases, diabetes_status = run$diabetes_status,
                             library_prep_date_raw = run$library_prep_date,
                             ins_filtered_subset = toupper(as.character(run$in_ins_filtered_data_subset)) %in% "TRUE",
                             stringsAsFactors = FALSE), by = "GSM", all = TRUE)
if (anyNA(meta$diabetes_status) || anyNA(meta$series_title)) stop("SRA run table and series matrix do not cover the same samples")
unknown_status <- setdiff(unique(meta$diabetes_status), STATUS_LEVELS)
if (length(unknown_status)) stop("Unexpected diabetes_status values (add them to STATUS_LEVELS and the palette): ", paste(unknown_status, collapse = ", "))

# cross-check the two independent metadata sources
chk <- c(status = "sm_diabetes_status", batch = "sm_library_prep_date")
for (k in names(chk)) if (chk[k] %in% names(meta)) {
  a <- meta[[chk[k]]]; b <- meta[[if (k == "status") "diabetes_status" else "library_prep_date_raw"]]
  if (any(a != b | is.na(a) != is.na(b), na.rm = TRUE)) stop("Series matrix and SRA run table disagree for ", k)
}
logmsg("Series-matrix and SRA-run-table metadata agree (status, library-prep date)")

meta$donor_id <- sub("^Islets_(.+)_[^_]+$", "\\1", meta$series_title)
if (any(sub("^.*_", "", meta$series_title) != meta$diabetes_status)) stop("Sample-title suffix disagrees with diabetes status")
if (anyDuplicated(meta$donor_id))
  logmsg("WARNING: duplicated donor IDs (possible technical replicates): ", paste(unique(meta$donor_id[duplicated(meta$donor_id)]), collapse = ", "))
meta$batch_date <- as.Date(meta$library_prep_date_raw, format = "%d/%m/%Y")
if (anyNA(meta$batch_date)) stop("Unparseable library_prep_date")
meta$batch <- factor(format(meta$batch_date, "%Y-%m-%d"), levels = format(sort(unique(meta$batch_date)), "%Y-%m-%d"))
meta$group <- ifelse(meta$diabetes_status %in% c(CASE, CTRL), meta$diabetes_status, NA)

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
meta_all <- meta_all[order(factor(meta_all$diabetes_status, levels = STATUS_LEVELS), meta_all$GSM), ]
if (length(setdiff(EXCLUDE_SAMPLES, meta_all$GSM))) stop("EXCLUDE_SAMPLES not found in the metadata: ", paste(setdiff(EXCLUDE_SAMPLES, meta_all$GSM), collapse = ", "))
meta_all$primary_contrast <- meta_all$group %in% c(CASE, CTRL) & !(meta_all$GSM %in% EXCLUDE_SAMPLES)

prim <- meta_all[meta_all$primary_contrast, ]
prim$group <- factor(prim$group, levels = c(CTRL, CASE))       # reference level = ND
prim$batch <- droplevels(prim$batch)
prim$label <- if (anyDuplicated(prim$donor_id)) prim$GSM else prim$donor_id
tab_n <- table(prim$group)
logmsg(sprintf("Primary contrast: %d %s vs %d %s", tab_n[CASE], CASE, tab_n[CTRL], CTRL))
if (any(tab_n[names(EXPECTED_N)] != EXPECTED_N)) logmsg("WARNING: group sizes differ from the workflow expectation (39 T2D / 18 ND)")

# clinical covariates required by workflow Step 1.1: use only if present AND complete
cov_cols <- names(prim)[grepl("^sm_(age|sex|gender|bmi|hba1c)", names(prim), ignore.case = TRUE)]
cov_terms <- character(0)
for (cc in cov_cols) {
  x <- prim[[cc]]
  if (anyNA(x) || any(x %in% c("", "NA", "N/A")) || length(unique(x)) < 2) next
  xn <- suppressWarnings(as.numeric(x)); prim[[cc]] <- if (!anyNA(xn)) xn else factor(x); cov_terms <- c(cov_terms, cc)
}
for (v in c("age", "sex", "BMI", "HbA1c")) if (!any(grepl(paste0("^sm_", v), names(meta_all), ignore.case = TRUE))) meta_all[[v]] <- NA
logmsg("Clinical covariates available for modelling: ",
       if (length(cov_terms)) paste(cov_terms, collapse = ", ") else "none (only library-prep date and the INS-filter flag are recorded)")

coldata <- data.frame(GSM = prim$GSM, label = prim$label, group = prim$group, batch = prim$batch,
                      ins = factor(ifelse(prim$ins_filtered_subset, "TRUE", "FALSE")), prim[, cov_terms, drop = FALSE],
                      row.names = prim$GSM, stringsAsFactors = FALSE)
cnt_p <- cnt[, coldata$GSM]

wcsv(meta_all[, setdiff(names(meta_all), "batch_date")], D$meta, "metadata.csv")
wcsv(prim[, setdiff(names(prim), "batch_date")], D$meta, "metadata_primary_T2DM_vs_ND.csv")
mapping <- merge(mapping, meta_all[, c("GSM", "donor_id", "SRA_run", "BioSample", "diabetes_status", "primary_contrast")], by = "GSM", all.x = TRUE)
wcsv(mapping, D$meta, "sample_mapping.csv")

# stop if any donor appears more than once in the primary contrast (pseudoreplication)
dup_primary <- prim$donor_id[duplicated(prim$donor_id) | duplicated(prim$donor_id, fromLast = TRUE)]
if (length(dup_primary))
  stop("Duplicated donor IDs within the primary contrast (pseudoreplication risk): ",
       paste(sort(unique(dup_primary)), collapse = ", "),
       ". Review sample_mapping.csv, then remove or collapse replicates via EXCLUDE_SAMPLES.")
wcsv(data.frame(variable = names(meta_all), n_missing = vapply(meta_all, function(x) sum(is.na(x) | as.character(x) == ""), 1)),
     D$qc_tab, "QC_missing_values_metadata.csv")

# batch / flag balance versus disease group (informs whether adjustment is sensible)
bt <- table(Batch = coldata$batch, Group = coldata$group)
bal_p <- tryCatch(fisher.test(bt, simulate.p.value = TRUE, B = 1e5)$p.value, error = function(e) NA_real_)
ins_p <- tryCatch(fisher.test(table(coldata$ins, coldata$group))$p.value, error = function(e) NA_real_)
bt_df <- data.frame(batch = rownames(bt), as.data.frame.matrix(bt), check.names = FALSE)
bt_df$both_groups_present <- rowSums(bt > 0) == ncol(bt)
wcsv(bt_df, D$qc_tab, "QC_batch_group_counts.csv")
wcsv(data.frame(variable = c("library_prep_date (batch)", "in_ins_filtered_data_subset"),
                test = c("Fisher exact, simulated p (1e5)", "Fisher exact"), p_value = c(bal_p, ins_p),
                batches_with_both_groups = c(sum(bt_df$both_groups_present), NA)), D$qc_tab, "QC_covariate_balance_tests.csv")
logmsg(sprintf("Balance vs group: library-prep batch Fisher p = %.3g; INS-filter flag Fisher p = %.3g", bal_p, ins_p))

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
wcsv(data.frame(metric = c("Genes in count matrix", "Genes with zero counts in all primary samples", "Genes failing the expression filter",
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
qc <- data.frame(GSM = coldata$GSM, donor_id = prim$donor_id, label = coldata$label, group = coldata$group, batch = coldata$batch,
                 ins_filtered_subset = prim$ins_filtered_subset, library_size = colSums(cnt_p),
                 size_factor = sizeFactors(dds_qc)[coldata$GSM], detected_genes_ge1 = colSums(cnt_p >= 1),
                 detected_genes_ge_min_count = colSums(cnt_p >= MIN_COUNT), mean_spearman_vst = (rowSums(cmat) - 1) / (ncol(cmat) - 1),
                 row.names = NULL, stringsAsFactors = FALSE)
qc$z_log2_library_size <- robust_z(log2(qc$library_size))
qc$z_detected_genes    <- robust_z(qc$detected_genes_ge1)
qc$z_mean_correlation  <- robust_z(qc$mean_spearman_vst)
# Mahalanobis distance on PC1-5 residuals after removing group means: a sample is flagged only if it is
# unusual within its own group, so genuine T2D-vs-ND separation is not flagged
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

# sample exclusion log: samples outside the contrast + manual exclusions + QC-flagged-but-retained
fl_names <- grep("^flag_", names(qc), value = TRUE)
excl_out <- meta_all[!meta_all$primary_contrast, c("GSM", "donor_id", "diabetes_status")]
excl_out$type <- ifelse(excl_out$GSM %in% EXCLUDE_SAMPLES, "manual_exclusion", "not_in_primary_contrast")
excl_out$decision <- "excluded"
excl_out$reason <- ifelse(excl_out$GSM %in% EXCLUDE_SAMPLES, "Manual exclusion after QC review (EXCLUDE_SAMPLES)",
                          paste0("Diagnostic group ", excl_out$diabetes_status, " is not part of the primary T2D vs ND contrast"))
fl <- qc[qc$n_flags >= 1, ]
if (nrow(fl)) {
  fl_out <- data.frame(GSM = fl$GSM, donor_id = fl$donor_id, diabetes_status = as.character(fl$group), type = "QC_flag", decision = "retained",
                       reason = paste0("Flagged: ", apply(fl[, fl_names], 1, function(r) paste(sub("^flag_", "", fl_names[as.logical(r)]), collapse = "; ")),
                                       " (", fl$n_flags, " criterion/criteria); kept pending review"))
  excl_out <- rbind(excl_out, fl_out)
}
wcsv(excl_out, D$meta, "sample_exclusion_log.csv")

# PC vs covariate association (R2 and BH-adjusted p across all tests)
covs <- list(`Disease group` = coldata$group, `Library-prep batch` = coldata$batch, `INS-filter subset flag` = coldata$ins,
             `log2 library size` = log2(qc$library_size), `Detected genes` = qc$detected_genes_ge1)
assoc <- do.call(rbind, lapply(seq_len(npc), function(i) do.call(rbind, lapply(names(covs), function(cn) {
  s <- summary(lm(pca$x[, i] ~ covs[[cn]]))
  data.frame(PC = paste0("PC", i), covariate = cn, R2 = s$r.squared, adj_R2 = s$adj.r.squared,
             p_value = unname(pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)))
}))))
assoc$padj_BH <- p.adjust(assoc$p_value, "BH"); assoc$percent_variance_PC <- 100 * pca$ve[as.integer(sub("PC", "", assoc$PC))]
wcsv(assoc, D$qc_tab, "QC_PC_covariate_association.csv")

# ---- 6a. QC figures --------------------------------------------------------------------------------
cap_n <- sprintf("n = %d ND, %d T2D. HTSeq gene counts, GRCh38 (NCBI).", sum(coldata$group == CTRL), sum(coldata$group == CASE))
qc$label_f <- factor(qc$label, levels = qc$label[order(qc$group, qc$batch, qc$GSM)])
qc$flagged <- qc$n_flags >= 1
batch_pal <- setNames(viridisLite::viridis(nlevels(coldata$batch), end = 0.92), levels(coldata$batch))
x_theme <- theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5), panel.spacing = unit(0.4, "lines"))

# QC01 library size + detected genes
p1a <- ggplot(qc, aes(label_f, library_size / 1e6, fill = group)) + geom_col(width = 0.8) +
  geom_hline(yintercept = median(qc$library_size) / 1e6, linetype = "dashed", linewidth = 0.4) +
  geom_text(data = subset(qc, flagged), aes(label = "*"), vjust = 0.5, size = 5) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x", labeller = as_labeller(group_labels)) +
  scale_fill_manual(values = PAL_GROUP, guide = "none") + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Library size (million reads)", title = "Sequencing depth and gene detection per sample",
       subtitle = "Dashed line = cohort median; * = sample flagged by >= 1 QC criterion") +
  theme_pub() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p1b <- ggplot(qc, aes(label_f, detected_genes_ge1 / 1e3, colour = group)) +
  geom_segment(aes(xend = label_f, y = 0, yend = detected_genes_ge1 / 1e3), linewidth = 0.3) + geom_point(size = 1.8) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") + scale_colour_manual(values = PAL_GROUP, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Donor", y = "Genes with >= 1 read (thousands)", caption = cap_n) + theme_pub() + x_theme + theme(strip.text = element_blank())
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
  facet_grid(space ~ group, scales = "free", space = "free_x") + scale_fill_manual(values = PAL_GROUP, guide = "none") +
  labs(x = "Donor", y = "Expression value (expressed genes)", title = "Expression distributions before and after variance stabilisation",
       subtitle = "Boxes = IQR, whiskers = 5th-95th percentile; genes passing the expression filter only", caption = cap_n) + theme_pub() + x_theme
save_gg(p2, "QC02_expression_distributions_raw_vs_VST", D$qc_fig, 9, 6)

# QC03 PCA (multi-panel + single-panel journal version)
pdat <- merge(data.frame(GSM = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2]), qc[, c("GSM", "label", "group", "batch", "ins_filtered_subset", "flagged")], by = "GSM")
pclab <- function(i) sprintf("PC%d (%.1f%% variance)", i, 100 * pca$ve[i])
rep_lab <- function(p) p + ggrepel::geom_text_repel(data = subset(pdat, flagged), aes(label = label), size = 2.3, colour = "black",
                                                    max.overlaps = Inf, min.segment.length = 0, seed = 1)
pcaA <- rep_lab(ggplot(pdat, aes(PC1, PC2, colour = group)) +
  stat_ellipse(aes(fill = group), geom = "polygon", alpha = 0.08, level = 0.95, type = "norm", linewidth = 0.3, show.legend = FALSE) +
  geom_point(size = 2.4, alpha = 0.9) + scale_colour_manual(values = PAL_GROUP, labels = group_labels, name = "Group") +
  scale_fill_manual(values = PAL_GROUP, guide = "none") + labs(x = pclab(1), y = pclab(2)) + theme_pub(10))
pcaB <- ggplot(pdat, aes(PC1, PC2, colour = batch, shape = group)) + geom_point(size = 2.4, alpha = 0.9) +
  scale_colour_manual(values = batch_pal, name = "Library-prep date") + scale_shape_manual(values = c(16, 17), labels = group_labels, name = "Group") +
  labs(x = pclab(1), y = pclab(2)) + theme_pub(10)
pcaC <- ggplot(pdat, aes(PC1, PC2, colour = group, shape = ins_filtered_subset)) + geom_point(size = 2.4, alpha = 0.9) +
  scale_colour_manual(values = PAL_GROUP, labels = group_labels, name = "Group") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "In INS-filtered\nsubset") + labs(x = pclab(1), y = pclab(2)) + theme_pub(10)
pcaD <- ggplot(data.frame(PC = 1:15, pve = 100 * pca$ve[1:15]), aes(PC, pve)) + geom_col(fill = "grey35", width = 0.7) +
  geom_line(aes(group = 1), linewidth = 0.4) + geom_point(size = 1.4) + scale_x_continuous(breaks = 1:15) +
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
save_gg(p4, "QC04_PC_covariate_association", D$qc_fig, 9, 3.9)

# QC05 sample-correlation heatmap + QC06 dendrogram
hc <- hclust(as.dist(1 - cmat), method = "average")
ann_col <- data.frame(Group = factor(group_labels[as.character(coldata$group)], levels = group_labels),
                      `Library-prep date` = coldata$batch, `INS-filter subset` = factor(as.character(prim$ins_filtered_subset), levels = c("TRUE", "FALSE")),
                      row.names = coldata$GSM, check.names = FALSE)
ann_cols <- list(Group = setNames(PAL_GROUP, group_labels), `Library-prep date` = batch_pal, `INS-filter subset` = c(`TRUE` = "grey25", `FALSE` = "grey85"))
rng_lo <- floor(min(cmat) * 100) / 100
ph_cor <- pheatmap::pheatmap(cmat, color = viridisLite::viridis(100), breaks = seq(rng_lo, 1, length.out = 101), cluster_rows = hc, cluster_cols = hc,
                             annotation_col = ann_col, annotation_row = ann_col, annotation_colors = ann_cols, labels_row = coldata$label, labels_col = coldata$label,
                             fontsize = 7, fontsize_row = 4.5, fontsize_col = 4.5, border_color = NA, treeheight_row = 18, treeheight_col = 18,
                             main = "Sample-sample Spearman correlation (VST expression)", silent = TRUE)
save_base(draw_gtable(ph_cor), "QC05_sample_correlation_heatmap", D$qc_fig, 8.5, 8)

hc_l <- hc; hc_l$labels <- coldata$label[match(hc$labels, coldata$GSM)]
col_by_lab <- setNames(PAL_GROUP[as.character(coldata$group)], coldata$label)
save_base(function() {
  dend <- dendrapply(as.dendrogram(hc_l), function(n) { if (is.leaf(n)) attr(n, "nodePar") <- list(lab.col = col_by_lab[[attr(n, "label")]], lab.cex = 0.6, pch = NA); n })
  par(mar = c(5, 4.5, 3.2, 1), family = FONT)
  plot(dend, ylab = "Distance (1 - Spearman r)", main = "", cex.axis = 0.8, cex.lab = 0.9)
  mtext("Hierarchical clustering of samples (average linkage, VST expression)", side = 3, line = 1.4, font = 2, cex = 1)
  mtext(cap_n, side = 3, line = 0.2, cex = 0.7, col = "grey30")
  legend("topright", legend = unname(group_labels[names(PAL_GROUP)]), text.col = PAL_GROUP, bty = "n", cex = 0.85, title = "Leaf label colour")
}, "QC06_hierarchical_clustering", D$qc_fig, 11, 5)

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
  labs(x = "Samples (ordered by group, then batch)", y = NULL, title = "Sample outlier diagnostics",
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

# QC09 context PCA: all five diagnostic groups (not used for modelling)
ca <- cnt[, meta_all$GSM]; ka <- rowSums(ca >= MIN_COUNT) >= min_n
dd_all <- DESeqDataSetFromMatrix(ca[ka, ], data.frame(status = factor(meta_all$diabetes_status), row.names = meta_all$GSM), ~ 1)
pca_all <- do_pca(SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(estimateSizeFactors(dd_all), blind = TRUE)), PCA_TOP_N)
adf <- data.frame(pca_all$x[, 1:2], status = factor(meta_all$diabetes_status[match(rownames(pca_all$x), meta_all$GSM)], levels = STATUS_LEVELS))
adf$primary <- adf$status %in% c(CTRL, CASE)
pal5 <- c(PAL_GROUP, IFG = "#CC79A7", IGT = "#E69F00", T3cD = "#009E73")
p9 <- ggplot(adf, aes(PC1, PC2, colour = status, alpha = primary, size = primary)) + geom_point() + scale_colour_manual(values = pal5, name = "Diagnostic group") +
  scale_alpha_manual(values = c(`TRUE` = 0.95, `FALSE` = 0.55), guide = "none") + scale_size_manual(values = c(`TRUE` = 2.6, `FALSE` = 1.8), guide = "none") +
  labs(x = sprintf("PC1 (%.1f%% variance)", 100 * pca_all$ve[1]), y = sprintf("PC2 (%.1f%% variance)", 100 * pca_all$ve[2]),
       title = sprintf("Context: all %d islet samples in the series", nrow(adf)),
       subtitle = "IFG, IGT and T3cD are not part of the primary T2D vs ND contrast (larger points = primary contrast groups)",
       caption = sprintf("Blind VST, top %d variable genes.", PCA_TOP_N)) + theme_pub(10)
save_gg(p9, "QC09_PCA_all_diagnostic_groups_context", D$qc_fig, 7.4, 5.4)
logmsg("QC figures written")

# ---- 7. DESeq2 differential expression (primary) ------------------------------------------------
fit_deseq <- function(cnt, cd, design, label) {
  mm <- model.matrix(design, cd)
  if (qr(mm)$rank < ncol(mm)) stop(label, ": design matrix is not full rank")
  kp <- filter_genes(cnt, cd$group)
  logmsg(sprintf("%s: gene filter (>= %d reads in >= %d samples) kept %d / %d genes", label, MIN_COUNT, attr(kp, "min_samples"), sum(kp), nrow(cnt)))
  d <- DESeq(DESeqDataSetFromMatrix(cnt[kp, ], cd, design), quiet = TRUE)     # size factors -> dispersions -> Wald test
  list(dds = d, res = results(d, contrast = c("group", CASE, CTRL), alpha = PADJ_CUT), label = label)
}
build_table <- function(fit, shrunk = NULL) {
  dds <- fit$dds; r <- as.data.frame(fit$res)
  a <- ann[match(rownames(r), ann$GeneID), ]
  d <- data.frame(GeneID = rownames(r), symbol = a$symbol, label = a$label, gene_name = a$gene_name, gene_type = a$gene_type, ensembl = a$ensembl,
                  r[, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")], row.names = NULL, stringsAsFactors = FALSE)
  if (!is.null(shrunk)) d$log2FC_shrunk_apeglm <- shrunk[d$GeneID, "log2FoldChange"]
  nc <- counts(dds, normalized = TRUE); g <- as.character(colData(dds)$group)
  d[[paste0("mean_norm_count_", CASE)]] <- rowMeans(nc[d$GeneID, g == CASE, drop = FALSE])
  d[[paste0("mean_norm_count_", CTRL)]] <- rowMeans(nc[d$GeneID, g == CTRL, drop = FALSE])
  d$DEG_primary <- !is.na(d$padj) & d$padj < PADJ_CUT & is.finite(d$log2FoldChange) & abs(d$log2FoldChange) >= LFC_CUT
  d$direction <- ifelse(d$DEG_primary & d$log2FoldChange > 0, "Up", ifelse(d$DEG_primary & d$log2FoldChange < 0, "Down", "NS"))
  d$deg_class <- d$direction
  d[order(d$padj, d$pvalue, na.last = TRUE), ]
}
summ_row <- function(d, label, fit) {
  st <- d$DEG_primary %in% TRUE
  data.frame(analysis = label, design = deparse(design(fit$dds)), n_samples = ncol(fit$dds), n_case = sum(colData(fit$dds)$group == CASE),
             n_control = sum(colData(fit$dds)$group == CTRL), genes_in_matrix = nrow(cnt), genes_tested_after_filter = nrow(d),
             genes_pvalue_NA = sum(is.na(d$pvalue)), genes_padj_NA = sum(is.na(d$padj)),
             primary_DEG_total = sum(st), primary_DEG_fraction_of_tested = sum(st) / max(1, nrow(d)),
             primary_DEG_up = sum(st & d$log2FoldChange > 0), primary_DEG_down = sum(st & d$log2FoldChange < 0),
             primary_DEG_LFC1_total = sum(st & abs(d$log2FoldChange) >= 1),
             primary_DEG_LFC1_up = sum(st & d$log2FoldChange >= 1), primary_DEG_LFC1_down = sum(st & d$log2FoldChange <= -1))
}

logmsg("Fitting DESeq2 model: ~ group (reference = ", CTRL, ")")
fit1 <- fit_deseq(cnt_p, coldata, ~ group, "PRIMARY (~ group)")
shrunk <- NULL
if (has_apeg) shrunk <- tryCatch({
  cf <- paste0("group_", CASE, "_vs_", CTRL); stopifnot(cf %in% resultsNames(fit1$dds))
  as.data.frame(lfcShrink(fit1$dds, coef = cf, type = "apeglm", quiet = TRUE))
}, error = function(e) { logmsg("LFC shrinkage skipped: ", conditionMessage(e)); NULL }) else logmsg("apeglm not installed: shrunken log2FC column skipped (tests unaffected)")
d1 <- build_table(fit1, shrunk)
fit_type <- attr(dispersionFunction(fit1$dds), "fitType")
logmsg("Dispersion fit type: ", fit_type)

wcsv(d1, D$deg_tab, "T2DM_DEG_full.csv")  # all tested genes and full statistics; DEG_primary is the sole DEG flag
wcsv(d1[d1$DEG_primary, ], D$deg_tab, "T2DM_DEG_primary.csv")
summ <- summ_row(d1, "PRIMARY: T2D vs ND (~ group)", fit1)
logmsg(sprintf("PRIMARY DEGs [padj < %g AND |log2FC| >= %.2f]: %d (%d up / %d down)", PADJ_CUT, LFC_CUT,
               summ$primary_DEG_total, summ$primary_DEG_up, summ$primary_DEG_down))
HIGH_PRIMARY_DEG_FRACTION_WARN <- 0.50
primary_deg_fraction <- sum(d1$DEG_primary, na.rm = TRUE) / max(1, nrow(d1))
rate_review <- data.frame(
  contrast = "T2D_vs_ND", genes_after_expression_filter = nrow(d1),
  genes_with_nonmissing_padj = sum(!is.na(d1$padj)), primary_DEGs = sum(d1$DEG_primary, na.rm = TRUE),
  primary_DEG_fraction_of_all_filtered_genes = primary_deg_fraction,
  review_flag = if (primary_deg_fraction >= HIGH_PRIMARY_DEG_FRACTION_WARN) "REVIEW: >=50% pass the combined primary DEG definition" else "No >=50% primary-DEG-fraction flag",
  note = paste0("Diagnostic only. Primary DEG requires padj < ", PADJ_CUT, " AND |log2FC| >= ", LFC_CUT, ". Check count provenance, sample mapping, QC, design and biological context; do not adjust thresholds to obtain a preferred count."),
  stringsAsFactors = FALSE)
wcsv(rate_review, D$qc_tab, "QC_DEG_rate_review.csv")
if (primary_deg_fraction >= HIGH_PRIMARY_DEG_FRACTION_WARN) logmsg(sprintf("WARNING: %.1f%% pass the combined primary DEG definition; review QC/design and input provenance (no automatic threshold change).", 100 * primary_deg_fraction))

# ranked lists for GSEA (signed Wald statistic; all tested genes)
rk <- d1[!is.na(d1$stat), c("GeneID", "symbol", "stat", "log2FoldChange", "padj")]; rk <- rk[order(-rk$stat), ]
wcsv(rk, D$deg_rank, "T2DM_ranked_all_genes_Wald_stat.csv")
rk_s <- rk[!is.na(rk$symbol), ]; rk_s <- rk_s[order(-abs(rk_s$stat)), ]; rk_s <- rk_s[!duplicated(rk_s$symbol), ]   # duplicate rule: keep largest |Wald|
rk_s <- rk_s[order(-rk_s$stat), ]
write.table(rk_s[, c("symbol", "stat")], file.path(D$deg_rank, "T2DM_ranked_by_symbol_Wald_stat.rnk"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# expression matrices for downstream stages (ssGSEA / GSVA / WGCNA)
vmat_deg <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(fit1$dds, blind = FALSE))
nc <- counts(fit1$dds, normalized = TRUE)
dump_mat <- function(m, name, digits) wcsv(data.frame(GeneID = rownames(m), symbol = ann$label[match(rownames(m), ann$GeneID)], round(m, digits),
                                                      check.names = FALSE, row.names = NULL), D$deg_expr, name)
dump_mat(vmat_qc, "T2DM_VST_blind_matrix.csv", 4); dump_mat(vmat_deg, "T2DM_VST_design_aware_matrix.csv", 4); dump_mat(nc, "T2DM_normalized_counts.csv", 3)
saveRDS(fit1$dds, file.path(D$deg_obj, "T2DM_dds_primary.rds"))

# ---- 7a. DEG figures ---------------------------------------------------------------------------------
cap <- sprintf("DESeq2 Wald test, T2D (n = %d) vs ND (n = %d); %s genes tested. Positive log2FC = higher in T2D.",
               sum(coldata$group == CASE), sum(coldata$group == CTRL), format(nrow(d1), big.mark = ","))
cls_lv <- c("Up", "NS", "Down"); d1$deg_class <- factor(d1$deg_class, levels = cls_lv)
nn <- table(d1$deg_class)
cls_lab <- c(Up = sprintf("Primary DEG: higher (%d)", nn["Up"]),
             NS = sprintf("Not a primary DEG (%s)", format(nn["NS"], big.mark = ",")),
             Down = sprintf("Primary DEG: lower (%d)", nn["Down"]))
pick <- function(dir, n) { x <- d1[d1$DEG_primary & d1$log2FoldChange * dir > 0, ]; head(x[order(x$padj, -abs(x$stat)), ], n) }
lab_up <- pick(1, max(N_VOLCANO_LABELS, 6)); lab_dn <- pick(-1, max(N_VOLCANO_LABELS, 6))

vd <- d1[!is.na(d1$pvalue), ]; xlim <- max(abs(vd$log2FoldChange), na.rm = TRUE) * 1.05
volc <- ggplot(vd, aes(log2FoldChange, -log10(pmax(pvalue, 1e-300)), colour = deg_class)) +
  geom_point(data = subset(vd, deg_class == "NS"), size = 0.7, alpha = 0.5, stroke = 0) +
  geom_point(data = subset(vd, deg_class != "NS"), size = 1.1, alpha = 0.85, stroke = 0) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dotted", linewidth = 0.4, colour = "grey30") +
  ggrepel::geom_text_repel(data = rbind(head(lab_up, N_VOLCANO_LABELS), head(lab_dn, N_VOLCANO_LABELS)), aes(label = label), colour = "black", size = 2.9,
                           fontface = "italic", family = FONT, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25, box.padding = 0.35, point.padding = 0.2, seed = 1) +
  scale_colour_manual(values = PAL_DEG, breaks = cls_lv, labels = cls_lab, name = NULL, drop = FALSE) +
  scale_x_continuous(limits = c(-xlim, xlim), breaks = scales::breaks_width(1)) +
  labs(x = expression(log[2]~"fold change (T2D / ND)"), y = expression(-log[10]~"(p-value)"), title = "Differential expression in human pancreatic islets: T2D vs non-diabetic",
       subtitle = "GSE164416 · DESeq2 Wald test · coloured points pass BOTH padj < 0.05 and |log₂FC| ≥ 0.58", caption = cap) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) + theme_pub(11) + theme(legend.position = "bottom", legend.direction = "vertical", legend.box.just = "left")
save_gg(volc, "DEG01_volcano_T2DM_vs_ND", D$deg_fig, 7.4, 7.6)

ma_d <- d1[d1$baseMean > 0 & !is.na(d1$log2FoldChange), ]
p_ma <- ggplot(ma_d, aes(baseMean, log2FoldChange, colour = deg_class)) +
  geom_point(data = subset(ma_d, deg_class == "NS"), size = 0.6, alpha = 0.45, stroke = 0) + geom_point(data = subset(ma_d, deg_class != "NS"), size = 1, alpha = 0.85, stroke = 0) +
  geom_hline(yintercept = 0, linewidth = 0.4) + geom_hline(yintercept = c(-LFC_CUT, LFC_CUT), linetype = "dotted", linewidth = 0.4, colour = "grey30") +
  scale_x_log10(labels = scales::label_log(), breaks = 10^(0:5)) + scale_colour_manual(values = PAL_DEG, breaks = cls_lv, labels = cls_lab, name = NULL, drop = FALSE) +
  annotation_logticks(sides = "b", size = 0.3, short = unit(0.8, "mm"), mid = unit(1.2, "mm"), long = unit(1.8, "mm")) +
  labs(x = "Mean of normalised counts (log scale)", y = expression(log[2]~"fold change (T2D / ND)"), title = "MA plot: effect size versus expression level",
       subtitle = "Unshrunken (MLE) log₂ fold changes; dotted = |log₂FC| 0.58", caption = cap) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) + theme_pub(11) + theme(legend.position = "bottom", legend.direction = "vertical")
save_gg(p_ma, "DEG02_MA_plot", D$deg_fig, 7.4, 6.8)

# model diagnostics: p-value histogram, dispersion, Cook's distance
ph <- ggplot(d1[!is.na(d1$pvalue), ], aes(pvalue)) + geom_histogram(breaks = seq(0, 1, 0.025), fill = "grey45", colour = "white", linewidth = 0.2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + labs(x = "Raw p-value", y = "Genes", title = "p-value distribution", subtitle = "Distribution of raw p-values for genes tested") + theme_pub(10)
mc <- as.data.frame(mcols(fit1$dds)[, c("baseMean", "dispGeneEst", "dispFit", "dispersion")])
mc <- mc[mc$baseMean > 0 & is.finite(mc$dispGeneEst) & mc$dispGeneEst > 1e-6, ]   # drop genes at the DESeq2 dispersion floor (display only)
dp <- ggplot(mc, aes(baseMean)) + geom_point(aes(y = dispGeneEst, colour = "Gene-wise estimate"), size = 0.4, alpha = 0.35, stroke = 0) +
  geom_point(aes(y = dispersion, colour = "Final (shrunken)"), size = 0.4, alpha = 0.35, stroke = 0) + geom_line(aes(y = dispFit, colour = "Fitted trend"), data = mc[order(mc$baseMean), ], linewidth = 0.8) +
  scale_colour_manual(values = c(`Gene-wise estimate` = "grey55", `Final (shrunken)` = "#0072B2", `Fitted trend` = "#D55E00"), breaks = c("Gene-wise estimate", "Final (shrunken)", "Fitted trend"), name = NULL) +
  scale_x_log10() + scale_y_log10() + labs(x = "Mean of normalised counts", y = "Dispersion", title = "Dispersion estimates", subtitle = "Parametric mean–dispersion trend") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) + theme_pub(10) + theme(legend.position = "bottom")
ck <- assays(fit1$dds)[["cooks"]]
cstat <- do.call(rbind, lapply(colnames(ck), function(s) { v <- log10(ck[, s] + 1e-6); q <- quantile(v, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)
  data.frame(GSM = s, ymin = q[1], lower = q[2], middle = q[3], upper = q[4], ymax = q[5], max = max(v, na.rm = TRUE), group = as.character(coldata[s, "group"])) }))
cstat$GSM <- factor(cstat$GSM, levels = coldata$GSM)
cp <- ggplot(cstat, aes(GSM, fill = group)) + geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax), stat = "identity", linewidth = 0.25, width = 0.75) +
  geom_point(aes(y = max), size = 0.7, shape = 21, fill = "white", stroke = 0.3) + scale_fill_manual(values = PAL_GROUP, labels = group_labels, name = NULL) +
  labs(x = "Samples (ND, then T2D)", y = expression(log[10]~"Cook's distance"), title = "Cook's distance per sample", subtitle = "Boxes = IQR; whiskers = 5–95th percentile; open circle = per-sample maximum") +
  theme_pub(10) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
save_gg((ph + dp) / cp + plot_annotation(tag_levels = "A", caption = cap, theme = theme_pub(10)), "DEG03_model_diagnostics", D$deg_fig, 9, 7.2)

# heatmaps (design-aware VST, row z-score, unsupervised column clustering)
ann_col_deg <- ann_col[coldata$GSM, , drop = FALSE]
hm_pal <- colorRampPalette(c("#0072B2", "white", "#D55E00"))(100)
draw_deg_hm <- function(ids, title, row_lab) {
  z <- t(scale(t(vmat_deg[ids, coldata$GSM, drop = FALSE]))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
  arow <- data.frame(Direction = factor(ifelse(d1$log2FoldChange[match(ids, d1$GeneID)] > 0, "Up", "Down"), levels = c("Up", "Down")), row.names = ids)
  rownames(z) <- ids
  pheatmap::pheatmap(z, color = hm_pal, breaks = seq(-2.5, 2.5, length.out = 101), annotation_col = ann_col_deg, annotation_row = arow,
                     annotation_colors = c(ann_cols, list(Direction = c(Up = "#D55E00", Down = "#0072B2"))), clustering_method = "ward.D2",
                     labels_row = if (row_lab) d1$label[match(ids, d1$GeneID)] else rep("", length(ids)), show_rownames = row_lab, labels_col = coldata$label,
                     border_color = NA, fontsize = 8, fontsize_row = 6.5, fontsize_col = 4.5, treeheight_row = 20, treeheight_col = 20, main = title, silent = TRUE)
}
pool_name <- "primary-DEG"; pool <- d1[d1$DEG_primary, ]
if (nrow(pool) >= 4) {
  sel <- rbind(head(pool[pool$log2FoldChange > 0, ], N_HEATMAP_PER_DIR), head(pool[pool$log2FoldChange < 0, ], N_HEATMAP_PER_DIR))
  save_base(draw_gtable(draw_deg_hm(sel$GeneID, sprintf("Top %d DEGs (strongest FDR, up to %d per direction; VST, row z-score)", nrow(sel), N_HEATMAP_PER_DIR), TRUE)),
            "DEG04_heatmap_top_DEGs", D$deg_fig, 8, 9)
  save_base(draw_gtable(draw_deg_hm(pool$GeneID, sprintf("All %d %s DEGs (VST, row z-score)", nrow(pool), pool_name), FALSE)), "DEG05_heatmap_all_stringent_DEGs", D$deg_fig, 8, 7)
  logmsg("Note: DEG heatmaps are circular by construction (genes selected for group difference); they illustrate effect, not independent group separation.")

  top12 <- rbind(head(lab_up, 6), head(lab_dn, 6)); tg_lab <- sprintf("%s\nlog2FC = %.2f, FDR = %s", top12$label, top12$log2FoldChange, formatC(top12$padj, format = "e", digits = 1))
  tl <- do.call(rbind, lapply(seq_len(nrow(top12)), function(i) data.frame(panel = factor(tg_lab[i], levels = tg_lab), GSM = colnames(nc), value = nc[top12$GeneID[i], ] + 1, group = coldata[colnames(nc), "group"])))
  p_top <- ggplot(tl, aes(group, value, colour = group, fill = group)) + geom_boxplot(alpha = 0.18, outlier.shape = NA, linewidth = 0.4, width = 0.55) +
    { if (has_beesw) ggbeeswarm::geom_quasirandom(size = 1.1, alpha = 0.85, width = 0.22) else geom_jitter(width = 0.15, size = 1.1, alpha = 0.85) } +
    facet_wrap(~ panel, scales = "free_y", ncol = 4) + scale_y_log10() + scale_colour_manual(values = PAL_GROUP, guide = "none") + scale_fill_manual(values = PAL_GROUP, guide = "none") +
    labs(x = NULL, y = "Normalised count + 1 (log scale)", title = "Expression of the strongest T2D-associated genes",
         subtitle = "First six panels: top up-regulated genes; last six: top down-regulated genes (ranked by FDR among stringent DEGs)", caption = cap) +
    theme_pub(10) + theme(strip.text = element_text(size = 7.5, face = "bold", margin = margin(t = 3, b = 6)))
  save_gg(p_top, "DEG06_top_DEG_expression", D$deg_fig, 9.5, 7.2)
} else logmsg("Fewer than 4 DEGs: heatmaps and top-gene plots skipped")
logmsg("DEG figures written")

# ---- 8. Sensitivity analyses ---------------------------------------------------------------------------
cd_s <- coldata; cd_s$batch <- factor(paste0("b", gsub("-", "_", as.character(cd_s$batch))))      # syntactic level names for DESeq2
sens <- list(S1_batch_adjusted = list(label = "S1: batch-adjusted (~ batch + group)", cd = cd_s, design = ~ batch + group))
sub_i <- cd_s[cd_s$ins == "TRUE", ]
if (all(table(factor(sub_i$group, levels = c(CTRL, CASE))) >= 5)) sens$S2_ins_filtered_subset <- list(label = "S2: INS-filtered subset (~ group)", cd = droplevels(sub_i), design = ~ group) else
  logmsg("S2 skipped: fewer than 5 samples per group in the INS-filtered subset")
if (length(cov_terms)) {
  f <- as.formula(paste("~", paste(c(cov_terms, "group"), collapse = " + ")))
  sens$S3_covariate_adjusted <- list(label = paste0("S3: covariate-adjusted (", deparse(f), ")"), cd = cd_s, design = f)
} else logmsg("Age/sex/BMI/HbA1c are not in the GEO metadata: the covariate-adjusted (age + sex) model cannot be run")

cooks_na_table <- function(ft, dS, d_primary) {
  na_ids <- dS$GeneID[is.na(dS$pvalue)]
  if (!length(na_ids)) return(NULL)
  r_off <- as.data.frame(results(ft$dds, contrast = c("group", CASE, CTRL), alpha = PADJ_CUT, cooksCutoff = FALSE))
  i <- match(na_ids, dS$GeneID)
  data.frame(GeneID = na_ids, label = dS$label[i], baseMean = dS$baseMean[i], log2FoldChange = dS$log2FoldChange[i], stat = dS$stat[i],
             max_cooks = mcols(ft$dds)[na_ids, "maxCooks"], padj_independent_filtering = dS$padj[i],
             pvalue_cooksCutoff_off = r_off[na_ids, "pvalue"], padj_cooksCutoff_off = r_off[na_ids, "padj"],
             primary_log2FC = d_primary$log2FoldChange[match(na_ids, d_primary$GeneID)],
             primary_padj = d_primary$padj[match(na_ids, d_primary$GeneID)], row.names = NULL, stringsAsFactors = FALSE)
}

conc <- list(); sens_long <- list(); sens_fits <- list()
for (nm in names(sens)) {
  s <- sens[[nm]]
  ft <- tryCatch(fit_deseq(cnt_p[, s$cd$GSM], s$cd, s$design, s$label),
                 error = function(e) { logmsg("SKIPPED sensitivity model ", s$label, ": ", conditionMessage(e)); NULL })
  if (is.null(ft)) next
  dS <- build_table(ft); sens_fits[[nm]] <- ft
  wcsv(dS, D$sens_tab, sprintf("T2DM_DEG_full_%s.csv", nm)); summ <- rbind(summ, summ_row(dS, s$label, ft))
  ck_na <- cooks_na_table(ft, dS, d1)
  if (!is.null(ck_na)) {
    wcsv(ck_na, D$sens_tab, sprintf("T2DM_cooks_NA_pvalue_genes_%s.csv", nm))
    logmsg(sprintf("%s: %d genes have NA raw p-values under the primary Cook's-distance filter; alternate Cook's-cutoff diagnostics written. Only the combined primary DEG rule is used to classify DEGs.",
                   s$label, nrow(ck_na)))
  }
  m <- merge(d1[, c("GeneID", "log2FoldChange", "stat", "DEG_primary")], dS[, c("GeneID", "log2FoldChange", "stat", "DEG_primary")], by = "GeneID", suffixes = c("_primary", "_sens"))
  both <- m$DEG_primary_primary & m$DEG_primary_sens
  conc[[nm]] <- data.frame(analysis = s$label, genes_in_common = nrow(m), pearson_r_log2FC = cor(m$log2FoldChange_primary, m$log2FoldChange_sens, use = "complete.obs"),
                           spearman_rho_Wald = cor(m$stat_primary, m$stat_sens, method = "spearman", use = "complete.obs"),
                           primary_DEGs = sum(m$DEG_primary_primary), sensitivity_DEGs = sum(m$DEG_primary_sens), primary_DEGs_in_both = sum(both),
                           jaccard_primary_DEGs = sum(both) / sum(m$DEG_primary_primary | m$DEG_primary_sens),
                           primary_DEGs_same_direction_in_sensitivity = sum(m$DEG_primary_primary & sign(m$log2FoldChange_primary) == sign(m$log2FoldChange_sens), na.rm = TRUE),
                           sensitivity_DEGs_not_in_primary = sum(m$DEG_primary_sens & !m$DEG_primary_primary))
  m$analysis <- s$label; sens_long[[nm]] <- m
}
if (length(conc)) {
  conc_df <- do.call(rbind, conc); rownames(conc_df) <- NULL; wcsv(conc_df, D$sens_tab, "T2DM_sensitivity_concordance.csv")
  sl <- do.call(rbind, sens_long)
  sl$cat <- factor(ifelse(sl$DEG_primary_primary & sl$DEG_primary_sens, "Both", ifelse(sl$DEG_primary_primary, "Primary only", ifelse(sl$DEG_primary_sens, "Sensitivity only", "Neither"))),
                   levels = c("Neither", "Sensitivity only", "Primary only", "Both"))
  sl <- sl[order(sl$cat), ]
  ann_txt <- data.frame(analysis = conc_df$analysis, txt = sprintf("Pearson r = %.3f\nprimary DEGs in both: %d", conc_df$pearson_r_log2FC, conc_df$primary_DEGs_in_both))
  p_sens <- ggplot(sl, aes(log2FoldChange_primary, log2FoldChange_sens, colour = cat)) + geom_abline(slope = 1, intercept = 0, linewidth = 0.4, linetype = "dashed") +
    geom_point(size = 0.7, alpha = 0.7, stroke = 0) + geom_text(data = ann_txt, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -0.1, vjust = 1.3, size = 3) +
    facet_wrap(~ analysis, nrow = 1) +
    scale_colour_manual(values = c(Neither = "grey75", `Sensitivity only` = "#E69F00", `Primary only` = "#0072B2", Both = "#D55E00"), name = "Primary DEG in") +
    labs(x = expression(log[2]*"FC, primary (~ group)"), y = expression(log[2]*"FC, sensitivity model"), title = "Robustness of the T2D vs ND effect sizes to model choice",
         caption = "Dashed line = identity. Coloured categories indicate genes meeting BOTH primary DEG criteria in each model.") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) + coord_equal() + theme_pub(10) + theme(legend.position = "bottom")
  save_gg(p_sens, "SENS01_log2FC_concordance", D$sens_fig, 4.6 * length(sens) + 1, 5.6)
} else {
  logmsg("No sensitivity model completed; primary DEG outputs are retained and concordance plotting was skipped.")
}
wcsv(summ, D$deg_tab, "DEG_summary.csv")
for (i in seq_len(nrow(summ))) logmsg(sprintf("%s: %d primary DEGs under padj < %g AND |log2FC| >= %.2f (%d up / %d down)", summ$analysis[i], summ$primary_DEG_total[i], PADJ_CUT, LFC_CUT, summ$primary_DEG_up[i], summ$primary_DEG_down[i]))
logmsg("Sensitivity analyses complete")

# ---- 9. Reproducibility record -----------------------------------------------------------------------------
wcsv(data.frame(parameter = c("accession", "primary_contrast", "reference_group", "padj_cutoff", "log2FC_stringent_cutoff", "min_count", "min_samples_for_filter",
                              "genes_retained", "PCA_top_genes", "QC_robust_z", "QC_mahalanobis_p", "DESeq2_test", "fitType", "independent_filtering", "figure_dpi",
                              "figure_formats", "seed", "excluded_samples", "apeglm_shrinkage", "high_deg_fraction_warning_threshold"),
                value = c("GSE164416", paste(CASE, "vs", CTRL), CTRL, PADJ_CUT, LFC_CUT, MIN_COUNT, min_n, sum(keep), PCA_TOP_N, QC_Z, QC_MAHAL_P, "Wald", fit_type,
                          "TRUE (DESeq2 default)", FIG_DPI, paste(FIG_FORMATS, collapse = ","), SEED,
                          if (length(EXCLUDE_SAMPLES)) paste(EXCLUDE_SAMPLES, collapse = ";") else "none", if (!is.null(shrunk)) "yes" else "no", HIGH_PRIMARY_DEG_FRACTION_WARN)), D$logs, "analysis_parameters.csv")
pk <- c(all_req, opt_pkgs)
wcsv(data.frame(package = pk, version = vapply(pk, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", "")), D$logs, "package_versions.csv")
md5 <- tools::md5sum(c(F_RUN, F_CNT, F_MTX)); wcsv(data.frame(file = basename(names(md5)), md5 = unname(md5)), D$logs, "input_checksums_md5.csv")
writeLines(capture.output(sessionInfo()), file.path(D$logs, "sessionInfo.txt"))
writeLines(c(
  paste0(basename(OUT_ROOT), "/"),
  "  00_metadata/                metadata.csv, metadata_primary_T2DM_vs_ND.csv, sample_mapping.csv, sample_exclusion_log.csv, count_matrix_validation.txt",
  "  01_QC/figures/              QC01-QC09: library size, distributions, PCA, PC-covariate tiles, correlation heatmap, dendrogram, outliers, low-expression, context PCA",
  "  01_QC/tables/               sample QC summary + flags, PCA scores/variance, PC associations, batch balance, filter summaries, missing values, QC_DEG_rate_review.csv",
  "  02_DEG/tables/              T2DM_DEG_full.csv (all tested genes with combined DEG flag) / T2DM_DEG_primary.csv (only primary DEGs), DEG_summary (primary + sensitivity rows)",
  "  02_DEG/figures/             DEG01 volcano, DEG02 MA, DEG03 diagnostics, DEG04-05 heatmaps, DEG06 top genes",
  "  02_DEG/ranked_lists/        Wald-statistic ranked lists for GSEA (GeneID csv; symbol-collapsed .rnk)",
  "  02_DEG/expression_matrices/ blind VST, design-aware VST and normalised counts for ssGSEA / GSVA / WGCNA",
  "  02_DEG/objects/             DESeqDataSet (primary model) as .rds",
  "  03_sensitivity/             S1 batch-adjusted, S2 INS-filtered subset (S3 covariates if available): successful model tables, concordance table + figure, Cook's NA-p-value diagnostics",
  "  04_logs/                    run log, parameters, package versions, input checksums, sessionInfo"), file.path(OUT_ROOT, "README_output_structure.txt"))
logmsg("Done. All outputs are in: ", normalizePath(OUT_ROOT))
