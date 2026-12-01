#!/usr/bin/env Rscript
# =============================================================================
# FINAL STAGE: Shared immune/inflammatory candidate extraction for T2DM and DKD
#
# Purpose
#   Use the completed Stage 06 outputs generated after the DKD advanced-DKD/control-only rerun to generate a reproducible final
#   candidate set of genes associated with concordant immune/inflammatory
#   changes in BOTH diseases, with increasingly stringent evidence layers.
#   It also exports separate, overlapping classifications for:
#     (A) broad immune dysregulation,
#     (B) immune activation / leukocyte activation, and
#     (C) inflammation.
#
# This script DOES NOT rerun DEG, ssGSEA, GSVA, ORA, GSEA, or WGCNA.
# It reads the saved Stage 06 result tables only.
#
# Main filters
#   1) Primary DEG in both diseases: padj < 0.05 AND |log2FC| >= 0.58 in each.
#   2) Same non-zero direction in both diseases and immune-related annotation.
#   3) Annotated with an inflammation/innate immune pathway category.
#   4) Also part of the Stage 06 strict convergent-omics candidate list.
#   5) Final focused set: gene has direction-aware support in the SAME FDR-
#      significant, shared directionally concordant inflammatory pathway in
#      both diseases, as recorded in candidate_pathway_membership.csv.
#
# IMPORTANT:
#   These outputs identify genes associated with the analysed signatures; this
#   observational computational workflow does not by itself establish that a
#   gene CAUSES immune dysfunction or is a validated therapeutic target.
#
# Usage from RStudio: Source this script.
# Usage from terminal:
#   Rscript "16_Final_shared_immune_inflammation_gene_extraction.R" \
#     "D:/Objectives PHD T2D and DKD/Integration_Stage06_AdvancedControl_Run01" \
#     "D:/Objectives PHD T2D and DKD/Integration_Stage06_AdvancedControl_Run01/15_final_immune_inflammation_results_classified_advancedcontrol"
# =============================================================================

.args <- commandArgs(trailingOnly = TRUE)
DEFAULT_STAGE06_ROOT <- "D:/Objectives PHD T2D and DKD/Integration_Stage06_AdvancedControl_Run01"
STAGE06_ROOT <- if (length(.args) >= 1L && nzchar(.args[1L])) .args[1L] else DEFAULT_STAGE06_ROOT
OUT_DIR <- if (length(.args) >= 2L && nzchar(.args[2L])) .args[2L] else
  file.path(STAGE06_ROOT, "15_final_immune_inflammation_results_classified_advancedcontrol")

FDR_CUTOFF <- 0.05
LFC_CUTOFF <- 0.58

T8 <- file.path(STAGE06_ROOT, "13_cross_disease", "tables")
T9 <- file.path(STAGE06_ROOT, "14_candidates", "tables")

INPUTS <- c(
  shared_concordant_immune = file.path(T8, "shared_concordant_immune_genes.csv"),
  same_shared_pathway_support = file.path(T8, "gene_support_in_same_shared_pathway.csv"),
  strict_omics_candidates = file.path(T9, "omics_strict_targets_all.csv"),
  candidate_pathway_membership = file.path(T9, "candidate_pathway_membership.csv")
)

missing <- INPUTS[!file.exists(INPUTS)]
if (length(missing)) {
  stop(
    "Required Stage 06 output(s) not found. This script expects the completed Stage 06 advanced-control-only rerun output folder.\n",
    paste(paste0("  ", names(missing), ": ", missing), collapse = "\n"),
    "\nCheck STAGE06_ROOT or pass the correct folder as the first command-line argument."
  )
}

if (dir.exists(OUT_DIR) && length(list.files(OUT_DIR, all.files = FALSE, no.. = TRUE, recursive = TRUE))) {
  stop("Output folder already contains files: ", OUT_DIR,
       "\nChoose a new empty output folder (second command-line argument) to avoid mixing old and new results.")
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

log_lines <- character()
logmsg <- function(...) {
  z <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...))
  cat(z, "\n", sep = "")
  log_lines <<- c(log_lines, z)
}

rd <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                  na.strings = c("NA", "N/A"), strip.white = TRUE,
                  comment.char = "")
}
wcsv <- function(x, name) {
  utils::write.csv(x, file.path(OUT_DIR, name), row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
  invisible(NULL)
}
require_cols <- function(x, cols, label) {
  miss <- setdiff(cols, names(x))
  if (length(miss)) stop(label, " is missing required column(s): ", paste(miss, collapse = ", "))
}

as_num_checked <- function(x, col, label) {
  raw <- x[[col]]
  out <- suppressWarnings(as.numeric(as.character(raw)))
  if (any(!is.na(raw) & is.na(out))) stop(label, " column '", col, "' contains non-numeric values.")
  x[[col]] <- out
  x
}
parse_bool <- function(x) {
  if (is.logical(x)) return(x)
  z <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(z))
  out[z %in% c("TRUE", "T", "YES", "Y", "1")] <- TRUE
  out[z %in% c("FALSE", "F", "NO", "N", "0")] <- FALSE
  out
}
is_true <- function(x) !is.na(x) & x %in% TRUE
clean_chr <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(x) | z %in% c("", "NA", "N/A", "NULL", "NaN")] <- ""
  z
}
collapse_unique <- function(x, sep = "; ") {
  z <- unique(clean_chr(x)); z <- z[nzchar(z)]
  if (!length(z)) "" else paste(z, collapse = sep)
}

# Explicit category lists mirror the annotation names used in Stage 06.
# Broad immune-dysfunction set includes inflammatory as well as antigen-presentation,
# leukocyte-activation and adaptive-immune categories.
immune_dysfunction_gene_pattern <- paste(c(
  "Inflammatory_response", "Cytokine_chemokine", "Complement_innate_immunity",
  "Antigen_presentation", "Leukocyte_activation", "Interferon_response",
  "NFkB_TNF", "Adaptive_immune"
), collapse = "|")
inflammation_gene_pattern <- paste(c(
  "Inflammatory_response", "Cytokine_chemokine", "Complement_innate_immunity",
  "Interferon_response", "NFkB_TNF"
), collapse = "|")

# A pathway-name safeguard catches inflammatory pathways whose broad category was
# labelled "Other immune/inflammatory" by the upstream automated category rule.
inflammation_pathway_pattern <- paste(c(
  "INFLAMM", "CYTOKIN", "CHEMOKIN", "COMPLEMENT", "INTERFERON", "TNF",
  "NFKB", "NF_KB", "INTERLEUKIN", "JAK.?STAT", "ACUTE.?PHASE",
  "INNATE.?IMMUN", "LEUKOCYTE.?MEDIATED.?IMMUNITY", "LEUKOCYTE.?MIGRATION",
  "ANTIGEN.?PRESENTATION", "PHAGOCYT"
), collapse = "|")

# Immune-activation pathway terms are intentionally more specific than the broad
# immune-dysfunction definition. The activation gene panel is also used below,
# because a curated leukocyte-activation annotation can be relevant even when
# the gene's shared significant pathway has a different immune label.
activation_pathway_pattern <- paste(c(
  "IMMUNE.?ACTIVAT", "ACTIVAT.*IMMUNE", "LEUKOCYTE.?ACTIVAT",
  "LYMPHOCYTE.?ACTIVAT", "T.?CELL.?ACTIVAT", "B.?CELL.?ACTIVAT",
  "NEUTROPHIL.?ACTIVAT", "MACROPHAGE.?ACTIVAT",
  "FC.?GAMMA.?RECEPTOR.?SIGNAL", "T.?CELL.?RECEPTOR.?SIGNAL",
  "B.?CELL.?RECEPTOR.?SIGNAL", "IMMUNE.?EFFECTOR",
  "NATURAL.?KILLER.*CYTOTOXIC"
), collapse = "|")

logmsg("Final extraction started.")
logmsg("Stage 06 root: ", normalizePath(STAGE06_ROOT, winslash = "/", mustWork = TRUE))
logmsg("FDR cutoff = ", FDR_CUTOFF, "; strict effect-size cutoff = |log2FC| >= ", LFC_CUTOFF)

# -----------------------------------------------------------------------------
# 1) Shared concordant immune genes: require gene-level FDR significance in both
#    diseases and equal nonzero direction. Do not rely on annotations alone.
# -----------------------------------------------------------------------------
shared <- rd(INPUTS[["shared_concordant_immune"]])
req_shared <- c("symbol", "gene_class", "immune_any", "immune_cats_any",
                "T2_log2FC", "T2_padj", "T2_deg", "T2_deg_strict",
                "DK_log2FC", "DK_padj", "DK_deg", "DK_deg_strict")
require_cols(shared, req_shared, basename(INPUTS[["shared_concordant_immune"]]))
if (anyDuplicated(clean_chr(shared$symbol))) stop("The shared-concordant immune table contains duplicate gene symbols.")
for (nm in c("T2_log2FC", "T2_padj", "DK_log2FC", "DK_padj")) shared <- as_num_checked(shared, nm, "shared-concordant immune table")
for (nm in c("immune_any", "T2_deg", "T2_deg_strict", "DK_deg", "DK_deg_strict")) shared[[nm]] <- parse_bool(shared[[nm]])
shared$symbol <- clean_chr(shared$symbol)
shared$direction_check <- sign(shared$T2_log2FC) == sign(shared$DK_log2FC) &
  is.finite(shared$T2_log2FC) & is.finite(shared$DK_log2FC) &
  sign(shared$T2_log2FC) != 0 & sign(shared$DK_log2FC) != 0
shared$eligible_shared_significant_immune <-
  shared$gene_class == "Shared, concordant" & is_true(shared$immune_any) &
  is_true(shared$T2_deg) & is_true(shared$DK_deg) &
  is.finite(shared$T2_padj) & shared$T2_padj < FDR_CUTOFF &
  is.finite(shared$DK_padj) & shared$DK_padj < FDR_CUTOFF &
  abs(shared$T2_log2FC) >= LFC_CUTOFF & abs(shared$DK_log2FC) >= LFC_CUTOFF & shared$direction_check
shared1 <- shared[is_true(shared$eligible_shared_significant_immune), , drop = FALSE]
shared1$weaker_adjusted_p <- pmax(shared1$T2_padj, shared1$DK_padj)
shared1$minimum_absolute_log2FC <- pmin(abs(shared1$T2_log2FC), abs(shared1$DK_log2FC))
shared1 <- shared1[order(shared1$weaker_adjusted_p, -shared1$minimum_absolute_log2FC, shared1$symbol), , drop = FALSE]
shared1$analysis_level <- rep("Shared concordant primary DEG in both diseases (combined FDR + effect-size criteria)", nrow(shared1))
wcsv(shared1, "01_shared_significant_concordant_immune_genes.csv")

# -----------------------------------------------------------------------------
# 2) Effect-size verification (should retain the same genes because it is part of the primary DEG definition).
# -----------------------------------------------------------------------------
shared2 <- shared1[abs(shared1$T2_log2FC) >= LFC_CUTOFF & abs(shared1$DK_log2FC) >= LFC_CUTOFF, , drop = FALSE]
shared2$analysis_level <- rep("Primary shared concordant immune DEG; effect-size criterion verified in both diseases", nrow(shared2))
wcsv(shared2, "02_shared_immune_genes_strict_effect_size.csv")

# -----------------------------------------------------------------------------
# 3) Broad immune-dysfunction focus and narrower inflammation focus.
# -----------------------------------------------------------------------------
shared2$immune_dysfunction_category_match <- grepl(
  immune_dysfunction_gene_pattern, clean_chr(shared2$immune_cats_any), ignore.case = TRUE)
immune_dysfunction <- shared2[shared2$immune_dysfunction_category_match, , drop = FALSE]
immune_dysfunction$analysis_level <- rep(
  "Shared concordant immune gene; strict effect size; immune-dysfunction category",
  nrow(immune_dysfunction))
wcsv(immune_dysfunction, "03_shared_immune_dysfunction_focused_genes.csv")

shared2$inflammation_category_match <- grepl(
  inflammation_gene_pattern, clean_chr(shared2$immune_cats_any), ignore.case = TRUE)
inflammation <- shared2[shared2$inflammation_category_match, , drop = FALSE]
inflammation$analysis_level <- rep(
  "Shared concordant immune gene; strict effect size; inflammation-focused category",
  nrow(inflammation))
wcsv(inflammation, "04_shared_inflammation_focused_genes.csv")

# -----------------------------------------------------------------------------
# 4) Intersect these lists with the strict Stage 06 omics candidate set.
# -----------------------------------------------------------------------------
strict <- rd(INPUTS[["strict_omics_candidates"]])
require_cols(strict, c("symbol", "rank", "target_evidence_score", "immune_categories",
                       "T2DM_log2FC", "T2DM_padj", "DKD_log2FC", "DKD_padj",
                       "|log2FC| >= 0.58 in both", "Shared concordant pathway"),
             basename(INPUTS[["strict_omics_candidates"]]))
strict$symbol <- clean_chr(strict$symbol)
if (anyDuplicated(strict$symbol)) stop("Strict omics candidate table contains duplicate symbols.")
strict$rank <- suppressWarnings(as.integer(strict$rank))
strict$target_evidence_score <- suppressWarnings(as.numeric(strict$target_evidence_score))

add_gene_annotations <- function(candidate_table, gene_table, level_text) {
  z <- candidate_table[candidate_table$symbol %in% gene_table$symbol, , drop = FALSE]
  if (nrow(z)) {
    gi <- gene_table[match(z$symbol, gene_table$symbol), , drop = FALSE]
    for (cn in c("T2_log2FC", "T2_padj", "DK_log2FC", "DK_padj", "immune_cats_any",
                 "direction_detail", "weaker_adjusted_p", "minimum_absolute_log2FC")) {
      if (cn %in% names(gi)) z[[cn]] <- gi[[cn]]
    }
  }
  z <- z[order(z$rank, z$symbol), , drop = FALSE]
  z$analysis_level <- rep(level_text, nrow(z))
  z
}

strict_immune <- add_gene_annotations(
  strict, immune_dysfunction,
  "Strict omics candidate with shared significant immune-dysfunction signature")
wcsv(strict_immune, "05_strict_omics_immune_dysfunction_candidates.csv")

strict_inflam <- add_gene_annotations(
  strict, inflammation,
  "Strict omics candidate with shared significant inflammation-focused signature")
wcsv(strict_inflam, "06_strict_omics_inflammation_candidates.csv")

# -----------------------------------------------------------------------------
# 5) Check exact same-pathway gene support in both diseases.
#    Membership row must be FDR-significant and directionally supported at gene
#    level in both diseases, and integrated pathway direction must agree.
# -----------------------------------------------------------------------------
mem <- rd(INPUTS[["candidate_pathway_membership"]])
req_mem <- c("symbol", "key", "collection", "pathway", "integrated_pathway_class",
             "significant_T2DM_gene_pathway_relationship", "significant_DKD_gene_pathway_relationship")
require_cols(mem, req_mem, basename(INPUTS[["candidate_pathway_membership"]]))
mem$symbol <- clean_chr(mem$symbol)
mem$significant_T2DM_gene_pathway_relationship <- parse_bool(mem$significant_T2DM_gene_pathway_relationship)
mem$significant_DKD_gene_pathway_relationship <- parse_bool(mem$significant_DKD_gene_pathway_relationship)
if ("pathway_immune_related" %in% names(mem)) mem$pathway_immune_related <- parse_bool(mem$pathway_immune_related)
if ("T2DM_pathway_significant_any_method" %in% names(mem)) mem$T2DM_pathway_significant_any_method <- parse_bool(mem$T2DM_pathway_significant_any_method)
if ("DKD_pathway_significant_any_method" %in% names(mem)) mem$DKD_pathway_significant_any_method <- parse_bool(mem$DKD_pathway_significant_any_method)

same_shared_concordant <- mem[
  is_true(mem$significant_T2DM_gene_pathway_relationship) &
    is_true(mem$significant_DKD_gene_pathway_relationship) &
    !is.na(mem$integrated_pathway_class) &
    mem$integrated_pathway_class == "Shared, directionally concordant",
  , drop = FALSE
]
# The Stage 06 membership table derives each gene-pathway relationship from an
# FDR-significant pathway result AND direction-aware GSEA leading-edge or ORA support.
# When the explicit pathway-significance columns are present, verify both as a guard.
if ("T2DM_pathway_significant_any_method" %in% names(same_shared_concordant)) {
  same_shared_concordant <- same_shared_concordant[
    is_true(same_shared_concordant$T2DM_pathway_significant_any_method) &
      is_true(same_shared_concordant$DKD_pathway_significant_any_method), , drop = FALSE]
}
if ("pathway_immune_related" %in% names(same_shared_concordant)) {
  same_shared_concordant <- same_shared_concordant[is_true(same_shared_concordant$pathway_immune_related), , drop = FALSE]
}

# Broad immune/inflammatory concordant pathway support in both diseases.
same_shared_concordant <- same_shared_concordant[same_shared_concordant$symbol %in% strict$symbol, , drop = FALSE]
same_shared_concordant <- same_shared_concordant[!duplicated(paste(same_shared_concordant$symbol, same_shared_concordant$key, sep = "\r")), , drop = FALSE]
# Cross-check against Stage 06's dedicated exact same-pathway support table.
precomputed_support <- rd(INPUTS[["same_shared_pathway_support"]])
require_cols(precomputed_support, c("gene", "key"), basename(INPUTS[["same_shared_pathway_support"]]))
precomputed_pairs <- unique(paste(clean_chr(precomputed_support$gene), clean_chr(precomputed_support$key), sep = "\r"))
same_shared_concordant <- same_shared_concordant[
  paste(same_shared_concordant$symbol, clean_chr(same_shared_concordant$key), sep = "\r") %in% precomputed_pairs, , drop = FALSE]
same_shared_concordant$pathway_support_rule <- rep("Same pathway; primary DEG in both diseases under the combined criteria; shared directionally concordant; directional gene-level support in both diseases", nrow(same_shared_concordant))
wcsv(same_shared_concordant, "07_strict_candidates_same_concordant_immune_pathway_both_diseases.csv")

# Focused inflammatory pathway subset based on category and pathway-name keywords.
category_descriptor <- if ("pathway_immune_category" %in% names(same_shared_concordant))
  clean_chr(same_shared_concordant$pathway_immune_category) else rep("", nrow(same_shared_concordant))
category_descriptor[grepl("^Other immune/inflammatory$", category_descriptor, ignore.case = TRUE)] <- ""
path_descriptor <- paste(category_descriptor,
                         clean_chr(same_shared_concordant$collection),
                         clean_chr(same_shared_concordant$pathway), sep = " ")
same_shared_inflam <- same_shared_concordant[
  grepl(inflammation_pathway_pattern, path_descriptor, ignore.case = TRUE), , drop = FALSE]
same_shared_inflam$pathway_support_rule <- rep(
  "Focused inflammatory/innate-immune pathway; same pathway primary-DEG-supported and directionally concordant in both diseases; gene-level directional support in both",
  nrow(same_shared_inflam))
wcsv(same_shared_inflam, "08_strict_candidates_same_concordant_inflammatory_pathway_both_diseases.csv")

# -----------------------------------------------------------------------------
# 6) Per-gene pathway evidence counts and final high-convergence set.
# -----------------------------------------------------------------------------
path_counts <- function(x, prefix) {
  if (!nrow(x)) {
    out <- data.frame(symbol = character(), stringsAsFactors = FALSE)
    out[[paste0("n_", prefix, "_pathways_both_diseases")]] <- integer(0)
    out[[paste0(prefix, "_pathway_ids")]] <- character(0)
    out[[paste0(prefix, "_pathway_names")]] <- character(0)
    return(out)
  }
  symbols <- unique(x$symbol)
  rows <- lapply(symbols, function(sym) {
    z <- x[x$symbol == sym, , drop = FALSE]
    pids <- if ("pathway_id" %in% names(z)) z$pathway_id else paste(z$collection, z$pathway, sep = "::")
    data.frame(
      symbol = sym,
      n_pathways = length(unique(clean_chr(pids)[nzchar(clean_chr(pids))])),
      pathway_ids = collapse_unique(pids),
      pathway_names = collapse_unique(paste0(z$collection, "::", z$pathway)),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  names(out) <- c("symbol", paste0("n_", prefix, "_pathways_both_diseases"),
                  paste0(prefix, "_pathway_ids"), paste0(prefix, "_pathway_names"))
  out
}

broad_counts <- path_counts(same_shared_concordant, "shared_concordant_immune")
inflam_counts <- path_counts(same_shared_inflam, "shared_concordant_inflammatory")

annotate_candidates <- function(x) {
  x <- merge(x, broad_counts, by = "symbol", all.x = TRUE, sort = FALSE)
  x <- merge(x, inflam_counts, by = "symbol", all.x = TRUE, sort = FALSE)
  count_cols <- grep("^n_.*_pathways_both_diseases$", names(x), value = TRUE)
  for (cn in count_cols) x[[cn]][is.na(x[[cn]])] <- 0L
  x
}

strict_immune_annotated <- annotate_candidates(strict_immune)
strict_immune_annotated <- strict_immune_annotated[order(strict_immune_annotated$rank, strict_immune_annotated$symbol), , drop = FALSE]
wcsv(strict_immune_annotated, "09_strict_immune_dysfunction_candidates_with_pathway_summary.csv")

strict_inflam_annotated <- annotate_candidates(strict_inflam)
strict_inflam_annotated <- strict_inflam_annotated[order(strict_inflam_annotated$rank, strict_inflam_annotated$symbol), , drop = FALSE]
wcsv(strict_inflam_annotated, "10_strict_inflammation_candidates_with_pathway_summary.csv")

# Final broad immune-dysfunction candidates: strict omics + shared significant
# immune annotation + gene-level support in the same concordant immune pathway in both.
final_immune_symbols <- intersect(unique(strict_immune$symbol), unique(same_shared_concordant$symbol))
final_immune_genes <- strict_immune[strict_immune$symbol %in% final_immune_symbols, , drop = FALSE]
final_immune_genes <- annotate_candidates(final_immune_genes)
final_immune_genes <- final_immune_genes[order(final_immune_genes$rank, final_immune_genes$symbol), , drop = FALSE]
final_immune_genes$final_evidence_definition <- rep(paste(
  "primary DEG in both diseases by padj < 0.05 and |log2FC| >= 0.58; same direction;",
  "immune-dysfunction category; strict Stage 06 omics candidate;",
  "gene-level directional support in the same shared, directionally concordant FDR-significant immune pathway in both diseases."
), nrow(final_immune_genes))
wcsv(final_immune_genes, "11_FINAL_high_convergence_shared_immune_genes.csv")

# Narrower final inflammation-focused subset.
final_inflam_symbols <- intersect(unique(strict_inflam$symbol), unique(same_shared_inflam$symbol))
final_inflam_genes <- strict_inflam[strict_inflam$symbol %in% final_inflam_symbols, , drop = FALSE]
final_inflam_genes <- annotate_candidates(final_inflam_genes)
final_inflam_genes <- final_inflam_genes[order(final_inflam_genes$rank, final_inflam_genes$symbol), , drop = FALSE]
final_inflam_genes$final_evidence_definition <- rep(paste(
  "primary DEG in both diseases by padj < 0.05 and |log2FC| >= 0.58; same direction;",
  "inflammation-focused gene annotation; strict Stage 06 omics candidate;",
  "gene-level directional support in the same shared, directionally concordant FDR-significant inflammatory pathway in both diseases."
), nrow(final_inflam_genes))
wcsv(final_inflam_genes, "12_FINAL_high_convergence_inflammation_focused_genes.csv")

# -----------------------------------------------------------------------------
# 6A) Explicitly separate the three requested biological views.
#     These labels are multi-label classifications, not mutually exclusive bins.
#     Every exported candidate still passes the high-convergence shared immune
#     filter; activation is annotated using a curated activation panel/category
#     and/or a shared activation-associated pathway supported in both diseases.
# -----------------------------------------------------------------------------
activation_path_rows <- same_shared_concordant[
  grepl(activation_pathway_pattern,
        paste(clean_chr(same_shared_concordant$collection),
              clean_chr(same_shared_concordant$pathway),
              if ("pathway_immune_category" %in% names(same_shared_concordant))
                clean_chr(same_shared_concordant$pathway_immune_category) else "",
              sep = " "),
        ignore.case = TRUE), , drop = FALSE]
activation_path_symbols <- unique(clean_chr(activation_path_rows$symbol))

# Annotation-based activation support: specifically use Leukocyte_activation /
# Panel_Leukocyte_activation, not a generic immune annotation alone.
cat_text <- if ("immune_categories" %in% names(final_immune_genes))
  clean_chr(final_immune_genes$immune_categories) else rep("", nrow(final_immune_genes))
panel_text <- if ("immune_panels" %in% names(final_immune_genes))
  clean_chr(final_immune_genes$immune_panels) else rep("", nrow(final_immune_genes))
activation_annotation_match <- grepl("Leukocyte_activation", cat_text, ignore.case = TRUE) |
  grepl("Panel_Leukocyte_activation", panel_text, ignore.case = TRUE)
activation_pathway_match <- final_immune_genes$symbol %in% activation_path_symbols
activation_match <- activation_annotation_match | activation_pathway_match

final_activation_genes <- final_immune_genes[activation_match, , drop = FALSE]
ia <- match(final_activation_genes$symbol, final_immune_genes$symbol)
final_activation_genes$immune_activation_annotation_support <- activation_annotation_match[ia]
final_activation_genes$immune_activation_shared_pathway_support <- activation_pathway_match[ia]
final_activation_genes$immune_activation_support_basis <- vapply(seq_len(nrow(final_activation_genes)), function(i) {
  z <- character()
  if (isTRUE(final_activation_genes$immune_activation_annotation_support[i])) z <- c(z, "Leukocyte-activation gene annotation/panel")
  if (isTRUE(final_activation_genes$immune_activation_shared_pathway_support[i])) z <- c(z, "Same significant concordant activation-associated pathway in both diseases")
  paste(z, collapse = "; ")
}, character(1))
final_activation_genes <- final_activation_genes[order(final_activation_genes$rank, final_activation_genes$symbol), , drop = FALSE]
final_activation_genes$immune_dysregulation_candidate <- rep(TRUE, nrow(final_activation_genes))
final_activation_genes$immune_activation_candidate <- rep(TRUE, nrow(final_activation_genes))
final_activation_genes$inflammation_candidate <- final_activation_genes$symbol %in% final_inflam_genes$symbol
final_activation_genes$final_evidence_definition <- rep(paste(
  "Passed high-convergence shared immune criteria; classified as activation-associated by a curated leukocyte-activation annotation/panel",
  "and/or same significant, directionally concordant activation-associated pathway support in both diseases.",
  "This is transcriptomic association, not proof of functional immune-cell activation."
), nrow(final_activation_genes))
wcsv(final_activation_genes, "19_FINAL_immune_activation_candidates.csv")

# Explicitly named outputs for the three classes (retains all legacy outputs too).
final_dysregulation_genes <- final_immune_genes
final_dysregulation_genes$immune_dysregulation_candidate <- rep(TRUE, nrow(final_dysregulation_genes))
final_dysregulation_genes$immune_activation_candidate <- final_dysregulation_genes$symbol %in% final_activation_genes$symbol
final_dysregulation_genes$inflammation_candidate <- final_dysregulation_genes$symbol %in% final_inflam_genes$symbol
final_dysregulation_genes$classification_note <- rep(
  "Broad immune-dysregulation view; activation and inflammation flags are overlapping subclasses.",
  nrow(final_dysregulation_genes))
wcsv(final_dysregulation_genes, "18_FINAL_immune_dysregulation_candidates.csv")

final_inflammation_classified <- final_inflam_genes
final_inflammation_classified$immune_dysregulation_candidate <- final_inflammation_classified$symbol %in% final_immune_genes$symbol
final_inflammation_classified$immune_activation_candidate <- final_inflammation_classified$symbol %in% final_activation_genes$symbol
final_inflammation_classified$inflammation_candidate <- rep(TRUE, nrow(final_inflammation_classified))
wcsv(final_inflammation_classified, "20_FINAL_inflammation_candidates.csv")

# One row per high-convergence shared immune candidate with explicit class flags.
three_axis <- final_immune_genes
three_axis$immune_dysregulation_candidate <- rep(TRUE, nrow(three_axis))
three_axis$immune_activation_candidate <- three_axis$symbol %in% final_activation_genes$symbol
three_axis$inflammation_candidate <- three_axis$symbol %in% final_inflam_genes$symbol
three_axis$immune_activation_annotation_support <- three_axis$symbol %in% final_activation_genes$symbol[
  final_activation_genes$immune_activation_annotation_support %in% TRUE]
three_axis$immune_activation_shared_pathway_support <- three_axis$symbol %in% activation_path_symbols
three_axis$classification_labels <- vapply(seq_len(nrow(three_axis)), function(i) {
  z <- c("Immune dysregulation")
  if (isTRUE(three_axis$immune_activation_candidate[i])) z <- c(z, "Immune activation-associated")
  if (isTRUE(three_axis$inflammation_candidate[i])) z <- c(z, "Inflammation")
  paste(z, collapse = "; ")
}, character(1))
three_axis <- three_axis[order(three_axis$rank, three_axis$symbol), , drop = FALSE]
wcsv(three_axis, "21_FINAL_three_axis_candidate_classification.csv")

# Per gene-pathway details for the final broad, activation-associated and focused lists.
final_immune_path_rows <- same_shared_concordant[same_shared_concordant$symbol %in% final_immune_symbols, , drop = FALSE]
if (nrow(final_immune_path_rows)) {
  final_immune_path_rows <- final_immune_path_rows[order(match(final_immune_path_rows$symbol, final_immune_genes$symbol),
    final_immune_path_rows$collection, final_immune_path_rows$pathway), , drop = FALSE]
}
wcsv(final_immune_path_rows, "13_FINAL_shared_immune_gene_pathway_evidence.csv")
final_inflam_path_rows <- same_shared_inflam[same_shared_inflam$symbol %in% final_inflam_symbols, , drop = FALSE]
if (nrow(final_inflam_path_rows)) {
  final_inflam_path_rows <- final_inflam_path_rows[order(match(final_inflam_path_rows$symbol, final_inflam_genes$symbol),
    final_inflam_path_rows$collection, final_inflam_path_rows$pathway), , drop = FALSE]
}
wcsv(final_inflam_path_rows, "14_FINAL_inflammation_gene_pathway_evidence.csv")

final_activation_path_rows <- activation_path_rows[
  activation_path_rows$symbol %in% final_activation_genes$symbol, , drop = FALSE]
if (nrow(final_activation_path_rows)) {
  final_activation_path_rows <- final_activation_path_rows[order(
    match(final_activation_path_rows$symbol, final_activation_genes$symbol),
    final_activation_path_rows$collection, final_activation_path_rows$pathway), , drop = FALSE]
}
wcsv(final_activation_path_rows, "22_FINAL_immune_activation_gene_pathway_evidence.csv")

# Gene-wise pathway summary: each significant pathway and final candidate genes supported in it.
if (nrow(final_immune_path_rows)) {
  pw_groups <- unique(paste(final_immune_path_rows$collection, final_immune_path_rows$pathway, sep = "\r"))
  pathway_summary <- do.call(rbind, lapply(pw_groups, function(k) {
    z <- final_immune_path_rows[paste(final_immune_path_rows$collection, final_immune_path_rows$pathway, sep = "\r") == k, , drop = FALSE]
    data.frame(
      collection = z$collection[1L], pathway = z$pathway[1L],
      integrated_pathway_class = z$integrated_pathway_class[1L],
      n_final_genes = length(unique(z$symbol)),
      final_gene_symbols = collapse_unique(z$symbol, sep = "; "),
      stringsAsFactors = FALSE
    )
  }))
  pathway_summary <- pathway_summary[order(-pathway_summary$n_final_genes, pathway_summary$collection, pathway_summary$pathway), , drop = FALSE]
} else {
  pathway_summary <- data.frame(collection = character(), pathway = character(),
    integrated_pathway_class = character(), n_final_genes = integer(), final_gene_symbols = character(),
    stringsAsFactors = FALSE)
}
wcsv(pathway_summary, "15_FINAL_pathway_summary.csv")

# -----------------------------------------------------------------------------
# 8) Extraction summary and report.
# -----------------------------------------------------------------------------
summary <- data.frame(
  stage = c(
    "Shared concordant primary DEGs in both diseases (combined criteria)",
    "Shared immune genes with |log2FC| >= cutoff in both",
    "Shared strict-effect genes annotated for immune dysfunction",
    "Shared strict-effect genes annotated for focused inflammation",
    "Strict omics candidates with immune-dysfunction signature",
    "Strict omics candidates with inflammation-focused signature",
    "Strict candidates with same shared concordant immune pathway support in both",
    "Strict candidates with same shared concordant inflammation-focused pathway support in both",
    "FINAL: strict omics + shared immune signature + same pathway support in both",
    "FINAL: strict omics + shared inflammation signature + same inflammatory pathway support in both",
    "FINAL: high-convergence immune activation-associated candidates",
    "Of activation-associated candidates with same significant concordant activation pathway in both diseases"
  ),
  n_genes = c(
    nrow(shared1), nrow(shared2), nrow(immune_dysfunction), nrow(inflammation),
    nrow(strict_immune), nrow(strict_inflam),
    length(unique(same_shared_concordant$symbol)), length(unique(same_shared_inflam$symbol)),
    nrow(final_immune_genes), nrow(final_inflam_genes),
    nrow(final_activation_genes), length(unique(final_activation_path_rows$symbol))
  ),
  stringsAsFactors = FALSE
)
wcsv(summary, "17_final_extraction_summary.csv")

report <- c(
  "FINAL THREE-AXIS IMMUNE DYSREGULATION / ACTIVATION / INFLAMMATION EXTRACTION — T2DM and DKD",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Stage 06 root: ", normalizePath(STAGE06_ROOT, winslash = "/", mustWork = TRUE)),
  paste0("FDR cutoff: ", FDR_CUTOFF),
  paste0("Minimum |log2FC| in both diseases: ", LFC_CUTOFF),
  "",
  paste0("Shared concordant immune genes significant in both diseases: ", nrow(shared1)),
  paste0("Of those, |log2FC| >= ", LFC_CUTOFF, " in both: ", nrow(shared2)),
  paste0("Immune-dysfunction category subset: ", nrow(immune_dysfunction)),
  paste0("Inflammation-focused category subset: ", nrow(inflammation)),
  paste0("Strict omics candidates in immune-dysfunction subset: ", nrow(strict_immune)),
  paste0("Strict omics candidates in inflammation-focused subset: ", nrow(strict_inflam)),
  paste0("Strict candidates with same shared concordant immune-pathway support in both diseases: ", length(unique(same_shared_concordant$symbol))),
  paste0("Strict candidates with same shared concordant inflammatory-pathway support in both diseases: ", length(unique(same_shared_inflam$symbol))),
  paste0("FINAL high-convergence shared immune-dysregulation candidates: ", nrow(final_immune_genes)),
  paste0("FINAL high-convergence inflammation-focused candidates: ", nrow(final_inflam_genes)),
  paste0("FINAL high-convergence immune activation-associated candidates: ", nrow(final_activation_genes)),
  paste0("Activation-associated candidates with same significant concordant activation pathway in both diseases: ", length(unique(final_activation_path_rows$symbol))),
  "",
  "Broad final definition:",
  "  Primary DEG in both diseases by adjusted p-value and effect-size criteria; same direction;",
  "  immune-dysfunction category; strict Stage 06 omics eligibility; and gene-level",
  "  directional support in the SAME shared pathway-significant directionally concordant",
  "  immune pathway in both diseases.",
  "",
  "Focused inflammation definition adds a focused inflammatory gene category and a pathway",
  "name/category matching the predefined inflammation-focused search terms.",
  "Immune activation is classified separately using the curated Leukocyte_activation category/panel",
  "and/or same significant concordant activation-associated pathway support in both diseases.",
  "The three class labels overlap by design; they are not mutually exclusive biological mechanisms.",
  "",
  "Interpretation: These are candidates associated with shared immune/inflammatory signatures.",
  "The observational computational workflow does not establish that a gene causes immune",
  "dysfunction or is a validated therapeutic target.",
  "",
  "Key output files:",
  "01_shared_significant_concordant_immune_genes.csv",
  "02_shared_immune_genes_strict_effect_size.csv",
  "03_shared_immune_dysfunction_focused_genes.csv",
  "04_shared_inflammation_focused_genes.csv",
  "05_strict_omics_immune_dysfunction_candidates.csv",
  "06_strict_omics_inflammation_candidates.csv",
  "07_strict_candidates_same_concordant_immune_pathway_both_diseases.csv",
  "08_strict_candidates_same_concordant_inflammatory_pathway_both_diseases.csv",
  "09_strict_immune_dysfunction_candidates_with_pathway_summary.csv",
  "10_strict_inflammation_candidates_with_pathway_summary.csv",
  "11_FINAL_high_convergence_shared_immune_genes.csv",
  "12_FINAL_high_convergence_inflammation_focused_genes.csv",
  "18_FINAL_immune_dysregulation_candidates.csv",
  "19_FINAL_immune_activation_candidates.csv",
  "20_FINAL_inflammation_candidates.csv",
  "21_FINAL_three_axis_candidate_classification.csv",
  "13_FINAL_shared_immune_gene_pathway_evidence.csv",
  "14_FINAL_inflammation_gene_pathway_evidence.csv",
  "15_FINAL_pathway_summary.csv",
  "22_FINAL_immune_activation_gene_pathway_evidence.csv",
  "17_final_extraction_summary.csv",
  "FINAL_RESULTS_REPORT.txt",
  "final_extraction_log.txt"
)
writeLines(report, file.path(OUT_DIR, "FINAL_RESULTS_REPORT.txt"), useBytes = TRUE)
writeLines(log_lines, file.path(OUT_DIR, "final_extraction_log.txt"), useBytes = TRUE)

logmsg("Shared concordant immune genes: ", nrow(shared1))
logmsg("Strict effect-size immune genes: ", nrow(shared2))
logmsg("Immune-dysfunction focused shared genes: ", nrow(immune_dysfunction))
logmsg("Inflammation-focused shared genes: ", nrow(inflammation))
logmsg("Strict omics immune-dysfunction candidates: ", nrow(strict_immune))
logmsg("Strict omics inflammation candidates: ", nrow(strict_inflam))
logmsg("Final high-convergence shared immune-dysregulation genes: ", nrow(final_immune_genes))
logmsg("Final high-convergence immune activation-associated genes: ", nrow(final_activation_genes))
logmsg("Activation-associated genes with activation-pathway support in both diseases: ", length(unique(final_activation_path_rows$symbol)))
logmsg("Final high-convergence inflammation-focused genes: ", nrow(final_inflam_genes))
logmsg("Three-axis classification table rows: ", nrow(three_axis), "; class flags are allowed to overlap.")
logmsg("Done. Results saved to: ", normalizePath(OUT_DIR, winslash = "/", mustWork = TRUE))
writeLines(log_lines, file.path(OUT_DIR, "final_extraction_log.txt"), useBytes = TRUE)
cat("\n", paste(report[1:15], collapse = "\n"), "\n", sep = "")
