#!/usr/bin/env Rscript
# =============================================================================
# 06_Cross_disease_integration_and_candidate_prioritization_AdvancedControl.R
# T2DM-DKD workflow | Stage 8 (cross-disease immune/inflammatory integration)
#                   + Stage 9 (final candidate prioritization and network analysis)
#
# Reads ONLY the outputs of the finished disease-specific scripts (03, 04, 05) of each arm:
#   <ROOT>/11_signature/tables/<D>_gene_evidence_matrix_all_genes.csv
#   <ROOT>/11_signature/tables/<D>_pathway_evidence_all_significant.csv
#   <ROOT>/07_GSEA/tables/.../GSEA_all_results.csv and <ROOT>/08_ORA/tables/.../*_all_tested.csv for direction-aware constituent genes
#   <ROOT>/06_ssGSEA | 07_GSEA | 12_GSVA (optional) full comparison tables
#   <ROOT>/10_WGCNA/tables/<D>_WGCNA_module_immune_category_enrichment.csv (optional)
#   <ROOT>/05_genesets/*.gmt (pathway names/member-gene definitions compared canonically)
#   (D = T2DM with ROOT = T2DM_DEG_Results; D = DKD, primary contrast Advanced DKD vs control, ROOT = DKD_AdvancedControl_Results_Run01)
# The two expression matrices are never merged: only gene-, pathway- and module-level results are compared.
#
# Stage 8
#   A. Gene level      : shared-concordant / shared-discordant / direction-unclear / partially supported /
#                        significant in one disease with non-shared direction, among genes testable in both datasets;
#                        hypergeometric overlap tests against the common tested-gene universe
#                        (all genes, immune-related genes, each immune category), BH-adjusted; rank/sign concordance statistics.
#   B. Pathway level   : same MSigDB definitions (checked); shared direction-aware classes and
#                        significant-only-in-one-dataset labels from ssGSEA, GSVA, GSEA and ORA evidence;
#                        these labels mean statistical support differs, not true biological specificity.
#   C. Module level    : genes in FDR-associated, immune-enriched, not-unstable WGCNA modules in both / one / neither network;
#                        gene- and module-pair overlap tests against the genes present in both networks, BH-adjusted.
# Stage 9
#   OMICS-ONLY prioritization: all eligibility/ranking decisions use statistical and network evidence only.
#   Candidate pathway export includes only statistically significant gene-pathway relationships.
#   Optional STRING PPI analysis of strict omics candidates (supporting information only).
#
# Usage : Run from RStudio (Source) or via Rscript. The defaults below match the user's
#          current Windows folder structure. Optional Rscript arguments override them:
#          Rscript "<this script>" "<T2DM_ROOT>" "<DKD_ROOT>" "<OUT_ROOT>"
# Default roots:
#   D:/Objectives PHD T2D and DKD/T2D/T2DM_DEG_Results
#   D:/Objectives PHD T2D and DKD/DKD/DKD_AdvancedControl_Results_Run01
# Default output (must be a fresh/empty target):
#   D:/Objectives PHD T2D and DKD/Integration_Stage06_AdvancedControl_Run01
# Output: OUT_ROOT/13_cross_disease/{tables,figures}, OUT_ROOT/14_candidates/{tables,figures}, OUT_ROOT/logs
# =============================================================================

# ---- 0. Packages and arguments ---------------------------------------------
.args <- commandArgs(trailingOnly = TRUE)
DEFAULT_BASE <- "D:/Objectives PHD T2D and DKD"
ROOT_T2 <- if (length(.args) >= 1 && nzchar(.args[1])) .args[1] else
  file.path(DEFAULT_BASE, "T2D", "T2DM_DEG_Results")
ROOT_DK <- if (length(.args) >= 2 && nzchar(.args[2])) .args[2] else
  file.path(DEFAULT_BASE, "DKD", "DKD_AdvancedControl_Results_Run01")
OUT_ROOT <- if (length(.args) >= 3 && nzchar(.args[3])) .args[3] else
  file.path(DEFAULT_BASE, "Integration_Stage06_AdvancedControl_Run01")
req <- c("ggplot2", "patchwork", "scales")
miss <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Missing packages: ", paste(miss, collapse = ", "), "\nInstall with: install.packages(c(", paste(sprintf('"%s"', miss), collapse = ", "), "))")
has_ragg   <- requireNamespace("ragg", quietly = TRUE)
has_repel  <- requireNamespace("ggrepel", quietly = TRUE)
has_igraph <- requireNamespace("igraph", quietly = TRUE)
if (.Platform$OS.type == "unix")
  for (lc in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", lc)))) break
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

# ---- 1. Configuration --------------------------------------------------------
PRIMARY_TAG      <- "advanced_vs_control"  # primary DKD contrast used in the DKD output folders
PADJ_CUT         <- 0.05                   # BH criterion for every test
LFC_STRICT       <- 0.58                   # primary DEG flag (both adjusted p-value and effect-size criteria are mandatory)
MODULE_KME_MIN   <- 0.50                   # minimum kME for gene-level module support (same value as Tier 2 in script 05)
PARTIAL_NOMINAL_P <- 0.05                  # pathways: nominal p in the second disease, used only as supporting evidence for "Partially shared"
STRICT_GMT_MATCH <- TRUE                   # TRUE: stop if canonical pathway names/member genes differ
TOP_N_CANDIDATES <- 50                     # size of the final candidate table
N_LABEL          <- 20                     # labelled genes/pathways in scatter plots
N_PATHWAYS_FIG   <- 30                     # shared pathways shown in the pathway matrices
N_HEAT_GENES     <- 40                     # candidates shown in evidence figures
PPI_MODE         <- "auto"                 # "auto": STRING_FILE if present, else STRINGdb (needs internet), else skipped | "file" | "stringdb" | "none"
if (!PPI_MODE %in% c("auto", "file", "stringdb", "none")) stop("Invalid PPI_MODE: ", PPI_MODE)
STRING_FILE      <- NULL                   # path to a STRING network export (TSV) of the candidate genes; NULL = not supplied
STRING_SCORE     <- 700                    # minimum combined score (0-1000)
STRING_VERSION   <- "12.0"
N_PPI_GENES      <- 60                     # top candidates sent to the PPI analysis
if (!is.null(STRING_FILE) && !file.exists(STRING_FILE)) stop("STRING_FILE was specified but not found: ", STRING_FILE)
if (PPI_MODE == "file" && is.null(STRING_FILE)) stop("PPI_MODE='file' requires STRING_FILE to point to an existing STRING edge export.")
if (PPI_MODE %in% c("file", "stringdb") && !has_igraph) stop("PPI_MODE='", PPI_MODE, "' requires the igraph package. Install it or use PPI_MODE='none'/'auto'.")
if (PPI_MODE == "stringdb" && !requireNamespace("STRINGdb", quietly = TRUE)) stop("PPI_MODE='stringdb' requires the STRINGdb package. Install it or use PPI_MODE='none'/'auto'.")
FIG_DPI     <- 600
FIG_FORMATS <- c("png", "pdf")
if (!length(FIG_FORMATS) || anyDuplicated(FIG_FORMATS) || any(!FIG_FORMATS %in% c("png", "pdf", "tif", "tiff"))) stop("FIG_FORMATS must contain unique values from png, pdf, tif, tiff.")
GMT_NAMES   <- c("Hallmark.gmt", "Reactome.gmt", "KEGG.gmt", "GO_BP.gmt", "Immune_panel.gmt")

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

# ---- 2. Folders, logging and plotting helpers --------------------------------
for (r in c(ROOT_T2, ROOT_DK)) if (!dir.exists(r)) stop("Input folder '", r, "' not found. Pass the output folders of the T2DM and DKD scripts.")
if (identical(normalizePath(ROOT_T2, winslash = "/", mustWork = TRUE), normalizePath(ROOT_DK, winslash = "/", mustWork = TRUE)))
  stop("ROOT_T2 and ROOT_DK resolve to the same folder. Cross-disease integration requires the separate T2DM and DKD result roots.")
# Use a fresh Stage 06 target for each integration run. Several outputs are conditional
# (e.g. PPI/network plots or shared-pathway tables); reusing a populated target could
# leave stale files that look current even if the new run did not recreate them.
stage_dirs <- file.path(OUT_ROOT, c("13_cross_disease", "14_candidates"))
populated <- vapply(stage_dirs, function(d) dir.exists(d) && length(list.files(d, recursive = TRUE, all.files = FALSE, no.. = TRUE)) > 0L, logical(1))
if (any(populated)) stop("Stage 06 output folders already contain files: ", paste(stage_dirs[populated], collapse = ", "),
                        ". Use a new empty OUT_ROOT for this run to prevent stale conditional outputs.")
D <- list(t8 = file.path(OUT_ROOT, "13_cross_disease", "tables"), f8 = file.path(OUT_ROOT, "13_cross_disease", "figures"),
          t9 = file.path(OUT_ROOT, "14_candidates", "tables"),   f9 = file.path(OUT_ROOT, "14_candidates", "figures"),
          logs = file.path(OUT_ROOT, "logs"))
invisible(lapply(D, dir.create, recursive = TRUE, showWarnings = FALSE))
LOG_FILE <- file.path(D$logs, "integration_run_log.txt"); if (file.exists(LOG_FILE)) invisible(file.remove(LOG_FILE))
logmsg <- function(...) {
  m <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...))
  cat(m, "\n", sep = ""); cat(m, "\n", sep = "", file = LOG_FILE, append = TRUE)
}
rd   <- function(f) read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
wcsv <- function(x, dir, name) { utils::write.csv(x, file.path(dir, name), row.names = FALSE, na = "NA"); invisible(file.path(dir, name)) }
lgl  <- function(x) if (is.logical(x)) x else as.logical(toupper(as.character(x)))
# Tri-state parser used for sensitivity evidence: TRUE, FALSE and unavailable (NA) must stay distinct.
lgl3 <- function(x) {
  if (is.logical(x)) return(x)
  z <- toupper(trimws(as.character(x))); out <- rep(NA, length(z))
  out[z %in% c("TRUE", "T", "YES", "Y", "1")] <- TRUE
  out[z %in% c("FALSE", "F", "NO", "N", "0")] <- FALSE
  out
}
colget <- function(x, nm, default = NA) if (nm %in% names(x)) x[[nm]] else rep(default, nrow(x))
T_   <- function(x) x %in% TRUE

use_cairo <- isTRUE(unname(capabilities("cairo")))
pdf_dev <- if (use_cairo) grDevices::cairo_pdf else grDevices::pdf
save_gg <- function(p, name, dir, w, h) {
  for (fmt in FIG_FORMATS) {
    f <- file.path(dir, paste0(name, ".", fmt))
    if (fmt == "pdf") {
      ggplot2::ggsave(f, p, device = pdf_dev, width = w, height = h, units = "in")
    } else if (fmt == "png") {
      raster_dev <- if (has_ragg) ragg::agg_png else "png"
      ggplot2::ggsave(f, p, device = raster_dev, width = w, height = h, units = "in", dpi = FIG_DPI)
    } else if (fmt %in% c("tif", "tiff")) {
      raster_dev <- if (has_ragg) ragg::agg_tiff else "tiff"
      ggplot2::ggsave(f, p, device = raster_dev, width = w, height = h, units = "in", dpi = FIG_DPI, compression = "lzw")
    } else stop("Unsupported FIG_FORMATS value: ", fmt, ". Use png, pdf, tif or tiff.")
  }
}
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
txt_label <- function(data, mapping, size = 2.8, ...) {
  if (has_repel) ggrepel::geom_text_repel(data = data, mapping = mapping, size = size, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25, colour = "black", ...)
  else geom_text(data = data, mapping = mapping, size = size - 0.2, check_overlap = TRUE, vjust = -0.6, colour = "black", ...)
}
pw_label <- function(x) { l <- gsub("_", " ", sub("^(HALLMARK|REACTOME|KEGG|GOBP|GO)_", "", x))
  ifelse(grepl("^HALLMARK_", x), l, paste0(toupper(substr(l, 1, 1)), tolower(substring(l, 2)))) }

CLASS_COL <- c(`Shared, concordant` = "#CC79A7", `Shared, discordant` = "#F0E442", `Partially supported` = "#E69F00",
               `T2DM-only significant (direction not shared)` = "#56B4E9", `DKD-only significant (direction not shared)` = "#009E73", `Not significant in either` = "grey85", `Not testable in both` = "grey95",
               `Shared, directionally concordant` = "#CC79A7", `Shared, directionally different` = "#F0E442",
               `Shared, direction unclear` = "#999999", `Partially shared` = "#E69F00",
               `Significant only in T2DM` = "#56B4E9", `Significant only in DKD` = "#009E73")
CAND_COL  <- c(`Shared core` = "#882255", `Shared concordant` = "#CC79A7", `Shared module-supported` = "#44AA99", `Partially supported` = "#E69F00",
               `Shared discordant` = "#F0E442", `T2DM-only significant (Tier 2)` = "#56B4E9", `DKD-only significant (Tier 2)` = "#009E73", `Network-supported only (Tier 3)` = "#999999")
DOM_COL   <- c(Transcriptomic = "#D55E00", `Pathway and network` = "#009E73")
DIR_COL   <- c(`Higher / up` = "#D55E00", `Lower / down` = "#0072B2", `Significant, no direction` = "grey40", `Not significant` = "grey92", `Not tested` = "grey98")
SUP_COL   <- c(`Both diseases` = "#6A3D9A", `T2DM only` = "#56B4E9", `DKD only` = "#009E73")
logmsg("Integration started; T2DM root = ", normalizePath(ROOT_T2), "; DKD root = ", normalizePath(ROOT_DK))

# ---- 3. Inputs ----------------------------------------------------------------
tab_dir <- function(root, step, tag) if (is.null(tag)) file.path(root, step, "tables") else file.path(root, step, "tables", tag)
mk_paths <- function(root, pre, tag, fpre) list(
  ev   = file.path(root, "11_signature", "tables", paste0(pre, "_gene_evidence_matrix_all_genes.csv")),
  pe   = file.path(root, "11_signature", "tables", paste0(pre, "_pathway_evidence_all_significant.csv")),
  ss   = file.path(tab_dir(root, "06_ssGSEA", tag), paste0(fpre, "ssGSEA_comparison.csv")),
  gsea = file.path(tab_dir(root, "07_GSEA", tag),   paste0(fpre, "GSEA_all_results.csv")),
  gv   = file.path(tab_dir(root, "12_GSVA", tag),   paste0(fpre, "GSVA_comparison.csv")),
  ora  = file.path(tab_dir(root, "08_ORA", tag), paste0(fpre, "ORA_", sub("\\.gmt$", "", GMT_NAMES), "_all_tested.csv")),
  wcat = file.path(root, "10_WGCNA", "tables", paste0(pre, "_WGCNA_module_immune_category_enrichment.csv")),
  gmt  = file.path(root, "05_genesets"))
PT <- mk_paths(ROOT_T2, "T2DM", NULL, "T2DM_")
PD <- mk_paths(ROOT_DK, "DKD", PRIMARY_TAG, paste0("DKD_", PRIMARY_TAG, "_"))
must <- c(PT$ev, PT$pe, PT$ss, PT$gsea, PT$ora, PD$ev, PD$pe, PD$ss, PD$gsea, PD$ora)
if (any(!file.exists(must))) stop("Missing inputs (run scripts 03, 04 and 05 of both arms first):\n  ", paste(must[!file.exists(must)], collapse = "\n  "))

gm_t <- file.path(PT$gmt, GMT_NAMES); gm_d <- file.path(PD$gmt, GMT_NAMES)
gmt_paths <- c(gm_t, gm_d)
if (!all(file.exists(gmt_paths))) {
  missing_gmt <- gmt_paths[!file.exists(gmt_paths)]
  msg <- paste0("Required gene-set files are missing; pathway-definition identity cannot be verified: ", paste(missing_gmt, collapse = ", "))
  if (STRICT_GMT_MATCH) stop(msg) else logmsg("WARNING: ", msg)
} else {
  # A GMT line is: pathway_name<TAB>description<TAB>gene1<TAB>gene2...
  # Stage 03 writes descriptions "T2DM_pathway_script" and "DKD_pathway_script".
  # Therefore byte-level MD5 equality is too strict. Here we compare the actual pathway
  # definitions after ignoring the description column and sorting unique member genes.
  read_gmt_canonical <- function(f) {
    lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
    lines <- lines[nzchar(trimws(lines))]
    if (!length(lines)) stop("GMT file is empty: ", f)
    fields <- strsplit(lines, "\t", fixed = TRUE)
    malformed <- which(lengths(fields) < 3L)
    if (length(malformed)) {
      stop("Malformed GMT file '", f, "': line(s) ", paste(malformed, collapse = ", "),
           " have fewer than 3 tab-separated fields.")
    }
    pathway_names <- vapply(fields, function(z) trimws(z[[1L]]), character(1))
    if (anyNA(pathway_names) || any(!nzchar(pathway_names))) stop("Blank pathway name in GMT file: ", f)
    if (anyDuplicated(pathway_names)) stop("Duplicate pathway names in GMT file: ", f)
    sets <- lapply(fields, function(z) {
      genes <- trimws(z[-c(1L, 2L)])
      genes <- genes[!is.na(genes) & nzchar(genes)]
      sort(unique(genes), method = "radix")
    })
    names(sets) <- pathway_names
    sets[order(names(sets), method = "radix")]
  }
  compare_gmt_pair <- function(file_t2, file_dkd) {
    a <- read_gmt_canonical(file_t2)
    b <- read_gmt_canonical(file_dkd)
    names_a <- names(a); names_b <- names(b)
    missing_t2 <- setdiff(names_b, names_a)
    missing_dkd <- setdiff(names_a, names_b)
    common <- intersect(names_a, names_b)
    membership_diff <- common[!vapply(common, function(nm) identical(a[[nm]], b[[nm]]), logical(1))]
    list(ok = !length(missing_t2) && !length(missing_dkd) && !length(membership_diff),
         n_t2 = length(a), n_dkd = length(b), missing_t2 = missing_t2,
         missing_dkd = missing_dkd, membership_diff = membership_diff)
  }
  gmt_comp <- lapply(seq_along(GMT_NAMES), function(i) compare_gmt_pair(gm_t[i], gm_d[i]))
  names(gmt_comp) <- GMT_NAMES
  gmt_ok <- vapply(gmt_comp, `[[`, logical(1), "ok")
  for (nm in GMT_NAMES) {
    z <- gmt_comp[[nm]]
    logmsg(sprintf("GMT membership check %-16s: T2DM pathways=%d; DKD pathways=%d; %s",
                   nm, z$n_t2, z$n_dkd, if (z$ok) "PASS" else "DIFFERENT"))
    if (!z$ok) {
      if (length(z$missing_t2)) logmsg("  Pathways missing from T2DM GMT (first 20): ", paste(head(z$missing_t2, 20), collapse = "; "))
      if (length(z$missing_dkd)) logmsg("  Pathways missing from DKD GMT (first 20): ", paste(head(z$missing_dkd, 20), collapse = "; "))
      if (length(z$membership_diff)) logmsg("  Pathways with different member genes (first 20): ", paste(head(z$membership_diff, 20), collapse = "; "))
    }
  }
  if (!all(gmt_ok)) {
    bad_names <- GMT_NAMES[!gmt_ok]
    msg <- paste0("Canonical gene-set definitions differ between T2DM and DKD for: ", paste(bad_names, collapse = ", "),
      ". Comparison ignores description fields and ordering, so these are actual pathway-name/member-gene differences. ",
      "Use the same source GMT files for both Stage 03 runs and regenerate the affected pathway outputs and Stage 05 evidence before rerunning Stage 06.")
    if (STRICT_GMT_MATCH) stop(msg) else logmsg("WARNING: ", msg)
  } else {
    # Report raw byte hashes for provenance, while using canonical membership for the strict decision.
    raw_t <- unname(tools::md5sum(gm_t)); raw_d <- unname(tools::md5sum(gm_d))
    for (i in seq_along(GMT_NAMES)) {
      logmsg(sprintf("  Raw MD5 differs for %s: %s (expected when disease-specific descriptions differ)",
                     GMT_NAMES[i], if (raw_t[i] != raw_d[i]) "yes" else "no"))
    }
    logmsg("Check passed: pathway names and member-gene definitions are identical across all required GMT collections; description fields and row/member ordering were ignored.")
  }
}

std_ev <- function(x, dname) {
  cor_col <- switch(dname,
    T2DM = "WGCNA_module_cor_T2D",
    DKD  = "WGCNA_module_cor_advanced",
    stop("Unknown disease label in std_ev(): ", dname))
  # Retain each disease's available sensitivity-concordance field for diagnostics.
  # T2DM has an existing S1+S2 flag; DKD has S1 suffix-adjusted sensitivity only because
  # the primary DKD model is now already the advanced-DKD/control-only analysis. The
  # definitions differ and the DKD suffix is unexplained, so the field is not used to
  # filter candidates or alter their ranking.
  sensitivity_col <- if (dname == "DKD" && "S1_sensitivity_concordant" %in% names(x)) {
    "S1_sensitivity_concordant"
  } else if ("S1_S2_sensitivity_concordant" %in% names(x)) {
    "S1_S2_sensitivity_concordant"
  } else if ("S1_sensitivity_concordant" %in% names(x)) {
    "S1_sensitivity_concordant"
  } else {
    stop(dname, " evidence matrix lacks a recognized sensitivity-concordance flag. Run the updated Stage 05 signature-consolidation script first.")
  }
  x$S1_S2_sensitivity_concordant <- x[[sensitivity_col]]
  logmsg(dname, " sensitivity indicator source: ", sensitivity_col)
  need <- c("symbol", "log2FC", "Wald_stat", "pvalue", "padj", "DEG_primary", "DEG_primary_strict",
            "immune_related_gene", "immune_categories", "in_immune_panel", "immune_panels",
            "tier", "WGCNA_module", cor_col, "WGCNA_module_padj", "WGCNA_module_immune_enriched",
            "WGCNA_module_supported", "WGCNA_module_stability", "WGCNA_module_best_immune_set",
            "WGCNA_hub_candidate", "kME", "n_pathway_methods", "S1_S2_sensitivity_concordant")
  missing_cols <- setdiff(need, names(x))
  if (length(missing_cols)) stop(dname, " evidence matrix lacks required columns: ", paste(missing_cols, collapse = ", "))
  x$symbol <- trimws(as.character(x$symbol))
  for (cn in c("log2FC", "Wald_stat", "pvalue", "padj", "kME", "WGCNA_module_padj", cor_col)) {
    before <- x[[cn]]
    after <- suppressWarnings(as.numeric(before))
    if (any(!is.na(before) & is.na(after))) stop(dname, " evidence matrix column '", cn, "' contains non-numeric values.")
    x[[cn]] <- after
  }
  for (cn in c("log2FC", "Wald_stat", "kME", "WGCNA_module_padj", cor_col)) {
    v <- x[[cn]]
    if (any(is.nan(v)) || any(!is.na(v) & !is.finite(v))) stop(dname, " evidence matrix column '", cn, "' contains non-finite values other than NA.")
  }
  if (any(is.nan(x$pvalue)) || any(!is.na(x$pvalue) & (!is.finite(x$pvalue) | x$pvalue < 0 | x$pvalue > 1)))
    stop(dname, " evidence matrix has raw p-values outside [0,1] or non-finite values other than NA.")
  if (any(is.nan(x$padj)) || any(!is.na(x$padj) & (!is.finite(x$padj) | x$padj < 0 | x$padj > 1)))
    stop(dname, " evidence matrix has adjusted p-values outside [0,1] or non-finite values other than NA.")
  if (any(!is.na(x$kME) & abs(x$kME) > 1) || any(!is.na(x[[cor_col]]) & abs(x[[cor_col]]) > 1))
    stop(dname, " evidence matrix has kME/module correlations outside [-1,1].")
  if (any(!is.na(x$WGCNA_module_padj) & (x$WGCNA_module_padj < 0 | x$WGCNA_module_padj > 1)))
    stop(dname, " evidence matrix has WGCNA module adjusted p-values outside [0,1].")
  deg_flag <- lgl3(x$DEG_primary)
  strict_flag <- lgl3(x$DEG_primary_strict)
  if (anyNA(deg_flag) || anyNA(strict_flag))
    stop(dname, " evidence matrix has missing/unrecognized primary DEG flags.")
  expected_deg <- is.finite(x$padj) & x$padj < PADJ_CUT & is.finite(x$log2FC) & abs(x$log2FC) >= LFC_STRICT
  valid_raw_stat <- is.finite(x$pvalue) & is.finite(x$Wald_stat) & is.finite(x$log2FC)
  if (any(deg_flag & !valid_raw_stat)) stop(dname, " evidence matrix marks a primary DEG despite a missing/non-finite raw p-value, Wald statistic or log2FC.")
  if (any(deg_flag != expected_deg))
    stop(dname, " primary DEG flags disagree with the combined padj/fold-change rule at ", PADJ_CUT, ". Rebuild the Stage 05 evidence matrix from the current primary DEG output.")
  if (any(strict_flag != expected_deg))
    stop(dname, " DEG_primary_strict flags disagree with the combined primary DEG definition. Rebuild the Stage 05 evidence matrix from the current primary DEG output.")
  is_placeholder <- !is.na(x$symbol) & grepl("^GeneID:[0-9]+$", x$symbol, ignore.case = TRUE)
  valid_symbol <- !is.na(x$symbol) & nzchar(x$symbol) & !is_placeholder
  dup_symbols <- unique(x$symbol[valid_symbol][duplicated(x$symbol[valid_symbol])])
  if (length(dup_symbols)) {
    stop(dname, " evidence matrix contains duplicate gene symbols after trimming: ",
         paste(head(dup_symbols, 10), collapse = ", "),
         ". Resolve duplicates upstream rather than silently retaining an arbitrary row.")
  }
  logmsg(dname, " evidence matrix: excluded ", sum(!valid_symbol),
         " blank/unmapped placeholder symbol rows; retained ", sum(valid_symbol), " unique symbols.")
  x <- x[valid_symbol, , drop = FALSE]
  cats <- as.character(x$immune_categories); cats[is.na(cats)] <- ""
  sens_raw <- lgl3(x$S1_S2_sensitivity_concordant)
  # Keep all flags aligned with the retained, symbol-mapped rows.
  deg_flag <- deg_flag[valid_symbol]
  strict_flag <- strict_flag[valid_symbol]
  tier1_definition <- deg_flag & T_(lgl(x$immune_related_gene))
  # NA means the cross-model sensitivity criterion is not applicable because this
  # gene is not a Tier-1-definition gene in this dataset; FALSE means evaluated but
  # not concordant, and NA from sens_raw means the sensitivity result was unavailable.
  sens_core <- ifelse(tier1_definition, sens_raw, NA)
  data.frame(symbol = x$symbol, GeneID = as.character(colget(x, "GeneID")), gene_name = as.character(colget(x, "gene_name")),
    log2FC = x$log2FC, wald = x$Wald_stat, pvalue = x$pvalue, padj = x$padj,
    tested = !is.na(x$pvalue) & is.finite(x$pvalue) & is.finite(x$Wald_stat) & is.finite(x$log2FC),
    deg = deg_flag, deg_strict = strict_flag,
    immune = T_(lgl(x$immune_related_gene)), immune_cats = cats, in_panel = T_(lgl(x$in_immune_panel)),
    panels = as.character(x$immune_panels), tier = x$tier,
    n_pw = as.integer(x$n_pathway_methods), pw_methods = as.character(colget(x, "pathway_support_methods", "")),
    module = as.character(x$WGCNA_module), module_padj = x$WGCNA_module_padj,
    module_cor = x[[cor_col]], module_immune = T_(lgl(x$WGCNA_module_immune_enriched)),
    module_supported = T_(lgl(x$WGCNA_module_supported)), module_stability = as.character(x$WGCNA_module_stability),
    module_best_set = as.character(x$WGCNA_module_best_immune_set), kME = x$kME,
    hub = T_(lgl(x$WGCNA_hub_candidate)), sens_core = sens_core,
    stringsAsFactors = FALSE)
}
prefix_cols <- function(x, p) { names(x)[-1] <- paste0(p, "_", names(x)[-1]); x }
eT <- std_ev(rd(PT$ev), "T2DM"); eD <- std_ev(rd(PD$ev), "DKD")
G <- merge(prefix_cols(eT, "T2"), prefix_cols(eD, "DK"), by = "symbol", all = TRUE)
for (cn in grep("_(tested|deg|deg_strict|immune|in_panel|module_immune|module_supported|hub)$", names(G), value = TRUE)) G[[cn]] <- T_(G[[cn]])
inU <- T_(G$T2_tested) & T_(G$DK_tested)
if (!any(inU)) stop("No common testable gene universe remains after symbol mapping and raw-test validity checks; inspect Stage 05 evidence matrices and identifiers.")
logmsg(sprintf("Genes with symbols: T2DM %d, DKD %d; testable in both (common universe): %d", nrow(eT), nrow(eD), sum(inU)))

# ---- 4. Stage 8A: gene-level integration ----------------------------------------
sT <- sign(G$T2_log2FC); sT[!is.finite(G$T2_log2FC)] <- 0
sD <- sign(G$DK_log2FC); sD[!is.finite(G$DK_log2FC)] <- 0
sigT <- inU & G$T2_deg; sigD <- inU & G$DK_deg
same <- sT != 0 & sT == sD
opposite <- sT != 0 & sD != 0 & sT == -sD
G$gene_class <- "Not testable in both"
G$gene_class[inU] <- "Not significant in either"
G$gene_class[sigT & sigD & same] <- "Shared, concordant"
G$gene_class[sigT & sigD & opposite] <- "Shared, discordant"
G$gene_class[sigT & sigD & !same & !opposite] <- "Shared, direction unclear"
G$gene_class[sigT & !sigD & same] <- "Partially supported"
G$gene_class[!sigT & sigD & same] <- "Partially supported"
G$gene_class[sigT & !sigD & !same] <- "T2DM-only significant (direction not shared)"
G$gene_class[!sigT & sigD & !same] <- "DKD-only significant (direction not shared)"
G$partial_basis <- ifelse(G$gene_class == "Partially supported", ifelse(sigT, "T2DM primary DEG; same estimated direction in DKD", "DKD primary DEG; same estimated direction in T2DM"), NA)
G$direction_detail <- ifelse(G$gene_class == "Shared, concordant", ifelse(sT > 0, "Up in both", "Down in both"),
                      ifelse(G$gene_class == "Shared, discordant", ifelse(sT > 0, "Up in T2DM / down in DKD", "Down in T2DM / up in DKD"),
                      ifelse(G$gene_class == "Shared, direction unclear", "At least one estimated direction is zero or unavailable", NA)))
G$shared_concordant_strict <- G$gene_class == "Shared, concordant" & G$T2_deg_strict & G$DK_deg_strict
G$immune_any <- G$T2_immune | G$DK_immune
G$immune_cats_any <- vapply(seq_len(nrow(G)), function(i) {
  v <- unique(unlist(strsplit(c(G$T2_immune_cats[i], G$DK_immune_cats[i]), ";", fixed = TRUE))); paste(v[!is.na(v) & nzchar(v)], collapse = ";") }, "")
G$panels_any <- vapply(seq_len(nrow(G)), function(i) {
  v <- unique(unlist(strsplit(c(G$T2_panels[i], G$DK_panels[i]), ";", fixed = TRUE))); paste(v[!is.na(v) & nzchar(v)], collapse = ";") }, "")
cats <- sort(unique(unlist(strsplit(G$immune_cats_any, ";", fixed = TRUE)))); cats <- cats[nzchar(cats)]
has_cat <- setNames(lapply(cats, function(ct) grepl(paste0("(^|;)", ct, "(;|$)"), G$immune_cats_any)), cats)

gc_levels <- c("Shared, concordant", "Shared, discordant", "Shared, direction unclear", "Partially supported", "T2DM-only significant (direction not shared)", "DKD-only significant (direction not shared)", "Not significant in either")
gsum <- function(idx, lab) { t <- table(factor(G$gene_class[idx], levels = gc_levels)); data.frame(gene_set = lab, class = names(t), n_genes = as.integer(t), row.names = NULL) }
gene_summary <- rbind(gsum(inU, "All genes testable in both"), gsum(inU & G$immune_any, "Immune-related genes"),
                      gsum(inU & G$immune_any & G$T2_deg_strict & G$DK_deg_strict, "Immune-related, |log2FC| >= 0.58 in both"))
gene_summary$percent_of_set <- ave(gene_summary$n_genes, gene_summary$gene_set, FUN = function(v) round(100 * v / sum(v), 2))
wcsv(gene_summary, D$t8, "gene_class_summary.csv")
for (i in seq_len(nrow(gene_summary))) if (gene_summary$gene_set[i] != "Immune-related, |log2FC| >= 0.58 in both" && gene_summary$class[i] != "Not significant in either")
  logmsg(sprintf("  %-28s %-24s %6d genes", gene_summary$gene_set[i], gene_summary$class[i], gene_summary$n_genes[i]))

hyper <- function(a, b, u) {
  a <- intersect(a, u); b <- intersect(b, u); N <- length(u); K <- length(a); n <- length(b); k <- length(intersect(a, b))
  data.frame(universe_size = N, n_T2DM = K, n_DKD = n, overlap = k, expected = if (N > 0) K * n / N else NA_real_,
             fold_enrichment = if (N > 0 && K * n > 0) k / (K * n / N) else NA_real_, jaccard = if (K + n - k > 0) k / (K + n - k) else NA_real_,
             # If one list is empty but the universe exists, the upper-tail overlap
             # probability is 1 (not NA); NA is reserved for an empty universe.
             pvalue = if (N > 0) phyper(k - 1, K, N - K, n, lower.tail = FALSE) else NA_real_)
}
UNIV <- c(list(`All tested genes` = G$symbol[inU], `Immune-related genes` = G$symbol[inU & G$immune_any]),
          setNames(lapply(cats, function(ct) G$symbol[inU & has_cat[[ct]]]), gsub("_", " ", cats)))
SETS <- list(`All DEGs` = list(G$symbol[sigT], G$symbol[sigD]),
             `Up in both` = list(G$symbol[sigT & sT > 0], G$symbol[sigD & sD > 0]),
             `Down in both` = list(G$symbol[sigT & sT < 0], G$symbol[sigD & sD < 0]),
             `Up T2DM / down DKD` = list(G$symbol[sigT & sT > 0], G$symbol[sigD & sD < 0]),
             `Down T2DM / up DKD` = list(G$symbol[sigT & sT < 0], G$symbol[sigD & sD > 0]))
ov <- do.call(rbind, unlist(lapply(names(UNIV), function(un) {
  if (length(UNIV[[un]]) < 20) return(NULL)
  lapply(names(SETS), function(sn) cbind(data.frame(universe = un, overlap_type = sn, stringsAsFactors = FALSE), hyper(SETS[[sn]][[1]], SETS[[sn]][[2]], UNIV[[un]])))
}), recursive = FALSE))
if (is.null(ov) || !nrow(ov)) stop("No gene-overlap tests could be formed: every selected universe has fewer than 20 genes. Review the common tested-gene universe and immune-category definitions.")
ov$padj_BH <- p.adjust(ov$pvalue, "BH")
ov$padj_BH_within_universe <- ave(ov$pvalue, ov$universe, FUN = function(p) p.adjust(p, "BH"))
ov$significant <- !is.na(ov$padj_BH) & ov$padj_BH < PADJ_CUT
wcsv(ov, D$t8, "gene_overlap_tests.csv")
logmsg(sprintf("Gene overlap tests: %d tests, %d BH-significant (family-wide BH). Overlap alone is not evidence of a shared mechanism.", nrow(ov), sum(ov$significant)))

conc_stat <- function(idx, lab) {
  w1 <- G$T2_wald[idx]; w2 <- G$DK_wald[idx]
  ok <- is.finite(w1) & is.finite(w2); w1 <- w1[ok]; w2 <- w2[ok]
  nn <- length(w1); ns <- sum(sign(w1) == sign(w2))
  can_cor <- nn >= 3L && length(unique(w1)) > 1L && length(unique(w2)) > 1L
  rho <- cp <- NA_real_
  if (can_cor) {
    ct <- suppressWarnings(cor.test(w1, w2, method = "spearman", exact = FALSE))
    rho <- unname(ct$estimate); cp <- ct$p.value
  }
  data.frame(subset = lab, n_genes = nn, spearman_rho_wald = rho, spearman_p_exploratory = cp,
             spearman_p_interpretation = "Exploratory only; gene-level statistics are dependent, so the ordinary cor.test p-value is not treated as confirmatory inference.",
             n_same_sign = ns, fraction_same_sign = if (nn > 0L) ns / nn else NA_real_,
             sign_agreement_interpretation = "Descriptive only; genes are correlated and sign independence is not assumed.",
             stringsAsFactors = FALSE)
}
conc_tab <- rbind(conc_stat(inU, "All genes testable in both"), conc_stat(inU & G$immune_any, "Immune-related genes"),
                  conc_stat(sigT | sigD, "primary DEG in either disease"), conc_stat((sigT | sigD) & G$immune_any, "primary DEGs in either, immune-related"))
wcsv(conc_tab, D$t8, "gene_concordance_statistics.csv")
logmsg(sprintf("Wald-statistic Spearman rho: all genes %.3f; immune-related genes %.3f", conc_tab$spearman_rho_wald[1], conc_tab$spearman_rho_wald[2]))

gene_cols <- c("symbol", "T2_gene_name", "gene_class", "direction_detail", "partial_basis", "immune_any", "immune_cats_any", "panels_any",
               "T2_log2FC", "T2_padj", "T2_deg", "T2_deg_strict", "T2_tier", "DK_log2FC", "DK_padj", "DK_deg", "DK_deg_strict", "DK_tier", "shared_concordant_strict")
wcsv(G, D$t8, "gene_integration_all_genes.csv")
wcsv(G[G$immune_any & inU & G$gene_class != "Not significant in either", gene_cols], D$t8, "gene_integration_immune_genes_significant_in_either.csv")
wcsv(G[G$immune_any & G$gene_class == "Shared, concordant", gene_cols], D$t8, "shared_concordant_immune_genes.csv")
wcsv(G[G$immune_any & G$gene_class == "Shared, discordant", gene_cols], D$t8, "shared_discordant_immune_genes.csv")

# ---- 5. Stage 8B: pathway-level integration --------------------------------------
load_pw <- function(PP) {
  ss <- rd(PP$ss); gs <- rd(PP$gsea); pe <- rd(PP$pe); gv <- if (file.exists(PP$gv)) rd(PP$gv) else NULL
  require_cols <- function(x, cols, label) {
    miss_cols <- setdiff(cols, names(x))
    if (length(miss_cols)) stop(label, " lacks required columns: ", paste(miss_cols, collapse = ", "))
  }
  as_numeric_checked <- function(x, cols, label) {
    for (cn in unique(cols)) {
      raw <- x[[cn]]; val <- suppressWarnings(as.numeric(as.character(raw)))
      if (any(!is.na(raw) & is.na(val))) stop(label, " column '", cn, "' contains non-numeric values.")
      x[[cn]] <- val
    }
    x
  }
  validate_probabilities <- function(x, cols, label) {
    for (cn in unique(cols)) {
      v <- x[[cn]]
      if (any(is.nan(v)) || any(!is.na(v) & (!is.finite(v) | v < 0 | v > 1))) stop(label, " column '", cn, "' has values outside [0,1] or non-finite values other than NA.")
    }
  }
  validate_path_keys <- function(x, label) {
    bad <- is.na(x$collection) | !nzchar(trimws(as.character(x$collection))) | is.na(x$pathway) | !nzchar(trimws(as.character(x$pathway)))
    if (any(bad)) stop(label, " contains missing or blank collection/pathway identifiers.")
  }
  require_cols(ss, c("collection", "pathway", "pvalue", "padj_BH", "immune_related"), basename(PP$ss))
  require_cols(gs, c("collection", "pathway", "NES", "pval", "padj_BH", "immune_related"), basename(PP$gsea))
  require_cols(pe, c("collection", "pathway", "ORA_Up_padj", "ORA_Down_padj", "ORA_All_padj", "immune_related"), basename(PP$pe))
  if (!is.null(gv)) require_cols(gv, c("collection", "pathway", "pvalue", "padj_BH", "immune_related"), basename(PP$gv))
  ss_score_cols <- grep("^score_diff", names(ss), value = TRUE)
  if (length(ss_score_cols) != 1L) stop(basename(PP$ss), " must contain exactly one score_diff* column; found: ", paste(ss_score_cols, collapse = ", "))
  ss <- as_numeric_checked(ss, c(ss_score_cols, "pvalue", "padj_BH"), basename(PP$ss))
  gs <- as_numeric_checked(gs, c("NES", "pval", "padj_BH"), basename(PP$gsea))
  pe <- as_numeric_checked(pe, c("ORA_Up_padj", "ORA_Down_padj", "ORA_All_padj"), basename(PP$pe))
  if (!is.null(gv)) {
    gv_score_cols <- grep("^score_diff", names(gv), value = TRUE)
    if (length(gv_score_cols) != 1L) stop(basename(PP$gv), " must contain exactly one score_diff* column; found: ", paste(gv_score_cols, collapse = ", "))
    gv <- as_numeric_checked(gv, c(gv_score_cols, "pvalue", "padj_BH"), basename(PP$gv))
  }
  validate_probabilities(ss, c("pvalue", "padj_BH"), basename(PP$ss))
  validate_probabilities(gs, c("pval", "padj_BH"), basename(PP$gsea))
  validate_probabilities(pe, c("ORA_Up_padj", "ORA_Down_padj", "ORA_All_padj"), basename(PP$pe))
  if (!is.null(gv)) validate_probabilities(gv, c("pvalue", "padj_BH"), basename(PP$gv))
  finite_estimates <- function(x, cols, label) {
    for (cn in cols) {
      bad <- is.nan(x[[cn]]) | (!is.na(x[[cn]]) & !is.finite(x[[cn]]))
      if (any(bad)) stop(label, " column '", cn, "' contains a non-finite estimate; correct the upstream output.")
    }
  }
  finite_estimates(ss, ss_score_cols, basename(PP$ss)); finite_estimates(gs, "NES", basename(PP$gsea))
  if (!is.null(gv)) finite_estimates(gv, gv_score_cols, basename(PP$gv))
  validate_path_keys(ss, basename(PP$ss)); validate_path_keys(gs, basename(PP$gsea)); validate_path_keys(pe, basename(PP$pe))
  if (!is.null(gv)) validate_path_keys(gv, basename(PP$gv))
  # ORA summary inputs generated by Stage 05 contain significant pathways only;
  # use the Stage 03 all-tested tables for actual ORA testability and q-values.
  ora_list <- lapply(PP$ora, rd)
  for (i in seq_along(ora_list)) {
    require_cols(ora_list[[i]], c("deg_definition", "input_set", "collection", "pathway", "pvalue", "padj_BH", "immune_related", "genes"), basename(PP$ora[i]))
    ora_list[[i]] <- as_numeric_checked(ora_list[[i]], c("pvalue", "padj_BH"), basename(PP$ora[i]))
    validate_probabilities(ora_list[[i]], c("pvalue", "padj_BH"), basename(PP$ora[i]))
    validate_path_keys(ora_list[[i]], basename(PP$ora[i]))
    expected_collection <- sub(".*_ORA_(.*)_all_tested\\.csv$", "\\1", basename(PP$ora[i]))
    if (!identical(expected_collection, basename(PP$ora[i])) && any(as.character(ora_list[[i]]$collection) != expected_collection, na.rm = TRUE))
      stop(basename(PP$ora[i]), " contains a collection name inconsistent with its filename (expected '", expected_collection, "').")
  }
  ora <- do.call(rbind, ora_list)
  ora <- ora[ora$deg_definition == "PRIMARY_DEG" & ora$input_set %in% c("Up", "Down", "All"), , drop = FALSE]
  if (!nrow(ora)) stop("No primary-DEG ORA rows found in the all-tested ORA files for ", basename(PP$ss))
  missing_sets <- setdiff(c("Up", "Down", "All"), unique(as.character(ora$input_set)))
  if (length(missing_sets)) stop("Primary all-tested ORA files are missing input_set(s): ", paste(missing_sets, collapse = ", "), " in ", basename(PP$ss))
  K <- function(x) paste(x$collection, x$pathway, sep = "\t")
  for (pair in list(list(x = ss, n = basename(PP$ss)), list(x = gs, n = basename(PP$gsea)), list(x = pe, n = basename(PP$pe)))) {
    if (anyDuplicated(K(pair$x))) stop(pair$n, " contains duplicate collection/pathway keys.")
  }
  if (!is.null(gv) && anyDuplicated(K(gv))) stop(basename(PP$gv), " contains duplicate collection/pathway keys.")
  ora_key_set <- paste(K(ora), ora$input_set, sep = "\r")
  if (anyDuplicated(ora_key_set)) stop("Primary all-tested ORA tables contain duplicate collection/pathway/input_set rows for ", basename(PP$ss))
  # Score-difference columns have been validated above, so later use is explicit.
  keys <- unique(c(K(ss), K(gs), if (!is.null(gv)) K(gv), K(pe), K(ora)))
  sp <- strsplit(keys, "\t", fixed = TRUE)
  out <- data.frame(key = keys, collection = vapply(sp, `[`, "", 1), pathway = vapply(sp, `[`, "", 2), stringsAsFactors = FALSE)
  pick <- function(x, pattern) {
    cn <- if (is.null(x)) character(0) else grep(pattern, names(x), value = TRUE)
    if (!length(cn)) rep(NA_real_, length(keys)) else x[[cn[1]]][match(keys, K(x))]
  }
  pick_ora <- function(set_name, column) {
    y <- ora[ora$input_set == set_name, , drop = FALSE]
    y[[column]][match(keys, K(y))]
  }
  imm <- function(x) {
    if (is.null(x) || !"immune_related" %in% names(x) || !nrow(x)) return(rep(FALSE, length(keys)))
    # ORA has one row per pathway per input set (Up/Down/All), so reduce duplicate
    # pathway keys with an explicit logical OR instead of selecting an arbitrary row.
    flag <- lgl3(x$immune_related)
    by_key <- tapply(flag, K(x), function(v) any(v %in% TRUE, na.rm = TRUE))
    v <- unname(by_key[match(keys, names(by_key))])
    v[is.na(v)] <- FALSE
    T_(v)
  }
  out$ss_diff <- pick(ss, "^score_diff"); out$ss_p <- pick(ss, "^pvalue$"); out$ss_padj <- pick(ss, "^padj_BH$")
  out$gv_diff <- pick(gv, "^score_diff"); out$gv_p <- pick(gv, "^pvalue$"); out$gv_padj <- pick(gv, "^padj_BH$")
  out$gsea_NES <- pick(gs, "^NES$"); out$gsea_p <- pick(gs, "^pval$"); out$gsea_padj <- pick(gs, "^padj_BH$")
  out$ora_up_p <- pick_ora("Up", "pvalue"); out$ora_up_padj <- pick_ora("Up", "padj_BH")
  out$ora_down_p <- pick_ora("Down", "pvalue"); out$ora_down_padj <- pick_ora("Down", "padj_BH")
  out$ora_all_p <- pick_ora("All", "pvalue"); out$ora_all_padj <- pick_ora("All", "padj_BH")
  out$immune <- T_(imm(ss) | imm(gs) | imm(gv) | imm(pe) | imm(ora))
  fl <- function(p) !is.na(p) & p < PADJ_CUT
  out$sig_ss <- fl(out$ss_padj); out$sig_gv <- fl(out$gv_padj); out$sig_gsea <- fl(out$gsea_padj)
  out$sig_ora_up <- fl(out$ora_up_padj); out$sig_ora_down <- fl(out$ora_down_padj); out$sig_ora_all <- fl(out$ora_all_padj)
  out$sig_ora <- out$sig_ora_up | out$sig_ora_down | out$sig_ora_all
  out$n_methods_sig <- as.integer(out$sig_ss) + as.integer(out$sig_gv) + as.integer(out$sig_gsea) + as.integer(out$sig_ora)
  out$sig_any <- out$n_methods_sig > 0
  pos <- (out$sig_ss & T_(out$ss_diff > 0)) + (out$sig_gv & T_(out$gv_diff > 0)) + (out$sig_gsea & T_(out$gsea_NES > 0)) + out$sig_ora_up
  neg <- (out$sig_ss & T_(out$ss_diff < 0)) + (out$sig_gv & T_(out$gv_diff < 0)) + (out$sig_gsea & T_(out$gsea_NES < 0)) + out$sig_ora_down
  # Direction is derived only from FDR-significant directional evidence. ORA_All
  # is non-directional and cannot assign a positive or negative direction.
  dr <- ifelse(pos > 0 & neg == 0, 1L, ifelse(neg > 0 & pos == 0, -1L, ifelse(pos > 0 & neg > 0, 0L, NA_integer_)))
  out$dir <- dr
  out$tested <- rowSums(is.finite(cbind(out$ss_p, out$gv_p, out$gsea_p, out$ora_up_p, out$ora_down_p, out$ora_all_p))) > 0L
  pm <- cbind(out$ss_padj, out$gv_padj, out$gsea_padj, out$ora_up_padj, out$ora_down_padj, out$ora_all_padj)
  out$min_padj <- apply(pm, 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE))
  out
}
pT <- load_pw(PT); pD <- load_pw(PD)
PW <- merge(prefix_cols(pT, "T2"), prefix_cols(pD, "DK"), by = "key", all = TRUE)
PW$collection <- ifelse(!is.na(PW$T2_collection), PW$T2_collection, PW$DK_collection)
PW$pathway <- ifelse(!is.na(PW$T2_pathway), PW$T2_pathway, PW$DK_pathway)
testable_both <- T_(PW$T2_tested) & T_(PW$DK_tested)
logmsg(sprintf("Pathways: T2DM %d, DKD %d, union keys %d, testable in both: %d, not testable in both: %d", nrow(pT), nrow(pD), nrow(PW), sum(testable_both), sum(!testable_both)))
if (any(!testable_both)) {
  pw_un <- PW[!testable_both, c("key", "collection", "pathway", "T2_tested", "DK_tested", "T2_sig_any", "DK_sig_any"), drop = FALSE]
  pw_un$status <- ifelse(!T_(pw_un$T2_tested) & !T_(pw_un$DK_tested), "Not testable in either dataset",
                         ifelse(!T_(pw_un$T2_tested), "Not testable in T2DM outputs", "Not testable in DKD outputs"))
  wcsv(pw_un, D$t8, "pathways_not_testable_in_both.csv")
}
PW <- PW[testable_both, , drop = FALSE]
if (!nrow(PW)) stop("No pathways are testable in both datasets after matching collection/pathway IDs. Check the gene-set files and Stage 03 outputs.")
PW$immune_any <- T_(PW$T2_immune) | T_(PW$DK_immune)

dT <- PW$T2_dir; dD <- PW$DK_dir
# Use zero only as the reference for the partial-support test; preserve NA/0
# here so a pathway with no clear directional evidence is not called discordant.
dT_ref <- dT; dT_ref[is.na(dT_ref)] <- 0
dD_ref <- dD; dD_ref[is.na(dD_ref)] <- 0
support_in <- function(pfx, ref) {
  M <- cbind(PW[[paste0(pfx, "_ss_diff")]], PW[[paste0(pfx, "_gv_diff")]], PW[[paste0(pfx, "_gsea_NES")]])
  P <- cbind(PW[[paste0(pfx, "_ss_p")]], PW[[paste0(pfx, "_gv_p")]], PW[[paste0(pfx, "_gsea_p")]])
  tested_pair <- is.finite(M) & is.finite(P)
  sign_match <- sign(M) == ref
  nav <- rowSums(tested_pair)
  nag <- rowSums(tested_pair & sign_match, na.rm = TRUE)
  # A partial pathway is supported only when the nominal p-value < threshold belongs
  # to an estimate with the same direction as the FDR-supported effect in the other arm.
  p_same_direction <- P
  p_same_direction[!tested_pair | !sign_match] <- NA_real_
  minp <- apply(p_same_direction, 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE))
  list(agree = nav > 0 & ref != 0 & nag == nav,
       nominal = !is.na(minp) & is.finite(minp) & minp < PARTIAL_NOMINAL_P,
       minp = minp)
}
supD <- support_in("DK", dT_ref); supT <- support_in("T2", dD_ref)
spT <- PW$T2_sig_any; spD <- PW$DK_sig_any
part1 <- spT & !spD & supD$agree & supD$nominal
part2 <- !spT & spD & supT$agree & supT$nominal
known_dir <- !is.na(dT) & !is.na(dD) & dT %in% c(-1, 1) & dD %in% c(-1, 1)
PW$pathway_class <- "Not significant in either"
PW$pathway_class[spT & spD] <- "Shared, direction unclear"
PW$pathway_class[spT & spD & known_dir & dT != dD] <- "Shared, directionally different"
PW$pathway_class[spT & spD & known_dir & dT == dD] <- "Shared, directionally concordant"
PW$pathway_class[part1 | part2] <- "Partially shared"
PW$pathway_class[spT & !spD & !part1] <- "Significant only in T2DM"
PW$pathway_class[!spT & spD & !part2] <- "Significant only in DKD"
PW$partial_basis <- ifelse(PW$pathway_class == "Partially shared",
  ifelse(part1,
    "T2DM FDR-significant; DKD estimates directionally consistent with nominal p < 0.05 only (not FDR-significant)",
    "DKD FDR-significant; T2DM estimates directionally consistent with nominal p < 0.05 only (not FDR-significant)"), NA)
PW$partial_nominal_min_p <- ifelse(part1, supD$minp, ifelse(part2, supT$minp, NA_real_))
PW$best_padj_both <- pmax(ifelse(is.na(PW$T2_min_padj), Inf, PW$T2_min_padj), ifelse(is.na(PW$DK_min_padj), Inf, PW$DK_min_padj))
path_cat <- function(coll, pw) {
  out <- rep("Other immune/inflammatory", length(pw))
  for (ct in rev(names(IMMUNE_CATS))) out[grepl(IMMUNE_CATS[[ct]], toupper(pw)) & coll != "Immune_panel"] <- ct
  ip <- coll == "Immune_panel"; out[ip] <- unname(PANEL_CAT[pw[ip]]); out[is.na(out)] <- "Other immune/inflammatory"; out
}
PW$category <- path_cat(PW$collection, PW$pathway)
PW <- PW[order(match(PW$pathway_class, c("Shared, directionally concordant", "Shared, directionally different", "Shared, direction unclear", "Partially shared", "Significant only in T2DM", "Significant only in DKD", "Not significant in either")), PW$best_padj_both), ]
PWs <- PW[PW$pathway_class != "Not significant in either", ]
wcsv(PWs, D$t8, "pathway_integration_all_significant_in_either.csv")
wcsv(PWs[PWs$immune_any, ], D$t8, "pathway_integration_immune_inflammatory.csv")
pw_lv <- c("Shared, directionally concordant", "Shared, directionally different", "Shared, direction unclear", "Partially shared", "Significant only in T2DM", "Significant only in DKD")
pw_sum <- as.data.frame(table(pathway_class = factor(PWs$pathway_class, levels = pw_lv), immune_related = PWs$immune_any, collection = PWs$collection), responseName = "n_pathways")
wcsv(pw_sum, D$t8, "pathway_class_summary.csv")
for (cl in pw_lv) logmsg(sprintf("  immune pathways %-34s %d", cl, sum(PWs$immune_any & PWs$pathway_class == cl)))

pi_ <- PW$immune_any & is.finite(PW$T2_gsea_NES) & is.finite(PW$DK_gsea_NES) & is.finite(PW$T2_gsea_p) & is.finite(PW$DK_gsea_p)
safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 3L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(list(rho = NA_real_, p = NA_real_, n = length(x)))
  }
  z <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  list(rho = unname(z$estimate), p = z$p.value, n = length(x))
}
ct_nes <- safe_spearman(PW$T2_gsea_NES[pi_], PW$DK_gsea_NES[pi_])
sig_both <- hyper(PW$key[PW$T2_sig_any & PW$immune_any], PW$key[PW$DK_sig_any & PW$immune_any], PW$key[PW$immune_any])
pw_stats <- data.frame(statistic = c("Spearman rho of GSEA NES (immune pathways tested in both)", "n pathways", "Spearman p (descriptive; pathways are correlated)",
                                     "Overlap of significant immune pathways: overlap", "expected", "hypergeometric p (single test)"),
                       value = c(ct_nes$rho, ct_nes$n, ct_nes$p, sig_both$overlap, sig_both$expected, sig_both$pvalue))
wcsv(pw_stats, D$t8, "pathway_concordance_statistics.csv")

conc_genes <- G$symbol[G$gene_class == "Shared, concordant"]
sh <- PWs[PWs$immune_any & PWs$pathway_class == "Shared, directionally concordant", , drop = FALSE]

# The Stage 05 long support table records method and p-value but does not retain ORA
# Up/Down identity. Re-derive pathway constituent evidence from Stage 03 full GSEA and
# all-tested ORA outputs so every included gene supports the same integrated direction.
extract_directional_pathway_genes <- function(PP, sh, dir_col, disease_label) {
  empty <- data.frame(gene = character(), key = character(), method = character(), stringsAsFactors = FALSE)
  if (!nrow(sh)) return(empty)
  gs <- rd(PP$gsea)
  req_gs <- c("collection", "pathway", "NES", "padj_BH", "leading_edge")
  if (length(setdiff(req_gs, names(gs)))) stop(disease_label, " GSEA table lacks required columns: ", paste(setdiff(req_gs, names(gs)), collapse = ", "))
  for (cn in c("NES", "padj_BH")) {
    raw <- gs[[cn]]; parsed <- suppressWarnings(as.numeric(as.character(raw)))
    if (any(!is.na(raw) & is.na(parsed))) stop(disease_label, " GSEA column '", cn, "' contains non-numeric values.")
    gs[[cn]] <- parsed
  }
  ora <- do.call(rbind, lapply(PP$ora, rd))
  req_ora <- c("deg_definition", "input_set", "collection", "pathway", "padj_BH", "genes")
  if (length(setdiff(req_ora, names(ora)))) stop(disease_label, " all-tested ORA tables lack required columns: ", paste(setdiff(req_ora, names(ora)), collapse = ", "))
  raw_q <- ora$padj_BH; parsed_q <- suppressWarnings(as.numeric(as.character(raw_q)))
  if (any(!is.na(raw_q) & is.na(parsed_q))) stop(disease_label, " ORA padj_BH column contains non-numeric values.")
  ora$padj_BH <- parsed_q
  if (any(!is.na(ora$padj_BH) & (!is.finite(ora$padj_BH) | ora$padj_BH < 0 | ora$padj_BH > 1)))
    stop(disease_label, " ORA adjusted p-values must be in [0,1] or NA.")
  res <- vector("list", nrow(sh) * 2L); ri <- 0L
  for (i in seq_len(nrow(sh))) {
    k <- as.character(sh$key[i]); d <- suppressWarnings(as.numeric(sh[[dir_col]][i]))
    if (length(d) != 1L || is.na(d) || !d %in% c(-1, 1)) next
    coll <- as.character(sh$collection[i]); path <- as.character(sh$pathway[i])
    g <- gs[as.character(gs$collection) == coll & as.character(gs$pathway) == path &
              !is.na(gs$padj_BH) & gs$padj_BH < PADJ_CUT & is.finite(gs$NES) & sign(gs$NES) == d, , drop = FALSE]
    if (nrow(g)) {
      genes <- unique(trimws(unlist(strsplit(as.character(g$leading_edge), ";", fixed = TRUE), use.names = FALSE)))
      genes <- genes[!is.na(genes) & nzchar(genes) & !toupper(genes) %in% c("NA", "N/A", "NULL", "NAN") & !grepl("^GeneID:[0-9]+$", genes, ignore.case = TRUE)]
      if (length(genes)) { ri <- ri + 1L; res[[ri]] <- data.frame(gene = genes, key = k, method = "GSEA_leading_edge", stringsAsFactors = FALSE) }
    }
    expected_set <- if (d > 0) "Up" else "Down"
    o <- ora[ora$deg_definition == "PRIMARY_DEG" & ora$input_set == expected_set &
               as.character(ora$collection) == coll & as.character(ora$pathway) == path &
               !is.na(ora$padj_BH) & ora$padj_BH < PADJ_CUT, , drop = FALSE]
    if (nrow(o)) {
      genes <- unique(trimws(unlist(strsplit(as.character(o$genes), ";", fixed = TRUE), use.names = FALSE)))
      genes <- genes[!is.na(genes) & nzchar(genes) & !toupper(genes) %in% c("NA", "N/A", "NULL", "NAN") & !grepl("^GeneID:[0-9]+$", genes, ignore.case = TRUE)]
      if (length(genes)) { ri <- ri + 1L; res[[ri]] <- data.frame(gene = genes, key = k, method = paste0("ORA_", expected_set), stringsAsFactors = FALSE) }
    }
  }
  if (!ri) return(empty)
  out <- unique(do.call(rbind, res[seq_len(ri)]))
  out$gene <- trimws(as.character(out$gene))
  out[!is.na(out$gene) & nzchar(out$gene), , drop = FALSE]
}
support_T_dir <- extract_directional_pathway_genes(PT, sh, "T2_dir", "T2DM")
support_D_dir <- extract_directional_pathway_genes(PD, sh, "DK_dir", "DKD")

shared_pw_genes <- NULL
if (nrow(sh)) {
  shared_pw_genes <- do.call(rbind, lapply(seq_len(nrow(sh)), function(i) {
    k <- as.character(sh$key[i]); gt <- unique(support_T_dir$gene[support_T_dir$key == k]); gd <- unique(support_D_dir$gene[support_D_dir$key == k]); gsh <- intersect(gt, gd)
    data.frame(collection = sh$collection[i], pathway = sh$pathway[i], category = sh$category[i],
               direction_T2DM = sh$T2_dir[i], direction_DKD = sh$DK_dir[i],
               n_support_genes_T2DM = length(gt), n_support_genes_DKD = length(gd),
               n_shared_support_genes = length(gsh), n_shared_that_are_concordant_DEGs = sum(gsh %in% conc_genes),
               shared_support_genes = paste(gsh, collapse = ";"), shared_concordant_DEGs = paste(intersect(gsh, conc_genes), collapse = ";"), stringsAsFactors = FALSE) }))
  wcsv(shared_pw_genes, D$t8, "shared_concordant_pathway_constituent_genes.csv")
}
shared_keys <- sh$key
G$in_shared_pathway_T2 <- G$symbol %in% support_T_dir$gene[support_T_dir$key %in% shared_keys]
G$in_shared_pathway_DK <- G$symbol %in% support_D_dir$gene[support_D_dir$key %in% shared_keys]
G$in_shared_pathway_any <- G$in_shared_pathway_T2 | G$in_shared_pathway_DK
# Require support for the same pathway key in both diseases and in each disease's
# matching integrated direction.
support_T_both <- unique(support_T_dir[support_T_dir$key %in% shared_keys, c("gene", "key"), drop = FALSE])
support_D_both <- unique(support_D_dir[support_D_dir$key %in% shared_keys, c("gene", "key"), drop = FALSE])
support_same_pathway_both <- merge(support_T_both, support_D_both, by = c("gene", "key"))
G$in_shared_pathway <- G$symbol %in% support_same_pathway_both$gene
wcsv(support_same_pathway_both, D$t8, "gene_support_in_same_shared_pathway.csv")

# ---- 6. Stage 8C: WGCNA-supported integration ----------------------------------------
G$T2_mod_ok <- G$T2_module_supported & !is.na(G$T2_kME) & G$T2_kME >= MODULE_KME_MIN
G$DK_mod_ok <- G$DK_module_supported & !is.na(G$DK_kME) & G$DK_kME >= MODULE_KME_MIN
inNet <- !is.na(G$T2_module) & !is.na(G$DK_module)
assocT <- !is.na(G$T2_module) & G$T2_module != "grey" & T_(G$T2_module_padj < PADJ_CUT)
assocD <- !is.na(G$DK_module) & G$DK_module != "grey" & T_(G$DK_module_padj < PADJ_CUT)
G$module_class <- "Not in both networks"
G$module_class[inNet] <- "Not in a disease-associated module"
G$module_class[inNet & (assocT | assocD)] <- "Disease-associated module, not immune-enriched"
assoc_immune_T <- assocT & T_(G$T2_module_immune)
assoc_immune_D <- assocD & T_(G$DK_module_immune)
G$module_class[inNet & (assoc_immune_T | assoc_immune_D)] <- "Disease-associated immune module, not accepted for gene support"
G$module_class[inNet & G$DK_mod_ok] <- "Immune module in DKD only"
G$module_class[inNet & G$T2_mod_ok] <- "Immune module in T2DM only"
G$module_class[inNet & G$T2_mod_ok & G$DK_mod_ok] <- "Immune module in both"
net_u <- G$symbol[inNet]
mg <- hyper(G$symbol[inNet & G$T2_mod_ok], G$symbol[inNet & G$DK_mod_ok], net_u)
mg$comparison <- "Genes in accepted immune modules: T2DM vs DKD"; mg$padj_BH <- NA_real_
logmsg(sprintf("Genes present in both networks: %d; immune module in both: %d; T2DM only: %d; DKD only: %d", length(net_u),
               sum(G$module_class == "Immune module in both"), sum(G$module_class == "Immune module in T2DM only"), sum(G$module_class == "Immune module in DKD only")))
G$module_pair_direction <- ifelse(G$module_class == "Immune module in both",
  ifelse(is.finite(G$T2_module_cor) & is.finite(G$DK_module_cor) & G$T2_module_cor != 0 & G$DK_module_cor != 0,
    ifelse(sign(G$T2_module_cor) == sign(G$DK_module_cor), "Module-trait direction concordant", "Module-trait direction opposite"),
    "Module-trait direction unclear"), NA_character_)
mod_cols <- c("symbol", "module_class", "T2_module", "T2_module_cor", "T2_module_padj", "T2_kME", "T2_mod_ok", "T2_hub", "DK_module", "DK_module_cor", "DK_module_padj", "DK_kME", "DK_mod_ok", "DK_hub",
              "module_pair_direction", "gene_class", "immune_any", "immune_cats_any")
wcsv(G[inNet, mod_cols], D$t8, "module_gene_integration_genes_in_both_networks.csv")
wcsv(as.data.frame(table(module_class = G$module_class[inNet], gene_class = G$gene_class[inNet]), responseName = "n_genes"), D$t8, "module_class_by_gene_class.csv")

mod_info <- function(pfx) {
  m <- G[inNet & !is.na(G[[paste0(pfx, "_module")]]) & G[[paste0(pfx, "_module")]] != "grey", ]
  mm <- m[!duplicated(m[[paste0(pfx, "_module")]]), ]
  data.frame(module = mm[[paste0(pfx, "_module")]], n_genes_in_both_networks = as.integer(table(m[[paste0(pfx, "_module")]])[mm[[paste0(pfx, "_module")]]]),
             trait_cor = mm[[paste0(pfx, "_module_cor")]], padj_BH = mm[[paste0(pfx, "_module_padj")]], immune_enriched = mm[[paste0(pfx, "_module_immune")]],
             accepted = mm[[paste0(pfx, "_module_supported")]], stability = mm[[paste0(pfx, "_module_stability")]], best_immune_set = mm[[paste0(pfx, "_module_best_set")]], stringsAsFactors = FALSE)
}
mT <- mod_info("T2"); mD <- mod_info("DK"); mT <- mT[T_(mT$padj_BH < PADJ_CUT), ]; mD <- mD[T_(mD$padj_BH < PADJ_CUT), ]
mpairs <- NULL
if (nrow(mT) && nrow(mD)) {
  setT <- lapply(mT$module, function(m) intersect(G$symbol[T_(G$T2_module == m)], net_u)); setD <- lapply(mD$module, function(m) intersect(G$symbol[T_(G$DK_module == m)], net_u))
  mpairs <- do.call(rbind, lapply(seq_len(nrow(mT)), function(i) do.call(rbind, lapply(seq_len(nrow(mD)), function(j) {
    cbind(data.frame(T2DM_module = mT$module[i], DKD_module = mD$module[j], T2DM_module_accepted = mT$accepted[i], DKD_module_accepted = mD$accepted[j],
                     T2DM_trait_cor = mT$trait_cor[i], DKD_trait_cor = mD$trait_cor[j],
                     trait_direction_same = if (is.finite(mT$trait_cor[i]) && is.finite(mD$trait_cor[j]) && mT$trait_cor[i] != 0 && mD$trait_cor[j] != 0) sign(mT$trait_cor[i]) == sign(mD$trait_cor[j]) else NA,
                     trait_direction_class = if (!is.finite(mT$trait_cor[i]) || !is.finite(mD$trait_cor[j]) || mT$trait_cor[i] == 0 || mD$trait_cor[j] == 0) "Unclear" else if (sign(mT$trait_cor[i]) == sign(mD$trait_cor[j])) "Same sign" else "Opposite signs",
                     T2DM_best_immune_set = mT$best_immune_set[i], DKD_best_immune_set = mD$best_immune_set[j], stringsAsFactors = FALSE), hyper(setT[[i]], setD[[j]], net_u)) }))))
} else logmsg("No FDR-associated modules in one of the networks: module-pair tests skipped")
# Adjust the complete module-overlap family consistently. The single global
# immune-module overlap test and all pairwise module tests use the same BH family.
mod_p <- c(mg$pvalue, if (!is.null(mpairs) && nrow(mpairs)) mpairs$pvalue else numeric(0))
mod_q <- p.adjust(mod_p, method = "BH")
mg$padj_BH <- mod_q[1]
if (!is.null(mpairs) && nrow(mpairs)) {
  mpairs$padj_BH <- mod_q[seq.int(2L, length(mod_q))]
  mpairs$significant <- !is.na(mpairs$padj_BH) & mpairs$padj_BH < PADJ_CUT
  mpairs <- mpairs[order(mpairs$padj_BH), ]
  wcsv(mpairs, D$t8, "module_pair_overlap_tests.csv")
  logmsg(sprintf("Module-pair overlap tests: %d pairs, %d BH-significant (joint BH family includes global immune-module overlap)", nrow(mpairs), sum(mpairs$significant)))
}
wcsv(mg, D$t8, "module_immune_gene_overlap_test.csv")
if (file.exists(PT$wcat) && file.exists(PD$wcat)) {
  # Use accepted-module identifiers from every gene in each disease-specific evidence
  # matrix; module-category support must not disappear just because that module has
  # no member overlapping the other network's tested-gene universe.
  accepted_modules <- function(pfx) {
    mod <- G[[paste0(pfx, "_module")]]; acc <- G[[paste0(pfx, "_module_supported")]]
    unique(mod[!is.na(mod) & mod != "grey" & T_(acc)])
  }
  cs <- function(PP, accepted_ids) {
    w <- rd(PP$wcat)
    need_w <- c("module", "category", "category_supported")
    if (length(setdiff(need_w, names(w)))) stop(basename(PP$wcat), " lacks required columns: ", paste(setdiff(need_w, names(w)), collapse = ", "))
    unique(w$category[T_(lgl(w$category_supported)) & w$module %in% accepted_ids])
  }
  cT <- cs(PT, accepted_modules("T2")); cD <- cs(PD, accepted_modules("DK")); allc <- sort(unique(c(cT, cD)))
  if (length(allc)) wcsv(data.frame(category = allc, T2DM_supported_by_accepted_module = allc %in% cT, DKD_supported_by_accepted_module = allc %in% cD,
                                    status = ifelse(allc %in% cT & allc %in% cD, "Both diseases", ifelse(allc %in% cT, "T2DM only", "DKD only"))), D$t8, "module_immune_category_support.csv")
  else logmsg("No immune categories were supported by accepted WGCNA modules in either disease.")
} else logmsg("WGCNA module immune-category comparison skipped because one or both category-enrichment tables are absent.")

# ---- 7. Stage 8 figures ------------------------------------------------------------------
logmsg("Writing Stage 8 figures")
capG <- sprintf("T2DM (GSE164416, islets) vs DKD (GSE142025, advanced vs control). Common universe: %d genes tested in both. Primary DEG = padj < %g AND |log2FC| >= %.2f.", sum(inU), PADJ_CUT, LFC_STRICT)

# I01 gene class counts
d1 <- rbind(data.frame(set = "All genes testable in both", cls = G$gene_class[inU]), data.frame(set = "Immune-related genes", cls = G$gene_class[inU & G$immune_any]))
d1 <- as.data.frame(table(set = d1$set, cls = d1$cls), responseName = "n"); d1 <- d1[!d1$cls %in% c("Not significant in either", "Not testable in both"), ]
lv1 <- intersect(gc_levels, unique(d1$cls)); d1$cls <- factor(d1$cls, levels = rev(lv1))
save_gg(ggplot(d1, aes(n, cls, fill = cls)) + geom_col(width = 0.7) + geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.15, size = 3.2) +
  facet_wrap(~ set, scales = "free_x") + scale_fill_manual(values = CLASS_COL, guide = "none") + scale_x_continuous(expand = expansion(mult = c(0, 0.2)), labels = scales::comma) +
  labs(x = "Genes", y = NULL, title = "Cross-disease classification of differentially expressed genes",
       subtitle = "Concordant and discordant: primary DEG in both; partially supported: significant in one with the same direction in the other", caption = capG) + theme_pub(10),
  "I01_gene_class_counts", D$f8, 8.5, 3.6)

# I02 Wald statistic scatter
sc <- G[inU, ]; sc$cls <- factor(sc$gene_class, levels = names(CLASS_COL))
lim <- as.numeric(quantile(abs(c(sc$T2_wald, sc$DK_wald)), 0.995, na.rm = TRUE))
if (!is.finite(lim) || lim <= 0) lim <- 1
labg <- sc[sc$gene_class == "Shared, concordant" & sc$immune_any, ]; labg <- head(labg[order(-pmin(abs(labg$T2_wald), abs(labg$DK_wald))), ], N_LABEL)
imm_sc <- sc[sc$immune_any & sc$gene_class != "Not significant in either", ]
p2 <- ggplot(sc, aes(T2_wald, DK_wald)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(aes(colour = cls), size = 0.5, alpha = 0.55, stroke = 0) +
  geom_point(data = imm_sc, aes(fill = cls), shape = 21, size = 1.9, colour = "black", stroke = 0.3) +
  txt_label(labg, aes(label = symbol)) +
  scale_colour_manual(values = CLASS_COL, breaks = lv1, name = "Gene class") + scale_fill_manual(values = CLASS_COL, breaks = lv1, name = "Gene class") +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)), fill = "none") +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  annotate("text", x = -lim, y = lim, hjust = 0, vjust = 1, size = 3.2, label = sprintf("Spearman rho = %.2f (all genes)\nrho = %.2f (immune-related)", conc_tab$spearman_rho_wald[1], conc_tab$spearman_rho_wald[2])) +
  labs(x = "T2DM Wald statistic (T2D vs non-diabetic)", y = "DKD Wald statistic (advanced DKD vs control)", title = "Gene-level concordance between T2DM islets and DKD kidney",
       subtitle = "Outlined points: immune/inflammatory-annotated genes that are significant in at least one disease", caption = paste0("Labels: ", N_LABEL, " shared concordant immune genes with the largest weaker |Wald|. ", capG)) + theme_pub(10)
save_gg(p2, "I02_Wald_concordance_scatter", D$f8, 7.5, 6.8)

# I03 overlap tests
o3 <- ov; o3$l2fe <- log2(o3$fold_enrichment); o3$l2fe[!is.finite(o3$l2fe)] <- NA
o3$universe <- factor(o3$universe, levels = rev(unique(o3$universe))); o3$overlap_type <- factor(o3$overlap_type, levels = names(SETS))
save_gg(ggplot(o3, aes(overlap_type, universe)) + geom_point(aes(size = overlap, fill = l2fe), shape = 21, colour = "black", stroke = 0.3) +
  geom_text(data = o3[o3$significant, ], label = "*", size = 6, vjust = 0.75) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0, limits = c(-2, 2), oob = scales::squish, na.value = "grey85", name = expression(log[2]~"fold enrichment")) +
  scale_size_area(max_size = 9, name = "Overlap (genes)") + scale_x_discrete(position = "top", labels = scales::label_wrap(12)) +
  labs(x = NULL, y = NULL, title = "Overlap of DEG sets between T2DM and DKD", subtitle = "Hypergeometric test against the common tested-gene universe of each row; * BH < 0.05 across all tests",
       caption = capG) + theme_pub(10) + theme(axis.line = element_blank(), axis.ticks = element_blank()),
  "I03_gene_overlap_tests", D$f8, 8.4, 2.4 + 0.33 * length(unique(o3$universe)))

# I04 gene classes by immune category
d4 <- do.call(rbind, lapply(cats, function(ct) { x <- G$gene_class[inU & has_cat[[ct]]]; if (!length(x)) return(NULL)
  d <- as.data.frame(table(cls = factor(x, levels = gc_levels)), responseName = "n"); d$category <- ct; d }))
if (!is.null(d4) && nrow(d4)) { d4 <- d4[!d4$cls %in% c("Not significant in either"), ]; d4$category <- factor(gsub("_", " ", d4$category), levels = rev(gsub("_", " ", cats)))
save_gg(ggplot(d4, aes(n, category, fill = cls)) + geom_col(width = 0.72) + scale_fill_manual(values = CLASS_COL, name = "Gene class", breaks = lv1) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Genes", y = NULL, title = "DEG classes within immune and inflammatory categories", subtitle = "A gene can belong to more than one category", caption = capG) +
  theme_pub(10) + theme(legend.position = "bottom"), "I04_gene_classes_by_immune_category", D$f8, 7.4, 4.6) }

# I05 pathway NES scatter
pp <- PW[pi_, ]
if (nrow(pp)) {
  pp$cls <- factor(pp$pathway_class, levels = c(pw_lv, "Not significant in either")); pl5 <- intersect(c(pw_lv, "Not significant in either"), unique(as.character(pp$cls)))
  l5 <- pp[pp$pathway_class == "Shared, directionally concordant", ]; l5 <- head(l5[order(-pmin(abs(l5$T2_gsea_NES), abs(l5$DK_gsea_NES))), ], N_LABEL); l5$lab <- scales::label_wrap(28)(pw_label(l5$pathway))
  lim5 <- max(abs(c(pp$T2_gsea_NES, pp$DK_gsea_NES)), na.rm = TRUE) * 1.05
  if (!is.finite(lim5) || lim5 <= 0) lim5 <- 1
  save_gg(ggplot(pp, aes(T2_gsea_NES, DK_gsea_NES)) + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
    geom_point(aes(fill = cls), shape = 21, size = 2.2, colour = "grey20", stroke = 0.25, alpha = 0.9) + txt_label(l5, aes(label = lab), size = 2.5) +
    scale_fill_manual(values = CLASS_COL, breaks = pl5, name = "Pathway class") + coord_cartesian(xlim = c(-lim5, lim5), ylim = c(-lim5, lim5)) +
    annotate("text", x = -lim5, y = lim5, hjust = 0, vjust = 1, size = 3.2, label = sprintf("Spearman rho = %.2f (n = %d)", ct_nes$rho, ct_nes$n)) +
    labs(x = "T2DM GSEA NES", y = "DKD GSEA NES", title = "Immune and inflammatory pathway concordance", subtitle = "Immune pathways tested by GSEA in both diseases; NES is relative to each dataset's own controls",
         caption = "Pathway class uses all methods (ssGSEA, GSVA, GSEA, ORA) with BH < 0.05; absolute scores are never compared across tissues.") + theme_pub(10),
    "I05_pathway_NES_concordance", D$f8, 7.6, 6.6)
}

# I06 method-level dot matrix of shared concordant immune pathways
if (nrow(sh)) {
  ps <- head(sh[order(sh$best_padj_both), ], N_PATHWAYS_FIG)
  mk <- function(pfx, dis) {
    one <- function(m, sig, dr, tested) data.frame(pathway = ps$key, disease = dis, method = m,
      sig = T_(lgl(sig)), dir = dr, tested = T_(lgl(tested)), stringsAsFactors = FALSE)
    t_ss <- is.finite(ps[[paste0(pfx, "_ss_p")]])
    t_gv <- is.finite(ps[[paste0(pfx, "_gv_p")]])
    t_gs <- is.finite(ps[[paste0(pfx, "_gsea_p")]])
    p_up <- ps[[paste0(pfx, "_ora_up_p")]]; p_dn <- ps[[paste0(pfx, "_ora_down_p")]]; p_all <- ps[[paste0(pfx, "_ora_all_p")]]
    q_up <- ps[[paste0(pfx, "_ora_up_padj")]]; q_dn <- ps[[paste0(pfx, "_ora_down_padj")]]; q_all <- ps[[paste0(pfx, "_ora_all_padj")]]
    t_ora <- is.finite(p_up) | is.finite(p_dn) | is.finite(p_all)
    ora_up <- !is.na(q_up) & q_up < PADJ_CUT
    ora_dn <- !is.na(q_dn) & q_dn < PADJ_CUT
    ora_dir <- ifelse(ora_up & !ora_dn, 1, ifelse(ora_dn & !ora_up, -1, 0))
    rbind(one("ssGSEA", ps[[paste0(pfx, "_sig_ss")]], sign(ps[[paste0(pfx, "_ss_diff")]]), t_ss),
          one("GSVA", ps[[paste0(pfx, "_sig_gv")]], sign(ps[[paste0(pfx, "_gv_diff")]]), t_gv),
          one("GSEA", ps[[paste0(pfx, "_sig_gsea")]], sign(ps[[paste0(pfx, "_gsea_NES")]]), t_gs),
          one("ORA", ps[[paste0(pfx, "_sig_ora")]], ora_dir, t_ora))
  }
  dm <- rbind(mk("T2", "T2DM"), mk("DK", "DKD"))
  # A missing method result is not equivalent to a tested, non-significant result.
  dm$state <- ifelse(!dm$tested, "Not tested", ifelse(!dm$sig, "Not significant",
    ifelse(!is.na(dm$dir) & dm$dir > 0, "Higher / up",
      ifelse(!is.na(dm$dir) & dm$dir < 0, "Lower / down", "Significant, no direction"))))
  dm$state <- factor(dm$state, levels = names(DIR_COL)); dm$method <- factor(dm$method, levels = c("ssGSEA", "GSVA", "GSEA", "ORA"))
  gsva_available_both <- any(!is.na(PW$T2_gv_diff) & !is.na(PW$DK_gv_diff))
  if (!gsva_available_both) dm <- dm[dm$method != "GSVA", ]
  dm$pathway <- factor(dm$pathway, levels = rev(ps$key)); lab6 <- setNames(paste0(ps$collection, ": ", pw_label(ps$pathway)), ps$key)
  save_gg(ggplot(dm, aes(method, pathway, fill = state)) + geom_tile(colour = "white", linewidth = 0.6) + facet_grid(. ~ disease) +
    scale_fill_manual(values = DIR_COL, name = NULL, drop = FALSE) + scale_y_discrete(labels = function(v) scales::label_wrap(62)(unname(lab6[v]))) + scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, title = "Shared, directionally concordant immune and inflammatory pathways", subtitle = sprintf("Top %d by the weaker adjusted p across the two diseases; each tile is one method (BH < %g)", nrow(ps), PADJ_CUT),
         caption = "ORA tile: direction of the DEG list (up/down) in which the pathway is over-represented.") + theme_pub(9) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom"), "I06_shared_pathway_method_matrix", D$f8, 8.6, 2.2 + 0.26 * nrow(ps))
}

# I07 pathway classes by category
d7 <- PWs[PWs$immune_any, ]
if (nrow(d7)) {
  d7 <- as.data.frame(table(category = d7$category, cls = factor(d7$pathway_class, levels = pw_lv)), responseName = "n"); d7$category <- factor(gsub("_", " ", d7$category))
  save_gg(ggplot(d7, aes(n, category, fill = cls)) + geom_col(width = 0.72) + scale_fill_manual(values = CLASS_COL, name = "Pathway class", drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.03))) + labs(x = "Immune/inflammatory pathways", y = NULL, title = "Pathway-level integration by immune category",
    subtitle = "Pathways significant (BH < 0.05) in at least one method in at least one disease", caption = "Category = first matching workflow category (curated panels use their assigned category).") +
    theme_pub(10) + theme(legend.position = "bottom"), "I07_pathway_classes_by_category", D$f8, 7.6, 4.2)
}

# I08 module-pair heatmap
if (!is.null(mpairs)) {
  m8 <- mpairs; m8$l2fe <- log2(m8$fold_enrichment); m8$l2fe[!is.finite(m8$l2fe)] <- NA
  rl <- setNames(paste0(mT$module, ifelse(T_(mT$accepted), " *", "")), mT$module); cl <- setNames(paste0(mD$module, ifelse(T_(mD$accepted), " *", "")), mD$module)
  m8$ry <- factor(rl[m8$T2DM_module], levels = rev(unname(rl))); m8$cx <- factor(cl[m8$DKD_module], levels = unname(cl))
  save_gg(ggplot(m8, aes(cx, ry, fill = l2fe, colour = significant, linewidth = significant)) + geom_tile() + geom_text(aes(label = overlap), size = 3, colour = "black") +
    scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0, limits = c(-2, 2), oob = scales::squish, na.value = "grey90", name = expression(log[2]~"fold enrichment")) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") + scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.3), guide = "none") +
    scale_x_discrete(position = "top") + labs(x = "DKD modules (FDR-associated)", y = "T2DM modules (FDR-associated)", title = "Gene overlap between disease-associated WGCNA modules",
    subtitle = "Numbers: shared genes; black border: BH < 0.05; * accepted immune-enriched, not-unstable module", caption = "Module colour names are labels only and are not equivalent between the two networks; background = genes present in both networks.") +
    theme_pub(10) + theme(axis.line = element_blank(), axis.ticks = element_blank()), "I08_module_pair_overlap_heatmap", D$f8, 3.2 + 0.7 * nrow(mD), 2.6 + 0.5 * nrow(mT))
}

# I09 module class by gene class
d9 <- as.data.frame(table(module_class = G$module_class[inNet], cls = factor(G$gene_class[inNet], levels = gc_levels)), responseName = "n")
d9 <- d9[!d9$cls %in% c("Not significant in either"), ]
d9$module_class <- factor(d9$module_class, levels = rev(c("Immune module in both", "Immune module in T2DM only", "Immune module in DKD only", "Disease-associated immune module, not accepted for gene support", "Disease-associated module, not immune-enriched", "Not in a disease-associated module")))
save_gg(ggplot(d9, aes(n, module_class, fill = cls)) + geom_col(width = 0.72) + scale_fill_manual(values = CLASS_COL, name = "DEG class", breaks = lv1) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03)), labels = scales::comma) + scale_y_discrete(labels = scales::label_wrap(30)) +
  labs(x = "Genes present in both networks", y = NULL, title = "WGCNA-supported integration: module class by DEG class",
       subtitle = sprintf("Immune module = FDR-associated, immune-enriched, not-unstable module with gene kME >= %.2f", MODULE_KME_MIN), caption = "Both networks are exploratory; the DKD network uses 30 advanced-DKD/control samples. Module support is not validation.") +
  theme_pub(10) + theme(legend.position = "bottom"), "I09_module_class_by_gene_class", D$f8, 8, 4.4)

# ---- 8. Stage 9: omics-only candidate prioritization -------------------------------
# Candidate eligibility and all ranks are computed only from the upstream statistical/network outputs.
logmsg("Stage 9: omics-only candidate prioritization")
tT <- G$T2_tier; tD <- G$DK_tier; t2T <- tT %in% "Tier 2"; t2D <- tD %in% "Tier 2"
t12T <- tT %in% c("Tier 1", "Tier 2"); t12D <- tD %in% c("Tier 1", "Tier 2")
gcl <- G$gene_class; imm <- G$immune_any
cc <- rep(NA_character_, nrow(G))
cc[imm & gcl == "Shared, concordant" & t2T & t2D] <- "1 Shared core"
cc[is.na(cc) & imm & gcl == "Shared, concordant"] <- "2 Shared concordant"
cc[is.na(cc) & G$module_class == "Immune module in both" & gcl != "Shared, discordant"] <- "3 Shared module-supported"
cc[is.na(cc) & imm & gcl == "Partially supported" & ((G$T2_deg & t2T) | (G$DK_deg & t2D))] <- "4 Partially supported"
cc[is.na(cc) & imm & gcl == "Shared, discordant" & t12T & t12D] <- "5 Shared discordant"
cc[is.na(cc) & gcl == "T2DM-only significant (direction not shared)" & t2T] <- "6 T2DM-only significant (Tier 2)"
cc[is.na(cc) & gcl == "DKD-only significant (direction not shared)" & t2D] <- "7 DKD-only significant (Tier 2)"
cc[is.na(cc) & (tT %in% "Tier 3" | tD %in% "Tier 3")] <- "8 Network-supported only (Tier 3)"
G$candidate_class <- sub("^[0-9] ", "", cc)
C <- G[!is.na(cc), , drop = FALSE]
logmsg(sprintf("Eligible omics candidates: %d", nrow(C)))

sensitivity_evaluable_both <- C$T2_deg & C$T2_immune & C$DK_deg & C$DK_immune
sensitivity_flags_available_both <- !is.na(C$T2_sens_core) & !is.na(C$DK_sens_core)
sensitivity_concordant_both <- rep(NA, nrow(C))
sensitivity_joint_evaluable <- sensitivity_evaluable_both & sensitivity_flags_available_both
sensitivity_concordant_both[sensitivity_joint_evaluable] <- C$T2_sens_core[sensitivity_joint_evaluable] & C$DK_sens_core[sensitivity_joint_evaluable]
# Keep sensitivity concordance as a diagnostic field only. The DKD sample-title suffix has
# undocumented meaning and T2DM/DKD sensitivity designs differ; it must not filter or rank targets.
C$sensitivity_concordant_both_diagnostic <- sensitivity_concordant_both
tx <- data.frame(`DEG in T2DM` = C$T2_deg, `DEG in DKD` = C$DK_deg, `Concordant direction` = C$gene_class == "Shared, concordant",
                 `|log2FC| >= 0.58 in both` = C$T2_deg_strict & C$DK_deg_strict, check.names = FALSE)
pn <- data.frame(`T2DM pathway support` = T_(C$T2_n_pw > 0), `DKD pathway support` = T_(C$DK_n_pw > 0), `T2DM immune module` = C$T2_mod_ok, `DKD immune module` = C$DK_mod_ok,
                 `T2DM hub` = C$T2_hub, `DKD hub` = C$DK_hub, `Shared concordant pathway` = C$in_shared_pathway, check.names = FALSE)
C$transcriptomic_n <- rowSums(tx, na.rm = TRUE)
C$pathway_network_n <- rowSums(pn, na.rm = TRUE)
C$domains_supported <- as.integer(C$transcriptomic_n > 0) + as.integer(C$pathway_network_n > 0)
C$max_padj <- pmax(ifelse(is.na(C$T2_padj), Inf, C$T2_padj), ifelse(is.na(C$DK_padj), Inf, C$DK_padj))
C$max_padj[is.infinite(C$max_padj)] <- NA_real_
C$minimum_absolute_log2FC <- pmin(abs(C$T2_log2FC), abs(C$DK_log2FC), na.rm = TRUE)
C$minimum_absolute_log2FC[!is.finite(C$minimum_absolute_log2FC)] <- NA_real_
C$omics_evidence_score <- C$transcriptomic_n + C$pathway_network_n

# Strict primary/priority status is an OMICS convergence rule only. Sensitivity flags are diagnostic, not gating/ranking criteria.
primary_eligibility <- T_(C$immune_any) &
  T_(C$gene_class == "Shared, concordant") & T_(C$T2_deg) & T_(C$DK_deg) &
  T_(C$T2_tier == "Tier 2") & T_(C$DK_tier == "Tier 2") &
  T_(C$T2_deg_strict) & T_(C$DK_deg_strict) &
  T_(C$T2_n_pw > 0) & T_(C$DK_n_pw > 0) &
  T_(C$T2_mod_ok) & T_(C$DK_mod_ok) & T_(C$T2_hub) & T_(C$DK_hub) & T_(C$in_shared_pathway)
C$primary_target_eligible <- primary_eligibility
C$target_confidence_tier <- ifelse(C$primary_target_eligible,
  "Omics Tier 1: strict convergent-omics candidate",
  ifelse(T_(C$gene_class == "Shared, concordant") & T_(C$T2_deg) & T_(C$DK_deg),
    "Omics Tier 2: shared concordant transcriptomic candidate",
    ifelse(C$gene_class %in% c("T2DM-only significant (direction not shared)", "DKD-only significant (direction not shared)", "Shared, discordant", "Shared, direction unclear", "Partially supported"),
      "Omics Tier 3: partial, disease-context or direction-conflicting candidate",
      "Omics Tier 4: network-supported candidate")))

# Omics-only ordering: strict eligibility, omics evidence count, transcriptomic/pathway-network counts,
# adjusted p-value, minimum absolute effect, then symbol.
ordc <- order(!C$primary_target_eligible, -C$omics_evidence_score, -C$transcriptomic_n,
              -C$pathway_network_n, ifelse(is.na(C$max_padj), Inf, C$max_padj),
              -C$minimum_absolute_log2FC, C$symbol, na.last = TRUE)
C <- C[ordc, , drop = FALSE]; tx <- tx[ordc, , drop = FALSE]; pn <- pn[ordc, , drop = FALSE]
cand <- data.frame(rank = seq_len(nrow(C)), symbol = C$symbol,
                   gene_name = ifelse(is.na(C$T2_gene_name) | C$T2_gene_name == "", C$DK_gene_name, C$T2_gene_name),
                   candidate_class = C$candidate_class, target_confidence_tier = C$target_confidence_tier,
                   primary_target_eligible = C$primary_target_eligible, target_evidence_score = C$omics_evidence_score,
                   sensitivity_concordant_both_diagnostic = C$sensitivity_concordant_both_diagnostic,
                   cross_disease_gene_class = C$gene_class, direction_detail = C$direction_detail,
                   T2DM_log2FC = C$T2_log2FC, T2DM_padj = C$T2_padj, T2DM_tier = C$T2_tier,
                   DKD_log2FC = C$DK_log2FC, DKD_padj = C$DK_padj, DKD_tier = C$DK_tier,
                   minimum_absolute_log2FC = C$minimum_absolute_log2FC, weaker_adjusted_p = C$max_padj,
                   T2DM_module = C$T2_module, T2DM_kME = C$T2_kME, DKD_module = C$DK_module, DKD_kME = C$DK_kME,
                   module_class = C$module_class, module_pair_direction = C$module_pair_direction,
                   immune_categories = C$immune_cats_any, immune_panels = C$panels_any,
                   transcriptomic_items = C$transcriptomic_n, pathway_network_items = C$pathway_network_n,
                   domains_supported = C$domains_supported, stringsAsFactors = FALSE)
cand <- cbind(cand, tx, pn)
wcsv(cand, D$t9, "candidates_all_eligible.csv")
high_conf <- cand[cand$primary_target_eligible %in% TRUE, , drop = FALSE]
wcsv(high_conf, D$t9, "high_confidence_omics_candidates_all.csv")

# All strict omics candidates are retained as primary computational targets.
primary_targets <- high_conf
wcsv(primary_targets, D$t9, "omics_strict_targets_all.csv")
top <- head(cand, TOP_N_CANDIDATES)
wcsv(top, D$t9, sprintf("candidates_top%d.csv", TOP_N_CANDIDATES))
secondary <- cand[!(cand$primary_target_eligible %in% TRUE), , drop = FALSE]
secondary$secondary_rank <- seq_len(nrow(secondary))
wcsv(secondary, D$t9, "candidates_secondary_evidence_ranked.csv")
class_rep_list <- lapply(names(CAND_COL), function(cls) {
  z <- secondary[secondary$candidate_class == cls, , drop = FALSE]
  if (!nrow(z)) return(NULL)
  z <- z[order(-z$target_evidence_score, ifelse(is.na(z$weaker_adjusted_p), Inf, z$weaker_adjusted_p),
               -z$minimum_absolute_log2FC, z$symbol, na.last = TRUE), , drop = FALSE]
  z <- head(z, 5L); z$class_representative_rank <- seq_len(nrow(z)); z
})
class_rep_list <- Filter(Negate(is.null), class_rep_list)
class_representatives <- if (length(class_rep_list)) do.call(rbind, class_rep_list) else secondary[FALSE, , drop = FALSE]
wcsv(class_representatives, D$t9, "candidate_class_secondary_representatives.csv")
wcsv(as.data.frame(table(candidate_class = factor(cand$candidate_class, levels = names(CAND_COL))), responseName = "n_genes"), D$t9, "candidate_class_summary.csv")
wcsv(as.data.frame(table(target_confidence_tier = factor(cand$target_confidence_tier,
  levels = c("Omics Tier 1: strict convergent-omics candidate", "Omics Tier 2: shared concordant transcriptomic candidate",
             "Omics Tier 3: partial, disease-context or direction-conflicting candidate", "Omics Tier 4: network-supported candidate"))),
  responseName = "n_genes"), D$t9, "omics_confidence_tier_summary.csv")
if (nrow(high_conf) == 0) logmsg("WARNING: no candidate passed the strict convergent-omics rule; omics_strict_targets_all.csv will be empty, but the all-candidate ranking still runs.")
logmsg(sprintf("Omics-ranked candidates: %d; strict convergent-omics candidates: %d; top-N list: %d", nrow(cand), nrow(high_conf), nrow(top)))

# Significant candidate-to-pathway relationships for strict OMICS-only targets.
# A row is retained only when (i) the pathway is FDR-significant by at least one method in a disease
# and (ii) this candidate has direction-aware significant GSEA leading-edge or directional-ORA
# evidence for that same pathway in that same disease. Thus, neither non-significant pathways nor
# mere GMT membership without significant gene-level support are exported here.
if (!all(file.exists(gm_t))) stop("Cannot produce complete candidate pathway membership: one or more T2DM GMT files are missing.")
read_gmt_membership <- function(f) {
  lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
  lines <- lines[nzchar(trimws(lines))]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  if (!length(fields) || any(lengths(fields) < 3L)) stop("Malformed or empty GMT file: ", f)
  path <- vapply(fields, function(z) trimws(z[[1L]]), character(1))
  genes <- lapply(fields, function(z) {
    g <- trimws(z[-c(1L, 2L)])
    sort(unique(g[!is.na(g) & nzchar(g)]), method = "radix")
  })
  names(genes) <- path
  genes
}
mem_list <- list(); mi <- 0L
for (gmt_name in GMT_NAMES) {
  gmt_file <- file.path(PT$gmt, gmt_name)
  collection_name <- sub("\\.gmt$", "", gmt_name)
  sets <- read_gmt_membership(gmt_file)
  for (path_name in names(sets)) {
    hit_genes <- intersect(sets[[path_name]], primary_targets$symbol)
    if (!length(hit_genes)) next
    mi <- mi + 1L
    mem_list[[mi]] <- data.frame(symbol = hit_genes, collection = collection_name, pathway = path_name,
      pathway_id = paste(collection_name, path_name, sep = "::"), n_genes_in_GMT_pathway = length(sets[[path_name]]),
      key = paste(collection_name, path_name, sep = "\t"), stringsAsFactors = FALSE)
  }
}
if (!mi) {
  complete_membership <- data.frame(symbol=character(), collection=character(), pathway=character(), pathway_id=character(),
                                    n_genes_in_GMT_pathway=integer(), key=character(), stringsAsFactors=FALSE)
} else {
  complete_membership <- unique(do.call(rbind, mem_list))
}
# Add strict-omics-target annotations and pathway-level disease statistics.
gene_meta_cols <- c("symbol", "gene_name", "candidate_class", "target_confidence_tier", "primary_target_eligible", "rank", "target_evidence_score")
gene_meta <- primary_targets[, gene_meta_cols, drop = FALSE]
complete_membership <- merge(complete_membership, gene_meta, by = "symbol", all.x = TRUE, sort = FALSE)
path_meta_cols <- intersect(c("key", "immune_any", "category", "pathway_class", "T2_tested", "DK_tested",
  "T2_sig_any", "DK_sig_any", "T2_n_methods_sig", "DK_n_methods_sig", "T2_min_padj", "DK_min_padj",
  "T2_gsea_NES", "T2_gsea_p", "T2_gsea_padj", "T2_dir", "DK_gsea_NES", "DK_gsea_p", "DK_gsea_padj", "DK_dir"), names(PW))
path_meta <- PW[, path_meta_cols, drop = FALSE]
path_meta <- path_meta[!duplicated(path_meta$key), , drop = FALSE]
rename_meta <- c(immune_any="pathway_immune_related", category="pathway_immune_category", pathway_class="integrated_pathway_class",
  T2_tested="T2DM_pathway_tested", DK_tested="DKD_pathway_tested", T2_sig_any="T2DM_pathway_significant_any_method",
  DK_sig_any="DKD_pathway_significant_any_method", T2_n_methods_sig="T2DM_n_methods_FDR05", DK_n_methods_sig="DKD_n_methods_FDR05",
  T2_min_padj="T2DM_best_pathway_adjusted_p", DK_min_padj="DKD_best_pathway_adjusted_p",
  T2_gsea_NES="T2DM_GSEA_NES", T2_gsea_p="T2DM_GSEA_p", T2_gsea_padj="T2DM_GSEA_padj", T2_dir="T2DM_integrated_direction",
  DK_gsea_NES="DKD_GSEA_NES", DK_gsea_p="DKD_GSEA_p", DK_gsea_padj="DKD_GSEA_padj", DK_dir="DKD_integrated_direction")
for (old_nm in names(rename_meta)) if (old_nm %in% names(path_meta)) names(path_meta)[names(path_meta) == old_nm] <- unname(rename_meta[old_nm])
complete_membership <- merge(complete_membership, path_meta, by = "key", all.x = TRUE, sort = FALSE)

# Recompute direction-aware GSEA-leading-edge / directional-ORA gene support only for significant pathways.
support_T_dir_all <- extract_directional_pathway_genes(PT, PW[T_(PW$T2_sig_any), , drop = FALSE], "T2_dir", "T2DM")
support_D_dir_all <- extract_directional_pathway_genes(PD, PW[T_(PW$DK_sig_any), , drop = FALSE], "DK_dir", "DKD")
collapse_gene_path_support <- function(x, methods_col, flag_col) {
  if (!nrow(x)) {
    z <- data.frame(symbol = character(), key = character(), stringsAsFactors = FALSE)
    z[[methods_col]] <- character(0); z[[flag_col]] <- logical(0); return(z)
  }
  x$symbol <- trimws(as.character(x$gene)); x$key <- as.character(x$key)
  x <- unique(x[, c("symbol", "key", "method"), drop = FALSE])
  z <- aggregate(method ~ symbol + key, data = x, FUN = function(v) paste(sort(unique(v)), collapse = ";"))
  names(z)[names(z) == "method"] <- methods_col
  z[[flag_col]] <- TRUE
  z
}
sgT <- collapse_gene_path_support(support_T_dir_all, "T2DM_gene_level_directional_support_methods", "T2DM_gene_level_directional_support")
sgD <- collapse_gene_path_support(support_D_dir_all, "DKD_gene_level_directional_support_methods", "DKD_gene_level_directional_support")
complete_membership <- merge(complete_membership, sgT, by = c("symbol", "key"), all.x = TRUE, sort = FALSE)
complete_membership <- merge(complete_membership, sgD, by = c("symbol", "key"), all.x = TRUE, sort = FALSE)
complete_membership$T2DM_gene_level_directional_support[is.na(complete_membership$T2DM_gene_level_directional_support)] <- FALSE
complete_membership$DKD_gene_level_directional_support[is.na(complete_membership$DKD_gene_level_directional_support)] <- FALSE
complete_membership$significant_T2DM_gene_pathway_relationship <- T_(complete_membership$T2DM_pathway_significant_any_method) & T_(complete_membership$T2DM_gene_level_directional_support)
complete_membership$significant_DKD_gene_pathway_relationship <- T_(complete_membership$DKD_pathway_significant_any_method) & T_(complete_membership$DKD_gene_level_directional_support)
complete_membership$gene_level_directional_support_class <- ifelse(complete_membership$significant_T2DM_gene_pathway_relationship & complete_membership$significant_DKD_gene_pathway_relationship, "Significant in both diseases",
  ifelse(complete_membership$significant_T2DM_gene_pathway_relationship, "Significant in T2DM only", "Significant in DKD only"))
complete_membership <- complete_membership[complete_membership$significant_T2DM_gene_pathway_relationship | complete_membership$significant_DKD_gene_pathway_relationship, , drop = FALSE]
complete_membership$pathway_result_record_present <- !is.na(complete_membership$integrated_pathway_class)
complete_membership$significance_rule <- "BH-adjusted pathway p < 0.05 in the same disease AND significant direction-aware GSEA leading-edge or directional ORA gene-level support in that disease"
complete_membership <- complete_membership[order(match(complete_membership$symbol, primary_targets$symbol), complete_membership$collection, complete_membership$pathway), , drop = FALSE]
wcsv(complete_membership, D$t9, "candidate_pathway_membership.csv")

# Per-candidate summary for significant gene-pathway relationships only.
member_summary <- data.frame(symbol = primary_targets$symbol, stringsAsFactors = FALSE)
count_membership <- function(flag, out_name) {
  if (!nrow(complete_membership)) return(data.frame(symbol = character(), value = integer(), stringsAsFactors = FALSE))
  z <- aggregate(as.integer(flag), by = list(symbol = complete_membership$symbol), FUN = sum, na.rm = TRUE)
  names(z) <- c("symbol", out_name); z
}
member_n <- if (nrow(complete_membership)) aggregate(pathway_id ~ symbol, data = complete_membership, FUN = function(x) length(unique(x))) else data.frame(symbol=character(), pathway_id=integer())
names(member_n)[2] <- "n_significant_gene_pathway_relationships_pathways"
member_summary <- merge(member_summary, member_n, by = "symbol", all.x = TRUE, sort = FALSE)
member_summary$n_significant_gene_pathway_relationships_pathways[is.na(member_summary$n_significant_gene_pathway_relationships_pathways)] <- 0L
for (spec in list(
  list(flag = complete_membership$significant_T2DM_gene_pathway_relationship %in% TRUE, name = "n_significant_T2DM_gene_pathway_relationships"),
  list(flag = complete_membership$significant_DKD_gene_pathway_relationship %in% TRUE, name = "n_significant_DKD_gene_pathway_relationships"),
  list(flag = complete_membership$significant_T2DM_gene_pathway_relationship %in% TRUE & complete_membership$significant_DKD_gene_pathway_relationship %in% TRUE, name = "n_significant_gene_pathway_relationships_both_diseases")
)) {
  ss <- count_membership(spec$flag, spec$name)
  if ("value" %in% names(ss)) names(ss)[names(ss) == "value"] <- spec$name
  member_summary <- merge(member_summary, ss, by = "symbol", all.x = TRUE, sort = FALSE)
  member_summary[[spec$name]][is.na(member_summary[[spec$name]])] <- 0L
}
member_summary <- merge(member_summary, gene_meta, by = "symbol", all.x = TRUE, sort = FALSE)
wcsv(member_summary, D$t9, "candidate_pathway_membership_summary_by_gene.csv")
writeLines(c(
  "candidate_pathway_membership.csv contains significant candidate-to-pathway relationships for strict omics-only targets.",
  "A row is included only if the pathway has BH-adjusted p < 0.05 by at least one accepted pathway method in the same disease AND the candidate has direction-aware significant GSEA leading-edge or directional ORA gene-level support in that disease.",
  "No pathway rows without significant gene-level support are exported. Non-significant pathways are excluded from this file.",
  "Pathway statistics remain disease-specific; the T2DM islet and DKD kidney expression matrices were never merged.",
  "candidate_pathway_membership_figure_subset.csv is the smaller subset rendered in the evidence figure."
), file.path(D$t9, "candidate_pathway_membership_README.txt"))

# Compact figure-only subset (the full pathway membership database has already been written).
pw_sel <- head(sh[order(sh$best_padj_both), ], N_PATHWAYS_FIG); cm <- NULL
tg <- head(top$symbol, N_HEAT_GENES)
if (nrow(pw_sel) && length(tg)) {
  pathway_id <- paste(pw_sel$collection, pw_sel$pathway, sep = "::")
  cm <- do.call(rbind, lapply(seq_len(nrow(pw_sel)), function(i) {
    k <- pw_sel$key[i]
    # The figure/table claim is specifically GSEA leading-edge or directional ORA overlap.
    inT <- tg %in% support_T_dir$gene[support_T_dir$key == k]
    inD <- tg %in% support_D_dir$gene[support_D_dir$key == k]
    data.frame(symbol = tg, pathway_id = pathway_id[i], pathway = pw_sel$pathway[i], collection = pw_sel$collection[i],
               support = ifelse(inT & inD, "Both diseases", ifelse(inT, "T2DM only", ifelse(inD, "DKD only", NA))), stringsAsFactors = FALSE)
  }))
  cm <- cm[!is.na(cm$support), ]
  if (nrow(cm)) wcsv(cm, D$t9, "candidate_pathway_membership_figure_subset.csv")
}
if (is.null(cm) || !nrow(cm)) {
  wcsv(data.frame(symbol=character(), pathway_id=character(), pathway=character(), collection=character(), support=character(), stringsAsFactors=FALSE),
       D$t9, "candidate_pathway_membership_figure_subset.csv")
}

# ---- 9. Stage 9: optional PPI analysis -----------------------------------------------------------
get_ppi <- function(genes) {
  edges <- NULL
  if (PPI_MODE %in% c("auto", "file") && !is.null(STRING_FILE) && file.exists(STRING_FILE)) {
    x <- read.delim(STRING_FILE, check.names = FALSE, stringsAsFactors = FALSE); names(x) <- sub("^#", "", names(x))
    a <- intersect(c("node1", "preferredName_A"), names(x))[1]; b <- intersect(c("node2", "preferredName_B"), names(x))[1]; s <- intersect(c("combined_score", "score"), names(x))[1]
    if (!is.na(a) && !is.na(b) && !is.na(s)) {
      sc <- suppressWarnings(as.numeric(x[[s]]))
      if (!any(is.finite(sc))) stop("STRING_FILE contains no valid numeric interaction scores: ", STRING_FILE)
      if (max(sc, na.rm = TRUE) <= 1) sc <- sc * 1000
      edges <- data.frame(from = x[[a]], to = x[[b]], score = sc, stringsAsFactors = FALSE)
      logmsg("PPI edges read from file: ", STRING_FILE)
    } else {
      msg <- "STRING_FILE lacks a supported endpoint/score schema (node1/node2 or preferredName_A/preferredName_B plus combined_score/score)."
      if (PPI_MODE == "file") stop(msg)
      logmsg(msg, " Trying STRINGdb fallback because PPI_MODE='auto'.")
    }
  }
  if (is.null(edges) && PPI_MODE %in% c("auto", "stringdb")) {
    if (!requireNamespace("STRINGdb", quietly = TRUE)) logmsg("STRINGdb package not installed; PPI via STRINGdb skipped")
    else edges <- tryCatch({
      cache <- file.path(D$logs, "stringdb_cache"); dir.create(cache, showWarnings = FALSE)
      sdb <- STRINGdb::STRINGdb$new(version = STRING_VERSION, species = 9606, score_threshold = STRING_SCORE, network_type = "full", input_directory = cache)
      mp <- sdb$map(data.frame(gene = genes, stringsAsFactors = FALSE), "gene", removeUnmappedRows = TRUE)
      it <- sdb$get_interactions(mp$STRING_id); id2g <- setNames(mp$gene, mp$STRING_id)
      data.frame(from = unname(id2g[it$from]), to = unname(id2g[it$to]), score = it$combined_score, stringsAsFactors = FALSE)
    }, error = function(e) { logmsg("STRINGdb query failed (", conditionMessage(e), "); PPI skipped"); NULL })
  }
  if (is.null(edges)) return(NULL)
  edges$from <- trimws(as.character(edges$from)); edges$to <- trimws(as.character(edges$to))
  edges$score <- suppressWarnings(as.numeric(edges$score))
  keep <- !is.na(edges$from) & nzchar(edges$from) & !is.na(edges$to) & nzchar(edges$to) & edges$from != edges$to &
    is.finite(edges$score) & edges$score >= STRING_SCORE & edges$score <= 1000 & edges$from %in% genes & edges$to %in% genes
  edges <- edges[keep, , drop = FALSE]
  edges <- edges[order(-edges$score), , drop = FALSE]
  edges <- edges[!duplicated(paste(pmin(edges$from, edges$to), pmax(edges$from, edges$to))), , drop = FALSE]
  edges
}
# PPI input size follows N_PPI_GENES independently of TOP_N_CANDIDATES.
ppi_genes <- head(primary_targets$symbol, N_PPI_GENES); ppi <- NULL
if (!length(ppi_genes)) {
  logmsg("No eligible candidates; PPI analysis skipped")
} else if (PPI_MODE != "none" && has_igraph) {
  ppi <- get_ppi(ppi_genes)
} else if (!has_igraph && PPI_MODE != "none") {
  logmsg("igraph not installed; PPI analysis skipped")
}
g_ppi <- NULL
if (!is.null(ppi) && nrow(ppi)) {
  g_ppi <- igraph::graph_from_data_frame(ppi, directed = FALSE, vertices = data.frame(name = ppi_genes, stringsAsFactors = FALSE))
  igraph::E(g_ppi)$weight <- ppi$score / 1000
  deg <- igraph::degree(g_ppi)
  # STRING combined scores are interaction-confidence strengths, not path lengths.
  # Use unweighted betweenness/closeness; use confidence as a positive edge strength
  # only for Louvain community detection.
  btw <- igraph::betweenness(g_ppi, normalized = TRUE, weights = NA)
  clo <- suppressWarnings(igraph::closeness(g_ppi, normalized = TRUE, weights = NA))
  set.seed(42); comm <- igraph::cluster_louvain(g_ppi, weights = igraph::E(g_ppi)$weight)
  nodes <- data.frame(symbol = igraph::V(g_ppi)$name, degree = as.integer(deg), betweenness = btw, closeness = clo, community = as.integer(igraph::membership(comm)), stringsAsFactors = FALSE)
  nodes$candidate_class <- cand$candidate_class[match(nodes$symbol, cand$symbol)]
  nodes$candidate_rank <- cand$rank[match(nodes$symbol, cand$symbol)]
  nodes$primary_target_rank <- primary_targets$rank[match(nodes$symbol, primary_targets$symbol)]
  nodes <- nodes[order(-nodes$degree, -nodes$betweenness), ]
  wcsv(ppi, D$t9, "ppi_edges.csv"); wcsv(nodes, D$t9, "ppi_nodes_centrality.csv")
  wcsv(data.frame(n_input_genes = length(ppi_genes), n_nodes_with_edges = sum(nodes$degree > 0), n_edges = nrow(ppi), density = igraph::edge_density(g_ppi),
                  n_components = igraph::components(g_ppi)$no, n_communities = length(unique(igraph::membership(comm))), min_combined_score = STRING_SCORE, string_version = STRING_VERSION), D$t9, "ppi_summary.csv")
  logmsg(sprintf("PPI: %d candidates, %d edges (score >= %d); PPI centrality is supporting information only", length(ppi_genes), nrow(ppi), STRING_SCORE))
} else if (PPI_MODE != "none") logmsg("No PPI edges available (no STRING file, STRINGdb unavailable/offline, or no edges): PPI step skipped")

# ---- 10. Stage 9 figures --------------------------------------------------------------------------
logmsg("Writing Stage 9 figures")
capC <- "Omics-only ranking: candidate eligibility and order use only cross-disease statistical, pathway and network evidence."
capClass <- "All eligible candidates are shown by descriptive evidence class. Class labels are not the ranking criterion; strict omics convergence is flagged separately."

# I10 candidate class counts
d10 <- as.data.frame(table(cls = factor(cand$candidate_class, levels = rev(names(CAND_COL)))), responseName = "n")
save_gg(ggplot(d10, aes(n, cls, fill = cls)) + geom_col(width = 0.7) + geom_text(aes(label = n), hjust = -0.2, size = 3.3) + scale_fill_manual(values = CAND_COL, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) + labs(x = "Genes", y = NULL, title = "Candidate classes", subtitle = "Rule-based classes from cross-disease gene, pathway and module evidence", caption = capClass) + theme_pub(10),
  "I10_candidate_class_counts", D$f9, 7, 3.6)

# I11 evidence matrix of top candidates
nh <- min(N_HEAT_GENES, nrow(top))
if (nh > 0) {
  top_symbols_for_figure <- head(top$symbol, nh)
  idx <- match(top_symbols_for_figure, C$symbol)
  idx <- idx[!is.na(idx)]
  nh <- length(idx)
  lv <- rev(C$symbol[idx])
  ev <- do.call(rbind, c(lapply(names(tx), function(n) data.frame(symbol = C$symbol[idx], item = n, domain = "Transcriptomic", present = tx[[n]][idx], stringsAsFactors = FALSE)),
                         lapply(names(pn), function(n) data.frame(symbol = C$symbol[idx], item = n, domain = "Pathway and network", present = pn[[n]][idx], stringsAsFactors = FALSE))))
  ev$symbol <- factor(ev$symbol, levels = lv); ev$item <- factor(ev$item, levels = unique(ev$item)); ev$domain <- factor(ev$domain, levels = names(DOM_COL))
  ev$fill <- ifelse(is.na(ev$present), "Not evaluated", ifelse(ev$present, as.character(ev$domain), "Absent"))
  strip <- data.frame(symbol = factor(C$symbol[idx], levels = lv), cls = factor(C$candidate_class[idx], levels = names(CAND_COL)))
  pa <- ggplot(strip, aes("class", symbol, fill = cls)) + geom_tile(colour = "white", linewidth = 0.5) + scale_fill_manual(values = CAND_COL, name = "Candidate class", drop = TRUE) +
    scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + theme_pub(9) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(), legend.position = "bottom") +
    guides(fill = guide_legend(ncol = 2))
  pb <- ggplot(ev, aes(item, symbol, fill = fill)) + geom_tile(colour = "white", linewidth = 0.5) + facet_grid(. ~ domain, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = c(DOM_COL, Absent = "grey93", `Not evaluated` = "grey75"), breaks = c(names(DOM_COL), "Not evaluated"), name = "Evidence domain") + scale_x_discrete(position = "top", labels = scales::label_wrap(11)) +
    labs(x = NULL, y = NULL) + theme_pub(9) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(), axis.text.x = element_text(size = 6.8), legend.position = "bottom")
  lf <- rbind(data.frame(symbol = C$symbol[idx], disease = "T2DM", lfc = C$T2_log2FC[idx]), data.frame(symbol = C$symbol[idx], disease = "DKD", lfc = C$DK_log2FC[idx]))
  lf$symbol <- factor(lf$symbol, levels = lv); lf$disease <- factor(lf$disease, levels = c("T2DM", "DKD"))
  pc <- ggplot(lf, aes(disease, symbol, fill = lfc)) + geom_tile(colour = "white", linewidth = 0.5) + geom_text(aes(label = ifelse(is.na(lfc), "", sprintf("%.1f", lfc))), size = 2.4) +
    scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0, limits = c(-3, 3), oob = scales::squish, na.value = "grey93", name = expression(log[2]~"FC")) +
    scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + theme_pub(9) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(), legend.position = "bottom")
  save_gg(pa + pb + pc + plot_layout(widths = c(0.07, 1, 0.2), guides = "collect") + plot_annotation(title = sprintf("Evidence matrix of the top %d candidates", nh),
    subtitle = "Coloured tile = omics/network evidence present; log2 fold change from each disease's primary contrast", caption = capC, theme = theme_pub(10)), "I11_candidate_evidence_matrix", D$f9, 12, 3.0 + 0.2 * nh)
}

# I12 candidate x pathway membership
if (!is.null(cm) && nrow(cm)) {
  cm$symbol <- factor(cm$symbol, levels = rev(tg))
  pathway_id <- paste(pw_sel$collection, pw_sel$pathway, sep = "::")
  lab12 <- setNames(paste0(pw_sel$collection, ": ", pw_label(pw_sel$pathway)), pathway_id)
  cm$pathway_id <- factor(cm$pathway_id, levels = pathway_id); cm$support <- factor(cm$support, levels = names(SUP_COL))
  save_gg(ggplot(cm, aes(pathway_id, symbol, fill = support)) + geom_tile(colour = "white", linewidth = 0.4) + scale_fill_manual(values = SUP_COL, name = "Pathway support") +
    scale_x_discrete(labels = function(v) scales::label_wrap(40)(unname(lab12[v])), position = "top") + scale_y_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL, title = "Candidate genes in shared, directionally concordant immune pathways", subtitle = "Tile: FDR-significant GSEA leading edge with matching NES direction or FDR-significant ORA Up/Down overlap matching the integrated pathway direction in that disease", caption = capC) +
    theme_pub(9) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 45, hjust = 0, size = 6.5), legend.position = "bottom"),
    "I12_candidate_pathway_membership", D$f9, 4 + 0.32 * nrow(pw_sel), 3 + 0.2 * length(tg))
}

# I13 PPI network
if (!is.null(g_ppi)) {
  set.seed(42); lay <- igraph::layout_with_fr(g_ppi, niter = 1000)
  nd <- data.frame(symbol = igraph::V(g_ppi)$name, x = lay[, 1], y = lay[, 2], stringsAsFactors = FALSE)
  nd <- merge(nd, nodes[, c("symbol", "degree", "betweenness", "community", "candidate_class")], by = "symbol"); nd$cls <- factor(nd$candidate_class, levels = names(CAND_COL))
  ed <- merge(merge(ppi, nd[, c("symbol", "x", "y")], by.x = "from", by.y = "symbol"), nd[, c("symbol", "x", "y")], by.x = "to", by.y = "symbol", suffixes = c("_from", "_to"))
  nd_c <- nd[nd$degree > 0, ]
  pnet <- ggplot() + geom_segment(data = ed, aes(x = x_from, y = y_from, xend = x_to, yend = y_to, linewidth = score), colour = "grey55", alpha = 0.6) +
    geom_point(data = nd_c, aes(x, y, fill = cls, size = degree), shape = 21, colour = "black", stroke = 0.4) + txt_label(nd_c, aes(x, y, label = symbol), size = 2.7) +
    scale_fill_manual(values = CAND_COL, drop = TRUE, name = "Candidate class") + scale_size_area(max_size = 9, name = "Degree") + scale_linewidth_continuous(range = c(0.2, 1.4), name = "STRING score") +
    guides(fill = guide_legend(override.aes = list(size = 4))) + theme_void(base_size = 10, base_family = FONT) + theme(legend.position = "right")
  tb <- head(nodes[nodes$degree > 0, ], 15); tb$symbol <- factor(tb$symbol, levels = rev(tb$symbol)); tb$cls <- factor(tb$candidate_class, levels = names(CAND_COL))
  pbar <- ggplot(tb, aes(degree, symbol, fill = cls)) + geom_col(width = 0.7) + scale_fill_manual(values = CAND_COL, guide = "none") + labs(x = "Degree", y = NULL, title = "Top connected candidates") + theme_pub(9)
  save_gg(pnet + pbar + plot_layout(widths = c(2.3, 1)) + plot_annotation(tag_levels = "A", title = "STRING protein-protein interactions among prioritized candidates",
    subtitle = sprintf("Combined score >= %d; node colour = candidate class, node size = degree", STRING_SCORE),
    caption = "PPI centrality is supporting network information, not evidence of therapeutic importance.", theme = theme_pub(10)), "I13_candidate_PPI_network", D$f9, 12, 6.6)
}
logmsg("Figures written")

# ---- 11. Summary and reproducibility record -----------------------------------------------------------
cmod <- table(G$module_class[inNet])
hl <- c("T2DM-DKD CROSS-DISEASE INTEGRATION AND CANDIDATE PRIORITIZATION (Stage 8 + Stage 9)",
  sprintf("Genes testable in both datasets: %d; DEGs T2DM %d, DKD %d", sum(inU), sum(sigT), sum(sigD)),
  sprintf("Gene classes (all / immune-related): shared concordant %d / %d; shared discordant %d / %d; direction unclear %d / %d; partially supported %d / %d; significant only in T2DM with non-shared direction %d / %d; significant only in DKD with non-shared direction %d / %d",
          sum(G$gene_class == "Shared, concordant"), sum(G$gene_class == "Shared, concordant" & G$immune_any),
          sum(G$gene_class == "Shared, discordant"), sum(G$gene_class == "Shared, discordant" & G$immune_any),
          sum(G$gene_class == "Shared, direction unclear"), sum(G$gene_class == "Shared, direction unclear" & G$immune_any),
          sum(G$gene_class == "Partially supported"), sum(G$gene_class == "Partially supported" & G$immune_any),
          sum(G$gene_class == "T2DM-only significant (direction not shared)"), sum(G$gene_class == "T2DM-only significant (direction not shared)" & G$immune_any),
          sum(G$gene_class == "DKD-only significant (direction not shared)"), sum(G$gene_class == "DKD-only significant (direction not shared)" & G$immune_any)),
  sprintf("Wald-statistic Spearman rho: all genes %.3f; immune-related %.3f", conc_tab$spearman_rho_wald[1], conc_tab$spearman_rho_wald[2]),
  sprintf("Immune/inflammatory pathways: shared concordant %d; shared different %d; shared direction unclear %d; partially shared %d; significant in T2DM only %d; significant in DKD only %d (this describes the observed results, not biological specificity)",
          sum(PWs$immune_any & PWs$pathway_class == "Shared, directionally concordant"),
          sum(PWs$immune_any & PWs$pathway_class == "Shared, directionally different"),
          sum(PWs$immune_any & PWs$pathway_class == "Shared, direction unclear"),
          sum(PWs$immune_any & PWs$pathway_class == "Partially shared"),
          sum(PWs$immune_any & PWs$pathway_class == "Significant only in T2DM"),
          sum(PWs$immune_any & PWs$pathway_class == "Significant only in DKD")),
  sprintf("Genes in both networks: %d; immune module in both %d, T2DM only %d, DKD only %d", length(net_u), sum(cmod["Immune module in both"], na.rm = TRUE), sum(cmod["Immune module in T2DM only"], na.rm = TRUE), sum(cmod["Immune module in DKD only"], na.rm = TRUE)),
  sprintf("Eligible omics candidates: %d; strict convergent-omics candidates: %d; top-N omics-ranked candidates: %d; candidate class is not a ranking criterion.", nrow(cand), nrow(high_conf), nrow(top)),
  sprintf("Significant gene-pathway relationships exported for strict omics targets: %d rows across %d target symbols and %d pathways.", nrow(complete_membership), length(unique(complete_membership$symbol)), length(unique(complete_membership$pathway_id))),
  "", "Top omics-ranked candidates (rank, symbol, omics tier, T2DM log2FC / DKD log2FC):",
  sprintf("  %2d  %-10s %-50s %+.2f / %+.2f", head(top$rank, 20), head(top$symbol, 20), head(top$target_confidence_tier, 20), head(top$T2DM_log2FC, 20), head(top$DKD_log2FC, 20)), "",
  "Sensitivity note: within-disease sensitivity results are exported as diagnostic evidence, but they do not determine strict candidate eligibility or ranking. T2DM uses its existing S1+S2 indicator, while DKD uses S1 suffix-adjusted diagnostic sensitivity; these designs differ, and the DKD suffix meaning is unknown.\nInterpretation limits: these are high-confidence computational candidates, not experimentally validated therapeutic targets. T2DM islet and DKD kidney signatures are different tissues; overlap does not establish a shared causal mechanism. Bulk tissue signatures can reflect cell-composition changes. WGCNA modules and PPI are supporting evidence only.")
writeLines(hl, file.path(D$t9, "integration_headline.txt")); invisible(lapply(hl[1:7], logmsg))
wcsv(data.frame(parameter = c("padj_cutoff", "lfc_strict", "module_kme_min", "partial_nominal_p", "strict_gmt_match", "top_n_candidates", "n_labelled_points", "n_pathways_in_figures", "n_candidate_heatmap_genes", "strict_omics_target_rule", "ranking_rule", "significant_gene_pathway_membership_only", "figure_dpi", "figure_formats", "ppi_mode", "string_file", "string_score", "string_version", "n_ppi_genes", "primary_dkd_tag"),
                value = c(PADJ_CUT, LFC_STRICT, MODULE_KME_MIN, PARTIAL_NOMINAL_P, STRICT_GMT_MATCH, TOP_N_CANDIDATES, N_LABEL, N_PATHWAYS_FIG, N_HEAT_GENES,
                          "Immune-related; primary DEG and Tier 2 in both; same direction; |log2FC| threshold in both; shared concordant pathway; immune module and hub support in both; sensitivity status diagnostic-only",
                          "Strict omics eligibility first, then transcriptomic/pathway-network evidence counts, adjusted p-value, minimum absolute log2FC and symbol",
                          TRUE, FIG_DPI, paste(FIG_FORMATS, collapse = ","), PPI_MODE, if (is.null(STRING_FILE)) NA_character_ else STRING_FILE, STRING_SCORE, STRING_VERSION, N_PPI_GENES, PRIMARY_TAG)), D$logs, "integration_parameters.csv")
inp <- unique(c(must, gm_t[file.exists(gm_t)], gm_d[file.exists(gm_d)],
                 PT$gv[file.exists(PT$gv)], PD$gv[file.exists(PD$gv)],
                 PT$wcat[file.exists(PT$wcat)], PD$wcat[file.exists(PD$wcat)],
                 if (!is.null(STRING_FILE) && file.exists(STRING_FILE)) STRING_FILE))
md5 <- tools::md5sum(inp); wcsv(data.frame(file = names(md5), md5 = unname(md5)), D$logs, "integration_input_checksums_md5.csv")
pk <- c("ggplot2", "patchwork", "scales", "ragg", "ggrepel", "igraph", "STRINGdb")
wcsv(data.frame(package = pk, version = vapply(pk, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed", "")), D$logs, "integration_package_versions.csv")
writeLines(capture.output(sessionInfo()), file.path(D$logs, "sessionInfo_integration.txt"))
writeLines(c(paste0(basename(OUT_ROOT), " (written by Stage 06 omics-only integration script)"),
  "  13_cross_disease/tables   gene_integration_all_genes.csv, gene_class_summary.csv, gene_overlap_tests.csv, gene_concordance_statistics.csv, shared_concordant_immune_genes.csv, shared_discordant_immune_genes.csv,",
  "                            pathway_integration_*.csv, pathways_not_testable_in_both.csv (if any), shared_concordant_pathway_constituent_genes.csv, module_gene_integration_genes_in_both_networks.csv, module_pair_overlap_tests.csv, module_immune_category_support.csv",
  "  13_cross_disease/figures  I01 gene classes, I02 Wald concordance, I03 overlap tests, I04 classes by category, I05 pathway NES, I06 pathway method matrix, I07 pathway classes, I08 module overlap, I09 module vs gene class",
  sprintf("  14_candidates/tables      candidates_all_eligible.csv (omics-ranked audit), high_confidence_omics_candidates_all.csv, omics_strict_targets_all.csv, candidates_top%d.csv (top omics-ranked candidates), candidates_secondary_evidence_ranked.csv, candidate_class_secondary_representatives.csv, omics_confidence_tier_summary.csv, candidate_pathway_membership.csv (significant relationships for strict omics targets), candidate_pathway_membership_summary_by_gene.csv, candidate_pathway_membership_figure_subset.csv, ppi_*.csv, integration_headline.txt", TOP_N_CANDIDATES),
  "  14_candidates/figures     I10 candidate class counts, I11 omics-only evidence matrix, I12 significant direction-aware figure subset, I13 PPI network for strict omics targets (if STRING data available)",
  "  logs                      run log, parameters, input checksums, package versions, sessionInfo"), file.path(OUT_ROOT, "README_integration_outputs.txt"))
logmsg("Done. Outputs are in: ", normalizePath(OUT_ROOT))
