# Islet and kidney transcriptomes converge on complement and leukocyte immune programs in diabetes: analysis code

Supplementary Code Archive for the manuscript:

> Pragatheeskumar M, Arnold Emerson Isaac. *Islet and kidney transcriptomes converge on complement and leukocyte immune programs in diabetes*

Department of Bio-Sciences, School of Bio Sciences and Technology, Vellore Institute of Technology, Vellore, Tamil Nadu, India.

The archive contains every script used to produce the results, tables and figures in the manuscript. Input
expression data are not redistributed; they are public in NCBI GEO (see below).

## Contents

### R scripts (`R/`)

**T2DM arm (GSE164416, pancreatic islets)**

- **`00_01_T2DM_Metadata_QC_DEG.R`** (Stages 1-2): metadata, count QC, filtering, DESeq2 primary model (T2DM vs non-diabetic) and S1/S2 sensitivity models. *Methods: Study design and public cohorts; Metadata, count quality control and filtering; Differential expression and sensitivity models. Results: Cohorts, quality control and count filtering; Primary differential expression and sensitivity analyses.*
- **`03_T2DM_ssGSEA_GSEA_ORA.R`** (Stages 3-5): ssGSEA, GSVA, ORA and fgsea; immune keyword annotation. *Methods: Sample-level pathway activity, over-representation and ranked enrichment. Results: Immune and inflammatory signatures within each disease; Sample-level pathway activity and ranked gene-set enrichment.*
- **`04_T2DM_WGCNA.R`** (Stage 6): signed WGCNA, module-trait tests, enrichment and stability. *Methods: Weighted gene co-expression network analysis. Results: Co-expression networks provide supporting evidence.*
- **`05_T2DM_signature_consolidation_STRICT_PRIMARY_DEG_FIXED.R`** (Stage 7): gene evidence matrix and Tier 1-3 assignment. *Methods: Within-disease evidence consolidation and cross-disease integration. Results: Immune and inflammatory signatures within each disease.*

**DKD arm (GSE142025, kidney biopsies)**

- **`00_02_DKD_Metadata_QC_DEG_AdvancedControl.R`** (Stages 1-2): metadata, count QC, filtering, DESeq2 primary model (advanced DKD vs control) and S1/S4 sensitivity models. *Methods: Study design and public cohorts; Metadata, count quality control and filtering; Differential expression and sensitivity models. Results: Cohorts, quality control and count filtering; Primary differential expression and sensitivity analyses.*
- **`03_DKD_ssGSEA_GSEA_ORA_AdvancedControl.R`** (Stages 3-5): ssGSEA, GSVA, ORA and fgsea. *Methods: Sample-level pathway activity, over-representation and ranked enrichment. Results: Immune and inflammatory signatures within each disease; Sample-level pathway activity and ranked gene-set enrichment.*
- **`04_DKD_WGCNA_AdvancedControl.R`** (Stage 6): signed WGCNA, module-trait tests, enrichment and stability. *Methods: Weighted gene co-expression network analysis. Results: Co-expression networks provide supporting evidence.*
- **`05_DKD_signature_consolidation_AdvancedControl_STRICT_PRIMARY_DEG_FIXED.R`** (Stage 7): gene evidence matrix and Tier 1-3 assignment. *Methods: Within-disease evidence consolidation and cross-disease integration. Results: Immune and inflammatory signatures within each disease.*

**Cross-disease integration**

- **`06_Cross_disease_integration_and_candidate_prioritization_AdvancedControl.R`** (Stages 8-9): gene, pathway and module integration; overlap tests; strict candidate gate and ranking. *Methods: Within-disease evidence consolidation and cross-disease integration; Omics-based candidate prioritization and classification. Results: Cross-disease gene-level integration; Cross-disease pathway and module integration; Omics-based candidate prioritization and leading candidates.*
- **`16_Final_shared_immune_inflammation_gene_extraction_AdvancedControl.R`** (final stage): three-axis classification (immune dysregulation / activation / inflammation) of the strict candidates. *Methods: Omics-based candidate prioritization and classification. Results: Three-axis candidate classification.*

### Python script (`python/`)

- **`07_revised_manuscript_figures.py`**: redraws manuscript Figures 4, 5, 6, 7 and 10 (value-labelled, 600 dpi) from the saved R outputs. Packages are listed in `requirements.txt`.

Script numbers are workflow stage numbers, not a continuous series: the two `00_` scripts each cover Stages 1-2,
`03_` scripts cover Stages 3-5, and `16_` is the final extraction step run on the Stage 06 outputs.

Manuscript section names are given in italics after each script, because the article's sections are not numbered.

Sensitivity-model labels follow one scheme for both cohorts. In DKD, S2 (a separate two-group fit) is not run because
the primary model already contains only advanced-DKD and control samples, and S3 (clinical-covariate adjustment) is
not run because age, sex, eGFR and UACR are absent from the GEO metadata.

## Input data (download from GEO)

| Cohort | Files used |
|---|---|
| GSE164416 (pancreatic islets) | NCBI-generated raw counts `GSE164416_raw_counts_GRCh38.p13_NCBI.tsv.gz`, series matrix `GSE164416_series_matrix.txt.gz`, SRA run table |
| GSE142025 (kidney biopsies) | NCBI-generated raw counts `GSE142025_raw_counts_GRCh38.p13_NCBI.tsv.gz`, series matrix `GSE142025_series_matrix.txt.gz`, SRA run table |

NCBI-generated count matrices are available from each series page (*Download RNA-seq counts*); see
https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html. Put the three files for each cohort in one folder; the
scripts find them by name pattern (`raw_counts`, `series_matrix`, `SraRunTable`). Gene symbols are mapped with
org.Hs.eg.db, so no separate annotation file is needed.

## How to run

Run the scripts in this order from a terminal (or source them in RStudio after setting the working directory).
Arguments are optional; the defaults shown in each script header are used when they are omitted.

```bash
# T2DM arm (run inside the folder that holds the GSE164416 files)
Rscript R/00_01_T2DM_Metadata_QC_DEG.R  <GSE164416_input_dir>  T2DM_DEG_Results
Rscript R/03_T2DM_ssGSEA_GSEA_ORA.R     T2DM_DEG_Results
Rscript R/04_T2DM_WGCNA.R               T2DM_DEG_Results
Rscript R/05_T2DM_signature_consolidation_STRICT_PRIMARY_DEG_FIXED.R  T2DM_DEG_Results

# DKD arm
Rscript R/00_02_DKD_Metadata_QC_DEG_AdvancedControl.R  <GSE142025_input_dir>  DKD_AdvancedControl_Results_Run01
Rscript R/03_DKD_ssGSEA_GSEA_ORA_AdvancedControl.R     DKD_AdvancedControl_Results_Run01
Rscript R/04_DKD_WGCNA_AdvancedControl.R               DKD_AdvancedControl_Results_Run01
Rscript R/05_DKD_signature_consolidation_AdvancedControl_STRICT_PRIMARY_DEG_FIXED.R  DKD_AdvancedControl_Results_Run01

# Cross-disease integration and final classification
Rscript R/06_Cross_disease_integration_and_candidate_prioritization_AdvancedControl.R \
        <path>/T2DM_DEG_Results  <path>/DKD_AdvancedControl_Results_Run01  <path>/Integration_Stage06_AdvancedControl_Run01
Rscript R/16_Final_shared_immune_inflammation_gene_extraction_AdvancedControl.R \
        <path>/Integration_Stage06_AdvancedControl_Run01

# Manuscript figures 4, 5, 6, 7 and 10
python python/07_revised_manuscript_figures.py  <project_root>  figures_out
```

`<project_root>` for the Python script is the folder that contains `T2D/T2DM_DEG_Results`,
`DKD/DKD_AdvancedControl_Results_Run01` and `Integration_Stage06_AdvancedControl_Run01`. The original analysis
used `D:/Objectives PHD T2D and DKD` as the project root, which is the default path in scripts 06 and 16.

Each script writes to a fresh output directory, saves its parameters, input checksums, package versions and
`sessionInfo()` to a `04_logs` (or `logs`) folder, and uses a fixed random seed (20261012). Script 06 also contains an
optional STRING protein-interaction step for the top candidates (`PPI_MODE`); it is supporting information only, does
not affect candidate eligibility or ranking, and was not run for the manuscript (it is skipped when the STRINGdb
package is not installed). Set `PPI_MODE <- "none"` to switch it off explicitly.

## Outputs and figures

The scripts write more tables and plots than the article uses. Each run saves its full set of
intermediate results, diagnostic plots and exploratory outputs so that every step can be inspected.
Only a selected subset appears in the publication: the main-text figures and tables, and the
65 plots in the Supplementary Figure Atlas (D-001 to D-065). Outputs not shown there were used
for quality checks or exploration and are not part of the reported results. Manuscript Figures 4,
5, 6, 7 and 10 were redrawn for publication by `python/07_revised_manuscript_figures.py`.

## Software

Analyses were run in R 4.5.2 on Windows 11 (x64). Main packages and versions:

DESeq2 1.50.2, SummarizedExperiment 1.40.0, GSVA 2.4.7, fgsea 1.36.2, limma 3.66.0, GSEABase 1.72.0,
msigdbr 26.1.1, WGCNA 1.74, dynamicTreeCut 1.63-1, fastcluster 1.3.0, org.Hs.eg.db 3.22.0, BiocParallel 1.44.0,
igraph 2.2.2, ggplot2 4.0.1, patchwork 1.3.2, ggrepel 0.9.7,
pheatmap 1.0.13, scales 1.4.0.

The Python figure script needs Python 3.9 or later with the packages in `python/requirements.txt`.

## Gene symbols

The curated immune panels in the `03_` scripts use the symbols of the NCBI annotation behind the GEO count matrices
(Human Annotation Release 109.20190905). One panel gene has since been renamed by HGNC: `DDX58` is now `RIGI`. The
scripts and the manuscript keep `DDX58` so that they match the input data.

## Licence

The code is released under the MIT License (see `LICENSE`). The GEO input data are not part of this repository and
remain subject to their original terms.

## Citation

See `CITATION.cff`. If you use this code, please cite the article above and the GitHub release
(v1.0.0) used for the manuscript.
