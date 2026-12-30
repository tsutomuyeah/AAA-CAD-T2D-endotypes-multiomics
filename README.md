# Divergent Type 2 Diabetes Endotypes, Glycaemic Traits, and Locus-Level Genetic Antagonism Between AAA and CAD

This repository contains the analysis and figure-generation R scripts accompanying the manuscript:

> **Divergent Type 2 Diabetes Endotypes, Glycaemic Traits, and Locus-Level Genetic Antagonism Between Abdominal Aortic Aneurysm and Coronary Artery Disease**
> Qingying Meng et al. (submitted to *Cardiovascular Diabetology*)

## Repository Structure

All scripts are organized sequentially by analytical phase to mirror the manuscript Methods and Results:

| Directory | Analytical Phase | Scripts |
| :--- | :--- | :---: |
| `01_data_harmonization/` | EstBB 249-NMR munging, AAA/CAD/TAA GWAS harmonization, global LDSC, and cardiometabolic risk-factor formatting | 3 |
| `02_T2D_endotypes_and_glycaemic_MR/` | Partitioned 8-cluster T2D MR, continuous glycaemic/islet LDSC & MR (including red-cell-filtered HbA1c), external Mahajan 2018 T2D-noUKBB validation, union-IV & cluster-only MVMR (Pulit 2019 full-imputed BMI, ApoB, DBP, SBP), and 96-locus T2D/glycaemic colocalisation | 8 |
| `03_global_architecture_and_causality/` | GenomicSEM shared/divergent latent factors & 249-NMR decomposition, UK Biobank-free 2-/3-factor CFA (with TAA comparator), CAUSE, LCV, multivariable GenomicSEM conditioning (6- and 8-trait), and bidirectional MR-APSS (full & leave-6-locus sensitivity) | 7 |
| `04_local_pleiotropy_and_Qhet/` | LAVA local genetic correlation (97 FDR loci), fixed-ApoB & 5-factor local conditioning, genome-wide 1-df *Q*_het scanning, GenomicSEM *Q*_SNP cross-validation, PLINK LD clumping (96 independent loci), FinnGen R13 replication, *TCF7L2* alignment, and full Keaton SBP overlap audit | 8 |
| `05_finemapping_eQTL_and_proteomics/` | Unified PolyFun UK Biobank EUR 3 Mb LD SuSiE-RSS & `coloc.susie` (29 prioritized loci), UKB-LD drug-target *cis*-MR, GTEx v8 5-tissue eQTL `coloc.abf`/HyPrColoc/`mashr`, deCODE SomaScan pQTLs, and UKB-PPP Olink 12-protein × 4-GWAS `coloc.susie` | 5 |
| `06_functional_and_singlecell_SLDSC/` | Cholesky residual GWAS formatting for S-LDSC/FUMA and exploratory human abdominal aortic + coronary plaque scRNA-seq (`scDblFinder` + `Harmony` + `Seurat`) S-LDSC annotation pipeline | 3 |
| `07_figures/` | Publication-grade figure generation script reproducing Figures 1–6 and Supplementary Figures S1–S3 directly from `Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7.xlsx` | 1 |

## Software Requirements

* **R** (v4.4–4.6)
  * Core data & plotting: `data.table`, `readxl`, `ggplot2`, `patchwork`, `ggrepel`, `scales`
  * Statistical genetics: `GenomicSEM`, `LAVA`, `cause`, `MRAPSS`, `susieR`, `coloc`, `hyprcoloc`, `mashr`, `MendelianRandomization`
  * Single-cell transcriptomics: `Seurat`, `scDblFinder`, `harmony`, `Matrix`, `SummarizedExperiment`, `BiocParallel`
* **Command-line tools**: `PLINK` (v1.9 / v2.0), `LDSC` (v3.0.1), `Python` (v3.10–3.15 with `scipy` and `numpy` for sparse `.npz` PolyFun UKB LD slicing)

## Configuration & Reproducibility Notes

1. **Local data paths**: Hardcoded machine-specific home paths have been standardized to `~` (e.g., `~/CAD/raw`, `~/slsdsc_work`). Before running any analysis script, update the path variables in Section 0 of each script to point to your local GWAS summary statistics and reference panels (1000 Genomes EUR Phase 3, HapMap3 LD scores, PolyFun UKB EUR 3 Mb LD matrices).
2. **Reproducing all 9 figures**: Place `Supplementary_Tables_S1-S20_Cardiovasc_Diabetol_v7.xlsx` (Additional file 1) in the working directory and run:
   ```bash
   Rscript 07_figures/Generate_All_9_Figures_Cardiovasc_Diabetol.R
   ```
3. **Public data availability**: All GWAS summary statistics, QTL panels, LD matrices, and GEO single-cell datasets (`GSE166676`, `GSE237230`, `GSE131778`) are publicly available as detailed in Table 1 and the *Availability of data and materials* section of the manuscript. No individual-level data are included in this repository.

## License

This code is released under the MIT License (see `LICENSE`).
