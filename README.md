# Cross-Organ Multi-Omics Defines a Sweet-Like Inflammatory Endotype in Myelodysplastic Syndromes (SLI-MDS)

Reproducible R, Python, and PowerShell analysis pipeline accompanying the manuscript:

> **Cross-organ multi-omics defines a Sweet-like inflammatory endotype in myelodysplastic syndromes driving transfusion dependence and azacitidine resistance**
>
> Chao Guo<sup>1*</sup>, Ya-yue Gao<sup>1</sup>, Zhen-ling Li<sup>1</sup>
> <sup>1</sup>Department of Hematology, China-Japan Friendship Hospital
> <sup>*</sup>Corresponding author: Chao Guo (`guochao@cjfh.org.cn`, ORCID: [0000-0003-3729-4594](https://orcid.org/0000-0003-3729-4594))

---

## Overview

This repository contains the complete 23-cohort cross-organ multi-omics pipeline linking cutaneous neutrophilic dermatoses (myelodysplasia cutis, VEXAS skin, idiopathic Sweet syndrome) to bone marrow CD34<sup>+</sup> hematopoietic stem and progenitor cells (HSPCs) in non-VEXAS myelodysplastic syndromes (MDS):

1. **Cutaneous Specificity Filtering (`01_phase1_*.R`)**: Four-cohort integration (`GSE245639`, `GSE298908`, `GSE190335`, `GSE255248`) contrasting Sweet-spectrum skin against healthy controls, leukemia cutis, pyoderma gangrenosum, and pan-inflammatory dermatoses.
2. **Paired Blood–Skin Single-Cell Deconvolution (`02_phase2_*.R`)**: 55,769 cells across 17 paired libraries (`GSE291004`) separating cross-organ myeloid-intrinsic (`M1`, 225 genes) from skin-niche-restricted (`M2`, 382 genes) modules.
3. **Subcellular CosMx Spatial Transcriptomics (`08b_phase2b_*.R`)**: 39,406 QC cells across 19 FOVs (`GSE297091`) validating opposing `CXCL1`/`CXCL10` vs. distal `CXCL12` dermal fibroblast gradients (including a spillover-free 25–50 µm paracrine annulus and 1,000× fixed-topology permutations).
4. **Three-Compartment VEXAS Calibration & Real-Patient CD34<sup>+</sup> Audit (`03_*.R`, `03d_*.R`)**: Formalizes the 106-gene four-axis rank-based **MDS-Sweet Inflammatory Signature (MSIS)** and **Immunoproteasome Switch Index (IPSI)** across edited HSPCs (`GSE272578`), circulating myeloid cells (`GSE160268`), 98,609 real-patient VEXAS CD34<sup>+</sup> cells + human myeloid *UBA1*-KD (`GSE196052`), and cutaneous plaques.
5. **Non-VEXAS `SLI-MDS` Discovery, Quantitative Mechanisms & *Blood* 2026 PU.1 Benchmark (`04_*.R`, `04d_*.R`)**: Stratifies four zero-overlap non-VEXAS MDS cohorts (642 patients; 450 purified CD34<sup>+</sup> across `GSE298019`, `GSE114922`, `GSE58831`, plus `GSE220518` LR-BM), evaluates KisSplice intron-retention burden (`GSE220518`), ERV/TE derepression (`MDS_MOFA`), GMP vs. CMP localization (`GSE180298`, `GSE178840`, `GSE169426`), and benchmarks `SLI-MDS` head-to-head against *Blood* 2026 PU.1 Subset D (`GSE298019` + human MDS-L *SPI1* CRISPR-KO & DB2115 perturbation GSEA).
6. **Clinical Outcomes, Azacitidine Remodeling & `MSIS-Lite` Panel (`05_*.R`, `06_*.R`, `07_*.R`, `09_*.R`)**: Multivariable cytopenia, transfusion-dependence, and causal mediation modeling; pooled baseline (`n=83`) and longitudinal pre/post-AZA CD34<sup>+</sup> cohorts (`GSE274999`, `GSE76203`, `GSE272173`, `GSE77750`); exploratory *UBA1*-M41V THP-1 inhibitor reversal (`GSE295539`, *Nat Cell Biol* 2026); and validation of the minimal 12+1-gene **`MSIS-Lite`** clinical panel.

---

## Repository Structure

```text
.
├── 00_docs/
│   └── download_manifest_batchA.csv          # Public GEO dataset download manifest
├── 01_scripts/                               # 37 reproducible R / Python / PowerShell analysis scripts
│   ├── 00_utils_harmonize_and_score.R        # HGNC/MGI gene harmonization, singscore, IPSI & ROC-AUC utilities
│   ├── 00_download_batchA_bulk.ps1           # External bulk cohort download helper
│   ├── 00_download_batchB_sc_spatial.ps1     # External single-cell & spatial download helper
│   ├── 01_phase1_cutaneous_discovery.R       # Phase 1: Cutaneous convergence & quadruple specificity filtering
│   ├── 02_phase2_skin_blood_scrna_deconvolution.R  # Phase 2: Blood-skin scRNA M1/M2 partition & L-R circuits
│   ├── 03_phase3_vexas_cascade_and_msis.R    # Phase 3: VEXAS cascade calibration & 4-axis MSIS definition
│   ├── 03d_audit_gse196052_sc_and_uba1kd.R   # Phase 3D: GSE196052 98.6k CD34+ lineage audit & human UBA1-KD
│   ├── 04_phase4_nonvexas_mds_and_mechanisms.R # Phase 4: Non-VEXAS SLI-MDS, H2 KisSplice IR & H3 ERV/TE
│   ├── 04d_benchmark_sli_vs_blood2026_pu1.R  # Phase 4D: Blood 2026 PU.1 Subset D & MDS-L SPI1-KO/DB2115 GSEA
│   ├── 05_phase5_clinical_outcomes_and_survival.R # Phase 5: Multivariable cytopenia, TD, mediation & OS
│   ├── 06_phase6_hma_remodeling_and_drug_reversal.R # Phase 6: 4 CD34+ AZA cohorts & GSE295539 drug screen
│   ├── 07_audit_and_build_tableS8.R          # 12+1-gene MSIS-Lite clinical panel benchmark
│   ├── 08b_phase2b_cosmx_spatial_analysis.R  # Phase 2B: CosMx subcellular gradients & 1,000x permutations
│   ├── 09_step1_2_calibration_and_blood2026_benchmark.R # Supplementary Figure S1 & Table S10
│   └── 10–13_*.{R,ps1,py}                    # Publication figure export, DOCX/PDF assembly & compliance auditor
├── 04_tables/
│   ├── TableS1_Master_Cohort_Inventory.csv   # 23-cohort master accession inventory
│   └── TableS8_MSIS_Lite_12Gene_Benchmark.csv # 12+1-gene MSIS-Lite benchmark metrics
├── CITATION.cff
└── LICENSE
```

---

## Data Availability

All 23 multi-omics cohorts are publicly available from **NCBI GEO** (`GSE245639`, `GSE298908`, `GSE190335`, `GSE255248`, `GSE291004`, `GSE297091`, `GSE272578`, `GSE160268`, `GSE196052`, `GSE295539`, `GSE238153`, `GSE298019`/`GSE298020`, `GSE220518`, `GSE114922`, `GSE58831`, `GSE180298`, `GSE178840`, `GSE169426`, `GSE274999`, `GSE76203`, `GSE272173`, `GSE77750`) and the Karimi-Lab `MDS_MOFA` repository (DOI: `10.7554/eLife.97096`). Raw sequencing/expression matrices are excluded from this repository and should be downloaded locally prior to executing scripts.

## Software Requirements

- **R (>= 4.4 / 4.6)**: `data.table`, `DESeq2`, `Seurat`, `harmony`, `UCell`, `singscore`, `fgsea`, `survival`, `mediation`, `ggplot2`, `patchwork`, `openxlsx`
- **Python (>= 3.11)**: Standard library (`zipfile`, `xml.etree.ElementTree`, `zlib`) for submission package auditing

## Funding & Disclosures

- **Funding**: Not applicable.
- **Conflict of Interest**: No conflict of interest was reported.

## License

This software repository is released under the **MIT License**. See [LICENSE](LICENSE) for details.
