# =============================================================================
# Phase 11: Build Single Compiled Supplementary Appendix PDF for Haematologica
# Contains: Title/TOC, Supplementary Methods (with independent Refs [S1-S8]),
# Supplementary Figure S1 (300-dpi embedded + full legend), and titled
# Supplementary Tables S1-S10 summaries (strictly dark text on light tint,
# ZERO white text, ZERO hidden text).
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
  library(base64enc)
})

ws       <- "C:/Users/guoch/OneDrive/01-研究/2026-40 Sweet-like inflammatory endotype in MDS"
sub_root <- file.path(ws, "05_haematologica_submission")
sub_tab  <- file.path(sub_root, "04_Supplementary_Tables_Excel")
sub_fig  <- file.path(sub_root, "05_Figures")

esc_html <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
}

fmt_num <- function(v) {
  if (!is.numeric(v)) return(as.character(v))
  sapply(v, function(z) {
    if (is.na(z)) return("")
    if (abs(z) > 0 && (abs(z) < 0.001 || abs(z) >= 1e5)) sprintf("%.2e", z)
    else if (abs(z - round(z)) < 1e-9) sprintf("%.0f", z)
    else sprintf("%.3f", z)
  })
}

df_to_html_table <- function(df, max_rows = 25, max_cols = 10, caption = NULL, footnote = NULL) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n_tot <- nrow(df)
  if (ncol(df) > max_cols) df <- df[, 1:max_cols, drop = FALSE]
  if (nrow(df) > max_rows) df <- df[1:max_rows, , drop = FALSE]
  for (j in seq_len(ncol(df))) df[[j]] <- fmt_num(df[[j]])

  hdr <- paste0("<tr>", paste0("<th>", esc_html(names(df)), "</th>", collapse = ""), "</tr>")
  body_rows <- apply(df, 1, function(r) {
    paste0("<tr>", paste0("<td>", esc_html(r), "</td>", collapse = ""), "</tr>")
  })
  cap_html <- if (!is.null(caption)) sprintf('<div class="tbl-caption">%s</div>', esc_html(caption)) else ""
  note_txt <- if (n_tot > max_rows) {
    sprintf("Showing top %d of %d rows. %s", max_rows, n_tot, ifelse(is.null(footnote), "", footnote))
  } else {
    ifelse(is.null(footnote), "", footnote)
  }
  fn_html <- if (nzchar(note_txt)) sprintf('<div class="tbl-footnote">%s</div>', esc_html(note_txt)) else ""
  paste0(
    '<div class="tbl-block">',
    cap_html,
    '<table><thead>', hdr, '</thead><tbody>', paste(body_rows, collapse = "\n"), '</tbody></table>',
    fn_html,
    '</div>'
  )
}

read_titled_sheet <- function(xlsx_name, sheet_idx = 1) {
  p <- file.path(sub_tab, xlsx_name)
  read.xlsx(p, sheet = sheet_idx, startRow = 3)
}

# Read key summary sheets from Supplementary_Table_S1..S10
tS1  <- read_titled_sheet("Supplementary_Table_S1_Master_Cohort_Inventory.xlsx", "Master_Cohort_Inventory")
tS2  <- read_titled_sheet("Supplementary_Table_S2_Cutaneous_Signatures_and_Specificity.xlsx", "Gate1_Validation_AUC")
tS3  <- read_titled_sheet("Supplementary_Table_S3_Paired_BloodSkin_SingleCell_Deconvolution.xlsx", "LR_Homing_Circuits")
tS4a <- read_titled_sheet("Supplementary_Table_S4_CosMx_Spatial_Colocalization.xlsx", "Fib_SpilloverFree_25_50um")
tS4b <- read_titled_sheet("Supplementary_Table_S4_CosMx_Spatial_Colocalization.xlsx", "FixedTopo_Fib_Perm_1000x")
tS4b <- head(tS4b[tS4b$Scale == "Within-Patient (Biopsy-Scale)" & tS4b$Radius_um == 50, ], 12)
tS5  <- read_titled_sheet("Supplementary_Table_S5_ThreeCompartment_Cascade_and_MSIS.xlsx", "Gate3_Cascade_AUC")
tS6a <- read_titled_sheet("Supplementary_Table_S6_NonVEXAS_SLI_MDS_Mechanisms.xlsx", "H2_KisSplice_Cor")
tS6a <- head(tS6a[order(tS6a$P), ], 12)
tS6b <- read_titled_sheet("Supplementary_Table_S6_NonVEXAS_SLI_MDS_Mechanisms.xlsx", "H3_MOFA_ERV_TE")
tS6b <- head(tS6b[order(tS6b$P), ], 12)
tS7a <- read_titled_sheet("Supplementary_Table_S7_Clinical_Cytopenia_Mediation_Survival.xlsx", "Cytopenia_MV")
tS7a <- tS7a[tS7a$P_MV < 0.05 & !is.na(tS7a$P_MV), ]
tS7b <- read_titled_sheet("Supplementary_Table_S7_Clinical_Cytopenia_Mediation_Survival.xlsx", "Bystander_Mediation")
tS8a <- read_titled_sheet("Supplementary_Table_S8_Azacitidine_Remodeling_and_Drug_Reversal.xlsx", "AZA_Baseline_4Cohorts")
tS8a <- tS8a[grepl("Pooled|GSE272173_HI", tS8a$Cohort), ]
tS8b <- read_titled_sheet("Supplementary_Table_S8_Azacitidine_Remodeling_and_Drug_Reversal.xlsx", "GSE295539_DrugReversal")
tS8b <- tS8b[tS8b$System == "THP1_Mac_UPRi" & tS8b$Axis %in% c("MSIS_Composite", "MSIS_IFN_IP", "IPSI_rank"), ]
tS9a <- read_titled_sheet("Supplementary_Table_S9_MSIS_Lite_Clinical_Panel_Benchmark.xlsx", "MSIS_Lite_13Gene_Panel")
tS9b <- read_titled_sheet("Supplementary_Table_S9_MSIS_Lite_Clinical_Panel_Benchmark.xlsx", "Cross_Cohort_Benchmark")
tS10a <- read_titled_sheet("Supplementary_Table_S10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx", "GSE196052_sc_Lineage")
tS10a <- tS10a[tS10a$Lineage %in% c("HSC_MPP", "GMP_Myeloid") & tS10a$Axis %in% c("S100A8_9","ATF4","UBA1","IFN_IP","IPSI_diff"), ]
tS10b <- read_titled_sheet("Supplementary_Table_S10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx", "H1_Human_UBA1KD_4MDS")
tS10c <- read_titled_sheet("Supplementary_Table_S10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx", "MDS_L_SPI1KO_DB2115_GSEA")
tS10d <- read_titled_sheet("Supplementary_Table_S10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx", "Orthogonal_Clinical_Bench")

# Encode Supplementary Figure S1 PNG as base64 data URI
figS1_png <- file.path(sub_fig, "Supplementary_Figure_S1_GSE196052_and_Blood2026_PU1_Benchmark.png")
figS1_b64 <- base64encode(figS1_png)

html_doc <- paste0('<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Supplementary Appendix — Haematologica</title>
<style>
  @page {
    size: A4 portrait;
    margin: 16mm 14mm 16mm 14mm;
  }
  body {
    font-family: "Arial", "Helvetica", sans-serif;
    font-size: 9.2pt;
    line-height: 1.42;
    color: #111827;
    background: #FFFFFF;
    margin: 0;
    padding: 0;
  }
  h1 {
    font-size: 14pt;
    color: #111827;
    border-bottom: 2px solid #1E3A5F;
    padding-bottom: 6px;
    margin: 0 0 10px 0;
  }
  h2 {
    font-size: 11.5pt;
    color: #1E3A5F;
    border-bottom: 1px solid #CBD5E1;
    padding-bottom: 3px;
    margin: 16px 0 8px 0;
    page-break-after: avoid;
  }
  h3 {
    font-size: 10pt;
    color: #111827;
    margin: 10px 0 4px 0;
    page-break-after: avoid;
  }
  p, li {
    color: #111827;
    text-align: justify;
    margin: 0 0 6px 0;
  }
  .meta-box {
    background: #F1F5F9;
    border-left: 3.5px solid #1E3A5F;
    padding: 10px 12px;
    margin: 10px 0 14px 0;
    color: #111827;
  }
  .toc-list {
    margin: 6px 0 12px 18px;
    padding: 0;
  }
  .toc-list li {
    margin-bottom: 3px;
  }
  .page-break {
    page-break-before: always;
  }
  .fig-block {
    margin: 8px 0 14px 0;
    page-break-inside: avoid;
  }
  .fig-block img {
    width: 100%;
    height: auto;
    border: 1px solid #CBD5E1;
    display: block;
    margin: 6px 0;
  }
  .fig-title {
    font-weight: bold;
    font-size: 9.8pt;
    color: #111827;
    margin-bottom: 4px;
  }
  .fig-legend {
    font-size: 8.6pt;
    color: #1F2937;
    line-height: 1.38;
    text-align: justify;
  }
  .tbl-block {
    margin: 10px 0 14px 0;
    page-break-inside: auto;
  }
  .tbl-caption {
    font-weight: bold;
    font-size: 9.3pt;
    color: #111827;
    background: #E8EEF5;
    padding: 5px 7px;
    border-top: 1.5px solid #334155;
    border-bottom: 1px solid #94A3B8;
    margin-bottom: 2px;
    page-break-after: avoid;
  }
  table {
    width: 100%;
    border-collapse: collapse;
    font-size: 7.4pt;
    table-layout: auto;
    color: #111827;
  }
  th {
    background: #F1F5F9;
    color: #111827;
    font-weight: bold;
    text-align: left;
    padding: 3.5px 4px;
    border-bottom: 1.2px solid #475569;
    word-wrap: break-word;
  }
  td {
    color: #111827;
    padding: 3px 4px;
    border-bottom: 0.6px solid #CBD5E1;
    vertical-align: top;
    word-wrap: break-word;
  }
  tr:nth-child(even) td {
    background: #F8FAFC;
  }
  .tbl-footnote {
    font-size: 7.6pt;
    color: #334155;
    font-style: italic;
    margin-top: 3px;
  }
  .ref-list {
    font-size: 8.5pt;
    padding-left: 22px;
  }
  .ref-list li {
    margin-bottom: 4px;
  }
</style>
</head>
<body>

<h1>Supplementary Data Appendix</h1>
<div class="meta-box">
  <strong>Manuscript Title:</strong> Cross-organ multi-omics defines a Sweet-like inflammatory endotype in myelodysplastic syndromes driving transfusion dependence and azacitidine resistance<br>
  <strong>Authors:</strong> Chao Guo<sup>1</sup>, Ya-yue Gao<sup>1</sup>, Zhen-ling Li<sup>1</sup><br>
  <strong>Affiliation:</strong> <sup>1</sup>Department of Hematology, China-Japan Friendship Hospital<br>
  <strong>Corresponding Author:</strong> Chao Guo (guochao@cjfh.org.cn; ORCID: 0000-0003-3729-4594)<br>
  <strong>Running Head:</strong> Sweet-like inflammatory endotype in MDS<br>
  <strong>Target Journal:</strong> <em>Haematologica</em> (Original Article)<br>
  <strong>Companion Machine-Readable Workbooks:</strong> Full multi-sheet gene-, cell-, and event-level tables are additionally provided as Excel workbooks (<code>Supplementary_Table_S1.xlsx</code> through <code>Supplementary_Table_S10.xlsx</code>).
</div>

<h2>Contents</h2>
<ol class="toc-list">
  <li><strong>Supplementary Methods</strong> (Cohorts, Harmonization, Specificity Filtering, Single-Cell &amp; CosMx Spatial Pipelines, MSIS Calibration, GSE196052 Lineage Audit, KisSplice/ERV Mechanisms, Blood 2026 PU.1 Benchmark, Clinical Modeling, and MSIS-Lite Derivation)</li>
  <li><strong>Supplementary Figure S1</strong> — GSE196052 Real-Patient VEXAS CD34+ Calibration &amp; Head-to-Head Benchmark Against Blood 2026 PU.1 Subset D and Human MDS-L Perturbations</li>
  <li><strong>Supplementary Table S1</strong> — Master Inventory of All 23 Multi-Omics Cohorts</li>
  <li><strong>Supplementary Table S2</strong> — Cutaneous Differential Expression, Specificity Filtering, and External Validation AUCs</li>
  <li><strong>Supplementary Table S3</strong> — Paired Blood–Skin Single-Cell Deconvolution (GSE291004) and Cross-Organ Ligand–Receptor Circuits</li>
  <li><strong>Supplementary Table S4</strong> — CosMx Subcellular Spatial Transcriptomics (GSE297091) Opposing Micron Gradients and 1,000x Fixed-Topology Permutations</li>
  <li><strong>Supplementary Table S5</strong> — Three-Compartment VEXAS Cascade Calibration and MSIS ROC-AUC Benchmarks</li>
  <li><strong>Supplementary Table S6</strong> — Non-VEXAS SLI-MDS Quantitative Mechanisms: KisSplice Intron Retention (H2) and ERV/TE Derepression (H3)</li>
  <li><strong>Supplementary Table S7</strong> — Multivariable Cytopenia, Transfusion Dependence, and Causal Mediation Models</li>
  <li><strong>Supplementary Table S8</strong> — Azacitidine Baseline Response and Exploratory GSE295539 Drug Reversal Screen</li>
  <li><strong>Supplementary Table S9</strong> — Minimal 12+1-Gene Clinical MSIS-Lite Panel Definition and Cross-Cohort Benchmark</li>
  <li><strong>Supplementary Table S10</strong> — GSE196052 VEXAS CD34+ Lineage Audit, Human Myeloid UBA1-KD Mimicry, MDS-L SPI1-KO/DB2115 GSEA, and PU.1-Orthogonal Clinical Benchmarks</li>
  <li><strong>Supplementary References</strong> (Independent reference list for Supplementary Methods)</li>
</ol>

<h2>1. Supplementary Methods</h2>

<h3>1.1 Cohort Governance, Cross-Platform Gene Harmonization, and Overlap Auditing</h3>
<p>Twenty-three independent publicly available multi-omics cohorts spanning six anatomical and clinical layers were consolidated and standardized (Supplementary Table S1). Raw or author-processed count, TPM, microarray, and spatial matrices were harmonized to current HUGO Gene Nomenclature Committee (HGNC) official gene symbols using the complete HGNC lookup table, resolving legacy aliases critical to innate immunity (e.g., <em>MB21D1</em> &rarr; <em>CGAS</em>, <em>TMEM173</em> &rarr; <em>STING1</em>, <em>DDX58</em> &rarr; <em>RIGI</em>, <em>IL8</em> &rarr; <em>CXCL8</em>). Duplicate probe/symbol rows were collapsed by summing raw counts or selecting the maximum-mean transcript for normalized intensities. Ensembl identifiers in GSE196052 cell-line bulk RNA-seq were mapped directly via HGNC <code>ensembl_gene_id</code> cross-references; murine LSK transcripts in GSE238153 were mapped to human 1:1 orthologs via Mouse Genome Informatics (MGI) homology tables. Patient-level sample identity auditing verified zero overlapping subjects between the two purified CD34+ clinical outcome cohorts GSE58831 (n=159 MDS, 17 HC) and GSE114922 (n=82 MDS, 8 HC). Sample metadata inspection of GSE298019/GSE298020 confirmed MACS-purified bone marrow CD34+ cells across all 357 patients (167 LR-MDS, 42 HR-MDS, 148 sAML), yielding 450 purified CD34+ non-VEXAS MDS patients across three independent cohorts.</p>

<h3>1.2 Cutaneous Multi-Cohort Differential Expression and Quadruple Specificity Filtering</h3>
<p>Differential expression in GSE245639 (n=25 FFPE skin) and GSE298908 (n=113 skin) was performed using DESeq2 [S1] with variance-stabilizing transformation (VST) for visualization and downstream scoring. Four orthogonal contrasts were integrated: (1A) Sweet/myelodysplasia cutis/VEXAS spectrum versus HC; (1B) Sweet-spectrum versus leukemia cutis (LC) to remove blastic proliferation signatures; (2A) Sweet versus HC in GSE298908; and (2B) Sweet versus pyoderma gangrenosum (PG) to filter pan-neutrophilic ulceration transcripts. Hallmark pathway enrichment used fast gene-set enrichment analysis (fGSEA) [S7]. External dermis validation was performed in epidermis-free laser-capture microdissection (LCM) microarrays (GSE190335, n=23) and pan-inflammatory skin NanoString profiles (GSE255248, n=95). The immunoproteasome switch index (IPSI) was defined within-sample as the mean fractional rank of <em>PSMB8</em>, <em>PSMB9</em>, and <em>PSMB10</em> minus the fractional rank of constitutive <em>PSMB7</em>.</p>

<h3>1.3 Paired Blood–Skin Single-Cell Deconvolution and Cross-Organ M1/M2 Partition</h3>
<p>Seventeen paired 10x Genomics libraries from seven Sweet syndrome patients (GSE291004; 6 affected skin, 5 unaffected skin, 6 peripheral-blood neutrophil libraries; 55,769 QC-passing cells) were integrated using Seurat [S3] and Harmony [S2] with neutrophil-preserving thresholds (minimum 150 detected features). Single-cell pathway enrichment was quantified via rank-based UCell [S4]. Cutaneous Sweet/myelodysplasia cutis markers (n=741) were partitioned strictly into cross-organ myeloid-intrinsic (M1, n=225) versus cutaneous-niche-restricted (M2, n=382) modules by requiring robust expression in both circulating myeloid cells (log2 normalized &ge;4.0) and MDS bone marrow CD34+ HSPCs (median log2[TPM+1] &ge;1.0) plus concordant upregulation in at least two VEXAS bone marrow/blood myeloid contrasts. Donor-level paired Wilcoxon tests validated M1 myeloid enrichment versus M2 stromal restriction. Ligand–receptor interaction scores combined lesional sender ligand induction with receiver cognate receptor expression across paired blood and dermal populations.</p>

<h3>1.4 CosMx Subcellular Spatial Transcriptomics, Spillover-Free Paracrine Zone, and 1,000x Permutations</h3>
<p>NanoString CosMx SMI [S6] 993-plex RNA and four-channel immunofluorescence (PanCK, CD45, SMA, B2M) data from GSE297091 were audited across 19 annotated fields of view (5 Sweet biopsies/15 FOVs, 35,007 cells; 2 HC/4 FOVs, 4,399 cells; 2 unannotated cores excluded; 39,406 QC cells total). Cell annotations combined protein fluorescence and RNA markers to identify 17,604 Sweet neutrophils (stratified into activated <em>IL1B</em>+ plaque neutrophils versus infiltrating neutrophils) and 3,887 dermal fibroblasts (<em>IFN/CXCL</em>+, <em>CXCL12</em>+ distal reticular, and resting). Euclidean distances from each dermal fibroblast to the nearest activated <em>IL1B</em>+ neutrophil were binned (0–25, 25–50, 50–100, 100–150, &gt;150 &micro;m); the 25–50 &micro;m annulus provided a strictly membrane-non-overlapping paracrine zone immune to segmentation spillover. Spatial enrichment was validated via 1,000x fixed-topology fibroblast-label permutations at both within-patient biopsy and within-FOV micro-scales (50 &micro;m and 30 &micro;m radii), keeping exact cell coordinates fixed to preserve dermal architecture. In situ 30-&micro;m micro-niche ligand–receptor coupling correlated neighborhood chemokine density with intrinsic neutrophil programs across all 17,604 Sweet neutrophils.</p>

<h3>1.5 Four-Axis MSIS Scoring, Real-Patient VEXAS CD34+ Audit, and Non-VEXAS SLI-MDS Subtyping</h3>
<p>Four orthogonal M1-restricted mechanistic gene sets (106 genes total: <code>MSIS_IFN_IP</code> [n=34], <code>MSIS_Proteo_STING</code> [n=24], <code>MSIS_Inflammasome</code> [n=25], and <code>MSIS_Homing</code> [n=23]) were scored per sample using rank-based singscore [S5], which is invariant to cohort centering and cross-platform scaling; <code>MSIS_Composite</code> was defined as the equal-weighted mean of the four axes. In GSE196052 (103,463 bone marrow CD34+ single cells across 9 VEXAS patients and 4 age-matched healthy donors), 98,609 QC-passing cells (housekeeping UMI &ge;50) were classified into HSC/MPP, GMP/Myeloid, Erythroid/MEP, MkP, and Lymphoid progenitors using canonical lineage markers and evaluated at the donor-by-lineage level (excluding donor-lineage strata with &lt;30 cells) to isolate lineage-intrinsic <em>ATF4</em>, <em>S100A8/9</em>, <em>UBA1</em>, and <code>IPSI</code>/<code>IFN-IP</code> dynamics. Ensembl-mapped GSE196052 human myeloid cell-line bulk RNA-seq (U937 and THP-1 <em>UBA1</em> shRNA knockdown vs control) derived a 65-up/100-down human myeloid proteostasis-stress signature tested across all four non-VEXAS MDS cohorts.</p>
<p>In each of the four non-overlapping non-VEXAS MDS cohorts (GSE298019 CD34+ n=209, GSE220518 LR-BM n=192, GSE114922 CD34+ n=82, GSE58831 CD34+ n=159), samples were clustered across the four MSIS axes into SLI-MDS, Intermediate, and Inflammation-Low endotypes. Patient-level intron-retention rates (<code>IR_aberrant_rate</code> and <code>mean_abs_dPSI</code>) were extracted from 2.8 GB KisSplice event profiles in GSE220518 (n=185), and 67 transposable-element/ERV families were correlated with immune pathway scores in MDS_MOFA (n=94). Composition-adjusted residuals regressed out mature granulocyte and stem/blast deconvolution scores.</p>

<h3>1.6 Benchmark Against Blood 2026 PU.1 Subset D, Clinical Modeling, AZA Meta-Analysis, and MSIS-Lite</h3>
<p>Published differentially expressed genes (7,474/7,476 matched) defining Vallelonga et al. (<em>Blood</em> 2026) LR-MDS Subsets A–D were extracted from Supplemental Table 2 (<code>mmc3.xlsx</code>). Ward.D2 hierarchical clustering on z-scored DEGs in GSE298019 LR-MDS CD34+ cells (n=167) reconstructed Subset D (highest Cluster 1 score, <em>SRSF2</em>/<em>RUNX1</em> enrichment, and IPSS-M risk), while a strict top-200 Subset D signature (<code>PU1_SubD_Top200</code>; log2FC &gt;0.5 and FDR &lt;0.05 vs Subsets A, B, and C) enabled continuous scoring across all four MDS cohorts and four AZA cohorts. Causal PU.1 dependency was tested on published human MDS-L <em>SPI1</em> CRISPR-KO and DB2115 (8 h and 20 h) log2FC rankings via <code>fgseaMultilevel</code> [S7]. Multivariable linear, logistic, Cox proportional-hazards, and likelihood-ratio tests adjusted for age, sex, marrow blast percentage, and (in orthogonal benchmarks) <code>PU1_SubD_Top200</code>; nonparametric causal mediation [S8] evaluated direct (ADE) versus bystander-apoptosis-mediated (ACME) effects. Four purified CD34+ AZA cohorts (pooled baseline n=83) were combined by within-cohort z-standardization; GSE76203 post-treatment non-responders were flagged for sequencing-depth imbalance and excluded from longitudinal change claims. GSE295539 THP-1 <em>UBA1</em>-M41V UPR inhibitor screens (n=1/drug) were explicitly analyzed as exploratory, hypothesis-generating percent-restoration benchmarks. Finally, 12 upregulated and 1 downregulated core genes spanning all four MSIS axes plus IPSI formed the <code>MSIS-Lite</code> clinical panel, benchmarked by Spearman concordance and 2,000x bootstrap ROC-AUC across seven cohorts.</p>

<div class="page-break"></div>
<h2>2. Supplementary Figure S1</h2>
<div class="fig-block">
  <div class="fig-title">Supplementary Figure S1. GSE196052 real-patient VEXAS CD34+ single-cell lineage audit, human myeloid UBA1-knockdown calibration, and head-to-head benchmark against Blood 2026 PU.1 Subset D and causal human MDS-L perturbations.</div>
  <img src="data:image/png;base64,', figS1_b64, '" alt="Supplementary Figure S1">
  <div class="fig-legend">
    <strong>(A)</strong> Donor-level matched-lineage ROC-AUC analysis of 98,609 QC-passing bone marrow CD34+ single cells from 9 VEXAS patients versus 4 age-matched healthy donors (GSE196052; HSC/MPP circles, GMP/Myeloid triangles; *<em>P</em>&lt;0.05, **<em>P</em>&lt;0.01). Matched HSC/MPP and GMP compartments demonstrate robust induction of <em>S100A8/A9</em> alarmins (AUC=1.00 and 0.93) and <em>ATF4</em> ERAD/ISR stress (AUC=0.93 in both lineages) alongside reduced <em>UBA1</em> in GMPs (AUC=0.07), whereas <code>IPSI</code> (AUC=0.00) and <code>MSIS_IFN_IP</code> (AUC=0.07–0.11) are suppressed inside systemically treated VEXAS bone marrow relative to peripheral blood and skin plaques.
    <strong>(B)</strong> Calibration of Hypothesis H1 across all four non-VEXAS MDS cohorts: static <em>UBA1</em> mRNA abundance is inconsistent across cohorts (<em>r</em>=&minus;0.15 to +0.14) and murine LSK TAK-243 fails to recapitulate human MSIS, whereas the human myeloid <em>UBA1</em>-knockdown functional stress signature (GSE196052 U937+THP-1) correlates strongly and positively with <code>MSIS_Composite</code> in 4/4 cohorts (<em>r</em>=+0.32 to +0.70; **<em>P</em>&lt;0.01, ***<em>P</em>&lt;0.001).
    <strong>(C)</strong> Four-quadrant comparison of SLI-MDS (n=25) versus reconstructed <em>Blood</em> 2026 PU.1 Subset D (n=22) in GSE298019 LR-MDS CD34+ cells (n=167), demonstrating minimal patient overlap (6 shared; Jaccard=0.146, Fisher <em>P</em>=0.106) and 76% (19/25) of SLI-MDS missed by Subset D with 2.5-fold higher <code>MSIS_IFN_IP</code> and highest progression frequency (21.1%).
    <strong>(D)</strong> Spearman correlation heatmap across four non-VEXAS MDS cohorts (n=642) establishing two-axis bifurcation: <code>MSIS_Homing</code> (<em>r</em>=0.77–0.93) and <code>MSIS_Inflammasome</code> (<em>r</em>=0.70–0.90) couple tightly to PU.1 Subset D, whereas <code>MSIS_IFN_IP</code> (<em>r</em>=0.25–0.41) and <code>IPSI</code> (<em>r</em>=&minus;0.12 to 0.49; 0.00 in GSE58831) are largely orthogonal.
    <strong>(E)</strong> Fast GSEA normalized enrichment scores (NES; green indicates suppression) from human MDS-L <em>SPI1</em> CRISPR knockout and DB2115 (8 h and 20 h) perturbation RNA-seq (<em>Blood</em> 2026 MMC3): <em>SPI1</em>-KO collapses Subset D (**<em>P</em><sub>adj</sub>=0.0012) and <code>MSIS_Homing</code> (&dagger;nominal <em>P</em>=0.0495) while sparing <code>MSIS_IFN_IP</code> (<em>P</em>=0.814); 20-hour DB2115 suppresses both Subset D (*<em>P</em><sub>adj</sub>=0.041) and <code>MSIS_IFN_IP</code> (**<em>P</em><sub>adj</sub>=0.0013) / <code>MSIS_All</code> (*<em>P</em><sub>adj</sub>=0.037).
    <strong>(F)</strong> Head-to-head clinical differentiation showing that PU.1-orthogonal <code>IPSI</code>/<code>MSIS_IFN_IP</code> (red) uniquely predict neutropenia (adjusted for age, blasts, and PU.1 Subset D; <em>P</em>=0.0077), head-to-head OS (HR=1.53, <em>P</em>=0.0213), and pooled AZA resistance (n=83, AUC=0.645, <em>P</em>=0.0236), whereas <em>Blood</em> 2026 PU.1 Subset D (blue) is null across all three endpoints (<em>P</em>=0.752, 0.937, 0.389).
  </div>
</div>

<div class="page-break"></div>
<h2>3. Supplementary Tables S1–S10 (Key Audited Summaries)</h2>
<p>Each supplementary table below carries its complete title and core audited summary statistics. Complete multi-sheet, gene-level, and event-level tables are supplied in the accompanying Excel workbooks (<code>Supplementary_Table_S1.xlsx</code> to <code>Supplementary_Table_S10.xlsx</code>).</p>

',
df_to_html_table(tS1, max_rows = 25, max_cols = 6,
                 caption = "Supplementary Table S1. Master Inventory of All 23 Multi-Omics Cohorts Across Six Anatomical and Clinical Layers.",
                 footnote = "Full spreadsheet: Supplementary_Table_S1_Master_Cohort_Inventory.xlsx."),
df_to_html_table(tS2, max_rows = 15, max_cols = 9,
                 caption = "Supplementary Table S2. Multi-Cohort Cutaneous Specificity Filtering and External Validation ROC-AUCs (GSE245639, GSE298908, GSE190335, GSE255248).",
                 footnote = "Full 4-sheet differential expression and Hallmark GSEA results: Supplementary_Table_S2_Cutaneous_Signatures_and_Specificity.xlsx."),
df_to_html_table(tS3, max_rows = 15, max_cols = 9,
                 caption = "Supplementary Table S3. Paired Blood-to-Skin Single-Cell Cross-Organ Ligand-Receptor Circuits in Sweet Syndrome (GSE291004; 55,769 Cells, 17 Paired Libraries).",
                 footnote = "Full 5-sheet M1/M2 partition, cell-type UCell scores, and paired neutrophil/fibroblast trajectories: Supplementary_Table_S3_Paired_BloodSkin_SingleCell_Deconvolution.xlsx."),
df_to_html_table(tS4a, max_rows = 10, max_cols = 10,
                 caption = "Supplementary Table S4A. CosMx Subcellular Spatial Transcriptomics (GSE297091): Opposing Dermal Fibroblast Expression Gradients Relative to Activated IL1B+ Neutrophils (n=3,887 Sweet Fibroblasts).",
                 footnote = "Includes spillover-free 25-50 um paracrine annulus. Full 11-sheet spatial dataset: Supplementary_Table_S4_CosMx_Spatial_Colocalization.xlsx."),
df_to_html_table(tS4b, max_rows = 12, max_cols = 9,
                 caption = "Supplementary Table S4B. CosMx Subcellular Spatial Transcriptomics (GSE297091): Biopsy-Scale 1,000x Fixed-Topology Fibroblast Spatial Permutations (r = 50 um).",
                 footnote = "Within-FOV micro-scale permutations (CXCL12 exclusion Z=-6.27, P=0.001) and 30-um L-R niche coupling across 17,604 neutrophils are in Supplementary_Table_S4_CosMx_Spatial_Colocalization.xlsx."),
df_to_html_table(tS5, max_rows = 15, max_cols = 9,
                 caption = "Supplementary Table S5. Three-Compartment VEXAS Cascade Calibration ROC-AUC Summary (Bone Marrow Edited HSPCs -> Peripheral Blood Myeloid -> Cutaneous Lesions).",
                 footnote = "Full 106-gene MSIS axis membership, M1/M2 partition, and Cohen d cascade table: Supplementary_Table_S5_ThreeCompartment_Cascade_and_MSIS.xlsx."),
df_to_html_table(tS6a, max_rows = 12, max_cols = 6,
                 caption = "Supplementary Table S6A. Non-VEXAS SLI-MDS Primary Mechanism H2: Top Patient-Level KisSplice Intron-Retention Correlations (GSE220518, n=185 LR-MDS).",
                 footnote = "Full 6-sheet cohort subtyping, somatic mutation enrichment, and GMP vs CMP tables: Supplementary_Table_S6_NonVEXAS_SLI_MDS_Mechanisms.xlsx."),
df_to_html_table(tS6b, max_rows = 12, max_cols = 6,
                 caption = "Supplementary Table S6B. Non-VEXAS SLI-MDS Primary Mechanism H3: Top Transposable-Element/ERV Subfamily Correlations with RIG-I, IFN, and Immunoproteasome Pathways (MDS_MOFA, n=94).",
                 footnote = "Complete correlation matrix across all 67 TE subfamilies: Supplementary_Table_S6_NonVEXAS_SLI_MDS_Mechanisms.xlsx."),
df_to_html_table(tS7a, max_rows = 18, max_cols = 9,
                 caption = "Supplementary Table S7A. Multivariable Cytopenia and RBC Transfusion Dependence Models in Zero-Overlap Purified CD34+ Cohorts (GSE58831 and GSE114922; Significant P_MV < 0.05 Shown).",
                 footnote = "Models adjusted for age, sex, and marrow blasts%. Full cytopenia and survival tables: Supplementary_Table_S7_Clinical_Cytopenia_Mediation_Survival.xlsx."),
df_to_html_table(tS7b, max_rows = 10, max_cols = 9,
                 caption = "Supplementary Table S7B. Causal Mediation Analysis Testing Direct (ADE) Versus Bystander-Apoptosis-Mediated (ACME) Effects of MSIS on Cytopenia and Transfusion Dependence (GSE58831).",
                 footnote = "Nonparametric bootstrap mediation (1,000 simulations). Full outcomes: Supplementary_Table_S7_Clinical_Cytopenia_Mediation_Survival.xlsx."),
df_to_html_table(tS8a, max_rows = 14, max_cols = 7,
                 caption = "Supplementary Table S8A. Baseline MSIS Sub-Axes Versus Azacitidine Response in Pooled Four-Cohort Purified CD34+ Meta-Analysis (n=83) and GSE272173 Hematologic Improvement Subset (n=11).",
                 footnote = "Full per-cohort baseline, paired pre/post trajectories, and druggable target tables: Supplementary_Table_S8_Azacitidine_Remodeling_and_Drug_Reversal.xlsx."),
df_to_html_table(tS8b, max_rows = 18, max_cols = 9,
                 caption = "Supplementary Table S8B. Exploratory Hypothesis-Generating Drug Reversal Screen in UBA1-M41V THP-1 Macrophages (GSE295539, Nat Cell Biol 2026; n=1/Inhibitor).",
                 footnote = "Note: n=1 replicate per compound (exploratory only); primary human macrophage H151 selectively reduced CXCL10 (-1.39 log2FC). Full table: Supplementary_Table_S8_Azacitidine_Remodeling_and_Drug_Reversal.xlsx."),
df_to_html_table(tS9a, max_rows = 15, max_cols = 5,
                 caption = "Supplementary Table S9A. Minimal 12+1-Gene Clinical MSIS-Lite Panel Definition and Clinical Assay Modalities.",
                 footnote = "12 upregulated genes spanning all four MSIS axes plus constitutive proteasome denominator PSMB7."),
df_to_html_table(tS9b, max_rows = 12, max_cols = 10,
                 caption = "Supplementary Table S9B. Cross-Cohort Concordance and Classification Benchmark of the Minimal 12+1-Gene MSIS-Lite Panel Across Seven Skin and Marrow Cohorts.",
                 footnote = "2,000x bootstrap 95% confidence intervals. Full workbook: Supplementary_Table_S9_MSIS_Lite_Clinical_Panel_Benchmark.xlsx."),
df_to_html_table(tS10a, max_rows = 12, max_cols = 9,
                 caption = "Supplementary Table S10A. GSE196052 Real-Patient VEXAS BM CD34+ Single-Cell Matched-Lineage Audit (98,609 QC Cells; 9 VEXAS vs 4 Age-Matched HD).",
                 footnote = "Includes donor sensitivity excluding acute-IFN outlier HD2. Full 9-sheet audit: Supplementary_Table_S10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx."),
df_to_html_table(tS10b, max_rows = 8, max_cols = 10,
                 caption = "Supplementary Table S10B. H1 Calibration: Human Myeloid UBA1-Knockdown Stress Signature (U937+THP-1) Correlations Across All Four Non-VEXAS MDS Cohorts.",
                 footnote = "Demonstrates 4/4 positive cohort replication of functional proteostasis stress despite inconsistent static UBA1 mRNA."),
df_to_html_table(tS10c, max_rows = 22, max_cols = 8,
                 caption = "Supplementary Table S10C. Causal Human MDS-L Perturbation GSEA (SPI1 CRISPR-KO and DB2115 8 h / 20 h; Blood 2026 MMC3).",
                 footnote = "Proves genetic SPI1-KO collapses Subset D and MSIS_Homing while sparing MSIS_IFN_IP, whereas 20-h DB2115 suppresses both axes."),
df_to_html_table(tS10d, max_rows = 10, max_cols = 5,
                 caption = "Supplementary Table S10D. Head-to-Head Clinical Differentiation of PU.1-Orthogonal IPSI/MSIS_IFN_IP Versus Blood 2026 PU.1 Subset D Across Neutropenia, Overall Survival, and Pooled AZA Resistance.",
                 footnote = "Complete quadrant, incremental TD LRT, and 4-cohort correlation sheets: Supplementary_Table_S10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx."),
'
<div class="page-break"></div>
<h2>4. Supplementary References</h2>
<ol class="ref-list">
  <li>[S1] Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. <em>Genome Biol</em>. 2014;15(12):550.</li>
  <li>[S2] Korsunsky I, Millard N, Fan J, Slowikowski K, Zhang F, Wei K, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. <em>Nat Methods</em>. 2019;16(12):1289-1296.</li>
  <li>[S3] Hao Y, Stuart T, Kowalski MH, Choudhary S, Hoffman P, Hartman A, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. <em>Nat Biotechnol</em>. 2024;42(2):293-304.</li>
  <li>[S4] Andreatta M, Carmona SJ. UCell: Robust and scalable single-cell gene signature scoring. <em>Comput Struct Biotechnol J</em>. 2021;19:3796-3798.</li>
  <li>[S5] Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample scoring of molecular phenotypes. <em>BMC Bioinformatics</em>. 2018;19(1):404.</li>
  <li>[S6] He S, Bhatt R, Brown C, Brown EA, Buhr DL, Chantranuvatana K, et al. High-plex imaging of RNA and proteins at subcellular resolution in fixed tissue by spatial molecular imaging. <em>Nat Biotechnol</em>. 2022;40(12):1794-1806.</li>
  <li>[S7] Subramanian A, Tamayo P, Mootha VK, Mukherjee S, Ebert BL, Gillette MA, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. <em>Proc Natl Acad Sci U S A</em>. 2005;102(43):15545-15550.</li>
  <li>[S8] Imai K, Keele L, Tingley D, Yamamoto T. Comment on Pearl: Practical implications of theoretical results for causal mediation analysis. <em>Psychol Methods</em>. 2014;19(4):482-487.</li>
</ol>
</body>
</html>
')

html_out <- file.path(sub_root, "03_Supplementary_Appendix_Haematologica.html")
pdf_out  <- file.path(sub_root, "03_Supplementary_Appendix_Haematologica.pdf")
writeLines(html_doc, html_out, useBytes = TRUE)
cat("Wrote self-contained HTML ->", html_out, "\n")

# Copy to ASCII temp path to avoid Windows Chrome CLI Unicode/space parsing quirks
tmp_html <- file.path(tempdir(), "haematologica_supp_appendix.html")
tmp_pdf  <- file.path(tempdir(), "haematologica_supp_appendix.pdf")
file.copy(html_out, tmp_html, overwrite = TRUE)
chrome <- "C:/Program Files/Google/Chrome/Application/chrome.exe"
if (!file.exists(chrome)) chrome <- "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"
cmd_args <- c("--headless=new", "--disable-gpu", "--no-pdf-header-footer",
              paste0("--print-to-pdf=", normalizePath(tmp_pdf, winslash = "\\", mustWork = FALSE)),
              paste0("file:///", gsub("\\\\", "/", normalizePath(tmp_html))))
rc <- system2(chrome, args = cmd_args, stdout = TRUE, stderr = TRUE)
if (file.exists(tmp_pdf) && file.info(tmp_pdf)$size > 50000) {
  file.copy(tmp_pdf, pdf_out, overwrite = TRUE)
  cat(sprintf("SUCCESS: Compiled %s (%.2f MB)\n", pdf_out, file.info(pdf_out)$size / 1e6))
  unlink(html_out); unlink(tmp_html); unlink(tmp_pdf)
} else {
  cat("Chrome output:\n", paste(rc, collapse = "\n"), "\n")
  stop("Failed to compile Supplementary Appendix PDF!")
}
