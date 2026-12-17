# Generate Master Table S1: Complete Inventory of All 23 Cohorts Used Across Phases 0-6 & Calibration Audit
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"

t1 <- data.table(
  Layer = c(
    rep("1. Cutaneous Lesion (Skin)", 4),
    rep("2. Paired Blood-Skin Single-Cell & Spatial", 2),
    rep("3. VEXAS / UBA1 Causal & Cascade Benchmark", 5),
    rep("4. Non-VEXAS MDS Bone Marrow (Bulk + Multi-Omics)", 5),
    rep("5. Non-VEXAS MDS Bone Marrow (Single-Cell & Sorted Progenitors)", 3),
    rep("6. MDS HMA (Azacitidine) CD34+ Therapy Cohorts", 4)
  ),
  Cohort_ID = c(
    "GSE245639", "GSE298908", "GSE190335", "GSE255248",
    "GSE291004", "GSE297091",
    "GSE272578", "GSE160268", "GSE196052", "GSE295539", "GSE238153",
    "GSE298019 / GSE298020", "GSE220518", "GSE114922", "GSE58831 (Gerstung2015)", "MDS_MOFA_KarimiLab",
    "GSE180298", "GSE178840", "GSE169426",
    "GSE274999", "GSE76203", "GSE272173", "GSE77750"
  ),
  Source_Location = c(
    rep("External GEO -> C:/omics_data_repos/", 11),
    rep("Pre-existing Local C:/omics_data_repos/", 12)
  ),
  Tissue_Platform = c(
    "FFPE Skin Bulk RNA-seq (GPL24676)", "Skin Bulk RNA-seq (GPL24676)", "LCM Dermis Microarray (GPL23126)", "Skin NanoString 599-gene (GPL31171)",
    "10x scRNA-seq (6 Affected Skin, 5 Unaffected Skin, 6 Blood Neutrophils)",
    "NanoString CosMx SMI Spatial (993-plex RNA + 4-plex PanCK/CD45/SMA/B2M IF)",
    "Edited Human HSPCs (24h/7d) + VEXAS Monocytes RNA-seq", "Sorted Blood Neutrophils, CD14+ Mono, CD14-, Whole Blood RNA-seq",
    "Patient BM CD34+ scRNA-seq (103k cells) + 4 Human Blood Cell Lines UBA1-KD Bulk RNA-seq",
    "Human THP-1 M41V UPRi (n=1/drug exploratory) & Primary CD14+ M41V/L/T + H151 STINGi RNA-seq", "Mouse BM LSK TAK-243 (UBA1i) RNA-seq (MGI 1:1 orthologs)",
    "Pure MACS-Sorted BM CD34+ RNA-seq + 36 mutations + IPSS-M + Progression + MDS-L SPI1-KO/DB2115 DEGs (Blood 2026)",
    "LR-MDS BM RNA-seq + 2.8 GB KisSplice Splicing Events (SF3B1/SRSF2/U2AF1)",
    "Pure BM CD34+ RNA-seq + CBC + Transfusion_Dep + Splicing mutations", "Pure BM CD34+ Microarray (GPL570) + CBC + Transfusion_Dep + OS + 43 muts",
    "MDS BMMNC Multi-Omics (67 TE/ERV subfamilies + Singscores + OS/LFS)",
    "BM CD34+ scRNA-seq (116,941 cells: 5 Young HC, 3 Elderly HC, 4 MDS)", "Sorted BM CMP (n=26) vs GMP (n=25) MDS RNA-seq", "BM CD34+ scRNA-seq (13,077 cells: 2 SF3B1-MDS vs 2 HC)",
    "BM CD34+ Longitudinal AZA RNA-seq (C1D1, C1D8, Post-6C, Oral D21)", "BM CD34+ AZA Pre-treatment & C6D28 RNA-seq",
    "BM CD34+ Paired PRE/POST-AZA RNA-seq (Blast-R & Hematologic HI-R + CBC)", "BM CD34+ AZA Baseline Microarray (GPL10558)"
  ),
  Sample_Size = c(
    "25 (6 VEXAS, 4 MDS-cutis, 5 Idio-SS, 5 LC, 5 HC)", "113 (45 Sweet, 58 PG, 10 HC)", "23 (3 Refractory SS, 6 Other SS, 14 HC)", "95 (9 ND, 8 HC, 78 other skin diseases)",
    "17 libraries (~55k cells, 7 Sweet patients)",
    "7 annotated FFPE subjects (5 Sweet/15 FOVs, 2 HC/4 FOVs; 39,406 QC cells; 2 NA cores excluded)",
    "19 (11 edited HSPCs + 8 monocytes)", "41 (8 neu, 7 CD14+, 7 CD14-, 19 WB)",
    "13 BM CD34+ donors (9 VEXAS vs 4 age-matched HD; 98,609 QC cells) + 22 bulk cell-line libraries",
    "43 (THP-1 & primary human macrophages/monocytes)", "8 (4 TAK-243 vs 4 Vehicle)",
    "357 pure CD34+ patients (167 LR-MDS, 42 HR-MDS, 148 sAML) + MDS-L perturbation tables", "192 LR-MDS (185 with KisSplice profiles)", "90 (82 MDS + 8 HC)", "176 (159 MDS + 17 HC; 0 overlap with GSE114922)", "94 MDS BMMNC",
    "12 donors (116,941 cells)", "51 sorted progenitor samples", "4 donors (13,077 cells)",
    "52 (18 baseline + paired C1D8/C6/Oral)", "33 (19 baseline + 14 C6D28)", "31 (14 paired PRE/POST-AZA + 3 HC)", "42 (32 baseline + 10 HC)"
  ),
  Primary_Role = c(
    "Phase 1: MC vs VEXAS convergence & non-blastic vs LC filter", "Phase 1: Large-N Sweet vs PG specificity filter",
    "Phase 1: External epidermis-free dermis & refractory SS validation", "Phase 1: Pan-inflammatory skin specificity benchmark (notes CLE/LP IFN overlap)",
    "Phase 2: Single-cell M1/M2 proof, blood->skin neutrophil transition & L-R circuits",
    "Phase 2B: Micron-scale IFN/CXCL+ Fibroblast vs CXCL12+ Distal Fibroblast colocalization & 30 um L-R niches",
    "Phase 3: Causal 24h->7d HSPC temporal cascade & monocyte validation", "Phase 3: Circulating neutrophil & CD14+ monocyte priming validation",
    "Phase 3D: Real-patient VEXAS CD34+ lineage audit (ATF4/S100A8-9/GMP expansion vs treated-BM IPSI suppression) & human myeloid UBA1-KD stress signature",
    "Phase 6: Exploratory drug reversal benchmark (THP-1 UPRi n=1/drug; Primary Mac H151 CXCL10)", "Phase 4: Negative/exploratory murine TAK-243 pharmacological contrast",
    "Phase 4-5 & 4D: Primary pure CD34+ non-VEXAS SLI-MDS discovery, LR vs HR/sAML, Blood 2026 PU.1 Subset D benchmark & causal SPI1-KO/DB2115 test",
    "Phase 4: Primary mechanism H2 (KisSplice Intron Retention vs IPSI & RIG-I)",
    "Phase 4-5: Pure CD34+ HSPC-intrinsic replication & CBC/TD validation", "Phase 4-5: Cross-platform CD34+ replication, CBC/TD mediation, PU.1-orthogonal ANC/OS benchmark",
    "Phase 4-5: Primary mechanism H3 (ERV/TE viral mimicry vs RIG-I/IFN/IPSI & MV OS)",
    "Phase 4: Clonal MDS vs Elderly inflammaging single-cell lineage map", "Phase 4: GMP vs CMP progenitor bottleneck localization", "Phase 4: SF3B1-MDS CD34+ single-cell cross-check",
    "Phase 6: Pooled AZA baseline + early C1D1->C1D8 temporal dynamics", "Phase 6: Pooled AZA baseline (C6D28 NR batch-flagged in QC)",
    "Phase 6: Paired PRE/POST AZA remodeling vs Blast-R, HI-R & Delta-Hb", "Phase 6: Cross-platform microarray AZA baseline validation"
  )
)

wb <- createWorkbook()
addWorksheet(wb, "Master_Cohort_Inventory"); writeData(wb, "Master_Cohort_Inventory", t1)
saveWorkbook(wb, file.path(ws, "04_tables/TableS1_Master_Cohort_Inventory.xlsx"), overwrite = TRUE)
write.csv(t1, file.path(ws, "04_tables/TableS1_Master_Cohort_Inventory.csv"), row.names = FALSE)
cat("Saved TableS1_Master_Cohort_Inventory (23 cohorts; GSE298019 corrected to Pure CD34+ & GSE196052 transparently included).\n")
