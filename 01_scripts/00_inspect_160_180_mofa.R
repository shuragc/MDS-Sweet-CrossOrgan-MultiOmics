source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")

cat("=== 1. GSE160268 (VEXAS Blood/Neutrophil/CD14+ Monocyte) ===\n")
m160 <- parse_geo_series_matrix_meta("C:/omics_data_repos/GSE160268/非测序数据/GSE160268_series_matrix.txt.gz")
cat("m160:", nrow(m160), "cols:", paste(names(m160), collapse = ", "), "\n")
print(head(m160[, 1:min(6, ncol(m160))], 8))
neu160 <- fread("C:/omics_data_repos/GSE160268/测序数据/GSE160268_DESeq_neu.matrix.txt.gz", nrows = 5)
cat("neu160 cols:", ncol(neu160), "names:", paste(names(neu160)[1:min(10, ncol(neu160))], collapse = ", "), "\n")
cd14_160 <- fread("C:/omics_data_repos/GSE160268/测序数据/GSE160268_DESeq_CD14plus.matrix.txt.gz", nrows = 5)
cat("cd14_160 cols:", ncol(cd14_160), "names:", paste(names(cd14_160)[1:min(10, ncol(cd14_160))], collapse = ", "), "\n")

cat("\n=== 2. LOCAL GSE180298 scRNA METADATA (MDS vs Elderly vs Young HC) ===\n")
for (fn in c("GSE180298_mds_metadata.txt.gz", "GSE180298_elderly_metadata.txt.gz", "GSE180298_young_metadata.txt.gz")) {
  dt <- fread(file.path("C:/omics_data_repos/GSE180298/非测序数据", fn), nrows = 5)
  cat(fn, "cols:", paste(names(dt), collapse = ", "), "\n")
  print(head(dt, 2))
}

cat("\n=== 3. LOCAL MDS_MOFA_KarimiLab DETAILS ===\n")
e <- new.env()
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_TE_df_newCat.Rda", envir = e)
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_singscores_df_newCat.Rda", envir = e)
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_clinical_df_newCat.Rda", envir = e)
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_genotype_df_newCat.Rda", envir = e)
cat("clinical_bmmnc cols:", paste(names(e$clinical_bmmnc), collapse = ", "), "\n")
print(head(e$clinical_bmmnc, 3))
cat("bmmnc_te_df rownames (first 20):", paste(head(rownames(e$bmmnc_te_df), 20), collapse = ", "), "\n")
cat("singscore_bmmnc rownames (IFN/inflamm/proteas):", paste(grep("IFN|INTERF|INFLAM|TNF|PROTEA|STING|UPR|MYELOID|JAK|IL1|IL6|NFK", rownames(e$singscore_bmmnc), ignore.case = TRUE, value = TRUE), collapse = ", "), "\n")
