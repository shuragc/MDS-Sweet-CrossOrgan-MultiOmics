source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
suppressPackageStartupMessages(library(readxl))

cat("=== 1. GSE114922 OVERLAP COLS ===\n")
g11c <- fread("C:/omics_data_repos/GSE114922/非测序数据/GSE114922_CD34_metadata_enriched.csv")
print(table(g11c$overlap_with_B2_main_candidate, useNA = "ifany"))
print(head(g11c[overlap_with_B2_main_candidate != "" & !is.na(overlap_with_B2_main_candidate), .(gsm, title, patient_id, overlap_with_other_cohort_exact_id, overlap_with_B2_main_candidate)], 10))

cat("\n=== 2. GSE190335 SERIES MATRIX EXPRESSION TABLE ===\n")
con <- gzfile("C:/omics_data_repos/GSE190335/测序数据/GSE190335_series_matrix.txt.gz", "rt")
lines <- readLines(con, warn = FALSE); close(con)
b <- which(grepl("^!series_matrix_table_begin", lines))[1]
e <- which(grepl("^!series_matrix_table_end", lines))[1]
cat("GSE190335 table lines:", b, "to", e, "n_rows:", e - b - 2, "\n")
cat("Header:", substr(lines[b + 1], 1, 120), "\n")
cat("Row1:", substr(lines[b + 2], 1, 120), "\n")

cat("\n=== 3. GSE255248 SERIES MATRIX EXPRESSION TABLE ===\n")
con <- gzfile("C:/omics_data_repos/GSE255248/非测序数据/GSE255248_series_matrix.txt.gz", "rt")
lines2 <- readLines(con, warn = FALSE); close(con)
b2 <- which(grepl("^!series_matrix_table_begin", lines2))[1]
e2 <- which(grepl("^!series_matrix_table_end", lines2))[1]
cat("GSE255248 table lines:", b2, "to", e2, "n_rows:", e2 - b2 - 2, "\n")
cat("Header:", substr(lines2[b2 + 1], 1, 120), "\n")
cat("Row1:", substr(lines2[b2 + 2], 1, 120), "\n")

cat("\n=== 4. CHECK GSE274999, GSE76203, GSE272173, GSE77750 METADATA ===\n")
m274 <- parse_geo_series_matrix_meta("C:/omics_data_repos/GSE274999/非测序数据/GSE274999_series_matrix.txt.gz")
cat("GSE274999 meta:", nrow(m274), "cols:", paste(names(m274), collapse = ", "), "\n")
print(head(m274[, 1:min(7, ncol(m274))], 4))

g76c <- fread("C:/omics_data_repos/GSE76203/非测序数据/GSE76203_clin.txt")
cat("GSE76203 clin nrow:", nrow(g76c), "\n")
print(table(g76c$`treatment stage:ch1`, g76c$`phenotype:ch1`, useNA = "ifany"))

g272c <- as.data.table(read_excel("C:/omics_data_repos/GSE272173/非测序数据/GSE272173 clinical.xlsx", skip = 2))
cat("GSE272173 clin nrow:", nrow(g272c), "cols:", paste(names(g272c), collapse = " | "), "\n")
print(head(g272c[, 1:min(10, ncol(g272c))], 6))
g272m <- fread("C:/omics_data_repos/GSE272173/非测序数据/GSE272173_clin.txt")
cat("GSE272173_clin.txt:", nrow(g272m), "cols:", paste(names(g272m), collapse = ", "), "\n")
print(head(g272m, 5))

g77c <- fread("C:/omics_data_repos/GSE77750/非测序数据/GSE77750_clinical.txt")
cat("GSE77750_clinical.txt:", nrow(g77c), "cols:", paste(names(g77c)[1:min(12, ncol(g77c))], collapse = ", "), "\n")
print(head(g77c[, .(geo_accession, title, `group:ch1`, `diagnosis:ch1`)], 5))
