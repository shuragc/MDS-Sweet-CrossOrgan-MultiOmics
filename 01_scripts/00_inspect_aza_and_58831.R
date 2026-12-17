suppressPackageStartupMessages({ library(data.table); library(readxl) })
cat("=== GSE77750_clinical.txt ===\n")
g77 <- fread("C:/omics_data_repos/GSE77750/非测序数据/GSE77750_clinical.txt")
cat("cols:", paste(names(g77), collapse = " | "), "\n")
print(head(g77[, .(geo_accession, title, characteristics_ch1, characteristics_ch1.1, characteristics_ch1.2)], 5))
load("C:/omics_data_repos/GSE77750/测序数据/GSE77750.rda", envir = e77 <- new.env())
cat("GSE77750 exprset dim:", paste(dim(e77$exprset), collapse = "x"), "first5 rows:", paste(head(rownames(e77$exprset), 5), collapse = ", "), "first5 cols:", paste(head(colnames(e77$exprset), 5), collapse = ", "), "\n")

cat("\n=== GSE272173.rda ===\n")
load("C:/omics_data_repos/GSE272173/测序数据/GSE272173.rda", envir = e272 <- new.env())
cat("objs:", paste(ls(e272), collapse = ", "), "\n")
for (nm in ls(e272)) {
  o <- get(nm, envir = e272)
  cat("  ", nm, class(o)[1], paste(dim(o), collapse = "x"), "\n")
  if (is.data.frame(o) || is.matrix(o)) {
    cat("   rows:", paste(head(rownames(o), 5), collapse = ", "), "cols:", paste(head(colnames(o), 6), collapse = ", "), "\n")
  }
}

cat("\n=== GSE272173.tsv & clinical pairing ===\n")
g272t <- fread("C:/omics_data_repos/GSE272173/测序数据/GSE272173.tsv", nrows = 3)
cat("GSE272173.tsv cols:", paste(names(g272t), collapse = ", "), "\n")

cat("\n=== GSE114922 vs GSE58831 CLINICAL OVERLAP CHECK ===\n")
g11 <- fread("C:/omics_data_repos/GSE114922/非测序数据/GSE114922_CD34_metadata_enriched.csv")
g58 <- as.data.table(read_excel("C:/omics_data_repos/GSE58831/非测序数据/GSE58831_clinical_survival.xlsx"))
cat("g11 CBC/age/sex cols:", paste(grep("age|sex|gender|hb|haem|anc|plt|transf|sf3b1|srsf2", names(g11), ignore.case = TRUE, value = TRUE), collapse = ", "), "\n")
cat("g11 first 5 ages/Hb/PLT:", paste(head(g11$Age, 5), collapse = ","), "\n")
# Check numeric match of (Age, Hb, PLT, ANC) between g11 and g58
age_col_11 <- intersect(c("Age", "age", "age_years", "Age_years", "age_at_diagnosis"), names(g11))
cat("age_col_11:", paste(age_col_11, collapse = ","), "\n")
