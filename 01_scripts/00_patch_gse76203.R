source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
suppressPackageStartupMessages(library(edgeR))
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
mapper <- readRDS(file.path(ws, "02_derived_data/hgnc_mapper.rds"))
local_mds <- readRDS(file.path(ws, "02_derived_data/local_mds_cohorts.rds"))
meta76 <- fread("C:/omics_data_repos/GSE76203/非测序数据/GSE76203_clin.txt")
raw76  <- fread("C:/omics_data_repos/GSE76203/测序数据/GSE76203.txt")
g76    <- ensembl_to_hgnc(raw76[[1]], mapper)
cnt76  <- as.matrix(raw76[, -1, with = FALSE]); storage.mode(cnt76) <- "numeric"
cnt76  <- collapse_matrix_by_gene(cnt76, g76, mode = "sum")
common76 <- intersect(meta76$geo_accession, colnames(cnt76))
meta76 <- meta76[match(common76, geo_accession)]
cnt76  <- cnt76[, common76, drop = FALSE]
cnt76  <- cnt76[rowSums(is.na(cnt76)) == 0, , drop = FALSE]
logcpm76 <- cpm(calcNormFactors(DGEList(counts = round(cnt76))), log = TRUE, prior.count = 1)
meta76[, patient_id := sub(" .*$", "", title)]
local_mds$GSE76203 <- list(expr = logcpm76, counts = cnt76, meta = meta76)
saveRDS(local_mds, file.path(ws, "02_derived_data/local_mds_cohorts.rds"))
cat("Patched GSE76203 in local_mds_cohorts.rds:", nrow(logcpm76), "official HGNC genes x", ncol(logcpm76), "samples\n")
