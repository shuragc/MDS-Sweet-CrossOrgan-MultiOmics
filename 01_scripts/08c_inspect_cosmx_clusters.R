# =============================================================================
# 08c_inspect_cosmx_clusters.R
# Inspect exact marker genes & protein IF of every cluster in GSE297091 CosMx
# to guarantee 100% anatomically & molecularly pure cell-type annotation
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
})

base_dir <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
raw_root <- "C:/omics_data_repos/GSE297091"
dir_der  <- file.path(base_dir, "02_derived_data")
source(file.path(base_dir, "01_scripts", "00_utils_harmonize_and_score.R"))

fov_meta <- fread(file.path(raw_root, "非测序数据", "GSM8983566_Skin_fov_sample_metadata.csv.gz"))
cell_md  <- fread(file.path(raw_root, "非测序数据", "GSM8983566_Skin_metadata_file.csv.gz"))
expr_dt  <- fread(file.path(raw_root, "测序数据",   "GSM8983566_Skin_exprMat_file.csv.gz"))

expr_dt <- expr_dt[cell_ID > 0]
md <- merge(cell_md, fov_meta[, .(fov, condition, sample_number)], by = "fov", all.x = TRUE)
md[, cell_key := paste0("FOV", fov, "_C", cell_ID)]
expr_dt[, cell_key := paste0("FOV", fov, "_C", cell_ID)]
md <- md[condition %in% c("sweet's syndrome", "healthy control")]
md[, Disease := ifelse(condition == "sweet's syndrome", "Sweet", "Healthy")]

all_cols  <- setdiff(names(expr_dt), c("fov", "cell_ID", "cell_key"))
neg_cols  <- grep("^NegPrb|^SystemControl|^Negative", all_cols, value = TRUE)
gene_cols <- setdiff(all_cols, neg_cols)

idx_e <- match(md$cell_key, expr_dt$cell_key)
md <- md[!is.na(idx_e)]; idx_e <- idx_e[!is.na(idx_e)]
expr_mat <- as.matrix(expr_dt[idx_e, ..gene_cols])
neg_mat  <- as.matrix(expr_dt[idx_e, ..neg_cols])
rownames(expr_mat) <- md$cell_key
hgnc <- readRDS(file.path(dir_der, "hgnc_mapper.rds"))
colnames(expr_mat) <- harmonize_symbols(gene_cols, hgnc)

md[, total_counts := rowSums(expr_mat)]
md[, n_genes := rowSums(expr_mat > 0)]
md[, neg_counts := rowSums(neg_mat)]
md[, neg_frac := neg_counts / pmax(1, total_counts + neg_counts)]
keep <- md$total_counts >= 10 & md$n_genes >= 5 & md$neg_counts <= 2 & md$neg_frac <= 0.15
md <- md[keep]; expr_mat <- expr_mat[keep, ]

counts_sp <- Matrix::t(Matrix::Matrix(expr_mat, sparse = TRUE))
seu <- CreateSeuratObject(counts = counts_sp, meta.data = as.data.frame(md, row.names = md$cell_key))
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 1000, verbose = FALSE)
seu <- ScaleData(seu, features = rownames(seu), verbose = FALSE)
seu <- RunPCA(seu, features = rownames(seu), npcs = 25, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.8, verbose = FALSE)

data_m <- GetAssayData(seu, layer = "data")
md_cl <- as.data.table(seu@meta.data, keep.rownames = "cell_id")
md_cl <- md_cl[, !duplicated(names(md_cl)), with = FALSE]
md_cl[, z_PanCK := as.numeric(scale(log1p(Mean.PanCK))), by = fov]
md_cl[, z_CD45  := as.numeric(scale(log1p(Mean.CD45))),  by = fov]
md_cl[, z_SMA   := as.numeric(scale(log1p(Mean.SMA))),   by = fov]

# Key diagnostic canonical genes
diag_g <- intersect(c("S100A8","S100A9","CSF3R","IL1B","IL1RN","CXCL8","FPR1","CCR1","CD68","CD14","CD163","C1QA",
                      "COL1A1","COL3A1","DCN","LUM","CXCL1","CXCL12","KRT14","KRT5","KRT1","PECAM1","VWF","ACTA2","TAGLN",
                      "CD3E","TRAC","NKG7","MZB1","IGKC","TPSAB1","CPA3"), rownames(data_m))

cat("=== Detailed Per-Cluster Marker Expression (Mean LogNorm) ===\n")
cls_ids <- sort(unique(md_cl$seurat_clusters))
rows <- list()
for (cl in cls_ids) {
  ii <- which(md_cl$seurat_clusters == cl)
  jj <- which(md_cl$seurat_clusters != cl)
  m_in  <- Matrix::rowMeans(data_m[, ii, drop = FALSE])
  m_out <- Matrix::rowMeans(data_m[, jj, drop = FALSE])
  diff_v <- m_in - m_out
  top8 <- names(sort(diff_v, decreasing = TRUE))[1:10]
  rows[[as.character(cl)]] <- data.table(
    Cluster = as.character(cl),
    N = length(ii),
    Pct_Sw = round(100 * mean(md_cl$Disease[ii] == "Sweet"), 1),
    Med_UMI = median(md_cl$total_counts[ii]),
    Area = round(median(md_cl$Area[ii]), 0),
    zPanCK = round(mean(md_cl$z_PanCK[ii]), 2),
    zCD45  = round(mean(md_cl$z_CD45[ii]),  2),
    zSMA   = round(mean(md_cl$z_SMA[ii]),   2),
    Top10_Enriched_Genes = paste(top8, collapse = ", ")
  )
}
print(rbindlist(rows), nrows = 40)

# Also print exact cluster means for key canonical markers
cat("\n=== Canonical Marker Means by Cluster ===\n")
mat_cl <- sapply(cls_ids, function(cl) Matrix::rowMeans(data_m[diag_g, which(md_cl$seurat_clusters == cl), drop = FALSE]))
colnames(mat_cl) <- paste0("C", cls_ids)
print(round(mat_cl, 2))
