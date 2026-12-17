# =============================================================================
# Phase 0B (Local Single-Cell & Sorted Progenitor Assets):
# 1. GSE178840: 51 sorted CMP/GMP MDS bulk RNA-seq samples
# 2. GSE180298: 12 BM CD34+ scRNA-seq (.h5) with author CellType annotations
#    (5 Young HC, 3 Elderly HC, 4 MDS) -> cell-level sparse matrix + pseudobulk
# 3. GSE169426: 4 BM CD34+ scRNA-seq (2 SF3B1-MDS + 2 HC)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(edgeR)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
mapper <- readRDS(file.path(dir_der, "hgnc_mapper.rds"))

# -----------------------------------------------------------------------------
# 1. GSE178840 (51 sorted CMP & GMP MDS samples)
# -----------------------------------------------------------------------------
cat("=== [1/3] Processing GSE178840 (Sorted CMP vs GMP MDS, n=51) ===\n")
dir178 <- "C:/omics_data_repos/GSE178840/测序数据/EZH2项目归档_20261030/data/geo/GSE178840/extracted"
f178 <- sort(list.files(dir178, pattern = "\\.txt\\.gz$", full.names = TRUE))
cat("  Found", length(f178), "files\n")
first_dt <- fread(f178[1], header = FALSE)
cat("  Sample file dims:", nrow(first_dt), "x", ncol(first_dt), "\n")
print(head(first_dt, 3))

# Read all 51 files cleanly
has_hdr <- suppressWarnings(is.na(as.numeric(first_dt[[2]][1])))
lst178 <- lapply(f178, function(fp) {
  d <- fread(fp, header = has_hdr, showProgress = FALSE)
  setnames(d, c("gene", "val"))
  d
})
genes_ref <- lst178[[1]]$gene
stopifnot(all(vapply(lst178, function(d) identical(d$gene, genes_ref), logical(1))))
mat178_raw <- do.call(cbind, lapply(lst178, function(d) as.numeric(d$val)))
bnames <- sub("\\.txt\\.gz$", "", basename(f178))
colnames(mat178_raw) <- bnames

# Remove HTSeq summary rows (__no_feature, etc.)
keep_g <- !grepl("^__", genes_ref) & !is.na(genes_ref) & genes_ref != ""
genes_clean <- genes_ref[keep_g]
if (mean(grepl("^ENSG", genes_clean)) > 0.5) {
  g178 <- ensembl_to_hgnc(genes_clean, mapper)
} else {
  g178 <- harmonize_symbols(genes_clean, mapper)
}
cnt178 <- collapse_matrix_by_gene(mat178_raw[keep_g, , drop = FALSE], g178, mode = "sum")
logcpm178 <- cpm(calcNormFactors(DGEList(counts = round(cnt178))), log = TRUE, prior.count = 1)

meta178 <- data.table(
  sample_id = bnames,
  gsm = sub("_.*$", "", bnames),
  compartment = ifelse(grepl("_CMP", bnames), "CMP", ifelse(grepl("_GMP", bnames), "GMP", "Other")),
  patient_num = sub("^.*_(CMP|GMP)", "", bnames)
)
cat("  Final GSE178840:", nrow(logcpm178), "genes x", ncol(logcpm178), "samples\n")
print(table(meta178$compartment))

# -----------------------------------------------------------------------------
# 2. GSE180298 (12 BM CD34+ scRNA-seq .h5: 5 Young HC, 3 Elderly HC, 4 MDS)
# -----------------------------------------------------------------------------
cat("\n=== [2/3] Processing GSE180298 (BM CD34+ scRNA-seq: Young/Elderly/MDS) ===\n")
dir180_seq <- "C:/omics_data_repos/GSE180298/测序数据"
dir180_meta <- "C:/omics_data_repos/GSE180298/非测序数据"

meta_y <- fread(file.path(dir180_meta, "GSE180298_young_metadata.txt.gz"))
meta_e <- fread(file.path(dir180_meta, "GSE180298_elderly_metadata.txt.gz"))
meta_m <- fread(file.path(dir180_meta, "GSE180298_mds_metadata.txt.gz"))
setnames(meta_y, 1, "cell_id"); meta_y[, condition := "Young_HC"]
setnames(meta_e, 1, "cell_id"); meta_e[, condition := "Elderly_HC"]
setnames(meta_m, 1, "cell_id"); meta_m[, condition := "MDS"]
meta180_all <- rbindlist(list(meta_y, meta_e, meta_m), use.names = TRUE)
meta180_all[, donor := sub("^.*_", "", cell_id)]
meta180_all[, barcode_bare := sub("_.*$", "", cell_id)]
cat("  Total annotated cells in GSE180298 metadata:", nrow(meta180_all), "\n")
print(table(meta180_all$condition, meta180_all$donor))

h5_files <- sort(list.files(dir180_seq, pattern = "\\.h5$", full.names = TRUE))
seu_list <- list()
for (hf in h5_files) {
  bn <- basename(hf)
  donor_id <- sub("^GSM\\d+_([^_]+)_filtered.*$", "\\1", bn)
  m_sub <- meta180_all[donor == donor_id]
  if (nrow(m_sub) == 0) {
    cat("  [WARN] No metadata for donor:", donor_id, "\n"); next
  }
  mat <- Read10X_h5(hf)
  if (is.list(mat)) mat <- mat[[1]]
  bc_clean <- sub("-\\d+$", "", colnames(mat))
  idx <- match(m_sub$barcode_bare, bc_clean)
  ok <- !is.na(idx)
  cat(sprintf("  Donor %-10s: matched %5d / %5d annotated cells\n", donor_id, sum(ok), nrow(m_sub)))
  mat_sub <- mat[, idx[ok], drop = FALSE]
  colnames(mat_sub) <- m_sub$cell_id[ok]
  # Harmonize rownames
  rn_h <- harmonize_symbols(rownames(mat_sub), mapper)
  keep_r <- !is.na(rn_h) & rn_h != "" & !duplicated(rn_h)
  mat_sub <- mat_sub[keep_r, , drop = FALSE]
  rownames(mat_sub) <- rn_h[keep_r]
  seu_list[[donor_id]] <- mat_sub
}

# Find common genes across all 12 donors and cbind sparse matrices
common_g180 <- Reduce(intersect, lapply(seu_list, rownames))
cat("  Common genes across 12 donors:", length(common_g180), "\n")
mat180_all <- do.call(cbind, lapply(seu_list, function(m) m[common_g180, , drop = FALSE]))
meta180_keep <- meta180_all[match(colnames(mat180_all), cell_id)]
stopifnot(identical(colnames(mat180_all), meta180_keep$cell_id))

# Build Donor x CellType pseudobulk (for clean rank-based singscore & differential comparison!)
meta180_keep[, pb_group := paste0(donor, "__", CellType)]
grp_tab <- table(meta180_keep$pb_group)
valid_pb <- names(grp_tab)[grp_tab >= 20]
pb_cols <- lapply(valid_pb, function(g) {
  idx <- which(meta180_keep$pb_group == g)
  Matrix::rowSums(mat180_all[, idx, drop = FALSE])
})
pb180_cnt <- do.call(cbind, pb_cols)
colnames(pb180_cnt) <- valid_pb
pb180_logcpm <- cpm(calcNormFactors(DGEList(counts = pb180_cnt)), log = TRUE, prior.count = 1)
pb180_meta <- unique(meta180_keep[pb_group %in% valid_pb, .(pb_group, donor, condition, CellType)])
pb180_meta[, n_cells := as.integer(grp_tab[pb_group])]
pb180_meta <- pb180_meta[match(colnames(pb180_logcpm), pb_group)]

# Also build Seurat object normalized for UCell single-cell scoring (keep compact)
seu180 <- CreateSeuratObject(counts = mat180_all, meta.data = as.data.frame(meta180_keep, row.names = meta180_keep$cell_id))
seu180 <- NormalizeData(seu180, verbose = FALSE)
cat("  Final GSE180298 Seurat:", nrow(seu180), "genes x", ncol(seu180), "cells | Pseudobulk:", ncol(pb180_logcpm), "donor-celltype groups\n")
print(table(meta180_keep$CellType, meta180_keep$condition))

# -----------------------------------------------------------------------------
# 3. GSE169426 (2 SF3B1-MDS + 2 HC BM CD34+ scRNA-seq)
# -----------------------------------------------------------------------------
cat("\n=== [3/3] Processing GSE169426 (SF3B1-MDS vs HC BM CD34+ scRNA-seq) ===\n")
dir169 <- "C:/omics_data_repos/GSE169426/测序数据"
prefixes169 <- c("GSM5202203_Ctrl1", "GSM5202204_Ctrl3", "GSM5202205_MDS2", "GSM5202206_MDS4")
pb169_list <- list()
for (pf in prefixes169) {
  mtx <- readMM(file.path(dir169, paste0(pf, "_matrix.mtx.gz")))
  genes_df <- fread(file.path(dir169, paste0(pf, "_genes.tsv.gz")), header = FALSE)
  bcs <- fread(file.path(dir169, paste0(pf, "_barcodes.tsv.gz")), header = FALSE)[[1]]
  g_sym <- harmonize_symbols(genes_df[[2]], mapper)
  keep <- !is.na(g_sym) & g_sym != "" & !duplicated(g_sym)
  mtx <- as(mtx[keep, , drop = FALSE], "CsparseMatrix")
  rownames(mtx) <- g_sym[keep]
  colnames(mtx) <- paste0(pf, "_", bcs)
  # Basic cell QC
  nfeat <- Matrix::colSums(mtx > 0)
  ncnt <- Matrix::colSums(mtx)
  mt_idx <- grep("^MT-", rownames(mtx))
  mt_pct <- if (length(mt_idx) > 0) 100 * Matrix::colSums(mtx[mt_idx, , drop = FALSE]) / pmax(1, ncnt) else rep(0, ncol(mtx))
  ok_c <- nfeat >= 300 & ncnt >= 500 & mt_pct < 15
  cat(sprintf("  %-18s: kept %5d / %5d cells\n", pf, sum(ok_c), ncol(mtx)))
  pb169_list[[pf]] <- mtx[, ok_c, drop = FALSE]
}
common_g169 <- Reduce(intersect, lapply(pb169_list, rownames))
mat169 <- do.call(cbind, lapply(pb169_list, function(m) m[common_g169, , drop = FALSE]))
meta169 <- data.table(
  cell_id = colnames(mat169),
  sample = sub("^(GSM\\d+_[^_]+)_.*$", "\\1", colnames(mat169))
)
meta169[, condition := ifelse(grepl("MDS", sample), "SF3B1_MDS", "Healthy")]
seu169 <- CreateSeuratObject(counts = mat169, meta.data = as.data.frame(meta169, row.names = meta169$cell_id))
seu169 <- NormalizeData(seu169, verbose = FALSE)
cat("  Final GSE169426 Seurat:", nrow(seu169), "genes x", ncol(seu169), "cells\n")

saveRDS(list(
  GSE178840 = list(expr = logcpm178, counts = cnt178, meta = meta178),
  GSE180298_pb = list(expr = pb180_logcpm, counts = pb180_cnt, meta = pb180_meta),
  GSE180298_seu = seu180,
  GSE169426_seu = seu169
), file.path(dir_der, "local_mds_scrna_and_cmpgmp.rds"))

cat("\n=== SAVED local_mds_scrna_and_cmpgmp.rds SUCCESSFULLY ===\n")
