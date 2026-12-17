# =============================================================================
# 08b_audit_cosmx_panel_and_qc.R
# Quick audit of GSE297091 CosMx SMI 1000-plex dataset:
# cell QC metrics, FOV sample mapping, protein IF distributions, and exact
# overlap with MSIS / M1 / M2 / IFN-Fibroblast / Homing L-R genes
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
})

base_dir <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
raw_root <- "C:/omics_data_repos/GSE297091"
source(file.path(base_dir, "01_scripts", "00_utils_harmonize_and_score.R"))

fov_meta <- fread(file.path(raw_root, "非测序数据", "GSM8983566_Skin_fov_sample_metadata.csv.gz"))
cell_md  <- fread(file.path(raw_root, "非测序数据", "GSM8983566_Skin_metadata_file.csv.gz"))
expr_dt  <- fread(file.path(raw_root, "测序数据",   "GSM8983566_Skin_exprMat_file.csv.gz"))

cat("Raw expr_dt dim:", nrow(expr_dt), "x", ncol(expr_dt), "\n")
cat("Raw cell_md dim:", nrow(cell_md), "x", ncol(cell_md), "\n")
cat("cell_ID == 0 rows in expr_dt:", sum(expr_dt$cell_ID == 0), "\n")

expr_dt <- expr_dt[cell_ID > 0]
setkey(expr_dt, fov, cell_ID)
setkey(cell_md, fov, cell_ID)
md <- merge(cell_md, fov_meta[, .(fov, condition, sample_number)], by = "fov", all.x = TRUE)
md[, cell_key := paste0("FOV", fov, "_C", cell_ID)]
expr_dt[, cell_key := paste0("FOV", fov, "_C", cell_ID)]

common_keys <- intersect(md$cell_key, expr_dt$cell_key)
cat("Matched valid cells:", length(common_keys), "\n")

all_cols <- setdiff(names(expr_dt), c("fov", "cell_ID", "cell_key"))
neg_cols <- grep("^NegPrb|^SystemControl|^Negative", all_cols, value = TRUE)
gene_cols <- setdiff(all_cols, neg_cols)
cat("Genes:", length(gene_cols), "| Neg/Ctrl probes:", length(neg_cols), "\n")

# Compute total counts and negative probe counts
expr_mat <- as.matrix(expr_dt[match(common_keys, cell_key), ..gene_cols])
neg_mat  <- as.matrix(expr_dt[match(common_keys, cell_key), ..neg_cols])
md <- md[match(common_keys, cell_key)]
md[, total_counts := rowSums(expr_mat)]
md[, n_genes := rowSums(expr_mat > 0)]
md[, neg_counts := rowSums(neg_mat)]
md[, neg_frac := neg_counts / pmax(1, total_counts + neg_counts)]

cat("\n=== Per-Condition & Per-Sample Summary ===\n")
print(md[, .(
  n_fov = uniqueN(fov),
  n_cells = .N,
  n_qc_ge20 = sum(total_counts >= 20),
  med_counts = as.numeric(median(total_counts)),
  med_genes = as.numeric(median(n_genes)),
  med_neg = as.numeric(median(neg_counts)),
  med_area_px = as.numeric(median(Area)),
  med_PanCK = as.numeric(median(Mean.PanCK)),
  med_CD45 = as.numeric(median(Mean.CD45)),
  med_SMA = as.numeric(median(Mean.SMA))
), by = .(condition, sample_number)][order(condition, sample_number)])

# Check pixel scale sanity (area and FOV size)
cat("\n=== Spatial Coordinate Ranges (FOV 1) ===\n")
print(md[fov == 1, .(
  min_x = min(CenterX_local_px), max_x = max(CenterX_local_px),
  min_y = min(CenterY_local_px), max_y = max(CenterY_local_px),
  q50_w = median(Width), q50_h = median(Height), q50_area = median(Area)
)])

# Harmonize gene names using hgnc_mapper and check exact overlap with Phase 3 MSIS & M1/M2
hgnc <- readRDS(file.path(base_dir, "02_derived_data", "hgnc_mapper.rds"))
p3   <- readRDS(file.path(base_dir, "02_derived_data", "phase3_vexas_cascade_msis.rds"))
harm_genes <- harmonize_symbols(gene_cols, hgnc)
changed <- which(harm_genes != gene_cols)
cat("\nHarmonized gene symbol updates (", length(changed), "):\n")
print(data.table(raw = gene_cols[changed], hgnc = harm_genes[changed])[1:min(25, length(changed))])

cat("\n=== Overlap of CosMx 993-plex with Phase 3 MSIS Axes & M1/M2 ===\n")
for (nm in names(p3$msis_sets)) {
  gs <- p3$msis_sets[[nm]]
  ov <- intersect(gs, harm_genes)
  cat(sprintf("  %-22s: %2d / %3d genes -> %s\n", nm, length(ov), length(gs), paste(ov, collapse = ", ")))
}
part <- p3$cross_organ_partition
cat("partition cols:", paste(names(part), collapse=", "), "\n")
cls_col <- intersect(c("partition","module","Module","class","Class"), names(part))[1]
if (!is.na(cls_col)) {
  print(table(part[[cls_col]]))
  m1_g <- part[grepl("M1", part[[cls_col]]), gene]
  m2_g <- part[grepl("M2", part[[cls_col]]), gene]
  cat(sprintf("  %-22s: %2d / %3d genes -> %s\n", "M1_Myeloid_Intrinsic", length(intersect(m1_g, harm_genes)), length(m1_g),
              paste(head(intersect(m1_g, harm_genes), 25), collapse = ", ")))
  cat(sprintf("  %-22s: %2d / %3d genes -> %s\n", "M2_Cutaneous_Niche", length(intersect(m2_g, harm_genes)), length(m2_g),
              paste(head(intersect(m2_g, harm_genes), 25), collapse = ", ")))
}

# Also check cell count retention at total_counts >= 10 vs >= 15 vs >= 20
cat("\n=== QC Threshold Comparison (Sweet + HC only) ===\n")
print(md[condition %in% c("sweet's syndrome","healthy control"), .(
  n_all = .N,
  n_ge10 = sum(total_counts >= 10 & neg_counts <= 2),
  n_ge15 = sum(total_counts >= 15 & neg_counts <= 2),
  n_ge20 = sum(total_counts >= 20 & neg_counts <= 2),
  s100a8_pos_10_19 = sum(total_counts >= 10 & total_counts < 20 & expr_mat[, "S100A8"] > 0)
), by = .(condition, sample_number)][order(condition, sample_number)])

# Check expression rates of key neutrophil, fibroblast, macrophage, keratinocyte, chemokine & ISG genes in Sweet vs HC
sweet_idx <- which(md$condition == "sweet's syndrome" & md$total_counts >= 10)
hc_idx    <- which(md$condition == "healthy control"  & md$total_counts >= 10)
colnames(expr_mat) <- harm_genes
check_g <- intersect(c("S100A8","S100A9","CSF3R","CXCR1","CXCR2","FPR1","IL1B","IL1RN","NLRP3","CCR1","TLR2",
                       "CXCL1","CXCL2","CXCL3","CXCL5","CXCL8","CXCL9","CXCL10","CXCL12","CCL2","CCL7","CCL8","CCL19","SAA1","IL36G",
                       "MX1","IFIT1","OAS1","OAS2","OAS3","OASL","RIGI","IFIH1","STAT1","HLA-DRA","CD74",
                       "COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","CD68","CD14","CD163","KRT5","KRT14","PECAM1","ACTA2"),
                     colnames(expr_mat))
stat_dt <- rbindlist(lapply(check_g, function(g) {
  x_s <- expr_mat[sweet_idx, g]
  x_h <- expr_mat[hc_idx, g]
  data.table(Gene = g, Sweet_mean = round(mean(x_s), 3), HC_mean = round(mean(x_h), 3),
             Sweet_pct = round(100 * mean(x_s > 0), 1), HC_pct = round(100 * mean(x_h > 0), 1),
             FC = round((mean(x_s) + 0.001) / (mean(x_h) + 0.001), 2))
}))
cat("\n=== Key Gene Mean Counts & % Positivity (Sweet vs Healthy CosMx) ===\n")
print(stat_dt[order(-FC)], nrows = 60)
