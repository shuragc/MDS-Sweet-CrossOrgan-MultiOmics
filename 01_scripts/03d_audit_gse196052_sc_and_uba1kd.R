# =============================================================================
# Phase 3D: Deep Audit of Real-Patient VEXAS BM CD34+ scRNA-seq (GSE196052,
# 103k cells: 9 VEXAS vs 4 Age-Matched HD) & Human UBA1-KD Bulk (4 Cell Lines)
# Resolves pseudobulk dilution, outlier HD2 viral-IFN spike, and lineage bias
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(Matrix)
})

ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
source(file.path(ws, "01_scripts/00_utils_harmonize_and_score.R"))

mapper    <- readRDS(file.path(dir_der, "hgnc_mapper.rds"))
p3        <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))
msis_sets <- p3$msis_sets

# -----------------------------------------------------------------------------
# PART A: GSE196052 Human Cell Line UBA1-KD Bulk RNA-seq (Ensembl -> HGNC)
# -----------------------------------------------------------------------------
cat("=== PART A: GSE196052 UBA1-KD BULK RNA-SEQ (4 HUMAN BLOOD CELL LINES) ===\n")
hgnc_full <- fread("C:/omics_data_repos/HGNC/非测序数据/20261120/hgnc_complete_set.tsv",
                   select = c("symbol", "ensembl_gene_id"))
hgnc_full <- hgnc_full[!is.na(ensembl_gene_id) & nzchar(ensembl_gene_id)]
ens2sym <- setNames(hgnc_full$symbol, hgnc_full$ensembl_gene_id)

bulk <- fread("C:/omics_data_repos/GSE196052/测序数据/GSE196052_dataTPMbulk.csv.gz")
ens_ids <- sub("\\..*$", "", bulk[[1]])
syms <- ens2sym[ens_ids]
keep_b <- !is.na(syms) & nzchar(syms)
bmat <- as.matrix(bulk[keep_b, -1, with = FALSE])
storage.mode(bmat) <- "numeric"
bmat <- collapse_matrix_by_gene(bmat, syms[keep_b], mode = "max_mean")
blog <- log2(bmat + 1)

# Exact sample mapping from GSE196052_gsm_brief.soft.txt
meta_bulk <- data.table(
  col = colnames(blog),
  idx = as.integer(sub("^ZW_S([0-9]+)_TPM$", "\\1", colnames(blog)))
)
meta_bulk[, CellLine := fcase(
  idx %in% 1:6,   "U937_Myeloid",
  idx %in% 7:12,  "Raji_B_Lymphoid",
  idx %in% 13:18, "Jurkat_T_Lymphoid",
  idx %in% 19:23, "THP1_Myeloid"
)]
meta_bulk[, Condition := ifelse(idx %in% c(1,2,7,13,14,19,20), "Control", "UBA1_KD")]
meta_bulk[, Lineage := ifelse(grepl("Myeloid", CellLine), "Myeloid", "Lymphoid")]

meta_bulk[, `:=`(
  UBA1_TPM          = as.numeric(bmat["UBA1", col]),
  ATF4_logTPM       = as.numeric(blog["ATF4", col]),
  DDIT3_logTPM      = as.numeric(blog["DDIT3", col]),
  MSIS_IFN_IP       = as.numeric(calc_singscore(blog, msis_sets$MSIS_IFN_IP)[col]),
  MSIS_Proteo_STING = as.numeric(calc_singscore(blog, msis_sets$MSIS_Proteo_STING)[col]),
  MSIS_Inflammasome = as.numeric(calc_singscore(blog, msis_sets$MSIS_Inflammasome)[col]),
  MSIS_Homing       = as.numeric(calc_singscore(blog, msis_sets$MSIS_Homing)[col])
)]
meta_bulk[, MSIS_Composite := (MSIS_IFN_IP + MSIS_Proteo_STING + MSIS_Inflammasome + MSIS_Homing) / 4]
ipsi_b <- apply(blog, 2, function(v) {
  rk <- rank(v, ties.method = "average") / length(v)
  names(rk) <- rownames(blog)
  mean(rk[intersect(c("PSMB8","PSMB9","PSMB10"), names(rk))], na.rm = TRUE) - rk["PSMB7"]
})
meta_bulk[, IPSI_rank := as.numeric(ipsi_b[col])]

bulk_sum <- meta_bulk[, .(
  N = .N,
  UBA1_TPM = round(mean(UBA1_TPM), 1),
  ATF4 = round(mean(ATF4_logTPM), 2),
  DDIT3 = round(mean(DDIT3_logTPM), 2),
  MSIS_Comp = round(mean(MSIS_Composite), 4),
  IFN_IP = round(mean(MSIS_IFN_IP), 4),
  Proteo = round(mean(MSIS_Proteo_STING), 4),
  Inflamm = round(mean(MSIS_Inflammasome), 4),
  Homing = round(mean(MSIS_Homing), 4),
  IPSI = round(mean(IPSI_rank), 4)
), by = .(CellLine, Condition)][order(CellLine, Condition)]
print(bulk_sum)

# Compute paired delta (UBA1_KD - Control) per cell line
bulk_delta <- dcast(bulk_sum, CellLine ~ Condition,
                    value.var = c("UBA1_TPM","ATF4","DDIT3","MSIS_Comp","IFN_IP","Proteo","Inflamm","Homing","IPSI"))
bulk_delta[, `:=`(
  UBA1_pct_rem = round(100 * UBA1_TPM_UBA1_KD / UBA1_TPM_Control, 1),
  d_ATF4       = round(ATF4_UBA1_KD - ATF4_Control, 2),
  d_DDIT3      = round(DDIT3_UBA1_KD - DDIT3_Control, 2),
  d_MSIS       = round(MSIS_Comp_UBA1_KD - MSIS_Comp_Control, 4),
  d_IFN_IP     = round(IFN_IP_UBA1_KD - IFN_IP_Control, 4),
  d_Proteo     = round(Proteo_UBA1_KD - Proteo_Control, 4),
  d_Inflamm    = round(Inflamm_UBA1_KD - Inflamm_Control, 4),
  d_Homing     = round(Homing_UBA1_KD - Homing_Control, 4),
  d_IPSI       = round(IPSI_UBA1_KD - IPSI_Control, 4)
)]
cat("\n--- Delta (UBA1_KD minus Control) per Cell Line ---\n")
print(bulk_delta[, .(CellLine, UBA1_pct_rem, d_ATF4, d_DDIT3, d_MSIS, d_IFN_IP, d_Proteo, d_Inflamm, d_Homing, d_IPSI)])

# Derive human myeloid UBA1-KD signature (U937 + THP1) and test against MSIS in 4 MDS cohorts
myel_ctrl <- meta_bulk[Lineage == "Myeloid" & Condition == "Control", col]
myel_kd   <- meta_bulk[Lineage == "Myeloid" & Condition == "UBA1_KD", col]
lfc_myel  <- rowMeans(blog[, myel_kd, drop = FALSE]) - rowMeans(blog[, myel_ctrl, drop = FALSE])
uba1_kd_myel_up <- names(sort(lfc_myel[lfc_myel > 0.7], decreasing = TRUE))[1:min(100, sum(lfc_myel > 0.7))]
uba1_kd_myel_dn <- names(sort(lfc_myel[lfc_myel < -0.7], decreasing = FALSE))[1:min(100, sum(lfc_myel < -0.7))]
cat(sprintf("\nHuman Myeloid UBA1-KD Signature: %d Up (top: %s) / %d Dn\n",
            length(uba1_kd_myel_up), paste(head(uba1_kd_myel_up, 12), collapse=", "), length(uba1_kd_myel_dn)))

# Test human myeloid UBA1-KD signature in 4 non-VEXAS MDS cohorts
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))
p4        <- readRDS(file.path(dir_der, "phase4_nonvexas_mds_results.rds"))
test_h1_human <- function(expr_mat, sc_dt, id_col, cname) {
  ids <- sc_dt[[id_col]]
  s_kd <- as.numeric(calc_singscore(expr_mat[, ids, drop = FALSE], uba1_kd_myel_up, uba1_kd_myel_dn))
  c1 <- cor.test(s_kd, sc_dt$MSIS_Composite, method = "spearman")
  c2 <- cor.test(s_kd, sc_dt$MSIS_IFN_IP, method = "spearman")
  c3 <- cor.test(s_kd, sc_dt$MSIS_Proteo_STING, method = "spearman")
  c4 <- cor.test(s_kd, sc_dt$MSIS_Inflammasome, method = "spearman")
  data.table(Cohort = cname, N = length(ids),
             r_MSIS = round(c1$estimate, 3), p_MSIS = signif(c1$p.value, 3),
             r_IFN_IP = round(c2$estimate, 3), p_IFN_IP = signif(c2$p.value, 3),
             r_Proteo = round(c3$estimate, 3), p_Proteo = signif(c3$p.value, 3),
             r_Inflamm = round(c4$estimate, 3), p_Inflamm = signif(c4$p.value, 3))
}
h1_human_dt <- rbindlist(list(
  test_h1_human(local_mds$GSE298019$expr, p4$sc298[disease_stage != "sAML_AML"], "expr_id", "GSE298019_CD34"),
  test_h1_human(local_mds$GSE220518$expr, p4$sc220, "UPN", "GSE220518_LR_BM"),
  test_h1_human(local_mds$GSE114922$expr, p4$sc114[is_mds == TRUE], "title", "GSE114922_CD34"),
  test_h1_human(local_mds$GSE58831$expr,  p4$sc58[is_mds == TRUE],  "GEOID", "GSE58831_CD34")
))
cat("\n--- Human Myeloid UBA1-KD Mimicry vs MSIS Across 4 Non-VEXAS MDS Cohorts ---\n")
print(h1_human_dt)

# -----------------------------------------------------------------------------
# PART B: GSE196052 Single-Cell Lineage-Resolved Audit (103k CD34+ Cells)
# -----------------------------------------------------------------------------
cat("\n=== PART B: GSE196052 SINGLE-CELL LINEAGE-RESOLVED AUDIT (103k CD34+ CELLS) ===\n")
lineage_markers <- c(
  # HSC/MPP
  "AVP","HLF","CRHBP","HOPX","CD34","PROM1","MECOM","MLLT3","SPINK2",
  # GMP / Neutrophil-Myeloid Progenitor
  "MPO","ELANE","AZU1","PRTN3","CTSG","CEBPE","CSF3R","S100A8","S100A9","LYZ","VCAN","FCN1","CD14","CSF1R","IRF8","LILRA4","CLEC4C",
  # Erythroid / MEP / MkP
  "GATA1","KLF1","HBB","HBA1","HBA2","GYPA","EPOR","TFRC","CA1","PF4","PPBP","ITGA2B","GP9",
  # Lymphoid / LMPP
  "DNTT","VPREB1","IGLL1","CD79A","CD79B","EBF1","IL7R","CD3D","NKG7",
  # UPR / ERAD / UBA1 / Proteasome
  "UBA1","UBE2G2","UBE2J1","ATF4","DDIT3","XBP1","HSPA5","PSMB7","PSMB8","PSMB9","PSMB10",
  # Housekeeping for fast single-cell size factor proxy
  "ACTB","GAPDH","B2M","EEF1A1","RPLP0","RPL13","RPL10","RPS18","RPS6","TPT1","FTL","FTH1","TMSB4X","PPIA","UBC","H3F3A","UBA52","FAU","RPL41","RPS27A"
)
target_genes <- unique(c(
  lineage_markers,
  unlist(msis_sets[c("MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing")]),
  c("IFI44L","IFI27","IFIT1","ISG15","RSAD2","SIGLEC1","RIGI","DDX58","CGAS","MB21D1","STING1","TMEM173","STAT1","NLRP3","IL1B","FPR2","CCR1","CXCR2","HLA-DRA","CD74")
))

gz_path <- "C:/omics_data_repos/GSE196052/测序数据/GSE196052_dataCount_CD34.csv.gz"
con <- gzfile(gz_path, open = "rt")
hdr_line <- readLines(con, n = 1)
barcodes <- strsplit(hdr_line, ",", fixed = TRUE)[[1]][-1]
barcodes <- gsub('"', "", barcodes)
don_suf  <- as.integer(sub("^.*-([0-9]+)$", "\\1", barcodes))
n_cells  <- length(barcodes)
cat(sprintf("CD34+ scRNA matrix: %d cells across %d donors.\n", n_cells, length(unique(don_suf))))

found_rows <- list()
n_scanned <- 0L
repeat {
  chunk <- readLines(con, n = 1000)
  if (length(chunk) == 0) break
  n_scanned <- n_scanned + length(chunk)
  first_tok <- gsub('"', "", sub(",.*$", "", chunk))
  hit <- which(first_tok %in% target_genes)
  if (length(hit) > 0) {
    for (h in hit) {
      gname <- first_tok[h]
      vals  <- as.integer(strsplit(chunk[h], ",", fixed = TRUE)[[1]][-1])
      found_rows[[gname]] <- vals
    }
  }
}
close(con)
cat(sprintf("Scanned %d genes; extracted %d target genes.\n", n_scanned, length(found_rows)))

sc_mat <- do.call(rbind, found_rows)
# Harmonize aliases
rownames(sc_mat)[rownames(sc_mat) == "DDX58"]   <- "RIGI"
rownames(sc_mat)[rownames(sc_mat) == "MB21D1"]  <- "CGAS"
rownames(sc_mat)[rownames(sc_mat) == "TMEM173"] <- "STING1"
# Remove duplicate rownames if any
sc_mat <- sc_mat[!duplicated(rownames(sc_mat)), , drop = FALSE]

# Normalize using sum of housekeeping + detected target counts (robust per-cell size factor)
hk_use <- intersect(c("ACTB","GAPDH","B2M","EEF1A1","RPLP0","RPL13","RPL10","RPS18","RPS6","TPT1","FTL","FTH1","TMSB4X","PPIA","UBC","UBA52","FAU","RPL41","RPS27A"), rownames(sc_mat))
sf <- colSums(sc_mat[hk_use, , drop = FALSE])
keep_c <- sf >= 50
cat(sprintf("QC cells with HK UMI >= 50: %d / %d (%.1f%%)\n", sum(keep_c), n_cells, 100 * mean(keep_c)))

sc_mat <- sc_mat[, keep_c, drop = FALSE]
don_suf <- don_suf[keep_c]
sf <- sf[keep_c]
# Log-normalized relative to median HK sum
med_sf <- median(sf)
norm_mat <- log1p(sweep(sc_mat, 2, sf / med_sf, "/"))

# Lineage classification per cell
score_set <- function(genes) {
  g <- intersect(genes, rownames(norm_mat))
  if (length(g) == 0) return(rep(0, ncol(norm_mat)))
  colMeans(norm_mat[g, , drop = FALSE])
}
s_hsc   <- score_set(c("AVP","HLF","CRHBP","HOPX","SPINK2","CD34"))
s_gmp   <- score_set(c("MPO","ELANE","AZU1","PRTN3","CTSG","S100A8","S100A9","LYZ","CSF3R"))
s_ery   <- score_set(c("GATA1","KLF1","HBB","HBA1","HBA2","GYPA","CA1","EPOR"))
s_mk    <- score_set(c("PF4","PPBP","ITGA2B","GP9"))
s_lym   <- score_set(c("DNTT","VPREB1","IGLL1","CD79A","EBF1","IL7R"))

lin_mat <- cbind(HSC_MPP = scale(s_hsc)[,1], GMP_Myeloid = scale(s_gmp)[,1],
                 Erythroid_MEP = scale(s_ery)[,1], MkP = scale(s_mk)[,1], Lymphoid = scale(s_lym)[,1])
lineage <- colnames(lin_mat)[max.col(lin_mat, ties.method = "first")]

donor_names <- c("VEXAS_1","VEXAS_2","VEXAS_3","VEXAS_4","VEXAS_5","VEXAS_6","VEXAS_7","VEXAS_8","VEXAS_9","HD1","HD2","HD3","HD4")
donor_id    <- donor_names[don_suf]
condition   <- ifelse(don_suf <= 9, "VEXAS", "Healthy")

# Lineage composition per donor!
comp_dt <- data.table(donor = donor_id, condition = condition, lineage = lineage)
comp_wide <- dcast(comp_dt[, .N, by = .(donor, condition, lineage)], donor + condition ~ lineage, value.var = "N", fill = 0)
comp_wide[, Total := Erythroid_MEP + GMP_Myeloid + HSC_MPP + Lymphoid + MkP]
comp_wide[, `:=`(
  Pct_GMP = round(100 * GMP_Myeloid / Total, 1),
  Pct_HSC = round(100 * HSC_MPP / Total, 1),
  Pct_Ery = round(100 * Erythroid_MEP / Total, 1),
  Pct_Lym = round(100 * Lymphoid / Total, 1)
)]
cat("\n--- CD34+ Lineage Composition per Donor (%) ---\n")
print(comp_wide[, .(donor, condition, Total, Pct_HSC, Pct_GMP, Pct_Ery, Pct_Lym)])

# Compute cell-level pathway scores and aggregate to Donor x Lineage pseudobulk (mean normalized expr)
cell_dt <- data.table(
  donor = donor_id,
  condition = condition,
  lineage = lineage,
  IFN_IP       = score_set(msis_sets$MSIS_IFN_IP),
  IFN6         = score_set(c("IFI44L","IFI27","IFIT1","ISG15","RSAD2","SIGLEC1")),
  Proteo_UPR   = score_set(c("ATF4","DDIT3","XBP1","HSPA5","STING1")),
  Inflammasome = score_set(msis_sets$MSIS_Inflammasome),
  Homing       = score_set(msis_sets$MSIS_Homing),
  UBA1         = as.numeric(norm_mat["UBA1", ]),
  ATF4         = as.numeric(norm_mat["ATF4", ]),
  S100A8_9     = score_set(c("S100A8","S100A9")),
  IPSI_diff    = score_set(c("PSMB8","PSMB9","PSMB10")) - as.numeric(norm_mat["PSMB7", ])
)
cell_dt[, MSIS_Core := (IFN_IP + Proteo_UPR + Inflammasome + Homing) / 4]

lin_don <- cell_dt[, .(
  N_cells      = .N,
  UBA1         = mean(UBA1),
  ATF4         = mean(ATF4),
  Proteo_UPR   = mean(Proteo_UPR),
  Inflammasome = mean(Inflammasome),
  S100A8_9     = mean(S100A8_9),
  Homing       = mean(Homing),
  IFN_IP       = mean(IFN_IP),
  IFN6         = mean(IFN6),
  IPSI_diff    = mean(IPSI_diff),
  MSIS_Core    = mean(MSIS_Core)
), by = .(donor, condition, lineage)]

cat("\n--- Matched-Lineage VEXAS (n=9) vs Healthy (n=4) & Sensitivity Excl. Acute-IFN Outlier HD2 (n=3) ---\n")
res_lin <- list()
for (lin in c("HSC_MPP", "GMP_Myeloid", "Erythroid_MEP", "Lymphoid")) {
  sub_all <- lin_don[lineage == lin & N_cells >= 30]
  sub_no2 <- sub_all[donor != "HD2"]
  for (ax in c("UBA1","ATF4","Proteo_UPR","Inflammasome","S100A8_9","Homing","IFN_IP","IFN6","IPSI_diff","MSIS_Core")) {
    v <- sub_all[condition == "VEXAS"][[ax]]
    h <- sub_all[condition == "Healthy"][[ax]]
    h3 <- sub_no2[condition == "Healthy"][[ax]]
    auc_all <- mean(outer(v, h, ">") + 0.5 * outer(v, h, "=="))
    p_all   <- wilcox.test(v, h)$p.value
    auc_no2 <- mean(outer(v, h3, ">") + 0.5 * outer(v, h3, "=="))
    p_no2   <- wilcox.test(v, h3)$p.value
    res_lin[[length(res_lin) + 1]] <- data.table(
      Lineage = lin, Axis = ax,
      VEXAS_mean = round(mean(v), 3), HD_mean = round(mean(h), 3), HD_noHD2_mean = round(mean(h3), 3),
      AUC_All = round(auc_all, 3), P_All = round(p_all, 4),
      AUC_NoHD2 = round(auc_no2, 3), P_NoHD2 = round(p_no2, 4)
    )
  }
}
res_lin_dt <- rbindlist(res_lin)
print(res_lin_dt[Lineage %in% c("HSC_MPP", "GMP_Myeloid")])

saveRDS(list(
  bulk_meta = meta_bulk,
  bulk_sum = bulk_sum,
  bulk_delta = bulk_delta,
  uba1_kd_myel_up = uba1_kd_myel_up,
  uba1_kd_myel_dn = uba1_kd_myel_dn,
  h1_human_mds = h1_human_dt,
  sc_comp = comp_wide,
  sc_lin_donor = lin_don,
  sc_lin_stats = res_lin_dt
), file.path(dir_der, "phase3d_gse196052_audit.rds"))
cat("\n=== SAVED phase3d_gse196052_audit.rds ===\n")
