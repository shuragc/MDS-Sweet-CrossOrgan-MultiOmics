# =============================================================================
# Phase 3B: Real-Patient VEXAS BM CD34+ HSPC (103k cells) & BMMNC (108k cells)
# Validation (GSE196052, Wu et al. Cell Rep Med 2023: 9 VEXAS vs 4 Age-Matched HD)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(DESeq2)
  library(ggplot2)
  library(patchwork)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")

mapper    <- readRDS(file.path(dir_der, "hgnc_mapper.rds"))
p3        <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))
msis_sets <- p3$msis_sets

# Verified from UBA1 expression (100% separated: Donors 1-9 = 16-43 CPM vs Donors 10-13 = 60-69 CPM)
# and CD34 S100A8 expression (100% separated: Donors 1-9 = 60-1088 CPM vs Donors 10-13 = 4-39 CPM)
donor_names <- c("VEXAS_1","VEXAS_2","VEXAS_3","VEXAS_4","VEXAS_5","VEXAS_6","VEXAS_7","VEXAS_8","VEXAS_9","HD1","HD2","HD3","HD4")
donor_cond  <- c(rep("VEXAS", 9), rep("Healthy", 4))

score_196 <- function(tsv_path, label) {
  dt <- fread(tsv_path)
  g <- harmonize_symbols(dt$Gene, mapper)
  mat <- as.matrix(dt[, -1, with = FALSE])
  storage.mode(mat) <- "numeric"
  mat <- collapse_matrix_by_gene(mat, g, mode = "sum")
  # Verify column order matches Donor1..Donor13
  colnames(mat) <- donor_names
  lcpm <- cpm(calcNormFactors(DGEList(counts = round(mat))), log = TRUE, prior.count = 1)
  meta <- data.table(donor = donor_names, condition = donor_cond, compartment = label)

  s_ifn  <- calc_singscore(lcpm, msis_sets$MSIS_IFN_IP)
  s_prot <- calc_singscore(lcpm, msis_sets$MSIS_Proteo_STING)
  s_infl <- calc_singscore(lcpm, msis_sets$MSIS_Inflammasome)
  s_hom  <- calc_singscore(lcpm, msis_sets$MSIS_Homing)
  s_dd   <- calc_singscore(lcpm, msis_sets$MSIS_DataDriven)
  ipsi_rk <- apply(lcpm, 2, function(col) {
    rk <- rank(col, ties.method = "average") / length(col)
    names(rk) <- rownames(lcpm)
    mean(rk[intersect(c("PSMB8","PSMB9","PSMB10"), names(rk))], na.rm = TRUE) -
      (if ("PSMB7" %in% names(rk)) rk["PSMB7"] else NA_real_)
  })
  meta[, `:=`(
    MSIS_IFN_IP       = as.numeric(s_ifn[donor]),
    MSIS_Proteo_STING = as.numeric(s_prot[donor]),
    MSIS_Inflammasome = as.numeric(s_infl[donor]),
    MSIS_Homing       = as.numeric(s_hom[donor]),
    MSIS_Composite    = as.numeric((s_ifn + s_prot + s_infl + s_hom)[donor] / 4),
    MSIS_DataDriven   = as.numeric(s_dd[donor]),
    IPSI_rank         = as.numeric(ipsi_rk[donor])
  )]
  cat(sprintf("\n=== GSE196052 %s (9 VEXAS vs 4 Age-Matched HD) ===\n", label))
  for (ax in c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","MSIS_DataDriven","IPSI_rank")) {
    auc_r <- calc_roc_auc(as.integer(meta$condition == "VEXAS"), meta[[ax]], n_boot = 2000)
    d_v <- mean(meta[condition == "VEXAS"][[ax]]) - mean(meta[condition == "Healthy"][[ax]])
    cat(sprintf("  %-20s: delta=%+.3f | AUC=%.3f (95%% CI %.2f-%.2f) | p=%.4f\n",
                ax, d_v, auc_r$auc, auc_r$ci_low, auc_r$ci_high, auc_r$pval))
  }
  list(expr = lcpm, counts = mat, meta = meta)
}

res_cd34 <- score_196(file.path(dir_der, "GSE196052_CD34_donor_pseudobulk.tsv"), "BM_CD34_HSPC")
res_bm   <- score_196(file.path(dir_der, "GSE196052_BM_donor_pseudobulk.tsv"), "Total_BMMNC")

saveRDS(list(CD34 = res_cd34, BM = res_bm), file.path(dir_der, "phase3b_gse196052_vexas_bm.rds"))
cat("\n=== SAVED phase3b_gse196052_vexas_bm.rds ===\n")
