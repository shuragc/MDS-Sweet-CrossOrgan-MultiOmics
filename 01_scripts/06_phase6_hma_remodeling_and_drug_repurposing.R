# =============================================================================
# Phase 6: HMA (Azacitidine) Response & Longitudinal Dynamic Remodeling Across
# 4 Local CD34+ Cohorts + Gold-Standard Causal Drug Reversal (GSE295539 H151/UPRi)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(openxlsx)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")
dir_tab <- file.path(ws, "04_tables")

p3        <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))
p4        <- readRDS(file.path(dir_der, "phase4_nonvexas_mds_results.rds"))
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))
msis_sets <- p3$msis_sets

# Helper to score all 4 MSIS axes + Composite + IPSI + DataDriven
score_msis <- function(expr_mat, meta_dt, id_col) {
  expr_mat <- expr_mat[, meta_dt[[id_col]], drop = FALSE]
  s_ifn  <- calc_singscore(expr_mat, msis_sets$MSIS_IFN_IP)
  s_prot <- calc_singscore(expr_mat, msis_sets$MSIS_Proteo_STING)
  s_infl <- calc_singscore(expr_mat, msis_sets$MSIS_Inflammasome)
  s_hom  <- calc_singscore(expr_mat, msis_sets$MSIS_Homing)
  s_dd   <- calc_singscore(expr_mat, msis_sets$MSIS_DataDriven)
  ipsi_rk <- apply(expr_mat, 2, function(col) {
    rk <- rank(col, ties.method = "average") / length(col)
    names(rk) <- rownames(expr_mat)
    mean(rk[intersect(c("PSMB8","PSMB9","PSMB10"), names(rk))], na.rm = TRUE) -
      (if ("PSMB7" %in% names(rk)) rk["PSMB7"] else NA_real_)
  })
  out <- copy(meta_dt)
  out[, `:=`(
    MSIS_IFN_IP       = as.numeric(s_ifn[get(id_col)]),
    MSIS_Proteo_STING = as.numeric(s_prot[get(id_col)]),
    MSIS_Inflammasome = as.numeric(s_infl[get(id_col)]),
    MSIS_Homing       = as.numeric(s_hom[get(id_col)]),
    MSIS_Composite    = as.numeric((s_ifn + s_prot + s_infl + s_hom)[get(id_col)] / 4),
    MSIS_DataDriven   = as.numeric(s_dd[get(id_col)]),
    IPSI_rank         = as.numeric(ipsi_rk[get(id_col)])
  )]
  out
}

# -----------------------------------------------------------------------------
# 1. Score All 4 Local AZA BM CD34+ Cohorts (Baseline + Paired Longitudinal)
# -----------------------------------------------------------------------------
cat("=== [1/4] Scoring 4 Local AZA BM CD34+ Cohorts ===\n")
aza274 <- score_msis(local_mds$GSE274999$expr, local_mds$GSE274999$meta, "geo_accession")
aza76  <- score_msis(local_mds$GSE76203$expr,  local_mds$GSE76203$meta,  "geo_accession")
aza272 <- score_msis(local_mds$GSE272173$expr, local_mds$GSE272173$meta, "geo_accession")
aza77  <- score_msis(local_mds$GSE77750$expr,  local_mds$GSE77750$meta,  "geo_accession")

# Standardize baseline response labels across all 4 cohorts (n=83 baseline patients!)
b274 <- aza274[char_treatment == "Diagnosis", .(
  cohort = "GSE274999", sample_id = geo_accession, disease = char_disease,
  resp_bin = ifelse(char_group == "responder", 1L, 0L),
  MSIS_Composite, MSIS_IFN_IP, MSIS_Proteo_STING, MSIS_Inflammasome, MSIS_Homing, IPSI_rank
)]
b76 <- aza76[`treatment stage:ch1` == "Pre-treatment", .(
  cohort = "GSE76203", sample_id = geo_accession, disease = "MDS_CMML",
  resp_bin = ifelse(`phenotype:ch1` == "AZA Responder", 1L, 0L),
  MSIS_Composite, MSIS_IFN_IP, MSIS_Proteo_STING, MSIS_Inflammasome, MSIS_Homing, IPSI_rank
)]
b272_blast <- aza272[Treatment == "PRE-AZA" & `Blast Response` %in% c("R", "NR"), .(
  cohort = "GSE272173_Blast", sample_id = geo_accession, disease = `MDS/AML`,
  resp_bin = ifelse(`Blast Response` == "R", 1L, 0L),
  MSIS_Composite, MSIS_IFN_IP, MSIS_Proteo_STING, MSIS_Inflammasome, MSIS_Homing, IPSI_rank
)]
b272_hi <- aza272[Treatment == "PRE-AZA" & `Hematological Response` %in% c("R", "NR"), .(
  cohort = "GSE272173_HI", sample_id = geo_accession, disease = `MDS/AML`,
  resp_bin = ifelse(`Hematological Response` == "R", 1L, 0L),
  MSIS_Composite, MSIS_IFN_IP, MSIS_Proteo_STING, MSIS_Inflammasome, MSIS_Homing, IPSI_rank
)]
b77 <- aza77[response_group != "Healthy", .(
  cohort = "GSE77750", sample_id = geo_accession, disease = `diagnosis:ch1`,
  resp_bin = ifelse(response_group == "Responder", 1L, 0L),
  MSIS_Composite, MSIS_IFN_IP, MSIS_Proteo_STING, MSIS_Inflammasome, MSIS_Homing, IPSI_rank
)]

base_all <- rbindlist(list(b274, b76, b272_blast, b77)) # 83 unique baseline samples (with GSE272173_HI evaluated separately!)
cat(sprintf("Pooled Baseline AZA Meta-Cohort: n=%d (Responders=%d, Non-Responders=%d)\n",
            nrow(base_all), sum(base_all$resp_bin == 1), sum(base_all$resp_bin == 0)))

# Compute per-cohort & pooled meta-analysis (z-scored within cohort) for all 6 metrics vs AZA response
axes_aza <- c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank")
aza_base_rows <- list()
for (sub_list in list(
  list("GSE274999 (n=18)", b274),
  list("GSE76203 (n=19)", b76),
  list("GSE272173_Blast (n=14)", b272_blast),
  list("GSE272173_HI (n=11)", b272_hi),
  list("GSE77750 (n=32)", b77)
)) {
  cn <- sub_list[[1]]; d <- sub_list[[2]]
  for (ax in axes_aza) {
    v_r  <- d[resp_bin == 1][[ax]]
    v_nr <- d[resp_bin == 0][[ax]]
    auc_r <- calc_roc_auc(d$resp_bin, d[[ax]], n_boot = 1000)
    # Also compute AUC for NR prediction (1 - AUC when higher = resistance)
    aza_base_rows[[length(aza_base_rows) + 1]] <- data.table(
      Cohort = cn, Axis = ax, N_R = length(v_r), N_NR = length(v_nr),
      Delta_R_minus_NR = mean(v_r, na.rm = TRUE) - mean(v_nr, na.rm = TRUE),
      AUC_for_R = auc_r$auc, P = auc_r$pval
    )
  }
}
# Pooled within-cohort z-score meta-analysis (n=83)
base_z <- copy(base_all)
for (ax in axes_aza) base_z[, (ax) := as.numeric(scale(get(ax))), by = cohort]
for (ax in axes_aza) {
  v_r  <- base_z[resp_bin == 1][[ax]]
  v_nr <- base_z[resp_bin == 0][[ax]]
  auc_r <- calc_roc_auc(base_z$resp_bin, base_z[[ax]], n_boot = 2000)
  aza_base_rows[[length(aza_base_rows) + 1]] <- data.table(
    Cohort = "Pooled_4Cohorts (n=83)", Axis = ax, N_R = length(v_r), N_NR = length(v_nr),
    Delta_R_minus_NR = mean(v_r, na.rm = TRUE) - mean(v_nr, na.rm = TRUE),
    AUC_for_R = auc_r$auc, P = auc_r$pval
  )
}
aza_base_dt <- rbindlist(aza_base_rows)
cat("\n=== Baseline MSIS Sub-Axes vs AZA Response (Positive Delta = Sensitive, Negative = Resistant) ===\n")
print(aza_base_dt[Cohort %in% c("Pooled_4Cohorts (n=83)", "GSE272173_HI (n=11)", "GSE272173_Blast (n=14)")][, .(Cohort, Axis, N_R, N_NR, Delta = round(Delta_R_minus_NR, 3), AUC_R = round(AUC_for_R, 3), P = signif(P, 2))])

# -----------------------------------------------------------------------------
# 2. Longitudinal PRE-AZA -> POST-AZA Dynamic Remodeling (3 Paired Cohorts!)
# -----------------------------------------------------------------------------
cat("\n=== [2/4] Longitudinal PRE -> POST AZA Dynamic Remodeling ===\n")

# 2A. GSE274999 Paired C1D1 -> C1D8 (Day 7 injected AZA) & C6 / Oral AZA
aza274[, time_stage := fcase(
  char_treatment == "Diagnosis", "1_Baseline_C1D1",
  grepl("7 days", char_treatment), "2_Early_C1D8",
  grepl("6 cycles", char_treatment), "3_Post_6Cycles",
  grepl("21 days", char_treatment), "4_Oral_AZA_D21",
  default = char_treatment
)]
p274_d1 <- aza274[time_stage == "1_Baseline_C1D1", .(patient_id, resp = char_group, disease = char_disease,
  MSIS_pre = MSIS_Composite, IFN_pre = MSIS_IFN_IP, Prot_pre = MSIS_Proteo_STING, Infl_pre = MSIS_Inflammasome, Hom_pre = MSIS_Homing, IPSI_pre = IPSI_rank)]
p274_d8 <- aza274[time_stage == "2_Early_C1D8", .(patient_id,
  MSIS_d8 = MSIS_Composite, IFN_d8 = MSIS_IFN_IP, Prot_d8 = MSIS_Proteo_STING, Infl_d8 = MSIS_Inflammasome, Hom_d8 = MSIS_Homing, IPSI_d8 = IPSI_rank)]
pair274 <- merge(p274_d1, p274_d8, by = "patient_id")
cat(sprintf("GSE274999 Paired C1D1 -> C1D8: n=%d pairs (R=%d, NR=%d)\n",
            nrow(pair274), sum(pair274$resp == "responder"), sum(pair274$resp == "non-responder")))
for (rp in c("responder", "non-responder")) {
  sub <- pair274[resp == rp]
  cat(sprintf("  [%s, n=%d] dMSIS=%+.3f (p=%.3f) | dIFN_IP=%+.3f (p=%.3f) | dInfl=%+.3f (p=%.3f) | dProt=%+.3f (p=%.3f)\n",
              rp, nrow(sub),
              mean(sub$MSIS_d8 - sub$MSIS_pre), wilcox.test(sub$MSIS_d8, sub$MSIS_pre, paired = TRUE)$p.value,
              mean(sub$IFN_d8 - sub$IFN_pre),   wilcox.test(sub$IFN_d8, sub$IFN_pre, paired = TRUE)$p.value,
              mean(sub$Infl_d8 - sub$Infl_pre), wilcox.test(sub$Infl_d8, sub$Infl_pre, paired = TRUE)$p.value,
              mean(sub$Prot_d8 - sub$Prot_pre), wilcox.test(sub$Prot_d8, sub$Prot_pre, paired = TRUE)$p.value))
}

# 2B. GSE76203 Pre-treatment -> C6D28
cat("\nGSE76203 Pre-treatment -> C6D28 (6 Cycles AZA):\n")
for (rp in c("AZA Responder", "AZA Non-Responder")) {
  d_pre  <- aza76[`phenotype:ch1` == rp & `treatment stage:ch1` == "Pre-treatment"]
  d_post <- aza76[`phenotype:ch1` == rp & `treatment stage:ch1` == "Cycle 6 day 28 (C6d28)"]
  cat(sprintf("  [%s, pre=%d, C6=%d] dMSIS=%+.3f (p=%.3f) | dIFN_IP=%+.3f (p=%.3f) | dInfl=%+.3f (p=%.3f) | dProt=%+.3f (p=%.3f)\n",
              rp, nrow(d_pre), nrow(d_post),
              mean(d_post$MSIS_Composite) - mean(d_pre$MSIS_Composite), wilcox.test(d_post$MSIS_Composite, d_pre$MSIS_Composite)$p.value,
              mean(d_post$MSIS_IFN_IP) - mean(d_pre$MSIS_IFN_IP),       wilcox.test(d_post$MSIS_IFN_IP, d_pre$MSIS_IFN_IP)$p.value,
              mean(d_post$MSIS_Inflammasome) - mean(d_pre$MSIS_Inflammasome), wilcox.test(d_post$MSIS_Inflammasome, d_pre$MSIS_Inflammasome)$p.value,
              mean(d_post$MSIS_Proteo_STING) - mean(d_pre$MSIS_Proteo_STING), wilcox.test(d_post$MSIS_Proteo_STING, d_pre$MSIS_Proteo_STING)$p.value))
}

# 2C. GSE272173 14 Paired PRE-AZA -> POST-AZA + Real Delta-Hb / Delta-PLT / Delta-ANC!
p272_pre  <- aza272[Treatment == "PRE-AZA", .(pair_num, disease = `MDS/AML`, Blast_R = `Blast Response`, HI_R = `Hematological Response`,
  Hb_pre = as.numeric(`Hemoglobin (g/dL)`), PLT_pre = as.numeric(`Platelet Count (X10E9/L)`), ANC_pre = as.numeric(`ANC (X10E9/L)`),
  MSIS_pre = MSIS_Composite, IFN_pre = MSIS_IFN_IP, Prot_pre = MSIS_Proteo_STING, Infl_pre = MSIS_Inflammasome, Hom_pre = MSIS_Homing, IPSI_pre = IPSI_rank)]
p272_post <- aza272[Treatment == "POST-AZA", .(pair_num,
  Hb_post = as.numeric(`Hemoglobin (g/dL)`), PLT_post = as.numeric(`Platelet Count (X10E9/L)`), ANC_post = as.numeric(`ANC (X10E9/L)`),
  MSIS_post = MSIS_Composite, IFN_post = MSIS_IFN_IP, Prot_post = MSIS_Proteo_STING, Infl_post = MSIS_Inflammasome, Hom_post = MSIS_Homing, IPSI_post = IPSI_rank)]
pair272 <- merge(p272_pre, p272_post, by = "pair_num")
pair272[, `:=`(
  dMSIS = MSIS_post - MSIS_pre, dIFN = IFN_post - IFN_pre, dProt = Prot_post - Prot_pre,
  dInfl = Infl_post - Infl_pre, dHom = Hom_post - Hom_pre, dIPSI = IPSI_post - IPSI_pre,
  dHb = Hb_post - Hb_pre, dPLT = PLT_post - PLT_pre, dANC = ANC_post - ANC_pre
)]
cat("\nGSE272173 Paired PRE -> POST AZA (n=14 pairs, stratified by Hematological Response HI):\n")
for (hi in c("R", "NR")) {
  sub <- pair272[HI_R == hi]
  cat(sprintf("  [HI=%s, n=%d] dMSIS=%+.3f (p=%.3f) | dIFN=%+.3f (p=%.3f) | dInfl=%+.3f (p=%.3f) | dHb=%+.2f | dPLT=%+.0f\n",
              hi, nrow(sub),
              mean(sub$dMSIS), wilcox.test(sub$MSIS_post, sub$MSIS_pre, paired = TRUE)$p.value,
              mean(sub$dIFN),  wilcox.test(sub$IFN_post, sub$IFN_pre, paired = TRUE)$p.value,
              mean(sub$dInfl), wilcox.test(sub$Infl_post, sub$Infl_pre, paired = TRUE)$p.value,
              mean(sub$dHb, na.rm=TRUE), mean(sub$dPLT, na.rm=TRUE)))
}
cat(sprintf("  Correlation dMSIS vs dHb: r=%.3f (p=%.3f) | dIFN vs dHb: r=%.3f (p=%.3f) | dInfl vs dPLT: r=%.3f (p=%.3f)\n",
            cor(pair272$dMSIS, pair272$dHb, method="spearman", use="complete.obs"),
            cor.test(pair272$dMSIS, pair272$dHb, method="spearman")$p.value,
            cor(pair272$dIFN, pair272$dHb, method="spearman", use="complete.obs"),
            cor.test(pair272$dIFN, pair272$dHb, method="spearman")$p.value,
            cor(pair272$dInfl, pair272$dPLT, method="spearman", use="complete.obs"),
            cor.test(pair272$dInfl, pair272$dPLT, method="spearman")$p.value))

# -----------------------------------------------------------------------------
# 3. Gold-Standard Causal Drug Perturbation Reversal (GSE295539 Nature 2026)
# -----------------------------------------------------------------------------
cat("\n=== [3/4] Gold-Standard Causal Drug Reversal in GSE295539 (H151 STINGi + 6 UPRi) ===\n")
expr295 <- p3$gse295539$expr
meta295 <- copy(p3$gse295539$meta)
# Fix any remaining primary donor column annotations cleanly from col_id!
# Let's inspect all primary donor col_ids explicitly
meta295[, `:=`(
  cell_group = fcase(
    col_id %in% c("SM-18","SM-24","SM-25","SM-38"), "THP1_Monocyte",
    grepl("^THP-1_MO_.*_d9_[123]$", col_id), "THP1_Macrophage_Base",
    grepl("^THP-1_MO_", col_id), "THP1_Macrophage_UPRi",
    grepl("macrophage", col_id, ignore.case = TRUE), "Primary_Macrophage_STINGi",
    default = "Primary_CD14_Mono"
  ),
  is_mut = fcase(
    grepl("M41", col_id) | col_id %in% c("SM-18","SM-25","AIF-196","AIG-182","AIG-189","AIG-206") | grepl("^AIG_", col_id), TRUE,
    grepl("WT|control", col_id, ignore.case = TRUE) | col_id %in% c("SM-24","SM-38","BS_","DB_","GH_","SG_"), FALSE,
    default = NA
  )
)]
sc295 <- score_msis(expr295, meta295, "col_id")
cat("GSE295539 Sample Breakdown:\n")
print(sc295[, .(N = .N, mean_MSIS = round(mean(MSIS_Composite), 3), mean_IFN = round(mean(MSIS_IFN_IP), 3),
                mean_Prot = round(mean(MSIS_Proteo_STING), 3), mean_Infl = round(mean(MSIS_Inflammasome), 3)),
            by = .(cell_group, is_mut, treatment)][order(cell_group, is_mut, treatment)])

# Compute exact % Reversal Score (PRS) for:
#  (A) Primary Human Macrophages: H151 STINGi vs DMSO in UBA1-Mutant (relative to WT_DMSO baseline!)
prim_mac <- sc295[cell_group == "Primary_Macrophage_STINGi"]
thp_upri <- sc295[cell_group == "THP1_Macrophage_UPRi"]

calc_drug_reversal <- function(df_sub, drugs, system_name) {
  rows <- list()
  mut_dmso <- df_sub[is_mut == TRUE & treatment == "DMSO"]
  wt_dmso  <- df_sub[is_mut == FALSE & treatment == "DMSO"]
  for (drg in drugs) {
    mut_drg <- df_sub[is_mut == TRUE & treatment == drg]
    if (nrow(mut_drg) == 0 || nrow(mut_dmso) == 0 || nrow(wt_dmso) == 0) next
    for (ax in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank")) {
      v_md <- mean(mut_dmso[[ax]], na.rm = TRUE)
      v_wd <- mean(wt_dmso[[ax]], na.rm = TRUE)
      v_tr <- mean(mut_drg[[ax]], na.rm = TRUE)
      gap <- v_md - v_wd
      delta_drug <- v_tr - v_md
      # % restoration toward WT baseline (positive = beneficial reversal!)
      pct_rev <- if (abs(gap) > 0.01) -100 * delta_drug / gap else NA_real_
      rows[[length(rows) + 1]] <- data.table(
        System = system_name, Drug = drg, Axis = ax,
        Mut_DMSO = v_md, WT_DMSO = v_wd, Mut_Drug = v_tr,
        Disease_Gap = gap, Drug_Delta = delta_drug, Pct_Reversal = pct_rev
      )
    }
  }
  rbindlist(rows)
}

rev_h151 <- calc_drug_reversal(prim_mac, "H151_STINGi", "Primary_Human_Mac")
rev_upri <- calc_drug_reversal(thp_upri, c("4u8C_IRE1i","CeapinA7_ATF6i","ISRIB_ISRi","GSK_PERKi","GCN2i","PKRi"), "THP1_Mac_UPRi")
rev_all  <- rbindlist(list(rev_h151, rev_upri))
cat("\n=== Causal Drug Perturbation Reversal of MSIS Axes (GSE295539, Nature 2026) ===\n")
print(rev_all[Axis %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","IPSI_rank")][, .(
  System, Drug, Axis, Gap = round(Disease_Gap, 3), Delta = round(Drug_Delta, 3), Pct_Rev = round(Pct_Reversal, 1)
)][order(Axis, -Pct_Rev)])

# -----------------------------------------------------------------------------
# 4. Targetable Axis Actionability Inside Non-VEXAS SLI-MDS Patients (GSE298019 & GSE114922)
# -----------------------------------------------------------------------------
cat("\n=== [4/4] Druggable Target Expression in SLI-MDS vs Non-SLI MDS ===\n")
drug_targets <- data.table(
  Gene = c("STING1","CGAS","TBK1","JAK1","JAK2","STAT1","TYK2","PSMB8","PSMB9","PSMB10","NLRP3","IL1B","IL1R1","FPR2","CXCR2","CCR1","CSF3R","TLR2"),
  Drug_Class = c("STINGi (H151)","STINGi (cGAS)","TBK1i","JAK1/2i (Rux/Tofa)","JAK1/2i (Rux/Tofa)","JAK-STATi","TYK2i (Deucravacitinib)",
                 "Immunoproteasome-i (KZR-616)","Immunoproteasome-i","Immunoproteasome-i","NLRP3i","Anti-IL1B (Canakinumab)","IL1R (Anakinra)",
                 "FPR2 Antagonist","CXCR2i","CCR1i","G-CSFR","TLR2i")
)

target_rows <- list()
for (cn in c("GSE298019", "GSE114922", "GSE58831")) {
  expr_m <- local_mds[[cn]]$expr
  sc_d <- switch(cn, GSE298019 = p4$sc298[disease_stage != "sAML_AML"], GSE114922 = p4$sc114[is_mds == TRUE], GSE58831 = p4$sc58[is_mds == TRUE])
  id_c <- switch(cn, GSE298019 = "expr_id", GSE114922 = "title", GSE58831 = "GEOID")
  sli_ids <- sc_d[SLI_Subtype == "SLI_MDS"][[id_c]]
  non_ids <- sc_d[SLI_Subtype != "SLI_MDS"][[id_c]]
  for (i in seq_len(nrow(drug_targets))) {
    g <- drug_targets$Gene[i]
    if (!(g %in% rownames(expr_m))) next
    v1 <- as.numeric(expr_m[g, sli_ids]); v0 <- as.numeric(expr_m[g, non_ids])
    target_rows[[length(target_rows) + 1]] <- data.table(
      Cohort = cn, Gene = g, Drug_Class = drug_targets$Drug_Class[i],
      Log2FC_SLI_vs_NonSLI = mean(v1, na.rm = TRUE) - mean(v0, na.rm = TRUE),
      P = wilcox.test(v1, v0)$p.value
    )
  }
}
target_dt <- rbindlist(target_rows)
target_dt[, FDR := p.adjust(P, method = "BH"), by = Cohort]
cat("Top Druggable Targets Upregulated in Non-VEXAS SLI-MDS across 3 Cohorts:\n")
print(dcast(target_dt, Gene + Drug_Class ~ Cohort, value.var = "Log2FC_SLI_vs_NonSLI")[order(-GSE298019)])

# -----------------------------------------------------------------------------
# 5. Generate Publication-Grade Figure 6
# -----------------------------------------------------------------------------
cat("\n=== Generating Figure 6 ===\n")

# Panel A: Baseline MSIS Sub-Axes vs AZA Response Across 4 Cohorts + Pooled (Heatmap of Delta R - NR)
a_plot <- copy(aza_base_dt)
a_plot[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank")),
  labels = rev(c("MSIS Composite","IFN-I/II + IP","ERAD/UPR/STING","Inflammasome","Skin Homing","IPSI")))]
a_plot[, Cohort_short := factor(Cohort,
  levels = c("GSE274999 (n=18)","GSE76203 (n=19)","GSE272173_Blast (n=14)","GSE272173_HI (n=11)","GSE77750 (n=32)","Pooled_4Cohorts (n=83)"),
  labels = c("GSE274999\n(n=18)","GSE76203\n(n=19)","GSE272173\nBlast (n=14)","GSE272173\nHI (n=11)","GSE77750\n(n=32)","Pooled\n(n=83)"))]
# Scale AUC centered at 0.5 (AUC - 0.5: + = sensitive to AZA, - = resistant to AZA)
a_plot[, eff_auc := AUC_for_R - 0.5]

p6A <- ggplot(a_plot, aes(Cohort_short, Axis_lbl, fill = eff_auc)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", AUC_for_R, ifelse(P < 0.05, "*", ""))), size = 2.9, fontface = "bold") +
  scale_fill_gradient2(low = "#DC2626", mid = "white", high = "#16A34A", midpoint = 0, limits = c(-0.35, 0.35),
                       name = "AUC - 0.5\n(+AZA Sens.\n-AZA Res.)") +
  labs(title = "A. Baseline MSIS Axes vs AZA Response (4 CD34+ Cohorts)",
       subtitle = "Green (>0.5): higher in AZA responders; Red (<0.5): higher in non-responders (*p<0.05)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

# Panel B: Longitudinal Paired PRE -> POST AZA Trajectory in GSE272173 (HI-R vs HI-NR) & GSE274999 (C1D1->C1D8)
traj272 <- melt(pair272[HI_R %in% c("R", "NR")],
                id.vars = c("pair_num", "HI_R"),
                measure.vars = c("MSIS_pre", "MSIS_post"),
                variable.name = "Time", value.name = "MSIS")
traj272[, Time := factor(Time, levels = c("MSIS_pre", "MSIS_post"), labels = c("PRE-AZA", "POST-AZA"))]
traj272[, HI_lbl := ifelse(HI_R == "R", "Hematologic Responder (HI-R, n=6)", "Hematologic Non-Resp (HI-NR, n=5)")]

p6B <- ggplot(traj272, aes(Time, MSIS, group = pair_num, color = HI_R)) +
  geom_line(linewidth = 0.9, alpha = 0.85) +
  geom_point(size = 2.6) +
  facet_wrap(~ HI_lbl) +
  scale_color_manual(values = c(R = "#16A34A", NR = "#DC2626"), guide = "none") +
  labs(title = "B. Paired PRE -> POST AZA MSIS Remodeling (GSE272173)",
       subtitle = sprintf("Delta-MSIS vs Delta-Hb r = %.2f | Persistent inflammation in HI-NR",
                          cor(pair272$dMSIS, pair272$dHb, method="spearman", use="complete.obs")),
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9.5)

# Panel C: Longitudinal GSE274999 Early (C1D1 -> C1D8 -> C6/Oral) IFN-IP & Inflammasome Remodeling
t274_plot <- melt(aza274[time_stage %in% c("1_Baseline_C1D1","2_Early_C1D8","3_Post_6Cycles","4_Oral_AZA_D21")],
                  id.vars = c("geo_accession", "patient_id", "char_group", "time_stage"),
                  measure.vars = c("MSIS_IFN_IP", "MSIS_Inflammasome"),
                  variable.name = "Axis", value.name = "Score")
t274_plot[, Stage := factor(time_stage,
  levels = c("1_Baseline_C1D1","2_Early_C1D8","3_Post_6Cycles","4_Oral_AZA_D21"),
  labels = c("C1D1", "C1D8", "Post-6C", "Oral D21"))]
t274_plot[, Axis := factor(Axis, levels = c("MSIS_IFN_IP","MSIS_Inflammasome"), labels = c("IFN-I/II + IP", "Inflammasome"))]

p6C <- ggplot(t274_plot, aes(Stage, Score, fill = char_group)) +
  geom_boxplot(alpha = 0.8, outlier.size = 0.9, position = position_dodge(0.75), width = 0.62) +
  facet_wrap(~ Axis, scales = "free_y") +
  scale_fill_manual(values = c("responder" = "#16A34A", "non-responder" = "#DC2626"),
                    labels = c("Non-Responder", "Responder"), name = "AZA Outcome") +
  labs(title = "C. Temporal AZA Dynamics (GSE274999, n=52)",
       subtitle = "Divergent dynamics of IFN-IP (viral mimicry) vs Inflammasome across treatment",
       x = NULL, y = "Singscore") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

# Panel D: Gold-Standard Causal Drug Reversal in GSE295539 (H151 STINGi + 6 UPRi!)
rev_plot <- rev_all[Axis %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","IPSI_rank")]
rev_plot[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","IPSI_rank")),
  labels = rev(c("MSIS Composite","IFN-I/II + IP","ERAD/UPR/STING","Inflammasome","IPSI")))]
rev_plot[, Drug_lbl := factor(Drug,
  levels = c("H151_STINGi","ISRIB_ISRi","GSK_PERKi","4u8C_IRE1i","CeapinA7_ATF6i","GCN2i","PKRi"),
  labels = c("H151\n(STINGi)*","ISRIB\n(ISRi)","GSK\n(PERKi)","4u8C\n(IRE1i)","CeapinA7\n(ATF6i)","GCN2i","PKRi"))]
rev_plot[, d_clip := pmax(-0.25, pmin(0.25, Drug_Delta))]

p6D <- ggplot(rev_plot, aes(Drug_lbl, Axis_lbl, fill = -d_clip)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(is.finite(Pct_Reversal), sprintf("%.0f%%", pmax(-150, pmin(150, Pct_Reversal))), sprintf("%+.2f", Drug_Delta))),
            size = 2.8, fontface = "bold") +
  scale_fill_gradient2(low = "#DC2626", mid = "white", high = "#16A34A", midpoint = 0, name = "Reversal\n(-Delta)") +
  labs(title = "D. Experimental Drug Reversal of MSIS Axes (GSE295539, Nature 2026)",
       subtitle = "Green (+%): reversal toward WT baseline (*H151 tested in primary human UBA1-mut macrophages)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

# Panel E: Druggable Target Upregulation in Non-VEXAS SLI-MDS Across 3 Cohorts
tg_ord <- target_dt[, .(m = mean(Log2FC_SLI_vs_NonSLI)), by = Gene][order(m)]$Gene
target_dt[, Gene_f := factor(Gene, levels = tg_ord)]
target_dt[, Cohort_lbl := factor(Cohort, levels = c("GSE298019","GSE114922","GSE58831"),
                                 labels = c("GSE298019\n(BM)", "GSE114922\n(CD34+)", "GSE58831\n(CD34+)"))]

p6E <- ggplot(target_dt, aes(Cohort_lbl, Gene_f, fill = pmax(-1.5, pmin(1.5, Log2FC_SLI_vs_NonSLI)))) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(FDR < 0.001, "***", ifelse(FDR < 0.01, "**", ifelse(FDR < 0.05, "*", "")))),
            size = 3.0, fontface = "bold", vjust = 0.75) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "log2FC\nSLI vs Non") +
  labs(title = "E. Actionable Therapeutic Targets in SLI-MDS",
       subtitle = "Consistent target overexpression across BMMNC & pure CD34+ cohorts",
       x = NULL, y = NULL) +
  theme_mds_sweet(8.8)

fig6 <- (p6A | p6B | p6C) / (p6D | p6E) +
  plot_annotation(
    title = "Figure 6. Azacitidine (HMA) Remodeling, STINGi/UPRi Causal Reversal & Precision Actionability in SLI-MDS",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )

ggsave(file.path(dir_fig, "Fig6_HMA_Remodeling_and_Drug_Reversal.pdf"), fig6, width = 18.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig6_HMA_Remodeling_and_Drug_Reversal.png"), fig6, width = 18.5, height = 11.5, dpi = 300)

saveRDS(list(
  aza_baseline = aza_base_dt, aza274 = aza274, aza76 = aza76, aza272 = aza272, aza77 = aza77,
  pair274 = pair274, pair272 = pair272,
  gse295539_scores = sc295, drug_reversal = rev_all, druggable_targets = target_dt
), file.path(dir_der, "phase6_hma_drug_results.rds"))

wb <- createWorkbook()
addWorksheet(wb, "AZA_Baseline_4Cohorts"); writeData(wb, "AZA_Baseline_4Cohorts", aza_base_dt)
addWorksheet(wb, "GSE272173_Paired_HI");   writeData(wb, "GSE272173_Paired_HI", pair272)
addWorksheet(wb, "GSE274999_Paired_D8");   writeData(wb, "GSE274999_Paired_D8", pair274)
addWorksheet(wb, "GSE295539_DrugReversal");writeData(wb, "GSE295539_DrugReversal", rev_all)
addWorksheet(wb, "SLI_MDS_DrugTargets");   writeData(wb, "SLI_MDS_DrugTargets", target_dt)
saveWorkbook(wb, file.path(dir_tab, "TableS7_Phase6_HMA_and_Drug_Reversal.xlsx"), overwrite = TRUE)

cat("\n=== PHASE 6 COMPLETE! Saved Fig6, phase6_hma_drug_results.rds, and TableS7 ===\n")
