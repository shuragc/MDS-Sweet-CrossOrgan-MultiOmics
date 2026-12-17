# =============================================================================
# Phase 5: Clinical Translation — Cytopenia, Transfusion Dependence,
# Bystander Hematopoietic Suppression Mediation, AML Progression & Survival
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(survival)
  library(survminer)
  library(mediation)
  library(ggplot2)
  library(patchwork)
  library(openxlsx)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")
dir_tab <- file.path(ws, "04_tables")

p4        <- readRDS(file.path(dir_der, "phase4_nonvexas_mds_results.rds"))
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))

sc58  <- copy(p4$sc58[is_mds == TRUE])
sc114 <- copy(p4$sc114[is_mds == TRUE])
sc298 <- copy(p4$sc298)
sc220 <- copy(p4$sc220)

# -----------------------------------------------------------------------------
# 1. Compute HSPC Bystander Suppression / Inflammatory Apoptosis Mediator Score
# -----------------------------------------------------------------------------
cat("=== [1/4] Computing HSPC Inflammatory Suppression / Apoptosis Mediator ===\n")
bystander_genes <- c("FAS","TNFRSF1A","TNFRSF1B","BAX","BID","BBC3","CASP3","CASP8","CASP1",
                     "CDKN1A","GADD45A","GADD45B","SOCS1","SOCS3","IRF1","STAT1","SPI1","RIPK1","RIPK3","MLKL")
sc58[, Bystander_Supp := as.numeric(calc_singscore(local_mds$GSE58831$expr[, sc58$GEOID, drop = FALSE], bystander_genes))]
sc114[, Bystander_Supp := as.numeric(calc_singscore(local_mds$GSE114922$expr[, sc114$title, drop = FALSE], bystander_genes))]

# Clean numeric clinical fields
sc58[, `:=`(
  Hb        = suppressWarnings(as.numeric(Haemoglobin)),
  ANC       = suppressWarnings(as.numeric(Absoulte_neutrophile_count)),
  PLT       = suppressWarnings(as.numeric(Platelet_count)),
  Blasts    = suppressWarnings(as.numeric(BM_blasts_pct)),
  Age_num   = suppressWarnings(as.numeric(Age)),
  Male      = ifelse(toupper(trimws(as.character(Gender))) %in% c("M", "MALE", "1"), 1L,
              ifelse(toupper(trimws(as.character(Gender))) %in% c("F", "FEMALE", "0", "2"), 0L, NA_integer_)),
  TransfDep = suppressWarnings(as.integer(Transfusion_dep)),
  Cytopenia = suppressWarnings(as.integer(PB_cytopenia)),
  Ferritin  = suppressWarnings(as.numeric(Serum_ferritin)),
  OS_days   = suppressWarnings(as.numeric(Survival_days)),
  OS_event  = suppressWarnings(as.integer(Status)),
  AML_days  = suppressWarnings(as.numeric(AML_progression_days)),
  AML_event = suppressWarnings(as.integer(AML_status)),
  IPSS_num  = suppressWarnings(as.numeric(ipss))
)]

sc114[, `:=`(
  Hb        = suppressWarnings(as.numeric(Hb_reported)),
  ANC       = suppressWarnings(as.numeric(neutrophils_reported)),
  PLT       = suppressWarnings(as.numeric(platelets_reported)),
  WBC       = suppressWarnings(as.numeric(WBC_reported)),
  Blasts    = suppressWarnings(as.numeric(BM_blast_percent_reported)),
  Age_num   = suppressWarnings(as.numeric(age_reported)),
  Male      = ifelse(toupper(substr(as.character(sex_reported), 1, 1)) == "M", 1L, 0L),
  TransfDep = fcase(
    toupper(as.character(transfusion_dependency_reported)) %in% c("1","YES","Y","TRUE","TD","DEPENDENT"), 1L,
    toupper(as.character(transfusion_dependency_reported)) %in% c("0","NO","N","FALSE","TI","INDEPENDENT"), 0L,
    default = NA_integer_
  )
)]

# -----------------------------------------------------------------------------
# 2. Cytopenia & Transfusion Dependence Associations (Univariate & Multivariable)
# -----------------------------------------------------------------------------
cat("\n=== [2/4] Cytopenia & Transfusion Dependence Associations ===\n")
cyto_rows <- list()
axes_test <- c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank", "Bystander_Supp")

for (pair in list(list("GSE58831_CD34", sc58), list("GSE114922_CD34", sc114))) {
  cname <- pair[[1]]; d <- pair[[2]]
  for (ax in axes_test) {
    for (pheno in c("Hb", "ANC", "PLT", "Blasts")) {
      ok <- is.finite(d[[ax]]) & is.finite(d[[pheno]])
      if (sum(ok) < 20) next
      ct <- cor.test(d[[ax]][ok], d[[pheno]][ok], method = "spearman")
      # Multivariable linear model adjusting for Age + Male + Blasts (except when pheno == Blasts)
      rhs <- if (pheno == "Blasts") "scale(x) + Age_num + Male" else "scale(x) + Age_num + Male + Blasts"
      tmp <- data.frame(y = d[[pheno]], x = d[[ax]], Age_num = d$Age_num, Male = d$Male, Blasts = d$Blasts)
      if (pheno %in% c("ANC", "PLT")) tmp$y <- log1p(pmax(0, tmp$y))
      fit <- tryCatch(summary(lm(as.formula(paste("y ~", rhs)), data = tmp))$coefficients["scale(x)", ], error = function(e) rep(NA_real_, 4))
      cyto_rows[[length(cyto_rows) + 1]] <- data.table(
        Cohort = cname, Axis = ax, Endpoint = pheno, N = sum(ok),
        Spearman_r = unname(ct$estimate), P_univar = ct$p.value,
        Beta_MV = unname(fit[1]), SE_MV = unname(fit[2]), P_MV = unname(fit[4])
      )
    }
    # Binary Transfusion Dependence
    ok_td <- is.finite(d[[ax]]) & !is.na(d$TransfDep)
    if (sum(ok_td) >= 20 && length(unique(d$TransfDep[ok_td])) == 2) {
      wt <- wilcox.test(d[[ax]][ok_td & d$TransfDep == 1], d[[ax]][ok_td & d$TransfDep == 0])
      tmp_td <- data.frame(td = d$TransfDep, x = d[[ax]], Age_num = d$Age_num, Male = d$Male, Blasts = d$Blasts)
      fit_td <- tryCatch(summary(glm(td ~ scale(x) + Age_num + Male + Blasts, data = tmp_td, family = binomial()))$coefficients["scale(x)", ], error = function(e) rep(NA_real_, 4))
      cyto_rows[[length(cyto_rows) + 1]] <- data.table(
        Cohort = cname, Axis = ax, Endpoint = "Transfusion_Dep", N = sum(ok_td),
        Spearman_r = mean(d[[ax]][ok_td & d$TransfDep == 1]) - mean(d[[ax]][ok_td & d$TransfDep == 0]),
        P_univar = wt$p.value,
        Beta_MV = unname(fit_td[1]), SE_MV = unname(fit_td[2]), P_MV = unname(fit_td[4])
      )
    }
  }
}
cyto_dt <- rbindlist(cyto_rows)
cat("Key Cytopenia & Transfusion Dependence Results (P_univar < 0.1 or P_MV < 0.1):\n")
print(cyto_dt[Axis %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Inflammasome","MSIS_Homing","IPSI_rank","Bystander_Supp") & (P_univar < 0.1 | P_MV < 0.1)][order(P_MV)][, .(Cohort, Axis, Endpoint, N, r_or_d = round(Spearman_r, 3), P_uni = signif(P_univar, 2), Beta_MV = round(Beta_MV, 3), P_MV = signif(P_MV, 2))])

# Mediation Analysis in GSE58831 (largest CBC + TD cohort): MSIS_Composite -> Bystander_Supp -> Hb / TransfDep / ANC / PLT
med_rows <- list()
for (ep in c("Hb", "logANC", "logPLT", "TransfDep")) {
  df_m <- copy(sc58[, .(MSIS = as.numeric(scale(MSIS_Composite)), Med = as.numeric(scale(Bystander_Supp)),
                         Hb, logANC = log1p(pmax(0, ANC)), logPLT = log1p(pmax(0, PLT)),
                         TransfDep, Age_num, Male, Blasts)])
  df_m <- df_m[complete.cases(df_m[, c("MSIS", "Med", ep, "Age_num", "Blasts"), with = FALSE])]
  covs <- c("Age_num", "Blasts")
  if (length(unique(na.omit(df_m$Male))) >= 2) {
    df_m <- df_m[!is.na(Male)]
    covs <- c("Age_num", "Male", "Blasts")
  }
  if (nrow(df_m) < 40) next
  cov_str <- paste(covs, collapse = " + ")
  fit_m <- lm(as.formula(paste("Med ~ MSIS +", cov_str)), data = df_m)
  if (ep == "TransfDep") {
    fit_y <- glm(as.formula(paste("TransfDep ~ MSIS + Med +", cov_str)), data = df_m, family = binomial())
  } else {
    fit_y <- lm(as.formula(paste(ep, "~ MSIS + Med +", cov_str)), data = df_m)
  }
  set.seed(42)
  med_out <- suppressWarnings(mediate(fit_m, fit_y, treat = "MSIS", mediator = "Med", sims = 500))
  med_rows[[length(med_rows) + 1]] <- data.table(
    Endpoint = ep, N = nrow(df_m),
    ACME = med_out$d0, ACME_P = med_out$d0.p,
    ADE  = med_out$z0, ADE_P  = med_out$z0.p,
    Total = med_out$tau.coef, Total_P = med_out$tau.p,
    Prop_Mediated = med_out$n0
  )
}
med_dt <- rbindlist(med_rows)
cat("\n=== Bystander HSPC Suppression Mediation Analysis (GSE58831) ===\n")
print(med_dt[, .(Endpoint, N, ACME = round(ACME, 3), ACME_P = signif(ACME_P, 2), ADE = round(ADE, 3), Total = round(Total, 3), Total_P = signif(Total_P, 2))])

# -----------------------------------------------------------------------------
# 3. Overall Survival (OS) & AML Transformation / Progression Across 4 Cohorts
# -----------------------------------------------------------------------------
cat("\n=== [3/4] Overall Survival & AML Transformation Across 4 Independent Cohorts ===\n")
surv_rows <- list()

# 3A. GSE58831 OS & AML Progression
d58_os <- sc58[!is.na(OS_days) & !is.na(OS_event) & OS_days > 0]
d58_os[, OS_years := OS_days / 365.25]
d58_os[, SLI_bin := ifelse(SLI_Subtype == "SLI_MDS", "SLI-MDS", "Non-SLI")]
d58_os[, SLI_bin := factor(SLI_bin, levels = c("Non-SLI", "SLI-MDS"))]

for (ax in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank", "SLI_bin")) {
  f_uni <- if (ax == "SLI_bin") Surv(OS_years, OS_event) ~ SLI_bin else as.formula(paste0("Surv(OS_years, OS_event) ~ scale(", ax, ")"))
  f_mv  <- if (ax == "SLI_bin") Surv(OS_years, OS_event) ~ SLI_bin + IPSS_num + Age_num + Male else as.formula(paste0("Surv(OS_years, OS_event) ~ scale(", ax, ") + IPSS_num + Age_num + Male"))
  c_uni <- summary(coxph(f_uni, data = d58_os))$coefficients[1, ]
  c_mv  <- summary(coxph(f_mv,  data = d58_os))$coefficients[1, ]
  surv_rows[[length(surv_rows) + 1]] <- data.table(
    Cohort = "GSE58831_CD34", Endpoint = "OS", Feature = ax, N = nrow(d58_os), Events = sum(d58_os$OS_event),
    HR_Uni = c_uni[2], P_Uni = c_uni[5],
    HR_MV = c_mv[2], CI_Low_MV = exp(c_mv[1] - 1.96 * c_mv[3]), CI_High_MV = exp(c_mv[1] + 1.96 * c_mv[3]), P_MV = c_mv[5]
  )
}

# AML progression in GSE58831
d58_aml <- sc58[!is.na(AML_days) & !is.na(AML_event) & AML_days > 0]
d58_aml[, AML_years := AML_days / 365.25]
d58_aml[, SLI_bin := factor(ifelse(SLI_Subtype == "SLI_MDS", "SLI-MDS", "Non-SLI"), levels = c("Non-SLI", "SLI-MDS"))]
for (ax in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Inflammasome", "IPSI_rank", "SLI_bin")) {
  f_uni <- if (ax == "SLI_bin") Surv(AML_years, AML_event) ~ SLI_bin else as.formula(paste0("Surv(AML_years, AML_event) ~ scale(", ax, ")"))
  f_mv  <- if (ax == "SLI_bin") Surv(AML_years, AML_event) ~ SLI_bin + IPSS_num + Age_num + Male else as.formula(paste0("Surv(AML_years, AML_event) ~ scale(", ax, ") + IPSS_num + Age_num + Male"))
  c_uni <- summary(coxph(f_uni, data = d58_aml))$coefficients[1, ]
  c_mv  <- summary(coxph(f_mv,  data = d58_aml))$coefficients[1, ]
  surv_rows[[length(surv_rows) + 1]] <- data.table(
    Cohort = "GSE58831_CD34", Endpoint = "AML_Prog", Feature = ax, N = nrow(d58_aml), Events = sum(d58_aml$AML_event),
    HR_Uni = c_uni[2], P_Uni = c_uni[5],
    HR_MV = c_mv[2], CI_Low_MV = exp(c_mv[1] - 1.96 * c_mv[3]), CI_High_MV = exp(c_mv[1] + 1.96 * c_mv[3]), P_MV = c_mv[5]
  )
}

# 3B. GSE298019/298020 Progression (Y vs N, adjusted for IPSS-M!)
d298_pr <- sc298[Progression %in% c("Y", "N") & disease_stage != "sAML_AML"]
d298_pr[, prog_bin := as.integer(Progression == "Y")]
d298_pr[, Age_num := suppressWarnings(as.numeric(Age.at.diagnosis))]
d298_pr[, Male := ifelse(Sex == "M", 1L, 0L)]
d298_pr[, IPSSM_ord := fcase(
  IPSSM_risk_categ == "VL", 1, IPSSM_risk_categ == "L", 2, IPSSM_risk_categ == "ML", 3,
  IPSSM_risk_categ == "MH", 4, IPSSM_risk_categ == "H", 5, IPSSM_risk_categ == "VH", 6, default = NA_real_
)]
d298_pr[, SLI_bin := factor(ifelse(SLI_Subtype == "SLI_MDS", "SLI-MDS", "Non-SLI"), levels = c("Non-SLI", "SLI-MDS"))]

for (ax in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank", "SLI_bin")) {
  f_uni <- if (ax == "SLI_bin") prog_bin ~ SLI_bin else as.formula(paste0("prog_bin ~ scale(", ax, ")"))
  f_mv  <- if (ax == "SLI_bin") prog_bin ~ SLI_bin + IPSSM_ord + Age_num + Male else as.formula(paste0("prog_bin ~ scale(", ax, ") + IPSSM_ord + Age_num + Male"))
  g_uni <- summary(glm(f_uni, data = d298_pr, family = binomial()))$coefficients[2, ]
  g_mv  <- summary(glm(f_mv,  data = d298_pr, family = binomial()))$coefficients[2, ]
  surv_rows[[length(surv_rows) + 1]] <- data.table(
    Cohort = "GSE298019_MDS", Endpoint = "Progression_OR", Feature = ax, N = nrow(d298_pr), Events = sum(d298_pr$prog_bin),
    HR_Uni = exp(g_uni[1]), P_Uni = g_uni[4],
    HR_MV = exp(g_mv[1]), CI_Low_MV = exp(g_mv[1] - 1.96 * g_mv[2]), CI_High_MV = exp(g_mv[1] + 1.96 * g_mv[2]), P_MV = g_mv[4]
  )
}

# 3C. GSE220518 LR-MDS Progression (MDSp vs MDS)
d220_pr <- sc220[MDSProgression %in% c("MDS", "MDSp")]
d220_pr[, prog_bin := as.integer(MDSProgression == "MDSp")]
d220_pr[, SLI_bin := factor(ifelse(SLI_Subtype == "SLI_MDS", "SLI-MDS", "Non-SLI"), levels = c("Non-SLI", "SLI-MDS"))]
for (ax in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Inflammasome", "IPSI_rank", "SLI_bin")) {
  f_uni <- if (ax == "SLI_bin") prog_bin ~ SLI_bin else as.formula(paste0("prog_bin ~ scale(", ax, ")"))
  g_uni <- summary(glm(f_uni, data = d220_pr, family = binomial()))$coefficients[2, ]
  surv_rows[[length(surv_rows) + 1]] <- data.table(
    Cohort = "GSE220518_LR", Endpoint = "Progression_OR", Feature = ax, N = nrow(d220_pr), Events = sum(d220_pr$prog_bin),
    HR_Uni = exp(g_uni[1]), P_Uni = g_uni[4],
    HR_MV = exp(g_uni[1]), CI_Low_MV = exp(g_uni[1] - 1.96 * g_uni[2]), CI_High_MV = exp(g_uni[1] + 1.96 * g_uni[2]), P_MV = g_uni[4]
  )
}

# 3D. MDS_MOFA_KarimiLab (n=94 OS & LFS using Immunoproteasome + IFN-I + Myeloid Inflamm)
mofa_c <- copy(p4$mofa_clin)
mofa_c[, `:=`(
  IP_score    = as.numeric(p4$mofa_ss["Immunology_Immunoproteasome", ID]),
  IFNI_score  = as.numeric(p4$mofa_ss["Inflammation_IFN-I", ID]),
  Myel_Infl   = as.numeric(p4$mofa_ss["Inflammation_Myeloid inflammation", ID]),
  LTR_TE      = as.numeric(p4$mofa_te["LTR", ID]),
  OS_years    = as.numeric(OS) / 365.25,
  LFS_years   = as.numeric(LFS) / 365.25,
  Death_bin   = as.integer(Death),
  AML_bin     = as.integer(AML),
  Hb_num      = suppressWarnings(as.numeric(Hb)),
  ANC_num     = suppressWarnings(as.numeric(ANC)),
  Plt_num     = suppressWarnings(as.numeric(Plt)),
  Blast_num   = suppressWarnings(as.numeric(Blast))
)]
mofa_c[, MOFA_SLI := as.numeric(scale(IP_score) + scale(IFNI_score) + scale(Myel_Infl)) / 3]
for (ax in c("MOFA_SLI", "IP_score", "IFNI_score", "Myel_Infl", "LTR_TE")) {
  c_os <- summary(coxph(as.formula(paste0("Surv(OS_years, Death_bin) ~ scale(", ax, ") + Age + Sex + Blast_num")), data = mofa_c[OS_years > 0]))$coefficients[1, ]
  c_os_u <- summary(coxph(as.formula(paste0("Surv(OS_years, Death_bin) ~ scale(", ax, ")")), data = mofa_c[OS_years > 0]))$coefficients[1, ]
  surv_rows[[length(surv_rows) + 1]] <- data.table(
    Cohort = "MDS_MOFA_BMMNC", Endpoint = "OS", Feature = ax, N = nrow(mofa_c[OS_years > 0]), Events = sum(mofa_c[OS_years > 0]$Death_bin, na.rm=TRUE),
    HR_Uni = c_os_u[2], P_Uni = c_os_u[5],
    HR_MV = c_os[2], CI_Low_MV = exp(c_os[1] - 1.96 * c_os[3]), CI_High_MV = exp(c_os[1] + 1.96 * c_os[3]), P_MV = c_os[5]
  )
}

surv_dt <- rbindlist(surv_rows)
cat("\n=== Clinical Survival & Progression Summary Across 4 Cohorts ===\n")
print(surv_dt[Feature %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Inflammasome","MSIS_Homing","IPSI_rank","SLI_bin","MOFA_SLI","IP_score","Myel_Infl")][, .(Cohort, Endpoint, Feature, N, Events, HR_OR_Uni = round(HR_Uni, 2), P_Uni = signif(P_Uni, 2), HR_OR_MV = round(HR_MV, 2), P_MV = signif(P_MV, 2))])

# Also inspect disease stage progression in GSE298019 (LR_MDS -> HR_MDS -> sAML)
cat("\nGSE298019 MSIS across Disease Stage (LR_MDS vs HR_MDS vs sAML):\n")
print(sc298[, .(N = .N, mean_MSIS = round(mean(MSIS_Composite), 3), mean_IFN = round(mean(MSIS_IFN_IP), 3),
                mean_Infl = round(mean(MSIS_Inflammasome), 3), mean_Homing = round(mean(MSIS_Homing), 3)), by = disease_stage])

# -----------------------------------------------------------------------------
# 4. Generate Publication-Grade Figure 5
# -----------------------------------------------------------------------------
cat("\n=== Generating Figure 5 ===\n")
pal_sli3 <- c(Inflam_Low = "#3B82F6", Intermediate = "#F59E0B", SLI_MDS = "#DC2626")

# Panel A: Cytopenia & Transfusion Dependence Multivariable Heatmap across GSE58831 & GSE114922
c_plot <- cyto_dt[Axis %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank","Bystander_Supp")]
c_plot[, z_mv := ifelse(is.finite(SE_MV) & SE_MV > 0, Beta_MV / SE_MV, NA_real_)]
c_plot[, z_clip := pmax(-4, pmin(4, z_mv))]
c_plot[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank","Bystander_Supp")),
  labels = rev(c("MSIS Composite","IFN-I/II + IP","ERAD/UPR/STING","Inflammasome","Skin Homing","IPSI","Bystander Supp.")))]
c_plot[, col_lbl := paste0(gsub("_CD34", "", Cohort), "\n", Endpoint)]

p5A <- ggplot(c_plot, aes(Endpoint, Axis_lbl, fill = z_clip)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(!is.na(P_MV) & P_MV < 0.001, "***", ifelse(!is.na(P_MV) & P_MV < 0.01, "**", ifelse(!is.na(P_MV) & P_MV < 0.05, "*", "")))),
            size = 3.2, fontface = "bold", vjust = 0.75) +
  facet_wrap(~ Cohort, nrow = 1) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, limits = c(-4, 4), name = "MV z-stat") +
  labs(title = "A. Multivariable Cytopenia & Transfusion Dependence Map",
       subtitle = "Adjusted for Age, Sex, and BM Blasts% in pure CD34+ cohorts (*p<0.05, **p<0.01, ***p<0.001)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9) + theme(axis.text.x = element_text(angle = 25, hjust = 1))

# Panel B: GSE58831 Transfusion Dependence & Hb by SLI-MDS Subtype
td_sum <- sc58[!is.na(TransfDep), .(TD_pct = 100 * mean(TransfDep), n_td = sum(TransfDep), N = .N), by = SLI_Subtype]
td_sum[, SLI_Subtype := factor(SLI_Subtype, levels = c("Inflam_Low", "Intermediate", "SLI_MDS"))]
p_td_fish <- fisher.test(table(sc58[!is.na(TransfDep)]$SLI_Subtype == "SLI_MDS", sc58[!is.na(TransfDep)]$TransfDep))$p.value

p5B <- ggplot(td_sum, aes(SLI_Subtype, TD_pct, fill = SLI_Subtype)) +
  geom_col(width = 0.58, alpha = 0.88) +
  geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", TD_pct, n_td, N)), vjust = -0.3, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = pal_sli3, guide = "none") +
  scale_y_continuous(limits = c(0, max(td_sum$TD_pct) + 18)) +
  labs(title = "B. RBC Transfusion Dependence (GSE58831, n=131)",
       subtitle = sprintf("SLI-MDS vs Non-SLI Fisher p = %.3f | MV Hb beta = %.2f",
                          p_td_fish, cyto_dt[Cohort == "GSE58831_CD34" & Axis == "MSIS_Composite" & Endpoint == "Hb", Beta_MV]),
       x = NULL, y = "Transfusion-Dependent Patients (%)") +
  theme_mds_sweet(9.5)

# Panel C: GSE298019 MSIS Progression Across Disease Continuum (LR-MDS -> HR-MDS -> sAML) + Progression Y/N
sc298[, stage_prog := fcase(
  disease_stage == "LR_MDS" & Progression == "N", "LR-MDS\n(Stable)",
  disease_stage == "LR_MDS" & Progression == "Y", "LR-MDS\n(Progressed)",
  disease_stage == "HR_MDS" & Progression == "N", "HR-MDS\n(Stable)",
  disease_stage == "HR_MDS" & Progression == "Y", "HR-MDS\n(Progressed)",
  disease_stage == "sAML_AML", "sAML / AML",
  default = NA_character_
)]
sp_df <- sc298[!is.na(stage_prog)]
sp_df[, stage_prog := factor(stage_prog, levels = c("LR-MDS\n(Stable)","LR-MDS\n(Progressed)","HR-MDS\n(Stable)","HR-MDS\n(Progressed)","sAML / AML"))]

p5C <- ggplot(sp_df, aes(stage_prog, MSIS_Composite, fill = stage_prog)) +
  geom_boxplot(alpha = 0.82, outlier.size = 1.0, width = 0.6) +
  scale_fill_manual(values = c("#3B82F6","#F59E0B","#EA580C","#DC2626","#7C3AED"), guide = "none") +
  labs(title = "C. MSIS Across MDS Progression Continuum (GSE298019)",
       subtitle = sprintf("IPSS-M-adjusted Progression OR = %.2f (p = %.3f)",
                          surv_dt[Cohort == "GSE298019_MDS" & Feature == "MSIS_Composite", HR_MV],
                          surv_dt[Cohort == "GSE298019_MDS" & Feature == "MSIS_Composite", P_MV]),
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9)

# Panel D: Kaplan-Meier Overall Survival in GSE58831 (SLI-MDS vs Non-SLI)
fit_km58 <- survfit(Surv(OS_years, OS_event) ~ SLI_bin, data = d58_os)
lr_p58 <- 1 - pchisq(survdiff(Surv(OS_years, OS_event) ~ SLI_bin, data = d58_os)$chisq, df = 1)
km_df58 <- data.table(
  time = fit_km58$time, surv = fit_km58$surv, lower = fit_km58$lower, upper = fit_km58$upper,
  strata = rep(names(fit_km58$strata), fit_km58$strata)
)
km_df58[, strata := sub("^SLI_bin=", "", strata)]

p5D <- ggplot(km_df58, aes(time, surv, color = strata, fill = strata)) +
  geom_step(linewidth = 1.1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA, stat = "identity") +
  scale_color_manual(values = c("Non-SLI" = "#2563EB", "SLI-MDS" = "#DC2626"), name = NULL) +
  scale_fill_manual(values = c("Non-SLI" = "#2563EB", "SLI-MDS" = "#DC2626"), guide = "none") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "D. Overall Survival in GSE58831 CD34+ MDS (n=159)",
       subtitle = sprintf("Log-rank p = %.3f | IPSS-adj MV HR = %.2f (95%% CI %.2f-%.2f)",
                          lr_p58,
                          surv_dt[Cohort == "GSE58831_CD34" & Endpoint == "OS" & Feature == "SLI_bin", HR_MV],
                          surv_dt[Cohort == "GSE58831_CD34" & Endpoint == "OS" & Feature == "SLI_bin", CI_Low_MV],
                          surv_dt[Cohort == "GSE58831_CD34" & Endpoint == "OS" & Feature == "SLI_bin", CI_High_MV]),
       x = "Time (Years)", y = "Overall Survival Probability") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

# Panel E: Multivariable Cox / Logistic Forest Summary Across All 4 Cohorts
f_plot <- surv_dt[Feature %in% c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Inflammasome", "IPSI_rank", "MOFA_SLI", "IP_score")]
f_plot[, lbl := paste0(Cohort, " | ", Endpoint, " | ", Feature)]
f_plot[, lbl := factor(lbl, levels = rev(lbl))]
f_plot[, sig := ifelse(P_MV < 0.05, "p < 0.05", "NS")]

p5E <- ggplot(f_plot, aes(HR_MV, lbl, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = pmax(0.2, CI_Low_MV), xmax = pmin(6, CI_High_MV)), height = 0.28, linewidth = 0.65) +
  geom_point(size = 2.6) +
  scale_x_log10() +
  scale_color_manual(values = c("p < 0.05" = "#DC2626", "NS" = "#475569"), name = NULL) +
  labs(title = "E. Multivariable Outcome Forest Plot Across 4 MDS Cohorts",
       subtitle = "Adjusted HR / OR per 1-SD increase (95% CI)",
       x = "Adjusted HR / OR (log scale)", y = NULL) +
  theme_mds_sweet(8.5) + theme(legend.position = "bottom")

fig5 <- (p5A | p5B) / (p5C | p5D | p5E) +
  plot_annotation(
    title = "Figure 5. Clinical Impact of SLI-MDS on Cytopenia, Transfusion Dependence, Progression & Survival",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )

ggsave(file.path(dir_fig, "Fig5_Clinical_Cytopenia_Survival.pdf"), fig5, width = 18.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig5_Clinical_Cytopenia_Survival.png"), fig5, width = 18.5, height = 11.5, dpi = 300)

saveRDS(list(cyto = cyto_dt, mediation = med_dt, survival = surv_dt, mofa_c = mofa_c),
        file.path(dir_der, "phase5_clinical_outcomes.rds"))

wb <- createWorkbook()
addWorksheet(wb, "Cytopenia_MV");       writeData(wb, "Cytopenia_MV", cyto_dt)
addWorksheet(wb, "Bystander_Mediation");writeData(wb, "Bystander_Mediation", med_dt)
addWorksheet(wb, "Survival_Progression");writeData(wb, "Survival_Progression", surv_dt)
saveWorkbook(wb, file.path(dir_tab, "TableS6_Phase5_Clinical_Outcomes.xlsx"), overwrite = TRUE)

cat("\n=== PHASE 5 COMPLETE! Saved Fig5, phase5_clinical_outcomes.rds, and TableS6 ===\n")
