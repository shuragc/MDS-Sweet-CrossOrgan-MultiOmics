# =============================================================================
# Phase 9: Build Publication-Grade Figure S1 & Table S10
# Step 1 Calibration (GSE196052 Real-Patient VEXAS CD34+ scRNA & Human UBA1-KD)
# + Step 2 Benchmark (SLI-MDS vs Blood 2026 PU.1 Subset D & MDS-L SPI1-KO/DB2115)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(openxlsx)
  library(survival)
})

ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")
dir_tab <- file.path(ws, "04_tables")
source(file.path(ws, "01_scripts/00_utils_harmonize_and_score.R"))

p3d <- readRDS(file.path(dir_der, "phase3d_gse196052_audit.rds"))
p4  <- readRDS(file.path(dir_der, "phase4_nonvexas_mds_results.rds"))
p4d <- readRDS(file.path(dir_der, "phase4d_sli_vs_blood2026_pu1.rds"))
p6  <- readRDS(file.path(dir_der, "phase6_hma_drug_results.rds"))
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))

# -----------------------------------------------------------------------------
# Panel A: GSE196052 Real-Patient VEXAS CD34+ scRNA Matched-Lineage Audit (98.6k cells)
# -----------------------------------------------------------------------------
lin_st <- copy(p3d$sc_lin_stats[Lineage %in% c("HSC_MPP", "GMP_Myeloid") &
                                Axis %in% c("S100A8_9", "ATF4", "Inflammasome", "Homing", "IFN6", "IFN_IP", "UBA1", "IPSI_diff")])
lin_st[, Axis_lbl := factor(Axis,
  levels = rev(c("S100A8_9", "ATF4", "Inflammasome", "Homing", "IFN6", "IFN_IP", "UBA1", "IPSI_diff")),
  labels = rev(c("S100A8/A9 Alarmins", "ATF4 (ERAD/ISR)", "Inflammasome", "Skin Homing", "IFN-I (6-gene)", "MSIS IFN-IP", "UBA1 Expression", "IPSI (PSMB8-10 vs 7)")))]
lin_st[, Lin_lbl := ifelse(Lineage == "HSC_MPP", "HSC / MPP", "GMP / Myeloid Prog.")]
lin_st[, dir_col := ifelse(AUC_All >= 0.5, "VEXAS > HD", "VEXAS < HD")]
lin_st[, star := ifelse(P_All < 0.01, "**", ifelse(P_All < 0.05, "*", ""))]

pA <- ggplot(lin_st, aes(AUC_All, Axis_lbl, color = dir_col, shape = Lin_lbl)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey45") +
  geom_linerange(aes(xmin = pmin(0.5, AUC_All), xmax = pmax(0.5, AUC_All)),
                 position = position_dodge(width = 0.52), linewidth = 0.85, alpha = 0.75) +
  geom_point(size = 3.1, position = position_dodge(width = 0.52)) +
  geom_text(aes(label = paste0(sprintf("%.2f", AUC_All), star),
                hjust = ifelse(AUC_All >= 0.5, -0.25, 1.25)),
            position = position_dodge(width = 0.52), size = 2.75, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("VEXAS > HD" = "#DC2626", "VEXAS < HD" = "#2563EB"), name = NULL) +
  scale_shape_manual(values = c("HSC / MPP" = 16, "GMP / Myeloid Prog." = 17), name = "CD34+ Lineage") +
  coord_cartesian(xlim = c(-0.12, 1.16)) +
  labs(title = "A. Real-Patient VEXAS CD34+ scRNA Audit (GSE196052, 98.6k cells)",
       subtitle = "ATF4 & S100A8/9 surge in matched HSC/GMP (AUC 0.93-1.00*); IPSI/IFN-IP suppressed in treated BM",
       x = "Donor-Level ROC-AUC (9 VEXAS vs Age-Matched HD)", y = NULL) +
  theme_mds_sweet(9) + theme(legend.position = "bottom", legend.box = "vertical")

# -----------------------------------------------------------------------------
# Panel B: H1 Calibration - Human Myeloid UBA1-KD Stress vs Static UBA1 mRNA & Mouse TAK-243
# -----------------------------------------------------------------------------
h1_static <- copy(p4$h1_uba1[Feature %in% c("UBA1_expr", "UBE2G2_expr", "TAK243_Mimicry")])
h1_static[, Cohort := fcase(
  Cohort == "GSE298019", "GSE298019\n(CD34+)",
  Cohort == "GSE220518", "GSE220518\n(LR-BM)",
  Cohort == "GSE114922", "GSE114922\n(CD34+)",
  Cohort == "GSE58831",  "GSE58831\n(CD34+)"
)]
h1_static[, Feature_lbl := fcase(
  Feature == "UBA1_expr", "Static UBA1 mRNA",
  Feature == "UBE2G2_expr", "Static UBE2G2 mRNA",
  Feature == "TAK243_Mimicry", "Mouse LSK TAK-243"
)]
h1_hm <- copy(p3d$h1_human_mds)
h1_hm[, Cohort := fcase(
  Cohort == "GSE298019_CD34",  "GSE298019\n(CD34+)",
  Cohort == "GSE220518_LR_BM", "GSE220518\n(LR-BM)",
  Cohort == "GSE114922_CD34",  "GSE114922\n(CD34+)",
  Cohort == "GSE58831_CD34",   "GSE58831\n(CD34+)"
)]
h1_hm[, Feature_lbl := "Human Myeloid UBA1-KD\n(U937+THP-1 Stress Sig.)"]

h1_cmp <- rbindlist(list(
  h1_static[, .(Cohort, Feature_lbl, r = r_MSIS, p = p_MSIS)],
  h1_hm[,     .(Cohort, Feature_lbl, r = r_MSIS, p = p_MSIS)]
))
h1_cmp[, Cohort := factor(Cohort, levels = c("GSE298019\n(CD34+)","GSE220518\n(LR-BM)","GSE114922\n(CD34+)","GSE58831\n(CD34+)"))]
h1_cmp[, Feature_lbl := factor(Feature_lbl, levels = c("Mouse LSK TAK-243","Static UBA1 mRNA","Static UBE2G2 mRNA","Human Myeloid UBA1-KD\n(U937+THP-1 Stress Sig.)"))]

pB <- ggplot(h1_cmp, aes(Cohort, Feature_lbl, fill = r)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%+.2f%s", r, ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))),
            size = 3.1, fontface = "bold") +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, limits = c(-0.75, 0.75), name = "Spearman r\nvs MSIS") +
  labs(title = "B. H1 Calibration: Functional Proteostasis Stress vs Static UBA1 mRNA",
       subtitle = "Human myeloid UBA1-KD stress replicates in 4/4 MDS cohorts (r=0.32-0.70); static UBA1 mRNA inconsistent",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

# -----------------------------------------------------------------------------
# Panel C: SLI-MDS vs Blood 2026 PU.1 Subset D 4-Quadrant Map (GSE298019 LR-MDS, n=167)
# -----------------------------------------------------------------------------
lr_dt <- copy(p4d$lr_dt)
pal_q <- c("Neither" = "#94A3B8", "SubD Only (PU.1)" = "#2563EB",
           "SLI-MDS Only" = "#EA580C", "Both (SLI + SubD)" = "#DC2626")
lr_dt[, Quad := factor(Quad, levels = names(pal_q))]
q_lbl <- c(
  "Neither" = "Neither (n=126; Prog 8.7%)",
  "SubD Only (PU.1)" = "Blood 2026 SubD Only (n=16; Prog 12.5%)",
  "SLI-MDS Only" = "SLI-MDS Only (n=19; Prog 21.1%)",
  "Both (SLI + SubD)" = "Both SLI + SubD (n=6; High IPSS-M 33%)"
)

pC <- ggplot(lr_dt, aes(PU1_SubD_Top200, MSIS_IFN_IP, color = Quad)) +
  geom_point(size = 2.4, alpha = 0.88) +
  scale_color_manual(values = pal_q, labels = q_lbl, name = NULL) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "C. SLI-MDS vs Blood 2026 PU.1 Subset D (GSE298019 LR-CD34+, n=167)",
       subtitle = "Low overlap (Jaccard=0.146, p=0.11): 76% (19/25) of SLI-MDS missed by SubD with 2.5x IFN-IP",
       x = "Blood 2026 PU.1 Subset D Score (Top 200 DEGs)", y = "MSIS IFN-I/II + Immunoproteasome Score") +
  theme_mds_sweet(9) + theme(legend.position = "bottom")

# -----------------------------------------------------------------------------
# Panel D: Two-Axis Bifurcation Across 4 MDS Cohorts (n=642)
# -----------------------------------------------------------------------------
cor_d <- copy(p4d$cor_pu1_dt[Cohort %in% c("GSE298019_AllMDS_CD34","GSE220518_LR_BM","GSE114922_CD34","GSE58831_CD34") &
                             Axis %in% c("MSIS_Homing","MSIS_Inflammasome","MSIS_Composite","MSIS_IFN_IP","IPSI_rank")])
cor_d[, Cohort_lbl := factor(Cohort,
  levels = c("GSE298019_AllMDS_CD34","GSE220518_LR_BM","GSE114922_CD34","GSE58831_CD34"),
  labels = c("GSE298019\n(CD34+)","GSE220518\n(LR-BM)","GSE114922\n(CD34+)","GSE58831\n(CD34+)"))]
cor_d[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Homing","MSIS_Inflammasome","MSIS_Composite","MSIS_IFN_IP","IPSI_rank")),
  labels = rev(c("Skin Homing (PU.1-Coupled)","Inflammasome (PU.1-Coupled)","MSIS Composite","IFN-I/II + IP (Orthogonal)","IPSI Switch (Orthogonal)")))]

pD <- ggplot(cor_d, aes(Cohort_lbl, Axis_lbl, fill = r_SubD200)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f%s", r_SubD200, ifelse(p_SubD200 < 0.001, "***", ifelse(p_SubD200 < 0.01, "**", ifelse(p_SubD200 < 0.05, "*", ""))))),
            size = 3.1, fontface = "bold") +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, limits = c(-0.3, 1.0), name = "Spearman r\nvs PU.1 SubD") +
  labs(title = "D. Two-Axis Bifurcation vs Blood 2026 PU.1 Axis (4 Cohorts, n=642)",
       subtitle = "Homing/Inflammasome couple tightly to PU.1 (r=0.70-0.94); IPSI & IFN-IP are largely orthogonal",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

# -----------------------------------------------------------------------------
# Panel E: Causal Human MDS-L Perturbation GSEA (SPI1 CRISPR-KO & DB2115 8h/20h)
# -----------------------------------------------------------------------------
pert_d <- copy(p4d$pert_all[Pathway %in% c("Blood2026_SubsetD_Top200","MSIS_All_106","MSIS_Homing","MSIS_IFN_IP","MSIS_Inflammasome","MSIS_Proteo_STING")])
pert_d[, Pert_lbl := factor(Perturbation,
  levels = c("MDS-L_SPI1_KO","MDS-L_DB2115_8h","MDS-L_DB2115_20h"),
  labels = c("SPI1 CRISPR-KO\n(Genetic)", "DB2115 8h\n(PU.1i Early)", "DB2115 20h\n(PU.1i Late)"))]
pert_d[, Pw_lbl := factor(Pathway,
  levels = rev(c("Blood2026_SubsetD_Top200","MSIS_All_106","MSIS_Homing","MSIS_IFN_IP","MSIS_Inflammasome","MSIS_Proteo_STING")),
  labels = rev(c("Blood 2026 SubD","MSIS All (106g)","MSIS Homing","MSIS IFN-IP","MSIS Inflamm.","MSIS Proteo/STING")))]
pert_d[, sig_lbl := ifelse(Padj < 0.01, "**", ifelse(Padj < 0.05, "*", ifelse(Pval < 0.05, "†", "")))]

pE <- ggplot(pert_d, aes(Pert_lbl, Pw_lbl, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%+.2f%s", NES, sig_lbl)), size = 3.1, fontface = "bold") +
  scale_fill_gradient2(low = "#16A34A", mid = "white", high = "#DC2626", midpoint = 0, limits = c(-2.1, 2.1), name = "GSEA NES\n(Green=Suppr.)") +
  labs(title = "E. Causal Human MDS-L Perturbations (Blood 2026 MMC3)",
       subtitle = "SPI1-KO collapses SubD & Homing (p<0.05†) but spares IFN-IP; DB2115 20h suppresses BOTH (**padj<0.01)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

# -----------------------------------------------------------------------------
# Panel F: Head-to-Head Clinical Differentiation (PU.1 SubD vs PU.1-Orthogonal IFN-IP / IPSI)
# -----------------------------------------------------------------------------
# Recompute exact head-to-head statistics cleanly for table + plot
d58 <- copy(p4$sc58[is_mds == TRUE])
d58[, PU1_SubD := as.numeric(calc_singscore(local_mds$GSE58831$expr[, GEOID], p4d$subD_top200))]
d58[, `:=`(
  Age_n = suppressWarnings(as.numeric(Age)),
  Blasts_n = suppressWarnings(as.numeric(BM_blasts_pct)),
  logANC = log10(suppressWarnings(as.numeric(Absoulte_neutrophile_count)) + 0.1),
  TD_n = suppressWarnings(as.integer(Transfusion_dep)),
  OS_y = suppressWarnings(as.numeric(Survival_days)) / 365.25,
  OS_ev = suppressWarnings(as.integer(Status)),
  z_PU1 = as.numeric(scale(PU1_SubD)),
  z_IFN = as.numeric(scale(MSIS_IFN_IP)),
  z_IPSI = as.numeric(scale(IPSI_rank)),
  z_MSIS = as.numeric(scale(MSIS_Composite))
)]

fit_anc_ipsi <- summary(lm(logANC ~ Age_n + Blasts_n + z_PU1 + z_IPSI, data = d58))$coefficients
fit_anc_ifn  <- summary(lm(logANC ~ Age_n + Blasts_n + z_PU1 + z_IFN,  data = d58))$coefficients
fit_os_h2h   <- summary(coxph(Surv(OS_y, OS_ev) ~ z_PU1 + z_IFN, data = d58[!is.na(OS_y) & OS_y > 0]))$coefficients

# Pooled AZA head-to-head
add_pu1 <- function(dt, expr_m, id_c) { d <- copy(dt); d[, PU1_SubD := as.numeric(calc_singscore(expr_m[, get(id_c), drop=FALSE], p4d$subD_top200))]; d }
a274 <- add_pu1(p6$aza274, local_mds$GSE274999$expr, "geo_accession")
a76  <- add_pu1(p6$aza76,  local_mds$GSE76203$expr,  "geo_accession")
a272 <- add_pu1(p6$aza272, local_mds$GSE272173$expr, "geo_accession")
a77  <- add_pu1(p6$aza77,  local_mds$GSE77750$expr,  "geo_accession")
bp <- rbindlist(list(
  a274[char_treatment == "Diagnosis", .(cohort="GSE274999", resp=ifelse(char_group=="responder",1L,0L), MSIS_IFN_IP, PU1_SubD)],
  a76[`treatment stage:ch1` == "Pre-treatment", .(cohort="GSE76203", resp=ifelse(`phenotype:ch1`=="AZA Responder",1L,0L), MSIS_IFN_IP, PU1_SubD)],
  a272[Treatment == "PRE-AZA" & `Blast Response` %in% c("R","NR"), .(cohort="GSE272173", resp=ifelse(`Blast Response`=="R",1L,0L), MSIS_IFN_IP, PU1_SubD)],
  a77[response_group != "Healthy", .(cohort="GSE77750", resp=ifelse(response_group=="Responder",1L,0L), MSIS_IFN_IP, PU1_SubD)]
))
bp[, `:=`(z_IFN = as.numeric(scale(MSIS_IFN_IP)), z_PU1 = as.numeric(scale(PU1_SubD))), by = cohort]
r_aza_ifn <- calc_roc_auc(bp$resp, bp$z_IFN, n_boot = 1000)
r_aza_pu1 <- calc_roc_auc(bp$resp, bp$z_PU1, n_boot = 1000)

m0_td <- glm(TD_n ~ Age_n + Blasts_n, data = d58[!is.na(TD_n) & !is.na(Age_n) & !is.na(Blasts_n)], family = binomial)
m1_td <- glm(TD_n ~ Age_n + Blasts_n + z_MSIS, data = d58[!is.na(TD_n) & !is.na(Age_n) & !is.na(Blasts_n)], family = binomial)
lrt_td_p <- anova(m0_td, m1_td, test = "Chisq")$`Pr(>Chi)`[2]

orth_bench <- data.table(
  Endpoint = c("Neutropenia (MV logANC\nadj. Age+Blasts+PU.1)",
               "Neutropenia (MV logANC\nadj. Age+Blasts+PU.1)",
               "Overall Survival\n(Head-to-Head Cox)",
               "Overall Survival\n(Head-to-Head Cox)",
               "Pooled AZA Resistance\n(4 CD34+ Cohorts, n=83)",
               "Pooled AZA Resistance\n(4 CD34+ Cohorts, n=83)"),
  Marker = c("IPSI / MSIS_IFN_IP", "Blood 2026 PU.1 SubD",
             "IPSI / MSIS_IFN_IP", "Blood 2026 PU.1 SubD",
             "IPSI / MSIS_IFN_IP", "Blood 2026 PU.1 SubD"),
  Exact_Feature = c("IPSI_rank (also IFN-IP p=0.029)", "PU1_SubD_Top200",
                    "MSIS_IFN_IP (HR=1.53)", "PU1_SubD_Top200 (HR=1.02)",
                    "MSIS_IFN_IP (AUC_NR=0.645)", "PU1_SubD_Top200 (AUC_NR=0.555)"),
  Pval = c(fit_anc_ipsi["z_IPSI", "Pr(>|t|)"], fit_anc_ipsi["z_PU1", "Pr(>|t|)"],
           fit_os_h2h["z_IFN", "Pr(>|z|)"],    fit_os_h2h["z_PU1", "Pr(>|z|)"],
           r_aza_ifn$pval,                     r_aza_pu1$pval)
)
orth_bench[, negLog10P := -log10(Pval)]
orth_bench[, Endpoint := factor(Endpoint, levels = rev(unique(Endpoint)))]

pF <- ggplot(orth_bench, aes(Endpoint, negLog10P, fill = Marker)) +
  geom_col(position = position_dodge(0.72), width = 0.62, alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#111827") +
  geom_text(aes(label = sprintf("p=%.3f", Pval)),
            position = position_dodge(0.72), hjust = -0.1, size = 2.9, fontface = "bold") +
  coord_flip(ylim = c(0, 2.85)) +
  scale_fill_manual(values = c("IPSI / MSIS_IFN_IP" = "#DC2626", "Blood 2026 PU.1 SubD" = "#3B82F6"), name = NULL) +
  labs(title = "F. Clinical Differentiation of PU.1-Orthogonal Sweet Axes",
       subtitle = sprintf("PU.1-independent ANC, OS & AZA resistance | TD AUC 0.53->0.66 (LRT p=%.1e)", lrt_td_p),
       x = NULL, y = expression(-log[10](P-value))) +
  theme_mds_sweet(9) + theme(legend.position = "bottom")

figS1 <- (pA | pB | pC) / (pD | pE | pF) +
  plot_annotation(
    title = "Figure S1. GSE196052 VEXAS CD34+ Calibration & Head-to-Head Benchmark Against Blood 2026 PU.1 Subset D",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )

ggsave(file.path(dir_fig, "FigS1_GSE196052_and_Blood2026_PU1_Benchmark.pdf"), figS1, width = 19.5, height = 12, device = cairo_pdf)
ggsave(file.path(dir_fig, "FigS1_GSE196052_and_Blood2026_PU1_Benchmark.png"), figS1, width = 19.5, height = 12, dpi = 300)

# -----------------------------------------------------------------------------
# Build Master Table S10 (All Step 1 + Step 2 Audited Statistics)
# -----------------------------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "GSE196052_sc_Lineage");       writeData(wb, "GSE196052_sc_Lineage", p3d$sc_lin_stats)
addWorksheet(wb, "GSE196052_Donor_Comp");       writeData(wb, "GSE196052_Donor_Comp", p3d$sc_comp)
addWorksheet(wb, "GSE196052_UBA1KD_Bulk");      writeData(wb, "GSE196052_UBA1KD_Bulk", p3d$bulk_delta)
addWorksheet(wb, "H1_Human_UBA1KD_4MDS");       writeData(wb, "H1_Human_UBA1KD_4MDS", p3d$h1_human_mds)
addWorksheet(wb, "Blood2026_LR_Quadrants");     writeData(wb, "Blood2026_LR_Quadrants", p4d$quad_sum)
addWorksheet(wb, "Blood2026_4Cohort_Corr");     writeData(wb, "Blood2026_4Cohort_Corr", p4d$cor_pu1_dt)
addWorksheet(wb, "MDS_L_SPI1KO_DB2115_GSEA");   writeData(wb, "MDS_L_SPI1KO_DB2115_GSEA", p4d$pert_all)
addWorksheet(wb, "TD_Incremental_Models");      writeData(wb, "TD_Incremental_Models", p4d$td_inc_dt)
addWorksheet(wb, "Orthogonal_Clinical_Bench");  writeData(wb, "Orthogonal_Clinical_Bench", orth_bench)
saveWorkbook(wb, file.path(dir_tab, "TableS10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx"), overwrite = TRUE)

cat("=== SAVED FigS1_GSE196052_and_Blood2026_PU1_Benchmark (.pdf/.png) & TableS10 (.xlsx) ===\n")
