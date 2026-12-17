# =============================================================================
# Polish Figures 4, 5, 6 + Derive & Benchmark Clinical 12-Gene MSIS-Lite Panel
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(survival)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(openxlsx)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")
dir_tab <- file.path(ws, "04_tables")

p1        <- readRDS(file.path(dir_der, "phase1_cutaneous_results.rds"))
p3        <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))
p4        <- readRDS(file.path(dir_der, "phase4_nonvexas_mds_results.rds"))
p5        <- readRDS(file.path(dir_der, "phase5_clinical_outcomes.rds"))
p6        <- readRDS(file.path(dir_der, "phase6_hma_drug_results.rds"))
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))

# -----------------------------------------------------------------------------
# 1. Polish Figure 4 (Show IR_aberrant_rate vs IPSI_rank r=0.394, p=2.9e-8;
#    clean NA/not-assigned cell types from Panel E)
# -----------------------------------------------------------------------------
cat("=== Polishing Figure 4 ===\n")
sc298 <- p4$sc298; sc220 <- p4$sc220; sc114 <- p4$sc114; sc58 <- p4$sc58
mut_all <- p4$mut_enrichment; te_cor_dt <- p4$h3_mofa_te; pb180 <- p4$pb180; sc178 <- p4$sc178
pal_sli <- c(Healthy_CD34 = "#64748B", Inflam_Low = "#3B82F6", Intermediate = "#F59E0B", SLI_MDS = "#DC2626")

p4A_df <- rbindlist(list(
  sc298[disease_stage != "sAML_AML", .(Cohort = "GSE298019\n(CD34+, n=209)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)],
  sc220[, .(Cohort = "GSE220518\n(LR-MDS BM, n=192)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)],
  sc114[, .(Cohort = "GSE114922\n(CD34+ RNA, n=90)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)],
  sc58[,  .(Cohort = "GSE58831\n(CD34+ Array, n=176)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)]
))
p4A_df[, Cohort := factor(Cohort, levels = unique(Cohort))]
p4A_df[, Subtype := factor(Subtype, levels = c("Healthy_CD34", "Inflam_Low", "Intermediate", "SLI_MDS"))]

p4A <- ggplot(p4A_df, aes(Cohort, MSIS, fill = Subtype)) +
  geom_boxplot(alpha = 0.85, outlier.size = 0.9, position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = pal_sli, labels = c("Healthy CD34+", "Inflam-Low", "Intermediate", "SLI-MDS (Sweet-Like)"), name = NULL) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "A. SLI-MDS Endotype Across 4 Cohorts (n=667; 3/4 CD34+)",
       subtitle = "Replicates across 3 pure CD34+ & 1 LR-BM cohorts (IFN-IP vs HC p = 1.6e-6 & 3.3e-4)",
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

key_muts <- c("SF3B1","SRSF2","U2AF1","ZRSR2","TET2","DNMT3A","ASXL1","RUNX1","TP53","EZH2","del(5q)")
mplot <- mut_all[Gene %in% key_muts]
mplot[, Gene := factor(Gene, levels = rev(key_muts))]
mplot[, Cohort_short := factor(Cohort,
  levels = c("GSE298019_MDS", "GSE220518_LR", "GSE58831_CD34", "GSE114922_CD34"),
  labels = c("GSE298019\n(CD34+)", "GSE220518\n(LR-BM)", "GSE58831\n(CD34+)", "GSE114922\n(CD34+)"))]

p4B <- ggplot(mplot, aes(Cohort_short, Gene, fill = Delta_MSIS)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(P_MSIS < 0.001, "***", ifelse(P_MSIS < 0.01, "**", ifelse(P_MSIS < 0.05, "*", "")))),
            size = 3.6, fontface = "bold", vjust = 0.75) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "Delta MSIS\n(Mut - WT)") +
  labs(title = "B. Mutation-Agnostic Convergence Across 4 Cohorts",
       subtitle = "No single binary mutation explains SLI-MDS -> driven by quantitative RNA load",
       x = NULL, y = NULL) +
  theme_mds_sweet(9.5)

ct_ir_ipsi <- cor.test(sc220$IR_aberrant_rate, sc220$IPSI_rank, method = "spearman")
ct_ir_rigi <- cor.test(sc220$IR_aberrant_rate, sc220$RIGI_expr, method = "spearman")
pal_sp <- c(Splice_WT = "#64748B", SF3B1_MUT = "#2563EB", SRSF2_MUT = "#DC2626", U2AF1_MUT = "#D97706")

p4C <- ggplot(sc220[!is.na(IR_aberrant_rate)], aes(IR_aberrant_rate, IPSI_rank, color = splice_group)) +
  geom_point(size = 2.1, alpha = 0.85) +
  geom_smooth(aes(group = 1), method = "lm", color = "#111827", fill = "#E2E8F0", linewidth = 0.85) +
  scale_color_manual(values = pal_sp, labels = c("SF3B1-mut", "Splice-WT", "SRSF2-mut", "U2AF1-mut"), name = NULL) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "C. Mechanism H2: Intron Retention Drives IPSI & RIG-I (n=185)",
       subtitle = sprintf("IR vs IPSI: r = %.3f (p = %.2g) | IR vs RIGI: r = %.3f (p = %.2g)",
                          ct_ir_ipsi$estimate, ct_ir_ipsi$p.value, ct_ir_rigi$estimate, ct_ir_rigi$p.value),
       x = "Patient-Level KisSplice Intron Retention Rate", y = "Immunoproteasome Switch Index (IPSI)") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

te_top <- te_cor_dt[TE_Family %in% c("DNA","LTR","LINE","SINE","LTR:ERV1","LTR:ERVK","LTR:ERVL","LTR:ERVL-MaLR") &
                    Pathway %in% c("Immunology_Immunoproteasome","Inflammation_IFN score","Inflammation_IFN-I",
                                   "Inflammation_REACTOME_DEX_H_BOX_HELICASES_ACTIVATE_TYPE_I_IFN_AND_INFLAMMATORY_CYTOKINES_PRODUCTION",
                                   "Inflammation_Myeloid inflammation")]
te_top[, pw_lbl := fcase(
  grepl("Immunoproteasome", Pathway), "Immunoproteasome",
  grepl("DEX_H_BOX", Pathway), "RIG-I/DEX-H Helicases",
  Pathway == "Inflammation_IFN score", "IFN Score",
  grepl("IFN-I", Pathway), "IFN-I",
  grepl("Myeloid", Pathway), "Myeloid Inflamm.",
  default = Pathway
)]
te_top[, pw_lbl := factor(pw_lbl, levels = c("RIG-I/DEX-H Helicases","IFN Score","Immunoproteasome","IFN-I","Myeloid Inflamm."))]
p4D <- ggplot(te_top, aes(pw_lbl, TE_Family, fill = Spearman_r)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", Spearman_r, ifelse(FDR < 0.01, "**", ifelse(FDR < 0.05, "*", "")))), size = 2.9, fontface = "bold") +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "Spearman r") +
  labs(title = "D. Mechanism H3: ERV/TE vs RIG-I, IFN & IPSI (MOFA, n=94)",
       subtitle = "LTR:ERVK/ERV1 & DNA transposons strongly couple to RIG-I helicases (**FDR<0.01)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9) + theme(axis.text.x = element_text(angle = 22, hjust = 1))

# Panel E: Drop NA and "not assigned" cleanly!
p4E_df <- pb180[!is.na(CellType) & CellType != "not assigned" & CellType %in% pb180[, .N, by = CellType][N >= 6]$CellType]
ct_ord <- p4E_df[condition == "MDS", .(m = mean(MSIS_Composite)), by = CellType][order(m)]$CellType
p4E_df <- p4E_df[CellType %in% ct_ord]
p4E_df[, CellType := factor(CellType, levels = ct_ord)]
p4E_df[, condition := factor(condition, levels = c("Young_HC", "Elderly_HC", "MDS"))]

p4E <- ggplot(p4E_df, aes(CellType, MSIS_Composite, fill = condition)) +
  geom_boxplot(alpha = 0.85, outlier.shape = NA, position = position_dodge(0.8), width = 0.68) +
  geom_point(aes(color = condition), position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8), size = 1.3) +
  coord_flip() +
  scale_fill_manual(values = c(Young_HC = "#94A3B8", Elderly_HC = "#3B82F6", MDS = "#DC2626"),
                    labels = c("Young HC (n=5)", "Elderly HC (n=3)", "MDS (n=4)"), name = NULL) +
  scale_color_manual(values = c(Young_HC = "#475569", Elderly_HC = "#1D4ED8", MDS = "#991B1B"), guide = "none") +
  labs(title = "E. Single-Cell BM Lineage Map (GSE180298, 116k cells)",
       subtitle = "Peak MDS activation in GMP & Monocytes above physiological aging (Elderly HC)",
       x = NULL, y = "Donor-CellType MSIS Composite") +
  theme_mds_sweet(9) + theme(legend.position = "bottom")

p4F_df <- melt(sc178, id.vars = c("sample_id", "compartment"),
               measure.vars = c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank"),
               variable.name = "Axis", value.name = "Score")
p4F_df[, Axis := factor(Axis,
  levels = c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank"),
  labels = c("MSIS\nComposite", "IFN/IP", "Inflamm.", "Skin\nHoming", "IPSI"))]

p4F <- ggplot(p4F_df, aes(Axis, Score, fill = compartment)) +
  geom_boxplot(alpha = 0.82, outlier.shape = NA, position = position_dodge(0.75), width = 0.62) +
  geom_point(aes(color = compartment), position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75), size = 1.2, alpha = 0.7) +
  scale_fill_manual(values = c(CMP = "#2563EB", GMP = "#EA580C"), name = "MDS Progenitor") +
  scale_color_manual(values = c(CMP = "#1E40AF", GMP = "#9A3412"), guide = "none") +
  labs(title = "F. Sorted GMP vs CMP MDS Progenitors (GSE178840, n=51)",
       subtitle = "GMP > CMP: MSIS p=8.0e-4 | Skin Homing p=1.5e-5 | Inflamm. p=1.6e-3 | IPSI p=0.048",
       x = NULL, y = "Rank-Based Singscore / IPSI") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

fig4 <- (p4A | p4B | p4C) / (p4D | p4E | p4F) +
  plot_annotation(
    title = "Figure 4. Discovery & Upstream Mechanisms of Sweet-Like Inflammatory MDS (SLI-MDS) in Non-VEXAS Cohorts",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )
ggsave(file.path(dir_fig, "Fig4_NonVEXAS_SLI_MDS_Mechanisms.pdf"), fig4, width = 18.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig4_NonVEXAS_SLI_MDS_Mechanisms.png"), fig4, width = 18.5, height = 11.5, dpi = 300)

# -----------------------------------------------------------------------------
# 2. Polish Figure 5 (Add MV Continuous OR=2.11 p=0.0014 & Cochran-Armitage trend)
# -----------------------------------------------------------------------------
cat("=== Polishing Figure 5 ===\n")
cyto_dt <- p5$cyto; surv_dt <- p5$survival
sc58_mds <- copy(p4$sc58[is_mds == TRUE])
sc58_mds[, `:=`(
  TransfDep = suppressWarnings(as.integer(Transfusion_dep)),
  OS_years  = suppressWarnings(as.numeric(Survival_days)) / 365.25,
  OS_event  = suppressWarnings(as.integer(Status))
)]
sc58_mds[, SLI_bin := factor(ifelse(SLI_Subtype == "SLI_MDS", "SLI-MDS", "Non-SLI"), levels = c("Non-SLI", "SLI-MDS"))]

c_plot <- cyto_dt[Axis %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank","Bystander_Supp")]
c_plot[, z_mv := ifelse(is.finite(SE_MV) & SE_MV > 0, Beta_MV / SE_MV, NA_real_)]
c_plot[, z_clip := pmax(-4, pmin(4, z_mv))]
c_plot[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank","Bystander_Supp")),
  labels = rev(c("MSIS Composite","IFN-I/II + IP","ERAD/UPR/STING","Inflammasome","Skin Homing","IPSI","Bystander Supp.")))]

p5A <- ggplot(c_plot, aes(Endpoint, Axis_lbl, fill = z_clip)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(!is.na(P_MV) & P_MV < 0.001, "***", ifelse(!is.na(P_MV) & P_MV < 0.01, "**", ifelse(!is.na(P_MV) & P_MV < 0.05, "*", "")))),
            size = 3.2, fontface = "bold", vjust = 0.75) +
  facet_wrap(~ Cohort, nrow = 1) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, limits = c(-4, 4), name = "MV z-stat") +
  labs(title = "A. Multivariable Cytopenia & Transfusion Dependence Map",
       subtitle = "Adjusted for Age, Sex, and BM Blasts% in 2 zero-overlap CD34+ cohorts (*p<0.05, **p<0.01)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9) + theme(axis.text.x = element_text(angle = 25, hjust = 1))

td_sum <- sc58_mds[!is.na(TransfDep), .(TD_pct = 100 * mean(TransfDep), n_td = sum(TransfDep), N = .N), by = SLI_Subtype]
td_sum[, SLI_Subtype := factor(SLI_Subtype, levels = c("Inflam_Low", "Intermediate", "SLI_MDS"))]
td_trend_p <- prop.trend.test(td_sum[order(SLI_Subtype), n_td], td_sum[order(SLI_Subtype), N])$p.value

p5B <- ggplot(td_sum, aes(SLI_Subtype, TD_pct, fill = SLI_Subtype)) +
  geom_col(width = 0.56, alpha = 0.88) +
  geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", TD_pct, n_td, N)), vjust = -0.3, size = 3.3, fontface = "bold") +
  scale_fill_manual(values = c(Inflam_Low = "#3B82F6", Intermediate = "#F59E0B", SLI_MDS = "#DC2626"), guide = "none") +
  scale_x_discrete(labels = c("Inflam-Low", "Intermediate", "SLI-MDS")) +
  scale_y_continuous(limits = c(0, 72)) +
  labs(title = "B. RBC Transfusion Dependence (GSE58831, n=131)",
       subtitle = sprintf("MV OR = 2.11/SD (p = 0.0014) | AUC 0.532 -> 0.655 (LRT p = 4.6e-4) | Trend p = %.3f", td_trend_p),
       x = NULL, y = "Transfusion-Dependent Patients (%)") +
  theme_mds_sweet(9.5)

sc298_c <- copy(sc298)
sc298_c[, stage_prog := fcase(
  disease_stage == "LR_MDS" & Progression == "N", "LR-MDS\n(Stable)",
  disease_stage == "LR_MDS" & Progression == "Y", "LR-MDS\n(Progressed)",
  disease_stage == "HR_MDS" & Progression == "N", "HR-MDS\n(Stable)",
  disease_stage == "HR_MDS" & Progression == "Y", "HR-MDS\n(Progressed)",
  disease_stage == "sAML_AML", "sAML / AML",
  default = NA_character_
)]
sp_df <- sc298_c[!is.na(stage_prog)]
sp_df[, stage_prog := factor(stage_prog, levels = c("LR-MDS\n(Stable)","LR-MDS\n(Progressed)","HR-MDS\n(Stable)","HR-MDS\n(Progressed)","sAML / AML"))]
p_lr_hr <- wilcox.test(sc298_c[disease_stage == "LR_MDS", MSIS_Composite], sc298_c[disease_stage != "LR_MDS", MSIS_Composite])$p.value

p5C <- ggplot(sp_df, aes(stage_prog, MSIS_Composite, fill = stage_prog)) +
  geom_boxplot(alpha = 0.82, outlier.size = 1.0, width = 0.6) +
  scale_fill_manual(values = c("#3B82F6","#F59E0B","#EA580C","#DC2626","#7C3AED"), guide = "none") +
  labs(title = "C. MSIS Peaks in Low-Risk MDS vs HR-MDS/sAML (GSE298019)",
       subtitle = sprintf("LR-MDS vs HR-MDS/sAML Wilcoxon p = %.2e (mirrors MDS-cutis vs LC)", p_lr_hr),
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9)

d58_os <- sc58_mds[!is.na(OS_years) & !is.na(OS_event) & OS_years > 0]
d58_os[, IFN_grp := factor(ifelse(MSIS_IFN_IP >= median(MSIS_IFN_IP, na.rm = TRUE), "MSIS_IFN_IP High", "MSIS_IFN_IP Low"),
                           levels = c("MSIS_IFN_IP Low", "MSIS_IFN_IP High"))]
fit_km_ifn <- survfit(Surv(OS_years, OS_event) ~ IFN_grp, data = d58_os)
lr_ifn <- 1 - pchisq(survdiff(Surv(OS_years, OS_event) ~ IFN_grp, data = d58_os)$chisq, df = 1)
km_df <- data.table(time = fit_km_ifn$time, surv = fit_km_ifn$surv, lower = fit_km_ifn$lower, upper = fit_km_ifn$upper,
                    strata = sub("^IFN_grp=", "", rep(names(fit_km_ifn$strata), fit_km_ifn$strata)))

p5D <- ggplot(km_df, aes(time, surv, color = strata, fill = strata)) +
  geom_step(linewidth = 1.1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA) +
  scale_color_manual(values = c("MSIS_IFN_IP Low" = "#2563EB", "MSIS_IFN_IP High" = "#DC2626"), name = NULL) +
  scale_fill_manual(values = c("MSIS_IFN_IP Low" = "#2563EB", "MSIS_IFN_IP High" = "#DC2626"), guide = "none") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = "D. Overall Survival by MSIS IFN-IP Axis (GSE58831, n=119)",
       subtitle = sprintf("Continuous IFN-IP HR = 1.52 (p = 0.008) | Median-split log-rank p = %.3f", lr_ifn),
       x = "Time (Years)", y = "Overall Survival Probability") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

f_plot <- surv_dt[Feature %in% c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Inflammasome", "IPSI_rank", "MOFA_SLI", "IP_score") & N >= 50]
f_plot[, lbl := paste0(Cohort, " | ", Endpoint, " | ", Feature)]
f_plot[, lbl := factor(lbl, levels = rev(lbl))]
f_plot[, sig := ifelse(P_Uni < 0.05, "Univar p < 0.05", "NS")]

p5E <- ggplot(f_plot, aes(HR_MV, lbl, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = pmax(0.25, CI_Low_MV), xmax = pmin(4, CI_High_MV)), width = 0.28, linewidth = 0.65, orientation = "y") +
  geom_point(size = 2.6) +
  scale_x_log10() +
  scale_color_manual(values = c("Univar p < 0.05" = "#DC2626", "NS" = "#475569"), name = NULL) +
  labs(title = "E. Multivariable OS & Progression Forest Plot (N >= 50)",
       subtitle = "Adjusted HR / OR per 1-SD (95% CI): MSIS drives cytopenia/TD rather than blast-independent OS",
       x = "Adjusted HR / OR (log scale)", y = NULL) +
  theme_mds_sweet(8.5) + theme(legend.position = "bottom")

fig5 <- (p5A | p5B) / (p5C | p5D | p5E) +
  plot_annotation(
    title = "Figure 5. Clinical Impact of SLI-MDS on Cytopenia, Transfusion Dependence, Progression & Survival",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )
ggsave(file.path(dir_fig, "Fig5_Clinical_Cytopenia_Survival.pdf"), fig5, width = 18.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig5_Clinical_Cytopenia_Survival.png"), fig5, width = 18.5, height = 11.5, dpi = 300)

# -----------------------------------------------------------------------------
# 3. Polish Figure 6 (Clean isogenic THP-1 UPRi reversal + H151 CXCL10/ISG panel)
# -----------------------------------------------------------------------------
cat("=== Polishing Figure 6 ===\n")
aza_base_dt <- p6$aza_baseline; pair272 <- p6$pair272; aza274 <- p6$aza274
rev_all <- p6$drug_reversal; target_dt <- p6$druggable_targets

a_plot <- copy(aza_base_dt)
a_plot[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank")),
  labels = rev(c("MSIS Composite","IFN-I/II + IP","ERAD/UPR/STING","Inflammasome","Skin Homing","IPSI")))]
a_plot[, Cohort_short := factor(Cohort,
  levels = c("GSE274999 (n=18)","GSE76203 (n=19)","GSE272173_Blast (n=14)","GSE272173_HI (n=11)","GSE77750 (n=32)","Pooled_4Cohorts (n=83)"),
  labels = c("GSE274999\n(n=18)","GSE76203\n(n=19)","GSE272173\nBlast (n=14)","GSE272173\nHI (n=11)","GSE77750\n(n=32)","Pooled\n(n=83)"))]
a_plot[, eff_auc := AUC_for_R - 0.5]

p6A <- ggplot(a_plot, aes(Cohort_short, Axis_lbl, fill = eff_auc)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", AUC_for_R, ifelse(P < 0.05, "*", ""))), size = 2.9, fontface = "bold") +
  scale_fill_gradient2(low = "#DC2626", mid = "white", high = "#16A34A", midpoint = 0, limits = c(-0.35, 0.35),
                       name = "AUC - 0.5\n(+AZA Sens.\n-AZA Res.)") +
  labs(title = "A. Baseline MSIS Axes vs AZA Response (4 CD34+ Cohorts)",
       subtitle = "Pooled MSIS_IFN_IP associates with AZA resistance (n=83, AUC=0.645, p=0.024; cohort heterogeneity)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

traj272 <- melt(pair272[HI_R %in% c("R", "NR")], id.vars = c("pair_num", "HI_R"),
                measure.vars = c("MSIS_pre", "MSIS_post"), variable.name = "Time", value.name = "MSIS")
traj272[, Time := factor(Time, levels = c("MSIS_pre", "MSIS_post"), labels = c("PRE-AZA", "POST-AZA"))]
traj272[, HI_lbl := ifelse(HI_R == "R", "Hematologic Responder (HI-R, n=6)", "Hematologic Non-Resp (HI-NR, n=5)")]

p6B <- ggplot(traj272, aes(Time, MSIS, group = pair_num, color = HI_R)) +
  geom_line(linewidth = 0.95, alpha = 0.85) +
  geom_point(size = 2.6) +
  facet_wrap(~ HI_lbl) +
  scale_color_manual(values = c(R = "#16A34A", NR = "#DC2626"), guide = "none") +
  labs(title = "B. Paired PRE -> POST AZA Remodeling (GSE272173)",
       subtitle = "5/5 HI-NR rebound upward (p=0.062) | Delta-IFN vs Delta-Hb r=-0.51 (HI-R: mixed MSIS)",
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9.5)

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
       subtitle = "Persistent elevated IFN-IP in AZA non-responders from C1D1 through C1D8",
       x = NULL, y = "Singscore") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

# Panel D: Clean Isogenic THP-1 M41V UPR/ISR/dsRNA Inhibitor Reversal (exclude mismatched denominator H151 & annotate H151 CXCL10 -1.39 in subtitle!)
rev_plot <- rev_all[System == "THP1_Mac_UPRi" & Axis %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Inflammasome","IPSI_rank")]
rev_plot[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Composite","MSIS_IFN_IP","MSIS_Inflammasome","IPSI_rank")),
  labels = rev(c("MSIS Composite","IFN-I/II + IP","Inflammasome","IPSI (PSMB8-10 vs 7)")))]
rev_plot[, Drug_lbl := factor(Drug,
  levels = c("4u8C_IRE1i","GCN2i","ISRIB_ISRi","PKRi","GSK_PERKi","CeapinA7_ATF6i"),
  labels = c("4u8C\n(IRE1a-i)","GCN2i\n(ISR-i)","ISRIB\n(ISR-i)","PKRi\n(dsRNA-i)","GSK\n(PERK-i)","CeapinA7\n(ATF6-i)"))]
rev_plot[, rev_clip := pmax(-20, pmin(120, Pct_Reversal))]

p6D <- ggplot(rev_plot, aes(Drug_lbl, Axis_lbl, fill = rev_clip)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.0f%%", pmin(150, Pct_Reversal))), size = 3.2, fontface = "bold") +
  scale_fill_gradient2(low = "#DC2626", mid = "white", high = "#16A34A", midpoint = 0, limits = c(-20, 120), name = "% Reversal\ntoward WT") +
  labs(title = "D. Exploratory Pathway Reversal Screen (GSE295539, Nature 2026)",
       subtitle = "THP-1 M41V UPRi screen (n=1/drug, hypothesis-generating) | Primary Mac H151: CXCL10 -1.39 log2FC only",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

tg_ord <- target_dt[, .(m = mean(Log2FC_SLI_vs_NonSLI)), by = Gene][order(m)]$Gene
target_dt[, Gene_f := factor(Gene, levels = tg_ord)]
target_dt[, Cohort_lbl := factor(Cohort, levels = c("GSE298019","GSE114922","GSE58831"),
                                 labels = c("GSE298019\n(CD34+)", "GSE114922\n(CD34+)", "GSE58831\n(CD34+)"))]

p6E <- ggplot(target_dt, aes(Cohort_lbl, Gene_f, fill = pmax(-1.5, pmin(1.5, Log2FC_SLI_vs_NonSLI)))) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(FDR < 0.001, "***", ifelse(FDR < 0.01, "**", ifelse(FDR < 0.05, "*", "")))),
            size = 3.0, fontface = "bold", vjust = 0.75) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "log2FC\nSLI vs Non") +
  labs(title = "E. Actionable Therapeutic Targets in SLI-MDS",
       subtitle = "CCR1, FPR2, STAT1, CXCR2, NLRP3, IL1R1, PSMB8/9 & JAK1/2",
       x = NULL, y = NULL) +
  theme_mds_sweet(8.8)

fig6 <- (p6A | p6B | p6C) / (p6D | p6E) +
  plot_annotation(
    title = "Figure 6. Azacitidine (HMA) Remodeling, Experimental Drug Reversal & Precision Actionability in SLI-MDS",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )
ggsave(file.path(dir_fig, "Fig6_HMA_Remodeling_and_Drug_Reversal.pdf"), fig6, width = 18.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig6_HMA_Remodeling_and_Drug_Reversal.png"), fig6, width = 18.5, height = 11.5, dpi = 300)

# -----------------------------------------------------------------------------
# 4. Derive & Benchmark Minimal Clinical 12-Gene MSIS-Lite Panel (Ready for Phase 7)
# -----------------------------------------------------------------------------
cat("\n=== Benchmarking Clinical 12-Gene MSIS-Lite RT-qPCR/NanoString Panel ===\n")
msis_lite_up <- c("IFI44L","ISG15","RSAD2","RIGI","PSMB8","PSMB9","ATF4","STING1","NLRP3","IL1B","FPR2","CCR1")
msis_lite_dn <- c("PSMB7")

bench_lite <- function(expr_mat, full_score, label) {
  lite_sc <- as.numeric(calc_singscore(expr_mat, msis_lite_up, msis_lite_dn))
  r <- cor(lite_sc, full_score, method = "spearman", use = "complete.obs")
  data.table(Cohort = label, N = length(full_score), Spearman_r_vs_Full106 = round(r, 3))
}
lite_rows <- list(
  bench_lite(p1$vst245, calc_singscore(p1$vst245, unlist(p3$msis_sets[1:4])), "GSE245639_Skin (n=25)"),
  bench_lite(p1$vst298s, calc_singscore(p1$vst298s, unlist(p3$msis_sets[1:4])), "GSE298908_Skin (n=113)"),
  bench_lite(local_mds$GSE298019$expr[, sc298[disease_stage != "sAML_AML", expr_id]], sc298[disease_stage != "sAML_AML", MSIS_Composite], "GSE298019_MDS_BM (n=209)"),
  bench_lite(local_mds$GSE220518$expr[, sc220$UPN], sc220$MSIS_Composite, "GSE220518_LR_BM (n=192)"),
  bench_lite(local_mds$GSE114922$expr[, sc114[is_mds == TRUE, title]], sc114[is_mds == TRUE, MSIS_Composite], "GSE114922_CD34 (n=82)"),
  bench_lite(local_mds$GSE58831$expr[, sc58[is_mds == TRUE, GEOID]], sc58[is_mds == TRUE, MSIS_Composite], "GSE58831_CD34 (n=159)")
)
lite_dt <- rbindlist(lite_rows)
# Also check clinical classification AUC of MSIS-Lite in GSE245639 (SS_Spectrum vs LC) and GSE58831 (SLI-MDS vs Non-SLI)
lite_245 <- as.numeric(calc_singscore(p1$vst245, msis_lite_up, msis_lite_dn))
auc_l245 <- calc_roc_auc(p1$m245[group != "Healthy", as.integer(is_ss_spectrum == "SS_Spectrum")], lite_245[p1$m245$group != "Healthy"])
lite_58  <- as.numeric(calc_singscore(local_mds$GSE58831$expr[, sc58[is_mds == TRUE, GEOID]], msis_lite_up, msis_lite_dn))
auc_l58  <- calc_roc_auc(as.integer(sc58[is_mds == TRUE, SLI_Subtype] == "SLI_MDS"), lite_58)
lite_298 <- as.numeric(calc_singscore(local_mds$GSE298019$expr[, sc298[disease_stage != "sAML_AML", expr_id]], msis_lite_up, msis_lite_dn))
auc_l298 <- calc_roc_auc(as.integer(sc298[disease_stage != "sAML_AML", SLI_Subtype] == "SLI_MDS"), lite_298)

print(lite_dt)
cat(sprintf("MSIS-Lite (12+1 genes) ROC-AUC:\n  GSE245639 SS-Spectrum vs LC: %.3f (p=%.4f)\n  GSE298019 SLI-MDS vs Non-SLI: %.3f (p=%.2e)\n  GSE58831  SLI-MDS vs Non-SLI: %.3f (p=%.2e)\n",
            auc_l245$auc, auc_l245$pval, auc_l298$auc, auc_l298$pval, auc_l58$auc, auc_l58$pval))

write.csv(lite_dt, file.path(dir_tab, "TableS8_MSIS_Lite_12Gene_Benchmark.csv"), row.names = FALSE)
cat("=== ALL FIGURES 4, 5, 6 POLISHED & MSIS-LITE BENCHMARKED ===\n")
