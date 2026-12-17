# =============================================================================
# Phase 4D: Head-to-Head Benchmark of SLI-MDS vs Blood 2026 (Vallelonga et al.)
# PU.1 Immune-Dysregulated Subset D + Causal SPI1-KO / DB2115 Perturbation Test
# + Incremental Value for RBC Transfusion Dependence
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
  library(fgsea)
})

ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_tab <- file.path(ws, "04_tables")
source(file.path(ws, "01_scripts/00_utils_harmonize_and_score.R"))

mapper    <- readRDS(file.path(dir_der, "hgnc_mapper.rds"))
p3        <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))
p4        <- readRDS(file.path(dir_der, "phase4_nonvexas_mds_results.rds"))
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))
msis_sets <- p3$msis_sets

# -----------------------------------------------------------------------------
# 1. Load Blood 2026 (Vallelonga et al.) Exact Signatures & Perturbation DEGs
# -----------------------------------------------------------------------------
cat("=== 1. LOADING BLOOD 2026 (VALLELONGA ET AL.) TABLES ===\n")
mmc3_path <- "C:/omics_data_repos/GSE298019/测序数据/BLOOD_BLD-2025-030760-mmc3.xlsx"
lr_deg    <- as.data.table(read.xlsx(mmc3_path, sheet = "Unsupervised LR analysis"))
spi1_ko   <- as.data.table(read.xlsx(mmc3_path, sheet = "MDS-L SPI1KO"))
db2115    <- as.data.table(read.xlsx(mmc3_path, sheet = "MDS-L DB2115 vs DMSO"))

lr_deg[, Gene_H := harmonize_symbols(Gene, mapper)]
spi1_ko[, Gene_H := harmonize_symbols(Gene, mapper)]
db2115[, Gene_H := harmonize_symbols(Gene, mapper)]

# Define exact Blood 2026 signatures:
# (a) Gene.Cluster == 1 (all 2,028 immune/PU.1/IRF genes upregulated in Subset D)
c1_genes <- unique(lr_deg[Gene.Cluster == 1 & !is.na(Gene_H), Gene_H])
# (b) Strict Subset D marker panel (upregulated in D vs A, D vs B, AND D vs C; top 200 by min logFC)
lr_deg[, min_D_lfc := pmin(D_vs_A.logFC, D_vs_B.logFC, D_vs_C.logFC)]
lr_deg[, max_D_fdr := pmax(D_vs_A.FDR, D_vs_B.FDR, D_vs_C.FDR)]
subD_strict <- lr_deg[Gene.Cluster == 1 & min_D_lfc > 0.5 & max_D_fdr < 0.05][order(-min_D_lfc)]
subD_top200 <- unique(subD_strict$Gene_H)[1:min(200, uniqueN(subD_strict$Gene_H))]
# (c) Subset D downregulated genes (for directional singscore if needed)
lr_deg[, max_D_lfc := pmax(D_vs_A.logFC, D_vs_B.logFC, D_vs_C.logFC)]
subD_dn200 <- unique(lr_deg[max_D_lfc < -0.5 & max_D_fdr < 0.05][order(max_D_lfc), Gene_H])[1:200]

cat(sprintf("Blood 2026 Cluster 1 genes: %d | Strict Subset D Up (min LFC>0.5 vs A/B/C): %d (Top200 used)\n",
            length(c1_genes), nrow(subD_strict)))
msis_all_genes <- unique(unlist(msis_sets[1:4]))
cat(sprintf("Gene overlap MSIS (n=%d) vs Blood2026 Cluster 1 (n=%d): %d genes (Jaccard=%.3f)\n",
            length(msis_all_genes), length(c1_genes),
            length(intersect(msis_all_genes, c1_genes)),
            length(intersect(msis_all_genes, c1_genes)) / length(union(msis_all_genes, c1_genes))))
cat("  Overlap per MSIS axis vs Blood2026 Cluster 1 / Strict Subset D Top200:\n")
for (ax in names(msis_sets)[1:4]) {
  g <- msis_sets[[ax]]
  ov1 <- intersect(g, c1_genes)
  ov2 <- intersect(g, subD_top200)
  cat(sprintf("    %-20s (%2d genes): Cluster1=%2d (%.0f%%) | SubD_Top200=%2d (%s)\n",
              ax, length(g), length(ov1), 100*length(ov1)/length(g), length(ov2), paste(ov2, collapse=",")))
}

# -----------------------------------------------------------------------------
# 2. Reconstruct Vallelonga Subsets A-D in GSE298019 LR-MDS CD34+ (n=167)
# -----------------------------------------------------------------------------
cat("\n=== 2. RECONSTRUCT BLOOD 2026 LR-MDS SUBSETS A-D IN GSE298019 CD34+ ===\n")
sc298 <- copy(p4$sc298)
e298  <- local_mds$GSE298019$expr

# Score PU1_SubsetD (both Top200 and full Cluster 1) across ALL 357 patients in GSE298019
sc298[, PU1_SubD_Top200 := as.numeric(calc_singscore(e298[, expr_id], subD_top200))]
sc298[, PU1_Cluster1    := as.numeric(calc_singscore(e298[, expr_id], c1_genes))]
# Also score Cluster 2, 3, 4 for exact LR subset reconstruction
c2_genes <- unique(lr_deg[Gene.Cluster == 2 & !is.na(Gene_H), Gene_H])
c3_genes <- unique(lr_deg[Gene.Cluster == 3 & !is.na(Gene_H), Gene_H])
c4_genes <- unique(lr_deg[Gene.Cluster == 4 & !is.na(Gene_H), Gene_H])
sc298[, `:=`(
  C1_sc = PU1_Cluster1,
  C2_sc = as.numeric(calc_singscore(e298[, expr_id], c2_genes)),
  C3_sc = as.numeric(calc_singscore(e298[, expr_id], c3_genes)),
  C4_sc = as.numeric(calc_singscore(e298[, expr_id], c4_genes))
)]

# Reconstruct 4 LR subsets using Ward.D2 clustering on z-scored 7,476 DEGs in LR-MDS (matches Vallelonga Fig 1A)
lr_dt  <- copy(sc298[disease_stage == "LR_MDS"])
deg_use <- intersect(unique(lr_deg[Gene.Cluster %in% 1:4, Gene_H]), rownames(e298))
cat(sprintf("LR-MDS patients: %d | Vallelonga DEGs matched: %d / 7476\n", nrow(lr_dt), length(deg_use)))

z_lr <- t(scale(t(e298[deg_use, lr_dt$expr_id])))
z_lr <- z_lr[complete.cases(z_lr), ]
hc_lr <- hclust(dist(t(z_lr)), method = "ward.D2")
cl4   <- cutree(hc_lr, k = 4)
lr_dt[, raw_cl := cl4[expr_id]]

# Identify which reconstructed cluster is Subset D (highest C1_sc + highest SRSF2/Progression/IPSS-M)
cl_prof <- lr_dt[, .(
  N = .N,
  C1_mean = round(mean(C1_sc), 4),
  SubD200_mean = round(mean(PU1_SubD_Top200), 4),
  MSIS_mean = round(mean(MSIS_Composite), 4),
  IFN_IP_mean = round(mean(MSIS_IFN_IP), 4),
  Pct_SLI = round(100 * mean(SLI_Subtype == "SLI_MDS"), 1),
  Pct_SRSF2 = round(100 * mean(SRSF2 == 1, na.rm = TRUE), 1),
  Pct_RUNX1 = round(100 * mean(RUNX1..AML1. == 1, na.rm = TRUE), 1),
  Pct_SF3B1 = round(100 * mean(SF3B1 == 1, na.rm = TRUE), 1),
  Pct_Prog  = round(100 * mean(Progression == "Y", na.rm = TRUE), 1),
  Pct_HighIPSSM = round(100 * mean(IPSSM_risk_categ %in% c("MH","H","VH"), na.rm = TRUE), 1)
), by = raw_cl][order(-SubD200_mean)]
print(cl_prof)

subD_cl <- cl_prof$raw_cl[1]
lr_dt[, is_SubD := ifelse(raw_cl == subD_cl, "Blood2026_SubsetD", "Other_LR")]
lr_dt[, is_SLI  := ifelse(SLI_Subtype == "SLI_MDS", "SLI_MDS", "Non_SLI")]

# Cross-tabulation & Agreement metrics (SLI-MDS vs Subset D)
tab_ov <- table(SLI = lr_dt$is_SLI, SubsetD = lr_dt$is_SubD)
print(tab_ov)
ft_ov <- fisher.test(tab_ov)
tp <- tab_ov["SLI_MDS", "Blood2026_SubsetD"]
fp <- tab_ov["SLI_MDS", "Other_LR"]
fn <- tab_ov["Non_SLI", "Blood2026_SubsetD"]
jacc_pat <- tp / (tp + fp + fn)
cat(sprintf("Patient-level Overlap (LR-MDS n=%d): Both=%d, SLI-only=%d, SubD-only=%d | Jaccard=%.3f | Fisher OR=%.2f (p=%.4g)\n",
            nrow(lr_dt), tp, fp, fn, jacc_pat, ft_ov$estimate, ft_ov$p.value))

# Continuous correlations in LR-MDS & All MDS
cat("\n--- Continuous Spearman Correlations: MSIS Axes vs Blood 2026 PU1_SubD_Top200 ---\n")
cor_rows <- list()
eval_pu1_cor <- function(dt, expr_mat, id_col, cname) {
  ids <- dt[[id_col]]
  pu1_sc <- as.numeric(calc_singscore(expr_mat[, ids, drop = FALSE], subD_top200))
  c1_sc  <- as.numeric(calc_singscore(expr_mat[, ids, drop = FALSE], c1_genes))
  dt[, `:=`(PU1_SubD_Top200 = pu1_sc, PU1_Cluster1 = c1_sc)]
  for (ax in c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank")) {
    ct1 <- cor.test(dt[[ax]], pu1_sc, method = "spearman")
    ct2 <- cor.test(dt[[ax]], c1_sc,  method = "spearman")
    cor_rows[[length(cor_rows) + 1]] <<- data.table(
      Cohort = cname, N = nrow(dt), Axis = ax,
      r_SubD200 = round(ct1$estimate, 3), p_SubD200 = signif(ct1$p.value, 3),
      r_Cluster1 = round(ct2$estimate, 3), p_Cluster1 = signif(ct2$p.value, 3)
    )
  }
  dt
}
sc298_mds <- eval_pu1_cor(copy(sc298[disease_stage != "sAML_AML"]), e298, "expr_id", "GSE298019_AllMDS_CD34")
sc298_lr  <- eval_pu1_cor(copy(lr_dt), e298, "expr_id", "GSE298019_LR_CD34")
sc220_p   <- eval_pu1_cor(copy(p4$sc220), local_mds$GSE220518$expr, "UPN", "GSE220518_LR_BM")
sc114_p   <- eval_pu1_cor(copy(p4$sc114[is_mds == TRUE]), local_mds$GSE114922$expr, "title", "GSE114922_CD34")
sc58_p    <- eval_pu1_cor(copy(p4$sc58[is_mds == TRUE]),  local_mds$GSE58831$expr,  "GEOID", "GSE58831_CD34")

cor_pu1_dt <- rbindlist(cor_rows)
print(cor_pu1_dt[Axis %in% c("MSIS_Composite","MSIS_IFN_IP","MSIS_Inflammasome","MSIS_Homing","IPSI_rank")])

# -----------------------------------------------------------------------------
# 3. Disease Trajectory Divergence: LR-MDS -> HR-MDS -> sAML (GSE298019 n=357)
# -----------------------------------------------------------------------------
cat("\n=== 3. DISEASE SPECTRUM DIVERGENCE: LR-MDS -> HR-MDS -> sAML (GSE298019 n=357) ===\n")
stage_sum <- sc298[, .(
  N = .N,
  MSIS_Comp = round(mean(MSIS_Composite), 4),
  IFN_IP    = round(mean(MSIS_IFN_IP), 4),
  Inflamm   = round(mean(MSIS_Inflammasome), 4),
  Homing    = round(mean(MSIS_Homing), 4),
  PU1_SubD  = round(mean(PU1_SubD_Top200), 4),
  PU1_C1    = round(mean(PU1_Cluster1), 4)
), by = disease_stage]
print(stage_sum)
p_msis_stage <- wilcox.test(sc298[disease_stage == "LR_MDS", MSIS_Composite],
                            sc298[disease_stage == "sAML_AML", MSIS_Composite])$p.value
p_pu1_stage  <- wilcox.test(sc298[disease_stage == "LR_MDS", PU1_SubD_Top200],
                            sc298[disease_stage == "sAML_AML", PU1_SubD_Top200])$p.value
cat(sprintf("LR-MDS vs sAML: MSIS_Composite p=%.3g (LR %+.4f vs sAML) | PU1_SubD p=%.3g (LR %+.4f vs sAML)\n",
            p_msis_stage,
            mean(sc298[disease_stage == "LR_MDS", MSIS_Composite]) - mean(sc298[disease_stage == "sAML_AML", MSIS_Composite]),
            p_pu1_stage,
            mean(sc298[disease_stage == "LR_MDS", PU1_SubD_Top200]) - mean(sc298[disease_stage == "sAML_AML", PU1_SubD_Top200])))

# Compare 4 quadrants in LR-MDS: Neither vs SubD-only vs SLI-only vs Both
lr_dt[, Quad := fcase(
  is_SLI == "SLI_MDS" & is_SubD == "Blood2026_SubsetD", "Both (SLI + SubD)",
  is_SLI == "SLI_MDS" & is_SubD != "Blood2026_SubsetD", "SLI-MDS Only",
  is_SLI != "SLI_MDS" & is_SubD == "Blood2026_SubsetD", "SubD Only (PU.1)",
  default = "Neither"
)]
quad_sum <- lr_dt[, .(
  N = .N,
  Age = round(median(suppressWarnings(as.numeric(Age.at.diagnosis)), na.rm = TRUE), 1),
  Blasts = round(median(suppressWarnings(as.numeric(N.of.blasts)), na.rm = TRUE), 1),
  Pct_SRSF2 = round(100 * mean(SRSF2 == 1, na.rm = TRUE), 1),
  Pct_RUNX1 = round(100 * mean(RUNX1..AML1. == 1, na.rm = TRUE), 1),
  Pct_SF3B1 = round(100 * mean(SF3B1 == 1, na.rm = TRUE), 1),
  Pct_TET2  = round(100 * mean(TET2 == 1, na.rm = TRUE), 1),
  Pct_ASXL1 = round(100 * mean(ASXL1 == 1, na.rm = TRUE), 1),
  Pct_HighIPSSM = round(100 * mean(IPSSM_risk_categ %in% c("MH","H","VH"), na.rm = TRUE), 1),
  Pct_Prog = round(100 * mean(Progression == "Y", na.rm = TRUE), 1),
  MSIS_IFN_IP = round(mean(MSIS_IFN_IP), 3),
  IPSI = round(mean(IPSI_rank), 3),
  PU1_SubD = round(mean(PU1_SubD_Top200), 3)
), by = Quad]
cat("\n--- 4-Quadrant Clinical & Molecular Profile in GSE298019 LR-MDS ---\n")
print(quad_sum)

# -----------------------------------------------------------------------------
# 4. Head-to-Head Multivariable Independence & Incremental TD Prediction
#    (GSE58831 CD34+ n=131 & GSE114922 CD34+ n=78)
# -----------------------------------------------------------------------------
cat("\n=== 4. HEAD-TO-HEAD CYTOPENIA & INCREMENTAL TRANSFUSION DEPENDENCE (MSIS vs PU1_SubD) ===\n")
# GSE58831
d58 <- copy(sc58_p)
d58[, `:=`(
  Age_n = suppressWarnings(as.numeric(Age)),
  Sex_n = ifelse(grepl("^M", Gender, ignore.case = TRUE), 1, 0),
  Blasts_n = suppressWarnings(as.numeric(BM_blasts_pct)),
  Hb_n = suppressWarnings(as.numeric(Haemoglobin)),
  PLT_n = suppressWarnings(as.numeric(Platelet_count)),
  ANC_n = suppressWarnings(as.numeric(Absoulte_neutrophile_count)),
  TD_n = suppressWarnings(as.integer(Transfusion_dep)),
  z_MSIS = as.numeric(scale(MSIS_Composite)),
  z_IFN  = as.numeric(scale(MSIS_IFN_IP)),
  z_Infl = as.numeric(scale(MSIS_Inflammasome)),
  z_PU1  = as.numeric(scale(PU1_SubD_Top200)),
  SF3B1_n = suppressWarnings(as.integer(SF3B1 == 1 | SF3B1 == "1" | SF3B1 == "TRUE"))
)]

# Joint multivariable models: MSIS + PU1_SubD + Age + Sex + Blasts
m58_td_base <- glm(TD_n ~ Age_n + Sex_n + Blasts_n, data = d58[!is.na(TD_n) & !is.na(Age_n) & !is.na(Blasts_n)], family = binomial)
m58_td_pu1  <- glm(TD_n ~ Age_n + Sex_n + Blasts_n + z_PU1, data = d58[!is.na(TD_n) & !is.na(Age_n) & !is.na(Blasts_n)], family = binomial)
m58_td_msis <- glm(TD_n ~ Age_n + Sex_n + Blasts_n + z_MSIS, data = d58[!is.na(TD_n) & !is.na(Age_n) & !is.na(Blasts_n)], family = binomial)
m58_td_both <- glm(TD_n ~ Age_n + Sex_n + Blasts_n + z_PU1 + z_MSIS, data = d58[!is.na(TD_n) & !is.na(Age_n) & !is.na(Blasts_n)], family = binomial)

cat("--- GSE58831 Joint Multivariable Logistic Regression for RBC Transfusion Dependence (n=", nrow(m58_td_both$model), ") ---\n", sep="")
print(round(summary(m58_td_both)$coefficients, 4))
lrt_msis_over_pu1 <- anova(m58_td_pu1, m58_td_both, test = "Chisq")
lrt_pu1_over_msis <- anova(m58_td_msis, m58_td_both, test = "Chisq")
auc_base <- calc_roc_auc(m58_td_base$y, fitted(m58_td_base), n_boot = 500)$auc
auc_pu1  <- calc_roc_auc(m58_td_pu1$y,  fitted(m58_td_pu1),  n_boot = 500)$auc
auc_msis <- calc_roc_auc(m58_td_msis$y, fitted(m58_td_msis), n_boot = 500)$auc
auc_both <- calc_roc_auc(m58_td_both$y, fitted(m58_td_both), n_boot = 500)$auc
cat(sprintf("GSE58831 TD AUC: Base=%.3f | +PU1_SubD=%.3f | +MSIS=%.3f | +Both=%.3f\n", auc_base, auc_pu1, auc_msis, auc_both))
cat(sprintf("  LRT adding MSIS on top of Clinical+PU1_SubD: p = %.4g (OR=%.2f)\n",
            lrt_msis_over_pu1$`Pr(>Chi)`[2], exp(coef(m58_td_both)["z_MSIS"])))
cat(sprintf("  LRT adding PU1_SubD on top of Clinical+MSIS: p = %.4g (OR=%.2f)\n",
            lrt_pu1_over_msis$`Pr(>Chi)`[2], exp(coef(m58_td_both)["z_PU1"])))

# Joint Hb & PLT linear models in GSE58831
m58_hb_both  <- lm(Hb_n ~ Age_n + Sex_n + Blasts_n + z_PU1 + z_MSIS, data = d58)
m58_plt_both <- lm(log10(PLT_n + 1) ~ Age_n + Sex_n + Blasts_n + z_PU1 + z_MSIS, data = d58)
cat("\n--- GSE58831 Joint Multivariable Hb ---\n"); print(round(summary(m58_hb_both)$coefficients, 4))
cat("\n--- GSE58831 Joint Multivariable log10(PLT) ---\n"); print(round(summary(m58_plt_both)$coefficients, 4))

# GSE114922
d114 <- copy(sc114_p)
d114[, `:=`(
  Age_n = suppressWarnings(as.numeric(age_reported)),
  Sex_n = ifelse(grepl("^M", sex_reported, ignore.case = TRUE), 1, 0),
  Blasts_n = suppressWarnings(as.numeric(BM_blast_percent_reported)),
  Hb_n = suppressWarnings(as.numeric(Hb_reported)),
  TD_n = ifelse(grepl("^(1|Y|Yes|TRUE|Dependent)", as.character(transfusion_dependency_reported), ignore.case = TRUE), 1L,
         ifelse(grepl("^(0|N|No|FALSE|Indep)", as.character(transfusion_dependency_reported), ignore.case = TRUE), 0L, NA_integer_)),
  z_MSIS = as.numeric(scale(MSIS_Composite)),
  z_Infl = as.numeric(scale(MSIS_Inflammasome)),
  z_PU1  = as.numeric(scale(PU1_SubD_Top200))
)]
m114_hb_both <- lm(Hb_n ~ Age_n + Sex_n + Blasts_n + z_PU1 + z_MSIS, data = d114)
m114_td_both <- glm(TD_n ~ Age_n + Sex_n + Blasts_n + z_PU1 + z_MSIS, data = d114[!is.na(TD_n) & !is.na(Age_n) & !is.na(Blasts_n)], family = binomial)
cat("\n--- GSE114922 Joint Multivariable Hb ---\n"); print(round(summary(m114_hb_both)$coefficients, 4))
cat("\n--- GSE114922 Joint Multivariable TD ---\n"); print(round(summary(m114_td_both)$coefficients, 4))

# -----------------------------------------------------------------------------
# 5. Causal Human MDS-L Perturbation Test: SPI1 CRISPR-KO & DB2115 (PU.1i)
# -----------------------------------------------------------------------------
cat("\n=== 5. CAUSAL PU.1 PERTURBATION TEST IN HUMAN MDS-L CELLS (BLOOD 2026 MMC3) ===\n")
test_sets <- list(
  Blood2026_SubsetD_Top200 = subD_top200,
  Blood2026_Cluster1_All   = c1_genes,
  MSIS_All_106             = msis_all_genes,
  MSIS_IFN_IP              = msis_sets$MSIS_IFN_IP,
  MSIS_Proteo_STING        = msis_sets$MSIS_Proteo_STING,
  MSIS_Inflammasome        = msis_sets$MSIS_Inflammasome,
  MSIS_Homing              = msis_sets$MSIS_Homing
)

run_fgsea_pert <- function(df, lfc_col, p_col, label) {
  d <- df[!is.na(Gene_H) & nzchar(Gene_H) & is.finite(get(lfc_col))]
  d <- d[, .(lfc = mean(get(lfc_col)), p = min(get(p_col), na.rm = TRUE)), by = Gene_H]
  # Signed rank stat: sign(lfc) * -log10(p) or pure logFC (use pure logFC for clean effect-size ranking)
  ranks <- setNames(d$lfc, d$Gene_H)
  ranks <- sort(ranks, decreasing = TRUE)
  set.seed(42)
  fg <- fgseaMultilevel(pathways = test_sets, stats = ranks, minSize = 5, maxSize = 2500)
  out <- as.data.table(fg)[, .(
    Perturbation = label,
    Pathway = pathway,
    Size = size,
    NES = round(NES, 3),
    Pval = signif(pval, 3),
    Padj = signif(padj, 3),
    Median_LogFC = sapply(pathway, function(pw) round(median(d[Gene_H %in% test_sets[[pw]], lfc], na.rm = TRUE), 3)),
    Pct_Down = sapply(pathway, function(pw) round(100 * mean(d[Gene_H %in% test_sets[[pw]], lfc] < 0, na.rm = TRUE), 1))
  )]
  out
}

pert_ko   <- run_fgsea_pert(spi1_ko, "SPI1_KO_vs_Scramble.logFC", "SPI1_KO_vs_Scramble.PValue", "MDS-L_SPI1_KO")
pert_db8  <- run_fgsea_pert(db2115,  "MDSL_Treated_8h_vs_MDSL_Untreated.logFC",  "MDSL_Treated_8h_vs_MDSL_Untreated.PValue",  "MDS-L_DB2115_8h")
pert_db20 <- run_fgsea_pert(db2115,  "MDSL_Treated_20h_vs_MDSL_Untreated.logFC", "MDSL_Treated_20h_vs_MDSL_Untreated.PValue", "MDS-L_DB2115_20h")
pert_all  <- rbindlist(list(pert_ko, pert_db8, pert_db20))
print(pert_all)

# Save full results
td_inc_dt <- data.table(
  Cohort = "GSE58831_CD34",
  Model = c("Clinical Base (Age+Sex+Blasts)", "Base + Blood2026 PU1_SubD", "Base + MSIS_Composite", "Base + PU1_SubD + MSIS_Composite"),
  AUC = round(c(auc_base, auc_pu1, auc_msis, auc_both), 4),
  AIC = round(c(AIC(m58_td_base), AIC(m58_td_pu1), AIC(m58_td_msis), AIC(m58_td_both)), 2),
  LRT_vs_Prev_P = c(NA_real_,
                    signif(anova(m58_td_base, m58_td_pu1, test = "Chisq")$`Pr(>Chi)`[2], 3),
                    signif(anova(m58_td_base, m58_td_msis, test = "Chisq")$`Pr(>Chi)`[2], 3),
                    signif(lrt_msis_over_pu1$`Pr(>Chi)`[2], 3))
)

saveRDS(list(
  subD_top200 = subD_top200,
  c1_genes = c1_genes,
  lr_dt = lr_dt,
  sc298_all = sc298,
  cl_prof = cl_prof,
  quad_sum = quad_sum,
  overlap_table = tab_ov,
  overlap_fisher = ft_ov,
  overlap_jaccard = jacc_pat,
  cor_pu1_dt = cor_pu1_dt,
  stage_sum = stage_sum,
  td_inc_dt = td_inc_dt,
  m58_td_both = summary(m58_td_both)$coefficients,
  m58_hb_both = summary(m58_hb_both)$coefficients,
  m58_plt_both = summary(m58_plt_both)$coefficients,
  m114_hb_both = summary(m114_hb_both)$coefficients,
  m114_td_both = summary(m114_td_both)$coefficients,
  pert_all = pert_all
), file.path(dir_der, "phase4d_sli_vs_blood2026_pu1.rds"))

cat("\n=== SAVED phase4d_sli_vs_blood2026_pu1.rds ===\n")
