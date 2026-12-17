# =============================================================================
# 07_audit_and_build_tableS8.R
# Build full publication-grade Table S8 (MSIS-Lite 12+1 Gene Clinical Benchmark)
# and emit a verified master metric digest across Phases 1-6 for final reporting
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

base_dir <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der  <- file.path(base_dir, "02_derived_data")
dir_tab  <- file.path(base_dir, "04_tables")
source(file.path(base_dir, "01_scripts", "00_utils_harmonize_and_score.R"))

p1  <- readRDS(file.path(dir_der, "phase1_cutaneous_results.rds"))
p2  <- readRDS(file.path(dir_der, "phase2_scrna_bloodskin_results.rds"))
p3  <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))
p4  <- readRDS(file.path(dir_der, "phase4_nonvexas_mds_results.rds"))
p5  <- readRDS(file.path(dir_der, "phase5_clinical_outcomes.rds"))
p6  <- readRDS(file.path(dir_der, "phase6_hma_drug_results.rds"))
mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))

# 1. Exact 12+1 MSIS-Lite Panel Definition
msis_lite_up <- c("IFI44L", "ISG15", "RSAD2", "RIGI", "PSMB8", "PSMB9",
                  "ATF4", "STING1", "NLRP3", "IL1B", "FPR2", "CCR1")
msis_lite_dn <- c("PSMB7")
full_up_genes <- unique(unlist(p3$msis_sets[1:4]))

panel_def <- data.table(
  Gene_HGNC = c(msis_lite_up, msis_lite_dn),
  Direction = c(rep("Up", length(msis_lite_up)), "Down"),
  MSIS_Axis = c("IFN-I/II + ISG", "IFN-I/II + ISG", "IFN-I/II + ISG", "Cytosolic dsRNA Sensor",
                "Immunoproteasome (IPSI+)", "Immunoproteasome (IPSI+)",
                "ERAD/UPR/ISR", "cGAS-STING",
                "Inflammasome / IL-1", "Inflammasome / IL-1",
                "Dermal Homing Receptor", "Dermal Homing Receptor",
                "Constitutive Proteasome (IPSI-)"),
  Biological_Role = c(
    "Type I IFN core effector", "ISGylation effector (dsRNA/IFN)", "Viperin antiviral ISG",
    "RIG-I cytosolic dsRNA sensor (DDX58)",
    "Immunoproteasome catalytic subunit beta5i (LMP7)", "Immunoproteasome catalytic subunit beta1i (LMP2)",
    "Integrated stress response / UPR transcription factor", "Cytosolic nucleic acid adaptor (TMEM173)",
    "Canonical inflammasome sensor", "Pro-inflammatory IL-1beta cytokine",
    "Cognate receptor for keratinocyte SAA1 (dermal homing)", "Cognate receptor for macrophage CCL8 (dermal homing)",
    "Constitutive proteasome beta2 subunit (denominator for IPSI switch)"
  ),
  Clinical_Assay_Modality = c(
    "NanoString / qPCR / Targeted RNA-seq", "NanoString / qPCR / IHC", "NanoString / qPCR",
    "NanoString / qPCR", "NanoString / qPCR / IHC (KZR-616 target)", "NanoString / qPCR / IHC",
    "NanoString / qPCR / IHC (ISRIB axis)", "NanoString / qPCR / IHC (H151 target)",
    "NanoString / qPCR (NLRP3i target)", "NanoString / qPCR (Anakinra/Canakinumab)",
    "Flow Cytometry / qPCR (FPR2 antagonist)", "Flow Cytometry / qPCR (CCR1 antagonist)",
    "NanoString / qPCR (Constitutive reference)"
  )
)

eval_cohort <- function(name, expr_mat, full_vec, y_bin = NULL, task = NA_character_) {
  lite_sc <- as.numeric(calc_singscore(expr_mat, msis_lite_up, msis_lite_dn))
  ct <- suppressWarnings(cor.test(lite_sc, as.numeric(full_vec), method = "spearman"))
  row <- data.table(
    Cohort = name,
    N_Samples = ncol(expr_mat),
    Genes_Detected = paste0(sum(c(msis_lite_up, msis_lite_dn) %in% rownames(expr_mat)), "/13"),
    Spearman_r_vs_Full106 = round(unname(ct$estimate), 3),
    Spearman_p = signif(ct$p.value, 3),
    Classification_Task = task,
    AUC_Lite = NA_real_, AUC_CI_Low = NA_real_, AUC_CI_High = NA_real_, AUC_p = NA_real_
  )
  if (!is.null(y_bin)) {
    keep <- !is.na(y_bin) & !is.na(lite_sc)
    if (sum(y_bin[keep] == 1) >= 3 && sum(y_bin[keep] == 0) >= 3) {
      res <- calc_roc_auc(y_bin[keep], lite_sc[keep], n_boot = 2000)
      row[, `:=`(
        AUC_Lite = round(res$auc, 3),
        AUC_CI_Low = round(res$ci_low, 3),
        AUC_CI_High = round(res$ci_high, 3),
        AUC_p = signif(res$pval, 3)
      )]
    }
  }
  row
}

sc298 <- as.data.table(p4$sc298)
sc220 <- as.data.table(p4$sc220)
sc114 <- as.data.table(p4$sc114)
sc58  <- as.data.table(p4$sc58)

# Skin cohorts
full245  <- calc_singscore(p1$vst245, full_up_genes)
full298s <- calc_singscore(p1$vst298s, full_up_genes)
full190  <- calc_singscore(p1$mat190, full_up_genes)

m245_dt  <- as.data.table(p1$m245)
m298_dt  <- as.data.table(p1$meta298s)
m190_dt  <- as.data.table(p1$m190)

y245_lc <- ifelse(m245_dt$group == "Healthy", NA_integer_, as.integer(m245_dt$is_ss_spectrum == "SS_Spectrum"))
y245_hc <- ifelse(m245_dt$group == "LC", NA_integer_, as.integer(m245_dt$is_ss_spectrum == "SS_Spectrum"))
y298_hc <- ifelse(grepl("Sweet|^SS$", m298_dt$group, ignore.case = TRUE), 1L,
                  ifelse(grepl("Healthy|^HC$|Normal|Control", m298_dt$group, ignore.case = TRUE), 0L, NA_integer_))
y190_hc <- as.integer(!grepl("HC|Healthy|Normal|Control", m190_dt$group, ignore.case = TRUE))

# BM cohorts
e298 <- mds$GSE298019$expr[, sc298[disease_stage != "sAML_AML", expr_id]]
e220 <- mds$GSE220518$expr[, sc220$UPN]
e114 <- mds$GSE114922$expr[, sc114[is_mds == TRUE, title]]
e58  <- mds$GSE58831$expr[,  sc58[is_mds == TRUE, GEOID]]

bench_dt <- rbindlist(list(
  eval_cohort("GSE245639_Skin (SS-Spec vs LC)", p1$vst245, full245, y245_lc, "MDS-cutis/VEXAS/SS vs Leukemia Cutis"),
  eval_cohort("GSE245639_Skin (SS-Spec vs HC)", p1$vst245, full245, y245_hc, "MDS-cutis/VEXAS/SS vs Healthy Skin"),
  eval_cohort("GSE298908_Skin (Sweet vs HC)",   p1$vst298s, full298s, y298_hc, "Sweet Syndrome (n=45) vs Healthy Skin (n=10)"),
  eval_cohort("GSE190335_LCM_Dermis",           p1$mat190, full190, y190_hc, "External LCM Sweet/ND Dermis vs HC"),
  eval_cohort("GSE298019_MDS_CD34+",            e298, sc298[disease_stage != "sAML_AML", MSIS_Composite],
              as.integer(sc298[disease_stage != "sAML_AML", SLI_Subtype] == "SLI_MDS"), "SLI-MDS vs Non-SLI MDS CD34+"),
  eval_cohort("GSE220518_LR_MDS_BM",            e220, sc220$MSIS_Composite,
              as.integer(sc220$SLI_Subtype == "SLI_MDS"), "SLI-MDS vs Non-SLI LR-MDS"),
  eval_cohort("GSE114922_MDS_CD34+",            e114, sc114[is_mds == TRUE, MSIS_Composite],
              as.integer(sc114[is_mds == TRUE, SLI_Subtype] == "SLI_MDS"), "SLI-MDS vs Non-SLI MDS CD34+"),
  eval_cohort("GSE58831_MDS_CD34+",             e58,  sc58[is_mds == TRUE, MSIS_Composite],
              as.integer(sc58[is_mds == TRUE, SLI_Subtype] == "SLI_MDS"), "SLI-MDS vs Non-SLI MDS CD34+")
))

print(bench_dt)

wb <- createWorkbook()
addWorksheet(wb, "MSIS_Lite_13Gene_Panel");   writeData(wb, "MSIS_Lite_13Gene_Panel", panel_def)
addWorksheet(wb, "Cross_Cohort_Benchmark");   writeData(wb, "Cross_Cohort_Benchmark", bench_dt)
saveWorkbook(wb, file.path(dir_tab, "TableS8_MSIS_Lite_12Gene_Benchmark.xlsx"), overwrite = TRUE)
fwrite(bench_dt, file.path(dir_tab, "TableS8_MSIS_Lite_12Gene_Benchmark.csv"))

# 2. Emit compact verified metric digest across all 6 Phases
cat("\n=== [VERIFIED DIGEST] PHASE 1 ===\n")
print(p1$validation_auc)
cat("Strict Up genes (n=", length(p1$sig_strict_up), "): ", paste(p1$sig_strict_up, collapse=", "), "\n")

cat("\n=== [VERIFIED DIGEST] PHASE 2 ===\n")
print(p2$gate2_pvals)
print(p2$fib_aff_unaff)
print(p2$neut_paired[, .(patient, CellType_detailed, IFN_IP=round(IFN_IP,3), Proteo=round(Proteo,3), APC_Neut=round(APC_Neut,3), Homing=round(Homing,3))])

cat("\n=== [VERIFIED DIGEST] PHASE 3 ===\n")
print(p3$gate3_auc)
print(p3$effect_cascade)

cat("\n=== [VERIFIED DIGEST] PHASE 4 ===\n")
cat("SLI prevalences:\n")
cat(sprintf("  GSE298019 MDS BM (n=%d): %d (%.1f%%)\n", nrow(sc298[disease_stage != "sAML_AML"]),
            sum(sc298[disease_stage != "sAML_AML", SLI_Subtype] == "SLI_MDS"),
            100 * mean(sc298[disease_stage != "sAML_AML", SLI_Subtype] == "SLI_MDS")))
cat(sprintf("  GSE220518 LR-MDS (n=%d): %d (%.1f%%)\n", nrow(sc220),
            sum(sc220$SLI_Subtype == "SLI_MDS"), 100 * mean(sc220$SLI_Subtype == "SLI_MDS")))
cat(sprintf("  GSE114922 CD34+  (n=%d): %d (%.1f%%)\n", nrow(sc114[is_mds == TRUE]),
            sum(sc114[is_mds == TRUE, SLI_Subtype] == "SLI_MDS"), 100 * mean(sc114[is_mds == TRUE, SLI_Subtype] == "SLI_MDS")))
cat(sprintf("  GSE58831  CD34+  (n=%d): %d (%.1f%%)\n", nrow(sc58[is_mds == TRUE]),
            sum(sc58[is_mds == TRUE, SLI_Subtype] == "SLI_MDS"), 100 * mean(sc58[is_mds == TRUE, SLI_Subtype] == "SLI_MDS")))
cat("H2 KisSplice top:\n"); print(head(as.data.table(p4$h2_kissplice)[order(P)], 8))
cat("H3 MOFA TE top:\n"); print(head(as.data.table(p4$h3_mofa_te)[order(P)], 10))
cat("H1 UBA1/ERAD:\n"); print(p4$h1_uba1)

cat("\n=== [VERIFIED DIGEST] PHASE 5 ===\n")
print(p5$cyto)
print(p5$survival)
print(p5$mediation)

cat("\n=== [VERIFIED DIGEST] PHASE 6 ===\n")
print(p6$aza_baseline)
print(p6$drug_reversal)
print(head(p6$druggable_targets, 12))
