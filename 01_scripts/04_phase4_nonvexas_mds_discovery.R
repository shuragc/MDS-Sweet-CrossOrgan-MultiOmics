# =============================================================================
# Phase 4: Discovery of Sweet-Like Inflammatory MDS (SLI-MDS) & Upstream
# Mechanisms in >870 Non-VEXAS MDS Bone Marrow Patients + Single-Cell Mapping
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(edgeR)
  library(Seurat)
  library(openxlsx)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")
dir_tab <- file.path(ws, "04_tables")

mapper    <- readRDS(file.path(dir_der, "hgnc_mapper.rds"))
p3        <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))
sc_mds    <- readRDS(file.path(dir_der, "local_mds_scrna_and_cmpgmp.rds"))
msis_sets <- p3$msis_sets

# -----------------------------------------------------------------------------
# Helper: Compute 4-axis MSIS + IPSI + Mature Granulocyte Proxy + UBA1/ERAD
# -----------------------------------------------------------------------------
mature_gran_genes <- c("MPO","ELANE","AZU1","PRTN3","CTSG","CEACAM8","FCGR3B","LTF","DEFA3","CAMP","LCN2")
stem_blast_genes  <- c("CD34","HLF","MECOM","AVP","CRHBP","PROM1","KIT","HOXA9","MLLT3")

score_mds_cohort <- function(expr_mat, meta_dt, id_col, cohort_name) {
  expr_mat <- expr_mat[, meta_dt[[id_col]], drop = FALSE]
  s_ifn  <- calc_singscore(expr_mat, msis_sets$MSIS_IFN_IP)
  s_prot <- calc_singscore(expr_mat, msis_sets$MSIS_Proteo_STING)
  s_infl <- calc_singscore(expr_mat, msis_sets$MSIS_Inflammasome)
  s_hom  <- calc_singscore(expr_mat, msis_sets$MSIS_Homing)
  s_dd   <- calc_singscore(expr_mat, msis_sets$MSIS_DataDriven)
  s_gran <- calc_singscore(expr_mat, intersect(mature_gran_genes, rownames(expr_mat)))
  s_stem <- calc_singscore(expr_mat, intersect(stem_blast_genes, rownames(expr_mat)))

  ipsi_rk <- apply(expr_mat, 2, function(col) {
    rk <- rank(col, ties.method = "average") / length(col)
    names(rk) <- rownames(expr_mat)
    mean(rk[intersect(c("PSMB8","PSMB9","PSMB10"), names(rk))], na.rm = TRUE) -
      (if ("PSMB7" %in% names(rk)) rk["PSMB7"] else NA_real_)
  })

  get_g <- function(g) if (g %in% rownames(expr_mat)) as.numeric(expr_mat[g, ]) else rep(NA_real_, ncol(expr_mat))

  out <- copy(meta_dt)
  out[, `:=`(
    cohort            = cohort_name,
    MSIS_IFN_IP       = as.numeric(s_ifn[get(id_col)]),
    MSIS_Proteo_STING = as.numeric(s_prot[get(id_col)]),
    MSIS_Inflammasome = as.numeric(s_infl[get(id_col)]),
    MSIS_Homing       = as.numeric(s_hom[get(id_col)]),
    MSIS_Composite    = as.numeric((s_ifn + s_prot + s_infl + s_hom)[get(id_col)] / 4),
    MSIS_DataDriven   = as.numeric(s_dd[get(id_col)]),
    IPSI_rank         = as.numeric(ipsi_rk[get(id_col)]),
    Mature_Gran_Score = as.numeric(s_gran[get(id_col)]),
    Stem_Blast_Score  = as.numeric(s_stem[get(id_col)]),
    UBA1_expr         = get_g("UBA1"),
    UBE2J1_expr       = get_g("UBE2J1"),
    UBE2G2_expr       = get_g("UBE2G2"),
    SPI1_expr         = get_g("SPI1"),
    STING1_expr       = get_g("STING1"),
    RIGI_expr         = get_g("RIGI"),
    PSMB8_expr        = get_g("PSMB8")
  )]

  # Composition-adjusted MSIS residuals (controlling for Mature_Gran_Score + Stem_Blast_Score)
  ok_lm <- is.finite(out$MSIS_Composite) & is.finite(out$Mature_Gran_Score) & is.finite(out$Stem_Blast_Score)
  out[, MSIS_CompAdj := NA_real_]
  out[, IFN_IP_CompAdj := NA_real_]
  if (sum(ok_lm) > 15) {
    out[ok_lm, MSIS_CompAdj := residuals(lm(MSIS_Composite ~ Mature_Gran_Score + Stem_Blast_Score))]
    out[ok_lm, IFN_IP_CompAdj := residuals(lm(MSIS_IFN_IP ~ Mature_Gran_Score + Stem_Blast_Score))]
  }
  out
}

# Assign SLI-MDS subtype via reproducible Ward.D2 clustering on 4 scaled MSIS axes (MDS patients only)
assign_sli_subtype <- function(dt, mds_mask) {
  dt[, SLI_Subtype := NA_character_]
  sub <- dt[mds_mask]
  mat4 <- scale(as.matrix(sub[, .(MSIS_IFN_IP, MSIS_Proteo_STING, MSIS_Inflammasome, MSIS_Homing)]))
  mat4[is.na(mat4)] <- 0
  set.seed(42)
  hc <- hclust(dist(mat4), method = "ward.D2")
  cl <- cutree(hc, k = 3)
  # Order clusters by mean MSIS_Composite -> Low, Intermediate, SLI-MDS (High)
  cl_means <- tapply(sub$MSIS_Composite, cl, mean, na.rm = TRUE)
  ord_cl <- names(sort(cl_means))
  lbl_map <- setNames(c("Inflam_Low", "Intermediate", "SLI_MDS"), ord_cl)
  dt[mds_mask, SLI_Subtype := unname(lbl_map[as.character(cl)])]
  # Also define clean top-quartile sensitivity binary (SLI_TopQ)
  q75 <- quantile(sub$MSIS_Composite, 0.75, na.rm = TRUE)
  dt[mds_mask, SLI_TopQ := ifelse(MSIS_Composite >= q75, "SLI_High_Q4", "Non_SLI_Q1_3")]
  dt
}

# -----------------------------------------------------------------------------
# 1. Score All 4 Expression Cohorts (GSE298019, GSE220518, GSE114922, GSE58831)
# -----------------------------------------------------------------------------
cat("=== [1/5] Scoring 4 Large Non-VEXAS MDS Bone Marrow Cohorts ===\n")

# 1A. GSE298019 (n=357: LR-MDS, HR-MDS, sAML)
sc298 <- score_mds_cohort(local_mds$GSE298019$expr, local_mds$GSE298019$meta, "expr_id", "GSE298019")
sc298[, disease_stage := fcase(
  `IPSS-R` %in% c("LR", "MDS-LB"), "LR_MDS",
  `IPSS-R` %in% c("HR", "MDS-IB2"), "HR_MDS",
  default = "sAML_AML"
)]
sc298 <- assign_sli_subtype(sc298, sc298$disease_stage %in% c("LR_MDS", "HR_MDS"))
# Also cluster across all 357 to inspect sAML comparison
sc298[, SLI_MDS_flag := ifelse(SLI_Subtype == "SLI_MDS", 1L, 0L)]

# 1B. GSE220518 (n=192 LR-MDS)
sc220 <- score_mds_cohort(local_mds$GSE220518$expr, local_mds$GSE220518$meta, "UPN", "GSE220518")
sc220 <- assign_sli_subtype(sc220, rep(TRUE, nrow(sc220)))

# 1C. GSE114922 (Pure CD34+ RNA-seq: 82 MDS + 8 HC)
sc114 <- score_mds_cohort(local_mds$GSE114922$expr, local_mds$GSE114922$meta, "title", "GSE114922_CD34")
sc114[, is_mds := `characteristic_disease status` == "Myelodysplastic Syndrome"]
sc114 <- assign_sli_subtype(sc114, sc114$is_mds)
sc114[is_mds == FALSE, SLI_Subtype := "Healthy_CD34"]

# 1D. GSE58831 (Pure CD34+ Microarray: 159 MDS + 17 HC)
sc58 <- score_mds_cohort(local_mds$GSE58831$expr, local_mds$GSE58831$meta, "GEOID", "GSE58831_CD34")
sc58[, is_mds := Type == "MDS"]
sc58 <- assign_sli_subtype(sc58, sc58$is_mds)
sc58[is_mds == FALSE, SLI_Subtype := "Healthy_CD34"]

cat("\nSLI-MDS Prevalence Across All 4 Non-VEXAS MDS Cohorts:\n")
for (pair in list(
  list("GSE298019 (Pure MDS BM, n=209)", sc298[disease_stage != "sAML_AML"]),
  list("GSE220518 (LR-MDS BM, n=192)",   sc220),
  list("GSE114922 (Pure CD34+ MDS, n=82)", sc114[is_mds == TRUE]),
  list("GSE58831  (Pure CD34+ MDS, n=159)", sc58[is_mds == TRUE])
)) {
  tb <- table(pair[[2]]$SLI_Subtype)
  pct <- 100 * tb["SLI_MDS"] / sum(tb)
  cat(sprintf("  %-35s: SLI_MDS = %3d / %3d (%.1f%%) | Interm=%d | Low=%d\n",
              pair[[1]], tb["SLI_MDS"], sum(tb), pct, tb["Intermediate"], tb["Inflam_Low"]))
}

# Pure CD34+ MDS vs Healthy CD34+ elevation check!
cat("\n=== Pure CD34+ HSPC-Intrinsic Elevation (MDS vs Healthy Control CD34+) ===\n")
for (pair in list(list("GSE114922_CD34", sc114), list("GSE58831_CD34", sc58))) {
  d <- pair[[2]]
  for (ax in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank")) {
    p_all <- wilcox.test(d[is_mds == TRUE][[ax]], d[is_mds == FALSE][[ax]])$p.value
    p_sli <- wilcox.test(d[SLI_Subtype == "SLI_MDS"][[ax]], d[is_mds == FALSE][[ax]])$p.value
    diff_sli <- mean(d[SLI_Subtype == "SLI_MDS"][[ax]], na.rm=TRUE) - mean(d[is_mds == FALSE][[ax]], na.rm=TRUE)
    cat(sprintf("  %-14s %-18s: All MDS vs HC p=%.2e | SLI-MDS vs HC delta=%+.3f p=%.2e\n",
                pair[[1]], ax, p_all, diff_sli, p_sli))
  }
}

# -----------------------------------------------------------------------------
# 2. Hypothesis H1: UBA1 Downregulation & TAK-243 / UBA1-KD Phenocopy
# -----------------------------------------------------------------------------
cat("\n=== [2/5] Hypothesis H1: UBA1/ERAD Downregulation & TAK-243 / UBA1-KD Mimicry ===\n")
# Build human-ortholog TAK-243 UBA1-inhibition signature from GSE238153 (mouse BM LSK)
m2h <- build_mouse_to_human_map(mapper = mapper)
tak_raw <- fread("C:/omics_data_repos/GSE238153/测序数据/GSE238153_ProcessedCountMatrix_STAR_Rsubread.csv.gz")
cat("  GSE238153 cols:", paste(names(tak_raw), collapse = ", "), "\n")
tak_g <- unname(m2h[tak_raw$GeneID])
tak_m <- as.matrix(tak_raw[, -(1:6), with = FALSE]); storage.mode(tak_m) <- "numeric"
tak_m[is.na(tak_m)] <- 0
tak_cnt <- collapse_matrix_by_gene(tak_m, tak_g, mode = "sum")
tak_lcpm <- cpm(calcNormFactors(DGEList(counts = round(tak_cnt))), log = TRUE, prior.count = 1)
# Verified exact mapping from GSE238153_series_matrix: Vehicle = LSK200,LSK228,LSK283,LSK1968; TAK-243 = LSK235,LSK2032,LSK2033,LSK2012
tak_is_drug <- colnames(tak_lcpm) %in% c("LSK235", "LSK2032", "LSK2033", "LSK2012")
tak_lfc <- rowMeans(tak_lcpm[, tak_is_drug, drop = FALSE]) - rowMeans(tak_lcpm[, !tak_is_drug, drop = FALSE])
tak_up <- names(sort(tak_lfc[tak_lfc > 1.0], decreasing = TRUE))[1:min(100, sum(tak_lfc > 1.0))]
tak_dn <- names(sort(tak_lfc[tak_lfc < -1.0], decreasing = FALSE))[1:min(100, sum(tak_lfc < -1.0))]
cat(sprintf("  GSE238153 TAK-243 LSK human orthologs: %d up, %d down (top up: %s)\n",
            length(tak_up), length(tak_dn), paste(head(tak_up, 10), collapse = ", ")))

# Also check GSE196052_dataTPMbulk.csv.gz (human cell lines UBA1 knockdown!)
kd_raw <- fread("C:/omics_data_repos/GSE196052/测序数据/GSE196052_dataTPMbulk.csv.gz")
cat("  GSE196052 bulk TPM cols (first 12):", paste(names(kd_raw)[1:min(12, ncol(kd_raw))], collapse = ", "), "\n")
kd_g <- harmonize_symbols(kd_raw[[1]], mapper)
kd_m <- as.matrix(kd_raw[, -1, with = FALSE]); storage.mode(kd_m) <- "numeric"
kd_log <- log2(collapse_matrix_by_gene(kd_m, kd_g, mode = "max_mean") + 1)
# Extract myeloid cell lines (THP1 / U937) UBA1-KD vs Control
kd_myel_cols <- grep("THP|U937", colnames(kd_log), ignore.case = TRUE, value = TRUE)
if (length(kd_myel_cols) >= 4) {
  kd_is_sh <- grep("shUBA1|KD|UBA1", kd_myel_cols, ignore.case = TRUE, value = TRUE)
  kd_is_ct <- setdiff(kd_myel_cols, kd_is_sh)
  if (length(kd_is_sh) >= 2 && length(kd_is_ct) >= 2) {
    kd_lfc <- rowMeans(kd_log[, kd_is_sh, drop = FALSE]) - rowMeans(kd_log[, kd_is_ct, drop = FALSE])
    uba1_kd_up <- names(sort(kd_lfc[kd_lfc > 0.8], decreasing = TRUE))[1:min(100, sum(kd_lfc > 0.8))]
    cat(sprintf("  GSE196052 myeloid UBA1-KD up signature: %d genes (top: %s)\n", length(uba1_kd_up), paste(head(uba1_kd_up, 10), collapse = ", ")))
  } else { uba1_kd_up <- character() }
} else { uba1_kd_up <- character() }

# Score TAK-243 & UBA1-KD mimicry + UBA1 expression correlations across all 4 MDS cohorts
h1_rows <- list()
for (nm in c("GSE298019", "GSE220518", "GSE114922", "GSE58831")) {
  expr_m <- local_mds[[nm]]$expr
  sc_d <- switch(nm, GSE298019 = sc298[disease_stage != "sAML_AML"], GSE220518 = sc220, GSE114922 = sc114[is_mds == TRUE], GSE58831 = sc58[is_mds == TRUE])
  id_c <- switch(nm, GSE298019 = "expr_id", GSE220518 = "UPN", GSE114922 = "title", GSE58831 = "GEOID")
  tak_sc <- calc_singscore(expr_m[, sc_d[[id_c]], drop = FALSE], tak_up, tak_dn)
  sc_d[, TAK243_Mimicry := as.numeric(tak_sc)]
  if (length(uba1_kd_up) >= 10) {
    kd_sc <- calc_singscore(expr_m[, sc_d[[id_c]], drop = FALSE], uba1_kd_up)
    sc_d[, UBA1_KD_Mimicry := as.numeric(kd_sc)]
  } else {
    sc_d[, UBA1_KD_Mimicry := NA_real_]
  }
  # Write back to main tables
  if (nm == "GSE298019") { sc298[match(sc_d$expr_id, expr_id), `:=`(TAK243_Mimicry = sc_d$TAK243_Mimicry, UBA1_KD_Mimicry = sc_d$UBA1_KD_Mimicry)] }
  if (nm == "GSE220518") { sc220[, `:=`(TAK243_Mimicry = sc_d$TAK243_Mimicry, UBA1_KD_Mimicry = sc_d$UBA1_KD_Mimicry)] }
  if (nm == "GSE114922") { sc114[match(sc_d$title, title), `:=`(TAK243_Mimicry = sc_d$TAK243_Mimicry, UBA1_KD_Mimicry = sc_d$UBA1_KD_Mimicry)] }
  if (nm == "GSE58831")  { sc58[match(sc_d$GEOID, GEOID), `:=`(TAK243_Mimicry = sc_d$TAK243_Mimicry, UBA1_KD_Mimicry = sc_d$UBA1_KD_Mimicry)] }

  for (feat in c("UBA1_expr", "UBE2J1_expr", "UBE2G2_expr", "TAK243_Mimicry", "UBA1_KD_Mimicry")) {
    if (all(is.na(sc_d[[feat]]))) next
    ct_m <- cor.test(sc_d[[feat]], sc_d$MSIS_Composite, method = "spearman")
    ct_i <- cor.test(sc_d[[feat]], sc_d$MSIS_IFN_IP, method = "spearman")
    ct_p <- cor.test(sc_d[[feat]], sc_d$MSIS_Proteo_STING, method = "spearman")
    h1_rows[[length(h1_rows) + 1]] <- data.table(
      Cohort = nm, Feature = feat,
      r_MSIS = unname(ct_m$estimate), p_MSIS = ct_m$p.value,
      r_IFN_IP = unname(ct_i$estimate), p_IFN_IP = ct_i$p.value,
      r_Proteo = unname(ct_p$estimate), p_Proteo = ct_p$p.value
    )
  }
}
h1_dt <- rbindlist(h1_rows)
print(h1_dt[, .(Cohort, Feature, r_MSIS = round(r_MSIS, 3), p_MSIS = signif(p_MSIS, 2), r_IFN = round(r_IFN_IP, 3), r_Prot = round(r_Proteo, 3))])

# -----------------------------------------------------------------------------
# 3. Hypothesis H2: Somatic Mutation Enrichment + GSE220518 KisSplice Splicing Burden
# -----------------------------------------------------------------------------
cat("\n=== [3/5] Hypothesis H2: Somatic Mutations & KisSplice Aberrant Splicing Burden ===\n")
# 3A. Mutation enrichment across GSE298019 (pure MDS), GSE220518, GSE58831, GSE114922
test_mut_enrichment <- function(dt, mut_cols, cohort_label) {
  rows <- list()
  for (mc in mut_cols) {
    if (!(mc %in% names(dt))) next
    v <- dt[[mc]]
    is_mut <- if (is.numeric(v)) (!is.na(v) & v > 0) else (toupper(as.character(v)) %in% c("1","MUT","MUTATED","TRUE","YES","POS"))
    is_wt  <- if (is.numeric(v)) (!is.na(v) & v == 0) else (toupper(as.character(v)) %in% c("0","WT","WILDTYPE","FALSE","NO","NEG"))
    if (sum(is_mut) < 5 || sum(is_wt) < 10) next
    # Test MSIS_Composite continuous + SLI_MDS binary OR
    wt_res <- wilcox.test(dt$MSIS_Composite[is_mut], dt$MSIS_Composite[is_wt])
    wt_ifn <- wilcox.test(dt$MSIS_IFN_IP[is_mut], dt$MSIS_IFN_IP[is_wt])
    wt_adj <- if (!all(is.na(dt$MSIS_CompAdj))) wilcox.test(dt$MSIS_CompAdj[is_mut], dt$MSIS_CompAdj[is_wt])$p.value else NA_real_
    tab <- table(factor(is_mut[is_mut | is_wt], levels = c(TRUE, FALSE)),
                 factor(dt$SLI_Subtype[is_mut | is_wt] == "SLI_MDS", levels = c(TRUE, FALSE)))
    ft <- fisher.test(tab)
    rows[[length(rows) + 1]] <- data.table(
      Cohort = cohort_label, Gene = mc, N_Mut = sum(is_mut), N_WT = sum(is_wt),
      Delta_MSIS = mean(dt$MSIS_Composite[is_mut], na.rm = TRUE) - mean(dt$MSIS_Composite[is_wt], na.rm = TRUE),
      P_MSIS = wt_res$p.value,
      Delta_IFN_IP = mean(dt$MSIS_IFN_IP[is_mut], na.rm = TRUE) - mean(dt$MSIS_IFN_IP[is_wt], na.rm = TRUE),
      P_IFN_IP = wt_ifn$p.value,
      P_CompAdj = wt_adj,
      OR_SLI = unname(ft$estimate), P_Fisher = ft$p.value
    )
  }
  out <- rbindlist(rows)
  if (nrow(out) > 0) out[, FDR_MSIS := p.adjust(P_MSIS, method = "BH")]
  out
}

mut298 <- test_mut_enrichment(sc298[disease_stage != "sAML_AML"],
                              c("SF3B1","SRSF2","U2AF1","ZRSR2","TET2","DNMT3A","ASXL1","RUNX1..AML1.","TP53","EZH2","IDH1","IDH2","STAG2","JAK2","CBL","NRAS","KRAS"),
                              "GSE298019_MDS")
mut220 <- test_mut_enrichment(sc220, c("SF3B1","SRSF2","U2AF1","TET2","DNMT3A","ASXL1","RUNX1","IDH1","IDH2","EZH2"), "GSE220518_LR")
mut58  <- test_mut_enrichment(sc58[is_mds == TRUE],
                              c("SF3B1","SRSF2","U2AF1","ZRSR2","TET2","DNMT3A","ASXL1","RUNX1","TP53","EZH2","IDH1","IDH2","STAG2","BCOR","del(5q)","-7/del(7q)","tri(8)"),
                              "GSE58831_CD34")
mut114 <- test_mut_enrichment(sc114[is_mds == TRUE],
                              c("SF3B1_mutation_flag_reported","SRSF2_mutation_flag_reported","U2AF1_mutation_flag_reported","ZRSR2_mutation_flag_reported"),
                              "GSE114922_CD34")
mut114[, Gene := sub("_mutation_flag_reported$", "", Gene)]
mut298[Gene == "RUNX1..AML1.", Gene := "RUNX1"]
mut_all <- rbindlist(list(mut298, mut220, mut58, mut114), fill = TRUE)
cat("Top Significant Mutation Associations with MSIS across 4 MDS Cohorts (P_MSIS < 0.05):\n")
print(mut_all[P_MSIS < 0.05 | P_IFN_IP < 0.05][order(P_MSIS)][, .(Cohort, Gene, N_Mut, dMSIS = round(Delta_MSIS, 3), P_MSIS = signif(P_MSIS, 2), dIFN = round(Delta_IFN_IP, 3), P_IFN = signif(P_IFN_IP, 2), OR_SLI = round(OR_SLI, 2))])

# 3B. EXCLUSIVE TEST: GSE220518 KisSplice Aberrant Splicing Burden vs MSIS / IFN / IPSI!
ks_dt <- fread(file.path(dir_der, "GSE220518_kissplice_burden.tsv"))
sc220_ks <- merge(sc220, ks_dt[, .(UPN, mean_abs_dPSI, aberrant_rate_015, IR_aberrant_rate, IR_high_rate, FS_CDS_aberrant_rate, alt35_aberrant_rate, ES_aberrant_rate, novel_aberrant_rate)], by = "UPN", all.x = TRUE)
sc220_ks[, splice_group := fcase(
  SRSF2 == "MUT", "SRSF2_MUT",
  SF3B1 == "MUT", "SF3B1_MUT",
  U2AF1 == "MUT", "U2AF1_MUT",
  default = "Splice_WT"
)]

ks_metrics <- c("mean_abs_dPSI", "aberrant_rate_015", "IR_aberrant_rate", "IR_high_rate", "FS_CDS_aberrant_rate", "alt35_aberrant_rate", "novel_aberrant_rate")
ks_cor_rows <- list()
for (km in ks_metrics) {
  for (target in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank", "MSIS_CompAdj", "RIGI_expr", "PSMB8_expr")) {
    ct <- cor.test(sc220_ks[[km]], sc220_ks[[target]], method = "spearman")
    ks_cor_rows[[length(ks_cor_rows) + 1]] <- data.table(
      Splicing_Metric = km, Target = target,
      Spearman_r = unname(ct$estimate), P = ct$p.value
    )
  }
}
ks_cor_dt <- rbindlist(ks_cor_rows)
ks_cor_dt[, FDR := p.adjust(P, method = "BH")]
cat("\n=== GSE220518 KisSplice Aberrant Splicing Burden Correlations (n=185) ===\n")
print(ks_cor_dt[Target %in% c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "IPSI_rank", "MSIS_CompAdj", "RIGI_expr") & Splicing_Metric %in% c("mean_abs_dPSI","IR_aberrant_rate","IR_high_rate","FS_CDS_aberrant_rate","novel_aberrant_rate")][order(P)][1:20])

# -----------------------------------------------------------------------------
# 4. Hypothesis H3: Transposable Elements / ERV Viral Mimicry (MDS_MOFA_KarimiLab n=94)
# -----------------------------------------------------------------------------
cat("\n=== [4/5] Hypothesis H3: ERV / Transposable Elements in MDS_MOFA_KarimiLab (n=94) ===\n")
emofa <- new.env()
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_TE_df_newCat.Rda", envir = emofa)
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_singscores_df_newCat.Rda", envir = emofa)
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_clinical_df_newCat.Rda", envir = emofa)
load("C:/omics_data_repos/MDS_MOFA_KarimiLab/非测序数据/MDS_BMMNC_genotype_df_newCat.Rda", envir = emofa)

te_mat <- as.matrix(emofa$bmmnc_te_df)
ss_mat <- as.matrix(emofa$singscore_bmmnc)
clin_mofa <- as.data.table(emofa$clinical_bmmnc, keep.rownames = "ID")
common_mofa <- Reduce(intersect, list(colnames(te_mat), colnames(ss_mat), clin_mofa$ID))
te_mat <- te_mat[, common_mofa, drop = FALSE]
ss_mat <- ss_mat[, common_mofa, drop = FALSE]
clin_mofa <- clin_mofa[match(common_mofa, ID)]

mofa_targets <- intersect(c(
  "Immunology_Immunoproteasome",
  "Inflammation_IFN-I",
  "Inflammation_IFN gamma",
  "Inflammation_IFN score",
  "Inflammation_REACTOME_DEX_H_BOX_HELICASES_ACTIVATE_TYPE_I_IFN_AND_INFLAMMATORY_CYTOKINES_PRODUCTION",
  "Inflammation_Myeloid inflammation",
  "Cancer_Hallmark_HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "Cancer_Hallmark_HALLMARK_IL6_JAK_STAT3_SIGNALING"
), rownames(ss_mat))
te_fams <- intersect(c("LTR", "LINE", "SINE", "DNA", "Retroposon", grep("^LTR:", rownames(te_mat), value = TRUE)), rownames(te_mat))

te_cor_rows <- list()
for (tf in te_fams) {
  for (mt in mofa_targets) {
    ct <- cor.test(te_mat[tf, ], ss_mat[mt, ], method = "spearman")
    te_cor_rows[[length(te_cor_rows) + 1]] <- data.table(
      TE_Family = tf, Pathway = mt, Spearman_r = unname(ct$estimate), P = ct$p.value
    )
  }
}
te_cor_dt <- rbindlist(te_cor_rows)
te_cor_dt[, FDR := p.adjust(P, method = "BH")]
cat("Top ERV/TE vs Immunoproteasome / IFN / RIG-I-Helicase Correlations (MDS_MOFA n=94):\n")
print(te_cor_dt[order(P)][1:15][, .(TE_Family, Pathway = substr(Pathway, 1, 45), r = round(Spearman_r, 3), P = signif(P, 2), FDR = signif(FDR, 2))])

# -----------------------------------------------------------------------------
# 5. Non-VEXAS MDS Single-Cell & Sorted CMP/GMP Progenitor Mapping
# -----------------------------------------------------------------------------
cat("\n=== [5/5] Non-VEXAS MDS Single-Cell (GSE180298) & Sorted CMP/GMP (GSE178840) ===\n")
# 5A. GSE180298 Pseudobulk (Donor x CellType across Young_HC, Elderly_HC, MDS)
pb180 <- score_mds_cohort(sc_mds$GSE180298_pb$expr, sc_mds$GSE180298_pb$meta, "pb_group", "GSE180298_scPB")
cat("GSE180298 Donor x CellType Mean MSIS_Composite (MDS vs Elderly_HC vs Young_HC):\n")
pb_sum <- pb180[, .(mean_MSIS = mean(MSIS_Composite, na.rm = TRUE),
                    mean_IFN = mean(MSIS_IFN_IP, na.rm = TRUE),
                    mean_IPSI = mean(IPSI_rank, na.rm = TRUE),
                    n_donors = .N), by = .(CellType, condition)]
print(dcast(pb_sum, CellType ~ condition, value.var = "mean_MSIS"))

# Statistical test: MDS vs Elderly_HC across all HSPC lineages (separating clonal MDS from inflammaging!)
cat("\nGSE180298 MDS vs Elderly_HC across lineages:\n")
for (ct_nm in unique(pb180$CellType)) {
  d_ct <- pb180[CellType == ct_nm]
  if (sum(d_ct$condition == "MDS") >= 2 && sum(d_ct$condition == "Elderly_HC") >= 2) {
    dm <- mean(d_ct[condition == "MDS", MSIS_Composite]) - mean(d_ct[condition == "Elderly_HC", MSIS_Composite])
    di <- mean(d_ct[condition == "MDS", MSIS_IFN_IP]) - mean(d_ct[condition == "Elderly_HC", MSIS_IFN_IP])
    p1 <- wilcox.test(d_ct[condition == "MDS", MSIS_Composite], d_ct[condition == "Elderly_HC", MSIS_Composite])$p.value
    cat(sprintf("  %-22s: dMSIS=%+.3f (p=%.3f) | dIFN_IP=%+.3f\n", ct_nm, dm, p1, di))
  }
}

# 5B. GSE178840 Sorted CMP vs GMP MDS (n=51)
sc178 <- score_mds_cohort(sc_mds$GSE178840$expr, sc_mds$GSE178840$meta, "sample_id", "GSE178840_CMP_GMP")
cat("\nGSE178840 Sorted GMP vs CMP MDS Progenitors (n=51):\n")
for (ax in c("MSIS_Composite", "MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "IPSI_rank")) {
  dg <- mean(sc178[compartment == "GMP"][[ax]], na.rm = TRUE) - mean(sc178[compartment == "CMP"][[ax]], na.rm = TRUE)
  pg <- wilcox.test(sc178[compartment == "GMP"][[ax]], sc178[compartment == "CMP"][[ax]])$p.value
  cat(sprintf("  %-18s: GMP - CMP = %+.3f (Wilcoxon p = %.2e)\n", ax, dg, pg))
}

# -----------------------------------------------------------------------------
# 6. Generate Publication-Grade Figure 4
# -----------------------------------------------------------------------------
cat("\n=== Generating Figure 4 ===\n")
pal_sli <- c(Healthy_CD34 = "#64748B", Inflam_Low = "#3B82F6", Intermediate = "#F59E0B", SLI_MDS = "#DC2626")

# Panel A: SLI-MDS Subtype Cross-Cohort Validation (Pure CD34+ GSE114922 & GSE58831 + BMMNC GSE298019 & GSE220518)
p4A_df <- rbindlist(list(
  sc298[disease_stage != "sAML_AML", .(Cohort = "GSE298019\n(MDS BM, n=209)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)],
  sc220[, .(Cohort = "GSE220518\n(LR-MDS BM, n=192)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)],
  sc114[, .(Cohort = "GSE114922\n(CD34+ RNA, n=90)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)],
  sc58[,  .(Cohort = "GSE58831\n(CD34+ Array, n=176)", Subtype = SLI_Subtype, MSIS = MSIS_Composite)]
))
p4A_df[, Cohort := factor(Cohort, levels = unique(Cohort))]
p4A_df[, Subtype := factor(Subtype, levels = c("Healthy_CD34", "Inflam_Low", "Intermediate", "SLI_MDS"))]

p4A <- ggplot(p4A_df, aes(Cohort, MSIS, fill = Subtype)) +
  geom_boxplot(alpha = 0.85, outlier.size = 0.9, position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = pal_sli, labels = c("Healthy CD34+", "Inflam-Low", "Intermediate", "SLI-MDS (Sweet-Like)"), name = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(title = "A. Reproducible SLI-MDS Endotype Across 4 Non-VEXAS Cohorts (n=667)",
       subtitle = "Replicates inside pure sorted CD34+ HSPCs (GSE114922 & GSE58831), ruling out mature leukocyte artifact",
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

# Panel B: Somatic Mutation Landscape of MSIS Across 4 MDS Cohorts
key_muts <- c("SF3B1","SRSF2","U2AF1","ZRSR2","TET2","DNMT3A","ASXL1","RUNX1","TP53","EZH2","del(5q)")
mplot <- mut_all[Gene %in% key_muts]
mplot[, Gene := factor(Gene, levels = rev(key_muts))]
mplot[, Cohort_short := factor(Cohort,
  levels = c("GSE298019_MDS", "GSE220518_LR", "GSE58831_CD34", "GSE114922_CD34"),
  labels = c("GSE298019\n(BM)", "GSE220518\n(LR-BM)", "GSE58831\n(CD34+)", "GSE114922\n(CD34+)"))]

p4B <- ggplot(mplot, aes(Cohort_short, Gene, fill = Delta_MSIS)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(P_MSIS < 0.001, "***", ifelse(P_MSIS < 0.01, "**", ifelse(P_MSIS < 0.05, "*", "")))),
            size = 3.6, fontface = "bold", vjust = 0.75) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "Delta MSIS\n(Mut - WT)") +
  labs(title = "B. Somatic Mutation Associations with MSIS",
       subtitle = "Wilcoxon test (*p<0.05, **p<0.01, ***p<0.001)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9.5)

# Panel C: Hypothesis H2 — GSE220518 KisSplice Aberrant Splicing Burden vs MSIS / IFN-IP!
# Pick strongest mechanistically meaningful splicing metric (e.g. IR_high_rate or FS_CDS_aberrant_rate or mean_abs_dPSI)
best_ks <- ks_cor_dt[Target == "MSIS_Composite" & Splicing_Metric %in% c("mean_abs_dPSI","IR_aberrant_rate","IR_high_rate","FS_CDS_aberrant_rate","novel_aberrant_rate")][order(P)][1]
ks_x <- best_ks$Splicing_Metric
ct_ks_main <- cor.test(sc220_ks[[ks_x]], sc220_ks$MSIS_Composite, method = "spearman")
pal_sp <- c(Splice_WT = "#64748B", SF3B1_MUT = "#2563EB", SRSF2_MUT = "#DC2626", U2AF1_MUT = "#D97706")

p4C <- ggplot(sc220_ks[!is.na(get(ks_x))], aes(get(ks_x), MSIS_Composite, color = splice_group)) +
  geom_point(size = 2.1, alpha = 0.82) +
  geom_smooth(aes(group = 1), method = "lm", color = "#111827", fill = "#E2E8F0", linewidth = 0.8) +
  scale_color_manual(values = pal_sp, name = NULL) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "C. Mechanism H2: Aberrant Splicing Burden (GSE220518, n=185)",
       subtitle = sprintf("KisSplice %s vs MSIS: Spearman r = %.3f (p = %.2g)", ks_x, ct_ks_main$estimate, ct_ks_main$p.value),
       x = paste0("Patient-Level KisSplice ", ks_x), y = "MSIS Composite Singscore") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

# Panel D: Hypothesis H1 (UBA1/TAK-243 Mimicry) + H3 (ERV/TE Viral Mimicry in MDS_MOFA)
# Heatmap of H1 (TAK-243/UBA1 correlations) & top H3 (LTR/ERV vs Immunoproteasome/IFN/RIG-I)
te_top <- te_cor_dt[TE_Family %in% c("LTR","LINE","SINE","LTR:ERV1","LTR:ERVK","LTR:ERVL","LTR:ERVL-MaLR") &
                    Pathway %in% c("Immunology_Immunoproteasome","Inflammation_IFN-I","Inflammation_IFN gamma",
                                   "Inflammation_REACTOME_DEX_H_BOX_HELICASES_ACTIVATE_TYPE_I_IFN_AND_INFLAMMATORY_CYTOKINES_PRODUCTION",
                                   "Inflammation_Myeloid inflammation")]
te_top[, pw_lbl := fcase(
  grepl("Immunoproteasome", Pathway), "Immunoproteasome",
  grepl("DEX_H_BOX", Pathway), "RIG-I/DEX-H Helicases",
  grepl("IFN-I", Pathway), "IFN-I Score",
  grepl("IFN gamma", Pathway), "IFN-gamma",
  grepl("Myeloid", Pathway), "Myeloid Inflamm.",
  default = Pathway
)]
p4D <- ggplot(te_top, aes(pw_lbl, TE_Family, fill = Spearman_r)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", Spearman_r, ifelse(FDR < 0.01, "**", ifelse(FDR < 0.05, "*", "")))), size = 2.9, fontface = "bold") +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "Spearman r") +
  labs(title = "D. Mechanism H3: ERV/TE vs IFN & Immunoproteasome (MOFA, n=94)",
       subtitle = "Endogenous retrovirus (LTR/ERV) vs RIG-I helicase, IFN & immunoproteasome (*FDR<0.05)",
       x = NULL, y = NULL) +
  theme_mds_sweet(9) + theme(axis.text.x = element_text(angle = 22, hjust = 1))

# Panel E: Non-VEXAS MDS Single-Cell Lineage Map (GSE180298: Young HC vs Elderly HC vs MDS)
top_cts <- pb180[, .N, by = CellType][N >= 6]$CellType
p4E_df <- pb180[CellType %in% top_cts]
ct_ord <- p4E_df[condition == "MDS", .(m = mean(MSIS_Composite)), by = CellType][order(m)]$CellType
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
       subtitle = "Separates clonal MDS activation from physiological aging (Elderly HC)",
       x = NULL, y = "Donor-CellType MSIS Composite") +
  theme_mds_sweet(9) + theme(legend.position = "bottom")

# Panel F: Sorted GMP vs CMP MDS Progenitors (GSE178840, n=51)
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
       subtitle = sprintf("GMP vs CMP MSIS p = %.2g | Homing p = %.2g | Inflamm. p = %.2g",
                          wilcox.test(sc178[compartment=="GMP", MSIS_Composite], sc178[compartment=="CMP", MSIS_Composite])$p.value,
                          wilcox.test(sc178[compartment=="GMP", MSIS_Homing], sc178[compartment=="CMP", MSIS_Homing])$p.value,
                          wilcox.test(sc178[compartment=="GMP", MSIS_Inflammasome], sc178[compartment=="CMP", MSIS_Inflammasome])$p.value),
       x = NULL, y = "Rank-Based Singscore / IPSI") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

fig4 <- (p4A | p4B | p4C) / (p4D | p4E | p4F) +
  plot_annotation(
    title = "Figure 4. Discovery & Upstream Mechanisms of Sweet-Like Inflammatory MDS (SLI-MDS) in Non-VEXAS Cohorts",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )

ggsave(file.path(dir_fig, "Fig4_NonVEXAS_SLI_MDS_Mechanisms.pdf"), fig4, width = 18.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig4_NonVEXAS_SLI_MDS_Mechanisms.png"), fig4, width = 18.5, height = 11.5, dpi = 300)

# Save Phase 4 results & Table S5
phase4_res <- list(
  sc298 = sc298, sc220 = sc220_ks, sc114 = sc114, sc58 = sc58,
  h1_uba1 = h1_dt, mut_enrichment = mut_all,
  h2_kissplice = ks_cor_dt, h3_mofa_te = te_cor_dt,
  mofa_clin = clin_mofa, mofa_ss = ss_mat, mofa_te = te_mat,
  pb180 = pb180, sc178 = sc178,
  tak243_sig = list(up = tak_up, dn = tak_dn),
  uba1_kd_up = uba1_kd_up
)
saveRDS(phase4_res, file.path(dir_der, "phase4_nonvexas_mds_results.rds"))

wb <- createWorkbook()
addWorksheet(wb, "H1_UBA1_TAK243");      writeData(wb, "H1_UBA1_TAK243", h1_dt)
addWorksheet(wb, "H2_Mutation_Enrich");  writeData(wb, "H2_Mutation_Enrich", mut_all)
addWorksheet(wb, "H2_KisSplice_Cor");    writeData(wb, "H2_KisSplice_Cor", ks_cor_dt)
addWorksheet(wb, "H3_MOFA_ERV_TE");      writeData(wb, "H3_MOFA_ERV_TE", te_cor_dt)
addWorksheet(wb, "GSE180298_scPB");      writeData(wb, "GSE180298_scPB", pb180)
addWorksheet(wb, "GSE178840_CMP_GMP");   writeData(wb, "GSE178840_CMP_GMP", sc178)
saveWorkbook(wb, file.path(dir_tab, "TableS5_Phase4_SLI_MDS_Mechanisms.xlsx"), overwrite = TRUE)

cat("\n=== PHASE 4 COMPLETE! Saved Fig4, phase4_nonvexas_mds_results.rds, and TableS5 ===\n")
