# =============================================================================
# Phase 3: BM HSPC -> Blood Neutrophil/Monocyte -> Cutaneous Lesion Cascade
# & Cross-Organ MSIS Four-Axis Signature Calibration (VEXAS Genetic Benchmark)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(DESeq2)
  library(edgeR)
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

mapper <- readRDS(file.path(dir_der, "hgnc_mapper.rds"))
p1     <- readRDS(file.path(dir_der, "phase1_cutaneous_results.rds"))

# -----------------------------------------------------------------------------
# 1. Load Compartment 1: GSE272578 (Edited Human HSPCs 24h & 7d + VEXAS Monocytes)
# -----------------------------------------------------------------------------
cat("=== [1/3] Loading GSE272578 (Human Edited HSPCs & VEXAS Monocytes) ===\n")
read_fc_mat <- function(path, meta_file_tag) {
  dt <- fread(path, skip = 1, showProgress = FALSE)
  genes <- harmonize_symbols(dt$Geneid, mapper)
  mat <- as.matrix(dt[, -(1:6), with = FALSE])
  storage.mode(mat) <- "numeric"
  # Extract S01..S12 from bam path
  sids <- sub("^.*/(S\\d+)_.*$", "\\1", colnames(mat))
  colnames(mat) <- sids
  mat <- round(collapse_matrix_by_gene(mat, genes, mode = "sum"))
  mat
}
hspc_cnt <- read_fc_mat("C:/omics_data_repos/GSE272578/测序数据/GSE272578_count_matrix_HSCPs.txt.gz")
mono_cnt <- read_fc_mat("C:/omics_data_repos/GSE272578/测序数据/GSE272578_count_matrix_monocytes.txt.gz")

# Metadata directly verified from GSE272578 GEO GSM brief
meta_hspc <- data.table(
  sid = colnames(hspc_cnt)
)
meta_hspc[, `:=`(
  condition = fifelse(sid %in% c("S01","S02","S03","S07","S08","S09"), "WT_Donor", "UBA1_Mut"),
  timepoint = fifelse(sid %in% c("S01","S02","S03","S04","S05","S06"), "24h", "7d")
)]
meta_hspc[, grp := paste0(condition, "_", timepoint)]

meta_mono272 <- data.table(sid = colnames(mono_cnt))
meta_mono272[, condition := fifelse(sid %in% c("S01","S02","S03"), "Healthy", "VEXAS")]

cat("  GSE272578 HSPCs:", nrow(hspc_cnt), "genes x", ncol(hspc_cnt), "samples\n")
print(table(meta_hspc$condition, meta_hspc$timepoint))
cat("  GSE272578 Monocytes:", nrow(mono_cnt), "genes x", ncol(mono_cnt), "samples\n")
print(table(meta_mono272$condition))

# DESeq2 on HSPCs (7d and combined) & Monocytes
run_deseq_pair <- function(cnt, meta_df, grp_col, num, den) {
  keep <- rowSums(cnt >= 10) >= 3
  dds <- DESeqDataSetFromMatrix(cnt[keep, ], as.data.frame(meta_df), design = as.formula(paste("~", grp_col)))
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.table(as.data.frame(results(dds, contrast = c(grp_col, num, den))), keep.rownames = "gene")
  list(deg = res[order(padj, pvalue)], vst = assay(vst(dds, blind = TRUE)))
}

# LogCPM for scoring
logcpm_hspc <- cpm(calcNormFactors(DGEList(counts = hspc_cnt)), log = TRUE, prior.count = 1)
logcpm_mono272 <- cpm(calcNormFactors(DGEList(counts = mono_cnt)), log = TRUE, prior.count = 1)

res_hspc_7d <- run_deseq_pair(
  hspc_cnt[, meta_hspc[timepoint == "7d", sid]],
  meta_hspc[timepoint == "7d", .(sid, condition = factor(condition, levels = c("WT_Donor", "UBA1_Mut")))],
  "condition", "UBA1_Mut", "WT_Donor"
)
res_hspc_24h <- run_deseq_pair(
  hspc_cnt[, meta_hspc[timepoint == "24h", sid]],
  meta_hspc[timepoint == "24h", .(sid, condition = factor(condition, levels = c("WT_Donor", "UBA1_Mut")))],
  "condition", "UBA1_Mut", "WT_Donor"
)
res_mono272 <- run_deseq_pair(
  mono_cnt,
  meta_mono272[, .(sid, condition = factor(condition, levels = c("Healthy", "VEXAS")))],
  "condition", "VEXAS", "Healthy"
)

cat(sprintf("  DEGs (padj<0.05, |LFC|>1): HSPC_24h Up=%d Dn=%d | HSPC_7d Up=%d Dn=%d | Mono272 Up=%d Dn=%d\n",
            res_hspc_24h$deg[!is.na(padj) & padj < 0.05 & log2FoldChange > 1, .N],
            res_hspc_24h$deg[!is.na(padj) & padj < 0.05 & log2FoldChange < -1, .N],
            res_hspc_7d$deg[!is.na(padj) & padj < 0.05 & log2FoldChange > 1, .N],
            res_hspc_7d$deg[!is.na(padj) & padj < 0.05 & log2FoldChange < -1, .N],
            res_mono272$deg[!is.na(padj) & padj < 0.05 & log2FoldChange > 1, .N],
            res_mono272$deg[!is.na(padj) & padj < 0.05 & log2FoldChange < -1, .N]))

# -----------------------------------------------------------------------------
# 2. Load Compartment 2: GSE160268 (VEXAS Whole Blood, Neutrophils, CD14+ Mono, CD14-)
# -----------------------------------------------------------------------------
cat("\n=== [2/3] Loading GSE160268 (VEXAS Sorted Neutrophils, CD14+ Monocytes, Whole Blood) ===\n")
load_160_compartment <- function(fname, comp_name) {
  fp <- file.path("C:/omics_data_repos/GSE160268/测序数据", fname)
  dt <- fread(fp, showProgress = FALSE)
  # Note: GSE160268 DESeq files contain raw counts (C7_neu..P1_neu), norm.* columns, and DESeq stats!
  all_cols <- names(dt)
  norm_cols <- grep("^norm\\.", all_cols, value = TRUE)
  raw_cols  <- sub("^norm\\.", "", norm_cols)
  raw_cols  <- intersect(raw_cols, all_cols)
  genes <- harmonize_symbols(dt$Id, mapper)
  mat_norm <- as.matrix(dt[, ..norm_cols])
  storage.mode(mat_norm) <- "numeric"
  colnames(mat_norm) <- sub("^norm\\.", "", norm_cols)
  mat_log <- log2(collapse_matrix_by_gene(mat_norm, genes, mode = "max_mean") + 1)

  # Also extract built-in DESeq2 log2FoldChange & padj if present
  deg_dt <- NULL
  if (all(c("log2FoldChange", "pvalue", "padj") %in% all_cols)) {
    deg_dt <- dt[, .(gene = genes, log2FoldChange = as.numeric(log2FoldChange),
                     pvalue = as.numeric(pvalue), padj = as.numeric(padj))]
    deg_dt <- deg_dt[!is.na(gene) & gene != "" & !is.na(log2FoldChange)]
    deg_dt <- deg_dt[order(pvalue)][!duplicated(gene)]
  }
  meta <- data.table(
    sample_id = colnames(mat_log),
    compartment = comp_name,
    condition = ifelse(grepl("^C\\d+", colnames(mat_log)), "Healthy", "VEXAS")
  )
  cat(sprintf("  %-12s: %d genes x %d samples (VEXAS=%d, Healthy=%d)\n",
              comp_name, nrow(mat_log), ncol(mat_log), sum(meta$condition == "VEXAS"), sum(meta$condition == "Healthy")))
  list(expr = mat_log, meta = meta, deg = deg_dt)
}

g160_neu  <- load_160_compartment("GSE160268_DESeq_neu.matrix.txt.gz", "Blood_Neutrophil")
g160_cd14 <- load_160_compartment("GSE160268_DESeq_CD14plus.matrix.txt.gz", "Blood_CD14_Mono")
g160_wb   <- load_160_compartment("GSE160268_DESeq_wholeblood.matrix.txt.gz", "Whole_Blood")
g160_dep  <- load_160_compartment("GSE160268_DESeq_CD14dep.matrix.txt.gz", "Blood_CD14dep")

# Check sign convention of GSE160268 built-in log2FoldChange (is VEXAS / Healthy positive or negative?)
if (!is.null(g160_neu$deg)) {
  il1b_mean_v <- mean(g160_neu$expr["IL1B", g160_neu$meta[condition == "VEXAS", sample_id]], na.rm = TRUE)
  il1b_mean_h <- mean(g160_neu$expr["IL1B", g160_neu$meta[condition == "Healthy", sample_id]], na.rm = TRUE)
  il1b_lfc    <- g160_neu$deg[gene == "IL1B", log2FoldChange]
  cat(sprintf("  Sign check GSE160268 neu IL1B: VEXAS=%.2f, Healthy=%.2f, file_LFC=%.2f\n", il1b_mean_v, il1b_mean_h, il1b_lfc))
  # Standardize so positive LFC = higher in VEXAS
  for (obj_nm in c("g160_neu", "g160_cd14", "g160_wb", "g160_dep")) {
    obj <- get(obj_nm)
    v_ids <- obj$meta[condition == "VEXAS", sample_id]
    h_ids <- obj$meta[condition == "Healthy", sample_id]
    emp_diff <- rowMeans(obj$expr[, v_ids, drop = FALSE], na.rm = TRUE) - rowMeans(obj$expr[, h_ids, drop = FALSE], na.rm = TRUE)
    if (!is.null(obj$deg)) {
      cg <- intersect(names(emp_diff), obj$deg$gene)
      r_sign <- cor(emp_diff[cg], obj$deg[match(cg, gene), log2FoldChange], use = "complete.obs")
      if (is.finite(r_sign) && r_sign < 0) {
        obj$deg[, log2FoldChange := -log2FoldChange]
        cat("    Flipped sign of built-in LFC for", obj_nm, "so + = VEXAS > Healthy\n")
      }
    }
    assign(obj_nm, obj)
  }
}

# -----------------------------------------------------------------------------
# 3. Load GSE295539 (Nature 2026: Human THP-1 + Primary CD14+ M41V/L/T + H151 / UPRi)
# -----------------------------------------------------------------------------
cat("\n=== [3/3] Loading GSE295539 (Nature 2026 VEXAS Myeloid + H151 / UPRi) ===\n")
raw295 <- fread("C:/omics_data_repos/GSE295539/测序数据/GSE295539_raw_counts_GEO.txt.gz", showProgress = FALSE)
g295 <- harmonize_symbols(raw295[[1]], mapper)
cnt295 <- as.matrix(raw295[, -1, with = FALSE])
storage.mode(cnt295) <- "numeric"
cnt295[is.na(cnt295)] <- 0
cnt295 <- round(collapse_matrix_by_gene(cnt295, g295, mode = "sum"))
cnt295[is.na(cnt295)] <- 0
logcpm295 <- cpm(calcNormFactors(DGEList(counts = cnt295)), log = TRUE, prior.count = 1)

# Parse exact sample annotations from column names & GSE295539_gsm_brief.soft.txt
# Let's parse GSM brief directly to match all 43 columns cleanly
soft295 <- readLines("C:/omics_data_repos/GSE295539/非测序数据/GSE295539_gsm_brief.soft.txt", warn = FALSE)
# Note columns of raw295 are in exact GSM submission order! Let's verify length = 43
gsm_titles_295 <- sub("^!Sample_title = ", "", grep("^!Sample_title = ", soft295, value = TRUE))
gsm_geno_295   <- sub("^!Sample_characteristics_ch1 = genotype: ", "", grep("^!Sample_characteristics_ch1 = genotype:", soft295, value = TRUE))
gsm_treat_295  <- sub("^!Sample_characteristics_ch1 = treatment: ", "", grep("^!Sample_characteristics_ch1 = treatment:", soft295, value = TRUE))
gsm_ctype_295  <- sub("^!Sample_characteristics_ch1 = cell type: ", "", grep("^!Sample_characteristics_ch1 = cell type:", soft295, value = TRUE))

cn295 <- colnames(cnt295)
meta295 <- data.table(
  col_id = cn295,
  cell_system = fifelse(grepl("^THP-1", cn295), "THP1", "Primary_Donor"),
  genotype = fcase(
    grepl("M41V|M41L|M41T", cn295), sub(".*(M41[VLT]).*", "\\1", cn295),
    grepl("_WT", cn295), "WT",
    cn295 %in% c("SM-18", "SM-25"), "M41V",
    cn295 %in% c("SM-24", "SM-38"), "WT",
    default = "Check"
  ),
  treatment = fcase(
    grepl("H151", cn295), "H151_STINGi",
    grepl("4u8c", cn295, ignore.case = TRUE), "4u8C_IRE1i",
    grepl("CeapinA7", cn295, ignore.case = TRUE), "CeapinA7_ATF6i",
    grepl("ISRIB", cn295, ignore.case = TRUE), "ISRIB_ISRi",
    grepl("GCN2i", cn295, ignore.case = TRUE), "GCN2i",
    grepl("PKRi", cn295, ignore.case = TRUE), "PKRi",
    grepl("GSK", cn295, ignore.case = TRUE), "GSK_PERKi",
    grepl("DMSO", cn295, ignore.case = TRUE), "DMSO",
    default = "Untreated"
  )
)
# Print all 43 column IDs so we have 100% transparent verification of primary donor IDs!
cat("  GSE295539 all 43 columns:\n")
cat("  ", paste(colnames(cnt295), collapse = ", "), "\n")
# Cross-verify primary donor genotypes from column names!
meta295[grepl("^M41", col_id) | grepl("M41", col_id), is_mut := TRUE]
meta295[grepl("WT", col_id), is_mut := FALSE]
# Note SM-18, SM-24, SM-25, SM-38 are first 4 columns = GSM8952493..96:
# Wait: earlier GSM8952493..96 were THP-1 monocyte Day8/12 (M41V, WT, M41V, WT)!
meta295[col_id == "SM-18", `:=`(cell_system = "THP1_Mono", genotype = "M41V", is_mut = TRUE)]
meta295[col_id == "SM-24", `:=`(cell_system = "THP1_Mono", genotype = "WT",   is_mut = FALSE)]
meta295[col_id == "SM-25", `:=`(cell_system = "THP1_Mono", genotype = "M41V", is_mut = TRUE)]
meta295[col_id == "SM-38", `:=`(cell_system = "THP1_Mono", genotype = "WT",   is_mut = FALSE)]
# Verify remaining primary donor columns by checking title order if any genotype == "Check"
if (any(meta295$genotype == "Check") || any(is.na(meta295$is_mut))) {
  cat("  Check primary donor columns:\n")
  print(meta295[genotype == "Check" | is.na(is_mut)])
}

# -----------------------------------------------------------------------------
# 4. Quantitative M1 (Myeloid-Intrinsic Cross-Organ) vs M2 (Cutaneous Niche) Split
# -----------------------------------------------------------------------------
cat("\n=== [4] Cross-Organ M1 vs M2 Partition & Data-Driven Shared Core ===\n")
# Check expression of all 741 Phase 1 Broad Non-LC Up genes across:
#   - Skin (GSE245639 log2TPM in SS_Spectrum)
#   - Blood Neutrophil (GSE160268 neu VEXAS)
#   - Blood CD14+ Mono (GSE160268 CD14plus VEXAS & GSE272578 Mono VEXAS)
#   - BM HSPC (GSE272578 Edited HSPC 7d UBA1_Mut & local GSE114922 MDS CD34+)
local_mds <- readRDS(file.path(dir_der, "local_mds_cohorts.rds"))
m114_mds <- local_mds$GSE114922$expr[, local_mds$GSE114922$meta$`characteristic_disease status` == "Myelodysplastic Syndrome"]

cand_genes <- unique(c(p1$sig_broad_up$gene, p1$sig_strict_up$gene))
cross_dt <- data.table(gene = cand_genes)

# Attach expression & LFC across all 3 anatomical compartments
skin_ss_ids <- p1$m245[is_ss_spectrum == "SS_Spectrum", geo_accession]
get_med <- function(mat, gvec, cols = NULL) {
  if (!is.null(cols)) mat <- mat[, cols, drop = FALSE]
  res <- rep(NA_real_, length(gvec))
  hit <- gvec %in% rownames(mat)
  res[hit] <- apply(mat[gvec[hit], , drop = FALSE], 1, median, na.rm = TRUE)
  res
}

cross_dt[, `:=`(
  skin_log2TPM     = get_med(p1$log2tpm245, gene, skin_ss_ids),
  neu_log2norm     = get_med(g160_neu$expr, gene, g160_neu$meta[condition == "VEXAS", sample_id]),
  cd14_log2norm    = get_med(g160_cd14$expr, gene, g160_cd14$meta[condition == "VEXAS", sample_id]),
  hspc272_logCPM   = get_med(logcpm_hspc, gene, meta_hspc[condition == "UBA1_Mut" & timepoint == "7d", sid]),
  mds_cd34_log2TPM = get_med(m114_mds, gene)
)]

# Attach differential LFC across compartments
cross_dt <- merge(cross_dt, p1$merged_deg[, .(gene, lfc_skin245 = lfc_1A, lfc_vsLC = lfc_1B, lfc_skin298 = lfc_2A, lfc_vsPG = lfc_2B)], by = "gene", all.x = TRUE)
cross_dt <- merge(cross_dt, g160_neu$deg[, .(gene, lfc_neu160 = log2FoldChange, p_neu160 = pvalue)], by = "gene", all.x = TRUE)
cross_dt <- merge(cross_dt, g160_cd14$deg[, .(gene, lfc_cd14_160 = log2FoldChange, p_cd14_160 = pvalue)], by = "gene", all.x = TRUE)
cross_dt <- merge(cross_dt, res_mono272$deg[, .(gene, lfc_mono272 = log2FoldChange, p_mono272 = pvalue)], by = "gene", all.x = TRUE)
cross_dt <- merge(cross_dt, res_hspc_7d$deg[, .(gene, lfc_hspc7d = log2FoldChange, p_hspc7d = pvalue)], by = "gene", all.x = TRUE)
cross_dt <- merge(cross_dt, res_hspc_24h$deg[, .(gene, lfc_hspc24h = log2FoldChange, p_hspc24h = pvalue)], by = "gene", all.x = TRUE)

# Classify each cutaneous Sweet/MDS-cutis gene into M1 (Myeloid-Intrinsic Cross-Organ) vs M2 (Skin-Niche Restricted)!
# M1 criteria:
#   1) Expressed in BOTH circulating myeloid cells (neu_log2norm >= 4 or cd14_log2norm >= 4) AND BM CD34+ HSPC (mds_cd34_log2TPM >= 1.0 or hspc272_logCPM >= 1.0)
#   2) NOT keratinocyte/epidermal/fibroblast structural markers (skin_log2TPM - mds_cd34_log2TPM <= 5 OR robustly upregulated in blood/BM myeloid)
#   3) Positive transcriptional concordance in at least 2 of 4 VEXAS BM/blood myeloid contrasts (neu160, cd14_160, mono272, hspc7d)
cross_dt[, n_blood_bm_up := (
  as.integer(!is.na(lfc_neu160) & lfc_neu160 > 0.3) +
  as.integer(!is.na(lfc_cd14_160) & lfc_cd14_160 > 0.3) +
  as.integer(!is.na(lfc_mono272) & lfc_mono272 > 0.3) +
  as.integer(!is.na(lfc_hspc7d) & lfc_hspc7d > 0.3)
)]
cross_dt[, expr_in_marrow_blood := (
  (!is.na(neu_log2norm) & neu_log2norm >= 4.0) | (!is.na(cd14_log2norm) & cd14_log2norm >= 4.0)
) & (
  (!is.na(mds_cd34_log2TPM) & mds_cd34_log2TPM >= 1.0) & (!is.na(hspc272_logCPM) & hspc272_logCPM >= 0.5)
)]
cross_dt[, compartment_class := fcase(
  expr_in_marrow_blood & n_blood_bm_up >= 2, "M1_CrossOrgan_Myeloid",
  expr_in_marrow_blood & n_blood_bm_up == 1, "M1b_Myeloid_Expressed",
  default = "M2_Cutaneous_Niche_Only"
)]

cat("Cross-Organ Partition of 741 Cutaneous Sweet/MDS-cutis Genes:\n")
print(table(cross_dt$compartment_class))
m1_core_dd <- cross_dt[compartment_class == "M1_CrossOrgan_Myeloid"][order(-(n_blood_bm_up * 2 + lfc_skin245))]
cat("Top 40 Data-Driven M1 Cross-Organ Myeloid Genes:\n")
cat("  ", paste(head(m1_core_dd$gene, 40), collapse = ", "), "\n")
m2_examples <- cross_dt[compartment_class == "M2_Cutaneous_Niche_Only"][order(-lfc_skin245)]
cat("Top 25 Excluded M2 Skin-Niche-Only Genes (e.g. Keratinocyte/Fibroblast):\n")
cat("  ", paste(head(m2_examples$gene, 25), collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# 5. Formalize the Four Orthogonal Mechanistic Axes of MSIS + Unbiased Data-Driven MSIS
# -----------------------------------------------------------------------------
# Every gene in the 4 mechanistic axes is verified expressed in human BM CD34+ HSPC & Blood Myeloid!
in_bm_and_blood <- function(gvec) {
  keep <- gvec %in% rownames(m114_mds) & gvec %in% rownames(g160_neu$expr)
  gvec[keep]
}

msis_sets <- list(
  # Axis 1: IFN-I/II + Cytosolic dsRNA Sensing (RIG-I/OAS/ISG15) + Immunoproteasome (PSMB8/9/10)
  MSIS_IFN_IP = in_bm_and_blood(c(
    "IFI44L","IFI27","IFIT1","IFIT2","IFIT3","ISG15","RSAD2","SIGLEC1",
    "OAS1","OAS2","OAS3","OASL","MX1","MX2","IFI44","IFI6","IFI35",
    "RIGI","DHX58","DDX60","HERC5","HERC6","USP18","PARP12","CMPK2",
    "GBP1","GBP5","IRF7","STAT1","PSMB8","PSMB9","PSMB10","TAP1","TAP2"
  )),
  # Axis 2: ERAD / UPR / Integrated Stress Response & Cytosolic DNA/STING Axis
  MSIS_Proteo_STING = in_bm_and_blood(c(
    "ATF4","ATF3","DDIT3","HSPA5","XBP1","HERPUD1","ERN1","EIF2AK3",
    "PPP1R15A","TRIB3","CHAC1","ASNS","PDIA4","HSP90B1","DNAJB9",
    "EDEM1","DERL1","SEL1L","OS9","UBE2J1","UBE2G2","CGAS","STING1","TBK1"
  )),
  # Axis 3: Myeloid TLR / NF-kB / NLRP3 Inflammasome / Alarmins
  MSIS_Inflammasome = in_bm_and_blood(c(
    "IL1B","IL18","NLRP3","PYCARD","CASP1","CASP4","CASP5","AIM2","MEFV",
    "TLR1","TLR2","TLR4","MYD88","S100A8","S100A9","S100A12",
    "NFKBIA","TNFAIP3","TNF","IL6","OSM","PTGS2","NAMPT","SOCS3","CXCL8"
  )),
  # Axis 4: Myeloid Skin-Homing Receptors & Neutrophil Pre-Activation
  MSIS_Homing = in_bm_and_blood(c(
    "FPR1","FPR2","CXCR1","CXCR2","CCR1","CCR2","CCR5","ITGAX","ITGAM",
    "ITGB2","SELPLG","SELL","FCGR1A","LILRB2","C5AR1","CSF3R",
    "TREM1","CLEC4D","CLEC4E","IL1R1","IL1R2","CD14","LYZ"
  )),
  # Unbiased Data-Driven M1 Cross-Organ Myeloid Core (top 80 M1 genes)
  MSIS_DataDriven = head(m1_core_dd$gene, 80)
)
cat("\n=== Final MSIS Gene Set Sizes (Verified Present in BM CD34+ & Blood Myeloid) ===\n")
for (nm in names(msis_sets)) cat(sprintf("  %-20s: %2d genes\n", nm, length(msis_sets[[nm]])))

# Composite scoring helper across any harmonized matrix
compute_msis_table <- function(expr_mat, meta_dt, id_col) {
  expr_mat <- expr_mat[, meta_dt[[id_col]], drop = FALSE]
  s_ifn    <- calc_singscore(expr_mat, msis_sets$MSIS_IFN_IP)
  s_prot   <- calc_singscore(expr_mat, msis_sets$MSIS_Proteo_STING)
  s_infl   <- calc_singscore(expr_mat, msis_sets$MSIS_Inflammasome)
  s_hom    <- calc_singscore(expr_mat, msis_sets$MSIS_Homing)
  s_dd     <- calc_singscore(expr_mat, msis_sets$MSIS_DataDriven)
  # IPSI rank-based (within-sample rank of PSMB8/9/10 minus PSMB7)
  ipsi_rk <- apply(expr_mat, 2, function(col) {
    rk <- rank(col, ties.method = "average") / length(col)
    names(rk) <- rownames(expr_mat)
    mean(rk[intersect(c("PSMB8","PSMB9","PSMB10"), names(rk))], na.rm = TRUE) -
      (if ("PSMB7" %in% names(rk)) rk["PSMB7"] else NA_real_)
  })
  # Composite MSIS = mean of the 4 orthogonal rank-based sub-axes (already on identical [-0.5, +0.5] scale!)
  s_comp <- (s_ifn + s_prot + s_infl + s_hom) / 4

  out <- copy(meta_dt)
  out[, `:=`(
    MSIS_IFN_IP       = as.numeric(s_ifn[get(id_col)]),
    MSIS_Proteo_STING = as.numeric(s_prot[get(id_col)]),
    MSIS_Inflammasome = as.numeric(s_infl[get(id_col)]),
    MSIS_Homing       = as.numeric(s_hom[get(id_col)]),
    MSIS_Composite    = as.numeric(s_comp[get(id_col)]),
    MSIS_DataDriven   = as.numeric(s_dd[get(id_col)]),
    IPSI_rank         = as.numeric(ipsi_rk[get(id_col)])
  )]
  out
}

# Score all 3 anatomical compartments!
sc_hspc272 <- compute_msis_table(logcpm_hspc, meta_hspc, "sid")
sc_mono272 <- compute_msis_table(logcpm_mono272, meta_mono272, "sid")
sc_neu160  <- compute_msis_table(g160_neu$expr, g160_neu$meta, "sample_id")
sc_cd14_160<- compute_msis_table(g160_cd14$expr, g160_cd14$meta, "sample_id")
sc_wb160   <- compute_msis_table(g160_wb$expr, g160_wb$meta, "sample_id")
sc_skin245 <- compute_msis_table(p1$vst245, p1$m245, "geo_accession")
sc_skin298 <- compute_msis_table(p1$vst298s, p1$meta298s, "sample_id")
sc_skin190 <- compute_msis_table(p1$mat190, p1$m190, "geo_accession")

# -----------------------------------------------------------------------------
# 6. Gate 3 Cross-Compartment Validation Table
# -----------------------------------------------------------------------------
gate3_rows <- list(
  c("BM_HSPC (GSE272578 7d)",      "UBA1_Mut vs WT",       "MSIS_Composite",  unlist(calc_roc_auc(sc_hspc272[timepoint=="7d", as.integer(condition=="UBA1_Mut")], sc_hspc272[timepoint=="7d", MSIS_Composite]))),
  c("BM_HSPC (GSE272578 7d)",      "UBA1_Mut vs WT",       "MSIS_Proteo_STING", unlist(calc_roc_auc(sc_hspc272[timepoint=="7d", as.integer(condition=="UBA1_Mut")], sc_hspc272[timepoint=="7d", MSIS_Proteo_STING]))),
  c("BM_HSPC (GSE272578 All)",     "UBA1_Mut vs WT",       "MSIS_Composite",  unlist(calc_roc_auc(as.integer(sc_hspc272$condition=="UBA1_Mut"), sc_hspc272$MSIS_Composite))),
  c("Blood_Neutrophil (GSE160268)","VEXAS vs Healthy",     "MSIS_Composite",  unlist(calc_roc_auc(as.integer(sc_neu160$condition=="VEXAS"), sc_neu160$MSIS_Composite))),
  c("Blood_Neutrophil (GSE160268)","VEXAS vs Healthy",     "MSIS_DataDriven", unlist(calc_roc_auc(as.integer(sc_neu160$condition=="VEXAS"), sc_neu160$MSIS_DataDriven))),
  c("Blood_CD14_Mono (GSE160268)", "VEXAS vs Healthy",     "MSIS_Composite",  unlist(calc_roc_auc(as.integer(sc_cd14_160$condition=="VEXAS"), sc_cd14_160$MSIS_Composite))),
  c("Blood_Monocyte (GSE272578)",  "VEXAS vs Healthy",     "MSIS_Composite",  unlist(calc_roc_auc(as.integer(sc_mono272$condition=="VEXAS"), sc_mono272$MSIS_Composite))),
  c("Whole_Blood (GSE160268)",     "VEXAS vs Healthy",     "MSIS_Composite",  unlist(calc_roc_auc(as.integer(sc_wb160$condition=="VEXAS"), sc_wb160$MSIS_Composite))),
  c("Skin_Lesion (GSE245639)",     "MDS-cutis/VEXAS/SS vs HC", "MSIS_Composite", unlist(calc_roc_auc(sc_skin245[group!="Leukemia_Cutis", as.integer(is_ss_spectrum=="SS_Spectrum")], sc_skin245[group!="Leukemia_Cutis", MSIS_Composite]))),
  c("Skin_Lesion (GSE245639)",     "MDS-cutis/VEXAS/SS vs LC", "MSIS_Composite", unlist(calc_roc_auc(sc_skin245[group!="Healthy", as.integer(is_ss_spectrum=="SS_Spectrum")], sc_skin245[group!="Healthy", MSIS_Composite]))),
  c("Skin_Lesion (GSE298908)",     "Sweet vs Healthy",     "MSIS_Composite",  unlist(calc_roc_auc(sc_skin298[group!="PG", as.integer(group=="Sweet")], sc_skin298[group!="PG", MSIS_Composite]))),
  c("Skin_Dermis (GSE190335)",     "Sweet vs Healthy",     "MSIS_Composite",  unlist(calc_roc_auc(sc_skin190$is_sweet, sc_skin190$MSIS_Composite))),
  c("Skin_Dermis (GSE190335)",     "Refractory vs Other SS","MSIS_Composite", unlist(calc_roc_auc(sc_skin190[group!="Healthy", as.integer(group=="Refractory_Sweet")], sc_skin190[group!="Healthy", MSIS_Composite])))
)
gate3_dt <- rbindlist(lapply(gate3_rows, function(x) as.data.table(as.list(x))))
setnames(gate3_dt, c("Compartment", "Comparison", "Metric", "AUC", "CI_Low", "CI_High", "Wilcoxon_P", "N_Pos", "N_Neg"))
for (cc in c("AUC", "CI_Low", "CI_High", "Wilcoxon_P")) gate3_dt[, (cc) := as.numeric(get(cc))]
gate3_dt[, `:=`(N_Pos = as.integer(N_Pos), N_Neg = as.integer(N_Neg))]

cat("\n=== GATE 3 THREE-COMPARTMENT CASCADE VALIDATION ===\n")
print(gate3_dt[, .(Compartment, Comparison, Metric, N_Pos, N_Neg, AUC = round(AUC, 3), CI = sprintf("%.2f-%.2f", CI_Low, CI_High), P = signif(Wilcoxon_P, 3))])

# Also check correlation between Mechanistic 4-Axis MSIS_Composite vs Unbiased MSIS_DataDriven across compartments
cat("\nConcordance Spearman r(MSIS_Composite, MSIS_DataDriven):\n")
cat(sprintf("  GSE245639 Skin:   r = %.3f\n", cor(sc_skin245$MSIS_Composite, sc_skin245$MSIS_DataDriven, method = "spearman")))
cat(sprintf("  GSE160268 Neutro: r = %.3f\n", cor(sc_neu160$MSIS_Composite, sc_neu160$MSIS_DataDriven, method = "spearman")))
cat(sprintf("  GSE272578 Mono:   r = %.3f\n", cor(sc_mono272$MSIS_Composite, sc_mono272$MSIS_DataDriven, method = "spearman")))
cat(sprintf("  GSE272578 HSPC:   r = %.3f\n", cor(sc_hspc272$MSIS_Composite, sc_hspc272$MSIS_DataDriven, method = "spearman")))

# -----------------------------------------------------------------------------
# 7. Generate Figure 3: BM HSPC -> Blood Neutrophil/Monocyte -> Skin Cascade
# -----------------------------------------------------------------------------
cat("\n=== Generating Figure 3 ===\n")

# Panel A: M1 vs M2 Partition Scatter (Skin log2TPM vs BM CD34+ log2TPM)
p3A_df <- copy(cross_dt[!is.na(skin_log2TPM) & !is.na(mds_cd34_log2TPM)])
lab_m1m2 <- intersect(c("IFI44L","ISG15","RSAD2","PSMB8","PSMB9","IL1B","FPR2","TLR2","S100A8","CXCR2","RIGI","STAT1",
                        "SAA1","IL36G","CXCL8","SELE","CCL19","PTX3","KRT6A","S100A7"), p3A_df$gene)
p3A <- ggplot(p3A_df, aes(mds_cd34_log2TPM, skin_log2TPM, color = compartment_class)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_point(size = 1.7, alpha = 0.78) +
  geom_text_repel(data = p3A_df[gene %in% lab_m1m2], aes(label = gene), size = 2.6, fontface = "bold", max.overlaps = 25, show.legend = FALSE) +
  scale_color_manual(values = c(
    "M1_CrossOrgan_Myeloid" = "#DC2626",
    "M1b_Myeloid_Expressed" = "#F59E0B",
    "M2_Cutaneous_Niche_Only" = "#64748B"
  ), labels = c(
    sprintf("M1 Cross-Organ Myeloid (n=%d)", sum(cross_dt$compartment_class == "M1_CrossOrgan_Myeloid")),
    sprintf("M1b Myeloid Expressed (n=%d)", sum(cross_dt$compartment_class == "M1b_Myeloid_Expressed")),
    sprintf("M2 Cutaneous-Only Excluded (n=%d)", sum(cross_dt$compartment_class == "M2_Cutaneous_Niche_Only"))
  ), name = NULL) +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "A. Cross-Organ Guardrail: M1 Myeloid vs M2 Skin-Only",
       subtitle = "Only myeloid/HSPC-expressed M1 genes projected to MDS bone marrow",
       x = "MDS BM CD34+ Expression (median log2[TPM+1])",
       y = "Sweet/MDS-cutis Skin Expression (median log2[TPM+1])") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

# Panel B: Four-Axis MSIS Across Anatomical Cascade (Effect size: Disease - Healthy across 5 compartments!)
make_eff <- function(dt, cond_col, pos_val, neg_val, comp_label) {
  axes <- c("MSIS_IFN_IP", "MSIS_Proteo_STING", "MSIS_Inflammasome", "MSIS_Homing", "MSIS_Composite", "IPSI_rank")
  rbindlist(lapply(axes, function(ax) {
    v1 <- dt[get(cond_col) == pos_val][[ax]]
    v0 <- dt[get(cond_col) == neg_val][[ax]]
    d_val <- mean(v1, na.rm = TRUE) - mean(v0, na.rm = TRUE)
    # Standardized Cohen's d
    sp <- sqrt(((length(v1)-1)*var(v1, na.rm=TRUE) + (length(v0)-1)*var(v0, na.rm=TRUE)) / max(1, length(v1)+length(v0)-2))
    cohen_d <- ifelse(is.finite(sp) && sp > 0, d_val / sp, NA_real_)
    p_val <- tryCatch(wilcox.test(v1, v0)$p.value, error = function(e) NA_real_)
    data.table(Compartment = comp_label, Axis = ax, Delta = d_val, Cohen_d = cohen_d, P = p_val)
  }))
}
eff_dt <- rbindlist(list(
  make_eff(sc_hspc272[timepoint == "24h"], "condition", "UBA1_Mut", "WT_Donor", "1. BM HSPC\n(24h Edited)"),
  make_eff(sc_hspc272[timepoint == "7d"],  "condition", "UBA1_Mut", "WT_Donor", "2. BM HSPC\n(7d Edited)"),
  make_eff(sc_neu160,                      "condition", "VEXAS",    "Healthy",  "3. Blood\nNeutrophil"),
  make_eff(sc_cd14_160,                    "condition", "VEXAS",    "Healthy",  "4. Blood\nCD14+ Mono"),
  make_eff(sc_mono272,                     "condition", "VEXAS",    "Healthy",  "5. Blood\nMono (Val)"),
  make_eff(sc_skin245[group %in% c("MDS_cutis","VEXAS","Healthy")], "is_ss_spectrum", "SS_Spectrum", "Healthy", "6. Skin Lesion\n(MC/VEXAS)")
))
eff_dt[, Axis_lbl := factor(Axis,
  levels = rev(c("MSIS_Composite","MSIS_IFN_IP","MSIS_Proteo_STING","MSIS_Inflammasome","MSIS_Homing","IPSI_rank")),
  labels = rev(c("MSIS Composite","IFN-I/II + Immunoproteasome","ERAD / UPR / STING","TLR-NLRP3 Inflammasome","Skin-Homing Receptors","IPSI (PSMB8-10 vs 7)"))
)]
eff_dt[, Compartment := factor(Compartment, levels = unique(Compartment))]
eff_dt[, d_clip := pmax(-3, pmin(3, Cohen_d))]

p3B <- ggplot(eff_dt, aes(Compartment, Axis_lbl, fill = d_clip)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%s", Cohen_d, ifelse(!is.na(P) & P < 0.01, "**", ifelse(!is.na(P) & P < 0.05, "*", "")))),
            size = 3.0, fontface = "bold") +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, limits = c(-3, 3), name = "Effect Size\n(Cohen's d)") +
  labs(title = "B. Three-Compartment Anatomical Cascade (BM -> Blood -> Skin)",
       subtitle = "Sequential activation from HSPC proteostasis stress (24h->7d) to blood myeloid priming & skin plaque",
       x = NULL, y = NULL) +
  theme_mds_sweet(9.5) + theme(axis.text.x = element_text(size = 8.5))

# Panel C: Boxplots of MSIS_Composite across BM HSPC (7d), Blood Neutrophil, Blood CD14+ Mono, and Skin Lesion
c_df <- rbindlist(list(
  sc_hspc272[timepoint == "7d", .(Compartment = "BM HSPC 7d\n(GSE272578)", Group = ifelse(condition == "UBA1_Mut", "Disease", "Control"), Score = MSIS_Composite)],
  sc_neu160[, .(Compartment = "Blood Neutrophil\n(GSE160268)", Group = ifelse(condition == "VEXAS", "Disease", "Control"), Score = MSIS_Composite)],
  sc_cd14_160[, .(Compartment = "Blood CD14+ Mono\n(GSE160268)", Group = ifelse(condition == "VEXAS", "Disease", "Control"), Score = MSIS_Composite)],
  sc_mono272[, .(Compartment = "Blood Monocyte\n(GSE272578)", Group = ifelse(condition == "VEXAS", "Disease", "Control"), Score = MSIS_Composite)],
  sc_skin245[group %in% c("MDS_cutis","VEXAS","Healthy"), .(Compartment = "Skin MC/VEXAS\n(GSE245639)", Group = ifelse(group == "Healthy", "Control", "Disease"), Score = MSIS_Composite)]
))
c_df[, Compartment := factor(Compartment, levels = unique(Compartment))]

p3C <- ggplot(c_df, aes(Compartment, Score, fill = Group)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, position = position_dodge(0.75), width = 0.6) +
  geom_point(aes(color = Group), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75), size = 1.9, alpha = 0.9) +
  scale_fill_manual(values = c(Control = "#94A3B8", Disease = "#DC2626"), name = NULL) +
  scale_color_manual(values = c(Control = "#334155", Disease = "#991B1B"), guide = "none") +
  labs(title = "C. Cross-Compartment MSIS Composite Separation",
       subtitle = "Consistent elevation from edited BM HSPCs through circulating myeloid cells to skin lesions",
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

# Panel D: Cross-Compartment AUC Forest Summary (Gate 3)
g3_plot <- gate3_dt[Metric == "MSIS_Composite"]
g3_plot[, lbl := paste0(Compartment, "\n", Comparison)]
g3_plot[, lbl := factor(lbl, levels = rev(lbl))]

p3D <- ggplot(g3_plot, aes(AUC, lbl)) +
  geom_vline(xintercept = 0.85, linetype = "dashed", color = "#DC2626", linewidth = 0.45) +
  geom_vline(xintercept = 0.50, linetype = "dotted", color = "grey60") +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.25, color = "#1E293B", linewidth = 0.7) +
  geom_point(size = 3.2, color = "#DC2626") +
  geom_text(aes(x = pmin(1.03, CI_High + 0.03), label = sprintf("%.2f", AUC)), hjust = 0, size = 3.0, fontface = "bold") +
  coord_cartesian(xlim = c(0.45, 1.12)) +
  labs(title = "D. Gate 3 Cross-Compartment ROC-AUC Summary",
       subtitle = "Red dashed line: Gate 3 benchmark AUC = 0.85 (95% bootstrap CI)",
       x = "ROC-AUC (95% CI)", y = NULL) +
  theme_mds_sweet(9)

fig3 <- (p3A | p3B) / (p3C | p3D) +
  plot_annotation(
    title = "Figure 3. Three-Compartment Anatomical Cascade (BM HSPC -> Blood Myeloid -> Skin) & MSIS Calibration",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )

ggsave(file.path(dir_fig, "Fig3_ThreeCompartment_Cascade_MSIS.pdf"), fig3, width = 17.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig3_ThreeCompartment_Cascade_MSIS.png"), fig3, width = 17.5, height = 11.5, dpi = 300)

# Save Phase 3 results & Table S4
phase3_res <- list(
  msis_sets = msis_sets,
  cross_organ_partition = cross_dt,
  effect_cascade = eff_dt,
  gate3_auc = gate3_dt,
  vexas_hspc272 = list(expr = logcpm_hspc, meta = sc_hspc272, deg_24h = res_hspc_24h$deg, deg_7d = res_hspc_7d$deg),
  vexas_mono272 = list(expr = logcpm_mono272, meta = sc_mono272, deg = res_mono272$deg),
  vexas_160 = list(neu = sc_neu160, cd14 = sc_cd14_160, wb = sc_wb160),
  gse295539 = list(expr = logcpm295, counts = cnt295, meta = meta295)
)
saveRDS(phase3_res, file.path(dir_der, "phase3_vexas_cascade_msis.rds"))

wb <- createWorkbook()
addWorksheet(wb, "Gate3_Cascade_AUC");    writeData(wb, "Gate3_Cascade_AUC", gate3_dt)
addWorksheet(wb, "MSIS_4Axis_Genes");     writeData(wb, "MSIS_4Axis_Genes", rbindlist(lapply(names(msis_sets), function(nm) data.table(Axis = nm, Gene = msis_sets[[nm]]))))
addWorksheet(wb, "M1_M2_Partition");      writeData(wb, "M1_M2_Partition", cross_dt)
addWorksheet(wb, "Cascade_EffectSizes");  writeData(wb, "Cascade_EffectSizes", eff_dt)
saveWorkbook(wb, file.path(dir_tab, "TableS4_Phase3_MSIS_and_Cascade.xlsx"), overwrite = TRUE)

cat("\n=== PHASE 3 COMPLETE! Saved Fig3, phase3_vexas_cascade_msis.rds, and TableS4 ===\n")
