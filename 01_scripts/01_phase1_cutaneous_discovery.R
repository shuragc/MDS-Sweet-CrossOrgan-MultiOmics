# =============================================================================
# Phase 1: Cutaneous Multi-Cohort Integration & Quadruple-Control Specificity
# Cohorts: GSE245639 (n=25), GSE298908 (n=113), GSE190335 (n=23), GSE255248 (n=95)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(DESeq2)
  library(limma)
  library(fgsea)
  library(decoupleR)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(openxlsx)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")

ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")
dir_tab <- file.path(ws, "04_tables")

cat("Building HGNC mapper...\n")
mapper <- build_hgnc_mapper()
saveRDS(mapper, file.path(dir_der, "hgnc_mapper.rds"))

# -----------------------------------------------------------------------------
# 1. Load & Harmonize GSE245639 (FFPE skin RNA-seq, n=25)
# -----------------------------------------------------------------------------
cat("\n=== [1/4] Loading GSE245639 ===\n")
m245 <- parse_geo_series_matrix_meta("C:/omics_data_repos/GSE245639/非测序数据/GSE245639_series_matrix.txt.gz")
m245[, sample_num := as.character(as.integer(sub(".*\\[(\\d+)\\].*", "\\1", title)))]
m245[, group := fcase(
  grepl("^VEXAS", title), "VEXAS",
  grepl("^MDS-cutis", title), "MDS_cutis",
  grepl("^Idiopathic sweet", title), "Idiopathic_Sweet",
  grepl("^Leukemia-cutis", title), "Leukemia_Cutis",
  grepl("^Healthy", title), "Healthy",
  default = "Other"
)]
m245[, group := factor(group, levels = c("Healthy", "Leukemia_Cutis", "Idiopathic_Sweet", "MDS_cutis", "VEXAS"))]
m245[, is_ss_spectrum := ifelse(group %in% c("VEXAS", "MDS_cutis", "Idiopathic_Sweet"), "SS_Spectrum", as.character(group))]

raw245 <- fread("C:/omics_data_repos/GSE245639/测序数据/GSE245639_gene_reads.tsv.gz", header = TRUE)
tpm245 <- fread("C:/omics_data_repos/GSE245639/测序数据/GSE245639_gene_tpm.tsv.gz", header = TRUE)

# Map gene symbols: prioritize Ensembl -> HGNC, fallback to Gene_name -> HGNC
g245_ens <- ensembl_to_hgnc(raw245$Ensembl_ID, mapper)
g245_sym <- harmonize_symbols(raw245$Gene_name, mapper)
g245_final <- ifelse(!is.na(g245_ens) & g245_ens != "", g245_ens, g245_sym)

# Match column order to m245
sample_cols_245 <- m245$sample_num
stopifnot(all(sample_cols_245 %in% names(raw245)))
cnt245_mat <- as.matrix(raw245[, ..sample_cols_245])
storage.mode(cnt245_mat) <- "numeric"
colnames(cnt245_mat) <- m245$geo_accession
cnt245_mat <- round(collapse_matrix_by_gene(cnt245_mat, g245_final, mode = "sum"))

g245_tpm_ens <- ensembl_to_hgnc(tpm245$Ensembl_ID, mapper)
g245_tpm_sym <- harmonize_symbols(tpm245$Gene_name, mapper)
g245_tpm_final <- ifelse(!is.na(g245_tpm_ens) & g245_tpm_ens != "", g245_tpm_ens, g245_tpm_sym)
tpm245_mat <- as.matrix(tpm245[, ..sample_cols_245])
storage.mode(tpm245_mat) <- "numeric"
colnames(tpm245_mat) <- m245$geo_accession
tpm245_mat <- collapse_matrix_by_gene(tpm245_mat, g245_tpm_final, mode = "sum")
log2tpm245 <- log2(tpm245_mat + 1)

cat("GSE245639 harmonized:", nrow(cnt245_mat), "genes x", ncol(cnt245_mat), "samples\n")
print(table(m245$group))

# -----------------------------------------------------------------------------
# 2. Load & Harmonize GSE298908 (Skin RNA-seq, n=113: 45 SS, 58 PG, 10 HC)
# -----------------------------------------------------------------------------
cat("\n=== [2/4] Loading GSE298908 ===\n")
m298s <- parse_geo_series_matrix_meta("C:/omics_data_repos/GSE298908/非测序数据/GSE298908_series_matrix.txt.gz")
raw298s <- fread("C:/omics_data_repos/GSE298908/测序数据/GSE298908_counts_ddsHTSseq_NN_PG_SS.txt.gz")
gene298s <- harmonize_symbols(raw298s[[1]], mapper)
cnt298s_raw <- as.matrix(raw298s[, -1, with = FALSE])
storage.mode(cnt298s_raw) <- "numeric"

# Match column names like X2393.XX.108_.Sweet_s_syndrome._TotalReads -> 2393-XX-108
col_lib <- sub("^X", "", colnames(cnt298s_raw))
col_lib <- sub("_\\..*$", "", col_lib)
col_lib <- gsub("\\.", "-", col_lib)
col_grp <- fcase(
  grepl("Sweet_s_syndrome", colnames(cnt298s_raw)), "Sweet",
  grepl("Pyoderma_Gangrenosum", colnames(cnt298s_raw)), "PG",
  grepl("Healthy|Normal|_\\.NN\\._", colnames(cnt298s_raw)), "Healthy",
  default = "Other"
)
meta298s <- data.table(
  col_id = colnames(cnt298s_raw),
  lib_id = col_lib,
  group = factor(col_grp, levels = c("Healthy", "PG", "Sweet"))
)
meta298s <- merge(meta298s, m298s[, .(geo_accession, lib_id = title, geo_treat = char_treatment)], by = "lib_id", all.x = TRUE, sort = FALSE)
# Ensure exact column order
meta298s <- meta298s[match(colnames(cnt298s_raw), col_id)]
stopifnot(all(!is.na(meta298s$group)))
colnames(cnt298s_raw) <- ifelse(!is.na(meta298s$geo_accession), meta298s$geo_accession, meta298s$lib_id)
meta298s[, sample_id := colnames(cnt298s_raw)]

cnt298s_mat <- round(collapse_matrix_by_gene(cnt298s_raw, gene298s, mode = "sum"))
cat("GSE298908 harmonized:", nrow(cnt298s_mat), "genes x", ncol(cnt298s_mat), "samples\n")
print(table(meta298s$group))

# -----------------------------------------------------------------------------
# 3. Load & Harmonize GSE190335 (LCM Dermis Microarray, n=23)
# -----------------------------------------------------------------------------
cat("\n=== [3/4] Loading GSE190335 ===\n")
m190 <- parse_geo_series_matrix_meta("C:/omics_data_repos/GSE190335/测序数据/GSE190335_series_matrix.txt.gz")
m190[, group := fcase(
  grepl("^Refractory Sweet", title), "Refractory_Sweet",
  grepl("^Other Sweet", title), "Other_Sweet",
  grepl("^Healthy", title), "Healthy",
  default = "Other"
)]
m190[, group := factor(group, levels = c("Healthy", "Other_Sweet", "Refractory_Sweet"))]
m190[, is_sweet := ifelse(group == "Healthy", 0L, 1L)]

con <- gzfile("C:/omics_data_repos/GSE190335/测序数据/GSE190335_series_matrix.txt.gz", "rt")
l190 <- readLines(con, warn = FALSE); close(con)
b190 <- which(grepl("^!series_matrix_table_begin", l190))[1]
e190 <- which(grepl("^!series_matrix_table_end", l190))[1]
dt190 <- fread(text = paste(l190[(b190 + 1):(e190 - 1)], collapse = "\n"))
probes190 <- dt190$ID_REF
mat190_probe <- as.matrix(dt190[, -1, with = FALSE])
storage.mode(mat190_probe) <- "numeric"
rownames(mat190_probe) <- probes190

# Map probes using local GPL23126_annotation.tsv.gz
gpl23 <- fread("C:/omics_data_repos/GPL23126/非测序数据/CLL遗传转录组_2026-12-05/data/annotations/GPL23126_annotation.tsv.gz",
               select = c("ID", "gene_assignment"), showProgress = FALSE)
# Extract primary gene symbol (second field between //)
extract_gpl_sym <- function(x) {
  out <- rep(NA_character_, length(x))
  ok <- !is.na(x) & x != "---" & grepl("//", x, fixed = TRUE)
  first_entry <- sub(" ///.*$", "", x[ok])
  parts <- strsplit(first_entry, " // ", fixed = TRUE)
  syms <- vapply(parts, function(p) if (length(p) >= 2) trimws(p[2]) else NA_character_, character(1))
  syms[syms == "---" | syms == ""] <- NA_character_
  out[ok] <- syms
  out
}
gpl23[, symbol_raw := extract_gpl_sym(gene_assignment)]
gpl23[, symbol := harmonize_symbols(symbol_raw, mapper)]
gpl23 <- gpl23[!is.na(symbol) & symbol != "" & (symbol %in% mapper$official_set)]
p2g <- setNames(gpl23$symbol, gpl23$ID)

sym190 <- unname(p2g[rownames(mat190_probe)])
mat190 <- collapse_matrix_by_gene(mat190_probe, sym190, mode = "max_mean")
mat190 <- mat190[, m190$geo_accession, drop = FALSE]
cat("GSE190335 harmonized:", nrow(mat190), "genes x", ncol(mat190), "samples\n")
print(table(m190$group))

# -----------------------------------------------------------------------------
# 4. Load & Harmonize GSE255248 (Pan-Inflammatory Skin NanoString, n=95)
# -----------------------------------------------------------------------------
cat("\n=== [4/4] Loading GSE255248 ===\n")
m255 <- parse_geo_series_matrix_meta("C:/omics_data_repos/GSE255248/非测序数据/GSE255248_series_matrix.txt.gz")
con2 <- gzfile("C:/omics_data_repos/GSE255248/非测序数据/GSE255248_series_matrix.txt.gz", "rt")
l255 <- readLines(con2, warn = FALSE); close(con2)
b255 <- which(grepl("^!series_matrix_table_begin", l255))[1]
e255 <- which(grepl("^!series_matrix_table_end", l255))[1]
dt255 <- fread(text = paste(l255[(b255 + 1):(e255 - 1)], collapse = "\n"))
sym255 <- harmonize_symbols(dt255$ID_REF, mapper)
mat255_raw <- as.matrix(dt255[, -1, with = FALSE])
storage.mode(mat255_raw) <- "numeric"
mat255 <- collapse_matrix_by_gene(mat255_raw, sym255, mode = "max_mean")
mat255 <- mat255[, m255$geo_accession, drop = FALSE]
cat("GSE255248 harmonized:", nrow(mat255), "genes x", ncol(mat255), "samples\n")
print(table(m255$char_condition))

# -----------------------------------------------------------------------------
# 5. Quadruple Orthogonal Differential Expression (DESeq2)
# -----------------------------------------------------------------------------
cat("\n=== Running DESeq2 Orthogonal Contrasts ===\n")
# 5A. GSE245639
keep245 <- rowSums(cnt245_mat >= 10) >= 4
dds245_grp <- DESeqDataSetFromMatrix(
  countData = cnt245_mat[keep245, ],
  colData = as.data.frame(m245[, .(geo_accession, group, is_ss_spectrum)]),
  design = ~ group
)
dds245_grp <- DESeq(dds245_grp, quiet = TRUE)
vst245 <- assay(vst(dds245_grp, blind = TRUE))

# Contrasts via numeric contrast vectors on group levels:
# levels: Healthy, Leukemia_Cutis, Idiopathic_Sweet, MDS_cutis, VEXAS
get_res_dt <- function(dds, contrast_arg, label) {
  r <- results(dds, contrast = contrast_arg, independentFiltering = TRUE)
  dt <- as.data.table(as.data.frame(r), keep.rownames = "gene")
  dt[, contrast := label]
  dt[order(padj, pvalue)]
}

# 1A: Mean(VEXAS, MDS_cutis, Idiopathic_Sweet) vs Healthy
dds245_spec <- DESeqDataSetFromMatrix(
  countData = cnt245_mat[keep245, ],
  colData = as.data.frame(m245[, .(geo_accession, is_ss_spectrum = factor(is_ss_spectrum, levels = c("Healthy", "Leukemia_Cutis", "SS_Spectrum")))]),
  design = ~ is_ss_spectrum
)
dds245_spec <- DESeq(dds245_spec, quiet = TRUE)
deg_1A_SSspec_vs_HC <- get_res_dt(dds245_spec, c("is_ss_spectrum", "SS_Spectrum", "Healthy"), "1A_SSspec_vs_HC")
deg_1B_SSspec_vs_LC <- get_res_dt(dds245_spec, c("is_ss_spectrum", "SS_Spectrum", "Leukemia_Cutis"), "1B_SSspec_vs_LC")

# 1C: Clonal (MDS_cutis + VEXAS) vs Idiopathic_Sweet
m245_clonal <- copy(m245)
m245_clonal[, clonal_grp := fcase(
  group %in% c("MDS_cutis", "VEXAS"), "Clonal_Myeloid_Skin",
  group == "Idiopathic_Sweet", "Idiopathic_Sweet",
  default = as.character(group)
)]
dds245_clon <- DESeqDataSetFromMatrix(
  countData = cnt245_mat[keep245, ],
  colData = as.data.frame(m245_clonal[, .(geo_accession, clonal_grp = factor(clonal_grp))]),
  design = ~ clonal_grp
)
dds245_clon <- DESeq(dds245_clon, quiet = TRUE)
deg_1C_Clonal_vs_Idio <- get_res_dt(dds245_clon, c("clonal_grp", "Clonal_Myeloid_Skin", "Idiopathic_Sweet"), "1C_Clonal_vs_Idiopathic")

# 1D: MDS_cutis vs VEXAS, MDS_cutis vs HC, VEXAS vs HC, LC vs HC (for convergence check!)
deg_1D_MC_vs_VEXAS <- get_res_dt(dds245_grp, c("group", "MDS_cutis", "VEXAS"), "1D_MC_vs_VEXAS")
deg_MC_vs_HC       <- get_res_dt(dds245_grp, c("group", "MDS_cutis", "Healthy"), "MC_vs_HC")
deg_VEXAS_vs_HC    <- get_res_dt(dds245_grp, c("group", "VEXAS", "Healthy"), "VEXAS_vs_HC")
deg_Idio_vs_HC     <- get_res_dt(dds245_grp, c("group", "Idiopathic_Sweet", "Healthy"), "IdioSS_vs_HC")
deg_LC_vs_HC       <- get_res_dt(dds245_grp, c("group", "Leukemia_Cutis", "Healthy"), "LC_vs_HC")

# Convergence correlation: MDS-cutis vs VEXAS vs IdioSS vs LC (all vs HC)
conv_dt <- Reduce(function(x, y) merge(x, y, by = "gene"), list(
  deg_MC_vs_HC[, .(gene, lfc_MC = log2FoldChange)],
  deg_VEXAS_vs_HC[, .(gene, lfc_VEXAS = log2FoldChange)],
  deg_Idio_vs_HC[, .(gene, lfc_Idio = log2FoldChange)],
  deg_LC_vs_HC[, .(gene, lfc_LC = log2FoldChange)]
))
conv_dt <- conv_dt[complete.cases(conv_dt)]
cat(sprintf("Genome-wide log2FC Spearman r (vs HC, n=%d genes):\n", nrow(conv_dt)))
cat(sprintf("  MDS_cutis vs VEXAS:  r = %.3f\n", cor(conv_dt$lfc_MC, conv_dt$lfc_VEXAS, method = "spearman")))
cat(sprintf("  MDS_cutis vs IdioSS: r = %.3f\n", cor(conv_dt$lfc_MC, conv_dt$lfc_Idio, method = "spearman")))
cat(sprintf("  VEXAS     vs IdioSS: r = %.3f\n", cor(conv_dt$lfc_VEXAS, conv_dt$lfc_Idio, method = "spearman")))
cat(sprintf("  MDS_cutis vs LC:     r = %.3f\n", cor(conv_dt$lfc_MC, conv_dt$lfc_LC, method = "spearman")))
cat(sprintf("  DEGs MDS_cutis vs VEXAS (padj<0.05 & |LFC|>1): %d\n",
            deg_1D_MC_vs_VEXAS[!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1, .N]))

# 5B. GSE298908 (n=113: 45 SS vs 58 PG vs 10 HC)
keep298s <- rowSums(cnt298s_mat >= 10) >= 8
dds298s <- DESeqDataSetFromMatrix(
  countData = cnt298s_mat[keep298s, ],
  colData = as.data.frame(meta298s[, .(sample_id, group)]),
  design = ~ group
)
dds298s <- DESeq(dds298s, quiet = TRUE)
vst298s <- assay(vst(dds298s, blind = TRUE))

deg_2A_SS_vs_HC <- get_res_dt(dds298s, c("group", "Sweet", "Healthy"), "2A_SS_vs_HC")
deg_2B_SS_vs_PG <- get_res_dt(dds298s, c("group", "Sweet", "PG"), "2B_SS_vs_PG")

cat("\n=== DEG Counts Summary (padj < 0.05 & |log2FC| > 1) ===\n")
for (d in list(deg_1A_SSspec_vs_HC, deg_1B_SSspec_vs_LC, deg_1C_Clonal_vs_Idio, deg_1D_MC_vs_VEXAS, deg_2A_SS_vs_HC, deg_2B_SS_vs_PG)) {
  up <- d[!is.na(padj) & padj < 0.05 & log2FoldChange > 1, .N]
  dn <- d[!is.na(padj) & padj < 0.05 & log2FoldChange < -1, .N]
  cat(sprintf("  %-26s Up=%4d  Down=%4d\n", d$contrast[1], up, dn))
}

# -----------------------------------------------------------------------------
# 6. Define Specificity-Filtered Cutaneous Signatures
# -----------------------------------------------------------------------------
merged_deg <- Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE), list(
  deg_1A_SSspec_vs_HC[, .(gene, lfc_1A = log2FoldChange, padj_1A = padj, stat_1A = stat)],
  deg_1B_SSspec_vs_LC[, .(gene, lfc_1B = log2FoldChange, padj_1B = padj, pval_1B = pvalue, stat_1B = stat)],
  deg_1C_Clonal_vs_Idio[, .(gene, lfc_1C = log2FoldChange, padj_1C = padj, pval_1C = pvalue)],
  deg_2A_SS_vs_HC[, .(gene, lfc_2A = log2FoldChange, padj_2A = padj, stat_2A = stat)],
  deg_2B_SS_vs_PG[, .(gene, lfc_2B = log2FoldChange, padj_2B = padj, pval_2B = pvalue, stat_2B = stat)]
))

# Tier-A: Strict Quadruple-Filtered Sweet/MDS-cutis Specific Up (beats HC in both, beats LC, beats PG!)
sig_strict_up <- merged_deg[
  !is.na(padj_1A) & padj_1A < 0.05 & lfc_1A > 1.0 &
  !is.na(padj_2A) & padj_2A < 0.05 & lfc_2A > 1.0 &
  !is.na(lfc_1B)  & lfc_1B  > 0.5  & pval_1B < 0.05 &
  !is.na(lfc_2B)  & lfc_2B  > 0.3  & padj_2B < 0.05
][order(-(lfc_1A + lfc_2A + lfc_1B + lfc_2B))]

# Tier-B: Broad Cross-Cohort Sweet/MDS-cutis Shared Up (non-LC-proliferative; for Phase 2 scRNA cell-of-origin deconvolution)
sig_broad_up <- merged_deg[
  !is.na(padj_1A) & padj_1A < 0.05 & lfc_1A > 1.0 &
  !is.na(padj_2A) & padj_2A < 0.05 & lfc_2A > 1.0 &
  (is.na(lfc_1B) | lfc_1B > 0)
][order(-(lfc_1A + lfc_2A))]

# Tier-C: Strict Down signature
sig_strict_dn <- merged_deg[
  !is.na(padj_1A) & padj_1A < 0.05 & lfc_1A < -1.0 &
  !is.na(padj_2A) & padj_2A < 0.05 & lfc_2A < -1.0 &
  !is.na(lfc_2B)  & lfc_2B  < -0.3 & padj_2B < 0.05
][order(lfc_1A + lfc_2A)]

cat(sprintf("\nQuadruple-filtered Strict Up genes: %d\n", nrow(sig_strict_up)))
cat("Top 35 Strict Up:", paste(head(sig_strict_up$gene, 35), collapse = ", "), "\n")
cat(sprintf("Broad Shared non-LC Up genes: %d\n", nrow(sig_broad_up)))
cat(sprintf("Strict Down genes: %d\n", nrow(sig_strict_dn)))

# Check canonical Sweet / VEXAS benchmark genes in merged_deg
bench_genes <- c("CXCL10","CXCL9","GBP1","GBP5","IFIT2","IRF7","IFI44L","IFI27","IFIT1","ISG15","RSAD2","SIGLEC1",
                 "PSMB8","PSMB9","PSMB10","PSMB7","CXCL8","IL1B","IL36G","IL36A","IL36RN","SAA1","FPR2","TLR1","TLR2",
                 "ITGAX","GZMB","CCL8","S100A8","S100A9","ELANE","NLRP3","UBA1","CGAS","STING1")
cat("\n=== Benchmark Genes Across 4 Contrasts ===\n")
print(merged_deg[gene %in% bench_genes, .(
  gene,
  lfc_1A = round(lfc_1A, 2), padj_1A = signif(padj_1A, 2),
  lfc_1B_vsLC = round(lfc_1B, 2), p1B = signif(pval_1B, 2),
  lfc_2A = round(lfc_2A, 2),
  lfc_2B_vsPG = round(lfc_2B, 2), padj_2B = signif(padj_2B, 2)
)][order(-lfc_2B_vsPG)])

# -----------------------------------------------------------------------------
# 7. Pathway (Hallmark fgsea + PROGENy) & TF Activity (CollecTRI via decoupleR)
# -----------------------------------------------------------------------------
cat("\n=== Running Pathway (fgsea + PROGENy) and TF Activity (CollecTRI) ===\n")
read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  res <- lapply(lines, function(l) {
    p <- strsplit(l, "\t", fixed = TRUE)[[1]]
    harmonize_symbols(p[-c(1, 2)], mapper)
  })
  names(res) <- vapply(lines, function(l) strsplit(l, "\t", fixed = TRUE)[[1]][1], character(1))
  res
}
hallmark <- read_gmt("C:/omics_data_repos/MSigDB_2025.1.Hs/非测序数据/h.all.v2025.1.Hs.symbols.gmt")

run_fgsea_contrast <- function(deg_dt, label) {
  d <- deg_dt[!is.na(stat) & is.finite(stat)]
  ranks <- setNames(d$stat, d$gene)
  ranks <- ranks[!duplicated(names(ranks))]
  set.seed(42)
  fg <- fgseaMultilevel(pathways = hallmark, stats = ranks, minSize = 10, maxSize = 500)
  fg[, contrast := label]
  fg[order(padj, -abs(NES))]
}
fg_1A <- run_fgsea_contrast(deg_1A_SSspec_vs_HC, "SS_Spectrum_vs_HC")
fg_1B <- run_fgsea_contrast(deg_1B_SSspec_vs_LC, "SS_Spectrum_vs_LC")
fg_1C <- run_fgsea_contrast(deg_1C_Clonal_vs_Idio, "Clonal_vs_Idiopathic")
fg_2A <- run_fgsea_contrast(deg_2A_SS_vs_HC, "Sweet_vs_HC_GSE298908")
fg_2B <- run_fgsea_contrast(deg_2B_SS_vs_PG, "Sweet_vs_PG_GSE298908")
fg_all <- rbindlist(list(fg_1A, fg_1B, fg_1C, fg_2A, fg_2B))

cat("Top Hallmark enriched in SS_Spectrum_vs_LC:\n")
print(fg_1B[padj < 0.05, .(pathway, NES = round(NES, 2), padj = signif(padj, 2))][1:12])
cat("Top Hallmark enriched in Sweet_vs_PG (GSE298908):\n")
print(fg_2B[padj < 0.05, .(pathway, NES = round(NES, 2), padj = signif(padj, 2))][1:12])

# PROGENy & CollecTRI on GSE245639 vst & GSE298908 vst
progeny_net <- fread("C:/omics_data_repos/PROGENy/非测序数据/PROGENy_top500_weights.csv")
if ("gene" %in% names(progeny_net)) setnames(progeny_net, c("pathway", "gene", "weight"), c("source", "target", "weight"), skip_absent = TRUE)
progeny_net[, target := harmonize_symbols(target, mapper)]
progeny_net <- progeny_net[, .(weight = mean(weight)), by = .(source, target)]

collectri_net <- as.data.table(readRDS("C:/omics_data_repos/CollecTRI/非测序数据/collectri_human_net.rds"))
collectri_net[, target := harmonize_symbols(target, mapper)]
collectri_net <- collectri_net[, .(mor = mean(mor)), by = .(source, target)]

prog_245 <- as.data.table(run_mlm(mat = vst245, net = progeny_net, .source = "source", .target = "target", .mor = "weight", minsize = 5))
prog_298 <- as.data.table(run_mlm(mat = vst298s, net = progeny_net, .source = "source", .target = "target", .mor = "weight", minsize = 5))
tf_245   <- as.data.table(run_ulm(mat = vst245, net = collectri_net, .source = "source", .target = "target", .mor = "mor", minsize = 5))
tf_298   <- as.data.table(run_ulm(mat = vst298s, net = collectri_net, .source = "source", .target = "target", .mor = "mor", minsize = 5))

# -----------------------------------------------------------------------------
# 8. Anchor Indices (IPSI, IFN-I-6) & External Cross-Platform Validation (Gate 1!)
# -----------------------------------------------------------------------------
cat("\n=== Computing IPSI, IFN-I-6, and Core Signature Validation (Gate 1) ===\n")
ifn6_genes <- c("IFI44L", "IFI27", "IFIT1", "ISG15", "RSAD2", "SIGLEC1")
ip_up <- c("PSMB8", "PSMB9", "PSMB10")
ip_dn <- c("PSMB7")

score_cohort <- function(expr_mat, meta_dt, id_col, strict_genes, broad_genes) {
  expr_mat <- expr_mat[, meta_dt[[id_col]], drop = FALSE]
  s_strict <- calc_singscore(expr_mat, up_genes = strict_genes)
  s_broad  <- calc_singscore(expr_mat, up_genes = broad_genes)
  s_ifn6   <- calc_singscore(expr_mat, up_genes = ifn6_genes)

  # IPSI: rank-based (platform-invariant) AND z-score based
  get_gene_z <- function(g) {
    if (g %in% rownames(expr_mat)) as.numeric(scale(expr_mat[g, ])) else rep(NA_real_, ncol(expr_mat))
  }
  ipsi_z <- rowMeans(cbind(get_gene_z("PSMB8"), get_gene_z("PSMB9"), get_gene_z("PSMB10")), na.rm = TRUE) - get_gene_z("PSMB7")
  # Rank-based IPSI (within sample quantile in [0,1])
  ipsi_rk <- apply(expr_mat, 2, function(col) {
    rk <- rank(col, ties.method = "average") / length(col)
    names(rk) <- rownames(expr_mat)
    up_v <- mean(rk[intersect(ip_up, names(rk))], na.rm = TRUE)
    dn_v <- if ("PSMB7" %in% names(rk)) rk["PSMB7"] else NA_real_
    up_v - dn_v
  })

  out <- copy(meta_dt)
  out[, `:=`(
    Skin_Strict_Score = as.numeric(s_strict[get(id_col)]),
    Skin_Broad_Score  = as.numeric(s_broad[get(id_col)]),
    IFN6_Score        = as.numeric(s_ifn6[get(id_col)]),
    IPSI_z            = as.numeric(ipsi_z),
    IPSI_rank         = as.numeric(ipsi_rk)
  )]
  out
}

sc_245 <- score_cohort(vst245, m245, "geo_accession", sig_strict_up$gene, sig_broad_up$gene)
sc_298 <- score_cohort(vst298s, meta298s, "sample_id", sig_strict_up$gene, sig_broad_up$gene)
sc_190 <- score_cohort(mat190, m190, "geo_accession", sig_strict_up$gene, sig_broad_up$gene)
sc_255 <- score_cohort(mat255, m255, "geo_accession", sig_strict_up$gene, sig_broad_up$gene)

# Validation AUC Table (Gate 1 checks)
val_rows <- list(
  c("GSE245639", "SS_Spectrum vs Healthy",    unlist(calc_roc_auc(sc_245[group != "Leukemia_Cutis", as.integer(is_ss_spectrum == "SS_Spectrum")], sc_245[group != "Leukemia_Cutis", Skin_Strict_Score]))),
  c("GSE245639", "SS_Spectrum vs Leukemia_Cutis", unlist(calc_roc_auc(sc_245[group != "Healthy", as.integer(is_ss_spectrum == "SS_Spectrum")], sc_245[group != "Healthy", Skin_Strict_Score]))),
  c("GSE298908", "Sweet vs Healthy",          unlist(calc_roc_auc(sc_298[group != "PG", as.integer(group == "Sweet")], sc_298[group != "PG", Skin_Strict_Score]))),
  c("GSE298908", "Sweet vs PG",               unlist(calc_roc_auc(sc_298[group != "Healthy", as.integer(group == "Sweet")], sc_298[group != "Healthy", Skin_Strict_Score]))),
  c("GSE190335", "Sweet (LCM Dermis) vs HC",  unlist(calc_roc_auc(sc_190$is_sweet, sc_190$Skin_Strict_Score))),
  c("GSE190335", "Sweet (LCM Dermis) vs HC (IFN6)", unlist(calc_roc_auc(sc_190$is_sweet, sc_190$IFN6_Score))),
  c("GSE190335", "Sweet (LCM Dermis) vs HC (IPSI)", unlist(calc_roc_auc(sc_190$is_sweet, sc_190$IPSI_rank))),
  c("GSE190335", "Refractory vs Other Sweet", unlist(calc_roc_auc(sc_190[group != "Healthy", as.integer(group == "Refractory_Sweet")], sc_190[group != "Healthy", Skin_Strict_Score]))),
  c("GSE255248", "Neutrophilic Derm vs HC",   unlist(calc_roc_auc(sc_255[char_condition %in% c("Neutrophilic Dermatosis", "Healthy Donor"), as.integer(char_condition == "Neutrophilic Dermatosis")], sc_255[char_condition %in% c("Neutrophilic Dermatosis", "Healthy Donor"), Skin_Strict_Score]))),
  c("GSE255248", "Neutrophilic Derm vs AD+Pso+LP", unlist(calc_roc_auc(sc_255[char_condition %in% c("Neutrophilic Dermatosis", "Atopic Dermatitis", "Psoriasis", "Lichen Planus"), as.integer(char_condition == "Neutrophilic Dermatosis")], sc_255[char_condition %in% c("Neutrophilic Dermatosis", "Atopic Dermatitis", "Psoriasis", "Lichen Planus"), Skin_Strict_Score])))
)
val_dt <- rbindlist(lapply(val_rows, function(x) as.data.table(as.list(x))))
setnames(val_dt, c("Cohort", "Comparison", "AUC", "CI_Low", "CI_High", "Wilcoxon_P", "N_Pos", "N_Neg"))
for (cc in c("AUC", "CI_Low", "CI_High", "Wilcoxon_P")) val_dt[, (cc) := as.numeric(get(cc))]
val_dt[, `:=`(N_Pos = as.integer(N_Pos), N_Neg = as.integer(N_Neg))]
cat("\n=== GATE 1 VALIDATION SUMMARY ===\n")
print(val_dt[, .(Cohort, Comparison, N_Pos, N_Neg, AUC = round(AUC, 3), CI = sprintf("%.3f-%.3f", CI_Low, CI_High), P = signif(Wilcoxon_P, 3))])

# Also check Sweet sub-clustering inside GSE298908 (n=45 Sweet)
ss45_ids <- sc_298[group == "Sweet", sample_id]
ss45_ifn <- sc_298[group == "Sweet", .(sample_id, Skin_Strict_Score, IFN6_Score, IPSI_rank)]
cat(sprintf("\nGSE298908 within Sweet (n=45): Spearman r(IFN6, IPSI_rank) = %.3f (p = %.2e)\n",
            cor(ss45_ifn$IFN6_Score, ss45_ifn$IPSI_rank, method = "spearman"),
            cor.test(ss45_ifn$IFN6_Score, ss45_ifn$IPSI_rank, method = "spearman")$p.value))

# -----------------------------------------------------------------------------
# 9. Publication-Grade Figure 1 (Multi-Panel)
# -----------------------------------------------------------------------------
cat("\n=== Generating Figure 1 ===\n")
pal_245 <- c(Healthy = "#64748B", Leukemia_Cutis = "#9333EA", Idiopathic_Sweet = "#F59E0B", MDS_cutis = "#EA580C", VEXAS = "#DC2626")
pal_298 <- c(Healthy = "#64748B", PG = "#2563EB", Sweet = "#DC2626")

# Panel A: PCA of GSE245639 top 1000 variable genes
rv245 <- apply(vst245, 1, var)
pca245 <- prcomp(t(vst245[order(rv245, decreasing = TRUE)[1:1000], ]), scale. = TRUE)
pvar <- round(100 * summary(pca245)$importance[2, 1:2], 1)
pca_df <- cbind(sc_245, PC1 = pca245$x[, 1], PC2 = pca245$x[, 2])

p1A <- ggplot(pca_df, aes(PC1, PC2, color = group)) +
  geom_point(size = 3.2, alpha = 0.9) +
  stat_ellipse(data = pca_df[group != "MDS_cutis"], level = 0.68, linetype = "dashed", linewidth = 0.5, show.legend = FALSE) +
  scale_color_manual(values = pal_245, name = "Cutaneous Diagnosis") +
  labs(title = "A. Skin Transcriptome Topology (GSE245639, n=25)",
       subtitle = sprintf("MDS-cutis vs VEXAS genome-wide LFC r = %.2f (vs LC r = %.2f)",
                          cor(conv_dt$lfc_MC, conv_dt$lfc_VEXAS, method = "spearman"),
                          cor(conv_dt$lfc_MC, conv_dt$lfc_LC, method = "spearman")),
       x = sprintf("PC1 (%.1f%%)", pvar[1]), y = sprintf("PC2 (%.1f%%)", pvar[2])) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_mds_sweet(10) + theme(legend.position = "bottom", legend.title = element_blank())

# Panel B: Quadrant Scatter (Sweet vs PG in GSE298908 vs SS-spectrum vs LC in GSE245639)
quad_df <- merged_deg[!is.na(lfc_1B) & !is.na(lfc_2B) & !is.na(padj_1A) & !is.na(padj_2A)]
quad_df[, status := fcase(
  gene %in% sig_strict_up$gene, "Quadruple-Filtered Core",
  padj_1A < 0.05 & lfc_1A > 1 & padj_2A < 0.05 & lfc_2A > 1, "Shared vs HC Only",
  default = "Background"
)]
lab_genes <- intersect(c("CXCL10","CXCL9","GBP5","GBP1","IFIT2","IRF7","ISG15","RSAD2","IFI44L","PSMB8","PSMB9","PSMB10","CCL8","GZMB","IL1B","CXCL8","FPR2","TLR2","ITGAX","STAT1"),
                       quad_df[status != "Background", gene])

p1B <- ggplot(quad_df[order(status == "Quadruple-Filtered Core")], aes(lfc_2B, lfc_1B, color = status)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0.3, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_point(aes(size = status, alpha = status)) +
  geom_text_repel(data = quad_df[gene %in% lab_genes], aes(label = gene),
                  size = 2.7, fontface = "bold", max.overlaps = 25, box.padding = 0.3, show.legend = FALSE) +
  scale_color_manual(values = c("Background" = "#CBD5E1", "Shared vs HC Only" = "#60A5FA", "Quadruple-Filtered Core" = "#DC2626"), name = NULL) +
  scale_size_manual(values = c("Background" = 0.7, "Shared vs HC Only" = 1.3, "Quadruple-Filtered Core" = 2.0), guide = "none") +
  scale_alpha_manual(values = c("Background" = 0.35, "Shared vs HC Only" = 0.65, "Quadruple-Filtered Core" = 0.95), guide = "none") +
  coord_cartesian(xlim = c(-4, 5), ylim = c(-5, 7)) +
  labs(title = sprintf("B. Dual Specificity Filter (Core = %d genes)", nrow(sig_strict_up)),
       subtitle = "Upper-right: Sweet-enriched vs PG AND non-blastic vs Leukemia Cutis",
       x = "log2FC: Sweet vs Pyoderma Gangrenosum (GSE298908)",
       y = "log2FC: MDS-cutis/VEXAS/Sweet vs Leukemia Cutis (GSE245639)") +
  theme_mds_sweet(10) + theme(legend.position = "bottom")

# Panel C: Hallmark NES comparison across 3 critical contrasts
top_pw <- unique(c(
  fg_1A[padj < 0.05][1:10]$pathway,
  fg_1B[padj < 0.05][1:8]$pathway,
  fg_2B[padj < 0.05][1:8]$pathway
))
fg_plot <- fg_all[pathway %in% top_pw & contrast %in% c("SS_Spectrum_vs_HC", "SS_Spectrum_vs_LC", "Sweet_vs_PG_GSE298908")]
fg_plot[, pw_short := gsub("^HALLMARK_", "", pathway)]
fg_plot[, pw_short := gsub("_", " ", pw_short)]
pw_ord <- fg_plot[contrast == "SS_Spectrum_vs_LC"][order(NES)]$pw_short
fg_plot[, pw_short := factor(pw_short, levels = pw_ord)]
fg_plot[, contrast_lbl := factor(contrast,
  levels = c("SS_Spectrum_vs_HC", "SS_Spectrum_vs_LC", "Sweet_vs_PG_GSE298908"),
  labels = c("SS/MC/VEXAS vs HC", "SS/MC/VEXAS vs LC", "Sweet vs PG (n=103)"))]

p1C <- ggplot(fg_plot, aes(contrast_lbl, pw_short, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(padj < 0.001, "***", ifelse(padj < 0.01, "**", ifelse(padj < 0.05, "*", "")))),
            color = "black", size = 3.2, vjust = 0.75) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "GSEA NES") +
  labs(title = "C. Hallmark Pathway Specificity Across Controls",
       subtitle = "IFN-I/II & TNF/Inflammation distinguish SS/MC/VEXAS from LC (Cell Cycle) & PG",
       x = NULL, y = NULL) +
  theme_mds_sweet(9) + theme(axis.text.x = element_text(angle = 20, hjust = 1))

# Panel D: GSE245639 Core Score & IPSI across 5 groups
p1D <- ggplot(sc_245, aes(group, Skin_Strict_Score, fill = group)) +
  geom_boxplot(alpha = 0.75, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.14, size = 2.2, alpha = 0.9) +
  scale_fill_manual(values = pal_245, guide = "none") +
  scale_x_discrete(labels = c("HC", "LC", "Idio-SS", "MDS-cutis", "VEXAS")) +
  labs(title = "D. Core Score in GSE245639",
       subtitle = sprintf("SS-Spectrum vs LC AUC = %.3f (p = %.2g)",
                          val_dt[Cohort == "GSE245639" & grepl("Leukemia", Comparison), AUC],
                          val_dt[Cohort == "GSE245639" & grepl("Leukemia", Comparison), Wilcoxon_P]),
       x = NULL, y = "Cutaneous Core Singscore") +
  theme_mds_sweet(10)

# Panel E: External Validation in GSE190335 (LCM Dermis Microarray: IPSI + Core Score)
pal_190 <- c(Healthy = "#64748B", Other_Sweet = "#F59E0B", Refractory_Sweet = "#B91C1C")
p1E <- ggplot(sc_190, aes(group, IPSI_rank, fill = group)) +
  geom_boxplot(alpha = 0.78, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.14, size = 2.5, alpha = 0.9) +
  scale_fill_manual(values = pal_190, guide = "none") +
  scale_x_discrete(labels = c("Healthy\n(n=14)", "Other Sweet\n(n=6)", "Refractory Sweet\n(n=3)")) +
  labs(title = "E. External LCM Dermis Validation (GSE190335)",
       subtitle = sprintf("IPSI Sweet vs HC AUC = %.3f (p=%.2g) | Core Refractory AUC = %.3f",
                          val_dt[Cohort == "GSE190335" & grepl("IPSI", Comparison), AUC],
                          val_dt[Cohort == "GSE190335" & grepl("IPSI", Comparison), Wilcoxon_P],
                          val_dt[Cohort == "GSE190335" & grepl("Refractory", Comparison), AUC]),
       x = NULL, y = "Immunoproteasome Switch Index (IPSI)") +
  theme_mds_sweet(10)

# Panel F: External Pan-Inflammatory Skin Specificity (GSE255248, n=95 NanoString)
sc_255[, cond_clean := ifelse(char_condition == "Cutaneous", "Cutaneous Lupus (CLE)", char_condition)]
ord_255 <- sc_255[, .(med = median(Skin_Strict_Score, na.rm = TRUE)), by = cond_clean][order(med)]$cond_clean
sc_255[, cond_f := factor(cond_clean, levels = ord_255)]
sc_255[, is_nd := ifelse(cond_clean == "Neutrophilic Dermatosis", "ND", ifelse(cond_clean == "Healthy Donor", "HC", "Other"))]

p1F <- ggplot(sc_255, aes(cond_f, Skin_Strict_Score, fill = is_nd)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c(ND = "#DC2626", HC = "#64748B", Other = "#93C5FD"), guide = "none") +
  labs(title = "F. Pan-Inflammatory Skin Benchmark (GSE255248, n=95)",
       subtitle = sprintf("ND vs Healthy AUC = %.3f (p=%.3f); IFN-high overlap with CLE/LP",
                          val_dt[Cohort == "GSE255248" & grepl("HC", Comparison), AUC],
                          val_dt[Cohort == "GSE255248" & grepl("HC", Comparison), Wilcoxon_P]),
       x = NULL, y = "Cutaneous Core Singscore") +
  theme_mds_sweet(9.5)

fig1 <- (p1A | p1B | p1C) / (p1D | p1E | p1F) +
  plot_annotation(
    title = "Figure 1. Multi-Cohort Cutaneous Landscape & Specificity Filtering of MDS-cutis / VEXAS / Sweet Syndrome",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(8, 12, 8, 12))
  )

ggsave(file.path(dir_fig, "Fig1_Cutaneous_Landscape.pdf"), fig1, width = 17.5, height = 10.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig1_Cutaneous_Landscape.png"), fig1, width = 17.5, height = 10.5, dpi = 300)

# Save derived RDS & Table S2
phase1_res <- list(
  m245 = m245, vst245 = vst245, log2tpm245 = log2tpm245,
  meta298s = meta298s, vst298s = vst298s,
  m190 = m190, mat190 = mat190,
  m255 = m255, mat255 = mat255,
  merged_deg = merged_deg,
  sig_strict_up = sig_strict_up,
  sig_broad_up = sig_broad_up,
  sig_strict_dn = sig_strict_dn,
  fgsea = fg_all,
  progeny_245 = prog_245, progeny_298 = prog_298,
  tf_245 = tf_245, tf_298 = tf_298,
  scores = list(GSE245639 = sc_245, GSE298908 = sc_298, GSE190335 = sc_190, GSE255248 = sc_255),
  validation_auc = val_dt
)
saveRDS(phase1_res, file.path(dir_der, "phase1_cutaneous_results.rds"))

wb <- createWorkbook()
addWorksheet(wb, "Gate1_Validation_AUC"); writeData(wb, "Gate1_Validation_AUC", val_dt)
addWorksheet(wb, "Strict_Core_Up");       writeData(wb, "Strict_Core_Up", sig_strict_up)
addWorksheet(wb, "Broad_NonLC_Up");       writeData(wb, "Broad_NonLC_Up", sig_broad_up)
addWorksheet(wb, "Hallmark_GSEA");        writeData(wb, "Hallmark_GSEA", fg_all[, .(contrast, pathway, NES, pval, padj, size)])
saveWorkbook(wb, file.path(dir_tab, "TableS2_Phase1_Cutaneous_Signatures.xlsx"), overwrite = TRUE)

cat("\n=== PHASE 1 COMPLETE! Saved Fig1, phase1_cutaneous_results.rds, and TableS2 ===\n")
