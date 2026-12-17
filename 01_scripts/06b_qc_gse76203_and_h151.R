suppressPackageStartupMessages(library(data.table))
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
local_mds <- readRDS(file.path(ws, "02_derived_data/local_mds_cohorts.rds"))
p3 <- readRDS(file.path(ws, "02_derived_data/phase3_vexas_cascade_msis.rds"))

cat("=== 1. QC CHECK: GSE76203 LIBRARY SIZES BY STAGE & RESPONSE ===\n")
c76 <- local_mds$GSE76203$counts
m76 <- copy(local_mds$GSE76203$meta)
m76[, lib_size := colSums(c76[, geo_accession])]
m76[, n_det_genes := colSums(c76[, geo_accession] > 0)]
print(m76[, .(geo_accession, stage = `treatment stage:ch1`, resp = `phenotype:ch1`, lib_size, n_det_genes)][order(lib_size)])

cat("\n=== 2. QC CHECK: GSE295539 PAIRED PRIMARY HUMAN MACROPHAGES H151 vs DMSO ===\n")
e295 <- p3$gse295539$expr
tmm295 <- fread("C:/omics_data_repos/GSE295539/测序数据/GSE295539_processed_TMM_counts_GEO.txt.gz")
cat("TMM cols (last 12):", paste(tail(names(tmm295), 12), collapse = ", "), "\n")
pairs_h151 <- c("AIG_154", "AIG_159", "AIG_74")
genes_chk <- c("IFI44L","IFI27","IFIT1","ISG15","RSAD2","SIGLEC1","CXCL10","TNF","IL6","IL1B","PSMB8","PSMB9","FPR2")
for (g in genes_chk) {
  if (!(g %in% rownames(e295))) next
  d_dmso <- as.numeric(e295[g, paste0(pairs_h151, "_d7_macrophage_DMSO")])
  d_h151 <- as.numeric(e295[g, paste0(pairs_h151, "_d7_macrophage_1uM_H151")])
  d_wt   <- as.numeric(e295[g, c("DB_control_macrophage_DMSO", "NS_control_macrophage_DMSO")])
  cat(sprintf("  %-8s | WT_DMSO=%5.2f | Mut_DMSO=%5.2f | Mut_H151=%5.2f | H151-DMSO=%+5.2f\n",
              g, mean(d_wt), mean(d_dmso), mean(d_h151), mean(d_h151 - d_dmso)))
}
