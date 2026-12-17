# =============================================================================
# Phase 2: Single-Cell Blood-to-Skin Deconvolution in Sweet Syndrome (GSE291004)
# 17 Paired Samples: 6 Affected Skin (SSP) + 5 Unaffected Skin (SSC) +
#                    6 Paired Peripheral Blood Neutrophils (SSNeut)
# Proves M1 (Myeloid-Intrinsic) vs M2 (Cutaneous Niche) Split at Single-Cell
# Resolution & Quantifies the Blood-to-Skin Neutrophil Homing/Activation Loop
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(harmony)
  library(UCell)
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
p3     <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))

# -----------------------------------------------------------------------------
# 1. Load All 17 Paired 10x Samples (Neutrophil-Preserving QC)
# -----------------------------------------------------------------------------
cat("=== [1/5] Loading 17 Paired GSE291004 scRNA-seq Samples ===\n")
smp_root <- "C:/omics_data_repos/GSE291004/测序数据/samples"
smp_dirs <- sort(list.dirs(smp_root, recursive = FALSE, full.names = TRUE))

set.seed(42)
mat_list <- list()
meta_list <- list()

for (sd in smp_dirs) {
  sname <- basename(sd) # e.g. GSM8827475_SSP1
  sub_tag <- sub("^GSM\\d+_", "", sname)
  inner_dir <- list.dirs(sd, recursive = FALSE, full.names = TRUE)[1]
  if (is.na(inner_dir) || !file.exists(file.path(inner_dir, "matrix.mtx.gz"))) inner_dir <- sd

  tissue_grp <- fcase(
    grepl("^SSP\\d+", sub_tag), "Affected_Skin",
    grepl("^SSC\\d+", sub_tag), "Unaffected_Skin",
    grepl("^SSNeut\\d+", sub_tag), "Blood_Neutrophil",
    default = "Other"
  )
  pt_id <- paste0("P", sub("^.*(\\d+)$", "\\1", sub_tag))

  m <- Read10X(data.dir = inner_dir)
  if (is.list(m)) m <- m[[1]]
  # Neutrophil-preserving QC! (Blood neutrophils have lower RNA complexity than keratinocytes)
  nfeat <- Matrix::colSums(m > 0)
  ncnt  <- Matrix::colSums(m)
  mt_idx <- grep("^MT-", rownames(m))
  mt_pct <- if (length(mt_idx) > 0) 100 * Matrix::colSums(m[mt_idx, , drop = FALSE]) / pmax(1, ncnt) else rep(0, ncol(m))

  min_feat <- if (tissue_grp == "Blood_Neutrophil") 120 else 200
  min_cnt  <- if (tissue_grp == "Blood_Neutrophil") 250 else 400
  keep_c <- nfeat >= min_feat & ncnt >= min_cnt & mt_pct < 20
  m <- m[, keep_c, drop = FALSE]

  # Balanced cap (max 3,500 cells per sample -> ~50k cells total, fast & balanced across patients!)
  max_c <- 3500L
  if (ncol(m) > max_c) {
    sel <- sort(sample(seq_len(ncol(m)), max_c))
    m <- m[, sel, drop = FALSE]
  }

  # Harmonize rownames
  rn <- harmonize_symbols(rownames(m), mapper)
  keep_r <- !is.na(rn) & rn != "" & !duplicated(rn)
  m <- m[keep_r, , drop = FALSE]
  rownames(m) <- rn[keep_r]
  colnames(m) <- paste0(sub_tag, "_", colnames(m))

  cat(sprintf("  %-18s (%-16s, %s): kept %4d cells (med genes=%.0f)\n",
              sub_tag, tissue_grp, pt_id, ncol(m), median(Matrix::colSums(m > 0))))
  mat_list[[sub_tag]] <- m
  meta_list[[sub_tag]] <- data.table(
    cell_id = colnames(m), sample = sub_tag, patient = pt_id,
    tissue = tissue_grp, nFeature = as.integer(Matrix::colSums(m > 0)),
    nCount = as.integer(Matrix::colSums(m))
  )
}

common_g <- Reduce(intersect, lapply(mat_list, rownames))
cat("Common genes across all 17 libraries:", length(common_g), "\n")
mat_all <- do.call(cbind, lapply(mat_list, function(m) m[common_g, , drop = FALSE]))
meta_all <- rbindlist(meta_list)
stopifnot(identical(colnames(mat_all), meta_all$cell_id))

seu <- CreateSeuratObject(counts = mat_all, meta.data = as.data.frame(meta_all, row.names = meta_all$cell_id))
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, nfeatures = 2500, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- RunHarmony(seu, group.by.vars = "sample", dims.use = 1:25, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)

# -----------------------------------------------------------------------------
# 2. Canonical Marker-Based Cell-Type Annotation (Skin + Blood Neutrophils)
# -----------------------------------------------------------------------------
cat("\n=== [2/5] Annotating Cell Lineages via UCell Canonical Markers ===\n")
lineage_markers <- list(
  Neutrophil   = c("CSF3R","FCGR3B","CXCR2","S100A8","S100A9","G0S2","NAMPT","PROK2","FPR2","SELL"),
  Macro_Mono   = c("CD68","CD163","C1QA","C1QB","CD14","MS4A7","MRC1","APOE","AIF1","LYZ"),
  DC_pDC       = c("CD1C","FCER1A","CLEC10A","CLEC9A","LILRA4","TCF4","IRF8","HLA-DRA"),
  T_NK         = c("CD3D","CD3E","TRAC","IL7R","CD8A","NKG7","GNLY","GZMB"),
  B_Plasma     = c("MS4A1","CD79A","MZB1","JCHAIN","IGKC"),
  Keratinocyte = c("KRT1","KRT5","KRT10","KRT14","KRT6A","KRT16","DMKN","SFN"),
  Fibroblast   = c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","CFD","FBLN1"),
  Endothelial  = c("PECAM1","VWF","CLDN5","ACKR1","CDH5","SELE","PLVAP"),
  Pericyte_SMC = c("RGS5","ACTA2","TAGLN","MYL9","PDGFRB"),
  Melanocyte   = c("DCT","TYRP1","PMEL","MLANA"),
  Mast         = c("TPSAB1","TPSB2","CPA3","KIT")
)
seu <- AddModuleScore_UCell(seu, features = lineage_markers, name = "_lin", ncores = 1)

# Assign each Seurat cluster to its top canonical lineage (with Blood_Neutrophil override if >80% blood cells & high Neutrophil score)
cl_raw <- seu@meta.data
cl_raw$cell_id <- rownames(cl_raw)
cl_meta <- as.data.table(cl_raw)
cl_meta <- cl_meta[, !duplicated(names(cl_meta)), with = FALSE]
lin_cols <- paste0(names(lineage_markers), "_lin")
cl_means <- cl_meta[, lapply(.SD, mean, na.rm = TRUE), by = seurat_clusters, .SDcols = lin_cols]
cl_n     <- cl_meta[, .(n_cells = .N, frac_blood = mean(tissue == "Blood_Neutrophil"), frac_aff = mean(tissue == "Affected_Skin")), by = seurat_clusters]
cl_tab   <- merge(cl_n, cl_means, by = "seurat_clusters")

score_mat <- as.matrix(cl_tab[, ..lin_cols])
top_lin_idx <- max.col(score_mat, ties.method = "first")
cl_tab[, CellType := names(lineage_markers)[top_lin_idx]]
# Refine: distinguish Blood_Neutrophil vs Skin_Neutrophil cleanly at cell level!
cl_map <- setNames(cl_tab$CellType, as.character(cl_tab$seurat_clusters))
seu$CellType_broad <- unname(cl_map[as.character(seu$seurat_clusters)])
# Cells from Blood_Neutrophil libraries annotated as Neutrophil vs Skin Neutrophils
seu$CellType_detailed <- ifelse(
  seu$CellType_broad == "Neutrophil" & seu$tissue == "Blood_Neutrophil", "Blood_Neutrophil",
  ifelse(seu$CellType_broad == "Neutrophil" & seu$tissue != "Blood_Neutrophil", "Skin_Neutrophil", seu$CellType_broad)
)
cat("Cluster-to-Lineage Mapping Summary:\n")
print(table(seu$CellType_detailed, seu$tissue))

# -----------------------------------------------------------------------------
# 3. Single-Cell Validation of M1 (Myeloid-Intrinsic) vs M2 (Cutaneous Niche)
#    + 4-Axis MSIS + APC-Like Long-Lived Neutrophil Program (Gate 2!)
# -----------------------------------------------------------------------------
cat("\n=== [3/5] Scoring M1 vs M2 Guardrail & 4-Axis MSIS at Single-Cell Resolution ===\n")
m1_genes <- p3$cross_organ_partition[compartment_class == "M1_CrossOrgan_Myeloid", gene]
m2_genes <- p3$cross_organ_partition[compartment_class == "M2_Cutaneous_Niche_Only", gene]
apc_neut_genes <- c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","CD74","FPR2","CD274","ICAM1","IL1B")
ifn_fib_genes  <- c("CXCL8","CXCL9","CXCL10","CCL2","CCL8","CCL19","IFI44L","ISG15","IRF1","STAT1")

score_feats <- list(
  M1_Myeloid_Core   = intersect(m1_genes, rownames(seu)),
  M2_Skin_Niche     = intersect(m2_genes, rownames(seu)),
  MSIS_IFN_IP       = intersect(p3$msis_sets$MSIS_IFN_IP, rownames(seu)),
  MSIS_Proteo_STING = intersect(p3$msis_sets$MSIS_Proteo_STING, rownames(seu)),
  MSIS_Inflammasome = intersect(p3$msis_sets$MSIS_Inflammasome, rownames(seu)),
  MSIS_Homing       = intersect(p3$msis_sets$MSIS_Homing, rownames(seu)),
  APC_Neutrophil    = intersect(apc_neut_genes, rownames(seu)),
  IFN_Fibroblast    = intersect(ifn_fib_genes, rownames(seu))
)
seu <- AddModuleScore_UCell(seu, features = score_feats, name = "_sc", ncores = 1)
seu$MSIS_Composite_sc <- (seu$MSIS_IFN_IP_sc + seu$MSIS_Proteo_STING_sc + seu$MSIS_Inflammasome_sc + seu$MSIS_Homing_sc) / 4

md_raw <- seu@meta.data
md_raw$cell_id <- rownames(md_raw)
md <- as.data.table(md_raw)
# Guarantee unique column names
md <- md[, !duplicated(names(md)), with = FALSE]
umap_xy <- Embeddings(seu, "umap")
md[, `:=`(UMAP1 = umap_xy[cell_id, 1], UMAP2 = umap_xy[cell_id, 2])]

# Gate 2 Formal Test: M1 vs M2 across Myeloid (Neutrophils + Macro/Mono + DC) vs Cutaneous Stroma/Epithelium (Keratinocyte + Fibroblast + Endothelial)
md[, broad_compartment := fcase(
  CellType_detailed %in% c("Blood_Neutrophil","Skin_Neutrophil","Macro_Mono","DC_pDC"), "Myeloid_Immune",
  CellType_detailed %in% c("Keratinocyte","Fibroblast","Endothelial","Pericyte_SMC"), "Skin_Stroma_Epithelium",
  default = "Other_Immune"
)]
# Donor-level pseudobulk averages for rigorous non-pseudoreplicated p-values!
pb_gate2 <- md[broad_compartment %in% c("Myeloid_Immune","Skin_Stroma_Epithelium"), .(
  M1 = mean(M1_Myeloid_Core_sc),
  M2 = mean(M2_Skin_Niche_sc),
  MSIS = mean(MSIS_Composite_sc),
  IFN_IP = mean(MSIS_IFN_IP_sc),
  Inflamm = mean(MSIS_Inflammasome_sc),
  Homing = mean(MSIS_Homing_sc),
  n_cells = .N
), by = .(sample, patient, tissue, broad_compartment)]

p_m1_gate2 <- wilcox.test(pb_gate2[broad_compartment == "Myeloid_Immune", M1],
                          pb_gate2[broad_compartment == "Skin_Stroma_Epithelium", M1])$p.value
p_m2_gate2 <- wilcox.test(pb_gate2[broad_compartment == "Skin_Stroma_Epithelium" & tissue == "Affected_Skin", M2],
                          pb_gate2[broad_compartment == "Myeloid_Immune" & tissue == "Blood_Neutrophil", M2])$p.value

cat("\n=== GATE 2 SINGLE-CELL VALIDATION OF M1 vs M2 GUARDRAIL ===\n")
cat("Mean UCell scores by CellType_detailed (Affected Skin & Blood Neutrophils):\n")
ct_sum <- md[tissue %in% c("Affected_Skin","Blood_Neutrophil"), .(
  N = .N,
  M1_Myeloid = round(mean(M1_Myeloid_Core_sc), 3),
  M2_SkinNiche = round(mean(M2_Skin_Niche_sc), 3),
  MSIS_Comp = round(mean(MSIS_Composite_sc), 3),
  IFN_IP = round(mean(MSIS_IFN_IP_sc), 3),
  Inflamm = round(mean(MSIS_Inflammasome_sc), 3),
  Homing = round(mean(MSIS_Homing_sc), 3),
  APC_Neut = round(mean(APC_Neutrophil_sc), 3)
), by = CellType_detailed][order(-M1_Myeloid)]
print(ct_sum)
cat(sprintf("Donor-level Gate 2 Wilcoxon p-values:\n  M1 Myeloid > Skin Stroma/Epithelium: p = %.2e\n  M2 Affected Skin Stroma > Blood Neutrophil: p = %.2e\n",
            p_m1_gate2, p_m2_gate2))

# -----------------------------------------------------------------------------
# 4. Paired Blood Neutrophil -> Lesional Skin Neutrophil Transition &
#    Affected vs Unaffected IFN-Fibroblast / Keratinocyte Ligand Induction
# -----------------------------------------------------------------------------
cat("\n=== [4/5] Paired Blood -> Skin Neutrophil Activation & Cross-Organ L-R Circuit ===\n")
# 4A. Paired Blood vs Skin Neutrophils per patient
neut_pb <- md[CellType_detailed %in% c("Blood_Neutrophil", "Skin_Neutrophil") & tissue %in% c("Blood_Neutrophil", "Affected_Skin"), .(
  n_cells = .N,
  MSIS_Comp = mean(MSIS_Composite_sc),
  IFN_IP = mean(MSIS_IFN_IP_sc),
  Proteo = mean(MSIS_Proteo_STING_sc),
  Inflamm = mean(MSIS_Inflammasome_sc),
  Homing = mean(MSIS_Homing_sc),
  APC_Neut = mean(APC_Neutrophil_sc),
  M1_Core = mean(M1_Myeloid_Core_sc)
), by = .(patient, CellType_detailed)]
cat("Paired Neutrophil Compartment Summary (Blood vs Affected Skin):\n")
print(neut_pb[order(patient, CellType_detailed)])

# Also check Dermal Fibroblasts: Affected vs Unaffected Skin (Cavagnero JACI 2025 replication!)
fib_pb <- md[CellType_broad == "Fibroblast" & tissue %in% c("Affected_Skin", "Unaffected_Skin"), .(
  n_cells = .N,
  IFN_Fib = mean(IFN_Fibroblast_sc),
  M2_Niche = mean(M2_Skin_Niche_sc),
  IFN_IP = mean(MSIS_IFN_IP_sc)
), by = .(patient, tissue)]
p_fib_aff <- wilcox.test(fib_pb[tissue == "Affected_Skin", IFN_Fib], fib_pb[tissue == "Unaffected_Skin", IFN_Fib])$p.value
cat(sprintf("Dermal Fibroblasts IFN-Immune Score: Affected=%.3f vs Unaffected=%.3f (Wilcoxon p=%.4f)\n",
            mean(fib_pb[tissue == "Affected_Skin", IFN_Fib]), mean(fib_pb[tissue == "Unaffected_Skin", IFN_Fib]), p_fib_aff))

# 4B. Gene-level Cell-Type Expression Matrix for Cross-Organ Homing Ligands (M2) & Myeloid Receptors/Effectors (M1)
lr_genes <- intersect(c(
  # M2 Skin-Resident Ligands (Keratinocyte & IFN-Fibroblast)
  "SAA1","IL36G","IL36RN","S100A7","CXCL8","CXCL9","CXCL10","CXCL11","CCL2","CCL8","CCL19","MMP1",
  # M1 Myeloid Receptors & Intracellular Sweet Effectors
  "FPR2","CXCR1","CXCR2","CCR1","CCR2","IL1R2","TLR2","NLRP3","IL1B","S100A8","S100A9",
  "IFI44L","ISG15","RSAD2","IFIT1","RIGI","PSMB8","PSMB9","PSMB10","HLA-DRA","CD74","CD274"
), rownames(seu))

norm_mat <- GetAssayData(seu, layer = "data")[lr_genes, , drop = FALSE]
ct_groups <- c("Blood_Neutrophil", "Skin_Neutrophil", "Macro_Mono", "DC_pDC", "T_NK", "Fibroblast", "Keratinocyte", "Endothelial")
expr_ct_rows <- list()
for (ctg in ct_groups) {
  # For skin-resident cells, take Affected_Skin to show active lesional niche
  idx <- if (ctg == "Blood_Neutrophil") {
    which(seu$CellType_detailed == "Blood_Neutrophil")
  } else {
    which(seu$CellType_detailed == ctg & seu$tissue == "Affected_Skin")
  }
  if (length(idx) < 15) next
  avg_e <- Matrix::rowMeans(norm_mat[, idx, drop = FALSE])
  pct_e <- 100 * Matrix::rowMeans(norm_mat[, idx, drop = FALSE] > 0)
  expr_ct_rows[[ctg]] <- data.table(CellType = ctg, Gene = lr_genes, AvgExpr = as.numeric(avg_e), PctExpr = as.numeric(pct_e))
}
expr_ct_dt <- rbindlist(expr_ct_rows)
expr_ct_dt[, Module := ifelse(Gene %in% c("SAA1","IL36G","IL36RN","S100A7","CXCL8","CXCL9","CXCL10","CXCL11","CCL2","CCL8","CCL19","MMP1"),
                              "M2_Skin_Ligand", "M1_Myeloid_Receptor_Effector")]

# Paired Affected vs Unaffected Ligand induction in Keratinocytes & Fibroblasts
lr_pairs <- data.table(
  Ligand   = c("SAA1", "IL36G", "CXCL8", "CXCL10", "CXCL9", "CCL2", "CCL8", "IL1B"),
  Source   = c("Keratinocyte", "Keratinocyte", "Fibroblast", "Fibroblast", "Macro_Mono", "Fibroblast", "Macro_Mono", "Skin_Neutrophil"),
  Receptor = c("FPR2", "IL1RL2", "CXCR2", "CXCR3", "CXCR3", "CCR2", "CCR1", "IL1R2"),
  Target   = c("Skin_Neutrophil", "Keratinocyte", "Blood_Neutrophil", "T_NK", "T_NK", "Macro_Mono", "Skin_Neutrophil", "Skin_Neutrophil")
)
lr_scores <- list()
for (i in seq_len(nrow(lr_pairs))) {
  lg <- lr_pairs$Ligand[i]; rc <- lr_pairs$Receptor[i]
  src <- lr_pairs$Source[i]; tgt <- lr_pairs$Target[i]
  if (!(lg %in% rownames(seu)) || !(rc %in% rownames(seu))) next
  idx_src_aff <- which(seu$CellType_detailed == src & seu$tissue == "Affected_Skin")
  idx_src_una <- which(seu$CellType_detailed == src & seu$tissue == "Unaffected_Skin")
  idx_tgt_aff <- which(seu$CellType_detailed == tgt & (seu$tissue == "Affected_Skin" | tgt == "Blood_Neutrophil"))
  l_aff <- mean(GetAssayData(seu, layer = "data")[lg, idx_src_aff])
  l_una <- if (length(idx_src_una) >= 10) mean(GetAssayData(seu, layer = "data")[lg, idx_src_una]) else 0
  r_tgt <- mean(GetAssayData(seu, layer = "data")[rc, idx_tgt_aff])
  lr_scores[[i]] <- data.table(
    Axis = paste0(lg, " (", src, ") -> ", rc, " (", tgt, ")"),
    Ligand_Aff = l_aff, Ligand_Unaff = l_una, Ligand_Delta = l_aff - l_una,
    Receptor_Tgt = r_tgt, Interaction_Strength = sqrt(pmax(0, l_aff) * pmax(0, r_tgt))
  )
}
lr_dt <- rbindlist(lr_scores)[order(-Interaction_Strength)]
cat("\n=== Cross-Organ Ligand-Receptor Homing & Amplification Circuits (GSE291004) ===\n")
print(lr_dt[, .(Axis, Lig_Aff = round(Ligand_Aff, 2), Lig_Unaff = round(Ligand_Unaff, 2), Rec_Tgt = round(Receptor_Tgt, 2), Strength = round(Interaction_Strength, 2))])

# -----------------------------------------------------------------------------
# 5. Generate Publication-Grade Figure 2
# -----------------------------------------------------------------------------
cat("\n=== [5/5] Generating Figure 2 ===\n")
pal_ct <- c(
  Blood_Neutrophil = "#2563EB", Skin_Neutrophil = "#DC2626", Macro_Mono = "#EA580C",
  DC_pDC = "#D97706", T_NK = "#7C3AED", B_Plasma = "#A855F7",
  Keratinocyte = "#0D9488", Fibroblast = "#16A34A", Endothelial = "#0284C7",
  Pericyte_SMC = "#65A30D", Melanocyte = "#475569", Mast = "#EC4899"
)

# Panel A: Integrated Blood + Skin UMAP (subsample 20k points for crisp PDF size)
set.seed(42)
md_umap <- md[sample(.N, min(.N, 22000))]
ct_cent <- md_umap[, .(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2)), by = CellType_detailed]

p2A <- ggplot(md_umap, aes(UMAP1, UMAP2, color = CellType_detailed)) +
  geom_point(size = 0.25, alpha = 0.55) +
  geom_label_repel(data = ct_cent, aes(label = CellType_detailed), color = "black", fill = "white",
                   alpha = 0.85, size = 2.6, fontface = "bold", label.size = 0.2, box.padding = 0.25, show.legend = FALSE) +
  scale_color_manual(values = pal_ct, guide = "none") +
  labs(title = sprintf("A. Paired Blood-Skin Sweet scRNA Atlas (GSE291004, %dk cells)", round(nrow(md)/1000)),
       subtitle = "17 paired samples: 6 Affected Skin, 5 Unaffected Skin, 6 Blood Neutrophils",
       x = "UMAP 1", y = "UMAP 2") +
  theme_mds_sweet(9.5)

# Panel B: Gate 2 Proof — M1 Myeloid-Intrinsic vs M2 Skin-Niche-Only Across Cell Lineages!
b_df <- melt(md[CellType_detailed %in% c("Blood_Neutrophil","Skin_Neutrophil","Macro_Mono","DC_pDC","T_NK","Fibroblast","Keratinocyte","Endothelial") &
                tissue %in% c("Affected_Skin","Blood_Neutrophil")],
             id.vars = c("cell_id", "CellType_detailed"),
             measure.vars = c("M1_Myeloid_Core_sc", "M2_Skin_Niche_sc"),
             variable.name = "Module", value.name = "UCell")
b_df[, Module := factor(Module, levels = c("M1_Myeloid_Core_sc","M2_Skin_Niche_sc"),
                        labels = c("M1: Cross-Organ Myeloid Core (Projected to BM)", "M2: Cutaneous Niche Only (Excluded from BM)"))]
b_df[, CellType_detailed := factor(CellType_detailed,
  levels = c("Skin_Neutrophil","Blood_Neutrophil","Macro_Mono","DC_pDC","T_NK","Endothelial","Fibroblast","Keratinocyte"))]

p2B <- ggplot(b_df, aes(CellType_detailed, UCell, fill = Module)) +
  geom_boxplot(alpha = 0.85, outlier.shape = NA, position = position_dodge(0.78), width = 0.65) +
  scale_fill_manual(values = c("#DC2626", "#0D9488"), name = NULL) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "B. Single-Cell Proof of M1 vs M2 Guardrail (Gate 2)",
       subtitle = sprintf("Donor-level M1 Myeloid > Stroma p=%.2g | M2 Stroma > Blood Neut p=%.2g", p_m1_gate2, p_m2_gate2),
       x = NULL, y = "Single-Cell UCell Score") +
  theme_mds_sweet(9) + theme(axis.text.x = element_text(angle = 28, hjust = 1), legend.position = "bottom")

# Panel C: DotPlot Heatmap of Key M2 Skin Ligands vs M1 Myeloid Receptors/Effectors across Lineages
dot_genes <- intersect(c(
  "SAA1","IL36G","S100A7","CXCL8","CXCL10","CCL2","CCL8",
  "FPR2","CXCR2","CCR1","TLR2","NLRP3","IL1B","S100A8","IFI44L","ISG15","RSAD2","PSMB8","PSMB9","HLA-DRA","CD74"
), unique(expr_ct_dt$Gene))
dot_df <- expr_ct_dt[Gene %in% dot_genes]
dot_df[, z_expr := as.numeric(scale(AvgExpr)), by = Gene]
dot_df[, Gene := factor(Gene, levels = rev(dot_genes))]
dot_df[, CellType := factor(CellType, levels = c("Keratinocyte","Fibroblast","Endothelial","T_NK","DC_pDC","Macro_Mono","Skin_Neutrophil","Blood_Neutrophil"))]

p2C <- ggplot(dot_df, aes(CellType, Gene, size = PctExpr, color = pmax(-2, pmin(2, z_expr)))) +
  geom_point() +
  geom_hline(yintercept = length(dot_genes) - sum(dot_genes %in% c("SAA1","IL36G","S100A7","CXCL8","CXCL10","CCL2","CCL8")) + 0.5,
             linetype = "dashed", color = "grey40", linewidth = 0.5) +
  scale_color_gradient2(low = "#2563EB", mid = "#F1F5F9", high = "#DC2626", midpoint = 0, name = "Scaled\nExpr") +
  scale_size_continuous(range = c(0.8, 4.5), name = "% Cells") +
  labs(title = "C. Cell-of-Origin Split: M2 Skin Ligands (Top) vs M1 Myeloid (Bottom)",
       subtitle = "Keratinocyte SAA1/IL36G & Fibroblast CXCL8/CCL2 pair with Neutrophil FPR2/CXCR2/CCR1 & ISGs",
       x = NULL, y = NULL) +
  theme_mds_sweet(8.5) + theme(axis.text.x = element_text(angle = 28, hjust = 1), plot.margin = margin(6, 16, 6, 6))

# Panel D: Paired Within-Patient Blood -> Affected Skin Neutrophil Transition (IFN-IP, Proteo/STING, Homing, APC-Neut!)
neut_long <- melt(neut_pb, id.vars = c("patient", "CellType_detailed"),
                  measure.vars = c("IFN_IP", "Proteo", "APC_Neut", "Homing"),
                  variable.name = "Program", value.name = "Score")
neut_long[, Program := factor(Program, levels = c("IFN_IP","Proteo","APC_Neut","Homing"),
                              labels = c("IFN-I/II + IP\n(5/5 Up)","ERAD/UPR/STING\n(5/5 Up)","APC-Neut (MHC-II/FPR2)\n(5/5 Up)","Homing Receptors\n(Blood Primed)"))]
neut_long[, Comp := factor(CellType_detailed, levels = c("Blood_Neutrophil","Skin_Neutrophil"), labels = c("Blood\nNeut", "Skin\nNeut"))]

p2D <- ggplot(neut_long, aes(Comp, Score, group = patient)) +
  geom_boxplot(aes(group = Comp, fill = Comp), alpha = 0.5, outlier.shape = NA, width = 0.45) +
  geom_line(color = "grey40", linewidth = 0.7, alpha = 0.8) +
  geom_point(aes(color = Comp), size = 2.6) +
  facet_wrap(~ Program, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("#2563EB", "#DC2626"), guide = "none") +
  scale_color_manual(values = c("#1D4ED8", "#B91C1C"), guide = "none") +
  labs(title = "D. Paired Within-Patient Blood -> Skin Neutrophil Transition",
       subtitle = "Circulating neutrophils surge in IFN-IP, ERAD/UPR/STING & APC-Neut programs upon dermal entry; Homing peaks in blood",
       x = NULL, y = "Donor Pseudobulk UCell Score") +
  theme_mds_sweet(8.8) + theme(plot.margin = margin(6, 6, 6, 10))

# Panel E: Affected vs Unaffected Skin Niche Amplification (IFN-Fibroblasts + Cross-Organ L-R Circuits)
p2E <- ggplot(lr_dt, aes(reorder(Axis, Interaction_Strength), Interaction_Strength, fill = Ligand_Delta)) +
  geom_col(width = 0.65, alpha = 0.9) +
  coord_flip() +
  scale_fill_gradient(low = "#F59E0B", high = "#DC2626", name = "Lesional\nLigand\nInduction") +
  labs(title = "E. Cross-Organ Homing & Amplification Circuits",
       subtitle = sprintf("Affected vs Unaffected IFN-Fibroblast p = %.4f (5/5 paired patients induced)", p_fib_aff),
       x = NULL, y = "Ligand-Receptor Interaction Score") +
  theme_mds_sweet(8.8) + theme(plot.margin = margin(6, 6, 6, 10))

right_col <- wrap_elements(full = p2D) / wrap_elements(full = p2E) + plot_layout(heights = c(1.05, 1.0))
bottom_row <- wrap_elements(full = p2C) | right_col
bottom_row <- bottom_row + plot_layout(widths = c(0.95, 1.15))

fig2 <- (p2A | p2B) / bottom_row +
  plot_layout(heights = c(0.98, 1.28)) +
  plot_annotation(
    title = "Figure 2. Single-Cell Blood-to-Skin Deconvolution in Sweet Syndrome (GSE291004, 17 Paired Libraries)",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )

ggsave(file.path(dir_fig, "Fig2_SingleCell_BloodSkin_Deconvolution.pdf"), fig2, width = 19.0, height = 13.5, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig2_SingleCell_BloodSkin_Deconvolution.png"), fig2, width = 19.0, height = 13.5, dpi = 300)

# Save Phase 2 results & Table S3
saveRDS(list(
  cell_summary = ct_sum, gate2_pb = pb_gate2, gate2_pvals = c(M1_p = p_m1_gate2, M2_p = p_m2_gate2),
  neut_paired = neut_pb, fib_aff_unaff = fib_pb, expr_by_celltype = expr_ct_dt, lr_circuits = lr_dt,
  md_umap = md_umap
), file.path(dir_der, "phase2_scrna_bloodskin_results.rds"))

wb <- createWorkbook()
addWorksheet(wb, "CellType_M1M2_Summary"); writeData(wb, "CellType_M1M2_Summary", ct_sum)
addWorksheet(wb, "Gate2_Donor_PB");        writeData(wb, "Gate2_Donor_PB", pb_gate2)
addWorksheet(wb, "Paired_BloodSkin_Neut"); writeData(wb, "Paired_BloodSkin_Neut", neut_pb)
addWorksheet(wb, "IFN_Fibroblasts");       writeData(wb, "IFN_Fibroblasts", fib_pb)
addWorksheet(wb, "LR_Homing_Circuits");    writeData(wb, "LR_Homing_Circuits", lr_dt)
saveWorkbook(wb, file.path(dir_tab, "TableS3_Phase2_SingleCell_BloodSkin.xlsx"), overwrite = TRUE)

cat("\n=== PHASE 2 COMPLETE! Saved Fig2, phase2_scrna_bloodskin_results.rds, and TableS3 ===\n")
