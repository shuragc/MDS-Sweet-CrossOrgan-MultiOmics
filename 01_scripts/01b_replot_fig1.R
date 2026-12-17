# Quick replot of polished Figure 1 from saved phase1_cutaneous_results.rds
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork)
})
source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
p1 <- readRDS(file.path(ws, "02_derived_data/phase1_cutaneous_results.rds"))

sc_245 <- p1$scores$GSE245639
sc_190 <- p1$scores$GSE190335
sc_255 <- p1$scores$GSE255248
vst245 <- p1$vst245
merged_deg <- p1$merged_deg
sig_strict_up <- p1$sig_strict_up
fg_all <- p1$fgsea
val_dt <- p1$validation_auc

pal_245 <- c(Healthy = "#64748B", Leukemia_Cutis = "#9333EA", Idiopathic_Sweet = "#F59E0B", MDS_cutis = "#EA580C", VEXAS = "#DC2626")

rv245 <- apply(vst245, 1, var)
pca245 <- prcomp(t(vst245[order(rv245, decreasing = TRUE)[1:1000], ]), scale. = TRUE)
pvar <- round(100 * summary(pca245)$importance[2, 1:2], 1)
pca_df <- cbind(sc_245, PC1 = pca245$x[, 1], PC2 = pca245$x[, 2])

p1A <- ggplot(pca_df, aes(PC1, PC2, color = group)) +
  geom_point(size = 3.2, alpha = 0.9) +
  stat_ellipse(data = pca_df[group != "MDS_cutis"], level = 0.68, linetype = "dashed", linewidth = 0.5, show.legend = FALSE) +
  scale_color_manual(values = pal_245, labels = c("Healthy", "Leukemia Cutis", "Idiopathic Sweet", "MDS-cutis", "VEXAS")) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(title = "A. Skin Transcriptome Topology (GSE245639, n=25)",
       subtitle = "MDS-cutis vs VEXAS genome-wide LFC r = 0.85 (only 6 DEGs); vs LC r = 0.66",
       x = sprintf("PC1 (%.1f%%)", pvar[1]), y = sprintf("PC2 (%.1f%%)", pvar[2])) +
  theme_mds_sweet(10) + theme(legend.position = "bottom", legend.title = element_blank())

quad_df <- merged_deg[!is.na(lfc_1B) & !is.na(lfc_2B) & !is.na(padj_1A) & !is.na(padj_2A)]
quad_df[, status := fcase(
  gene %in% sig_strict_up$gene, "Quadruple-Filtered Core (n=38)",
  padj_1A < 0.05 & lfc_1A > 1 & padj_2A < 0.05 & lfc_2A > 1, "Shared vs HC Only",
  default = "Background"
)]
lab_genes <- intersect(c("CXCL10","CXCL9","GBP5","GBP1","IFIT2","IRF7","ISG15","RSAD2","IFI44L","PSMB8","PSMB9","CCL8","CXCL8","FPR2","RIGI","DHX58","OAS1","CMPK2","SIGLEC1"),
                       quad_df[status != "Background", gene])

p1B <- ggplot(quad_df[order(status == "Quadruple-Filtered Core (n=38)")], aes(lfc_2B, lfc_1B, color = status)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0.3, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_point(aes(size = status, alpha = status)) +
  geom_text_repel(data = quad_df[gene %in% lab_genes], aes(label = gene),
                  size = 2.7, fontface = "bold", max.overlaps = 25, box.padding = 0.3, show.legend = FALSE) +
  scale_color_manual(values = c("Background" = "#CBD5E1", "Shared vs HC Only" = "#60A5FA", "Quadruple-Filtered Core (n=38)" = "#DC2626"), name = NULL) +
  scale_size_manual(values = c("Background" = 0.7, "Shared vs HC Only" = 1.3, "Quadruple-Filtered Core (n=38)" = 2.0), guide = "none") +
  scale_alpha_manual(values = c("Background" = 0.35, "Shared vs HC Only" = 0.65, "Quadruple-Filtered Core (n=38)" = 0.95), guide = "none") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  coord_cartesian(xlim = c(-4, 5), ylim = c(-5, 7)) +
  labs(title = "B. Dual Specificity Filter (Core = 38 genes)",
       subtitle = "Upper-right: Sweet-enriched vs PG AND non-blastic vs Leukemia Cutis",
       x = "log2FC: Sweet vs Pyoderma Gangrenosum (GSE298908)",
       y = "log2FC: MDS-cutis/VEXAS/Sweet vs Leukemia Cutis") +
  theme_mds_sweet(10) + theme(legend.position = "bottom")

top_pw <- unique(c(
  fg_all[contrast == "SS_Spectrum_vs_HC" & padj < 0.05][1:10]$pathway,
  fg_all[contrast == "SS_Spectrum_vs_LC" & padj < 0.05][1:8]$pathway,
  fg_all[contrast == "Sweet_vs_PG_GSE298908" & padj < 0.05][1:8]$pathway
))
fg_plot <- fg_all[pathway %in% top_pw & contrast %in% c("SS_Spectrum_vs_HC", "SS_Spectrum_vs_LC", "Sweet_vs_PG_GSE298908")]
fg_plot[, pw_short := gsub("_", " ", gsub("^HALLMARK_", "", pathway))]
pw_ord <- fg_plot[contrast == "SS_Spectrum_vs_LC"][order(NES)]$pw_short
fg_plot[, pw_short := factor(pw_short, levels = pw_ord)]
fg_plot[, contrast_lbl := factor(contrast,
  levels = c("SS_Spectrum_vs_HC", "SS_Spectrum_vs_LC", "Sweet_vs_PG_GSE298908"),
  labels = c("SS/MC/VEXAS\nvs HC", "SS/MC/VEXAS\nvs LC", "Sweet vs PG\n(n=103)"))]

p1C <- ggplot(fg_plot, aes(contrast_lbl, pw_short, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(padj < 0.001, "***", ifelse(padj < 0.01, "**", ifelse(padj < 0.05, "*", "")))),
            color = "black", size = 3.1, vjust = 0.75) +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, name = "NES") +
  labs(title = "C. Hallmark Specificity Across Controls",
       subtitle = "IFN-I/II dominates SS/MC/VEXAS vs LC (Cell Cycle) & PG",
       x = NULL, y = NULL) +
  theme_mds_sweet(9)

p1D <- ggplot(sc_245, aes(group, Skin_Strict_Score, fill = group)) +
  geom_boxplot(alpha = 0.78, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.14, size = 2.3, alpha = 0.9) +
  scale_fill_manual(values = pal_245, guide = "none") +
  scale_x_discrete(labels = c("HC\n(n=5)", "LC\n(n=5)", "Idio-SS\n(n=5)", "MDS-cutis\n(n=4)", "VEXAS\n(n=6)")) +
  labs(title = "D. Core Score in GSE245639",
       subtitle = sprintf("SS-Spectrum vs LC AUC = %.3f (p = %.4f)",
                          val_dt[Cohort == "GSE245639" & grepl("Leukemia", Comparison), AUC],
                          val_dt[Cohort == "GSE245639" & grepl("Leukemia", Comparison), Wilcoxon_P]),
       x = NULL, y = "Cutaneous Core Singscore") +
  theme_mds_sweet(10)

pal_190 <- c(Healthy = "#64748B", Other_Sweet = "#F59E0B", Refractory_Sweet = "#B91C1C")
p1E <- ggplot(sc_190, aes(group, IPSI_rank, fill = group)) +
  geom_boxplot(alpha = 0.78, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.14, size = 2.5, alpha = 0.9) +
  scale_fill_manual(values = pal_190, guide = "none") +
  scale_x_discrete(labels = c("Healthy\n(n=14)", "Other Sweet\n(n=6)", "Refractory Sweet\n(n=3)")) +
  labs(title = "E. External LCM Dermis Validation (GSE190335)",
       subtitle = sprintf("IPSI Sweet vs HC AUC = %.3f (p = %.4f) | Core Refractory AUC = %.3f",
                          val_dt[Cohort == "GSE190335" & grepl("IPSI", Comparison), AUC],
                          val_dt[Cohort == "GSE190335" & grepl("IPSI", Comparison), Wilcoxon_P],
                          val_dt[Cohort == "GSE190335" & grepl("Refractory", Comparison), AUC]),
       x = NULL, y = "Immunoproteasome Switch Index (IPSI)") +
  theme_mds_sweet(10)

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
       subtitle = sprintf("ND vs Healthy AUC = %.3f (p = %.4f); IFN-axis overlaps CLE/LP",
                          val_dt[Cohort == "GSE255248" & grepl("HC", Comparison), AUC],
                          val_dt[Cohort == "GSE255248" & grepl("HC", Comparison), Wilcoxon_P]),
       x = NULL, y = "Cutaneous Core Singscore") +
  theme_mds_sweet(9.5)

fig1 <- (p1A | p1B | p1C) / (p1D | p1E | p1F) +
  plot_annotation(
    title = "Figure 1. Multi-Cohort Cutaneous Landscape & Specificity Filtering of MDS-cutis / VEXAS / Sweet Syndrome",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )

ggsave(file.path(ws, "03_figures/Fig1_Cutaneous_Landscape.pdf"), fig1, width = 18, height = 11, device = cairo_pdf)
ggsave(file.path(ws, "03_figures/Fig1_Cutaneous_Landscape.png"), fig1, width = 18, height = 11, dpi = 300)
cat("Polished Fig1 saved.\n")
