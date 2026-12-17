# =============================================================================
# Phase 10: Prepare Complete Haematologica Submission Figures (Fig 1-7 + Fig S1)
# and Titled, Zero-White-Text Supplementary Excel Workbooks (Table S1-S10)
# Exact chronological submission order:
#   Figure 1: Cutaneous Landscape & Specificity Filtering
#   Figure 2: Paired Blood-Skin Single-Cell Deconvolution
#   Figure 3: CosMx SMI Micron-Scale Spatial Colocalization (promoted from Fig 7)
#   Figure 4: Three-Compartment VEXAS Cascade & MSIS Calibration (old Fig 3)
#   Figure 5: Non-VEXAS SLI-MDS Discovery & Mechanisms (old Fig 4)
#   Figure 6: Clinical Cytopenia, Transfusion Dependence & Survival (old Fig 5)
#   Figure 7: AZA Remodeling, Exploratory Reversal & Targets (old Fig 6; Nat Cell Biol 2026 fixed)
#   Supplementary Figure S1: GSE196052 Audit & Blood 2026 PU.1 Benchmark
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(openxlsx)
  library(survival)
})

ws      <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")
dir_fig <- file.path(ws, "03_figures")
dir_tab <- file.path(ws, "04_tables")

sub_root <- file.path(ws, "05_haematologica_submission")
sub_fig  <- file.path(sub_root, "05_Figures")
sub_tab  <- file.path(sub_root, "04_Supplementary_Tables_Excel")
dir.create(sub_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(sub_tab, recursive = TRUE, showWarnings = FALSE)

source(file.path(ws, "01_scripts/00_utils_harmonize_and_score.R"))

# -----------------------------------------------------------------------------
# 1. Copy Figure 1 & Figure 2 directly (already exact order & publication-grade)
# -----------------------------------------------------------------------------
cat("=== [1/6] Exporting Figure 1 & Figure 2 ===\n")
file.copy(file.path(dir_fig, "Fig1_Cutaneous_Landscape.pdf"),
          file.path(sub_fig, "Figure_1_Cutaneous_Landscape.pdf"), overwrite = TRUE)
file.copy(file.path(dir_fig, "Fig1_Cutaneous_Landscape.png"),
          file.path(sub_fig, "Figure_1_Cutaneous_Landscape.png"), overwrite = TRUE)
file.copy(file.path(dir_fig, "Fig2_SingleCell_BloodSkin_Deconvolution.pdf"),
          file.path(sub_fig, "Figure_2_SingleCell_BloodSkin_Deconvolution.pdf"), overwrite = TRUE)
file.copy(file.path(dir_fig, "Fig2_SingleCell_BloodSkin_Deconvolution.png"),
          file.path(sub_fig, "Figure_2_SingleCell_BloodSkin_Deconvolution.png"), overwrite = TRUE)

# -----------------------------------------------------------------------------
# 2. Export Figure 3 (CosMx Spatial, promoted from Fig 7)
# -----------------------------------------------------------------------------
cat("=== [2/6] Exporting Figure 3 (CosMx Spatial) ===\n")
code_08d <- readLines(file.path(ws, "01_scripts/08d_plot_fig7_and_finalize_tableS9.R"), warn = FALSE)
# Keep only plotting & skip saving TableS9 into 04_tables
code_08d <- gsub("Figure 7\\.", "Figure 3.", code_08d)
code_08d <- gsub('file\\.path\\(dir_fig, "Fig7_CosMx_Spatial_Colocalization\\.pdf"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_3_CosMx_Spatial_Colocalization.pdf")), code_08d)
code_08d <- gsub('file\\.path\\(dir_fig, "Fig7_CosMx_Spatial_Colocalization\\.png"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_3_CosMx_Spatial_Colocalization.png")), code_08d)
code_08d <- gsub('saveWorkbook\\(.*TableS9.*\\)', 'invisible(NULL)', code_08d)
tmp_08d <- tempfile(fileext = ".R")
writeLines(code_08d, tmp_08d)
local(source(tmp_08d, local = TRUE))

# -----------------------------------------------------------------------------
# 3. Export Figure 4 (Three-Compartment Cascade, old Fig 3; fast from RDS)
# -----------------------------------------------------------------------------
cat("=== [3/6] Exporting Figure 4 (Three-Compartment Cascade) ===\n")
p1 <- readRDS(file.path(dir_der, "phase1_cutaneous_results.rds"))
p3 <- readRDS(file.path(dir_der, "phase3_vexas_cascade_msis.rds"))

cross_dt   <- copy(p3$cross_organ_partition)
eff_dt     <- copy(p3$effect_cascade)
gate3_dt   <- copy(p3$gate3_auc)
sc_hspc272 <- copy(p3$vexas_hspc272$meta)
sc_mono272 <- copy(p3$vexas_mono272$meta)
sc_neu160  <- copy(p3$vexas_160$neu)
sc_cd14_160<- copy(p3$vexas_160$cd14)

# Recompute sc_skin245 MSIS_Composite cleanly
msis_sets <- p3$msis_sets
sc_skin245 <- copy(p1$m245)
sc_skin245[, MSIS_Composite := as.numeric(
  (calc_singscore(p1$vst245[, geo_accession], msis_sets$MSIS_IFN_IP) +
   calc_singscore(p1$vst245[, geo_accession], msis_sets$MSIS_Proteo_STING) +
   calc_singscore(p1$vst245[, geo_accession], msis_sets$MSIS_Inflammasome) +
   calc_singscore(p1$vst245[, geo_accession], msis_sets$MSIS_Homing)) / 4
)]

p4A_df <- copy(cross_dt[!is.na(skin_log2TPM) & !is.na(mds_cd34_log2TPM)])
lab_m1m2 <- intersect(c("IFI44L","ISG15","RSAD2","PSMB8","PSMB9","IL1B","FPR2","TLR2","S100A8","CXCR2","RIGI","STAT1",
                        "SAA1","IL36G","CXCL8","SELE","CCL19","PTX3","KRT6A","S100A7"), p4A_df$gene)
pF4A <- ggplot(p4A_df, aes(mds_cd34_log2TPM, skin_log2TPM, color = compartment_class)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_point(size = 1.7, alpha = 0.78) +
  geom_text_repel(data = p4A_df[gene %in% lab_m1m2], aes(label = gene), size = 2.6, fontface = "bold", max.overlaps = 25, show.legend = FALSE) +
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

pF4B <- ggplot(eff_dt, aes(Compartment, Axis_lbl, fill = d_clip)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%s", Cohen_d, ifelse(!is.na(P) & P < 0.01, "**", ifelse(!is.na(P) & P < 0.05, "*", "")))),
            size = 3.0, fontface = "bold") +
  scale_fill_gradient2(low = "#2563EB", mid = "white", high = "#DC2626", midpoint = 0, limits = c(-3, 3), name = "Effect Size\n(Cohen's d)") +
  labs(title = "B. Three-Compartment Anatomical Cascade (BM -> Blood -> Skin)",
       subtitle = "Sequential activation from HSPC proteostasis stress (24h->7d) to blood myeloid priming & skin plaque",
       x = NULL, y = NULL) +
  theme_mds_sweet(9.5) + theme(axis.text.x = element_text(size = 8.5))

c_df <- rbindlist(list(
  sc_hspc272[timepoint == "7d", .(Compartment = "BM HSPC 7d\n(GSE272578)", Group = ifelse(condition == "UBA1_Mut", "Disease", "Control"), Score = MSIS_Composite)],
  sc_neu160[, .(Compartment = "Blood Neutrophil\n(GSE160268)", Group = ifelse(condition == "VEXAS", "Disease", "Control"), Score = MSIS_Composite)],
  sc_cd14_160[, .(Compartment = "Blood CD14+ Mono\n(GSE160268)", Group = ifelse(condition == "VEXAS", "Disease", "Control"), Score = MSIS_Composite)],
  sc_mono272[, .(Compartment = "Blood Monocyte\n(GSE272578)", Group = ifelse(condition == "VEXAS", "Disease", "Control"), Score = MSIS_Composite)],
  sc_skin245[group %in% c("MDS_cutis","VEXAS","Healthy"), .(Compartment = "Skin MC/VEXAS\n(GSE245639)", Group = ifelse(group == "Healthy", "Control", "Disease"), Score = MSIS_Composite)]
))
c_df[, Compartment := factor(Compartment, levels = unique(Compartment))]

pF4C <- ggplot(c_df, aes(Compartment, Score, fill = Group)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, position = position_dodge(0.75), width = 0.6) +
  geom_point(aes(color = Group), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75), size = 1.9, alpha = 0.9) +
  scale_fill_manual(values = c(Control = "#94A3B8", Disease = "#DC2626"), name = NULL) +
  scale_color_manual(values = c(Control = "#334155", Disease = "#991B1B"), guide = "none") +
  labs(title = "C. Cross-Compartment MSIS Composite Separation",
       subtitle = "Consistent elevation from edited BM HSPCs through circulating myeloid cells to skin lesions",
       x = NULL, y = "MSIS Composite Singscore") +
  theme_mds_sweet(9.5) + theme(legend.position = "bottom")

g3_plot <- copy(gate3_dt[Metric == "MSIS_Composite"])
g3_plot[, lbl := paste0(Compartment, "\n", Comparison)]
g3_plot[, lbl := factor(lbl, levels = rev(lbl))]

pF4D <- ggplot(g3_plot, aes(AUC, lbl)) +
  geom_vline(xintercept = 0.85, linetype = "dashed", color = "#DC2626", linewidth = 0.45) +
  geom_vline(xintercept = 0.50, linetype = "dotted", color = "grey60") +
  geom_errorbar(aes(xmin = CI_Low, xmax = CI_High), width = 0.25, color = "#1E293B", linewidth = 0.7, orientation = "y") +
  geom_point(size = 3.2, color = "#DC2626") +
  geom_text(aes(x = pmin(1.03, CI_High + 0.03), label = sprintf("%.2f", AUC)), hjust = 0, size = 3.0, fontface = "bold") +
  coord_cartesian(xlim = c(0.45, 1.12)) +
  labs(title = "D. Cross-Compartment ROC-AUC Benchmark",
       subtitle = "Red dashed line: Gate 3 benchmark AUC = 0.85 (95% bootstrap CI; note small N in BM/blood)",
       x = "ROC-AUC (95% CI)", y = NULL) +
  theme_mds_sweet(9)

fig4_sub <- (pF4A | pF4B) / (pF4C | pF4D) +
  plot_annotation(
    title = "Figure 4. Three-Compartment Anatomical Cascade (BM HSPC -> Blood Myeloid -> Skin) & MSIS Calibration",
    theme = theme(plot.title = element_text(face = "bold", size = 14), plot.margin = margin(10, 14, 10, 14))
  )
ggsave(file.path(sub_fig, "Figure_4_ThreeCompartment_Cascade_MSIS.pdf"), fig4_sub, width = 17.5, height = 11.5, device = cairo_pdf)
ggsave(file.path(sub_fig, "Figure_4_ThreeCompartment_Cascade_MSIS.png"), fig4_sub, width = 17.5, height = 11.5, dpi = 300)

# -----------------------------------------------------------------------------
# 4. Export Figures 5, 6, 7 (shifted from 4, 5, 6; fix Nat Cell Biol 2026 on Fig 7D!)
# -----------------------------------------------------------------------------
cat("=== [4/6] Exporting Figures 5, 6, 7 ===\n")
code_04c <- readLines(file.path(ws, "01_scripts/04c_polish_fig4_fig5_fig6_and_msis_lite.R"), warn = FALSE)
code_04c <- gsub("Figure 6\\.", "Figure 7.", code_04c)
code_04c <- gsub("Figure 5\\.", "Figure 6.", code_04c)
code_04c <- gsub("Figure 4\\.", "Figure 5.", code_04c)
code_04c <- gsub("Nature 2026", "Nat Cell Biol 2026", code_04c)
code_04c <- gsub('file\\.path\\(dir_fig, "Fig4_NonVEXAS_SLI_MDS_Mechanisms\\.pdf"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_5_NonVEXAS_SLI_MDS_Mechanisms.pdf")), code_04c)
code_04c <- gsub('file\\.path\\(dir_fig, "Fig4_NonVEXAS_SLI_MDS_Mechanisms\\.png"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_5_NonVEXAS_SLI_MDS_Mechanisms.png")), code_04c)
code_04c <- gsub('file\\.path\\(dir_fig, "Fig5_Clinical_Cytopenia_Survival\\.pdf"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_6_Clinical_Cytopenia_Survival.pdf")), code_04c)
code_04c <- gsub('file\\.path\\(dir_fig, "Fig5_Clinical_Cytopenia_Survival\\.png"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_6_Clinical_Cytopenia_Survival.png")), code_04c)
code_04c <- gsub('file\\.path\\(dir_fig, "Fig6_HMA_Remodeling_and_Drug_Reversal\\.pdf"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_7_HMA_Remodeling_and_Drug_Reversal.pdf")), code_04c)
code_04c <- gsub('file\\.path\\(dir_fig, "Fig6_HMA_Remodeling_and_Drug_Reversal\\.png"\\)',
                 sprintf('"%s"', file.path(sub_fig, "Figure_7_HMA_Remodeling_and_Drug_Reversal.png")), code_04c)
code_04c <- gsub('write\\.csv\\(.*TableS8.*\\)', 'invisible(NULL)', code_04c)
tmp_04c <- tempfile(fileext = ".R")
writeLines(code_04c, tmp_04c)
local(source(tmp_04c, local = TRUE))

# -----------------------------------------------------------------------------
# 5. Export Supplementary Figure S1 (with explicit "Supplementary Figure S1." title)
# -----------------------------------------------------------------------------
cat("=== [5/6] Exporting Supplementary Figure S1 ===\n")
code_09 <- readLines(file.path(ws, "01_scripts/09_step1_2_calibration_and_blood2026_benchmark.R"), warn = FALSE)
code_09 <- gsub("Figure S1\\.", "Supplementary Figure S1.", code_09)
code_09 <- gsub('file\\.path\\(dir_fig, "FigS1_GSE196052_and_Blood2026_PU1_Benchmark\\.pdf"\\)',
                sprintf('"%s"', file.path(sub_fig, "Supplementary_Figure_S1_GSE196052_and_Blood2026_PU1_Benchmark.pdf")), code_09)
code_09 <- gsub('file\\.path\\(dir_fig, "FigS1_GSE196052_and_Blood2026_PU1_Benchmark\\.png"\\)',
                sprintf('"%s"', file.path(sub_fig, "Supplementary_Figure_S1_GSE196052_and_Blood2026_PU1_Benchmark.png")), code_09)
code_09 <- gsub('saveWorkbook\\(.*TableS10.*\\)', 'invisible(NULL)', code_09)
tmp_09 <- tempfile(fileext = ".R")
writeLines(code_09, tmp_09)
local(source(tmp_09, local = TRUE))

# -----------------------------------------------------------------------------
# 6. Re-package Supplementary Tables S1-S10 in Exact Citation Order with
#    Explicit Titles on Row 1 of Every Sheet & STRICTLY ZERO WHITE/HIDDEN TEXT
# -----------------------------------------------------------------------------
cat("=== [6/6] Packaging Titled Supplementary Excel Workbooks S1-S10 ===\n")
tab_map <- list(
  list(src = "TableS1_Master_Cohort_Inventory.xlsx",
       dst = "Supplementary_Table_S1_Master_Cohort_Inventory.xlsx",
       title = "Supplementary Table S1. Master Inventory of All 23 Multi-Omics Cohorts Across Six Anatomical and Clinical Layers"),
  list(src = "TableS2_Phase1_Cutaneous_Signatures.xlsx",
       dst = "Supplementary_Table_S2_Cutaneous_Signatures_and_Specificity.xlsx",
       title = "Supplementary Table S2. Multi-Cohort Cutaneous Differential Expression, Quadruple Specificity Filtering, and External Validation AUCs"),
  list(src = "TableS3_Phase2_SingleCell_BloodSkin.xlsx",
       dst = "Supplementary_Table_S3_Paired_BloodSkin_SingleCell_Deconvolution.xlsx",
       title = "Supplementary Table S3. Paired Blood-to-Skin Single-Cell Deconvolution (GSE291004), M1/M2 Cell-of-Origin Partition, and Ligand-Receptor Circuits"),
  list(src = "TableS9_Phase2B_CosMx_Spatial_Colocalization.xlsx",
       dst = "Supplementary_Table_S4_CosMx_Spatial_Colocalization.xlsx",
       title = "Supplementary Table S4. CosMx Single-Molecule Spatial Transcriptomics (GSE297091) Dermal Architecture, Opposing Micron Gradients, Fixed-Topology Permutations, and 30-um Niche Coupling"),
  list(src = "TableS4_Phase3_MSIS_and_Cascade.xlsx",
       dst = "Supplementary_Table_S5_ThreeCompartment_Cascade_and_MSIS.xlsx",
       title = "Supplementary Table S5. Three-Compartment VEXAS Cascade Calibration, M1/M2 Cross-Organ Partition, and 106-Gene MSIS Axis Definitions"),
  list(src = "TableS5_Phase4_SLI_MDS_Mechanisms.xlsx",
       dst = "Supplementary_Table_S6_NonVEXAS_SLI_MDS_Mechanisms.xlsx",
       title = "Supplementary Table S6. Non-VEXAS SLI-MDS Subtyping Across Four Cohorts, Somatic Mutation Tests, KisSplice Intron Retention, and ERV/TE Correlations"),
  list(src = "TableS6_Phase5_Clinical_Outcomes.xlsx",
       dst = "Supplementary_Table_S7_Clinical_Cytopenia_Mediation_Survival.xlsx",
       title = "Supplementary Table S7. Multivariable Cytopenia, Transfusion Dependence, Causal Mediation, Progression, and Survival Analyses in Non-VEXAS MDS"),
  list(src = "TableS7_Phase6_HMA_and_Drug_Reversal.xlsx",
       dst = "Supplementary_Table_S8_Azacitidine_Remodeling_and_Drug_Reversal.xlsx",
       title = "Supplementary Table S8. Azacitidine Baseline Response, Paired Longitudinal Remodeling, Exploratory GSE295539 Drug Reversal Screen, and Actionable SLI-MDS Targets"),
  list(src = "TableS8_MSIS_Lite_12Gene_Benchmark.xlsx",
       dst = "Supplementary_Table_S9_MSIS_Lite_Clinical_Panel_Benchmark.xlsx",
       title = "Supplementary Table S9. Minimal 12+1-Gene Clinical MSIS-Lite Panel Definition and Cross-Cohort Classification Benchmark"),
  list(src = "TableS10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx",
       dst = "Supplementary_Table_S10_GSE196052_Audit_and_Blood2026_PU1_Benchmark.xlsx",
       title = "Supplementary Table S10. GSE196052 Real-Patient VEXAS CD34+ Lineage Audit, Human Myeloid UBA1-KD Mimicry, and Head-to-Head Benchmark Against Blood 2026 PU.1 Subset D and MDS-L Perturbations")
)

# Dark charcoal text (#111827) on soft pale blue-grey tint (#E8EEF5) -> STRICTLY ZERO WHITE TEXT!
st_title  <- createStyle(fontName = "Arial", fontSize = 11, fontColour = "#111827", textDecoration = "bold", fgFill = "#E8EEF5", halign = "left", valign = "center")
st_header <- createStyle(fontName = "Arial", fontSize = 10, fontColour = "#111827", textDecoration = "bold", fgFill = "#F1F5F9", border = "TopBottom", borderColour = "#64748B")
st_body   <- createStyle(fontName = "Arial", fontSize = 9.5, fontColour = "#111827")

for (item in tab_map) {
  src_p <- file.path(dir_tab, item$src)
  dst_p <- file.path(sub_tab, item$dst)
  shs   <- getSheetNames(src_p)
  wb    <- createWorkbook()
  for (sh in shs) {
    df <- read.xlsx(src_p, sheet = sh)
    addWorksheet(wb, sh)
    # Row 1: Full Table Title + Sheet subtitle (clear caption on EVERY sheet!)
    sheet_cap <- sprintf("%s [Sheet: %s]", item$title, sh)
    writeData(wb, sh, x = data.frame(Title = sheet_cap), startRow = 1, startCol = 1, colNames = FALSE)
    addStyle(wb, sh, st_title, rows = 1, cols = 1:max(1, ncol(df)), gridExpand = TRUE)
    setRowHeights(wb, sh, rows = 1, heights = 24)
    # Row 3+: Table headers & data
    writeData(wb, sh, x = df, startRow = 3, startCol = 1, colNames = TRUE)
    addStyle(wb, sh, st_header, rows = 3, cols = 1:ncol(df), gridExpand = TRUE)
    if (nrow(df) > 0) {
      addStyle(wb, sh, st_body, rows = 4:(3 + nrow(df)), cols = 1:ncol(df), gridExpand = TRUE)
    }
    setColWidths(wb, sh, cols = 1:ncol(df), widths = "auto")
  }
  saveWorkbook(wb, dst_p, overwrite = TRUE)
  cat(sprintf("  Packaged %s (%d sheets)\n", item$dst, length(shs)))
}

cat("\n=== ALL HAEMATOLOGICA SUBMISSION FIGURES & SUPPLEMENTARY TABLES READY! ===\n")
