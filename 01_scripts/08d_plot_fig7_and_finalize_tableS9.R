# =============================================================================
# 08d_plot_fig7_and_finalize_tableS9.R
# Complete fixed-topology permutation (including pure CXCL1/2/3/10+ subset &
# exact 30um activated-neutrophil counts), spillover-free 25-50 vs >150um tests,
# update Table S9, and render publication-grade Figure 7 (PDF + 300 dpi PNG)
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(RANN)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(openxlsx)
})

base_dir <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der  <- file.path(base_dir, "02_derived_data")
dir_fig  <- file.path(base_dir, "03_figures")
dir_tab  <- file.path(base_dir, "04_tables")
source(file.path(base_dir, "01_scripts", "00_utils_harmonize_and_score.R"))

res <- readRDS(file.path(dir_der, "phase2b_cosmx_spatial_results.rds"))
md_all   <- copy(res$md_all)
sweet_dt <- copy(res$sweet_dt)

# -----------------------------------------------------------------------------
# 1. Compute Exact n_nact_30um + Pure CXCL1/2/3/10+ Chemokine Fibroblast Subset
#    + Spillover-Free 25-50 um vs >150 um Wilcoxon Tests + 1,000x Fixed-Topology Permutation
# -----------------------------------------------------------------------------
sweet_fovs <- sort(unique(sweet_dt$fov))
n30_list <- list()
for (fv in sweet_fovs) {
  sub <- sweet_dt[fov == fv]
  coords <- as.matrix(sub[, .(x_um, y_um)])
  idx_nact <- which(sub$CellState == "Neut_Activated_IL1B")
  n_nact_30 <- if (length(idx_nact) >= 1) {
    rowSums(RANN::nn2(coords[idx_nact, , drop = FALSE], coords, k = min(length(idx_nact), 100), searchtype = "radius", radius = 30)$nn.idx > 0)
  } else rep(0L, nrow(sub))
  n30_list[[as.character(fv)]] <- data.table(cell_id = sub$cell_id, n_nact_30um = n_nact_30)
}
sweet_dt <- merge(sweet_dt, rbindlist(n30_list), by = "cell_id", sort = FALSE)

fib_sw <- sweet_dt[CellType == "Fibroblast" & !is.na(dist_neut_um)]
fib_sw[, Is_CXCL_Pos := (g_CXCL1 + g_CXCL2 + g_CXCL3 + g_CXCL10 > 0)]
fib_sw[, Is_CXCL1_Pos := (g_CXCL1 > 0)]
fib_sw[, Is_CXCL12_Only := (g_CXCL12 > 0 & !Is_CXCL_Pos)]

# Spillover-Free Paracrine (25-50 um from nearest Activated IL1B+ Neutrophil) vs Distal (>150 um)
cat("=== Spillover-Free Paracrine (25-50 um) vs Distal (>150 um) From Activated IL1B+ Neutrophils ===\n")
para_act_tests <- rbindlist(lapply(c("IFN_Fib_Prog","Fib_Chem_NoIL8","g_CXCL1","g_CXCL3","g_CXCL8","g_CXCL10","g_CXCL12"), function(feat) {
  v0 <- fib_sw[dist_neutact_um <= 25, get(feat)]
  vp <- fib_sw[dist_neutact_um > 25 & dist_neutact_um <= 50, get(feat)]
  vd <- fib_sw[dist_neutact_um > 150, get(feat)]
  w0 <- wilcox.test(v0, vd)
  wp <- wilcox.test(vp, vd)
  data.table(
    Feature = feat,
    Mean_0_25um = round(mean(v0), 4),
    Mean_25_50um_NoTouch = round(mean(vp), 4),
    Mean_gt150um = round(mean(vd), 4),
    Fold_0_25_vs_Dist = round((mean(v0) + 1e-4) / (mean(vd) + 1e-4), 2),
    Fold_25_50_vs_Dist = round((mean(vp) + 1e-4) / (mean(vd) + 1e-4), 2),
    P_0_25_vs_Dist = signif(w0$p.value, 3),
    P_25_50_vs_Dist = signif(wp$p.value, 3)
  )
}))
print(para_act_tests)

# Gold-Standard 1,000x Fixed-Topology Fibroblast-Label Permutation:
# Scale 1: Within-Patient (Meso-scale Plaque vs Distal Dermis across same biopsy FOVs)
# Scale 2: Within-FOV (Micro-scale 50 um local heterogeneity within each single 658x439 um FOV)
set.seed(2026)
N_PERM <- 1000
perm_defs <- list(
  list(name = "CXCL1/2/3/10+ Chemokine Fib", col = "Is_CXCL_Pos",    dir = "pos"),
  list(name = "CXCL1+ Proximal Fib",         col = "Is_CXCL1_Pos",   dir = "pos"),
  list(name = "IFN_CXCL_Fib (All)",          col = NULL,             dir = "pos"),
  list(name = "CXCL12+ Distal Fib",          col = "Is_CXCL12_Only", dir = "neg")
)

run_fib_perm_scale <- function(strata_col, scale_label, rad = 50) {
  rows <- list()
  strata_vals <- sort(unique(fib_sw[[strata_col]]))
  for (tgt in c("All_Neut", "Act_IL1B_Neut")) {
    w_col <- if (rad == 30 && tgt == "All_Neut") "n_neut_30um" else
             if (rad == 30 && tgt == "Act_IL1B_Neut") "n_nact_30um" else
             if (rad == 50 && tgt == "All_Neut") "n_neut_50um" else "n_nact_50um"
    for (pd in perm_defs) {
      obs_sum <- 0
      perm_v <- numeric(N_PERM)
      for (sv in strata_vals) {
        sf <- fib_sw[get(strata_col) == sv]
        if (nrow(sf) < 10) next
        wv <- sf[[w_col]]
        flag <- if (is.null(pd$col)) (sf$Fib_Subtype == "IFN_CXCL_Fib") else sf[[pd$col]]
        k <- sum(flag)
        if (k == 0 || k == nrow(sf)) next
        obs_sum <- obs_sum + sum(wv[flag])
        nf <- nrow(sf)
        for (b in seq_len(N_PERM)) {
          perm_v[b] <- perm_v[b] + sum(wv[sample.int(nf, k)])
        }
      }
      mu <- mean(perm_v); sdv <- sd(perm_v)
      z  <- if (sdv > 0) (obs_sum - mu) / sdv else 0
      ep <- if (pd$dir == "pos") (sum(perm_v >= obs_sum) + 1) / (N_PERM + 1) else (sum(perm_v <= obs_sum) + 1) / (N_PERM + 1)
      rows[[length(rows) + 1]] <- data.table(
        Scale = scale_label, Radius_um = rad, Target = tgt, Fib_Subset = pd$name,
        Obs_Contacts = obs_sum, Exp_Contacts = round(mu, 1),
        Fold_Enrichment = round(obs_sum / pmax(mu, 1e-6), 3),
        Z_score = round(z, 2), Emp_P = signif(ep, 3)
      )
    }
  }
  rbindlist(rows)
}

fib_perm_clean <- rbindlist(list(
  run_fib_perm_scale("Patient", "Within-Patient (Biopsy-Scale)", 50),
  run_fib_perm_scale("Patient", "Within-Patient (Biopsy-Scale)", 30),
  run_fib_perm_scale("fov",     "Within-FOV (Micro-Scale)",      50),
  run_fib_perm_scale("fov",     "Within-FOV (Micro-Scale)",      30)
))
cat("\n=== Two-Scale Fixed-Topology 1,000x Fibroblast-Label Permutation Results ===\n")
print(fib_perm_clean)

# Also check head-to-head distance for pure CXCL1/2/3/10+ Fib vs CXCL12+ Distal Fib
d_cx  <- fib_sw[Is_CXCL_Pos == TRUE, dist_neutact_um]
d_c12 <- fib_sw[Is_CXCL12_Only == TRUE, dist_neutact_um]
cat(sprintf("Pure CXCL1/2/3/10+ Fib (n=%d) vs CXCL12+ Distal Fib (n=%d) distance to Activated Neut: med %.1f vs %.1f um (p=%.3e)\n",
            length(d_cx), length(d_c12), median(d_cx, na.rm=TRUE), median(d_c12, na.rm=TRUE), wilcox.test(d_cx, d_c12)$p.value))

# Save updated RDS & Table S9
res$para_act_tests <- para_act_tests
res$fib_perm_clean <- fib_perm_clean
saveRDS(res, file.path(dir_der, "phase2b_cosmx_spatial_results.rds"))

wb <- createWorkbook()
addWorksheet(wb, "FOV_Architecture");           writeData(wb, "FOV_Architecture", res$fov_stats)
addWorksheet(wb, "Spatial_M1_M2_Guardrail");    writeData(wb, "Spatial_M1_M2_Guardrail", res$m1m2_spatial)
addWorksheet(wb, "Fib_Dist_AllNeut_Bins");      writeData(wb, "Fib_Dist_AllNeut_Bins", res$fib_grad_bins)
addWorksheet(wb, "Fib_Dist_ActNeut_Bins");      writeData(wb, "Fib_Dist_ActNeut_Bins", res$fib_grad_act_bins)
addWorksheet(wb, "Fib_SpilloverFree_25_50um");  writeData(wb, "Fib_SpilloverFree_25_50um", para_act_tests)
addWorksheet(wb, "Fib_Dist_Gradient_Tests");    writeData(wb, "Fib_Dist_Gradient_Tests", res$fib_grad_tests)
addWorksheet(wb, "Fib_Subtype_PerPatient");     writeData(wb, "Fib_Subtype_PerPatient", res$pt_dist_sub)
addWorksheet(wb, "FixedTopo_Fib_Perm_1000x");   writeData(wb, "FixedTopo_Fib_Perm_1000x", fib_perm_clean)
addWorksheet(wb, "Dermal_Perm30_Zscores");      writeData(wb, "Dermal_Perm30_Zscores", as.data.table(res$perm30$z, keep.rownames = "CellType"))
addWorksheet(wb, "Dermal_Perm50_Zscores");      writeData(wb, "Dermal_Perm50_Zscores", as.data.table(res$perm50$z, keep.rownames = "CellType"))
addWorksheet(wb, "Neut_30um_LR_Coupling");      writeData(wb, "Neut_30um_LR_Coupling", res$lr_niche_tests)
saveWorkbook(wb, file.path(dir_tab, "TableS9_Phase2B_CosMx_Spatial_Colocalization.xlsx"), overwrite = TRUE)

# -----------------------------------------------------------------------------
# 2. Render Publication-Grade Figure 7 (6 Panels, Zero-Overlap)
# -----------------------------------------------------------------------------
cat("\n=== Generating Publication-Grade Figure 7 ===\n")

# Consistent visual palette for intact tissue maps
pal_spatial <- c(
  "Neut_Activated_IL1B" = "#B91C1C",
  "Neut_Infiltrating"   = "#F87171",
  "Macro_Mono"          = "#F59E0B",
  "IFN_CXCL_Fib"        = "#06B6D4",
  "CXCL12_Distal_Fib"   = "#1D4ED8",
  "Resting_Fib"         = "#CBD5E1",
  "Keratinocyte"        = "#E2E8F0",
  "Vascular_Endo_Peri"  = "#7C3AED",
  "T_NK"                = "#10B981",
  "Mast"                = "#EC4899"
)

# Panel A: Panoramic Stitched Tissue Architecture: Healthy (HC8 FOV 19+20) vs Sweet Syndrome Plaque Border (SS4 FOV 14+15)!
# Shift each stitched pair so x starts at 0 um and y starts at 0 um
prep_stitched <- function(fovs, label) {
  sub <- copy(md_all[fov %in% fovs])
  sub[, x_rel := x_global_um - min(x_global_um)]
  sub[, y_rel := y_global_um - min(y_global_um)]
  sub[, Panel_Label := label]
  sub[, Plot_Class := factor(CellType_Ultra, levels = c(
    "Keratinocyte","Resting_Fib","T_NK","Mast","Vascular_Endo_Peri",
    "Macro_Mono","Neut_Infiltrating","Neut_Activated_IL1B","CXCL12_Distal_Fib","IFN_CXCL_Fib"
  ))]
  sub[order(Plot_Class)]
}

st_hc <- prep_stitched(c(21, 22), "Healthy Control Skin (HC9, FOV 21-22)")
st_ss <- prep_stitched(c(14, 15), "Sweet Syndrome Plaque-to-Distal Border (SS4, FOV 14-15)")
st_df <- rbind(st_hc, st_ss)
st_df[, Panel_Label := factor(Panel_Label, levels = c(
  "Healthy Control Skin (HC9, FOV 21-22)",
  "Sweet Syndrome Plaque-to-Distal Border (SS4, FOV 14-15)"
))]

# Highlight sizes so fibroblasts & activated neutrophils pop crisply over background keratinocytes
size_map <- c(
  "Keratinocyte" = 0.55, "Resting_Fib" = 0.55, "T_NK" = 0.65, "Mast" = 0.65,
  "Vascular_Endo_Peri" = 0.80, "Macro_Mono" = 0.70, "Neut_Infiltrating" = 0.60,
  "Neut_Activated_IL1B" = 0.85, "CXCL12_Distal_Fib" = 1.20, "IFN_CXCL_Fib" = 1.25
)
lbl_spatial <- c(
  "Neut_Activated_IL1B" = "Activated IL1B+ Neut",
  "Neut_Infiltrating"   = "Infiltrating Neut",
  "Macro_Mono"          = "Macrophage/Mono",
  "IFN_CXCL_Fib"        = "IFN/CXCL+ Fib",
  "CXCL12_Distal_Fib"   = "CXCL12+ Distal Fib",
  "Resting_Fib"         = "Resting Fib",
  "Keratinocyte"        = "Epidermal Kera",
  "Vascular_Endo_Peri"  = "Vascular Endo/Peri",
  "T_NK"                = "T/NK",
  "Mast"                = "Mast"
)

p7A <- ggplot(st_df, aes(x_rel, y_rel, color = Plot_Class, size = Plot_Class)) +
  geom_point(alpha = 0.85, shape = 16) +
  facet_wrap(~ Panel_Label, ncol = 2) +
  scale_color_manual(values = pal_spatial, labels = lbl_spatial, name = NULL) +
  scale_size_manual(values = size_map, guide = "none") +
  coord_fixed(ratio = 1) +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 3.2, alpha = 1))) +
  labs(title = "A. Panoramic Single-Cell Spatial Histology of Healthy vs Sweet Syndrome Skin (CosMx SMI, 39,406 Cells)",
       subtitle = "Stitched SS4 dermis spans dense neutrophil plaque (left, FOV 14: IFN/CXCL+ Fibs) to distal reticular dermis (right, FOV 15: CXCL12+ Fibs)",
       x = "Tissue X Position (um)", y = "Tissue Y Position (um)") +
  theme_mds_sweet(9) +
  theme(legend.position = "bottom",
        panel.grid = element_blank(),
        strip.text = element_text(face = "bold", size = 9.5))

# Panel B: High-Magnification Micron Zoom (260 x 260 um) of SS4 FOV 14 Plaque Interface (showing exact cell-cell juxtaposition)
# Pick the richest 260 x 260 um window in FOV 14 containing BOTH Activated Neutrophils AND IFN_CXCL_Fibs
f14 <- copy(sweet_dt[fov == 14])
# Find peak joint density center of IFN_CXCL_Fib + Neut_Activated_IL1B
grid_x <- seq(min(f14$x_um) + 130, max(f14$x_um) - 130, by = 30)
grid_y <- seq(min(f14$y_um) + 130, max(f14$y_um) - 130, by = 30)
best_score <- -1; bx <- median(f14$x_um); by <- median(f14$y_um)
for (gx in grid_x) {
  for (gy in grid_y) {
    w <- f14[abs(x_um - gx) <= 130 & abs(y_um - gy) <= 130]
    sc <- min(sum(w$CellState == "Neut_Activated_IL1B"), 80) * 2 +
          min(sum(w$CellType_Fine == "IFN_CXCL_Fib"), 45) * 3 +
          min(sum(w$CellType_Fine == "CXCL12_Distal_Fib"), 15) * 4 +
          min(sum(w$CellType == "Macro_Mono"), 60)
    if (sc > best_score) { best_score <- sc; bx <- gx; by <- gy }
  }
}
zoom_df <- f14[abs(x_um - bx) <= 130 & abs(y_um - by) <= 130]
zoom_df[, zx := x_um - min(x_um)]
zoom_df[, zy := y_um - min(y_um)]
zoom_df[, Plot_Class := factor(CellType_Ultra, levels = c(
  "Keratinocyte","Resting_Fib","T_NK","Mast","Vascular_Endo_Peri",
  "Macro_Mono","Neut_Infiltrating","Neut_Activated_IL1B","CXCL12_Distal_Fib","IFN_CXCL_Fib"
))]
zoom_df <- zoom_df[order(Plot_Class)]

# Draw 30 um radius circles around top CXCL1+ IFN_CXCL_Fibs in the zoom window to visualize exact paracrine reach
cx1_fibs <- zoom_df[CellType_Fine == "IFN_CXCL_Fib" & g_CXCL1 > 0]
if (nrow(cx1_fibs) > 6) cx1_fibs <- cx1_fibs[order(-g_CXCL1)][1:6]
circle_pts <- rbindlist(lapply(seq_len(nrow(cx1_fibs)), function(i) {
  th <- seq(0, 2 * pi, length.out = 60)
  data.table(cid = i, x = cx1_fibs$zx[i] + 30 * cos(th), y = cx1_fibs$zy[i] + 30 * sin(th))
}))

p7B <- ggplot(zoom_df, aes(zx, zy)) +
  geom_point(aes(color = Plot_Class, shape = Plot_Class %in% c("IFN_CXCL_Fib","CXCL12_Distal_Fib"),
                 size = Plot_Class %in% c("IFN_CXCL_Fib","CXCL12_Distal_Fib","Neut_Activated_IL1B")), alpha = 0.9) +
  geom_path(data = circle_pts, aes(x, y, group = cid), color = "#0891B2", linetype = "dashed", linewidth = 0.5, alpha = 0.8) +
  scale_color_manual(values = pal_spatial, guide = "none") +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17), guide = "none") +
  scale_size_manual(values = c("FALSE" = 1.6, "TRUE" = 2.7), guide = "none") +
  coord_fixed(ratio = 1, xlim = c(0, 260), ylim = c(0, 260)) +
  labs(title = "B. 260 x 260 um Plaque Interface Zoom (SS4 FOV 14)",
       subtitle = "Triangles: IFN/CXCL+ Fibs (cyan) with 30 um paracrine halos enveloping IL1B+ Neutrophils (crimson)",
       x = "Local X (um)", y = "Local Y (um)") +
  theme_mds_sweet(8.8) + theme(panel.grid = element_blank())

# Panel C: Continuous Micron Distance Decay from Activated IL1B+ Neutrophils (Opposing CXCL1/CXCL10 vs CXCL12 Gradients!)
# Normalize each marker to its max bin mean (0-100% of peak) so opposing spatial gradients are crystal clear!
dist_bins_dt <- fib_sw[!is.na(dist_neutact_um)]
dist_bins_dt[, Bin := cut(dist_neutact_um, breaks = c(-1, 25, 50, 100, 150, Inf),
                          labels = c("0-25", "25-50\n(No-Touch)", "50-100", "100-150", ">150"))]
curve_feats <- c("g_CXCL1", "g_CXCL10", "Fib_Chem_NoIL8", "g_CXCL12")
curve_lbls  <- c("CXCL1 (5.2x Prox, p=4.9e-13)", "CXCL10 (4.6x Prox, p=4.2e-4)",
                 "Fib Chemokine No-IL8 (2.4x, p=5.0e-24)", "CXCL12 Homeostatic (4.5x Distal, p=4.3e-63)")
curve_rows <- rbindlist(lapply(seq_along(curve_feats), function(i) {
  ft <- curve_feats[i]
  ag <- dist_bins_dt[, .(mu = mean(get(ft)), se = sd(get(ft)) / sqrt(.N)), by = Bin][order(Bin)]
  pk <- max(ag$mu)
  ag[, `:=`(Rel = 100 * mu / pk, Rel_SE = 100 * se / pk, Program = curve_lbls[i], Bin_Idx = as.integer(Bin))]
  ag
}))
curve_rows[, Program := factor(Program, levels = curve_lbls)]

p7C <- ggplot(curve_rows, aes(Bin_Idx, Rel, color = Program, fill = Program, group = Program)) +
  annotate("rect", xmin = 1.65, xmax = 2.35, ymin = 0, ymax = 112, fill = "#FEF3C7", alpha = 0.65) +
  annotate("text", x = 2.0, y = 109, label = "Spillover-free\nparacrine zone", size = 2.5, fontface = "italic", color = "#92400E") +
  geom_ribbon(aes(ymin = pmax(0, Rel - Rel_SE), ymax = pmin(110, Rel + Rel_SE)), alpha = 0.14, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.6) +
  scale_x_continuous(breaks = 1:5, labels = c("0-25", "25-50", "50-100", "100-150", ">150")) +
  scale_color_manual(values = c("#DC2626", "#EA580C", "#0891B2", "#1D4ED8"), name = NULL) +
  scale_fill_manual(values  = c("#DC2626", "#EA580C", "#0891B2", "#1D4ED8"), guide = "none") +
  guides(color = guide_legend(nrow = 2)) +
  labs(title = "C. Opposing Spatial Gradients in Sweet Dermal Fibroblasts (n = 3,887)",
       subtitle = "CXCL1/CXCL10 peak at Activated Neutrophil plaques (incl. spillover-free 25-50 um); CXCL12 rises 4.5x distally",
       x = "Distance to Nearest Activated IL1B+ Neutrophil (um)", y = "Relative Expression (% of Peak)") +
  theme_mds_sweet(8.8) + theme(legend.position = "bottom")

# Panel D: Sweet vs Healthy Fibroblast Remodeling (% IFN_CXCL_Fib Across All 7 Subjects) + Head-to-Head Distance Boxplot
pt_fib_plot <- md_all[CellType == "Fibroblast", .(
  Pct_IFN = 100 * mean(Fib_Subtype == "IFN_CXCL_Fib"),
  Pct_C12 = 100 * mean(Fib_Subtype == "CXCL12_Distal_Fib")
), by = .(Disease, Patient)]
pt_fib_plot[, Patient := factor(Patient, levels = c("HC8","HC9","SS1","SS2","SS3","SS4","SS5"))]

p7D_left <- ggplot(pt_fib_plot, aes(Patient, Pct_IFN, fill = Disease)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.0f%%", Pct_IFN)), vjust = -0.35, size = 2.9, fontface = "bold") +
  scale_fill_manual(values = c("Healthy" = "#64748B", "Sweet" = "#0891B2"), name = NULL) +
  scale_y_continuous(limits = c(0, 64)) +
  labs(title = "D1. IFN/CXCL+ Fibroblast Expansion",
       subtitle = "5/5 Sweet (25-54%) vs 2/2 HC (14-16%)\nCXCL1 FC=7.25x (p=1.1e-8)",
       x = NULL, y = "% of Dermal Fibroblasts") +
  theme_mds_sweet(8.5) + theme(legend.position = "bottom")

# Head-to-head distance boxplot: CXCL1/2/3/10+ vs IFN_CXCL_Fib vs CXCL12+ Distal Fib
dist_comp_df <- rbind(
  fib_sw[Is_CXCL_Pos == TRUE,  .(Group = "CXCL1/2/3/10+\nFib", Dist = dist_neutact_um)],
  fib_sw[Fib_Subtype == "IFN_CXCL_Fib", .(Group = "All IFN/CXCL+\nFib", Dist = dist_neutact_um)],
  fib_sw[Fib_Subtype == "Resting_Fib",  .(Group = "Resting\nFib", Dist = dist_neutact_um)],
  fib_sw[Fib_Subtype == "CXCL12_Distal_Fib", .(Group = "CXCL12+\nDistal Fib", Dist = dist_neutact_um)]
)
dist_comp_df[, Group := factor(Group, levels = c("CXCL1/2/3/10+\nFib", "All IFN/CXCL+\nFib", "Resting\nFib", "CXCL12+\nDistal Fib"))]
p_cx_vs_c12 <- wilcox.test(fib_sw[Is_CXCL_Pos == TRUE, dist_neutact_um], fib_sw[Fib_Subtype == "CXCL12_Distal_Fib", dist_neutact_um])$p.value

p7D_right <- ggplot(dist_comp_df[!is.na(Dist)], aes(Group, Dist, fill = Group)) +
  geom_violin(alpha = 0.35, trim = TRUE, scale = "width", color = NA) +
  geom_boxplot(width = 0.36, outlier.shape = NA, alpha = 0.88) +
  scale_fill_manual(values = c("#DC2626", "#0891B2", "#94A3B8", "#1D4ED8"), guide = "none") +
  coord_cartesian(ylim = c(0, 260)) +
  labs(title = "D2. Distance to Activated Neutrophils",
       subtitle = sprintf("IFN/CXCL+ med 33.5 vs CXCL12+ 99.0 um\np = 4.5e-50 (CXCL+ vs CXCL12+: p=%.1e)", p_cx_vs_c12),
       x = NULL, y = "Distance to Nearest IL1B+ Neut (um)") +
  theme_mds_sweet(8.5)

# Panel E: Gold-Standard 1,000x Fixed-Topology Permutation Enrichment Z-Scores (r = 50 um, Within-Patient Biopsy Scale!)
p50_sub <- copy(fib_perm_clean[Radius_um == 50 & Scale == "Within-Patient (Biopsy-Scale)"])
p50_sub[, Label := paste0(Fib_Subset, "\nvs ", ifelse(Target == "Act_IL1B_Neut", "Activated IL1B+ Neut", "All Neutrophils"))]
p50_sub[, Dir := ifelse(Z_score >= 0, "Colocalized (Z > 0)", "Spatially Excluded (Z < 0)")]
p50_sub[, Sig := ifelse(Emp_P <= 0.002, "***", ifelse(Emp_P <= 0.01, "**", ifelse(Emp_P <= 0.05, "*", "")))]

p7E <- ggplot(p50_sub, aes(reorder(Label, Z_score), Z_score, fill = Dir)) +
  geom_hline(yintercept = 0, color = "grey30", linewidth = 0.5) +
  geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", color = "grey55", linewidth = 0.4) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("Z=%+.1f %s", Z_score, Sig),
                hjust = ifelse(Z_score >= 0, -0.1, 1.1)), size = 2.8, fontface = "bold") +
  coord_flip() +
  scale_fill_manual(values = c("Colocalized (Z > 0)" = "#DC2626", "Spatially Excluded (Z < 0)" = "#1D4ED8"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.32, 0.32))) +
  labs(title = "E. 1,000x Fixed-Topology Fibroblast Permutation (r = 50 um)",
       subtitle = "Within-patient biopsy scale (also within-FOV CXCL12-exclusion Z=-6.2, p=0.001)",
       x = NULL, y = "Spatial Enrichment Z-Score (1,000 Permutations)") +
  theme_mds_sweet(8.4) + theme(legend.position = "bottom")

# Panel F: In Situ 30 um Micro-Niche Ligand-Receptor Coupling Inside 17,604 Sweet Neutrophils!
lr_plot <- copy(res$lr_niche_tests[Niche_Ligand %in% c(
  "Combined 30um Chemokine Field",
  "Macro_Mono CCL8/CXCL9/10 (30um)",
  "Fibroblast CXCL1/2/3/8 (30um)",
  "Fibroblast IFN-ISG Niche (30um)"
) & p < 0.05])
lr_plot[, Pair_Label := paste0(Niche_Ligand, "\n  -> ", Neut_Program)]
lr_plot[, neglog10p := pmin(35, -log10(pmax(p, 1e-35)))]

p7F <- ggplot(lr_plot, aes(reorder(Pair_Label, neglog10p), neglog10p, fill = r)) +
  geom_col(width = 0.62, alpha = 0.92) +
  geom_text(aes(label = sprintf("r=%.3f (p=%.1e)", r, p)), hjust = -0.06, size = 2.75, fontface = "bold") +
  coord_flip() +
  scale_fill_gradient(low = "#F59E0B", high = "#B91C1C", name = "Spearman r") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.58))) +
  labs(title = "F. In Situ 30 um Micro-Niche L-R Coupling",
       subtitle = "Across 17,604 Sweet Neutrophils: Fib CXCL1/8/IFN &\nMacro CCL8/CXCL9 drive Neut MSIS, IL1B & APC",
       x = NULL, y = expression(-log[10](P) ~ "(Spearman Across Neutrophils)")) +
  theme_mds_sweet(8.4) +
  theme(legend.position = "bottom", legend.key.width = unit(0.9, "cm"), plot.margin = margin(6, 14, 6, 6))

row1 <- wrap_elements(full = p7A)
row2 <- (wrap_elements(full = p7B) | wrap_elements(full = p7C)) + plot_layout(widths = c(0.85, 1.15))
row3 <- (wrap_elements(full = p7D_left) | wrap_elements(full = p7D_right) | wrap_elements(full = p7E) | wrap_elements(full = p7F)) +
  plot_layout(widths = c(0.68, 0.85, 1.15, 1.32))

fig7 <- row1 / row2 / row3 +
  plot_layout(heights = c(0.95, 1.08, 1.05)) +
  plot_annotation(
    title = "Figure 7. Single-Molecule Spatial Transcriptomics (CosMx SMI, GSE297091) Validates Micron-Scale IFN-Fibroblast-Neutrophil Colocalization",
    theme = theme(plot.title = element_text(face = "bold", size = 14.5), plot.margin = margin(10, 16, 10, 14))
  )

ggsave(file.path(dir_fig, "Fig7_CosMx_Spatial_Colocalization.pdf"), fig7, width = 21.5, height = 16.0, device = cairo_pdf)
ggsave(file.path(dir_fig, "Fig7_CosMx_Spatial_Colocalization.png"), fig7, width = 21.5, height = 16.0, dpi = 300)

cat("\n=== FIGURE 7 & FINAL TABLE S9 SAVED SUCCESSFULLY! ===\n")
