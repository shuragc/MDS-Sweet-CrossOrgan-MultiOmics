# =============================================================================
# Phase 0 (Local MDS Assets): Standardize, HGNC-Harmonize, and Deduplicate
# All 8 Local MDS BM & HMA Cohorts in C:\omics_data_repos
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(edgeR)
  library(DESeq2)
})

source("c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet/01_scripts/00_utils_harmonize_and_score.R")
ws <- "c:/Users/guoch/OneDrive/01-研究/2026-40 MDS sweet"
dir_der <- file.path(ws, "02_derived_data")

mapper <- if (file.exists(file.path(dir_der, "hgnc_mapper.rds"))) {
  readRDS(file.path(dir_der, "hgnc_mapper.rds"))
} else {
  build_hgnc_mapper()
}

# -----------------------------------------------------------------------------
# 1. GSE298019 / GSE298020 (Blood 2026, n=357 MDS/sAML)
# -----------------------------------------------------------------------------
cat("=== [1/8] GSE298019/298020 (n=357) ===\n")
meta298 <- as.data.table(read_excel("C:/omics_data_repos/GSE298020/非测序数据/BLOOD_BLD-2025-030760-mmc2.xlsx"))
e298_raw <- fread("C:/omics_data_repos/GSE298019/测序数据/GSE298019_MDS-sAML-357patients.logCPM.matrix.tsv.gz")
g298 <- harmonize_symbols(e298_raw[[1]], mapper)
m298 <- as.matrix(e298_raw[, -1, with = FALSE])
storage.mode(m298) <- "numeric"
m298 <- collapse_matrix_by_gene(m298, g298, mode = "max_mean")

# Match sample names between expression cols (e.g. LR_patient_sample_3) and mmc2 Patient (e.g. LR_MDS_3)
norm_id_298 <- function(x) {
  # Map LR_patient_sample_3 -> LR_3; HR_patient_sample_12 -> HR_12; AML_patient_sample_1 -> AML_1
  # Map LR_MDS_3 -> LR_3; HR_MDS_12 -> HR_12; sAML_1 or AML_1 -> AML_1
  y <- gsub("patient_sample_", "", x)
  y <- gsub("_MDS_", "_", y)
  y <- gsub("^sAML_", "AML_", y)
  y <- gsub("^MDS_", "", y)
  y
}
expr_key <- norm_id_298(colnames(m298))
meta_key <- norm_id_298(meta298$Patient)
match_idx <- match(expr_key, meta_key)
cat(sprintf("  Matched %d / %d expression samples to clinical mmc2\n", sum(!is.na(match_idx)), ncol(m298)))
# Fallback check if some didn't match
if (sum(is.na(match_idx)) > 0) {
  cat("  Unmatched expr sample examples:", paste(head(colnames(m298)[is.na(match_idx)], 8), collapse = ", "), "\n")
  cat("  Unmatched meta Patient examples:", paste(head(meta298$Patient[!(seq_len(nrow(meta298)) %in% match_idx)], 8), collapse = ", "), "\n")
  # Try matching on trailing integer + prefix
  ek2 <- sub("^([A-Za-z]+).*?(\\d+)$", "\\1_\\2", colnames(m298))
  mk2 <- sub("^([A-Za-z]+).*?(\\d+)$", "\\1_\\2", meta298$Patient)
  match_idx2 <- match(ek2, mk2)
  cat(sprintf("  Regex fallback matched %d / %d\n", sum(!is.na(match_idx2)), ncol(m298)))
  if (sum(!is.na(match_idx2)) > sum(!is.na(match_idx))) match_idx <- match_idx2
}
ok298 <- !is.na(match_idx)
meta298_aligned <- copy(meta298[match_idx[ok298]])
meta298_aligned[, expr_id := colnames(m298)[ok298]]
m298 <- m298[, ok298, drop = FALSE]
cat("  Final GSE298019:", nrow(m298), "genes x", ncol(m298), "samples\n")

# -----------------------------------------------------------------------------
# 2. GSE220518 (LR-MDS n=192 + KisSplice events)
# -----------------------------------------------------------------------------
cat("\n=== [2/8] GSE220518 (LR-MDS) ===\n")
meta220 <- fread("C:/omics_data_repos/GSE220518/非测序数据/meta_MDS.txt")
raw220 <- fread("C:/omics_data_repos/GSE220518/测序数据/count_MDS.txt")
g220_ens <- ensembl_to_hgnc(raw220$gene_id, mapper)
g220_sym <- harmonize_symbols(raw220$gene_name, mapper)
g220 <- ifelse(!is.na(g220_ens) & g220_ens != "", g220_ens, g220_sym)
cnt220 <- as.matrix(raw220[, -c(1, 2), with = FALSE])
storage.mode(cnt220) <- "numeric"
cnt220 <- collapse_matrix_by_gene(cnt220, g220, mode = "sum")
common220 <- intersect(meta220$UPN, colnames(cnt220))
meta220 <- meta220[match(common220, UPN)]
cnt220 <- cnt220[, common220, drop = FALSE]
dge220 <- DGEList(counts = cnt220)
dge220 <- calcNormFactors(dge220)
logcpm220 <- cpm(dge220, log = TRUE, prior.count = 1)
cat("  Final GSE220518:", nrow(logcpm220), "genes x", ncol(logcpm220), "samples\n")

# -----------------------------------------------------------------------------
# 3. GSE114922 (BM CD34+ RNA-seq, 82 MDS + 8 HC)
# -----------------------------------------------------------------------------
cat("\n=== [3/8] GSE114922 (BM CD34+ RNA-seq) ===\n")
meta114 <- fread("C:/omics_data_repos/GSE114922/非测序数据/GSE114922_CD34_metadata_enriched.csv")
tpm114 <- fread("C:/omics_data_repos/GSE114922/测序数据/GSE114922_TPM_table.txt.gz")
g114 <- ensembl_to_hgnc(tpm114$ensembl_ID, mapper)
m114_raw <- as.matrix(tpm114[, -1, with = FALSE])
storage.mode(m114_raw) <- "numeric"
m114 <- collapse_matrix_by_gene(m114_raw, g114, mode = "sum")
m114 <- log2(m114 + 1)
common114 <- intersect(meta114$title, colnames(m114))
meta114 <- meta114[match(common114, title)]
m114 <- m114[, common114, drop = FALSE]
cat("  Final GSE114922:", nrow(m114), "genes x", ncol(m114), "samples (MDS:", sum(meta114$`characteristic_disease status` == "Myelodysplastic Syndrome"), ", HC:", sum(meta114$`characteristic_disease status` == "Healthy"), ")\n")

# -----------------------------------------------------------------------------
# 4. GSE58831 (BM CD34+ GPL570 Microarray, 159 MDS + 17 HC) + Exact Overlap Audit
# -----------------------------------------------------------------------------
cat("\n=== [4/8] GSE58831 (BM CD34+ GPL570) & Deduplication vs GSE114922 ===\n")
meta58 <- as.data.table(read_excel("C:/omics_data_repos/GSE58831/非测序数据/GSE58831_clinical_survival.xlsx"))
e58_raw <- fread("C:/omics_data_repos/GSE58831/非测序数据/GSE58831_processed_log2_GCRMA.tsv.gz")
gpl570 <- fread("C:/omics_data_repos/GPL570/非测序数据/CLL遗传转录组_2026-12-05/metadata/GPL570_unambiguous_probe_gene_map.tsv")
cat("  GPL570 map cols:", paste(names(gpl570), collapse = ", "), "rows:", nrow(gpl570), "\n")
pcol <- names(gpl570)[1]; scol <- names(gpl570)[2]
g570_map <- setNames(harmonize_symbols(gpl570[[scol]], mapper), gpl570[[pcol]])

m58_probe <- as.matrix(e58_raw[, -1, with = FALSE])
storage.mode(m58_probe) <- "numeric"
sym58 <- unname(g570_map[e58_raw$ID_REF])
m58 <- collapse_matrix_by_gene(m58_probe, sym58, mode = "max_mean")
common58 <- intersect(meta58$GEOID, colnames(m58))
meta58 <- meta58[match(common58, GEOID)]
m58 <- m58[, common58, drop = FALSE]

# Fingerprint overlap check vs GSE114922 using (Age, Sex, Hb, PLT, ANC) exact matching!
# Notice both are Oxford (Pellagatti/Boultwood) cohorts; flag any patient with identical (Age, Sex, Hb, PLT)
g11_fp <- meta114[`characteristic_disease status` == "Myelodysplastic Syndrome", .(
  id114 = title,
  age114 = suppressWarnings(as.numeric(age_reported)),
  sex114 = toupper(substr(as.character(sex_reported), 1, 1)),
  hb114  = suppressWarnings(round(as.numeric(Hb_reported), 1)),
  plt114 = suppressWarnings(round(as.numeric(platelets_reported), 0)),
  anc114 = suppressWarnings(round(as.numeric(neutrophils_reported), 1))
)]

g58_fp <- meta58[, .(
  GEOID, PDID, Type,
  age58 = suppressWarnings(as.numeric(Age)),
  sex58 = toupper(substr(as.character(Gender), 1, 1)),
  hb58  = suppressWarnings(round(as.numeric(Haemoglobin), 1)),
  plt58 = suppressWarnings(round(as.numeric(Platelet_count), 0)),
  anc58 = suppressWarnings(round(as.numeric(Absoulte_neutrophile_count), 1))
)]
# Match on exact (sex, hb, plt) where age within +/- 1 year
ov_hits <- character()
for (i in seq_len(nrow(g58_fp))) {
  if (is.na(g58_fp$hb58[i]) || is.na(g58_fp$plt58[i])) next
  hit <- g11_fp[sex114 == g58_fp$sex58[i] & abs(hb114 - g58_fp$hb58[i]) <= 0.15 & abs(plt114 - g58_fp$plt58[i]) <= 2 &
                (is.na(age114) | is.na(g58_fp$age58[i]) | abs(age114 - g58_fp$age58[i]) <= 2)]
  if (nrow(hit) > 0) ov_hits <- c(ov_hits, g58_fp$GEOID[i])
}
meta58[, potential_overlap_GSE114922 := GEOID %in% ov_hits]
cat(sprintf("  Final GSE58831: %d genes x %d samples | Potential clinical-fingerprint overlap with GSE114922: %d samples\n",
            nrow(m58), ncol(m58), length(ov_hits)))

# -----------------------------------------------------------------------------
# 5. GSE274999 (AZA baseline + D8 + C6 + oral AZA, n=52)
# -----------------------------------------------------------------------------
cat("\n=== [5/8] GSE274999 (AZA Longitudinal, n=52) ===\n")
meta274 <- parse_geo_series_matrix_meta("C:/omics_data_repos/GSE274999/非测序数据/GSE274999_series_matrix.txt.gz")
raw274 <- fread("C:/omics_data_repos/GSE274999/测序数据/GSE274999_oralAZA-STAR-counts.txt.gz")
g274 <- ensembl_to_hgnc(raw274$Geneid, mapper)
cnt274_raw <- as.matrix(raw274[, -(1:6), with = FALSE])
storage.mode(cnt274_raw) <- "numeric"
# Clean colnames to match description (e.g. JT184)
c274_clean <- sub(".*(JT\\d+).*", "\\1", colnames(cnt274_raw))
colnames(cnt274_raw) <- c274_clean
common274 <- intersect(meta274$description, colnames(cnt274_raw))
meta274 <- meta274[match(common274, description)]
cnt274 <- collapse_matrix_by_gene(cnt274_raw[, common274, drop = FALSE], g274, mode = "sum")
colnames(cnt274) <- meta274$geo_accession
dge274 <- calcNormFactors(DGEList(counts = cnt274))
logcpm274 <- cpm(dge274, log = TRUE, prior.count = 1)
meta274[, patient_id := sub("_.*$", "", title)]
cat("  Final GSE274999:", nrow(logcpm274), "genes x", ncol(logcpm274), "samples\n")

# -----------------------------------------------------------------------------
# 6. GSE76203 (AZA Pre + C6D28, n=33)
# -----------------------------------------------------------------------------
cat("\n=== [6/8] GSE76203 (AZA Pre/C6D28, n=33) ===\n")
meta76 <- fread("C:/omics_data_repos/GSE76203/非测序数据/GSE76203_clin.txt")
raw76 <- fread("C:/omics_data_repos/GSE76203/测序数据/GSE76203.txt")
g76 <- ensembl_to_hgnc(raw76[[1]], mapper)
cnt76 <- as.matrix(raw76[, -1, with = FALSE])
storage.mode(cnt76) <- "numeric"
cnt76 <- collapse_matrix_by_gene(cnt76, g76, mode = "sum")
common76 <- intersect(meta76$geo_accession, colnames(cnt76))
meta76 <- meta76[match(common76, geo_accession)]
cnt76 <- cnt76[, common76, drop = FALSE]
cnt76 <- cnt76[rowSums(is.na(cnt76)) == 0, , drop = FALSE]
# Check if counts or log-normalized
if (max(cnt76, na.rm = TRUE) > 100 && all(cnt76 >= 0, na.rm = TRUE)) {
  logcpm76 <- cpm(calcNormFactors(DGEList(counts = round(cnt76))), log = TRUE, prior.count = 1)
} else {
  logcpm76 <- cnt76
}
meta76[, patient_id := sub(" .*$", "", title)]
cat("  Final GSE76203:", nrow(logcpm76), "genes x", ncol(logcpm76), "samples\n")

# -----------------------------------------------------------------------------
# 7. GSE272173 (Paired PRE/POST-AZA with Blast-R & Hematological-R HI, n=31)
# -----------------------------------------------------------------------------
cat("\n=== [7/8] GSE272173 (Paired PRE/POST-AZA + HI) ===\n")
raw272 <- fread("C:/omics_data_repos/GSE272173/测序数据/GSE272173.tsv")
g272 <- unname(mapper$ent_map[as.character(raw272$GeneID)])
cnt272 <- as.matrix(raw272[, -1, with = FALSE])
storage.mode(cnt272) <- "numeric"
cnt272 <- collapse_matrix_by_gene(cnt272, g272, mode = "sum")
cnt272 <- cnt272[rowSums(is.na(cnt272)) == 0, , drop = FALSE]
logcpm272 <- cpm(calcNormFactors(DGEList(counts = round(cnt272))), log = TRUE, prior.count = 1)

# Build exact sample table linking GSM8395061..GSM8395094 to clinical excel
clin272_xl <- as.data.table(read_excel("C:/omics_data_repos/GSE272173/非测序数据/GSE272173 clinical.xlsx", skip = 2))
clin272_xl <- clin272_xl[!is.na(Treatment) & Treatment %in% c("PRE-AZA", "POST-AZA")]
# Fill down Sample Pair, Age, Sex, MDS/AML, WHO 2016, IPSS-R, Responses
pair_vec <- clin272_xl$`Sample Pair`
for (i in seq_len(nrow(clin272_xl))) {
  if (is.na(pair_vec[i]) && i > 1) pair_vec[i] <- pair_vec[i - 1]
}
clin272_xl[, pair_num := as.integer(pair_vec)]
# Fill patient-level fields across PRE and POST
for (col in c("Age (years)", "Sex (male/female)", "MDS/AML", "WHO 2016", "IPSS-R Score", "IPSS-R Catergory")) {
  clin272_xl[, (col) := {
    v <- get(col)
    v_non <- v[!is.na(v) & v != "" & v != "--"]
    if (length(v_non) > 0) rep(v_non[1], .N) else v
  }, by = pair_num]
}
for (col in c("Blast Response", "Hematological Response")) {
  clin272_xl[, (col) := {
    v <- get(col)
    v_non <- v[!is.na(v) & v != "" & v != "--"]
    if (length(v_non) > 0) rep(v_non[1], .N) else v
  }, by = pair_num]
}
# Assign exact GSM accessions (verified from GEO: Patient_k pre = 61 + 2*(k-1), post = 62 + 2*(k-1))
clin272_xl[, geo_accession := sprintf("GSM%d", 8395061 + 2 * (pair_num - 1) + ifelse(Treatment == "POST-AZA", 1, 0))]
hc272 <- data.table(
  geo_accession = intersect(sprintf("GSM%d", 8395089:8395094), colnames(logcpm272)),
  Treatment = "Healthy", `MDS/AML` = "Healthy"
)
meta272 <- rbindlist(list(clin272_xl, hc272), fill = TRUE)
common272 <- intersect(meta272$geo_accession, colnames(logcpm272))
meta272 <- meta272[match(common272, geo_accession)]
logcpm272 <- logcpm272[, common272, drop = FALSE]
cat("  Final GSE272173:", nrow(logcpm272), "genes x", ncol(logcpm272), "samples\n")
print(table(meta272$Treatment, meta272$`Hematological Response`, useNA = "ifany"))

# -----------------------------------------------------------------------------
# 8. GSE77750 (AZA Baseline Microarray, 32 patients + 10 HC)
# -----------------------------------------------------------------------------
cat("\n=== [8/8] GSE77750 (AZA Baseline Microarray) ===\n")
meta77 <- fread("C:/omics_data_repos/GSE77750/非测序数据/GSE77750_clinical.txt")
load("C:/omics_data_repos/GSE77750/测序数据/GSE77750.rda", envir = e77 <- new.env())
m77_raw <- t(as.matrix(e77$exprset))
storage.mode(m77_raw) <- "numeric"
g77 <- harmonize_symbols(rownames(m77_raw), mapper)
m77 <- collapse_matrix_by_gene(m77_raw, g77, mode = "max_mean")
meta77[, response_group := fcase(
  grepl("treatment_response", title), "Responder",
  grepl("stable_disease", title), "Stable",
  grepl("progressed", title), "Progressed",
  grepl("control", title), "Healthy",
  default = "Other"
)]
common77 <- intersect(meta77$geo_accession, colnames(m77))
meta77 <- meta77[match(common77, geo_accession)]
m77 <- m77[, common77, drop = FALSE]
cat("  Final GSE77750:", nrow(m77), "genes x", ncol(m77), "samples\n")
print(table(meta77$response_group))

# Save all harmonized local MDS cohorts
local_mds <- list(
  GSE298019 = list(expr = m298, meta = meta298_aligned),
  GSE220518 = list(expr = logcpm220, counts = cnt220, meta = meta220),
  GSE114922 = list(expr = m114, meta = meta114),
  GSE58831  = list(expr = m58, meta = meta58),
  GSE274999 = list(expr = logcpm274, counts = cnt274, meta = meta274),
  GSE76203  = list(expr = logcpm76, meta = meta76),
  GSE272173 = list(expr = logcpm272, counts = cnt272[, common272, drop = FALSE], meta = meta272),
  GSE77750  = list(expr = m77, meta = meta77)
)
saveRDS(local_mds, file.path(dir_der, "local_mds_cohorts.rds"))
cat("\n=== ALL 8 LOCAL MDS COHORTS HARMONIZED & SAVED TO local_mds_cohorts.rds ===\n")
