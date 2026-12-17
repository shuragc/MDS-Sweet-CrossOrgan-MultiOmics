# =============================================================================
# Core Utilities: HGNC Harmonization, MGI Orthology, GEO Metadata Parser,
# Rank-Based Single-Sample Scoring (singscore), and Exact ROC-AUC + Bootstrap CI
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

# ---- 1. HGNC Official Symbol & Ensembl Mapper ----
build_hgnc_mapper <- function(hgnc_path = "C:/omics_data_repos/HGNC/非测序数据/20261120/hgnc_complete_set.tsv") {
  hgnc <- fread(hgnc_path, sep = "\t", quote = "", data.table = TRUE, showProgress = FALSE)
  hgnc <- hgnc[status == "Approved" & !is.na(symbol) & symbol != ""]

  # Official set
  official_set <- unique(hgnc$symbol)

  # Previous symbols (split by |)
  prev_dt <- hgnc[!is.na(prev_symbol) & prev_symbol != "", .(
    old = trimws(unlist(strsplit(gsub('"', '', prev_symbol), "\\|"))),
    official = symbol
  ), by = symbol][old != "" & !(old %in% official_set)]
  # Keep unambiguous previous symbols
  prev_counts <- prev_dt[, .N, by = old]
  prev_unambig <- prev_dt[old %in% prev_counts[N == 1]$old, .(old, official)]
  prev_map <- setNames(prev_unambig$official, prev_unambig$old)

  # Alias symbols (split by |)
  alias_dt <- hgnc[!is.na(alias_symbol) & alias_symbol != "", .(
    old = trimws(unlist(strsplit(gsub('"', '', alias_symbol), "\\|"))),
    official = symbol
  ), by = symbol][old != "" & !(old %in% official_set) & !(old %in% names(prev_map))]
  alias_counts <- alias_dt[, .N, by = old]
  alias_unambig <- alias_dt[old %in% alias_counts[N == 1]$old, .(old, official)]
  alias_map <- setNames(alias_unambig$official, alias_unambig$old)

  # Explicit critical immunobiology overrides (ensure zero ambiguity)
  manual_map <- c(
    "MB21D1"  = "CGAS",
    "TMEM173" = "STING1",
    "MPYS"    = "STING1",
    "MITA"    = "STING1",
    "IL8"     = "CXCL8",
    "IL1F6"   = "IL36A",
    "IL1F8"   = "IL36B",
    "IL1F9"   = "IL36G",
    "IL1F5"   = "IL36RN",
    "IL1RL2"  = "IL1RL2",
    "UBE1"    = "UBA1",
    "LMP7"    = "PSMB8",
    "LMP2"    = "PSMB9",
    "MECL1"   = "PSMB10",
    "G1P2"    = "ISG15",
    "CIG5"    = "RSAD2",
    "CD169"   = "SIGLEC1",
    "CD11C"   = "ITGAX",
    "PYCARD"  = "PYCARD",
    "ASC"     = "PYCARD",
    "CIAS1"   = "NLRP3",
    "NALP3"   = "NLRP3"
  )

  # Ensembl -> HGNC symbol
  ens_dt <- hgnc[!is.na(ensembl_gene_id) & ensembl_gene_id != "", .(
    ens = sub("\\..*$", "", trimws(ensembl_gene_id)),
    official = symbol
  )]
  ens_dt <- ens_dt[!duplicated(ens)]
  ens_map <- setNames(ens_dt$official, ens_dt$ens)

  # Entrez -> HGNC symbol
  ent_dt <- hgnc[!is.na(entrez_id) & entrez_id != "", .(
    ent = as.character(trimws(entrez_id)),
    official = symbol
  )]
  ent_dt <- ent_dt[!duplicated(ent)]
  ent_map <- setNames(ent_dt$official, ent_dt$ent)

  list(
    official_set = official_set,
    prev_map = prev_map,
    alias_map = alias_map,
    manual_map = manual_map,
    ens_map = ens_map,
    ent_map = ent_map,
    protein_coding = unique(hgnc[locus_group == "protein-coding gene"]$symbol)
  )
}

harmonize_symbols <- function(genes, mapper) {
  g <- trimws(gsub('^"|"$', '', as.character(genes)))
  out <- g
  # Priority 0: explicit manual overrides (only if not already official)
  idx_man <- (out %in% names(mapper$manual_map)) & !(out %in% mapper$official_set)
  out[idx_man] <- unname(mapper$manual_map[out[idx_man]])
  # Priority 1: keep official as-is
  not_off <- !(out %in% mapper$official_set)
  # Priority 2: prev_symbol
  idx_prev <- not_off & (out %in% names(mapper$prev_map))
  out[idx_prev] <- unname(mapper$prev_map[out[idx_prev]])
  # Priority 3: alias_symbol
  not_off <- !(out %in% mapper$official_set)
  idx_alias <- not_off & (out %in% names(mapper$alias_map))
  out[idx_alias] <- unname(mapper$alias_map[out[idx_alias]])
  out
}

ensembl_to_hgnc <- function(ens_ids, mapper) {
  clean_ens <- sub("\\..*$", "", trimws(as.character(ens_ids)))
  unname(mapper$ens_map[clean_ens])
}

# ---- 2. MGI 1:1 Mouse -> Human Orthology ----
build_mouse_to_human_map <- function(mgi_path = "C:/omics_data_repos/MGI_MouseHumanOrthology/非测序数据/EZH2项目归档_20261030/data/annotations/HOM_MouseHumanSequence.rpt",
                                     mapper = NULL) {
  mgi <- fread(mgi_path, sep = "\t", quote = "", showProgress = FALSE)
  ms <- mgi[`Common Organism Name` == "mouse, laboratory", .(db_key = `DB Class Key`, mouse = Symbol)]
  hu <- mgi[`Common Organism Name` == "human", .(db_key = `DB Class Key`, human = Symbol)]
  # Keep strict 1:1 ortholog pairs
  ms_1 <- ms[, .N, by = db_key][N == 1]$db_key
  hu_1 <- hu[, .N, by = db_key][N == 1]$db_key
  both_1 <- intersect(ms_1, hu_1)
  pairs <- merge(ms[db_key %in% both_1], hu[db_key %in% both_1], by = "db_key")
  pairs <- pairs[!duplicated(mouse) & !duplicated(human)]
  if (!is.null(mapper)) {
    pairs[, human := harmonize_symbols(human, mapper)]
  }
  setNames(pairs$human, pairs$mouse)
}

# ---- 3. Collapse Duplicate Gene Rows ----
collapse_matrix_by_gene <- function(mat, genes, mode = c("sum", "max_mean")) {
  mode <- match.arg(mode)
  keep <- !is.na(genes) & genes != ""
  mat <- as.matrix(mat[keep, , drop = FALSE])
  genes <- as.character(genes[keep])
  if (!any(duplicated(genes))) {
    rownames(mat) <- genes
    return(mat)
  }
  if (mode == "sum") {
    out <- rowsum(mat, group = genes, reorder = FALSE)
    return(out)
  } else {
    rmean <- rowMeans(mat, na.rm = TRUE)
    ord <- order(rmean, decreasing = TRUE)
    mat <- mat[ord, , drop = FALSE]
    genes <- genes[ord]
    keep_first <- !duplicated(genes)
    out <- mat[keep_first, , drop = FALSE]
    rownames(out) <- genes[keep_first]
    return(out)
  }
}

# ---- 4. GEO Series Matrix Metadata Parser ----
parse_geo_series_matrix_meta <- function(gz_path) {
  con <- gzfile(gz_path, "rt")
  on.exit(close(con))
  lines <- character()
  while (TRUE) {
    chunk <- readLines(con, n = 2000, warn = FALSE)
    if (length(chunk) == 0) break
    stop_idx <- which(grepl("^!series_matrix_table_begin", chunk))
    if (length(stop_idx) > 0) {
      lines <- c(lines, chunk[seq_len(stop_idx[1] - 1)])
      break
    }
    lines <- c(lines, chunk)
  }
  parse_row <- function(line) {
    parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
    gsub('^"|"$', '', parts[-1])
  }
  acc_line <- lines[grepl("^!Sample_geo_accession\t", lines)]
  if (length(acc_line) == 0) stop("No !Sample_geo_accession found in ", gz_path)
  gsm <- parse_row(acc_line[1])
  n <- length(gsm)
  df <- data.frame(geo_accession = gsm, stringsAsFactors = FALSE)

  add_field <- function(prefix, colname) {
    hit <- lines[grepl(paste0("^", prefix, "\t"), lines)]
    if (length(hit) >= 1) {
      vals <- parse_row(hit[1])
      if (length(vals) == n) df[[colname]] <<- vals
    }
  }
  add_field("!Sample_title", "title")
  add_field("!Sample_source_name_ch1", "source_name")
  add_field("!Sample_description", "description")

  char_lines <- lines[grepl("^!Sample_characteristics_ch1\t", lines)]
  for (i in seq_along(char_lines)) {
    vals <- parse_row(char_lines[i])
    if (length(vals) != n) next
    # Infer key prefix if consistent
    keys <- sub(":.*$", "", vals)
    non_empty <- keys[vals != "" & grepl(":", vals)]
    if (length(non_empty) > 0 && length(unique(tolower(trimws(non_empty)))) == 1) {
      cname <- paste0("char_", gsub("[^a-zA-Z0-9]+", "_", tolower(trimws(non_empty[1]))))
      cname <- sub("_$", "", cname)
      if (cname %in% names(df)) cname <- paste0(cname, "_", i)
      df[[cname]] <- trimws(sub("^[^:]+:\\s*", "", vals))
    } else {
      df[[paste0("char_", i)]] <- vals
    }
  }
  as.data.table(df)
}

# ---- 5. Exact Rank-Based Singscore (Foroutan et al. BMC Bioinf 2018) ----
calc_singscore <- function(expr_mat, up_genes, down_genes = NULL) {
  genes <- rownames(expr_mat)
  up_idx <- which(genes %in% up_genes)
  dn_idx <- if (!is.null(down_genes) && length(down_genes) > 0) which(genes %in% down_genes) else integer(0)
  if (length(up_idx) < 2) {
    warning("Fewer than 2 up_genes present in expression matrix.")
    return(setNames(rep(NA_real_, ncol(expr_mat)), colnames(expr_mat)))
  }
  n_tot <- nrow(expr_mat)
  n_up <- length(up_idx)
  n_dn <- length(dn_idx)

  # Column-wise average ranks (higher expression = higher rank)
  scores <- apply(expr_mat, 2, function(col) {
    fin <- is.finite(col)
    if (sum(fin) < 100) return(NA_real_)
    rk <- rep(NA_real_, n_tot)
    rk[fin] <- rank(col[fin], ties.method = "average")
    n_f <- sum(fin)
    u_rk <- rk[up_idx]
    u_rk <- u_rk[is.finite(u_rk)]
    nu <- length(u_rk)
    if (nu < 2) return(NA_real_)
    # Normalized rank in [0, 1], then centered to [-0.5, 0.5]
    s_up <- (mean(u_rk) - (nu + 1) / 2) / (n_f - nu) - 0.5
    if (n_dn >= 2) {
      d_rk <- rk[dn_idx]
      d_rk <- d_rk[is.finite(d_rk)]
      nd <- length(d_rk)
      if (nd >= 2) {
        s_dn <- (mean(n_f + 1 - d_rk) - (nd + 1) / 2) / (n_f - nd) - 0.5
        return(s_up + s_dn)
      }
    }
    return(s_up)
  })
  scores
}

# ---- 6. Exact Mann-Whitney U ROC-AUC + Stratified Bootstrap 95% CI ----
calc_roc_auc <- function(y_bin, score, n_boot = 2000, seed = 42) {
  ok <- is.finite(score) & !is.na(y_bin)
  y <- as.integer(y_bin[ok])
  s <- as.numeric(score[ok])
  pos <- s[y == 1]
  neg <- s[y == 0]
  n1 <- length(pos); n0 <- length(neg)
  if (n1 < 2 || n0 < 2) {
    return(list(auc = NA_real_, ci_low = NA_real_, ci_high = NA_real_, pval = NA_real_, n_pos = n1, n_neg = n0))
  }
  auc_fn <- function(p, n) {
    rk <- rank(c(p, n), ties.method = "average")
    (sum(rk[seq_along(p)]) - length(p) * (length(p) + 1) / 2) / (length(p) * length(n))
  }
  auc_val <- auc_fn(pos, neg)
  wt <- suppressWarnings(wilcox.test(pos, neg, exact = FALSE))
  set.seed(seed)
  boots <- replicate(n_boot, auc_fn(sample(pos, n1, replace = TRUE), sample(neg, n0, replace = TRUE)))
  ci <- quantile(boots, probs = c(0.025, 0.975), names = FALSE)
  list(auc = auc_val, ci_low = ci[1], ci_high = ci[2], pval = wt$p.value, n_pos = n1, n_neg = n0)
}

# ---- 7. Publication Theme ----
theme_mds_sweet <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = ggplot2::element_text(size = base_size - 1, color = "grey30"),
      axis.title = ggplot2::element_text(face = "bold", size = base_size),
      axis.text = ggplot2::element_text(color = "black", size = base_size - 1),
      legend.title = ggplot2::element_text(face = "bold", size = base_size - 1),
      legend.text = ggplot2::element_text(size = base_size - 1),
      strip.background = ggplot2::element_rect(fill = "#F3F4F6", color = NA),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 1)
    )
}
