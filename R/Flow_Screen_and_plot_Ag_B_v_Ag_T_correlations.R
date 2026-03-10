# ============================================================
# T2 CD4RO+ spike antigen_specific (T cells) vs
# T3 antigen_specific (B cells): Spearman screen (TC only)
# + export TC/DS matrices for significant subsets
# + per-pair correlation PDFs (TC and DS separately)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

# ---------------------------
# 0) CONFIG
# ---------------------------
tcell_rdata <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
bcell_rdata <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data_RG_2025_05/roots/Full_object_Bcells.Rdata"

out_base <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Jan_2026/Figure_4/Ag_B_v_Ag_T_correlations"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

# Screen parameters
min_n_pairs <- 8
alpha_fdr   <- 0.05
banned_markers <- c("CD69+", "CD154+")

# Palette for plots
pal <- c(TC = "#0533ff", DS = "#ff2600")

# Output subdirs
dir_tables <- file.path(out_base, "tables")
dir_mats   <- file.path(out_base, "matrices")
dir_plots  <- file.path(out_base, "plots")
dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_mats,   recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dir_plots, "TC"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dir_plots, "DS"), recursive = TRUE, showWarnings = FALSE)

# Stop loudly if inputs missing
if (!file.exists(tcell_rdata)) stop("Missing file: ", tcell_rdata)
if (!file.exists(bcell_rdata)) stop("Missing file: ", bcell_rdata)

# ---------------------------
# 1) Helpers
# ---------------------------
map_to_studyGroup <- function(pt_raw) {
  x <- toupper(trimws(as.character(pt_raw)))
  ds_vals <- c("DS","DOWN","DOWN SYNDROME","TRISOMY21","TRISOMY 21","T21")
  tc_vals <- c("TC","CONTROL","CTRL","HEALTHY CONTROL","HC","EU","EUPLOID",
               "NDS","NON-DS","NON DS","NONDS","TYPICAL CONTROL")
  out <- ifelse(x %in% ds_vals, "DS",
                ifelse(x %in% tc_vals, "TC", NA_character_))
  out
}

fix_mat <- function(M) {
  M <- as.data.frame(M)
  if ("subset" %in% colnames(M)) {
    subset_ids  <- M[["subset"]]
    sample_cols <- setdiff(colnames(M), "subset")
    M2 <- as.matrix(M[, sample_cols, drop = FALSE])
    rownames(M2) <- subset_ids
    return(M2)
  } else {
    return(as.matrix(M))
  }
}


add_mat_col <- function(design, mat) {
  mat_cols <- colnames(mat)
  if (is.null(mat_cols) || length(mat_cols) == 0) stop("Matrix has no column names; cannot map.")
  
  # helper: clean .fcs suffix and whitespace
  clean_fcs <- function(x) {
    x <- as.character(x)
    x <- trimws(x)
    sub("\\.fcs$", "", x, ignore.case = TRUE)
  }
  
  mat_clean <- clean_fcs(mat_cols)
  
  # If matrix columns collide after cleaning, mapping becomes ambiguous -> stop loudly
  if (any(duplicated(mat_clean))) {
    dup_keys <- unique(mat_clean[duplicated(mat_clean)])
    stop(
      "Matrix columns become duplicated after cleaning '.fcs' (ambiguous mapping). Example duplicated keys: ",
      paste(head(dup_keys, 5), collapse = ", ")
    )
  }
  
  # Candidate columns to try first (common in your objects)
  preferred <- c("sampleName", "fcsName", "fcsKey", "ALId", "ALID", "testId", "khorLabId")
  candidates <- unique(c(intersect(preferred, names(design))))
  
  # Also try all character-ish columns as fallback (auto-detect best overlap)
  char_cols <- names(design)[vapply(design, function(z) is.character(z) || is.factor(z), logical(1))]
  candidates <- unique(c(candidates, char_cols))
  
  if (length(candidates) == 0) {
    stop("Design has no character/factor columns to map against matrix column names.")
  }
  
  # Score each candidate by direct overlap and cleaned overlap
  score_tbl <- tibble::tibble(
    col = candidates,
    direct_hits = 0L,
    clean_hits  = 0L
  )
  
  for (i in seq_along(candidates)) {
    col <- candidates[i]
    v <- as.character(design[[col]])
    score_tbl$direct_hits[i] <- sum(v %in% mat_cols, na.rm = TRUE)
    score_tbl$clean_hits[i]  <- sum(clean_fcs(v) %in% mat_clean, na.rm = TRUE)
  }
  
  # pick best column by (direct_hits, then clean_hits)
  score_tbl <- score_tbl %>%
    arrange(desc(direct_hits), desc(clean_hits), col)
  
  best <- score_tbl$col[1]
  best_direct <- score_tbl$direct_hits[1]
  best_clean  <- score_tbl$clean_hits[1]
  
  # If literally nothing matches, fail with useful diagnostics
  if ((best_direct + best_clean) == 0) {
    stop(
      "Could not map design to matrix columns. None of the design columns overlap matrix colnames.\n",
      "Top candidates by overlap:\n",
      paste0(
        utils::capture.output(print(head(score_tbl, 10))), collapse = "\n"
      ), "\n",
      "Example matrix colnames:\n",
      paste(head(mat_cols, 8), collapse = ", "), "\n",
      "Example design columns:\n",
      paste(head(names(design), 30), collapse = ", ")
    )
  }
  
  # Build mapping using best column
  v_best <- as.character(design[[best]])
  
  if (best_direct > 0) {
    # direct mapping
    design$mat_col <- ifelse(v_best %in% mat_cols, v_best, NA_character_)
    message("Mapped design -> matrix using direct match on column: ", best,
            " (hits=", best_direct, ")")
    return(design)
  } else {
    # cleaned mapping
    key_to_col <- setNames(mat_cols, mat_clean)
    design$mat_col <- unname(key_to_col[clean_fcs(v_best)]) %>% as.character()
    message("Mapped design -> matrix using cleaned match on column: ", best,
            " (clean hits=", best_clean, ")")
    return(design)
  }
}

# subset pruning: remove any subset that contains banned markers in any path segment
has_banned <- function(subset_id, banned = banned_markers) {
  parts <- strsplit(as.character(subset_id), "/", fixed = TRUE)[[1]]
  any(parts %in% banned)
}

safe_file_slug <- function(x, max_len = 140) {
  s <- gsub("[^A-Za-z0-9]+", "_", x)
  s <- gsub("_+", "_", s)
  s <- gsub("^_|_$", "", s)
  if (nchar(s) > max_len) s <- substr(s, 1, max_len)
  s
}

fmt_p <- function(p) {
  if (!is.finite(p)) return("p=NA")
  if (p < 0.001) return("p<0.001")
  paste0("p=", sprintf("%.3f", p))
}

spearman_fast <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 3) return(list(rho = NA_real_, p = NA_real_, n = n))
  rho <- suppressWarnings(cor(x, y, method = "spearman"))
  if (!is.finite(rho) || abs(rho) >= 1) {
    # if rho is +/-1, t-formula breaks; p is effectively ~0 when n is decent
    p <- if (is.finite(rho) && n >= 3) 0 else NA_real_
    return(list(rho = rho, p = p, n = n))
  }
  tval <- rho * sqrt((n - 2) / (1 - rho^2))
  p <- 2 * pt(-abs(tval), df = n - 2)
  list(rho = rho, p = p, n = n)
}

# donor-level matrix (donors x subsets): median across all samples per donor
donor_median_matrix <- function(pct_mat, design_filt, donor_col, subset_ids) {
  stopifnot(donor_col %in% names(design_filt), "mat_col" %in% names(design_filt))
  donors <- unique(design_filt[[donor_col]])
  donors <- donors[!is.na(donors)]
  
  if (length(donors) == 0) {
    return(list(mat = matrix(numeric(0), nrow = 0, ncol = 0), donors = character(0)))
  }
  
  # subset rows must exist
  subset_ids <- intersect(subset_ids, rownames(pct_mat))
  if (length(subset_ids) == 0) {
    return(list(mat = matrix(numeric(0), nrow = 0, ncol = 0), donors = character(0)))
  }
  
  out <- vapply(donors, function(d) {
    cols <- design_filt$mat_col[design_filt[[donor_col]] == d]
    cols <- cols[!is.na(cols)]
    cols <- intersect(cols, colnames(pct_mat))
    if (length(cols) == 0) {
      rep(NA_real_, length(subset_ids))
    } else {
      # median per subset across columns
      apply(pct_mat[subset_ids, cols, drop = FALSE], 1, median, na.rm = TRUE)
    }
  }, FUN.VALUE = numeric(length(subset_ids)))
  
  # vapply returns (subset x donor); transpose to (donor x subset)
  mat_donor <- t(out)
  rownames(mat_donor) <- donors
  colnames(mat_donor) <- subset_ids
  
  list(mat = mat_donor, donors = donors)
}

# ---------------------------
# 2) Load T-cell CD4RO+ object
# ---------------------------
load_tcell_cd4ro <- function(path) {
  e <- new.env(parent = emptyenv())
  nm <- load(path, envir = e)
  if (!"matrices" %in% nm) stop("T-cell Rdata did not contain `matrices`. Objects present: ", paste(nm, collapse = ", "))
  obj <- get("matrices", envir = e)
  
  pct <- fix_mat(obj[["pctParent"]])
  nodes <- as.data.frame(obj[["nodes"]])
  des <- as.data.frame(obj[["design"]])
  
  if (!"studyGroup" %in% names(des)) {
    if ("patientType" %in% names(des)) {
      des$studyGroup <- map_to_studyGroup(des$patientType)
    } else {
      stop("T-cell design missing both studyGroup and patientType.")
    }
  }
  if (!"khorLabId" %in% names(des)) stop("T-cell design is missing khorLabId.")
  if (!"timePoint" %in% names(des)) stop("T-cell design is missing timePoint.")
  if (!"conditionLong" %in% names(des)) stop("T-cell design is missing conditionLong.")
  
  des <- des %>%
    mutate(
      studyGroup = factor(as.character(studyGroup), levels = c("TC","DS")),
      timePoint = as.character(timePoint),
      conditionLong = as.character(conditionLong),
      khorLabId = as.character(khorLabId)
    )
  
  des <- add_mat_col(des, pct)
  
  list(pctParent = pct, nodes = nodes, design = des)
}

# ---------------------------
# 3) Load B-cell full object
# ---------------------------
load_bcell_full <- function(path) {
  e <- new.env(parent = emptyenv())
  nm <- load(path, envir = e)
  
  obj <- NULL
  if (exists("matrices", envir = e, inherits = FALSE)) {
    obj <- get("matrices", envir = e)
  } else if ("nonPB_Bcells" %in% nm) {
    obj <- get("nonPB_Bcells", envir = e)
  } else if ("Bcells_non_PB" %in% nm) {
    obj <- get("Bcells_non_PB", envir = e)
  } else if ("New_matrices_Bcells" %in% nm) {
    obj <- get("New_matrices_Bcells", envir = e)
  } else {
    stop("Could not find B-cell object (matrices or known aliases). Objects present: ", paste(nm, collapse = ", "))
  }
  
  pct <- fix_mat(obj[["pctParent"]])
  nodes <- as.data.frame(obj[["nodes"]])
  des <- as.data.frame(obj[["design"]])
  
  if (!"studyGroup" %in% names(des)) {
    if ("patientType" %in% names(des)) {
      des$studyGroup <- map_to_studyGroup(des$patientType)
    } else {
      stop("B-cell design missing both studyGroup and patientType.")
    }
  }
  if (!"khorLabId" %in% names(des)) stop("B-cell design is missing khorLabId.")
  if (!"timePoint" %in% names(des)) stop("B-cell design is missing timePoint.")
  
  des <- des %>%
    mutate(
      studyGroup = factor(as.character(studyGroup), levels = c("TC","DS")),
      timePoint = as.character(timePoint),
      khorLabId = as.character(khorLabId)
    )
  
  des <- add_mat_col(des, pct)
  
  list(pctParent = pct, nodes = nodes, design = des)
}

# ---------------------------
# 4) Build donor-level matrices for TC and DS
# ---------------------------
message("Loading objects...")
tobj <- load_tcell_cd4ro(tcell_rdata)
bobj <- load_bcell_full(bcell_rdata)

t_pct <- tobj$pctParent
t_nodes <- tobj$nodes
t_des <- tobj$design

b_pct <- bobj$pctParent
b_nodes <- bobj$nodes
b_des <- bobj$design

# Identify antigen_specific subsets
# T cells: nodes has 'compartment'
if (!"compartment" %in% names(t_nodes)) stop("T-cell nodes missing 'compartment'.")
t_subsets_all <- t_nodes %>%
  filter(compartment == "antigen_specific") %>%
  pull(subset) %>%
  unique()
t_subsets_all <- intersect(t_subsets_all, rownames(t_pct))

# prune CD69+/CD154+ subsets
t_subsets_keep <- t_subsets_all[!vapply(t_subsets_all, has_banned, logical(1))]

if (length(t_subsets_keep) == 0) stop("After pruning, no T-cell antigen_specific subsets remain.")

# B cells: nodes uses 'root' in your prior code; also handle 'compartment' fallback
b_root_col <- if ("root" %in% names(b_nodes)) "root" else if ("compartment" %in% names(b_nodes)) "compartment" else NA_character_
if (is.na(b_root_col)) stop("B-cell nodes missing both 'root' and 'compartment'.")

b_subsets_all <- b_nodes %>%
  filter(.data[[b_root_col]] == "antigen_specific") %>%
  pull(subset) %>%
  unique()
b_subsets_keep <- intersect(b_subsets_all, rownames(b_pct))
if (length(b_subsets_keep) == 0) stop("No B-cell antigen_specific subsets found in pctParent.")

# ---- design filters for each group / time ----
filter_t_des <- function(group_label) {
  t_des %>%
    filter(
      studyGroup == group_label,
      timePoint == "T2",
      conditionLong == "spike"
    )
}
filter_b_des <- function(group_label) {
  b_des %>%
    filter(
      studyGroup == group_label,
      timePoint == "T3"
    )
}

message("Building donor-level matrices (median across samples per donor)...")

t_tc_des <- filter_t_des("TC")
t_ds_des <- filter_t_des("DS")
b_tc_des <- filter_b_des("TC")
b_ds_des <- filter_b_des("DS")

# Require mat_col to exist; drop rows without mapping
t_tc_des <- t_tc_des %>% filter(!is.na(mat_col))
t_ds_des <- t_ds_des %>% filter(!is.na(mat_col))
b_tc_des <- b_tc_des %>% filter(!is.na(mat_col))
b_ds_des <- b_ds_des %>% filter(!is.na(mat_col))

T_TC <- donor_median_matrix(t_pct, t_tc_des, donor_col = "khorLabId", subset_ids = t_subsets_keep)$mat
T_DS <- donor_median_matrix(t_pct, t_ds_des, donor_col = "khorLabId", subset_ids = t_subsets_keep)$mat

B_TC <- donor_median_matrix(b_pct, b_tc_des, donor_col = "khorLabId", subset_ids = b_subsets_keep)$mat
B_DS <- donor_median_matrix(b_pct, b_ds_des, donor_col = "khorLabId", subset_ids = b_subsets_keep)$mat

# Pair donors for TC screen
tc_donors <- intersect(rownames(T_TC), rownames(B_TC))
if (length(tc_donors) < min_n_pairs) {
  stop("Not enough paired TC donors for screen: ", length(tc_donors), " (need >= ", min_n_pairs, ")")
}

T_TC <- T_TC[tc_donors, , drop = FALSE]
B_TC <- B_TC[tc_donors, , drop = FALSE]

message("Paired TC donors for screen: ", length(tc_donors))

# Drop subsets with too few finite values in TC
t_ok_cols <- colSums(is.finite(T_TC)) >= min_n_pairs
b_ok_cols <- colSums(is.finite(B_TC)) >= min_n_pairs

T_TC2 <- T_TC[, t_ok_cols, drop = FALSE]
B_TC2 <- B_TC[, b_ok_cols, drop = FALSE]

if (ncol(T_TC2) == 0) stop("No T-cell subsets with >= ", min_n_pairs, " finite TC donor values.")
if (ncol(B_TC2) == 0) stop("No B-cell subsets with >= ", min_n_pairs, " finite TC donor values.")

message("Subsets entering TC screen: T=", ncol(T_TC2), " ; B=", ncol(B_TC2))

# ---------------------------
# 5) TC screen: Spearman across donors for all T x B pairs
# ---------------------------
message("Computing Spearman correlations (TC screen)...")

# Rank transform for Spearman; keep NAs
rank_T <- apply(T_TC2, 2, function(v) rank(v, ties.method = "average", na.last = "keep"))
rank_B <- apply(B_TC2, 2, function(v) rank(v, ties.method = "average", na.last = "keep"))

# Pairwise n (complete observations) via crossprod of non-NA indicators
n_mat <- crossprod(!is.na(rank_T), !is.na(rank_B))  # (T x B)

# Correlation matrix (pairwise complete)
rho_mat <- suppressWarnings(cor(rank_T, rank_B, use = "pairwise.complete.obs"))

# P-values via t approximation (vectorized)
# guard for rho=+/-1
rho_vec <- as.vector(rho_mat)
n_vec   <- as.vector(n_mat)

ok_test <- is.finite(rho_vec) & is.finite(n_vec) & (n_vec >= min_n_pairs) & (abs(rho_vec) < 1)
p_vec <- rep(NA_real_, length(rho_vec))

tval <- rho_vec[ok_test] * sqrt((n_vec[ok_test] - 2) / (1 - rho_vec[ok_test]^2))
p_vec[ok_test] <- 2 * pt(-abs(tval), df = n_vec[ok_test] - 2)

# rho exactly +/-1 with enough n -> p ~ 0
exact1 <- is.finite(rho_vec) & is.finite(n_vec) & (n_vec >= min_n_pairs) & (abs(rho_vec) >= 1)
p_vec[exact1] <- 0

# Build long table for pairs that meet min_n_pairs
t_names <- colnames(T_TC2)
b_names <- colnames(B_TC2)

# indices for pairs meeting n threshold
keep_ix <- which(n_mat >= min_n_pairs, arr.ind = TRUE)  # rows: T, cols: B
if (nrow(keep_ix) == 0) stop("No T–B pairs meet min_n_pairs in TC.")

tab <- tibble(
  t_subset = t_names[keep_ix[, 1]],
  b_subset = b_names[keep_ix[, 2]],
  n_pairs  = as.integer(n_mat[keep_ix]),
  rho      = as.numeric(rho_mat[keep_ix]),
  p_value  = as.numeric(p_vec[(keep_ix[, 2] - 1) * nrow(rho_mat) + keep_ix[, 1]])
) %>%
  mutate(
    FDR_BH = p.adjust(p_value, method = "BH")
  ) %>%
  arrange(FDR_BH, p_value, desc(abs(rho)))

all_pairs_path <- file.path(dir_tables, "TC_T2T_vs_B_T3_all_pairs_correlations.csv")
write_csv(tab, all_pairs_path)
message("Wrote: ", all_pairs_path, "  (rows: ", nrow(tab), ")")

sig <- tab %>%
  filter(is.finite(FDR_BH), FDR_BH < alpha_fdr) %>%
  arrange(FDR_BH, p_value, desc(abs(rho)))

sig_pairs_path <- file.path(dir_tables, "TC_T2T_vs_B_T3_significant_pairs_FDRlt0.05.csv")
write_csv(sig, sig_pairs_path)
message("Wrote: ", sig_pairs_path, "  (significant pairs: ", nrow(sig), ")")

if (nrow(sig) == 0) {
  message("No significant pairs at FDR < ", alpha_fdr, ". Stopping before matrix exports / plots.")
  quit(save = "no")
}

# ---------------------------
# 6) Export donor x subset matrices for significant subsets (TC + DS)
# ---------------------------
sig_t_subsets <- sort(unique(sig$t_subset))
sig_b_subsets <- sort(unique(sig$b_subset))

# Rebuild matrices restricted to sig subsets (keeps order stable)
# T cells (T2 spike antigen_specific)
T_TC_sig <- T_TC[, intersect(sig_t_subsets, colnames(T_TC)), drop = FALSE]
T_DS_sig <- T_DS[, intersect(sig_t_subsets, colnames(T_DS)), drop = FALSE]

# B cells (T3 antigen_specific)
B_TC_sig <- B_TC[, intersect(sig_b_subsets, colnames(B_TC)), drop = FALSE]
B_DS_sig <- B_DS[, intersect(sig_b_subsets, colnames(B_DS)), drop = FALSE]

# Write wide CSV matrices (donor rows, subset columns)
write_matrix_csv <- function(mat, out_path) {
  df <- as.data.frame(mat) %>%
    rownames_to_column("khorLabId")
  write_csv(df, out_path)
}

t_tc_mat_path <- file.path(dir_mats, "Tcells_T2_CD4RO_spike_antigenSpecific_SIGsubsets_TC_pctParent_matrix.csv")
t_ds_mat_path <- file.path(dir_mats, "Tcells_T2_CD4RO_spike_antigenSpecific_SIGsubsets_DS_pctParent_matrix.csv")
b_tc_mat_path <- file.path(dir_mats, "Bcells_T3_antigenSpecific_SIGsubsets_TC_pctParent_matrix.csv")
b_ds_mat_path <- file.path(dir_mats, "Bcells_T3_antigenSpecific_SIGsubsets_DS_pctParent_matrix.csv")

write_matrix_csv(T_TC_sig, t_tc_mat_path)
write_matrix_csv(T_DS_sig, t_ds_mat_path)
write_matrix_csv(B_TC_sig, b_tc_mat_path)
write_matrix_csv(B_DS_sig, b_ds_mat_path)

message("Wrote matrices:")
message("  ", t_tc_mat_path)
message("  ", t_ds_mat_path)
message("  ", b_tc_mat_path)
message("  ", b_ds_mat_path)

# ============================================================
# Correlation plot aesthetics (required by Section 7)
# ============================================================
base_size <- 8
pal_group <- c(TC = "#0533ff", DS = "#ff2600")

pt_sizes  <- c(6, 9)

axis_lw   <- 0.125
smooth_lw <- 0.25

corr_geom_point <- function(pt_size, group_label) {
  geom_point(shape = 16, size = pt_size, color = pal_group[group_label])
}

corr_geom_smooth <- geom_smooth(
  method    = "lm",
  se        = TRUE,
  color     = "black",
  fill      = "grey75",
  alpha     = 0.35,
  linewidth = smooth_lw
)

corr_annotate_text <- function(x_annot, y_annot, label) {
  annotate("text", x = x_annot, y = y_annot, label = label,
           hjust = 0, vjust = 1, size = 3)
}

corr_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black")
  )

corr_ggsave <- list(
  width  = 5.5,
  height = 4.5,
  device = grDevices::cairo_pdf
)

# ---------------------------
# 7) Per-pair correlation plots (PDF), TC and DS separately
#    (ALL DOTS, not donor medians) + size 4 and 6 exports
# ---------------------------
message("Making per-pair PDFs (ALL DOTS)...")

# Build sample-level table for one subset from a (pctParent matrix + design)
sample_tbl_for_subset <- function(pct_mat, design_filt, subset_id) {
  stopifnot("khorLabId" %in% names(design_filt), "mat_col" %in% names(design_filt))
  cols <- design_filt$mat_col
  keep <- !is.na(cols) & (cols %in% colnames(pct_mat))
  d <- design_filt[keep, , drop = FALSE]
  if (nrow(d) == 0) {
    return(tibble(khorLabId = character(0), mat_col = character(0), value = numeric(0)))
  }
  
  if (!(subset_id %in% rownames(pct_mat))) {
    return(tibble(khorLabId = character(0), mat_col = character(0), value = numeric(0)))
  }
  
  tibble(
    khorLabId = as.character(d$khorLabId),
    mat_col   = as.character(d$mat_col),
    value     = as.numeric(pct_mat[subset_id, d$mat_col])
  )
}

# Pair T samples and B samples within donor without cartesian explosion:
# - if one side has 1 sample, replicate it to match the other side
# - else pair by sorted mat_col, up to min(m, k)
pair_within_donor <- function(t_df, b_df, max_pairs_per_donor = 25) {
  empty_out <- tibble(
    khorLabId = character(0),
    T_sample  = character(0),
    B_sample  = character(0),
    T_pct     = numeric(0),
    B_pct     = numeric(0)
  )
  
  donors <- intersect(unique(t_df$khorLabId), unique(b_df$khorLabId))
  if (length(donors) == 0) return(empty_out)
  
  out <- vector("list", length(donors))
  for (i in seq_along(donors)) {
    d <- donors[i]
    
    tt <- t_df %>% filter(khorLabId == d) %>% arrange(mat_col) %>% filter(is.finite(value))
    bb <- b_df %>% filter(khorLabId == d) %>% arrange(mat_col) %>% filter(is.finite(value))
    
    m <- nrow(tt); k <- nrow(bb)
    if (m == 0 || k == 0) next
    
    # ALL combinations within donor (all dots), capped
    idx <- expand.grid(ix_t = seq_len(m), ix_b = seq_len(k), KEEP.OUT.ATTRS = FALSE)
    if (nrow(idx) > max_pairs_per_donor) idx <- idx[seq_len(max_pairs_per_donor), , drop = FALSE]
    
    out[[i]] <- tibble(
      khorLabId = d,
      T_sample  = tt$mat_col[idx$ix_t],
      B_sample  = bb$mat_col[idx$ix_b],
      T_pct     = tt$value[idx$ix_t],
      B_pct     = bb$value[idx$ix_b]
    )
  }
  
  res <- bind_rows(out)
  if (nrow(res) == 0) return(empty_out)
  res
}


# Safe annotation coords (finite; avoids viewport errors)
ann_coords <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  if (length(x) == 0 || length(y) == 0) return(list(x = 0, y = 0))
  xr <- range(x); yr <- range(y)
  dx <- diff(xr); dy <- diff(yr)
  if (!is.finite(dx) || dx == 0) dx <- 1
  if (!is.finite(dy) || dy == 0) dy <- 1
  list(
    x = xr[1] + 0.02 * dx,
    y = yr[2] - 0.02 * dy
  )
}

plot_one_pair_all_dots <- function(group_label, t_subset, b_subset, pt_size, out_pdf) {
  
  # Filter designs for this cohort/timepoint
  t_des_g <- t_des %>%
    filter(studyGroup == group_label, timePoint == "T2", conditionLong == "spike") %>%
    filter(!is.na(mat_col))
  
  b_des_g <- b_des %>%
    filter(studyGroup == group_label, timePoint == "T3") %>%
    filter(!is.na(mat_col))
  
  # Build sample-level values for this subset
  t_vals <- sample_tbl_for_subset(t_pct, t_des_g, t_subset)
  b_vals <- sample_tbl_for_subset(b_pct, b_des_g, b_subset)
  
  # Pair points within donor (ALL combinations, capped)
  df <- pair_within_donor(t_vals, b_vals)
  if (nrow(df) == 0) return(invisible(NULL))
  df <- df %>% filter(is.finite(T_pct), is.finite(B_pct))
  if (nrow(df) == 0) return(invisible(NULL))
  
  # Stats computed on TRUE values (not jittered)
  st <- spearman_fast(df$T_pct, df$B_pct)
  ann_label <- paste0(
    "rho=", ifelse(is.finite(st$rho), sprintf("%.2f", st$rho), "NA"),
    "  ", fmt_p(st$p),
    "  n=", st$n
  )
  
  # finite annotation coords (top-left)
  axy <- ann_coords(df$T_pct, df$B_pct)
  
  # deterministic tiny jitter so stacked points become visible
  seed <- sum(utf8ToInt(paste0(group_label, t_subset, b_subset))) %% 1000000
  set.seed(seed)
  
  jx <- 0.004 * diff(range(df$T_pct, na.rm = TRUE)); if (!is.finite(jx) || jx == 0) jx <- 0.001
  jy <- 0.004 * diff(range(df$B_pct, na.rm = TRUE)); if (!is.finite(jy) || jy == 0) jy <- 0.001
  
  df <- df %>%
    mutate(
      T_plot = T_pct + runif(n(), -jx, jx),
      B_plot = B_pct + runif(n(), -jy, jy)
    )
  
  # concise title/subtitle (avoid clipping)
  title_txt <- paste0(group_label, ": T2 CD4RO+ spike Ag-T vs T3 Ag-B")
  subtitle_txt <- stringr::str_wrap(
    paste0("T: ", t_subset, "\nB: ", b_subset),
    width = 95
  )
  
  # Build plot using your aesthetics primitives
  p <- ggplot(df, aes(x = T_plot, y = B_plot)) +
    corr_geom_point(pt_size = pt_size, group_label = group_label) +
    {if (nrow(df) >= 3) corr_geom_smooth} +
    labs(
      title = title_txt,
      subtitle = subtitle_txt,
      x = "T cell pctParent (T2, spike)",
      y = "B cell pctParent (T3)"
    ) +
    corr_annotate_text(axy$x, axy$y, ann_label) +
    corr_theme +
    theme(
      plot.title    = element_text(size = base_size, face = "plain"),
      plot.subtitle = element_text(size = base_size - 1),
      axis.title    = element_text(size = base_size),
      axis.text     = element_text(size = base_size - 1),
      plot.margin   = margin(t = 10, r = 10, b = 10, l = 10)
    )
  
  # Export using your export defaults
  suppressMessages({
    do.call(
      ggsave,
      c(list(filename = out_pdf, plot = p), corr_ggsave)
    )
  })
  
  invisible(NULL)
}


# export both point sizes
pt_sizes <- c(6, 9)

# export both point sizes from your aesthetics block
for (i in seq_len(nrow(sig))) {
  t_ss <- sig$t_subset[i]
  b_ss <- sig$b_subset[i]
  
  slug <- paste0("T_", safe_file_slug(t_ss, 80), "__B_", safe_file_slug(b_ss, 80))
  
  for (psz in pt_sizes) {
    out_tc <- file.path(dir_plots, "TC", paste0("TC_ps", psz, "_", slug, ".pdf"))
    out_ds <- file.path(dir_plots, "DS", paste0("DS_ps", psz, "_", slug, ".pdf"))
    
    plot_one_pair_all_dots("TC", t_ss, b_ss, psz, out_tc)
    plot_one_pair_all_dots("DS", t_ss, b_ss, psz, out_ds)
  }
}


message("Plot exports complete (ALL DOTS, solid line, CI ribbon).")
message("Plots: ", dir_plots)
