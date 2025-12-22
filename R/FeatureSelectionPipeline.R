

# -----------------------------
# Immune-age: Control-only age screen (per subset, per file)
# Model: pctParent ~ ageAtDraw + sex + (1 | batch), weights = parentCounts
# BH FDR: per-file (for per-file CSVs) and global pooled (for master CSV)
# -----------------------------

suppressPackageStartupMessages({
  library(lme4)        # mixed models
  library(lmerTest)    # p-values for lmer
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(readr)
  library(tibble)
  library(glue)
  library(stats)
})

# -----------------------------
# CONFIG
# -----------------------------
# Directory containing your *.Rdata files:
counts_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"

# Where to write outputs:
out_base   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
per_file_dir <- file.path(out_base, "per_file")
dir.create(per_file_dir, showWarnings = FALSE)

# Significance thresholds
alpha_master <- 0.001   # master CSV (global FDR)
alpha_file   <- 0.001   # per-file CSV (per-file FDR)

# Parallel toggle (FALSE = serial; TRUE = plan multisession via future.apply)
use_parallel <- FALSE    # you can flip to TRUE later
n_workers    <- max(1L, parallel::detectCores() - 1L)

# -----------------------------
# HELPERS
# -----------------------------

# Load a .Rdata and return a named list with required objects
load_rdata_safe <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  
  # pick from top level, or from e$matrices
  get_obj <- function(nm) {
    if (exists(nm, envir = e, inherits = FALSE)) return(get(nm, envir = e, inherits = FALSE))
    if (exists("matrices", envir = e, inherits = FALSE) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
    stop(glue::glue("Required object '{nm}' not found in {basename(path)}"))
  }
  
  list(
    pctParent    = get_obj("pctParent"),
    parentCounts = get_obj("parentCounts"),
    popCounts    = get_obj("popCounts"),
    nodes        = get_obj("nodes"),
    design       = get_obj("design")
  )
}


# Derive node metadata for a given subset key
extract_node_meta <- function(nodes_df, subset_name) {
  # nodes columns: path, depth, terminal_node, modifier_1, modifier_2, rootPath, pathInCompartment, subset
  row <- nodes_df[nodes_df$subset == subset_name, , drop = FALSE]
  if (nrow(row) == 0) {
    return(tibble(
      subset = subset_name, depth = NA_integer_, terminal_node = NA,
      modifier_1 = NA_character_, modifier_2 = NA_character_,
      path = NA_character_, root = NA_character_
    ))
  }
  root <- if ("rootPath" %in% names(row)) {
    # take the last segment of rootPath as "root"
    rp <- as.character(row$rootPath[1])
    if (is.na(rp)) NA_character_ else sub(".*/", "", rp)
  } else NA_character_
  tibble(
    subset       = subset_name,
    depth        = as.integer(row$depth[1]),
    terminal_node= row$terminal_node[1],
    modifier_1   = as.character(row$modifier_1[1]),
    modifier_2   = as.character(row$modifier_2[1]),
    path         = as.character(row$path[1]),
    root         = root
  )
}

# Fit one subset; return tibble with stats or model_failed flag
fit_one_subset <- function(subset_name, lst, file_tag) {
  pct <- lst$pctParent
  par <- lst$parentCounts
  pop <- lst$popCounts
  des <- lst$design
  nodes <- lst$nodes
  
  stopifnot(subset_name %in% rownames(pct),
            subset_name %in% rownames(par),
            subset_name %in% rownames(pop))
  
  # Controls @ T1
  des2 <- des %>%
    mutate(
      sampleName = as.character(sampleName),
      sex        = factor(sex),
      patientType= as.character(patientType),
      timePoint  = as.character(timePoint),
      batch      = factor(batch),
      ageAtDraw  = as.numeric(ageAtDraw)
    ) %>%
    filter(patientType == "Control", timePoint == "T1")
  
  # Align sample columns to sampleName
  samp <- des2$sampleName
  if (!all(samp %in% colnames(pct))) {
    missing_cols <- setdiff(samp, colnames(pct))
    return(tibble(
      file      = file_tag, subset = subset_name, n_controls = length(samp),
      median_popCount_control = NA_real_, slope_age = NA_real_, se_age = NA_real_,
      t_age = NA_real_, p_age = NA_real_, model_failed = TRUE,
      reason = paste0("Missing columns in pctParent: ", paste(head(missing_cols, 5), collapse = ",")),
      depth = NA_integer_, terminal_node = NA, modifier_1 = NA_character_, modifier_2 = NA_character_,
      path = NA_character_, root = NA_character_
    ))
  }
  
  # Count filter: median(popCounts) > 10 among Controls@T1
  pop_vec <- as.numeric(pop[subset_name, samp])
  med_pop <- stats::median(pop_vec, na.rm = TRUE)
  if (!is.finite(med_pop) || med_pop <= 10) {
    meta <- extract_node_meta(nodes, subset_name)
    return(tibble(
      file = file_tag, subset = subset_name, n_controls = length(samp),
      median_popCount_control = med_pop,
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_, p_age = NA_real_,
      model_failed = TRUE, reason = "Median popCount <= 10",
      depth = meta$depth, terminal_node = meta$terminal_node,
      modifier_1 = meta$modifier_1, modifier_2 = meta$modifier_2,
      path = meta$path, root = meta$root
    ))
  }
  
  # Require 100% non-NA in pctParent AND parentCounts
  y_vec <- as.numeric(pct[subset_name, samp])
  w_vec <- as.numeric(par[subset_name, samp])
  if (any(is.na(y_vec)) || any(is.na(w_vec))) {
    meta <- extract_node_meta(nodes, subset_name)
    return(tibble(
      file = file_tag, subset = subset_name, n_controls = length(samp),
      median_popCount_control = med_pop,
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_, p_age = NA_real_,
      model_failed = TRUE, reason = "NA in pctParent/parentCounts",
      depth = meta$depth, terminal_node = meta$terminal_node,
      modifier_1 = meta$modifier_1, modifier_2 = meta$modifier_2,
      path = meta$path, root = meta$root
    ))
  }
  
  df <- des2 %>%
    mutate(
      y = y_vec,
      wt = w_vec
    )
  
  # Guard against zero/negative weights
  if (any(!is.finite(df$wt)) || all(df$wt <= 0)) {
    meta <- extract_node_meta(nodes, subset_name)
    return(tibble(
      file = file_tag, subset = subset_name, n_controls = nrow(df),
      median_popCount_control = med_pop,
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_, p_age = NA_real_,
      model_failed = TRUE, reason = "Non-finite or non-positive weights",
      depth = meta$depth, terminal_node = meta$terminal_node,
      modifier_1 = meta$modifier_1, modifier_2 = meta$modifier_2,
      path = meta$path, root = meta$root
    ))
  }
  
  # Fit mixed model with weights
  meta <- extract_node_meta(nodes, subset_name)
  fit <- tryCatch(
    lmer(y ~ ageAtDraw + sex + (1 | batch), data = df, weights = wt, REML = TRUE, control = lmerControl(check.conv.singular="ignore")),
    error = function(e) e
  )
  
  if (inherits(fit, "error")) {
    return(tibble(
      file = file_tag, subset = subset_name, n_controls = nrow(df),
      median_popCount_control = med_pop,
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_, p_age = NA_real_,
      model_failed = TRUE, reason = paste("fit error:", fit$message),
      depth = meta$depth, terminal_node = meta$terminal_node,
      modifier_1 = meta$modifier_1, modifier_2 = meta$modifier_2,
      path = meta$path, root = meta$root
    ))
  }
  
  # Pull age effect via lmerTest
  co <- tryCatch(coef(summary(fit)), error = function(e) e)
  if (inherits(co, "error") || !"ageAtDraw" %in% rownames(co)) {
    return(tibble(
      file = file_tag, subset = subset_name, n_controls = nrow(df),
      median_popCount_control = med_pop,
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_, p_age = NA_real_,
      model_failed = TRUE, reason = "ageAtDraw term missing",
      depth = meta$depth, terminal_node = meta$terminal_node,
      modifier_1 = meta$modifier_1, modifier_2 = meta$modifier_2,
      path = meta$path, root = meta$root
    ))
  }
  
  slope <- unname(co["ageAtDraw","Estimate"])
  se    <- unname(co["ageAtDraw","Std. Error"])
  tval  <- unname(co["ageAtDraw","t value"])
  pval  <- tryCatch(unname(coef(summary(fit))["ageAtDraw","Pr(>|t|)"]),
                    error = function(e) NA_real_)
  
  tibble(
    file = file_tag,
    subset = subset_name,
    n_controls = nrow(df),
    median_popCount_control = med_pop,
    slope_age = slope,
    se_age    = se,
    t_age     = tval,
    p_age     = pval,
    model_failed = FALSE,
    reason = NA_character_,
    depth = meta$depth,
    terminal_node = meta$terminal_node,
    modifier_1 = meta$modifier_1,
    modifier_2 = meta$modifier_2,
    path = meta$path,
    root = meta$root
  )
}

# For per-file CSV: add per-control pctParent@T1 (wide)
attach_per_control <- function(sig_df, lst) {
  if (nrow(sig_df) == 0) return(sig_df)
  des <- lst$design %>%
    filter(patientType == "Control", timePoint == "T1") %>%
    mutate(sampleName = as.character(sampleName))
  samp <- des$sampleName
  Y    <- lst$pctParent[sig_df$subset, samp, drop = FALSE]
  # Ensure rows align
  Y <- Y[match(sig_df$subset, rownames(Y)), , drop = FALSE]
  # Bind columns for each control sample
  out <- bind_cols(sig_df, as_tibble(as.data.frame(Y), .name_repair = "minimal"))
  out
}

# -----------------------------
# MAIN
# -----------------------------

# Gather files
#rdata_files <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/Bcells.Rdata"
#temp hardwire to test if code is working
rdata_files <- list.files(counts_dir, pattern = "\\.Rdata$", full.names = TRUE)
if (length(rdata_files) == 0L) stop("No .Rdata files found in counts_dir")
##Run all Rdata files sequentially

# Optionally enable parallel
if (use_parallel) {
  suppressPackageStartupMessages({
    library(future)
    library(future.apply)
  })
  plan(multisession, workers = n_workers)
  map_fun <- function(x, f, ...) future_lapply(x, f, ..., future.seed = TRUE) |> unlist(recursive = FALSE)
} else {
  map_fun <- function(x, f, ...) lapply(x, f, ...)
}

# Storage for global pooling
all_results <- list()
failed_log  <- list()

for (f in rdata_files) {
  file_tag <- tools::file_path_sans_ext(basename(f))
  message(glue("Processing: {file_tag}"))
  
  lst <- load_rdata_safe(f)
  
  # Sanity: row/col names are character
  rownames(lst$pctParent)    <- as.character(rownames(lst$pctParent))
  rownames(lst$parentCounts) <- as.character(rownames(lst$parentCounts))
  rownames(lst$popCounts)    <- as.character(rownames(lst$popCounts))
  
  subsets <- intersect(rownames(lst$pctParent), rownames(lst$popCounts))
  # Fit each subset (serial inside file; can parallelize here later if desired)
  res_list <- map_fun(subsets, function(ss) fit_one_subset(ss, lst, file_tag))
  res_df   <- bind_rows(res_list)
  
  # Split failures for logging
  failed_log[[file_tag]] <- res_df %>% filter(model_failed)
  
  # Per-file FDR on successful fits
  ok_df <- res_df %>% filter(!model_failed, is.finite(p_age))
  if (nrow(ok_df) > 0) {
    ok_df <- ok_df %>% mutate(FDR_file = p.adjust(p_age, method = "BH"))
  } else {
    ok_df <- ok_df %>% mutate(FDR_file = numeric(0))
  }
  
  # Keep for global pooling (we’ll compute global FDR later)
  all_results[[file_tag]] <- ok_df
  
  # Per-file CSV (significant by per-file FDR), include per-control columns
  sig_file <- ok_df %>% filter(FDR_file < alpha_file)
  if (nrow(sig_file) > 0) {
    sig_with_controls <- attach_per_control(sig_file, lst)
  } else {
    sig_with_controls <- sig_file
  }
  
  out_file <- file.path(per_file_dir, paste0(file_tag, "_age_screen_significant.csv"))
  readr::write_csv(sig_with_controls, out_file)
}

# Write failure log
fail_df <- bind_rows(failed_log, .id = "file")
readr::write_csv(fail_df, file.path(out_base, "model_failures.csv"))

# Global pooling across all files
pooled <- bind_rows(all_results, .id = "file")
if (nrow(pooled) > 0) {
  pooled <- pooled %>%
    mutate(FDR_global = p.adjust(p_age, method = "BH")) %>%
    arrange(FDR_global, p_age)
  # Master CSV (compact), significant by global FDR
  master_sig <- pooled %>%
    filter(FDR_global < alpha_master) %>%
    select(file, root, subset, depth, terminal_node, modifier_1, modifier_2,
           path, n_controls, median_popCount_control, slope_age, se_age, t_age,
           p_age, FDR_file, FDR_global)
  readr::write_csv(master_sig, file.path(out_base, "MASTER_age_screen_significant_global.csv"))
} else {
  readr::write_csv(tibble(note = "No successful models across files"),
                   file.path(out_base, "MASTER_age_screen_significant_global.csv"))
}

message("Done.")


suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr); library(tibble)
})

in_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global.csv"
df <- readr::read_csv(in_path, show_col_types = FALSE)

allowed_files <- c("Bcells","Bcells_PB")
tokens_raw <- c("IgA+","IgA hi+","IgA low+","IgD+","IgM+","IgG+")

norm <- function(x) stringr::str_squish(tolower(ifelse(is.na(x), "", as.character(x))))
tokens <- norm(tokens_raw)

has_bad_token <- function(x) {
  y <- norm(x)
  y %in% tokens
}

# Flags on the three fields ONLY
tn_bad <- has_bad_token(df$terminal_node)
m1_bad <- has_bad_token(df$modifier_1)
m2_bad <- has_bad_token(df$modifier_2)
any_bad <- tn_bad | m1_bad | m2_bad

is_allowed_file <- !is.na(df$file) & df$file %in% allowed_files

# Vector flag (not a column yet)
prune_flag <- (!is_allowed_file) & any_bad

# Summaries (create a separate column name to avoid confusion)
df_sum <- df %>% mutate(prune_flag = prune_flag)

cat("Total rows:   ", nrow(df), "\n", sep = "")
cat("Would prune:  ", sum(df_sum$prune_flag, na.rm = TRUE), "\n", sep = "")
cat("Would keep:   ", nrow(df_sum) - sum(df_sum$prune_flag, na.rm = TRUE), "\n", sep = "")

cat("\nBreakdown by file (rows to be pruned):\n")
print(
  df_sum %>%
    group_by(file) %>%
    summarize(prune_n = sum(prune_flag, na.rm = TRUE),
              keep_n  = n() - prune_n,
              .groups = "drop") %>%
    arrange(desc(prune_n))
)

cat("\nPreview of first 20 rows that WOULD be pruned:\n")
print(
  df_sum %>%
    filter(prune_flag) %>%
    select(file, subset, terminal_node, modifier_1, modifier_2, path, FDR_file) %>%
    head(20)
)

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr)
})

in_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global.csv"
out_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED.csv"
audit_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED_AUDIT.csv"

df <- readr::read_csv(in_path, show_col_types = FALSE)

allowed_files <- c("Bcells","Bcells_PB")
tokens_raw <- c("IgA+","IgA hi+","IgA low+","IgD+","IgM+","IgG+")

norm <- function(x) stringr::str_squish(tolower(ifelse(is.na(x), "", as.character(x))))
tokens <- norm(tokens_raw)

has_bad_token <- function(x) {
  y <- norm(x)
  y %in% tokens
}

tn_bad <- has_bad_token(df$terminal_node)
m1_bad <- has_bad_token(df$modifier_1)
m2_bad <- has_bad_token(df$modifier_2)
any_bad <- tn_bad | m1_bad | m2_bad

is_allowed_file <- !is.na(df$file) & df$file %in% allowed_files

prune_flag <- (!is_allowed_file) & any_bad

# Write pruned table
df_pruned <- df[!prune_flag, , drop = FALSE]
readr::write_csv(df_pruned, out_path)

cat("Wrote: ", out_path, " (rows kept: ", nrow(df_pruned), " of ", nrow(df), ")\n", sep = "")

# Optional: write an audit of pruned rows for inspection
pruned_rows <- df[prune_flag, , drop = FALSE]
if (nrow(pruned_rows) > 0) {
  readr::write_csv(pruned_rows, audit_path)
  cat("Audit wrote: ", audit_path, " (rows pruned: ", nrow(pruned_rows), ")\n", sep = "")
} else {
  cat("No rows were pruned; no audit file written.\n")
}

# Post-write validation
# 1) Ensure no disallowed Ig tokens remain in non-B cell files
val_any_bad <- has_bad_token(df_pruned$terminal_node) |
  has_bad_token(df_pruned$modifier_1) |
  has_bad_token(df_pruned$modifier_2)
val_is_allowed <- !is.na(df_pruned$file) & df_pruned$file %in% allowed_files
violations <- which((!val_is_allowed) & val_any_bad)

if (length(violations) == 0) {
  cat("Validation passed: no Ig-isotype rows remain in non-B cell files.\n")
} else {
  cat("Validation WARNING: ", length(violations), " violating rows remain. Showing first 10:\n", sep = "")
  print(
    df_pruned[violations, c("file","subset","terminal_node","modifier_1","modifier_2","path","FDR_file")][1:min(10, length(violations)), ]
  )
}
#=================PRUNE: unique terminal_node per lineage (lowest FDR_file, tie-break by |slope_age|)===============03 NOV 2025
#=============================================================================================================================

suppressPackageStartupMessages({ library(readr); library(dplyr) })

in_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED.csv"
out_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED_uniqueLineageTerminal.csv"

df <- readr::read_csv(in_path, show_col_types = FALSE)

# keep only rows with required fields present
df2 <- df %>%
  filter(!is.na(lineage), !is.na(terminal_node), !is.na(FDR_file))

n_before <- nrow(df2)

# within each (lineage, terminal_node), keep the single best row:
# 1) lowest FDR_file
# 2) tie-break by larger abs(slope_age)
df_unique <- df2 %>%
  arrange(lineage, terminal_node, FDR_file, desc(abs(slope_age))) %>%
  group_by(lineage, terminal_node) %>%
  slice(1) %>%
  ungroup()

n_after <- nrow(df_unique)
message("Unique (lineage, terminal_node): kept ", n_after, " of ", n_before, " rows.")

readr::write_csv(df_unique, out_path)
message("Wrote: ", out_path)

#=============================================================================================================================
#=============================================================================================================================



# clustering + TALL subset selection------------------------------------------- ------30 SEP 2025

#=============================================================================================================================
#=============================================================================================================================
#install.packages("rdist")
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(purrr); library(tidyr)
  library(rdist)
})

# ---- paths ----
base_dir    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
counts_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"   # where the .Rdata live
unique_in   <-"/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED_uniqueLineageTerminal.csv"
results_dir <-"/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Cluster_0.75_results"
clusters_out         <- file.path(results_dir, "MASTER_age_screen_significant_global_clusters.csv")
clusters_tall_out    <- file.path(results_dir, "MASTER_age_screen_significant_global_clusters_TALL.csv")
unique_with_tall_out <- file.path(results_dir, "MASTER_age_screen_significant_global_Edited_nodesAdded_PRUNED_uniqueLineageTerminal_TALL.csv")

# ---- load unique features (one row per (root, terminal_node)) ----
U <- read_csv(unique_in, show_col_types = FALSE)
stopifnot(all(c("file","subset","root","terminal_node","modifier_1","modifier_2",
                "slope_age","p_age","FDR_file") %in% names(U)))

needed_pairs <- U %>% select(file, subset) %>% distinct()

# ---- loader from a single .Rdata (local env; same as before) ----
load_rdata_safe <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  get_obj <- function(nm) {
    if (exists(nm, envir = e, inherits = FALSE)) return(get(nm, envir = e))
    if (exists("matrices", envir = e, inherits = FALSE) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
    stop(paste0("Required object '", nm, "' not found in ", basename(path)))
  }
  list(
    pctParent    = get_obj("pctParent"),
    parentCounts = get_obj("parentCounts"),
    popCounts    = get_obj("popCounts"),
    nodes        = get_obj("nodes"),
    design       = get_obj("design")
  )
}

# ---- collect Controls@T1 sample lists and feature vectors from each file ----
files_needed <- unique(needed_pairs$file)

# map: file -> list(des2 (controls@T1 rows), vecs (named list of subset->numeric vector))
src_cache <- vector("list", length(files_needed)); names(src_cache) <- files_needed

for (sf in files_needed) {
  rdata_path <- file.path(counts_dir, paste0(sf, ".Rdata"))
  if (!file.exists(rdata_path)) stop("Missing Rdata: ", rdata_path)
  
  lst <- load_rdata_safe(rdata_path)
  
  # Controls @ T1 metadata
  des2 <- lst$design %>%
    mutate(sampleName = as.character(sampleName),
           sex        = factor(sex),
           patientType= as.character(patientType),
           timePoint  = as.character(timePoint),
           batch      = factor(batch),
           ageAtDraw  = as.numeric(ageAtDraw)) %>%
    filter(patientType == "Control", timePoint == "T1")
  
  samp <- des2$sampleName
  if (length(samp) == 0) stop("No Control@T1 samples in: ", sf)
  
  # the subsets we need from this file
  need_ss <- needed_pairs %>% filter(file == sf) %>% pull(subset)
  
  # safety: ensure each needed subset exists in matrices
  missing_in_mat <- need_ss[!need_ss %in% rownames(lst$pctParent)]
  if (length(missing_in_mat)) {
    stop("Needed subset(s) not found in pctParent for ", sf, " : ",
         paste(head(missing_in_mat, 5), collapse = " | "))
  }
  
  # extract pctParent values for Controls@T1
  mat_sub <- lst$pctParent[need_ss, samp, drop = FALSE]
  # store
  src_cache[[sf]] <- list(des2 = des2, mat = mat_sub)
}

# ---- assemble global (features × controls) matrix via union of columns ----
all_ctrl_cols <- unique(unlist(lapply(src_cache, function(x) colnames(x$mat))))
if (length(all_ctrl_cols) == 0) stop("No control columns found across sources.")

get_feature_vector <- function(sf, ss) {
  m <- src_cache[[sf]]$mat
  v <- as.numeric(m[ss, , drop = TRUE])
  names(v) <- colnames(m)
  out <- rep(NA_real_, length(all_ctrl_cols)); names(out) <- all_ctrl_cols
  out[names(v)] <- v
  out[all_ctrl_cols]  # return in canonical order
}

# build a data frame with one row per (file, subset)
rows <- map2(U$file, U$subset, get_feature_vector)
feat_mat <- do.call(rbind, rows)               # features × controls (numeric matrix)
storage.mode(feat_mat) <- "double"
rownames(feat_mat) <- U$subset
colnames(feat_mat) <- all_ctrl_cols

stopifnot(nrow(feat_mat) == nrow(U))
stopifnot(all(colnames(feat_mat) == all_ctrl_cols))

suppressPackageStartupMessages({ library(cluster) })

# -------------------------------
# CORRELATION (preserve sign) + FINGERPRINT DISTANCE + HCLUST
# -------------------------------

# Feature–feature Pearson correlation across Controls@T1  (preserve sign)
C <- cor(t(feat_mat), use = "pairwise.complete.obs", method = "pearson")  # features x features
# Euclidean distance between correlation "fingerprints" (rows of C) as in prior code
D <- rdist(C)
hc <- hclust(as.dist(D), method = "complete")

# -------------------------------
# ADAPTIVE CUT with signed r coherence: mean within-cluster r >= THold
# -------------------------------
THold <- 0.75         # << lowered from 0.75, preserving sign
#THold <- 0.68         # << lowered from 0.75, preserving sign
DecisionVal <- NA_real_

mean_within_r <- function(cl, Cmat) {
  k <- max(cl)
  vals <- numeric(0)
  for (j in seq_len(k)) {
    idx <- which(cl == j)
    if (length(idx) <= 1) {
      vals <- c(vals, 1)  # singleton cluster -> treat as perfectly "coherent"
    } else {
      subC <- Cmat[idx, idx, drop = TRUE]
      r    <- subC[lower.tri(subC, diag = FALSE)]  # signed r's
      vals <- c(vals, mean(r, na.rm = TRUE))
    }
  }
  mean(vals, na.rm = TRUE)
}

for (i in seq(1, 0.01, by = -0.001)) {
  cl_try <- cutree(hc, h = i * max(D))
  mwr    <- mean_within_r(cl_try, C)
  if (is.finite(mwr) && mwr >= THold) { DecisionVal <- i; break }
}
if (is.na(DecisionVal)) DecisionVal <- 0.05  # conservative fallback

cl_final    <- cutree(hc, h = DecisionVal * max(D))
names(cl_final) <- rownames(C)               # name by feature (subset)
k_final     <- max(cl_final)



# -------------------------------
# PICK 1 "TALL" PER CLUSTER
# max |slope_age|, tie-break lower FDR_file, then lower p_age
# -------------------------------
cluster_of <- function(subset_id) unname(cl_final[subset_id])

Clusters <- U %>%
  mutate(cluster = vapply(subset, cluster_of, integer(1)))

Tall <- Clusters %>%
  group_by(cluster) %>%
  arrange(desc(abs(slope_age)), FDR_file, p_age, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

U_tall <- Clusters %>%
  mutate(kept_tall = subset %in% Tall$subset)

# -------------------------------
# QC STATS TYPICALLY REPORTED
# - per-cluster signed-r summaries (min/median/mean/max, sd)
# - per-cluster |r| summaries (mean/median) for context
# - silhouette per feature and mean per cluster + overall
# - per-feature cohesion: mean and min signed r to its own cluster peers
# -------------------------------

# per-feature cohesion (signed r to own-cluster mates)
cohesion_df <- purrr::map_dfr(split(names(cl_final), cl_final), function(members){
  if (length(members) <= 1) {
    tibble(feature = members, intra_r_mean = NA_real_, intra_r_min = NA_real_, cluster = cl_final[members][1])
  } else {
    subC <- C[members, members, drop = TRUE]
    res  <- purrr::map_dfr(members, function(f){
      rvec <- subC[f, setdiff(members, f), drop = TRUE]
      tibble(feature = f, intra_r_mean = mean(rvec, na.rm = TRUE), intra_r_min = min(rvec, na.rm = TRUE))
    })
    res$cluster <- cl_final[members][1]
    res
  }
})

# silhouette (on fingerprint distance)
sil_df <- NULL
overall_sil <- NA_real_
s_obj <- tryCatch(cluster::silhouette(cl_final, dist = as.dist(D)), error = function(e) NULL)
if (!is.null(s_obj)) {
  sil_df <- as.data.frame(s_obj)
  # silhouette() orders rows same as names(cl_final); add feature id
  sil_df$feature <- rownames(s_obj)
  overall_sil <- mean(sil_df$sil_width, na.rm = TRUE)
}

# per-cluster signed r summaries
cluster_stats <- purrr::map_dfr(split(names(cl_final), cl_final), function(members){
  n <- length(members)
  if (n <= 1) {
    tibble(cluster = cl_final[members][1], n_members = n,
           mean_r = NA_real_, median_r = NA_real_, min_r = NA_real_, max_r = NA_real_, sd_r = NA_real_,
           mean_abs_r = NA_real_, median_abs_r = NA_real_,
           mean_sil = if (!is.null(sil_df)) mean(sil_df$sil_width[sil_df$feature %in% members], na.rm = TRUE) else NA_real_)
  } else {
    subC <- C[members, members, drop = TRUE]
    r    <- subC[lower.tri(subC, diag = FALSE)]          # signed
    tibble(cluster = cl_final[members][1], n_members = n,
           mean_r = mean(r, na.rm = TRUE),
           median_r = median(r, na.rm = TRUE),
           min_r = min(r, na.rm = TRUE),
           max_r = max(r, na.rm = TRUE),
           sd_r = sd(r, na.rm = TRUE),
           mean_abs_r = mean(abs(r), na.rm = TRUE),
           median_abs_r = median(abs(r), na.rm = TRUE),
           mean_sil = if (!is.null(sil_df)) mean(sil_df$sil_width[sil_df$feature %in% members], na.rm = TRUE) else NA_real_)
  }
}) %>%
  arrange(desc(n_members), desc(mean_r))

# Add which “tall” representative was chosen for each cluster (and its stats)
cluster_stats <- cluster_stats %>%
  left_join(Tall %>% dplyr::select(cluster, subset, slope_age, FDR_file, p_age),
            by = "cluster", relationship = "many-to-one") %>%
  rename(tall_subset = subset, tall_slope_age = slope_age, tall_FDR_file = FDR_file, tall_p_age = p_age)

# Optional: overall summary to console
message(sprintf("Clusters: %d | THold (signed r): %.2f | cut factor = %.3f | overall mean silhouette = %s",
                k_final, THold, DecisionVal, ifelse(is.na(overall_sil), "NA", sprintf("%.3f", overall_sil))))

# -------------------------------
# WRITE OUTPUTS
# -------------------------------
write_csv(Clusters,        clusters_out)          # every feature + its cluster id
write_csv(Tall,            clusters_tall_out)     # the kept “tall” set
write_csv(U_tall,          unique_with_tall_out)  # unique file annotated with kept_tall

# QC: per-cluster stats + per-feature cohesion + (optionally) silhouettes
clusters_stats_out  <- file.path(results_dir, "MASTER_age_screen_significant_global_cluster_stats.csv")
features_stats_out  <- file.path(results_dir, "MASTER_age_screen_significant_global_feature_cohesion.csv")
silhouette_out      <- file.path(results_dir, "MASTER_age_screen_significant_global_silhouette.csv")

write_csv(cluster_stats, clusters_stats_out)
write_csv(cohesion_df,   features_stats_out)
if (!is.null(sil_df)) write_csv(sil_df, silhouette_out)

message("Wrote:\n  - ", clusters_out,
        "\n  - ", clusters_tall_out,
        "\n  - ", unique_with_tall_out,
        "\n  - ", clusters_stats_out,
        "\n  - ", features_stats_out,
        if (!is.null(sil_df)) paste0("\n  - ", silhouette_out))
#=============================================================================================================================
#=============================================================================================================================

#visualization of TALL subset selection--------------------------------------------------------------30 OCT 2025

#----------------------------------------------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr); library(tidyr)
  library(ggplot2); library(ggrepel); library(patchwork); library(scales)
})

# ---- paths ----
base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
res75 <- file.path(base, "Cluster_0.75_results")

tall_75_path <- file.path(res75, "MASTER_age_screen_significant_global_clusters_TALL.csv")
coh_75_path  <- file.path(res75, "MASTER_age_screen_significant_global_feature_cohesion.csv")
sil_75_path  <- file.path(res75, "MASTER_age_screen_significant_global_silhouette.csv")

out_dir <- file.path(res75, "figs_75")
dir.create(out_dir, showWarnings = FALSE)

# ---- load ----
T75 <- read_csv(tall_75_path, show_col_types = FALSE)
C75 <- read_csv(coh_75_path,  show_col_types = FALSE)
S75 <- read_csv(sil_75_path,  show_col_types = FALSE)

# ---- helpers: canonicalize feature id and add a tag ----
has_feature_col <- function(df) {
  key <- tolower(trimws(names(df)))
  any(key %in% c("feature","subset","feature_id","name"))
}

canon_feature <- function(df) {
  if (!has_feature_col(df)) return(df)
  nms <- names(df); key <- tolower(trimws(nms))
  hit <- which(key %in% c("feature","subset","feature_id","name"))[1]
  if (!identical(nms[hit], "feature")) df <- dplyr::rename(df, feature = !!rlang::sym(nms[hit]))
  df
}

pick_sil <- function(S) {
  if (has_feature_col(S) && "sil_width" %in% names(S)) {
    S %>% dplyr::select(feature, sil_width)
  } else {
    tibble::tibble(feature = character(), sil_width = numeric())
  }
}

# ---- standardize ----
T75 <- canon_feature(T75) %>% mutate(th = "r>=0.75")
C75 <- canon_feature(C75) %>% mutate(th = "r>=0.75")
S75 <- canon_feature(S75) %>% mutate(th = "r>=0.75")

# sanity for required cols in tall table
req_cols <- c("feature","file","slope_age","FDR_file","p_age")
stopifnot(all(req_cols %in% names(T75)))

# ---- build tall+metrics for 0.75 ----
tall75 <- T75 %>%
  select(th, feature, file, slope_age, FDR_file, p_age) %>%
  left_join(C75 %>% select(feature, intra_r_mean, intra_r_min), by = "feature") %>%
  left_join(pick_sil(S75), by = "feature") %>%
  mutate(
    direction = if_else(slope_age >= 0, "up with age", "down with age"),
    importance = abs(slope_age),
    fdr_size = -log10(pmax(as.numeric(FDR_file), 1e-300))
  )

# ---- PLOT 1: Importance of tall subsets at r>=0.75 ----
# order by importance within plot for readability
tall75_plot <- tall75 %>%
  arrange(importance) %>%
  mutate(feature_f = factor(feature, levels = unique(feature)))

p_imp_75 <- ggplot(tall75_plot,
                   aes(x = importance, y = feature_f, color = direction, size = fdr_size)) +
  geom_point(alpha = 0.9) +
  scale_size_continuous(range = c(2, 5),
                        breaks = c(2, 4, 6),
                        labels = label_number(accuracy = 0.1)) +
  labs(
    x = "|slope_age| (pp per year)",
    y = NULL,
    color = "Direction vs age",
    size  = "-log10(FDR_file)",
    title = "Importance of tall subsets at signed-r coherence r>=0.75"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot",
        legend.position = "right")

ggsave(file.path(out_dir, "importance_talls_r_ge_0_75.pdf"),
       p_imp_75, width = 12, height = 10, device = cairo_pdf)
ggsave(file.path(out_dir, "importance_talls_r_ge_0_75.png"),
       p_imp_75, width = 12, height = 10, dpi = 300)

# ---- PLOT 2: Connectedness (cohesion vs silhouette) at r>=0.75 ----
# sil_width may be NA for some features; keep points with available values
p_conn_75 <- ggplot(tall75,
                    aes(x = intra_r_mean, y = sil_width, color = direction)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey65") +
  geom_point(size = 2.6, alpha = 0.9, na.rm = TRUE) +
  labs(
    x = "Mean signed r to own cluster (cohesion)",
    y = "Silhouette width",
    color = "Direction vs age",
    title = "Connectedness of tall subsets at signed-r coherence r>=0.75"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot")

ggsave(file.path(out_dir, "connectedness_talls_r_ge_0_75.pdf"),
       p_conn_75, width = 9, height = 7, device = cairo_pdf)
ggsave(file.path(out_dir, "connectedness_talls_r_ge_0_75.png"),
       p_conn_75, width = 9, height = 7, dpi = 300)

# ---- optional: write the joined tall75 table for record ----
readr::write_csv(tall75, file.path(out_dir, "tall_with_metrics_r_ge_0_75.csv"))

message("Wrote 0.75-only visuals and table to: ", out_dir)

