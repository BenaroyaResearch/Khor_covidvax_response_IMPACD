# ============================
# TC-only, T1: Subset ~ log2_titre
# Spearman for FDR; weighted OLS for slope/se/t
# Outputs: per-file (FDR_file < 1e-3) and master (FDR_global < 1e-3)
# ============================

suppressPackageStartupMessages({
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

# CyTOF Rdata directory
counts_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"

# Titre CSV (source of truth for Group/sample inclusion)
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"

# Output base
out_base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
per_file_dir <- file.path(out_base, "per_file")
dir.create(per_file_dir, showWarnings = FALSE)

# Significance thresholds
#alpha_master <- 0.001  # for master (global FDR)
#alpha_file   <- 0.001  # for per-file CSVs (per-file FDR)
alpha_master <- 0.005  # for master (global FDR)
alpha_file   <- 0.005  # for per-file CSVs (per-file FDR)
# Parallel toggle
use_parallel <- FALSE
n_workers    <- max(1L, parallel::detectCores() - 1L)

# -----------------------------
# HELPERS
# -----------------------------

`%||%` <- function(a, b) if (!is.null(a)) a else b


load_rdata_safe <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  
  get_obj <- function(nm) {
    if (exists(nm, envir = e)) return(get(nm, envir = e))  # inherits default TRUE (matches working code)
    if (exists("matrices", envir = e) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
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


extract_node_meta <- function(nodes_df, subset_name) {
  # Defensive coercions
  nodes_df <- as.data.frame(nodes_df, stringsAsFactors = FALSE)
  colnames(nodes_df) <- make.names(colnames(nodes_df), unique = FALSE)
  
  # Expected columns (after make.names): subset, depth, terminal_node, modifier_1, modifier_2, path, rootPath
  # Tolerate alternative capitalization/rowname keys
  has <- function(x) x %in% names(nodes_df)
  
  # Try 1: direct match on 'subset'
  row_idx <- if (has("subset")) which(nodes_df$subset == subset_name) else integer(0)
  
  # Try 2: match on 'path'
  if (length(row_idx) == 0 && has("path")) {
    row_idx <- which(nodes_df$path == subset_name)
  }
  
  # Try 3: match on rownames
  if (length(row_idx) == 0 && !is.null(rownames(nodes_df))) {
    row_idx <- which(rownames(nodes_df) == subset_name)
  }
  
  if (length(row_idx) == 0) {
    return(tibble::tibble(
      subset = subset_name,
      depth = NA_integer_,
      terminal_node = NA_character_,
      modifier_1 = NA_character_,
      modifier_2 = NA_character_,
      path = NA_character_,
      root = NA_character_
    ))
  }
  
  i <- row_idx[1]
  rp <- if (has("rootPath")) nodes_df$rootPath[i] else NA
  root <- if (is.na(rp) || is.null(rp)) NA_character_ else sub(".*/", "", as.character(rp))
  
  tibble::tibble(
    subset        = subset_name,
    depth         = suppressWarnings(as.integer(nodes_df$depth[i] %||% NA)),
    terminal_node = as.character(if (has("terminal_node")) nodes_df$terminal_node[i] else NA),
    modifier_1    = as.character(if (has("modifier_1")) nodes_df$modifier_1[i] else NA),
    modifier_2    = as.character(if (has("modifier_2")) nodes_df$modifier_2[i] else NA),
    path          = as.character(if (has("path")) nodes_df$path[i] else NA),
    root          = root
  )
}


# Core fit per subset (TC-only @ T1)
fit_one_subset <- function(subset_name, lst, file_tag, tc_t1) {
  pct   <- lst$pctParent
  par   <- lst$parentCounts
  pop   <- lst$popCounts
  nodes <- lst$nodes
  des   <- lst$design %>%
    mutate(sampleName = as.character(sampleName),
           timePoint  = as.character(timePoint))
  
  # Keep only T1 from the Rdata's design
  des_t1 <- des %>% filter(timePoint == "T1")
  
  # Intersect with TC-only from CSV (CSV is source of truth for Group)
  samp <- intersect(des_t1$sampleName, tc_t1$sampleName)
  if (length(samp) < 3L) return(NULL)  # need at least 3 points for stable stats
  
  # Ensure subset exists and columns exist
  if (!(subset_name %in% rownames(pct)) ||
      !(subset_name %in% rownames(par)) ||
      !(subset_name %in% rownames(pop))) return(NULL)
  if (!all(samp %in% colnames(pct)) ||
      !all(samp %in% colnames(par)) ||
      !all(samp %in% colnames(pop))) return(NULL)
  
  # Pull vectors aligned to 'samp'
  y_vec <- as.numeric(pct[subset_name, samp])
  wt    <- as.numeric(par[subset_name, samp])
  titre <- tc_t1$log2_titre[match(samp, tc_t1$sampleName)]
  
  # Enforce NA rules
  if (any(is.na(y_vec)) || any(is.na(wt)) || any(is.na(titre))) return(NULL)
  
  # Count filter: median(popCounts) > 10 on the used samples
  med_pop <- stats::median(as.numeric(pop[subset_name, samp]), na.rm = TRUE)
  if (!is.finite(med_pop) || med_pop <= 10) return(NULL)
  
  # Spearman correlation (used for FDR)
  sp <- suppressWarnings(cor.test(y_vec, titre, method = "spearman", exact = FALSE))
  p_spear <- unname(sp$p.value)
  
  # Weighted OLS for slope/se/t (reference only; FDR uses Spearman p)
  df_fit <- tibble(y = y_vec, log2_titre = titre, wt = wt)
  lm_fit <- tryCatch(lm(y ~ log2_titre, data = df_fit, weights = wt), error = function(e) e)
  if (inherits(lm_fit, "error")) return(NULL)
  co <- tryCatch(coef(summary(lm_fit)), error = function(e) e)
  if (inherits(co, "error") || !"log2_titre" %in% rownames(co)) return(NULL)
  
  slope <- unname(co["log2_titre", "Estimate"])
  se    <- unname(co["log2_titre", "Std. Error"])
  tval  <- unname(co["log2_titre", "t value"])
  
  meta <- extract_node_meta(nodes, subset_name)
  
  tibble(
    file                       = file_tag,
    subset                     = subset_name,
    n_controls                 = length(samp),
    median_popCount_control    = med_pop,
    slope_titre                = slope,
    se_titre                   = se,
    t_titre                    = tval,
    p_titre                    = p_spear,            # Spearman p-value (used for FDR)
    depth                      = meta$depth,
    terminal_node              = meta$terminal_node,
    modifier_1                 = meta$modifier_1,
    modifier_2                 = meta$modifier_2,
    path                       = meta$path,
    root                       = meta$root
  )
}

# -----------------------------
# PREP INPUTS
# -----------------------------

# Read titre CSV (CSV is source of truth for Group & inclusion)
titre_df <- readr::read_csv(titre_csv, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    Group      = as.character(Group),
    khorLabId  = as.character(khorLabId),
    log2_titre = as.numeric(log2_titre)
  )

# TC-only from CSV
tc_only <- titre_df %>%
  filter(Group == "TC") %>%
  select(sampleName, Group, khorLabId, log2_titre) %>%
  distinct(sampleName, .keep_all = TRUE)

# Gather Rdata files
rdata_files <- list.files(counts_dir, pattern = "\\.Rdata$", full.names = TRUE)
if (length(rdata_files) == 0L) stop("No .Rdata files found in counts_dir")

# Parallel mapping option
if (use_parallel) {
  suppressPackageStartupMessages({ library(future); library(future.apply) })
  plan(multisession, workers = n_workers)
  map_fun <- function(x, f, ...) future_lapply(x, f, ..., future.seed = TRUE) |> unlist(recursive = FALSE)
} else {
  map_fun <- function(x, f, ...) lapply(x, f, ...)
}

# -----------------------------
# MAIN LOOP
# -----------------------------

all_ok <- list()

for (f in rdata_files) {
  file_tag <- tools::file_path_sans_ext(basename(f))
  message(glue("Processing: {file_tag}"))
  
  lst <- load_rdata_safe(f)
  
  # Normalize rownames types (defensive)
  rownames(lst$pctParent)    <- as.character(rownames(lst$pctParent))
  rownames(lst$parentCounts) <- as.character(rownames(lst$parentCounts))
  rownames(lst$popCounts)    <- as.character(rownames(lst$popCounts))
  
  subsets <- intersect(rownames(lst$pctParent), rownames(lst$popCounts))
  if (length(subsets) == 0L) next
  
  # Fit each subset
  res_list <- map_fun(subsets, function(ss) fit_one_subset(ss, lst, file_tag, tc_only))
  res_df   <- bind_rows(res_list)
  
  if (nrow(res_df) == 0L) next
  
  # Per-file FDR (BH on Spearman p_titre)
  res_df <- res_df %>% mutate(FDR_file = p.adjust(p_titre, method = "BH"))
  
  # Save per-file significant table
  sig_file <- res_df %>% filter(FDR_file < alpha_file)
  out_file <- file.path(per_file_dir, paste0(file_tag, "_titre_corr_significant.csv"))
  #readr::write_csv(sig_file %>% select(-FDR_file), out_file)  # per spec: per-file uses FDR_file, but not required to include it in columns list
  # If you want FDR_file visible in per-file outputs, replace line above with:
  readr::write_csv(sig_file, out_file)
  
  # Keep all rows for global pooling
  all_ok[[file_tag]] <- res_df
}

# -----------------------------
# GLOBAL FDR & MASTER
# -----------------------------

pooled <- bind_rows(all_ok, .id = "file_block_id") %>% select(-file_block_id)
if (nrow(pooled) > 0) {
  pooled <- pooled %>%
    mutate(FDR_global = p.adjust(p_titre, method = "BH")) %>%
    arrange(FDR_global, p_titre)
  
  master_sig <- pooled %>%
    filter(FDR_global < alpha_master) %>%
    select(file, subset, n_controls, median_popCount_control,
           slope_titre, se_titre, t_titre, p_titre,
           depth, terminal_node, modifier_1, modifier_2, path, root,
           FDR_global)
  
  out_master <- file.path(out_base, "MASTER_titre_corr_significant_global.csv")
  readr::write_csv(master_sig, out_master)
} else {
  readr::write_csv(
    tibble(note = "No eligible tests across files (after filters)."),
    file.path(out_base, "MASTER_titre_corr_significant_global.csv")
  )
}

message("Done.")


# ----------------------------------------------------
# GLOBAL FDR & MASTER, master alpha changed to <0.009
# ---------------------------------------------------


suppressPackageStartupMessages({ library(dplyr); library(readr); library(tibble) })

# Paths
out_base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
out_master <- file.path(out_base, "MASTER_titre_corr_significant_global.csv")

# Ensure pooled exists and has FDR_global; if missing, (re)compute from p_titre
stopifnot(exists("pooled"))
pooled2 <- pooled
if (!("FDR_global" %in% names(pooled2))) {
  stopifnot("p_titre" %in% names(pooled2))
  pooled2 <- pooled2 %>%
    mutate(FDR_global = p.adjust(p_titre, method = "BH"))
}

# Write master with FDR_global < 0.009
master_alpha <- 0.009
master_sig <- pooled2 %>%
  filter(FDR_global < master_alpha) %>%
  arrange(FDR_global, p_titre) %>%
  select(file, subset, n_controls, median_popCount_control,
         slope_titre, se_titre, t_titre, p_titre,
         depth, terminal_node, modifier_1, modifier_2, path, root,
         FDR_global)

if (nrow(master_sig) > 0) {
  write_csv(master_sig, out_master)
} else {
  # If nothing passes, still write a small marker file so the step is explicit
  write_csv(tibble(note = paste0("No rows at FDR_global < ", master_alpha,
                                 " (n_tests = ", nrow(pooled2), ")")),
            out_master)
}

message("Wrote: ", out_master)


####===================================================================================
# 18 Dec 2025
# STEP 2: prunes Ig isotypes in non-Bcells and 
# reduces informational redundancy with unique terminal node + modifier 1 per lineage
####====================================================================================
# ----------------------------------------------------
# Prune Ig isotype-containing subsets from non-B cells
# ---------------------------------------------------


suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr); library(tibble)
})

# ==== Paths for current pipeline ====
in_path   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global.csv"
out_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED.csv"
audit_path<- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED_AUDIT.csv"

df <- readr::read_csv(in_path, show_col_types = FALSE)

# ==== Keep Ig isotypes ONLY for B cell files ====
allowed_files <- c("Bcells","Bcells_PB")
tokens_raw <- c("IgA+","IgA hi+","IgA low+","IgD+","IgM+","IgG+")

norm <- function(x) stringr::str_squish(tolower(ifelse(is.na(x), "", as.character(x))))
tokens <- norm(tokens_raw)

has_bad_token <- function(x) {
  y <- norm(x)
  y %in% tokens
}

# Check only these three fields (as before)
tn_bad <- has_bad_token(df$terminal_node)
m1_bad <- has_bad_token(df$modifier_1)
m2_bad <- has_bad_token(df$modifier_2)
any_bad <- tn_bad | m1_bad | m2_bad

is_allowed_file <- !is.na(df$file) & df$file %in% allowed_files

# Flag rows to prune: isotype token present BUT file is not a B-cell file
prune_flag <- (!is_allowed_file) & any_bad

# ---- Summary ----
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
    select(file, subset, terminal_node, modifier_1, modifier_2, path, FDR_global) %>%
    head(20)
)

# ---- Write pruned + audit ----
df_pruned <- df[!prune_flag, , drop = FALSE]
readr::write_csv(df_pruned, out_path)
cat("Wrote: ", out_path, " (rows kept: ", nrow(df_pruned), " of ", nrow(df), ")\n", sep = "")

pruned_rows <- df[prune_flag, , drop = FALSE]
if (nrow(pruned_rows) > 0) {
  readr::write_csv(pruned_rows, audit_path)
  cat("Audit wrote: ", audit_path, " (rows pruned: ", nrow(pruned_rows), ")\n", sep = "")
} else {
  cat("No rows were pruned; no audit file written.\n")
}

# ---- Post-write validation: ensure no Ig tokens remain in non-B files ----
val_any_bad <- has_bad_token(df_pruned$terminal_node) |
  has_bad_token(df_pruned$modifier_1) |
  has_bad_token(df_pruned$modifier_2)
val_is_allowed <- !is.na(df_pruned$file) & df_pruned$file %in% allowed_files
violations <- which((!val_is_allowed) & val_any_bad)

if (length(violations) == 0) {
  cat("Validation passed: no Ig-isotype rows remain in non-B cell files.\n")
} else {
  cat("Validation WARNING: ", length(violations),
      " violating rows remain. Showing first 10:\n", sep = "")
  print(
    df_pruned[violations, c("file","subset","terminal_node","modifier_1","modifier_2","path","FDR_global")][1:min(10, length(violations)), ]
  )
}

# ===== PRUNE: unique terminal_node per lineage (FDR_global, tie-break by |slope_titre|) =====
suppressPackageStartupMessages({ library(readr); library(dplyr) })

in_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED.csv"
out_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED_uniqueLineageTerminal.csv"

df <- readr::read_csv(in_path, show_col_types = FALSE)

# keep only rows with required fields present
df2 <- df %>%
  filter(!is.na(lineage), !is.na(terminal_node), !is.na(FDR_global))

n_before <- nrow(df2)

# within each (lineage, terminal_node), keep the single best row:
# 1) lowest FDR_global
# 2) tie-break by larger abs(slope_titre)
df_unique <- df2 %>%
  arrange(lineage, terminal_node, FDR_global, desc(abs(slope_titre))) %>%
  group_by(lineage, terminal_node) %>%
  slice(1) %>%
  ungroup()

n_after <- nrow(df_unique)
message("Unique (lineage, terminal_node): kept ", n_after, " of ", n_before, " rows.")

readr::write_csv(df_unique, out_path)
message("Wrote: ", out_path)



####===================================================================================
# 18 Dec 2025
# STEP 3: keep 1 unique terminal_node per file, choosing the winner by lowest FDR_file, 
# tie-break larger abs(slope_titre)
####====================================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
})

# -----------------------------
# CONFIG
# -----------------------------
base_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC"
base_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_DS"

in_name <- "MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1.csv"

in_tc <- file.path(base_tc, in_name)
in_ds <- file.path(base_ds, in_name)

out_name       <- "MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal.csv"
out_audit_name <- "MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal_AUDIT.csv"

# -----------------------------
# FUNCTION
# -----------------------------
prune_unique_terminal_per_file <- function(in_path, out_base, grp_tag) {
  stopifnot(file.exists(in_path))
  df <- readr::read_csv(in_path, show_col_types = FALSE)
  
  req <- c("file", "terminal_node", "FDR_file", "slope_titre")
  if (!all(req %in% names(df))) {
    stop(grp_tag, ": missing required columns: ", paste(setdiff(req, names(df)), collapse = ", "))
  }
  
  df <- df %>%
    mutate(
      file          = as.character(file),
      terminal_node = as.character(terminal_node),
      FDR_file      = as.numeric(FDR_file),
      slope_titre   = as.numeric(slope_titre)
    )
  
  # Mark the "kept" row within each (file, terminal_node)
  df_ranked <- df %>%
    filter(!is.na(file), !is.na(terminal_node), !is.na(FDR_file)) %>%
    arrange(file, terminal_node, FDR_file, desc(abs(slope_titre))) %>%
    group_by(file, terminal_node) %>%
    mutate(.rank = row_number()) %>%
    ungroup()
  
  kept   <- df_ranked %>% filter(.rank == 1) %>% select(-.rank)
  pruned <- df_ranked %>% filter(.rank >  1) %>% select(-.rank)
  
  out_path <- file.path(out_base, out_name)
  audit_path <- file.path(out_base, out_audit_name)
  
  readr::write_csv(kept, out_path)
  readr::write_csv(pruned, audit_path)
  
  message("===== ", grp_tag, " unique terminal_node per file =====")
  message("Input rows:   ", nrow(df))
  message("Kept rows:    ", nrow(kept))
  message("Pruned rows:  ", nrow(pruned))
  message("Wrote: ", out_path)
  message("Wrote: ", audit_path)
  
  # Quick per-file sanity summary (printed)
  message("Per-file rows kept (top 15):")
  print(
    kept %>%
      count(file, name = "n_kept") %>%
      arrange(desc(n_kept)) %>%
      head(15)
  )
}

# -----------------------------
# RUN
# -----------------------------
prune_unique_terminal_per_file(in_tc, base_tc, "TC")
prune_unique_terminal_per_file(in_ds, base_ds, "DS")


 

####===================================================================================
# 18 Dec 2025
# TASK B: Take TC T3-hit subsets, test correlation in DS using
#         raw_ds_matrix.csv + T3 titre table, then plot TC vs DS
####===================================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(stats)
})

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# TC T3 hit list
tc_t3_hits_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED_uniqueLineageTerminal.csv"

# DS matrix (rows=subsets via 'feature', cols=sampleName)
ds_matrix_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/FeatureMatrices/raw_ds_matrix.csv"

# T3 titre table (contains TC + DS)
t3_titre_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"

# Manifest for pulling TC points for overlay plots (same 88 Rdata)
manifest_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/MANIFEST_CyTOF_counts_88.csv"

out_dir_B <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T3_Ab_titre"
plots_dir_B <- file.path(out_dir_B, "plots")
dir.create(plots_dir_B, recursive = TRUE, showWarnings = FALSE)

p_thresh <- 0.05

# ---- helpers reused (minimal) ----
spearman_stats <- function(y, x) {
  ct <- suppressWarnings(cor.test(y, x, method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = unname(ct$p.value))
}
safe_filename <- function(x) {
  x <- gsub("/", "_", x, fixed = TRUE)
  x <- gsub(" ", "_", x, fixed = TRUE)
  x <- gsub(":", "-", x, fixed = TRUE)
  x <- gsub(",", "_", x, fixed = TRUE)
  x
}
load_rdata_safe <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  get_obj <- function(nm) {
    if (exists(nm, envir = e)) return(get(nm, envir = e))
    if (exists("matrices", envir = e) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
    stop(paste0("Required object '", nm, "' not found in ", basename(path)))
  }
  list(
    pctParent    = get_obj("pctParent"),
    design       = get_obj("design")
  )
}
pull_tc_points_from_rdata <- function(fp, subset_nm, tc_t3_df) {
  lst <- load_rdata_safe(fp)
  des <- lst$design %>% mutate(sampleName = as.character(sampleName), timePoint = as.character(timePoint))
  des_t1 <- des %>% filter(timePoint == "T1")
  
  samp <- intersect(des_t1$sampleName, tc_t3_df$sampleName)
  if (length(samp) < 3L) return(NULL)
  
  if (!(subset_nm %in% rownames(lst$pctParent))) return(NULL)
  if (!all(samp %in% colnames(lst$pctParent))) return(NULL)
  
  y <- as.numeric(lst$pctParent[subset_nm, samp])
  x <- tc_t3_df$log2_titre[match(samp, tc_t3_df$sampleName)]
  if (any(is.na(y)) || any(is.na(x))) return(NULL)
  
  tibble(group="TC", sampleName=samp, pctParent=y, log2_titre=x)
}

make_overlay_plot <- function(df_pts, subset_nm, file_tag, st_tc, st_ds, out_path) {
  ann_tc <- sprintf("TC: rho=%.3f, p=%.3g", st_tc$rho, st_tc$p)
  ann_ds <- sprintf("DS: rho=%.3f, p=%.3g", st_ds$rho, st_ds$p)
  
  p <- ggplot(df_pts, aes(x = log2_titre, y = pctParent, color = group)) +
    geom_point(size = 2.4, alpha = 0.85) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
    scale_color_manual(values = pal_grp) +
    labs(
      title = "T1 pctParent vs T3 log2 titre",
      subtitle = paste0(file_tag, " | ", subset_nm),
      x = "T3 log2 antibody titre",
      y = "CyTOF subset frequency (pctParent)"
    ) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2,
             label = paste(ann_tc, ann_ds, sep = "\n"), size = 4.2, fontface = "bold") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face="bold"), legend.title = element_blank())
  
  ggsave(out_path, p, width = 7.2, height = 5.2, units = "in", dpi = 600)
}

# -----------------------------
# READ INPUTS
# -----------------------------
stopifnot(file.exists(tc_t3_hits_path), file.exists(ds_matrix_path), file.exists(t3_titre_path), file.exists(manifest_path))

tc_t3_hits <- readr::read_csv(tc_t3_hits_path, show_col_types = FALSE) %>%
  mutate(file = as.character(file), subset = as.character(subset))

t3_titre <- readr::read_csv(t3_titre_path, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    Group      = as.character(Group),
    log2_titre = as.numeric(log2_titre)
  )

tc_t3_df <- t3_titre %>% filter(Group == "TC") %>%
  select(sampleName, Group, log2_titre) %>% distinct(sampleName, .keep_all = TRUE)

ds_t3_df <- t3_titre %>% filter(Group == "DS") %>%
  select(sampleName, Group, log2_titre) %>% distinct(sampleName, .keep_all = TRUE)

# DS matrix: first col 'feature' = subset id; rest columns = sampleName
ds_mat <- readr::read_csv(ds_matrix_path, show_col_types = FALSE)
if (!("feature" %in% names(ds_mat))) stop("raw_ds_matrix.csv must have first column named 'feature'.")

ds_feat <- as.character(ds_mat$feature)
ds_mat2 <- ds_mat %>% select(-feature)
ds_samples <- names(ds_mat2)

# confirm DS matrix columns map to titre sampleName
if (!all(ds_samples %in% ds_t3_df$sampleName)) {
  missing <- setdiff(ds_samples, ds_t3_df$sampleName)
  warning("Some DS matrix sample columns not found in DS T3 titre table (showing up to 10): ",
          paste(head(missing, 10), collapse = ", "))
}

# Manifest for TC overlay point pulling
manifest <- readr::read_csv(manifest_path, show_col_types = FALSE) %>%
  mutate(full_path = as.character(full_path)) %>%
  distinct(full_path, .keep_all = TRUE) %>%
  mutate(file_tag = tools::file_path_sans_ext(basename(full_path)))

file_map <- manifest %>% select(file_tag, full_path)

# -----------------------------
# TEST DS CORRELATIONS FOR TC T3 HIT SUBSETS
# -----------------------------
tests <- tc_t3_hits %>% distinct(file, subset, .keep_all = TRUE)

audit_missing_in_ds_matrix <- list()
audit_missing_rdata <- list()
audit_rdata_load_fail <- list()
res <- list()

for (i in seq_len(nrow(tests))) {
  file_tag  <- tests$file[i]
  subset_nm <- tests$subset[i]
  
  # DS matrix row index
  idx <- match(subset_nm, ds_feat)
  if (is.na(idx)) {
    audit_missing_in_ds_matrix[[length(audit_missing_in_ds_matrix) + 1]] <- tibble(
      file = file_tag, subset = subset_nm, reason = "subset not found in raw_ds_matrix feature column"
    )
    next
  }
  
  # Extract DS y vector aligned to DS titre sampleName
  y_all <- as.numeric(ds_mat2[idx, , drop = TRUE])
  names(y_all) <- ds_samples
  
  # Align to DS titre samples (intersection)
  samp <- intersect(ds_samples, ds_t3_df$sampleName)
  if (length(samp) < 3L) next
  
  y <- y_all[samp]
  x <- ds_t3_df$log2_titre[match(samp, ds_t3_df$sampleName)]
  if (any(is.na(y)) || any(is.na(x))) next
  
  st_ds <- spearman_stats(y, x)
  
  # TC stats (from the original TC table if present)
  # If tc_t3_hits already contains p_titre/rho, use those columns when available; otherwise compute from Rdata.
  st_tc <- list(rho = NA_real_, p = NA_real_)
  if ("p_titre" %in% names(tc_t3_hits)) {
    # original table stores Spearman p as p_titre; rho may not be stored
    # we will compute TC rho/p from Rdata for plotting consistency
    fp <- file_map$full_path[match(file_tag, file_map$file_tag)]
    if (!is.na(fp) && file.exists(fp)) {
      tc_pts <- tryCatch(pull_tc_points_from_rdata(fp, subset_nm, tc_t3_df), error = function(e) e)
      if (!inherits(tc_pts, "error") && !is.null(tc_pts)) {
        st_tc <- spearman_stats(tc_pts$pctParent, tc_pts$log2_titre)
      }
    }
  }
  
  res[[length(res) + 1]] <- tibble(
    file = file_tag,
    subset = subset_nm,
    n_DS = length(samp),
    rho_DS = st_ds$rho,
    p_DS = st_ds$p,
    rho_TC = st_tc$rho,
    p_TC = st_tc$p
  )
  
  # Plot if DS shows evidence (p < threshold)
  if (is.finite(st_ds$p) && st_ds$p < p_thresh) {
    # DS points for plot
    ds_pts <- tibble(group="DS", sampleName=samp, pctParent=y, log2_titre=x)
    
    # TC points for overlay
    fp <- file_map$full_path[match(file_tag, file_map$file_tag)]
    if (is.na(fp) || !file.exists(fp)) {
      audit_missing_rdata[[length(audit_missing_rdata) + 1]] <- tibble(
        file = file_tag, subset = subset_nm, reason = "Missing Rdata for TC overlay"
      )
      next
    }
    tc_pts <- tryCatch(pull_tc_points_from_rdata(fp, subset_nm, tc_t3_df), error = function(e) e)
    if (inherits(tc_pts, "error")) {
      audit_rdata_load_fail[[length(audit_rdata_load_fail) + 1]] <- tibble(
        file = file_tag, subset = subset_nm, error = as.character(tc_pts$message)
      )
      next
    }
    if (is.null(tc_pts)) next
    
    df_plot <- bind_rows(ds_pts, tc_pts)
    out_plot <- file.path(plots_dir_B, paste0(file_tag, "__", safe_filename(subset_nm), "__TCvsDS_T3.png"))
    make_overlay_plot(df_plot, subset_nm, file_tag, st_tc, st_ds, out_plot)
  }
}

res_B <- bind_rows(res) %>%
  mutate(FDR_DS = p.adjust(p_DS, method = "BH")) %>%
  arrange(FDR_DS, p_DS)

out_table_B <- file.path(out_dir_B, "TC_T3_hits_tested_in_DS_from_raw_ds_matrix_Spearman_results.csv")
readr::write_csv(res_B, out_table_B)

readr::write_csv(bind_rows(audit_missing_in_ds_matrix) %||% tibble(note="none"),
                 file.path(out_dir_B, "AUDIT_missing_subsets_in_raw_ds_matrix.csv"))
readr::write_csv(bind_rows(audit_missing_rdata) %||% tibble(note="none"),
                 file.path(out_dir_B, "AUDIT_missing_Rdata_for_TC_overlay.csv"))
readr::write_csv(bind_rows(audit_rdata_load_fail) %||% tibble(note="none"),
                 file.path(out_dir_B, "AUDIT_Rdata_load_failures_for_TC_overlay.csv"))

message("TASK B wrote: ", out_table_B)
message("TASK B plots in: ", plots_dir_B)
