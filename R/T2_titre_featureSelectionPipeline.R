# ============================
# Group-specific, T1: Subset ~ log2_titre (T2 titres)
# Spearman for FDR; weighted OLS for slope/se/t
# Outputs (per group):
#   - per-file significant CSVs (FDR_file < alpha_file)
#   - MASTER all-tests CSV (with FDR_global)
#   - MASTER significant CSV (FDR_global < alpha_master)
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

# T2 titre CSV (source of truth for Group/sample inclusion)
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T2_titre_linearRegression/CHECK_T2_titre_mapping_Chronological_model.csv"

# Output root (NEW for T2)
out_root <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# Significance thresholds (NEW)
alpha_master <- 0.01  # global FDR threshold
alpha_file   <- 0.01  # per-file FDR threshold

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
    if (exists(nm, envir = e)) return(get(nm, envir = e))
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
  nodes_df <- as.data.frame(nodes_df, stringsAsFactors = FALSE)
  colnames(nodes_df) <- make.names(colnames(nodes_df), unique = FALSE)
  
  has <- function(x) x %in% names(nodes_df)
  
  row_idx <- if (has("subset")) which(nodes_df$subset == subset_name) else integer(0)
  if (length(row_idx) == 0 && has("path")) row_idx <- which(nodes_df$path == subset_name)
  if (length(row_idx) == 0 && !is.null(rownames(nodes_df))) row_idx <- which(rownames(nodes_df) == subset_name)
  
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

# Core fit per subset (group-specific @ T1)
fit_one_subset <- function(subset_name, lst, file_tag, grp_df, grp_tag) {
  pct   <- lst$pctParent
  par   <- lst$parentCounts
  pop   <- lst$popCounts
  nodes <- lst$nodes
  des   <- lst$design %>%
    mutate(sampleName = as.character(sampleName),
           timePoint  = as.character(timePoint))
  
  # Keep only T1 from the Rdata's design
  des_t1 <- des %>% filter(timePoint == "T1")
  
  # Intersect with group-only from CSV (CSV is source of truth)
  samp <- intersect(des_t1$sampleName, grp_df$sampleName)
  if (length(samp) < 3L) return(NULL)
  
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
  titre <- grp_df$log2_titre[match(samp, grp_df$sampleName)]
  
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
    group                      = grp_tag,
    file                       = file_tag,
    subset                     = subset_name,
    n_group                    = length(samp),
    median_popCount_group      = med_pop,
    slope_titre                = slope,
    se_titre                   = se,
    t_titre                    = tval,
    p_titre                    = p_spear,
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

titre_df <- readr::read_csv(titre_csv, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    Group      = as.character(Group),
    khorLabId  = as.character(khorLabId),
    log2_titre = as.numeric(log2_titre)
  )

tc_only <- titre_df %>%
  filter(Group == "TC") %>%
  select(sampleName, Group, khorLabId, log2_titre) %>%
  distinct(sampleName, .keep_all = TRUE)

ds_only <- titre_df %>%
  filter(Group == "DS") %>%
  select(sampleName, Group, khorLabId, log2_titre) %>%
  distinct(sampleName, .keep_all = TRUE)

group_map <- list(
  TC = tc_only,
  DS = ds_only
)

# Gather Rdata files
# rdata_files <- list.files(counts_dir, pattern = "\\.Rdata$", full.names = TRUE)
# if (length(rdata_files) == 0L) stop("No .Rdata files found in counts_dir")
# 


# -----------------------------
# FILE MANIFEST (source of truth for the 88 CyTOF .Rdata files)
# -----------------------------
manifest_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/MANIFEST_CyTOF_counts_88.csv"

manifest <- readr::read_csv(manifest_path, show_col_types = FALSE) %>%
  mutate(
    file_name = as.character(file_name),
    full_path = as.character(full_path)
  )

req_cols <- c("file_name", "full_path")
if (!all(req_cols %in% names(manifest))) {
  stop("Manifest must contain columns: ", paste(req_cols, collapse = ", "))
}

# De-dup in case the manifest has repeats
manifest <- manifest %>% distinct(full_path, .keep_all = TRUE)

# Existence check
manifest <- manifest %>% mutate(file_exists = file.exists(full_path))

# Audit tables (written to out_root so it travels with the analysis outputs)
audit_used_path    <- file.path(out_root, "AUDIT_manifest_used_files.csv")
audit_missing_path <- file.path(out_root, "AUDIT_manifest_missing_files.csv")

readr::write_csv(manifest %>% filter(file_exists),  audit_used_path)
readr::write_csv(manifest %>% filter(!file_exists), audit_missing_path)

message("Manifest rows: ", nrow(manifest))
message("Files found:   ", sum(manifest$file_exists))
message("Files missing: ", sum(!manifest$file_exists))
message("Wrote: ", audit_used_path)
message("Wrote: ", audit_missing_path)

# Only screen files that exist (per your instruction: skip + audit)
rdata_files <- manifest %>% filter(file_exists) %>% pull(full_path)
if (length(rdata_files) == 0L) stop("No existing files in manifest. Check: ", manifest_path)


# -----------------------------
# Parallel mapping option (needed because map_fun is used below)
# -----------------------------

if (use_parallel) {
  suppressPackageStartupMessages({ library(future); library(future.apply) })
  plan(multisession, workers = n_workers)
  map_fun <- function(x, f, ...) future_lapply(x, f, ..., future.seed = TRUE) |> unlist(recursive = FALSE)
} else {
  map_fun <- function(x, f, ...) lapply(x, f, ...)
}

# -----------------------------
# Track load failures across groups so we don't retry broken files
# -----------------------------
load_fail_paths <- character()
audit_load_fail <- list()
# -----------------------------
# MAIN LOOP (run TC and DS separately)
# -----------------------------

for (grp_tag in names(group_map)) {
  
  grp_df <- group_map[[grp_tag]]
  message(glue("===== GROUP: {grp_tag} (n titre samples = {nrow(grp_df)}) ====="))
  
  out_base <- file.path(out_root, paste0("Group_", grp_tag))
  dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
  per_file_dir <- file.path(out_base, "per_file")
  dir.create(per_file_dir, showWarnings = FALSE)
  
  all_ok <- list()
  
  for (f in rdata_files) {
    file_tag <- tools::file_path_sans_ext(basename(f))
    message(glue("Processing: {file_tag}"))
    
    #lst <- load_rdata_safe(f)
    
    if (f %in% load_fail_paths) next
    
    lst <- tryCatch(
      load_rdata_safe(f),
      error = function(e) {
        load_fail_paths <<- c(load_fail_paths, f)
        audit_load_fail[[length(audit_load_fail) + 1]] <<- tibble(
          full_path = f,
          file_tag  = tools::file_path_sans_ext(basename(f)),
          error     = as.character(e$message)
        )
        message("SKIP (load failed): ", basename(f), " | ", e$message)
        return(NULL)
      }
    )
    if (is.null(lst)) next
    
    
    # Normalize rownames types (defensive)
    rownames(lst$pctParent)    <- as.character(rownames(lst$pctParent))
    rownames(lst$parentCounts) <- as.character(rownames(lst$parentCounts))
    rownames(lst$popCounts)    <- as.character(rownames(lst$popCounts))
    
    subsets <- intersect(rownames(lst$pctParent), rownames(lst$popCounts))
    if (length(subsets) == 0L) next
    
    res_list <- map_fun(subsets, function(ss) fit_one_subset(ss, lst, file_tag, grp_df, grp_tag))
    res_df   <- bind_rows(res_list)
    
    if (nrow(res_df) == 0L) next
    
    # Per-file FDR (BH on Spearman p_titre)
    res_df <- res_df %>% mutate(FDR_file = p.adjust(p_titre, method = "BH"))
    
    # Save per-file significant table
    sig_file <- res_df %>% filter(FDR_file < alpha_file)
    out_file <- file.path(per_file_dir, paste0(file_tag, "_T2_titre_corr_significant.csv"))
    readr::write_csv(sig_file, out_file)
    
    # Keep all rows for global pooling
    all_ok[[file_tag]] <- res_df
  }
  
  # -----------------------------
  # GLOBAL FDR & MASTER (per group)
  # -----------------------------
  
  pooled <- bind_rows(all_ok, .id = "file_block_id") %>% select(-file_block_id)
  
  if (nrow(pooled) > 0) {
    pooled <- pooled %>%
      mutate(FDR_global = p.adjust(p_titre, method = "BH")) %>%
      arrange(FDR_global, p_titre)
    
    # MASTER: all tests (this is your “database” table)
    out_all <- file.path(out_base, "MASTER_T2_titre_corr_ALL_global.csv")
    readr::write_csv(pooled, out_all)
    
    # MASTER: significant only
    master_sig <- pooled %>%
      filter(FDR_global < alpha_master) %>%
      select(group, file, subset, n_group, median_popCount_group,
             slope_titre, se_titre, t_titre, p_titre,
             depth, terminal_node, modifier_1, modifier_2, path, root,
             FDR_global)
    
    out_master <- file.path(out_base, "MASTER_T2_titre_corr_significant_global.csv")
    readr::write_csv(master_sig, out_master)
    
  } else {
    readr::write_csv(
      tibble(note = "No eligible tests across files (after filters)."),
      file.path(out_base, "MASTER_T2_titre_corr_significant_global.csv")
    )
    readr::write_csv(
      tibble(note = "No eligible tests across files (after filters)."),
      file.path(out_base, "MASTER_T2_titre_corr_ALL_global.csv")
    )
  }
  
  message(glue("Done group: {grp_tag}"))
}

message("All groups done.")

audit_load_path <- file.path(out_root, "AUDIT_load_failures.csv")
if (length(audit_load_fail) > 0) {
  readr::write_csv(bind_rows(audit_load_fail), audit_load_path)
} else {
  readr::write_csv(tibble(note = "No load failures."), audit_load_path)
}
message("Wrote: ", audit_load_path)


### create new master files with fdr_file<0.01 cut off==============================================
#
### ================================================================================================


# build_master_from_perfile_sig("TC")
# build_master_from_perfile_sig("DS")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
})

# Inputs
in_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_DS/MASTER_T2_titre_corr_ALL_global.csv"
in_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_ALL_global.csv"

# Outputs (default naming you approved)
out_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_DS/MASTER_T2_titre_corr_FDRfile_lt_0.05.csv"
out_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05.csv"

fdr_cut <- 0.05

filter_write <- function(in_path, out_path, grp_tag) {
  stopifnot(file.exists(in_path))
  
  df <- readr::read_csv(in_path, show_col_types = FALSE)
  
  # Hard checks so we fail loudly if the table isn't what we think it is
  req <- c("FDR_file", "subset", "file")
  if (!all(req %in% names(df))) {
    stop("Missing required columns in ", grp_tag, " table: ",
         paste(setdiff(req, names(df)), collapse = ", "))
  }
  
  df_out <- df %>%
    mutate(FDR_file = as.numeric(FDR_file)) %>%
    filter(!is.na(FDR_file), FDR_file < fdr_cut) %>%
    arrange(FDR_file, p_titre)
  
  readr::write_csv(df_out, out_path)
  message(grp_tag, ": kept ", nrow(df_out), " rows at FDR_file < ", fdr_cut)
  message("Wrote: ", out_path)
}

filter_write(in_tc, out_tc, "TC")
filter_write(in_ds, out_ds, "DS")

####===================================================================================
# 18 Dec 2025
# STEP 2: Prunes Ig-isotype tokens from any lineage other than Bcells (checks terminal_node, modifier_1, modifier_2)
# reduces to 1 unique (terminal_node + modifier_1) per lineage
####====================================================================================
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

# -----------------------------
# CONFIG
# -----------------------------
base_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC"
base_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_DS"

in_tc <- file.path(base_tc, "MASTER_T2_titre_corr_FDRfile_lt_0.05.csv")
in_ds <- file.path(base_ds, "MASTER_T2_titre_corr_FDRfile_lt_0.05.csv")

allowed_lineages <- c("Bcells","CD4Teff","pDC","CD4Treg","CD8Teff","NK")

# Ig tokens to prune from non-Bcells
tokens_raw <- c("IgA+","IgA hi+","IgA low+","IgD+","IgM+","IgG+")

# -----------------------------
# HELPERS
# -----------------------------
norm <- function(x) stringr::str_squish(tolower(ifelse(is.na(x), "", as.character(x))))
tokens <- norm(tokens_raw)

has_ig_token <- function(x) {
  y <- norm(x)
  y %in% tokens
}

prune_and_unique <- function(in_path, out_base, grp_tag) {
  stopifnot(file.exists(in_path))
  dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
  
  df <- readr::read_csv(in_path, show_col_types = FALSE)
  
  # Hard checks (fail loudly if structure changed)
  req <- c("lineage","terminal_node","modifier_1","modifier_2","FDR_file","slope_titre","file","subset")
  if (!all(req %in% names(df))) {
    stop(grp_tag, ": missing required columns: ", paste(setdiff(req, names(df)), collapse = ", "))
  }
  
  # Validate lineage values (no silent weirdness)
  bad_lin <- df %>%
    mutate(lineage = as.character(lineage)) %>%
    filter(is.na(lineage) | !(lineage %in% allowed_lineages))
  if (nrow(bad_lin) > 0) {
    stop(grp_tag, ": found NA or unexpected lineage values. Fix lineage column first. مثال rows = ", nrow(bad_lin))
  }
  
  df <- df %>%
    mutate(
      lineage    = as.character(lineage),
      FDR_file   = as.numeric(FDR_file),
      slope_titre= as.numeric(slope_titre)
    )
  
  # ---- Ig prune rule:
  # if lineage != Bcells AND any Ig token appears in terminal_node/modifier_1/modifier_2 => prune
  tn_bad <- has_ig_token(df$terminal_node)
  m1_bad <- has_ig_token(df$modifier_1)
  m2_bad <- has_ig_token(df$modifier_2)
  any_bad <- tn_bad | m1_bad | m2_bad
  
  prune_flag <- (df$lineage != "Bcells") & any_bad
  
  # Write PRUNED + AUDIT
  out_pruned <- file.path(out_base, "MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig.csv")
  out_audit  <- file.path(out_base, "MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_AUDIT.csv")
  
  df_pruned <- df[!prune_flag, , drop = FALSE]
  df_audit  <- df[ prune_flag, , drop = FALSE]
  
  readr::write_csv(df_pruned, out_pruned)
  readr::write_csv(df_audit,  out_audit)
  
  message("===== ", grp_tag, " Ig prune =====")
  message("Input rows:   ", nrow(df))
  message("Pruned rows:  ", sum(prune_flag, na.rm = TRUE))
  message("Kept rows:    ", nrow(df_pruned))
  message("Wrote: ", out_pruned)
  message("Wrote: ", out_audit)
  
  # ---- Uniqueness prune: 1 unique (terminal_node + modifier_1) per lineage
  # tie-break: lowest FDR_file, then larger abs(slope_titre)
  out_unique <- file.path(out_base, "MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1.csv")
  
  df_unique <- df_pruned %>%
    filter(!is.na(lineage), !is.na(terminal_node), !is.na(FDR_file)) %>%
    arrange(lineage, terminal_node, modifier_1, FDR_file, desc(abs(slope_titre))) %>%
    group_by(lineage, terminal_node, modifier_1) %>%
    slice(1) %>%
    ungroup()
  
  readr::write_csv(df_unique, out_unique)
  
  message("===== ", grp_tag, " unique (lineage, terminal_node, modifier_1) =====")
  message("Kept unique rows: ", nrow(df_unique), " of ", nrow(df_pruned))
  message("Wrote: ", out_unique)
}

# -----------------------------
# RUN
# -----------------------------
prune_and_unique(in_tc, base_tc, "TC")
prune_and_unique(in_ds, base_ds, "DS")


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
# STEP 4: prune TC for FDR_global <0.05
# DS had no sig FDR_global, only sig FDR_file
####====================================================================================


suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
})

in_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal.csv"

out_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal_FDRglobal_lt_0.05.csv"

stopifnot(file.exists(in_tc))

df <- readr::read_csv(in_tc, show_col_types = FALSE)

if (!("FDR_global" %in% names(df))) {
  stop("Missing required column 'FDR_global' in: ", in_tc)
}

df2 <- df %>%
  mutate(FDR_global = as.numeric(FDR_global)) %>%
  filter(!is.na(FDR_global), FDR_global < 0.05) %>%
  arrange(FDR_global, FDR_file, p_titre)

readr::write_csv(df2, out_tc)

message("TC final filter: kept ", nrow(df2), " of ", nrow(df), " rows at FDR_global < 0.05")
message("Wrote: ", out_tc)


# ============================================================
# 18 Dec 2025
# TASK A: Take TC T2-hit subsets, re-test in DS using CyTOF Rdata
#         and make TC vs DS overlay plots for DS-significant hits
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(glue)
  library(stringr)
  library(ggplot2)
  library(stats)
})

# -----------------------------
# CONFIG
# -----------------------------
pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# TC final subset list (T2)
tc_hits_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal_FDRglobal_lt_0.05.csv"

# DS/TC T2 titre table (source of truth)
t2_titre_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T2_titre_linearRegression/CHECK_T2_titre_mapping_Chronological_model.csv"

# Manifest for the 88 CyTOF Rdata objects
manifest_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/MANIFEST_CyTOF_counts_88.csv"

# Output dir (Task A)
out_dir_A <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Overlap_TC_hits_tested_in_DS"
plots_dir_A <- file.path(out_dir_A, "plots")
dir.create(plots_dir_A, recursive = TRUE, showWarnings = FALSE)

# Define “DS overlap hit” threshold for plotting
p_thresh <- 0.05

# -----------------------------
# HELPERS
# -----------------------------
`%||%` <- function(a, b) if (!is.null(a)) a else b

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
    parentCounts = get_obj("parentCounts"),
    popCounts    = get_obj("popCounts"),
    nodes        = get_obj("nodes"),
    design       = get_obj("design")
  )
}

spearman_stats <- function(y, x) {
  # returns rho, p
  ct <- suppressWarnings(cor.test(y, x, method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = unname(ct$p.value))
}

pull_group_vectors <- function(lst, subset_name, group_df, group_label) {
  pct <- lst$pctParent
  des <- lst$design %>%
    mutate(sampleName = as.character(sampleName),
           timePoint  = as.character(timePoint))
  
  des_t1 <- des %>% filter(timePoint == "T1")
  
  samp <- intersect(des_t1$sampleName, group_df$sampleName)
  if (length(samp) < 3L) return(NULL)
  
  if (!(subset_name %in% rownames(pct))) return(NULL)
  if (!all(samp %in% colnames(pct))) return(NULL)
  
  y <- as.numeric(pct[subset_name, samp])
  x <- group_df$log2_titre[match(samp, group_df$sampleName)]
  
  if (any(is.na(y)) || any(is.na(x))) return(NULL)
  
  tibble(
    group = group_label,
    sampleName = samp,
    pctParent = y,
    log2_titre = x
  )
}

make_overlay_plot <- function(df_pts, subset_name, file_tag, stats_tc, stats_ds, out_path) {
  # annotation text
  ann_tc <- sprintf("TC: rho=%.3f, p=%.3g", stats_tc$rho, stats_tc$p)
  ann_ds <- sprintf("DS: rho=%.3f, p=%.3g", stats_ds$rho, stats_ds$p)
  
  p <- ggplot(df_pts, aes(x = log2_titre, y = pctParent, color = group)) +
    geom_point(size = 2.4, alpha = 0.85) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
    scale_color_manual(values = pal_grp) +
    labs(
      title = paste0("T1 pctParent vs T2 log2 titre"),
      subtitle = paste0(file_tag, " | ", subset_name),
      x = "T2 log2 antibody titre",
      y = "CyTOF subset frequency (pctParent)"
    ) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2,
             label = paste(ann_tc, ann_ds, sep = "\n"), size = 4.2, fontface = "bold") +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.title = element_blank()
    )
  
  ggsave(out_path, p, width = 7.2, height = 5.2, units = "in", dpi = 600)
}

safe_filename <- function(x) {
  # keep it filesystem-safe without regex-heavy transforms
  x <- gsub("/", "_", x, fixed = TRUE)
  x <- gsub(" ", "_", x, fixed = TRUE)
  x <- gsub(":", "-", x, fixed = TRUE)
  x <- gsub(",", "_", x, fixed = TRUE)
  x
}

# -----------------------------
# READ INPUTS
# -----------------------------
stopifnot(file.exists(tc_hits_path), file.exists(t2_titre_path), file.exists(manifest_path))

tc_hits <- readr::read_csv(tc_hits_path, show_col_types = FALSE) %>%
  mutate(
    file = as.character(file),
    subset = as.character(subset)
  )

t2_titre <- readr::read_csv(t2_titre_path, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    Group      = as.character(Group),
    log2_titre = as.numeric(log2_titre)
  )

tc_df <- t2_titre %>% filter(Group == "TC") %>%
  select(sampleName, Group, log2_titre) %>% distinct(sampleName, .keep_all = TRUE)

ds_df <- t2_titre %>% filter(Group == "DS") %>%
  select(sampleName, Group, log2_titre) %>% distinct(sampleName, .keep_all = TRUE)

manifest <- readr::read_csv(manifest_path, show_col_types = FALSE) %>%
  mutate(file_name = as.character(file_name), full_path = as.character(full_path)) %>%
  distinct(full_path, .keep_all = TRUE) %>%
  mutate(file_tag = tools::file_path_sans_ext(basename(full_path)))

# Map file_tag -> full_path
file_map <- manifest %>% select(file_tag, full_path)

# -----------------------------
# MAIN: test each TC hit in DS (re-pull from Rdata)
# -----------------------------
audit_missing_file <- list()
audit_missing_subset <- list()
audit_load_fail <- list()
results <- list()

unique_tests <- tc_hits %>%
  distinct(file, subset, .keep_all = TRUE)

for (i in seq_len(nrow(unique_tests))) {
  file_tag   <- unique_tests$file[i]
  subset_nm  <- unique_tests$subset[i]
  
  # find rdata path
  fp <- file_map$full_path[match(file_tag, file_map$file_tag)]
  if (is.na(fp) || !file.exists(fp)) {
    audit_missing_file[[length(audit_missing_file) + 1]] <- tibble(
      file = file_tag, subset = subset_nm, reason = "Missing Rdata for file_tag"
    )
    next
  }
  
  lst <- tryCatch(load_rdata_safe(fp), error = function(e) e)
  if (inherits(lst, "error")) {
    audit_load_fail[[length(audit_load_fail) + 1]] <- tibble(
      file = file_tag, subset = subset_nm, error = as.character(lst$message)
    )
    next
  }
  
  # subset present?
  if (!(subset_nm %in% rownames(lst$pctParent))) {
    audit_missing_subset[[length(audit_missing_subset) + 1]] <- tibble(
      file = file_tag, subset = subset_nm, reason = "subset not present in pctParent rownames"
    )
    next
  }
  
  # Pull points for each group
  pts_tc <- pull_group_vectors(lst, subset_nm, tc_df, "TC")
  pts_ds <- pull_group_vectors(lst, subset_nm, ds_df, "DS")
  
  # We always compute DS stats (the goal); TC stats are for overlay if both exist
  if (is.null(pts_ds)) next
  
  st_ds <- spearman_stats(pts_ds$pctParent, pts_ds$log2_titre)
  st_tc <- if (!is.null(pts_tc)) spearman_stats(pts_tc$pctParent, pts_tc$log2_titre) else list(rho = NA_real_, p = NA_real_)
  
  results[[length(results) + 1]] <- tibble(
    file = file_tag,
    subset = subset_nm,
    n_DS = nrow(pts_ds),
    rho_DS = st_ds$rho,
    p_DS = st_ds$p,
    n_TC = if (is.null(pts_tc)) 0L else nrow(pts_tc),
    rho_TC = st_tc$rho,
    p_TC = st_tc$p
  )
  
  # Plot only if DS shows evidence (p < threshold)
  if (is.finite(st_ds$p) && st_ds$p < p_thresh) {
    df_pts <- bind_rows(pts_ds, pts_tc %||% tibble())
    out_plot <- file.path(plots_dir_A, paste0(file_tag, "__", safe_filename(subset_nm), "__TCvsDS.png"))
    make_overlay_plot(df_pts, subset_nm, file_tag, st_tc, st_ds, out_plot)
  }
}

res_A <- bind_rows(results) %>%
  mutate(FDR_DS = p.adjust(p_DS, method = "BH")) %>%
  arrange(FDR_DS, p_DS)

out_table_A <- file.path(out_dir_A, "TC_T2_hits_retested_in_DS_Spearman_results.csv")
readr::write_csv(res_A, out_table_A)

# audits
readr::write_csv(bind_rows(audit_missing_file) %||% tibble(note="none"),
                 file.path(out_dir_A, "AUDIT_missing_Rdata_for_fileTag.csv"))
readr::write_csv(bind_rows(audit_missing_subset) %||% tibble(note="none"),
                 file.path(out_dir_A, "AUDIT_missing_subset_in_Rdata.csv"))
readr::write_csv(bind_rows(audit_load_fail) %||% tibble(note="none"),
                 file.path(out_dir_A, "AUDIT_Rdata_load_failures.csv"))

message("TASK A wrote: ", out_table_A)
message("TASK A plots in: ", plots_dir_A)

