# ===== STEP 1: DS-filtered pipeline — build TC/DS matrices + Control-only age screen =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr); library(stringr)
  library(readxl)
  library(lme4); library(lmerTest)
})

# --------- PATHS / CONFIG ----------
base_dir   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
xlsx_dir   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/CyTOF/DS vs TC/modifierAnalysis"
counts_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"

dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(base_dir, "STEP1_log.txt")
#alpha_master <- 0.001
alpha_master <- 0.002

# --------- UTILITIES ----------
log_msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S | "), ..., "\n", file = log_path, append = TRUE)

# Read one Excel (hits) -> tibble
read_hits <- function(fp) {
  stem <- basename(fp) |> str_remove("_modifierAnalysis\\.xlsx$")
  df <- readxl::read_excel(fp, sheet = "DS vs TC hits")
  req <- c("subset","terminal_node","modifier_1","modifier_2","foldChange","p.value","fdr","path")
  if (!all(req %in% names(df))) stop("Missing required columns in: ", fp, " ; has: ", paste(names(df), collapse=" | "))
  df %>%
    mutate(source_file = stem) %>%
    select(source_file, all_of(req)) %>%
    mutate(across(c(subset, terminal_node, modifier_1, modifier_2, path), ~str_squish(as.character(.)))) %>%
    filter(is.finite(as.numeric(fdr)) | !is.na(fdr)) %>%
    mutate(fdr = as.numeric(fdr), `p.value` = as.numeric(`p.value`)) %>%
    filter(fdr < alpha_master)
}

# Loader for one Rdata file (local env)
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
    design       = get_obj("design")
  )
}

# --------- 1) COLLECT ALL DS-vs-TC HITS (fdr < 0.001) ----------
log_msg("STEP1 start")

xlsx_files <- list.files(xlsx_dir, pattern = "_modifierAnalysis\\.xlsx$", full.names = TRUE)

# filter out Excel lock/temp files like "~$Bcells_modifierAnalysis.xlsx"
xlsx_files <- xlsx_files[!grepl("^~\\$", basename(xlsx_files))]

if (length(xlsx_files) == 0) stop("No *_modifierAnalysis.xlsx files found in: ", xlsx_dir)

hits_list <- lapply(xlsx_files, function(fp) {
  log_msg("Reading hits: ", basename(fp))
  tryCatch(
    read_hits(fp),
    error = function(e) {
      log_msg("SKIP (unreadable): ", basename(fp), " :: ", conditionMessage(e))
      NULL
    }
  )
})

# drop NULLs (skipped files)
hits_list <- Filter(Negate(is.null), hits_list)
if (length(hits_list) == 0) stop("No readable Excel files after filtering; check directory or close any open workbooks.")

hits <- dplyr::bind_rows(hits_list)
if (nrow(hits) == 0) stop("No rows pass fdr < ", alpha_master, " across all Excel files.")


# --------- 2) LOAD RDATA ONCE PER source_file; COLLECT SAMPLES ----------
src_files <- unique(hits$source_file)
src_cache <- setNames(vector("list", length(src_files)), src_files)

for (sf in src_files) {
  rpath <- file.path(counts_dir, paste0(sf, ".Rdata"))
  if (!file.exists(rpath)) stop("Missing Rdata: ", rpath)
  log_msg("Loading Rdata: ", basename(rpath))
  lst <- load_rdata_safe(rpath)
  
  des <- lst$design %>%
    mutate(sampleName  = as.character(sampleName),
           patientType = as.character(patientType),
           timePoint   = as.character(timePoint),
           sex         = as.factor(sex),
           batch       = as.factor(batch),
           ageAtDraw   = suppressWarnings(as.numeric(ageAtDraw)))
  
  ctrl_ids <- des %>% filter(patientType == "Control",       timePoint == "T1") %>% pull(sampleName)
  ds_ids   <- des %>% filter(patientType == "Down Syndrome", timePoint == "T1") %>% pull(sampleName)
  
  src_cache[[sf]] <- list(
    pctParent    = lst$pctParent,
    parentCounts = lst$parentCounts,
    popCounts    = lst$popCounts,
    design       = des,
    ctrl_ids     = ctrl_ids,
    ds_ids       = ds_ids
  )
}

# --------- 3) BUILD TC and DS MATRICES (rows = subsets, cols = samples) ----------
all_ctrl_cols <- unique(unlist(lapply(src_cache, `[[`, "ctrl_ids")))
all_ds_cols   <- unique(unlist(lapply(src_cache, `[[`, "ds_ids")))
all_subsets   <- hits$subset

TC_matrix <- matrix(NA_real_, nrow = length(all_subsets), ncol = length(all_ctrl_cols),
                    dimnames = list(all_subsets, all_ctrl_cols))
DS_matrix <- matrix(NA_real_, nrow = length(all_subsets), ncol = length(all_ds_cols),
                    dimnames = list(all_subsets, all_ds_cols))

# helper to pull a row from the correct file into the appropriate block of columns
pull_vec <- function(sf, subset, cols, which_group = c("ctrl","ds")) {
  which_group <- match.arg(which_group)
  ids <- if (which_group == "ctrl") src_cache[[sf]]$ctrl_ids else src_cache[[sf]]$ds_ids
  if (length(ids) == 0) return(NULL)
  mat <- src_cache[[sf]]$pctParent
  v <- as.numeric(mat[subset, ids, drop = TRUE]); names(v) <- ids
  out <- rep(NA_real_, length(cols)); names(out) <- cols
  out[names(v)] <- v
  out
}

log_msg("Filling matrices...")
pb <- txtProgressBar(min = 0, max = nrow(hits), style = 3)
for (i in seq_len(nrow(hits))) {
  sf  <- hits$source_file[i]
  sub <- hits$subset[i]
  # DIAG START
  mat <- src_cache[[sf]]$pctParent
  rn  <- trimws(rownames(mat))
  cn  <- trimws(colnames(mat))
  sub_n <- trimws(sub)
  
  # 1) row must exist
  if (!(sub_n %in% rn)) {
    stop(sprintf("MISSING ROW in pctParent for source_file='%s': subset='%s'", sf, sub))
  }
  
  # 2) all ctrl ids used for this file must be columns
  ids_ctrl <- trimws(src_cache[[sf]]$ctrl_ids)
  miss_ctrl <- setdiff(ids_ctrl, cn)
  if (length(miss_ctrl) > 0) {
    stop(sprintf("UNDEFINED COLUMNS (ctrl) for source_file='%s'. Examples: %s",
                 sf, paste(head(miss_ctrl, 5), collapse = ", ")))
  }
  
  # 3) all DS ids used for this file must be columns
  ids_ds <- trimws(src_cache[[sf]]$ds_ids)
  miss_ds <- setdiff(ids_ds, cn)
  if (length(miss_ds) > 0) {
    stop(sprintf("UNDEFINED COLUMNS (ds) for source_file='%s'. Examples: %s",
                 sf, paste(head(miss_ds, 5), collapse = ", ")))
  }
  # DIAG END
  
  # controls
  if (length(src_cache[[sf]]$ctrl_ids)) {
    v <- pull_vec(sf, sub, all_ctrl_cols, "ctrl")
    TC_matrix[sub, ] <- v
  }
  # DS
  if (length(src_cache[[sf]]$ds_ids)) {
    v <- pull_vec(sf, sub, all_ds_cols, "ds")
    DS_matrix[sub, ] <- v
  }
  setTxtProgressBar(pb, i)
}
close(pb)

# --------- 4) CONTROL-ONLY AGE SCREEN (global BH FDR) ----------
log_msg("Age screening in Controls (weighted lmer)...")
age_results <- vector("list", length = nrow(hits))

for (i in seq_len(nrow(hits))) {
  sf  <- hits$source_file[i]
  sub <- hits$subset[i]
  
  des <- src_cache[[sf]]$design %>%
    filter(patientType == "Control", timePoint == "T1") %>%
    mutate(sampleName = as.character(sampleName))
  
  ids <- des$sampleName
  if (length(ids) == 0) {
    age_results[[i]] <- tibble()
    next
  }
  
  # assemble y and weights from their *own* file
  y  <- as.numeric(src_cache[[sf]]$pctParent[sub, ids, drop = TRUE])
  wt <- as.numeric(src_cache[[sf]]$parentCounts[sub, ids, drop = TRUE])
  pop <- as.numeric(src_cache[[sf]]$popCounts[sub, ids, drop = TRUE])
  
  # 100% non-NA requirement & positive weights
  if (any(is.na(y)) || any(is.na(wt)) || any(!is.finite(wt)) || any(wt <= 0)) {
    log_msg("SKIP (NA/weights): ", sf, " :: ", sub)
    age_results[[i]] <- tibble(
      source_file = sf, subset = sub,
      n_controls = length(ids),
      median_popCount_control = median(pop, na.rm = TRUE),
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_,
      p_age = NA_real_
    )
    next
  }
  
  df <- des %>%
    transmute(sampleName, ageAtDraw, sex, batch) %>%
    mutate(y = y, wt = wt)
  
  fit <- tryCatch(
    lmer(y ~ ageAtDraw + sex + (1 | batch), data = df, weights = wt,
         REML = TRUE, control = lmerControl(check.conv.singular = "ignore")),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    log_msg("SKIP (fit error): ", sf, " :: ", sub, " :: ", fit$message)
    age_results[[i]] <- tibble(
      source_file = sf, subset = sub,
      n_controls = length(ids),
      median_popCount_control = median(pop, na.rm = TRUE),
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_,
      p_age = NA_real_
    )
    next
  }
  
  co <- coef(summary(fit))
  if (!"ageAtDraw" %in% rownames(co)) {
    log_msg("SKIP (no age term): ", sf, " :: ", sub)
    age_results[[i]] <- tibble(
      source_file = sf, subset = sub,
      n_controls = length(ids),
      median_popCount_control = median(pop, na.rm = TRUE),
      slope_age = NA_real_, se_age = NA_real_, t_age = NA_real_,
      p_age = NA_real_
    )
    next
  }
  
  age_results[[i]] <- tibble(
    source_file = sf, subset = sub,
    n_controls = length(ids),
    median_popCount_control = median(pop, na.rm = TRUE),
    slope_age = unname(co["ageAtDraw", "Estimate"]),
    se_age    = unname(co["ageAtDraw", "Std. Error"]),
    t_age     = unname(co["ageAtDraw", "t value"]),
    p_age     = suppressWarnings(unname(co["ageAtDraw", "Pr(>|t|)"]))
  )
}
age_df <- bind_rows(age_results)

# Global BH FDR on p_age (across all tested subsets)
age_df <- age_df %>%
  mutate(FDR_global = p.adjust(p_age, method = "BH"),
         pass = FDR_global < alpha_master)

# --------- 5) WRITE OUTPUTS ----------
log_msg("Writing matrices and age-screen tables...")

# matrices
write_csv(tibble(subset = rownames(TC_matrix)) %>% bind_cols(as_tibble(TC_matrix)),
          file.path(base_dir, "TC_matrix.csv"))
write_csv(tibble(subset = rownames(DS_matrix)) %>% bind_cols(as_tibble(DS_matrix)),
          file.path(base_dir, "DS_matrix.csv"))

# age-screen + original modifier hits (merge by source_file, subset)
age_annot <- hits %>%
  select(source_file, subset, terminal_node, modifier_1, modifier_2,
         foldChange, `p.value`, fdr, path) %>%
  right_join(age_df, by = c("source_file","subset"))

write_csv(age_annot, file.path(base_dir, "age_screen_DSfiltered_globalFDR.csv"))

# cache for next steps
saveRDS(list(
  TC_matrix  = TC_matrix,
  DS_matrix  = DS_matrix,
  age_table  = age_annot,
  src_cache  = src_cache,
  hits_table = hits
), file = file.path(base_dir, "STEP1_DSfiltered_cache.rds"))

log_msg("STEP1 complete. Wrote:\n- TC_matrix.csv\n- DS_matrix.csv\n- age_screen_DSfiltered_globalFDR.csv\n- STEP1_DSfiltered_cache.rds\n- STEP1_log.txt")
message("STEP 1 complete. Outputs in: ", base_dir)

#=================PRUNE: unique terminal_node per lineage (lowest FDR_file, tie-break by |slope_age|)===============03 NOV 2025
#=============================================================================================================================

suppressPackageStartupMessages({ library(readr); library(dplyr) })

in_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/age_screen_DSfiltered_globalFDR.csv"
out_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/age_screen_DSfiltered_globalFDR_PRUNED_uniqueLineageTerminal.csv"

df <- readr::read_csv(in_path, show_col_types = FALSE)

# keep only rows with required fields present
df2 <- df %>%
  filter(!is.na(lineage), !is.na(terminal_node), !is.na(FDR_global))

n_before <- nrow(df2)

# within each (lineage, terminal_node), keep the single best row:
# 1) lowest FDR_file
# 2) tie-break by larger abs(slope_age)
df_unique <- df2 %>%
  arrange(lineage, terminal_node, FDR_global, desc(abs(slope_age))) %>%
  group_by(lineage, terminal_node) %>%
  slice(1) %>%
  ungroup()

n_after <- nrow(df_unique)
message("Unique (lineage, terminal_node): kept ", n_after, " of ", n_before, " rows.")

readr::write_csv(df_unique, out_path)
message("Wrote: ", out_path)

#=============================================================================================================================
#=============================================================================================================================
