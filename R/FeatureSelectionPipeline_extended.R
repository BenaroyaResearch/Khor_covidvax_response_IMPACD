# suppressPackageStartupMessages({
#   library(readr)
#   library(dplyr)
#   library(stringr)
#   library(purrr)
#   library(tibble)
#   library(glue)
#   library(tools)
# })
# 
# # --- paths (from your run) ---
# per_file_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/per_file"
# counts_dir   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"
# 
# # --- discover per-file CSVs ---
# csv_paths <- list.files(per_file_dir, pattern = "\\.csv$", full.names = TRUE)
# # keep only *_age_screen_significant.csv
# csv_paths <- csv_paths[ endsWith(basename(csv_paths), "_age_screen_significant.csv") ]
# 
# cat("Found per-file CSVs: ", length(csv_paths), "\n", sep="")
# 
# # required columns (no global FDR)
# required_cols <- c(
#   "file","subset","n_controls","median_popCount_control","slope_age",
#   "se_age","t_age","p_age","model_failed","depth","terminal_node",
#   "modifier_1","modifier_2","path","root","FDR_file"
# )
# # --- read CSVs (allow empty) ---
# read_one_csv <- function(p) readr::read_csv(p, show_col_types = FALSE)
# 
# csv_list <- lapply(csv_paths, read_one_csv)
# 
# # verify required columns exist everywhere (even if zero rows)
# missing_map <- lapply(csv_list, function(.x) setdiff(required_cols, names(.x)))
# missing_any <- vapply(missing_map, function(m) length(m) > 0, logical(1))
# if (any(missing_any)) {
#   cat("\nSome CSVs are missing required columns:\n")
#   bad <- tibble(
#     csv = basename(csv_paths[missing_any]),
#     missing = vapply(missing_map[missing_any], function(m) paste(m, collapse=", "), character(1))
#   )
#   print(bad, n = nrow(bad))
#   stop("At least one CSV is missing required columns; aborting audit.")
# } else {
#   cat("\nAll CSVs contain the required columns (some may be empty).\n")
# }
# 
# # bind a light view for NA-rate check (carry source via index)
# meta_cols <- c("file","subset","depth","terminal_node","modifier_1","modifier_2","path","root")
# meta_df <- dplyr::bind_rows(csv_list, .id = "idx")
# if (nrow(meta_df) == 0L) {
#   cat("\nAll per-file CSVs are empty (no per-file significant rows). Skipping NA-rate summary.\n")
# } else {
#   meta_df <- meta_df[, intersect(names(meta_df), c(meta_cols, "idx")), drop = FALSE] %>%
#     mutate(..source_csv = csv_paths[as.integer(idx)], .before = 1) %>%
#     select(-idx)
#   
#   cat("\nMeta NA rates (across all non-empty per-file CSV rows):\n")
#   na_rates <- meta_df %>%
#     summarize(across(all_of(intersect(meta_cols, names(meta_df))), ~ mean(is.na(.)), .names = "na_{col}"))
#   print(na_rates)
# }
# 
# # CSV -> file_tag mapping (from filenames, not content; works for empty files)
# csv_map <- tibble(
#   source_csv = csv_paths,
#   file_tag   = tools::file_path_sans_ext(basename(csv_paths)) |>
#     stringr::str_remove(stringr::fixed("_age_screen_significant"))
# )
# 
# # discover Rdata files and map tag -> path
# rdata_paths <- list.files(counts_dir, pattern = "\\.Rdata$", full.names = TRUE)
# r_map <- tibble(
#   rdata_path = rdata_paths,
#   r_tag = tools::file_path_sans_ext(basename(rdata_paths))
# )
# 
# # join to see matches
# join_check <- csv_map %>%
#   left_join(r_map, by = c("file_tag" = "r_tag"))
# 
# cat("\nCSV-to-Rdata linkage summary:\n")
# print(join_check)
# 
# n_missing_rdata <- sum(is.na(join_check$rdata_path))
# if (n_missing_rdata > 0) {
#   cat("\nWARNING: ", n_missing_rdata, " CSV(s) do not have a matching Rdata.\n", sep = "")
#   print(join_check %>% filter(is.na(rdata_path)))
# } else {
#   cat("\nAll per-file CSVs have a matching Rdata file by tag.\n")
# }
# 
# # numeric type flags (handle empty frames gracefully)
# num_cols <- c("n_controls","median_popCount_control","slope_age","se_age","t_age","p_age","FDR_file")
# type_check <- dplyr::bind_rows(lapply(seq_along(csv_list), function(i) {
#   d <- csv_list[[i]]
#   tibble(
#     src = csv_paths[i],
#     across(.cols = intersect(num_cols, names(d)),
#            .fns = ~ is.numeric(.x),
#            .names = "isnum_{col}")
#   )
# }))
# 
# cat("\nNumeric type flags (TRUE means column is numeric in that CSV; missing cols omitted):\n")
# print(type_check, n = nrow(type_check))
# 
# 


suppressPackageStartupMessages({
  library(readr); library(dplyr); library(purrr); library(stringr); library(tibble)
})

# --- paths (confirm these are correct) ---
per_file_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/per_file"
counts_dir   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"
out_base     <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"

# --- discover per-file CSVs ---
csv_paths <- list.files(per_file_dir, pattern = "_age_screen_significant\\.csv$", full.names = TRUE)
stopifnot(length(csv_paths) > 0)

# --- intended columns for the master (no global FDR) ---
cols_keep <- c(
  "file","subset","n_controls","median_popCount_control","slope_age","se_age","t_age",
  "p_age","model_failed","depth","terminal_node","modifier_1","modifier_2","path","root","FDR_file"
)

# --- target types ---
char_cols <- c("file","subset","terminal_node","modifier_1","modifier_2","path","root")
int_cols  <- c("n_controls","depth")
num_cols  <- c("median_popCount_control","slope_age","se_age","t_age","p_age","FDR_file")
log_cols  <- c("model_failed")

# --- helper: strict read (all as text) then coerce to schema ---
read_and_coerce <- function(p) {
  x <- readr::read_csv(p, col_types = cols(.default = col_character()), show_col_types = FALSE)
  
  # ensure required columns present (you said none are missing)
  missing <- setdiff(cols_keep, names(x))
  if (length(missing)) {
    stop(sprintf("CSV %s is missing columns: %s", basename(p), paste(missing, collapse=", ")))
  }
  
  x <- x[, cols_keep, drop = FALSE]
  
  # coerce types
  x <- x %>%
    mutate(
      across(all_of(char_cols), as.character),
      across(all_of(int_cols), ~ suppressWarnings(as.integer(.))),
      across(all_of(num_cols), ~ suppressWarnings(as.numeric(.))),
      across(all_of(log_cols),  ~ case_when(
        . %in% c("TRUE","T","true","1","Yes","YES","yes")   ~ TRUE,
        . %in% c("FALSE","F","false","0","No","NO","no")    ~ FALSE,
        TRUE ~ NA
      ))
    )
  
  # add source fields
  x$..source_csv <- p
  # derive file_tag from filename (no regex patterns; remove a fixed suffix)
  base <- tools::file_path_sans_ext(basename(p))
  x$..file_tag <- stringr::str_remove(base, stringr::fixed("_age_screen_significant"))
  x
}

# --- read all per-file CSVs uniformly ---
csv_list <- lapply(csv_paths, read_and_coerce)

# --- combine (types now aligned) ---
master <- dplyr::bind_rows(csv_list)

# --- build node metadata from matching *.Rdata, per file_tag ---
# Load nodes from each Rdata; standardize to columns we need.
read_nodes_from_rdata <- function(rdata_path, file_tag) {
  e <- new.env(parent = emptyenv())
  load(rdata_path, envir = e)
  
  # expect e$nodes; if nested under e$matrices$nodes, try that too
  nodes_df <- NULL
  if (exists("nodes", envir = e, inherits = FALSE)) {
    nodes_df <- get("nodes", envir = e, inherits = FALSE)
  } else if (exists("matrices", envir = e, inherits = FALSE)) {
    m <- get("matrices", envir = e, inherits = FALSE)
    if (!is.null(m$nodes)) nodes_df <- m$nodes
  }
  if (is.null(nodes_df) || !is.data.frame(nodes_df)) {
    warning(sprintf("No usable 'nodes' in %s; skipping meta fill for %s", basename(rdata_path), file_tag))
    return(tibble())
  }
  
  # standardize columns safely
  # Prefer these names if present; otherwise derive gently
  has <- function(nm) nm %in% names(nodes_df)
  
  # subset id/name
  subset_col <- if (has("subset")) "subset" else if (has("path")) "path" else NULL
  if (is.null(subset_col)) {
    warning(sprintf("No 'subset' or 'path' column in nodes for %s", basename(rdata_path)))
    return(tibble())
  }
  
  # terminal_node
  terminal_node <- if (has("terminal_node")) nodes_df$terminal_node else {
    # derive as last segment of path (if we only have 'path'); else NA
    if (has("path")) {
      vapply(strsplit(as.character(nodes_df$path), "/+"), function(parts) {
        parts <- parts[nzchar(parts)]
        if (length(parts)) tail(parts, 1) else NA_character_
      }, character(1))
    } else {
      NA_character_
    }
  }
  
  # depth
  depth <- if (has("depth")) as.integer(nodes_df$depth) else {
    if (has("path")) {
      vapply(strsplit(as.character(nodes_df$path), "/+"), function(parts) {
        sum(nzchar(parts))
      }, integer(1))
    } else {
      NA_integer_
    }
  }
  
  # modifiers (if absent, fill NA)
  modifier_1 <- if (has("modifier_1")) as.character(nodes_df$modifier_1) else NA_character_
  modifier_2 <- if (has("modifier_2")) as.character(nodes_df$modifier_2) else NA_character_
  
  # path (character)
  path_val <- if (has("path")) as.character(nodes_df$path) else NA_character_
  
  # root from rootPath’s last segment
  root <- if (has("rootPath")) {
    rp <- as.character(nodes_df$rootPath)
    vapply(strsplit(rp, "/+"), function(parts) {
      parts <- parts[nzchar(parts)]
      if (length(parts)) tail(parts, 1) else NA_character_
    }, character(1))
  } else {
    NA_character_
  }
  
  tibble(
    file         = file_tag,
    subset       = as.character(nodes_df[[subset_col]]),
    depth        = as.integer(depth),
    terminal_node= as.character(terminal_node),
    modifier_1   = modifier_1,
    modifier_2   = modifier_2,
    path         = path_val,
    root         = root
  )
}

# map file_tag -> Rdata path
rdata_paths <- list.files(counts_dir, pattern = "\\.Rdata$", full.names = TRUE)
r_map <- tibble(
  r_tag      = tools::file_path_sans_ext(basename(rdata_paths)),
  rdata_path = rdata_paths
)

file_tags <- unique(master$..file_tag)
missing_map <- setdiff(file_tags, r_map$r_tag)
if (length(missing_map)) {
  warning(sprintf("No matching Rdata found for file_tag(s): %s", paste(missing_map, collapse=", ")))
}

nodes_meta_list <- lapply(intersect(file_tags, r_map$r_tag), function(tag) {
  p <- r_map$rdata_path[ match(tag, r_map$r_tag) ]
  read_nodes_from_rdata(p, tag)
})
nodes_meta <- dplyr::bind_rows(nodes_meta_list)

# --- join master to nodes_meta by (file, subset) ---
# Your per-file CSV 'file' column equals file_tag; ensure character
master <- master %>% mutate(file = as.character(file))
nodes_meta <- nodes_meta %>% mutate(file = as.character(file), subset = as.character(subset))

master_filled <- master %>%
  left_join(nodes_meta,
            by = c("file","subset"),
            suffix = c("", ".from_nodes")) %>%
  mutate(
    depth        = dplyr::coalesce(depth, depth.from_nodes),
    terminal_node= dplyr::coalesce(terminal_node, terminal_node.from_nodes),
    modifier_1   = dplyr::coalesce(modifier_1, modifier_1.from_nodes),
    modifier_2   = dplyr::coalesce(modifier_2, modifier_2.from_nodes),
    path         = dplyr::coalesce(path, path.from_nodes),
    root         = dplyr::coalesce(root, root.from_nodes)
  ) %>%
  select(all_of(cols_keep), ..source_csv, ..file_tag)

# --- sanity checks (no write yet) ---
cat("\nRows in master_filled: ", nrow(master_filled), "\n", sep = "")
cat("Distinct files: ", dplyr::n_distinct(master_filled$file), "\n", sep = "")
cat("Distinct subsets: ", dplyr::n_distinct(master_filled$subset), "\n", sep = "")

meta_cols <- c("depth","terminal_node","modifier_1","modifier_2","path","root")
na_rates <- master_filled %>%
  summarize(across(all_of(meta_cols), ~ mean(is.na(.)), .names = "na_{col}"))
cat("\nNA rates AFTER fill (expect these to drop vs per-file CSVs):\n")
print(na_rates)

cat("\nPreview (first 10 rows):\n")
print(master_filled %>%
        select(all_of(c("file","subset", "depth","terminal_node","modifier_1","modifier_2","path","root",
                        "n_controls","median_popCount_control","slope_age","p_age","FDR_file"))) %>%
        head(10))

# expose the final object for inspection
master_ready <- master_filled


suppressPackageStartupMessages({ library(dplyr); library(readr) })

stopifnot(exists("master_ready"), is.data.frame(master_ready))

# Keep only the requested columns, in the requested order
cols_out <- c(
  "file","subset","n_controls","median_popCount_control","slope_age","se_age","t_age",
  "p_age","model_failed","depth","terminal_node","modifier_1","modifier_2","path","root","FDR_file"
)

master_out <- master_ready %>% dplyr::select(all_of(cols_out))

out_base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
out_path <- file.path(out_base, "MASTER_age_screen_significant_global.csv")

readr::write_csv(master_out, out_path)
cat("Wrote: ", out_path, " (rows: ", nrow(master_out), ")\n", sep = "")
