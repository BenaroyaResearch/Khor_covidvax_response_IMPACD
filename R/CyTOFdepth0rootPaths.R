
## ---- setup ----
suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
})

# >>> EDIT THESE <<<
input_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"   # directory containing the .Rdata files
output_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/Troubleshooting/CyTOF/depth0_rootpaths.csv"

# Derive `source_file` strictly from the filename
derive_source_file <- function(path) {
  sub("\\.(Rdata|RData|rda|RDA)$", "", basename(path))
}

# Column aliases -> canonical names
required_cols <- c("depth","rootPath","subset")
col_aliases <- list(
  depth     = c("depth","Depth","DEPTH"),
  rootPath  = c("rootPath","root_path","root.path","RootPath"),
  subset    = c("subset","Subset","SUBSET")
)

pick_col <- function(df, choices) {
  hit <- intersect(choices, colnames(df))
  if (length(hit)) df[[hit[1]]] else NULL
}

normalize_nodes <- function(df) {
  out <- tibble(
    depth    = pick_col(df, col_aliases$depth),
    rootPath = pick_col(df, col_aliases$rootPath),
    subset   = pick_col(df, col_aliases$subset)
  )
  # Fill any missing required columns with NA to preserve shape
  for (m in setdiff(required_cols, names(out))) out[[m]] <- NA
  suppressWarnings(out$depth <- as.numeric(out$depth))
  out$rootPath <- as.character(out$rootPath)
  out$subset   <- as.character(out$subset)
  out
}

# Process a single .Rdata file
process_file <- function(path) {
  stem <- derive_source_file(path)
  e <- new.env(parent = emptyenv())
  
  # load quietly; skip file on failure
  ok <- tryCatch({ load(path, envir = e); TRUE }, error = function(err) {
    message(sprintf("[SKIP] %s :: load failed: %s", basename(path), conditionMessage(err)))
    FALSE
  })
  if (!ok) return(tibble())
  
  # Most files: matrices$nodes exists (per probe)
  nodes <- tryCatch({
    if (exists("matrices", envir = e, inherits = FALSE)) {
      m <- get("matrices", envir = e, inherits = FALSE)
      if (is.list(m) && "nodes" %in% names(m) && is.data.frame(m$nodes)) m$nodes else NULL
    } else NULL
  }, error = function(e) NULL)
  
  # If not found, bail out quietly for this file
  if (is.null(nodes)) {
    message(sprintf("[SKIP] %s :: matrices$nodes not found", basename(path)))
    return(tibble())
  }
  
  nodes <- normalize_nodes(nodes)
  
  # Keep ALL rows at depth == 0
  out <- nodes %>%
    dplyr::filter(!is.na(depth) & depth == 0) %>%
    transmute(
      source_file = stem,
      depth = 0,
      rootPath,
      subset
    )
  
  if (nrow(out) == 0) {
    message(sprintf("[NOTE] %s :: no rows with depth == 0", basename(path)))
  }
  
  out
}

## ---- run sweep ----
rdata_files <- list.files(input_dir, pattern = "\\.(Rdata|RData|rda|RDA)$",
                          full.names = TRUE, ignore.case = TRUE)

if (length(rdata_files) == 0) {
  stop(sprintf("No Rdata files found in: %s", input_dir))
}

results <- map_dfr(rdata_files, process_file)

# Write CSV (requested columns & only depth==0 rows)
write_csv(results, output_csv)

# Minimal on-screen audit
message(sprintf("Collected %d depth==0 rows from %d files.\nCSV: %s",
                nrow(results), length(unique(results$source_file)), output_csv))
