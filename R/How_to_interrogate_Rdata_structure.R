
# ============================================================
# NETWORK ANALYSIS (T3 spike; antigen_specific) -- INSPECTION ONLY
# Goal of this chunk:
#   - define paths
#   - create output directories
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
})

#rdata_fp <-'/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata'
rdata_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"

out_root <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis"
out_tbl  <- file.path(out_root, "tables")
out_plt  <- file.path(out_root, "plots")
out_log  <- file.path(out_root, "logs")

dir.create(out_tbl, showWarnings = FALSE, recursive = TRUE)
dir.create(out_plt, showWarnings = FALSE, recursive = TRUE)
dir.create(out_log, showWarnings = FALSE, recursive = TRUE)

cat("rdata_fp:", rdata_fp, "\n")
cat("out_root:", out_root, "\n")




# ============================================================
# Load Rdata into a clean env and enumerate objects
# ============================================================

e <- new.env(parent = emptyenv())
loaded_names <- load(rdata_fp, envir = e)

cat("Objects loaded from Rdata:\n")
print(loaded_names)

# Expecting an object named 'matrices' based on your description
has_matrices <- exists("matrices", envir = e, inherits = FALSE)
cat("\nHas object 'matrices':", has_matrices, "\n")

if (!has_matrices) {
  stop("Expected 'matrices' in the Rdata, but it was not found. Paste loaded_names above.")
}

matrices <- get("matrices", envir = e)

cat("\nClass(matrices):\n")
print(class(matrices))

cat("\nNames(matrices):\n")
print(names(matrices))


# ============================================================
# Inspect matrices$design and matrices$nodes (structure + key columns)
# ============================================================

stopifnot(is.list(matrices))

# ---- design ----
if (!("design" %in% names(matrices))) stop("matrices$design not found.")
design <- matrices$design

cat("\n--- DESIGN ---\n")
cat("class:", paste(class(design), collapse = "/"), "\n")
if (!is.null(dim(design))) cat("dim:", paste(dim(design), collapse = " x "), "\n")

cat("\nDesign column names:\n")
print(names(design))

cat("\nHead(design):\n")
print(utils::head(design, 8))

# Check key fields you referenced
cat("\nCheck key design fields exist:\n")
#key_fields <- c("patientType", "ageAtDraw", "timePoint", "condition_long", "sampleName")
key_fields <- c("patientType", "ageAtDraw", "timePoint", "sampleName")
print(setNames(key_fields %in% names(design), key_fields))

if ("patientType" %in% names(design)) {
  cat("\nunique(design$patientType):\n")
  print(unique(design$patientType))
}
if ("timePoint" %in% names(design)) {
  cat("\nunique(design$timePoint):\n")
  print(unique(design$timePoint))
}
if ("condition_long" %in% names(design)) {
  cat("\nunique(design$condition_long):\n")
  print(unique(design$condition_long))
}

# ---- nodes ----
if (!("nodes" %in% names(matrices))) stop("matrices$nodes not found.")
nodes <- matrices$nodes

cat("\n--- NODES ---\n")
cat("class:", paste(class(nodes), collapse = "/"), "\n")
if (!is.null(dim(nodes))) cat("dim:", paste(dim(nodes), collapse = " x "), "\n")

cat("\nNodes column names:\n")
print(names(nodes))

cat("\nHead(nodes):\n")
print(utils::head(nodes, 10))

if ("compartment" %in% names(nodes)) {
  cat("\nunique(nodes$compartment):\n")
  print(unique(nodes$compartment))
} else {
  cat("\nNOTE: nodes$compartment column not found. We'll need the correct field name.\n")
}


# ============================================================
# Inspect matrices$pctParent (matrix dims, rownames, colnames)
# and check alignment to design sample identifiers.
# ============================================================

if (!("pctParent" %in% names(matrices))) stop("matrices$pctParent not found.")
pct <- matrices$pctParent

cat("\n--- pctParent ---\n")
cat("class:", paste(class(pct), collapse = "/"), "\n")
if (!is.null(dim(pct))) cat("dim:", paste(dim(pct), collapse = " x "), "\n")

# Rownames (features/subsets)
rn <- rownames(pct)
cn <- colnames(pct)

cat("\nrowname examples (first 20):\n")
print(rn[seq_len(min(20, length(rn)))])

cat("\ncolname examples (first 20):\n")
print(cn[seq_len(min(20, length(cn)))])

# Quick numeric sanity check
cat("\nValue range check (finite only):\n")
rng <- range(as.numeric(pct[is.finite(pct)]), na.rm = TRUE)
print(rng)
cat("NOTE: expected 0..100-ish.\n")

# Alignment checks: what does design use as sample identifier?
# We'll test common candidates: sampleName, sample_id-like fields, rownames(design)
cand_ids <- list(
  sampleName = if ("sampleName" %in% names(design)) as.character(design$sampleName) else NULL,
  rownames_design = rownames(design)
)

cat("\n--- ALIGNMENT CHECKS (pctParent colnames vs design ids) ---\n")
for (nm in names(cand_ids)) {
  ids <- cand_ids[[nm]]
  if (is.null(ids) || length(ids) == 0) {
    cat(nm, ": (missing)\n")
    next
  }
  ids <- unique(ids)
  overlap <- intersect(cn, ids)
  cat(nm, ": n_ids=", length(ids),
      " | overlap=", length(overlap),
      " | pctParent_cols=", length(cn), "\n", sep = "")
}

# Write an inspection snapshot to logs for reproducibility
# sink(file.path(out_log, "inspect_CD4ROplus_Rdata.txt"))
# cat("Objects loaded:\n"); print(loaded_names)
# cat("\nNames(matrices):\n"); print(names(matrices))
# cat("\nDesign names:\n"); print(names(design))
# cat("\nNodes names:\n"); print(names(nodes))
# cat("\npctParent dim:\n"); print(dim(pct))
# cat("\nExample rownames:\n"); print(rn[seq_len(min(50, length(rn)))])
# cat("\nExample colnames:\n"); print(cn[seq_len(min(50, length(cn)))])
# cat("\nRange pctParent:\n"); print(rng)
# sink()
# 
# cat("\nWrote log snapshot to:\n", file.path(out_log, "inspect_CD4ROplus_Rdata.txt"), "\n", sep = "")

#unique(matrices$design$conditionLong)


# Write an inspection snapshot to logs for reproducibility
sink(file.path(out_log, "inspect_nonPB_Bcell_Rdata.txt"))
cat("Objects loaded:\n"); print(loaded_names)
cat("\nNames(matrices):\n"); print(names(matrices))
cat("\nDesign names:\n"); print(names(design))
cat("\nNodes names:\n"); print(names(nodes))
cat("\npctParent dim:\n"); print(dim(pct))
cat("\nExample rownames:\n"); print(rn[seq_len(min(50, length(rn)))])
cat("\nExample colnames:\n"); print(cn[seq_len(min(50, length(cn)))])
cat("\nRange pctParent:\n"); print(rng)
sink()

cat("\nWrote log snapshot to:\n", file.path(out_log, "inspect_nonPB_Bcell_Rdata.txt"), "\n", sep = "")


# ============================================================
# pctParent is a LIST. Identify which element(s) are numeric matrices
# with subset rownames and sampleName colnames.
# ============================================================



# If your console is "silent", you almost certainly have an active sink.
cat("sink.number() BEFORE:", sink.number(), "\n")

while (sink.number() > 0) {
  sink(NULL)
}

cat("sink.number() AFTER :", sink.number(), "\n")


pct <- matrices$pctParent

cat("\n--- pctParent TOP LEVEL ---\n")
cat("class(pct):", paste(class(pct), collapse="/"), "\n")
cat("length(pct):", length(pct), "\n")
cat("names(pct):\n")
print(names(pct))

cat("\n--- ELEMENT CLASSES + DIMS ---\n")
elem_info <- lapply(seq_along(pct), function(i) {
  x <- pct[[i]]
  list(
    i = i,
    name = if (!is.null(names(pct))) names(pct)[i] else NA_character_,
    class = paste(class(x), collapse="/"),
    dim = if (!is.null(dim(x))) paste(dim(x), collapse=" x ") else NA_character_,
    has_rownames = !is.null(rownames(x)),
    has_colnames = !is.null(colnames(x))
  )
})
print(do.call(rbind, lapply(elem_info, as.data.frame, stringsAsFactors = FALSE)))

# Find candidate matrix-like elements
is_matrix_like <- vapply(pct, function(x) {
  is.matrix(x) || (is.data.frame(x) && ncol(x) > 1) || inherits(x, "Matrix")
}, logical(1))

cand_idx <- which(is_matrix_like)
cat("\nCandidate matrix-like element indices:\n")
print(cand_idx)

# For each candidate: show small preview of row/col names and value range
for (i in cand_idx) {
  x <- pct[[i]]
  cat("\n========================\n")
  cat("Element", i, "name:", if (!is.null(names(pct))) names(pct)[i] else NA, "\n")
  cat("class:", paste(class(x), collapse="/"), "\n")
  if (!is.null(dim(x))) cat("dim:", paste(dim(x), collapse=" x "), "\n")
  rn <- rownames(x); cn <- colnames(x)
  if (!is.null(rn)) {
    cat("rownames example:\n")
    print(rn[seq_len(min(15, length(rn)))])
  } else {
    cat("rownames: NULL\n")
  }
  if (!is.null(cn)) {
    cat("colnames example:\n")
    print(cn[seq_len(min(15, length(cn)))])
  } else {
    cat("colnames: NULL\n")
  }
  
  # Numeric range check (robust to non-numeric)
  xn <- suppressWarnings(as.numeric(x))
  xn <- xn[is.finite(xn)]
  cat("finite numeric n:", length(xn), "\n")
  if (length(xn) > 0) {
    cat("range:", paste(range(xn), collapse=" to "), "\n")
  } else {
    cat("range: NA (no finite numeric)\n")
  }
}

# Also check if pct itself is nested list-of-lists
nested <- vapply(pct, is.list, logical(1))
cat("\nAny nested list elements?:\n")
print(which(nested))


unique(matrices$nodes$compartment)
matrices$design$ALId
colnames(matrices$pctParent)
design$sampleName
matrices$design$sampleName
matrices$design$khorLabId
unique(design$patientType)
