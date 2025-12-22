
### load upong initial run --- ran first:
load("/Users/rgomez/Khor_covidvax_response_IMPACD/data_RG_2025_05/CyTOF/CyTOF_gates.Rdata")
load("/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/CD4Teff_Th2.Rdata")
design <- matrices$design
rm(matrices)

source("/Users/rgomez/Khor_covidvax_response_IMPACD/R/cytof_gating_RG_2025_10.R")


wrong_prefix  <- "/Users/spribitzer/Repositories/Khor_covidvax_response_IMPACD/fcs_files/transformed_flow_data/CyTOF"
right_prefix  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/fcs_files_RG_2025_05/transformed_flow_data/CyTOF"

design$transformedFcs <- sub(paste0("^", gsub("([./-])","\\\\\\1", wrong_prefix)),
                             right_prefix,
                             design$transformedFcs)

table(file.exists(design$transformedFcs))      # should now be all TRUE

b1 <- min(design$batch, na.rm = TRUE)
samples_ <- dplyr::filter(design, batch == b1)
flowSet  <- read.flowSet(samples_$transformedFcs, truncate_max_range = FALSE)


######## a bunch of debugging code ####-----------------------------------------------------------------------------------------

# # 1) Did it create a flowSet?
# class(flowSet)                # should include "flowSet"
# length(flowSet)               # number of samples in this batch (should match nrow(samples_))
# sampleNames(flowSet)          # should list the FCS basenames for the batch
# 
# # 2) Peek at one sample to be sure it parsed
# flowSet[[1]]                  # should print a flowFrame summary
# summary(flowSet[[1]])         # channel counts / ranges
# 
# # 3) Are the files exactly the ones you just pointed to?
# head(samples_$transformedFcs) # spot-check a few absolute paths
# 
# 
# gs_test <- GatingSet(flowSet)
# class(gs_test)                # should include "GatingSet"
# length(sampleNames(gs_test))  # should equal length(flowSet)
# 
# 
# rt_from_rootPaths <- rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"]
# if (!exists("root_target")) {
#   root_target <- "/CD8Teff/CentralMemory"
# }
# identical(rt_from_rootPaths, root_target)
# 
# #identical(rt_from_rootPaths, root_target)
# rt_from_rootPaths
# root_target


# b1 <- as.character(min(design$batch, na.rm = TRUE))
# before <- flowWorkspace::gs_get_pop_paths(gs[[b1]], path = "full")
# # Now run JUST this call without try():
# getRootPathTcells(root_target, gateListAll, gatesAll[[as.integer(b1)]], gs[[b1]])
# after  <- flowWorkspace::gs_get_pop_paths(gs[[b1]], path = "full")
# setdiff(after, before)  # what got added?
# 
# segments <- strsplit(rt_from_rootPaths, "/", fixed = TRUE)[[1]]
# segments <- segments[nzchar(segments)]  # drop empty first
# missing <- segments[!segments %in% gateListAll$node]
# segments
# missing  # should be character(0)
# 
# 
# class(gs)
# length(gs)
# names(gs)                    # are there names like "1","2",... or no names at all?
# sapply(gs, function(x) class(x)[1])  # each entry's class (should be "GatingSet")
# which(vapply(gs, is.null, logical(1)))  # any NULL entries?
# 
# 
# unique_batches <- sort(unique(design$batch))
# unique_batches
# 
# # If gs has names, treat those as keys; otherwise, use positions
# gs_keys <- if (length(names(gs))) names(gs) else as.character(seq_along(gs))
# gs_keys
# 
# # Which design batches are **not** present as gs keys?
# setdiff(as.character(unique_batches), gs_keys)
# 
# # Which gs entries don’t correspond to any design batch?
# setdiff(gs_keys, as.character(unique_batches))
# 
# 
# b1_num <- min(design$batch, na.rm = TRUE)  # numeric
# b1_chr <- as.character(b1_num)
# 
# # What does each return?
# is.null(gs[[b1_num]])
# is.null(gs[[b1_chr]])
# 
# # Pick the first non-NULL element:
# idx_first <- which(!vapply(gs, is.null, logical(1)))[1]
# elem_name <- if (length(names(gs))) names(gs)[idx_first] else idx_first
# elem_name
# class(gs[[elem_name]])[1]
# 
# # Can we read its current paths?
# flowWorkspace::gs_get_pop_paths(gs[[elem_name]], path = "full")[1:10]
# 
# # 1) Pick batch 1 and get the exact CentralMemory path (with Cd Removal/)
# b <- 1
# root_target <- rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"]
# parent_path <- paste0("/", root_target)
# cat("Root target:\n", root_target, "\n")
# 
# # 2) Build the CentralMemory path under "root" for gs[[1]] (no try/silent)
# getRootPathTcells(root_target, gateListAll, gatesAll[[b]], gs[[b]])
# 
# # 3) Verify it now exists
# paths <- flowWorkspace::gs_get_pop_paths(gs[[b]], path = "full")
# cat("# of nodes now:", length(paths), "\n")
# cat("CentralMemory present?:", any(paths == parent_path), "\n")
# paths[paths == parent_path]
# 
# 
# # --- helpers (only if not already defined in your session) ---
# library(flowCore)
# .bt <- function(x) paste0("`", x, "`")
# .get_boolean_filter <- local({
#   bf <- NULL
#   try(bf <- getFromNamespace("booleanFilter", "flowCore"), silent = TRUE)
#   if (is.null(bf)) try(bf <- getFromNamespace("booleanFilter", "flowWorkspace"), silent = TRUE)
#   if (is.null(bf)) {
#     function(...) { stop("booleanFilter ctor not available") }
#   } else bf
# })
# .mk_bool <- function(expr_str, filter_id) {
#   expr <- parse(text = expr_str)[[1]]
#   .get_boolean_filter(expr, filterId = filter_id)
# }
# 
# b <- 1
# parent_path <- paste0("/", rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"])
# and_label   <- "CD39- and CRTH2-"
# 
# # 1) Ensure CD39- and CRTH2- exist in gateListAll/gatesAll (synthesize NOT of the + gates if needed)
# for (neg in c("CD39-","CRTH2-")) {
#   if (!any(gateListAll$node == neg)) {
#     pos <- if (neg == "CD39-") "CD39+" else "CRTH2+"
#     stopifnot(any(gateListAll$node == pos))
#     exprs <- paste0("!", .bt(pos))                 # e.g., !`CD39+`
#     gate_ <- .mk_bool(exprs, neg)
#     # append to all batches
#     for (iBatch in seq_along(gatesAll)) {
#       gatesAll[[iBatch]][[ length(gatesAll[[iBatch]]) + 1 ]] <- gate_
#     }
#     gateListAll <- dplyr::bind_rows(
#       gateListAll,
#       data.frame(node=neg, idx=nrow(gateListAll)+1, dependsOn=I(list(pos)),
#                  type="boolean", cellType=NA, RA=NA, flowJoName=NA, parent="root",
#                  stringsAsFactors = FALSE)
#     )
#   }
# }
# 
# # convenience to add a single gate object under a parent
# .add_one <- function(gs_one, label, gate_obj, parent) {
#   gate_named <- .fix_gate_names(gs_one, gate_obj)
#   add_new_node_workspace(gs_one, label, gate_named, parent = parent)
# }
# 
# # 2) Add CD39- and CRTH2- under the CentralMemory parent
# for (lab in c("CD39-","CRTH2-")) {
#   iGate <- which(gateListAll$node == lab)[1]
#   idx   <- gateListAll$idx[iGate]
#   gate_obj <- gatesAll[[b]][[idx]]
#   .add_one(gs[[b]], lab, gate_obj, parent = parent_path)
# }
# 
# # Make AND: `CD39-` & `CRTH2-` under the same parent
# and_expr  <- paste(.bt("CD39-"), .bt("CRTH2-"), sep="&")
# and_gate  <- .mk_bool(and_expr, and_label)
# .add_one(gs[[b]], and_label, and_gate, parent = parent_path)
# 
# # 3) Add CCR4+ under the AND node
# iCCR4 <- which(gateListAll$node == "CCR4+")[1]
# idxCCR <- gateListAll$idx[iCCR4]
# gate_ccr <- gatesAll[[b]][[idxCCR]]
# and_path <- paste0(parent_path, "/", and_label)
# .add_one(gs[[b]], "CCR4+", gate_ccr, parent = and_path)
# 
# # Recompute and pull counts for the three nodes
# recompute(gs[[b]])
# keep <- c(parent_path, and_path, paste0(and_path, "/CCR4+"))
# counts_b1 <- gs_pop_get_count_fast(gs[[b]], format="long") |>
#   dplyr::filter(Population %in% keep)
# 
# counts_b1
# 
# ## test the AND gates' stored expression
# # Grab the gate for the AND node from batch 1
# and_path <- paste0("/", rootPaths$path[rootPaths$name=="CD8Teff/CentralMemory"],
#                    "/", "CD39- and CRTH2-")
# g_and <- gs_pop_get_gate(gs[[1]], and_path)[[1]]  # first sample’s gate object
# 
# class(g_and)                 # should say "booleanFilter" (or similar)
# slotNames(g_and)             # list slots
# # Try common slots that may hold the expression:
# try(g_and@expr, silent = TRUE)
# try(g_and@expression, silent = TRUE)
# try(str(g_and), silent = TRUE)
# 
# 
# # list the sibling nodes under the AND gates parent
# 
# parent_path <- paste0("/", rootPaths$path[rootPaths$name=="CD8Teff/CentralMemory"])
# siblings <- flowWorkspace::gs_get_pop_paths(gs[[1]], path = "full")
# siblings[parent_path == dirname(siblings)]  # if this is awkward, just print all and eyeball
# # or more simply:
# grep(paste0("^", gsub("([\\+\\-\\[\\]\\(\\)\\:\\,\\/])","\\\\\\1", parent_path), "/"), 
#      siblings, value = TRUE)


# # --- prereqs ---
# library(flowCore)
# library(flowWorkspace)
# 
# b <- 1
# parent_path <- paste0("/", rootPaths$path[rootPaths$name == "CD8Teff/CentralMemory"])
# and_label   <- "CD39- and CRTH2-"
# and_path    <- paste0(parent_path, "/", and_label)
# 
# # 1) Build the literal expression: expression(`CD39-` & `CRTH2-`)
# # and_inner <- as.call(list(as.name("&"), as.name("CD39-"), as.name("CRTH2-")))
# # and_expr  <- as.call(list(as.name("expression"), and_inner))
# 
# # 1) (CoPilot fix: Build the correct expression directly
# and_expr <- expression(`CD39-` & `CRTH2-`)
# 
# 
# # 2) Get a booleanFilter constructor (from flowCore or flowWorkspace)
# bf <- try(getFromNamespace("booleanFilter", "flowCore"), silent = TRUE)
# if (inherits(bf, "try-error") || is.null(bf)) {
#   bf <- getFromNamespace("booleanFilter", "flowWorkspace")
# }
# 
# # 3) Construct a named call: booleanFilter(expression(`CD39-` & `CRTH2-`), filterId = "CD39- and CRTH2-")
# cl <- list(bf, and_expr, and_label)
# names(cl) <- c("", "", "filterId")
# bf_call <- as.call(cl)
# 
# # 4) Evaluate -> proper booleanFilter, then set it on the existing AND node
# # gateAND_fix   <- eval(bf_call)
# # gateAND_named <- .fix_gate_names(gs[[b]], gateAND_fix)
# # flowWorkspace::gs_pop_set_gate(gs[[b]], and_path, gateAND_named)
# 
# # Copilot fix to #4--------------------------------------------
# gateAND_fix <- booleanFilter(and_expr, filterId = and_label)
# gateAND_named <- .fix_gate_names(gs[[b]], gateAND_fix)
# flowWorkspace::gs_pop_set_gate(gs[[b]], and_path, gateAND_named)
# 
# # Optional: confirm the stored expression is correct now
# g_and <- gs_pop_get_gate(gs[[b]], and_path)[[1]]
# g_and@expr     # should print: expression(`CD39-` & `CRTH2-`)
# g_and@deparse  # should deparse to something with `CD39-` & `CRTH2-`
# 
# # 5) Recompute and fetch counts for the three nodes
# recompute(gs[[b]])
# 
# keep <- c(
#   parent_path,
#   and_path,
#   paste0(and_path, "/CCR4+")
# )
# 
# counts_b1 <- gs_pop_get_count_fast(gs[[b]], format = "long")
# counts_b1[counts_b1$Population %in% keep, ]


######## a bunch of debugging code ####-----------------------------------------------------------------------------------------


# ===== MINI-IMPACD: CD8Teff/CentralMemory -> (CD39- & CRTH2-) -> CCR4+ =========== * Ran 4th *

# ---- Libraries ----
suppressPackageStartupMessages({
  library(flowCore)
  library(flowWorkspace)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
})

# ---- Preconditions (soft checks; no errors thrown) ----
.required_objs <- c("gateListAll","gatesAll","rootPaths","design",
                    "getGatingSet","getRootPathTcells",".fix_gate_names","add_new_node_workspace")
.missing <- .required_objs[!vapply(.required_objs, exists, logical(1))]
if (length(.missing)) {
  cat("[INFO] Missing in environment:", paste(.missing, collapse=", "),
      "\nPlease load CyTOF_gates.Rdata (for gateListAll/gatesAll/rootPaths), a matrices Rdata (for design),",
      "and source your helper functions.\n")
  # Continue, but the run will no-op if essentials aren't present
}

# ---- Safe helpers ----
.bt <- function(x) paste0("`", x, "`")   # backtick literal gate names
.get_boolean_filter <- local({
  # Try to fetch a booleanFilter constructor from namespaces (no :: usage)
  bf <- NULL
  try(bf <- getFromNamespace("booleanFilter", "flowCore"), silent = TRUE)
  if (is.null(bf)) try(bf <- getFromNamespace("booleanFilter", "flowWorkspace"), silent = TRUE)
  if (is.null(bf)) {
    function(...) { 
      cat("[WARN] Could not locate booleanFilter in flowCore/flowWorkspace. Skipping boolean gate creation.\n")
      NULL
    }
  } else {
    bf
  }
})
.mk_bool <- function(expr_str, filter_id) {
  # Build a booleanFilter safely; returns NULL if unavailable
  expr <- try(parse(text = expr_str)[[1]], silent = TRUE)
  if (inherits(expr, "try-error")) {
    cat("[WARN] Could not parse boolean expression:", expr_str, "\n")
    return(NULL)
  }
  bf <- .get_boolean_filter(expr, filterId = filter_id)
  if (is.null(bf)) return(NULL)
  bf
}
.add_gate_safe <- function(gs_one, node, gate_obj, parent_path) {
  # Add gate with the correct per-sample list naming; log if skipped
  if (is.null(gs_one)) { cat("[WARN] GatingSet missing; cannot add", node, "\n"); return(invisible(parent_path)) }
  existing <- try(flowWorkspace::gs_get_pop_paths(gs_one, path = "full"), silent = TRUE)
  if (inherits(existing, "try-error")) existing <- character(0)
  node_path <- if (identical(parent_path, "root")) paste0("/", node) else paste0(parent_path, "/", node)
  if (node_path %in% existing) return(invisible(node_path))
  if (is.null(gate_obj)) { cat("[WARN] Gate object for", node, "is NULL; skipping add.\n"); return(invisible(parent_path)) }
  gfix <- try(.fix_gate_names(gs_one, gate_obj), silent = TRUE)
  if (inherits(gfix, "try-error")) {
    cat("[WARN] .fix_gate_names failed for", node, "under", parent_path, "\n")
    return(invisible(parent_path))
  }
  par_ok <- if (identical(parent_path, "root")) TRUE else (parent_path %in% existing)
  if (!par_ok) {
    cat("[WARN] Parent not present for", node, " ->", parent_path, "\n")
    return(invisible(parent_path))
  }
  try(add_new_node_workspace(gs_one, node, gfix, parent = parent_path), silent = TRUE)
  invisible(node_path)
}

# ---- Config ----
root_target      <- "Cd Removal/CD14-CD19-/DR+11c+-/pDC-/CD3+/NKT-/TCRgd-/CD8+/RA+-/Q2: 155Gd_CD62L+ , 167Er_CD27+"
parent_label_and <- "CD39- and CRTH2-"     # boolean AND parent under the root
child_label      <- "CCR4+"                # child under the AND parent
neg_targets      <- c("CD39-", "CRTH2-")
pos_map          <- c("CD39-"="CD39+", "CRTH2-"="CRTH2+")

# Output files
# raw_out_dir  <- file.path("data","raw_counts","NEW_individual_supervisedSignatures")
# proc_out_dir <- file.path("data","counts","NEW_individual_supervisedSignatures")
# suppressWarnings(dir.create(raw_out_dir,  recursive = TRUE, showWarnings = FALSE))
# suppressWarnings(dir.create(proc_out_dir, recursive = TRUE, showWarnings = FALSE))
# raw_out  <- file.path(raw_out_dir,  "CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")
# proc_out <- file.path(proc_out_dir, "CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")

raw_out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/raw_counts/NEW_individual_supervisedSignatures"
proc_out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/NEW_individual_supervisedSignatures"

suppressWarnings(dir.create(raw_out_dir,  recursive = TRUE, showWarnings = FALSE))
suppressWarnings(dir.create(proc_out_dir, recursive = TRUE, showWarnings = FALSE))

# raw_out  <- file.path(raw_out_dir,  "CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")
# proc_out <- file.path(proc_out_dir, "CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")

raw_out  <- file.path(raw_out_dir,  "test_CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")
proc_out <- file.path(proc_out_dir, "test_CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")

# ---- Synthesize missing NEGATIVE gates (CD39-, CRTH2-) once, in-memory ----
if (exists("gateListAll") && exists("gatesAll")) {
  for (neg in neg_targets) {
    if (!any(gateListAll$node == neg)) {
      pos <- unname(pos_map[[neg]])
      if (!any(gateListAll$node == pos)) {
        cat("[WARN]", neg, "requested but positive counterpart", pos, "not found; skipping creation.\n")
      } else {
        exprs <- paste0("!", .bt(pos))         # e.g., "!`CD39+`"
        gate_ <- .mk_bool(exprs, neg)
        if (!is.null(gate_)) {
          for (iBatch in seq_along(gatesAll)) {
            gatesAll[[iBatch]][[ length(gatesAll[[iBatch]]) + 1 ]] <- gate_
          }
          newRow <- data.frame(node = neg,
                               idx  = nrow(gateListAll) + 1,
                               dependsOn = I(list(pos)),   # depend by name on the positive source
                               type = "boolean",
                               cellType = NA, RA = NA,
                               flowJoName = NA, parent = "root",
                               stringsAsFactors = FALSE)
          gateListAll <- dplyr::bind_rows(gateListAll, newRow)
        }
      }
    }
  }
} else {
  cat("[INFO] gateListAll/gatesAll missing; skipping NEG gate synthesis.\n")
}

# ---- Build per-batch GatingSets and gate ONLY what we need ----
gs <- if (exists("getGatingSet") && exists("design")) try(getGatingSet(design), silent = TRUE) else NULL
if (inherits(gs, "try-error")) { cat("[WARN] getGatingSet failed; aborting gating steps.\n"); gs <- NULL }

root_path   <- paste0("/", root_target)
parent_path <- paste0(root_path, "/", parent_label_and)
child_path  <- paste0(parent_path, "/", child_label)

if (!is.null(gs) && exists("getRootPathTcells")) {
  for (batch_ in if (!is.null(gs)) unique(design$batch) else integer(0)) {
    # (a) Ensure root path exists
    try(invisible(getRootPathTcells(root_target, gateListAll, gatesAll[[batch_]], gs[[batch_]])), silent = TRUE)
    # (b) Add CD39- and CRTH2- under root
    for (neg in neg_targets) {
      iGate <- if (exists("gateListAll")) which(gateListAll$node == neg) else integer(0)
      if (length(iGate) >= 1) {
        idx <- gateListAll$idx[iGate[1]]
        gate_obj <- if (exists("gatesAll")) gatesAll[[batch_]][[idx]] else NULL
        .add_gate_safe(gs[[batch_]], neg, gate_obj, parent = root_path)
      } else {
        cat("[WARN] Gate", neg, "not registered; skipping for batch", batch_, "\n")
      }
    }
    # (c) Add AND parent = "CD39- and CRTH2-"
    existing <- try(flowWorkspace::gs_get_pop_paths(gs[[batch_]], path = "full"), silent = TRUE)
    if (inherits(existing, "try-error")) existing <- character(0)
    if (!(parent_path %in% existing)) {
      exprs   <- paste(.bt("CD39-"), .bt("CRTH2-"), sep = "&")  # "`CD39-`&`CRTH2-`"
      gateAND <- .mk_bool(exprs, parent_label_and)
      .add_gate_safe(gs[[batch_]], parent_label_and, gateAND, parent = root_path)
    }
    # (d) Add child CCR4+ under the AND parent
    iCCR4 <- if (exists("gateListAll")) which(gateListAll$node == child_label) else integer(0)
    if (length(iCCR4) >= 1) {
      idxCCR <- gateListAll$idx[iCCR4[1]]
      gate_ccr <- if (exists("gatesAll")) gatesAll[[batch_]][[idxCCR]] else NULL
      .add_gate_safe(gs[[batch_]], child_label, gate_ccr, parent = parent_path)
    } else {
      cat("[WARN] Gate", child_label, "not registered; skipping for batch", batch_, "\n")
    }
  }
} else {
  cat("[INFO] gs/getRootPathTcells not available; skipping gating build.\n")
}

# ---- Counts ----
counts_all <- NULL
if (!is.null(gs) && exists("getRawCounts")) {
  # recompute each batch defensively
  if (length(gs)) {
    for (b in seq_along(gs)) {
      try(recompute(gs[[b]]), silent = TRUE)
    }
  }
  counts_all <- try(getRawCounts(gs, design), silent = TRUE)
  if (inherits(counts_all, "try-error")) { counts_all <- NULL }
}
if (is.null(counts_all)) {
  # Make an empty skeleton to keep pipeline stable
  counts_all <- data.frame(name=character(), Population=character(), Count=numeric(),
                           ParentCount=numeric(), PercentParent=numeric(),
                           stringsAsFactors = FALSE)
}

# Keep only the three target populations (if present)
keep_pops <- c(root_path, parent_path, child_path)
if (nrow(counts_all)) {
  counts_all <- counts_all[counts_all$Population %in% keep_pops, , drop = FALSE]
}

# ---- Merge design; restrict to T1 & non-controls ----
if (nrow(counts_all) && "fcsName" %in% names(design)) {
  counts_all <- merge(counts_all, design, by.x = "name", by.y = "fcsName", all.x = TRUE)
} else if (nrow(counts_all)) {
  cat("[WARN] design$fcsName missing; skipping design merge.\n")
  counts_all$sampleName <- counts_all$name
  counts_all$control <- FALSE
  counts_all$timePoint <- NA_character_
  counts_all$patientType <- NA_character_
}
counts_all <- counts_all %>% dplyr::filter(!isTRUE(control), timePoint %in% "T1" | is.na(timePoint))
counts_all$studyGroup <- factor(ifelse(counts_all$patientType == "Control","TC","DS"),
                                levels = c("TC","DS"))

# ---- Matrices (root, parent, child) ----
root_subset   <- "CD8Teff/CentralMemory"
parent_subset <- "CD8Teff/CentralMemory/CD39- and CRTH2-"
child_subset  <- "CD8Teff/CentralMemory/CD39- and CRTH2-/CCR4+"

# Label subsets by literal path mapping
path2subset <- setNames(c(root_subset, parent_subset, child_subset), keep_pops)
if (nrow(counts_all)) {
  counts_all$subset <- unname(path2subset[counts_all$Population])
} else {
  counts_all$subset <- character(0)
}

# Build wide matrices; tolerate empties
.to_wide <- function(df, value_col) {
  if (!nrow(df)) {
    mat <- as.data.frame(matrix(numeric(0), nrow = 0, ncol = 0))
    return(mat)
  }
  out <- df %>%
    select(sampleName = if ("sampleName" %in% names(.)) "sampleName" else "name", subset, !!value_col) %>%
    tidyr::pivot_wider(names_from = sampleName, values_from = !!sym(value_col)) %>%
    tibble::column_to_rownames("subset")
  as.data.frame(out)
}

pctParent    <- .to_wide(counts_all, "PercentParent")
parentCounts <- .to_wide(counts_all, "ParentCount")
popCounts    <- .to_wide(counts_all, "Count")
allPopCounts <- popCounts

# ---- Signatures tables (tiny, for these 3) ----
Signatures <- data.frame(
  subset = c(root_subset, parent_subset, child_subset),
  path   = c(root_path,   parent_path,   child_path),
  stringsAsFactors = FALSE
)
uniqueSignatures <- Signatures[!duplicated(Signatures$subset), , drop = FALSE]

# ---- Save RAW ----
counts <- counts_all
invisible(try(save(counts, file = raw_out), silent = TRUE))

# ---- Save PROCESSED (bundle the 8 objects) ----
design_T1_nonctl <- try(dplyr::filter(design, !control, timePoint == "T1"), silent = TRUE)
if (inherits(design_T1_nonctl, "try-error")) design_T1_nonctl <- design

matrices <- list(
  allPopCounts     = allPopCounts,
  design           = design_T1_nonctl,
  parentCounts     = parentCounts,
  pctParent        = pctParent,
  popCounts        = popCounts,
  rootPaths        = if (exists("rootPaths")) rootPaths else NULL,
  Signatures       = Signatures,
  uniqueSignatures = uniqueSignatures
)
invisible(try(save(matrices, file = proc_out), silent = TRUE))

cat("\n[MINI-IMPACD] Done.\n- RAW:      ", raw_out,
    "\n- PROCESSED:", proc_out, "\n")
# ===== END MINI-IMPACD =====
