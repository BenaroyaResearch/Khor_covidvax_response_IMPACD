## === BOOTSTRAP: load required objects, fix paths, build gs ===

suppressPackageStartupMessages({
  library(flowCore)
  library(flowWorkspace)
  library(dplyr)
  library(stringr)
})

# --- Paths: edit if different ---
cytof_gates_rdata   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data_RG_2025_05/CyTOF/CyTOF_gates.Rdata"
design_source_rdata <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/CD4Teff_Th2.Rdata"
helper_src          <- "/Users/rgomez/Khor_covidvax_response_IMPACD/R/cytof_gating_RG_2025_10.R"

stopifnot(file.exists(cytof_gates_rdata), file.exists(design_source_rdata), file.exists(helper_src))

# 1) Load gates/roots and design
load(cytof_gates_rdata)    # expects: gateListAll, gatesAll, rootPaths, (maybe trans)
load(design_source_rdata)  # expects: matrices$design
stopifnot(exists("gateListAll"), exists("gatesAll"), exists("rootPaths"))
stopifnot(exists("matrices"), is.list(matrices), "design" %in% names(matrices))

design <- matrices$design
rm(matrices)



## 2) Source helpers
source(helper_src)

## 2.1) Override add_new_node_workspace (per-sample variant)
add_new_node_workspace <- function(gs, node, gate, parent) {
  node_path <- if (identical(parent, "root")) paste0("/", node) else paste0(parent, "/", node)
  samps     <- flowWorkspace::sampleNames(gs)
  
  # normalize gate list to all sample names
  gate_norm <- .fix_gate_names(gs, gate)
  
  # find samples missing the node (per-sample inspection)
  missing <- character(0)
  for (s in samps) {
    gh <- gs[[s]]
    paths_s <- try(flowWorkspace::gh_get_pop_paths(gh, path = "full"), silent = TRUE)
    if (inherits(paths_s, "try-error") || is.null(paths_s)) paths_s <- character(0)
    if (!(node_path %in% paths_s)) missing <- c(missing, s)
  }
  
  # parent must exist for those samples
  if (!identical(parent, "root") && length(missing)) {
    need_parent <- vapply(missing, function(s) {
      gh <- gs[[s]]
      p  <- try(flowWorkspace::gh_get_pop_paths(gh, path = "full"), silent = TRUE)
      if (inherits(p, "try-error") || is.null(p)) TRUE else !(parent %in% p)
    }, logical(1))
    if (any(need_parent)) {
      stop(sprintf("Parent '%s' missing for %d sample(s): %s",
                   parent, sum(need_parent), paste(missing[need_parent], collapse = ", ")))
    }
  }
  
  # add to those missing only (per-sample via named subset)
  if (length(missing)) {
    gates_sub <- gate_norm[missing]
    for (s in names(gates_sub)) try(flowCore::filterId(gates_sub[[s]]) <- node, silent = TRUE)
    flowWorkspace::gs_pop_add(gs, gates_sub, parent = parent)
  }
  
  node_path
}

get("add_new_node_workspace")      # should print your function
body(add_new_node_workspace)[[1]]  # quick peek; optional


# 3) Rewrite path prefixes AFTER design exists
wrong_tx  <- "/Users/spribitzer/Repositories/Khor_covidvax_response_IMPACD/fcs_files/transformed_flow_data/CyTOF"
right_tx  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/fcs_files_RG_2025_05/transformed_flow_data/CyTOF"
wrong_raw <- "/Users/spribitzer/Repositories/Khor_covidvax_response_IMPACD/fcs_files"
right_raw <- "/Users/rgomez/Khor_covidvax_response_IMPACD/fcs_files_RG_2025_05"

if ("transformedFcs" %in% names(design)) {
  design$transformedFcs <- sub(paste0("^", gsub("([./-])","\\\\\\1", wrong_tx)),
                               right_tx, design$transformedFcs)
}
if ("fcsFiles" %in% names(design)) {
  design$fcsFiles <- sub(paste0("^", gsub("([./-])","\\\\\\1", wrong_raw)),
                         right_raw, design$fcsFiles)
}

# If transformedFcs missing, derive it from fcsFiles (same basename, new transformed dir)
if (!"transformedFcs" %in% names(design) && "fcsFiles" %in% names(design)) {
  design$transformedFcs <- file.path(right_tx, basename(design$fcsFiles))
}

# 4) Verify files exist; fail early with a preview of missing ones
cat("[CHECK] transformedFcs exists? \n"); print(table(file.exists(design$transformedFcs)))
bad <- which(!file.exists(design$transformedFcs))
if (length(bad)) {
  cat("\nFirst 10 missing transformedFcs:\n"); print(utils::head(design$transformedFcs[bad], 10))
  stop("Missing transformedFcs files on disk. Fix paths above before proceeding.")
}


## === end bootstrap ===


# ---- Config (targets + output files) ----
root_target      <- "Cd Removal/CD14-CD19-/DR+11c+-/pDC-/CD3+/NKT-/TCRgd-/CD8+/RA+-/Q2: 155Gd_CD62L+ , 167Er_CD27+"
parent_label_and <- "CD39- and CRTH2-"
child_label      <- "CCR4+"

raw_out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/raw_counts/NEW_individual_supervisedSignatures"
proc_out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/NEW_individual_supervisedSignatures"
suppressWarnings(dir.create(raw_out_dir,  recursive = TRUE, showWarnings = FALSE))
suppressWarnings(dir.create(proc_out_dir, recursive = TRUE, showWarnings = FALSE))
raw_out  <- file.path(raw_out_dir,  "test_CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")
proc_out <- file.path(proc_out_dir, "test_CD8Teff_CentralMemory__CD39-_CRTH2-.Rdata")

# ---- Helpers (no parse/backticks; NSE-safe; idx alignment) ----
get_bf <- function() {
  bf <- NULL
  try(bf <- getFromNamespace("booleanFilter","flowCore"), silent=TRUE)
  if (is.null(bf)) try(bf <- getFromNamespace("booleanFilter","flowWorkspace"), silent=TRUE)
  if (is.null(bf)) stop("booleanFilter not found in flowCore/flowWorkspace")
  bf
}
# splice the expression so booleanFilter captures the expression value, not the variable name
make_bool_gate <- function(expr_lang, filterId) {
  bf <- get_bf()
  eval(substitute(bf(E, filterId=ID), list(E=expr_lang, ID=filterId)))
}
# ensure a gate object is appended at the SAME index across ALL batches, and return that index
append_gate_all_batches <- function(gate_obj) {
  # choose next global index = max current length + 1
  new_idx <- max(vapply(gatesAll, length, integer(1))) + 1L
  for (iBatch in seq_along(gatesAll)) {
    length(gatesAll[[iBatch]]) <- new_idx
    gatesAll[[iBatch]][[new_idx]] <- gate_obj
  }
  new_idx
}
# add a node to ALL samples in a batch (normalize list names)
add_node_all_samples <- function(gs_batch, node_label, gate_obj, parent_path_full) {
  gfix <- .fix_gate_names(gs_batch, gate_obj)
  add_new_node_workspace(gs_batch, node_label, gfix, parent_path_full)
}
# quick mapper: given a node name, return its registered idx (first hit)
node_idx <- function(lbl) {
  i <- which(gateListAll$node == lbl)
  if (!length(i)) return(NA_integer_)
  gateListAll$idx[i[1]]
}

# --- NEW: add a node to each sample (GH) if missing; avoids GatingSet-level early-return ---
# --- Add node to each sample using gs_pop_add() with a 1-sample gate list ---
get_paths_gh <- function(gh) {
  out <- try(flowWorkspace::gh_get_pop_paths(gh, path = "full"), silent = TRUE)
  if (inherits(out, "try-error") || is.null(out)) character(0) else as.character(out)
}

add_node_per_sample <- function(gs_batch, node_label, gate_obj, parent_path_full) {
  samps <- flowWorkspace::sampleNames(gs_batch)
  node_path_full <- paste0(parent_path_full, "/", node_label)
  
  for (s in samps) {
    gh_s  <- gs_batch[[s]]
    paths <- get_paths_gh(gh_s)
    if (node_path_full %in% paths) next  # this sample already has it
    
    # pick the gate object for THIS sample
    g_s <- if (is.list(gate_obj)) {
      if (!is.null(names(gate_obj)) && s %in% names(gate_obj)) gate_obj[[s]]
      else if (length(gate_obj) == length(samps)) gate_obj[[which(samps == s)]]
      else gate_obj[[1]]
    } else {
      gate_obj
    }
    if (is.null(g_s)) next
    
    # enforce a consistent label so boolean references resolve by name
    try(flowCore::filterId(g_s) <- node_label, silent = TRUE)
    
    # IMPORTANT: gs_pop_add() on the GatingSet, with a 1-sample named list
    gate_list_one <- setNames(list(g_s), s)
    flowWorkspace::gs_pop_add(gs_batch, gate_list_one, parent = parent_path_full)
  }
  
  invisible(node_path_full)
}


# ---- Build per-batch GatingSets ----
gs <- if (exists("getGatingSet") && exists("design")) try(getGatingSet(design), silent=TRUE) else NULL
if (inherits(gs,"try-error") || is.null(gs)) stop("[WARN] getGatingSet failed")
batches <- sort(unique(design$batch))

# ---- Ensure ROOT exists under each batch (uses registry gates) ----------------------------------------------------------------
root_path_text  <- root_target                        # no leading "/"
root_path_full  <- paste0("/", root_path_text)
parent_path_full<- paste0(root_path_full, "/", parent_label_and)
child_path_full <- paste0(parent_path_full, "/", child_label)

for (b in batches) {
  try(getRootPathTcells(root_path_text, gateListAll, gatesAll[[b]], gs[[b]]), silent=TRUE)
}
## --- Per-sample realization with recompute between stages ---

# helper: get first matching gate index from registry
node_idx <- function(lbl) {
  i <- which(gateListAll$node == lbl)
  if (!length(i)) return(NA_integer_)
  gateListAll$idx[i[1]]
}

# helper: normalize a *single* gate into a list named by sample, reuse .fix_gate_names()
norm_gate <- function(gs_batch, gate_obj) .fix_gate_names(gs_batch, gate_obj)

# helper: add a node to ONLY the samples missing it
add_node_all_samples <- function(gs_batch, node_label, gate_obj, parent_path_full) {
  sn <- flowWorkspace::sampleNames(gs_batch)
  # ensure correct per-sample list
  gates_list <- if (is.list(gate_obj) && setequal(names(gate_obj), sn)) gate_obj else norm_gate(gs_batch, gate_obj)
  # for each sample, only add if missing
  for (s in sn) {
    gh <- gs_batch[[s]]
    paths_s <- try(flowWorkspace::gh_get_pop_paths(gh, path = "full"), silent = TRUE)
    if (inherits(paths_s, "try-error") || is.null(paths_s)) paths_s <- character(0)
    parent_ok <- identical(parent_path_full, "root") || (parent_path_full %in% paths_s)
    node_path <- if (identical(parent_path_full, "root")) paste0("/", node_label) else paste0(parent_path_full, "/", node_label)
    if (!parent_ok) next
    if (node_path %in% paths_s) next
    g_s <- if (is.list(gates_list)) gates_list[[s]] else gates_list
    if (is.null(g_s)) next
    try(flowCore::filterId(g_s) <- node_label, silent = TRUE)
    # Use gs_pop_add with a 1-length list for this sample only
    one <- list(g_s); names(one) <- s
    flowWorkspace::gs_pop_add(gs_batch, one, parent = parent_path_full)
  }
  invisible(TRUE)
}

# 1) Put the positives under ROOT for every sample
idx_cd39p  <- node_idx("CD39+")
idx_crth2p <- node_idx("CRTH2+")
for (b in batches) {
  if (!is.na(idx_cd39p))  add_node_all_samples(gs[[b]], "CD39+",  gatesAll[[b]][[idx_cd39p]],  root_path_full)
  if (!is.na(idx_crth2p)) add_node_all_samples(gs[[b]], "CRTH2+", gatesAll[[b]][[idx_crth2p]], root_path_full)
}
for (b in seq_along(gs)) recompute(gs[[b]])  # now !CD39+ / !CRTH2+ will have references

# 2) Build negatives as boolean gates and add them under ROOT for every sample
neg_cd39_gate  <- make_bool_gate(bquote(!.(as.name("CD39+"))),  "CD39-")
neg_crth2_gate <- make_bool_gate(bquote(!.(as.name("CRTH2+"))), "CRTH2-")
for (b in batches) {
  add_node_all_samples(gs[[b]], "CD39-",  neg_cd39_gate,  root_path_full)
  add_node_all_samples(gs[[b]], "CRTH2-", neg_crth2_gate, root_path_full)
}
for (b in seq_along(gs)) recompute(gs[[b]])  # now AND will have references

# 3) Build AND as boolean gate and add it under ROOT for every sample
and_gate_obj <- make_bool_gate(bquote(.(as.name("CD39-")) & .(as.name("CRTH2-"))), parent_label_and)
for (b in batches) {
  add_node_all_samples(gs[[b]], parent_label_and, and_gate_obj, root_path_full)
}
for (b in seq_along(gs)) recompute(gs[[b]])  # now CCR4+ has a parent in all samples

# 4) Add CCR4+ under AND for every sample
idx_ccr4p <- node_idx("CCR4+")
if (is.na(idx_ccr4p)) stop("CCR4+ not found in gateListAll; cannot add CCR4+.")
for (b in batches) {
  add_node_all_samples(gs[[b]], "CCR4+", gatesAll[[b]][[idx_ccr4p]], paste0(root_path_full, "/", parent_label_and))
}
for (b in seq_along(gs)) recompute(gs[[b]])

# === NEW: build sources (+, -, AND) correctly, then place CCR4+ ===

# 1) Ensure the positive sources exist under ROOT (resolver builds them for *all* samples)
for (b in batches) {
  # Build the full path to the positive nodes using the same root_path_text you've already set
  try(getRootPathTcells(paste0(root_path_text, "/CD39+"),
                        gateListAll, gatesAll[[b]], gs[[b]]),
      silent = FALSE)
  try(getRootPathTcells(paste0(root_path_text, "/CRTH2+"),
                        gateListAll, gatesAll[[b]], gs[[b]]),
      silent = FALSE)
}
# Stage them into the tree for every sample
for (b in seq_along(gs)) recompute(gs[[b]])


# 2) Synthesize and register negatives if missing (CD39- := !CD39+, CRTH2- := !CRTH2+)
synth_neg <- function(neg_label, pos_label){
  if (!any(gateListAll$node == neg_label)) {
    expr_lang <- bquote(!.(as.name(pos_label)))      # expression(! CD39+)
    gate_obj  <- make_bool_gate(expr_lang, neg_label)
    new_idx   <- append_gate_all_batches(gate_obj)   # same index across ALL batches
    gateListAll <<- dplyr::bind_rows(
      gateListAll,
      data.frame(node=neg_label, idx=new_idx,
                 dependsOn=I(list(pos_label)), type="boolean",
                 cellType=NA, RA=NA, flowJoName=NA, parent=NA,
                 stringsAsFactors=FALSE)
    )
    cat("[SYNTH] ", neg_label, " registered at idx=", new_idx, " (dependsOn=", pos_label, ")\n", sep="")
  }
}
synth_neg("CD39-","CD39+")
synth_neg("CRTH2-","CRTH2+")

# 3) Synthesize and register the AND parent if missing (CD39- & CRTH2-)
if (!any(gateListAll$node == parent_label_and)) {
  expr_lang <- bquote(.(as.name("CD39-")) & .(as.name("CRTH2-")))
  gate_obj  <- make_bool_gate(expr_lang, parent_label_and)
  new_idx   <- append_gate_all_batches(gate_obj)
  gateListAll <- dplyr::bind_rows(
    gateListAll,
    data.frame(node=parent_label_and, idx=new_idx,
               dependsOn=I(list(c("CD39-","CRTH2-"))),
               type="boolean", cellType="CD8", RA="RA+-",
               flowJoName=NA, parent=NA, stringsAsFactors=FALSE)
  )
  cat("[SYNTH] ", parent_label_and, " registered at idx=", new_idx, " (CD8 / RA+-)\n", sep="")
}

# 4) Realize in the tree: negatives under ROOT, THEN AND under ROOT, THEN CCR4+ under AND
# idx_cd39m  <- node_idx("CD39-")
# idx_crth2m <- node_idx("CRTH2-")
# idx_and    <- node_idx(parent_label_and)
# idx_ccr4p  <- node_idx(child_label)   # must exist in registry; otherwise resolver fallback below
# 
# for (b in batches) {
#   if (!is.na(idx_cd39m))  try(add_node_all_samples(gs[[b]], "CD39-",  gatesAll[[b]][[idx_cd39m]],  root_path_full),  silent=TRUE)
#   if (!is.na(idx_crth2m)) try(add_node_all_samples(gs[[b]], "CRTH2-", gatesAll[[b]][[idx_crth2m]], root_path_full),  silent=TRUE)
#   
#   if (!is.na(idx_and))    try(add_node_all_samples(gs[[b]], parent_label_and, gatesAll[[b]][[idx_and]], root_path_full), silent=TRUE)
#   
#   if (!is.na(idx_ccr4p)) {
#     try(add_node_all_samples(gs[[b]], child_label, gatesAll[[b]][[idx_ccr4p]], parent_path_full), silent=TRUE)
#   } else {
#     # Resolver fallback if CCR4+ is not registered
#     try(getRootPathTcells(paste0(root_target,"/",parent_label_and,"/",child_label),
#                           gateListAll, gatesAll[[b]], gs[[b]]), silent=TRUE)
#   }
# }

# === REALIZE with minimal staging ===

.safe_paths <- function(g) {
  p <- try(flowWorkspace::gs_get_pop_paths(g, path = "full"), silent = TRUE)
  if (inherits(p, "try-error") || is.null(p)) character(0) else as.character(p)
}

# 0) Build the three boolean gates ONCE
neg_cd39_gate  <- make_bool_gate(bquote(!.(as.name("CD39+"))),  "CD39-")
neg_crth2_gate <- make_bool_gate(bquote(!.(as.name("CRTH2+"))), "CRTH2-")
and_gate_obj   <- make_bool_gate(bquote(.(as.name("CD39-")) & .(as.name("CRTH2-"))),
                                 parent_label_and)

# 1) POSITIVES under ROOT for every batch (then recompute once)
for (b in batches) {
  # CD39+
  i_cd39p <- which(gateListAll$node == "CD39+")
  if (length(i_cd39p)) {
    idx <- gateListAll$idx[i_cd39p[1]]
    g   <- gatesAll[[b]][[idx]]
    if (!is.null(g)) add_node_per_sample(gs[[b]], "CD39+", g, root_path_full)
  }
  # CRTH2+
  i_crth2p <- which(gateListAll$node == "CRTH2+")
  if (length(i_crth2p)) {
    idx <- gateListAll$idx[i_crth2p[1]]
    g   <- gatesAll[[b]][[idx]]
    if (!is.null(g)) add_node_per_sample(gs[[b]], "CRTH2+", g, root_path_full)
  }
}
# stage those into every sample before defining booleans
for (b in seq_along(gs)) recompute(gs[[b]])


# 2) NEGATIVES and AND under ROOT (then recompute again)
neg_cd39_gate  <- make_bool_gate(bquote(!.(as.name("CD39+"))),  "CD39-")
neg_crth2_gate <- make_bool_gate(bquote(!.(as.name("CRTH2+"))), "CRTH2-")
and_gate_obj   <- make_bool_gate(bquote(.(as.name("CD39-")) & .(as.name("CRTH2-"))),
                                 parent_label_and)

for (b in batches) {
  add_node_per_sample(gs[[b]], "CD39-",  neg_cd39_gate,  root_path_full)
  add_node_per_sample(gs[[b]], "CRTH2-", neg_crth2_gate, root_path_full)
  add_node_per_sample(gs[[b]], parent_label_and, and_gate_obj, root_path_full)
}
# now the AND can see both negatives in every sample
for (b in seq_along(gs)) recompute(gs[[b]])


# 3) CCR4+ under AND (use registry if available)
for (b in batches) {
  i_ccr <- which(gateListAll$node == child_label)
  if (length(i_ccr)) {
    idx_ccr <- gateListAll$idx[i_ccr[1]]
    g_ccr   <- gatesAll[[b]][[idx_ccr]]
    if (!is.null(g_ccr)) add_node_per_sample(gs[[b]], child_label, g_ccr, parent_path_full)
  }
}


## --- Presence report per-sample (informative) ---
has_path_in_sample <- function(gs_b, s, path_full) {
  p <- try(flowWorkspace::gh_get_pop_paths(gs_b[[s]], path = "full"), silent = TRUE)
  if (inherits(p, "try-error") || is.null(p)) return(FALSE)
  path_full %in% p
}

for (b in batches) {
  sn <- flowWorkspace::sampleNames(gs[[b]])
  and_hits   <- vapply(sn, has_path_in_sample, logical(1), gs_b = gs[[b]], path_full = paste0(root_path_full, "/", parent_label_and))
  ccr4_hits  <- vapply(sn, has_path_in_sample, logical(1), gs_b = gs[[b]], path_full = paste0(root_path_full, "/", parent_label_and, "/", child_label))
  cat("[CHECK] batch ", b,
      " AND ",  sum(and_hits),  "/", length(sn),
      "  CCR4+ ", sum(ccr4_hits), "/", length(sn), "\n", sep = "")
}



# === END new synth/realize block ===
## === AND label resolver (positional, minimal) ===
batches_idx <- seq_along(batches)  # 1..N, matches gs[[i]] and gatesAll[[i]]

b_chk <- batches_idx[1]
gh_chk <- gs[[b_chk]]
if (is.null(gh_chk)) stop("No GatingSet at position ", b_chk, " (length(gs)=", length(gs), ")")

safe_paths <- function(g) {
  out <- try(flowWorkspace::gs_get_pop_paths(g, path = "full"), silent = TRUE)
  if (inherits(out, "try-error") || is.null(out)) character(0) else as.character(out)
}

all_paths_b1  <- safe_paths(gh_chk)
root_regex    <- paste0("^", gsub("([][+.^$|(){}\\\\-])","\\\\\\1", root_path_full), "/")
under_root_b1 <- grep(root_regex, all_paths_b1, value = TRUE)

cat("\n[DBG] Under root (batch pos ", b_chk, ") mentioning CD39/CRTH2/CCR4:\n", sep="")
print(grep("CD39|CRTH2|CCR4", under_root_b1, value = TRUE))

cat("\n[DBG] gateListAll nodes mentioning CD39 & CRTH2:\n")
cand_nodes <- unique(as.character(gateListAll$node[
  grepl("CD39", gateListAll$node) & grepl("CRTH2", gateListAll$node)
]))
print(cand_nodes)

# If our configured AND label isn't present, try a candidate from registry that actually appears
if (!(parent_path_full %in% under_root_b1)) {
  if (length(cand_nodes)) {
    candidate_paths <- paste0(root_path_full, "/", cand_nodes)
    present_flags <- vapply(batches_idx, function(i) {
      any(candidate_paths %in% safe_paths(gs[[i]]))
    }, logical(1))
    parent_label_and <- if (any(present_flags)) cand_nodes[which(present_flags)[1]] else cand_nodes[1]
    parent_path_full <- paste0(root_path_full, "/", parent_label_and)
    cat("\n[FIX] Using AND label: '", parent_label_and, "'\n", sep = "")
  } else {
    stop("[ERR] No AND-like node names (CD39 & CRTH2) found in gateListAll.")
  }
}

# Place the resolved AND label under ROOT in every batch (build gate directly; no idx lookup)
and_gate_obj <- make_bool_gate(
  bquote(.(as.name("CD39-")) & .(as.name("CRTH2-"))),
  parent_label_and
)

for (i in batches_idx) {
  if (!(parent_path_full %in% safe_paths(gs[[i]]))) {
    cat("[ADD] batch pos ", i, ": placing AND '", parent_label_and, "' under root\n", sep = "")
    add_node_all_samples(gs[[i]], parent_label_and, and_gate_obj, root_path_full)
  }
}




# 4) If CCR4+ label varies (unlikely), resolve similarly (optional)
#   -- If needed later:
# child_label <- unique(gateListAll$node[grepl("^CCR4\\+", gateListAll$node)])[1]
# child_path_full <- paste0(parent_path_full, "/", child_label)


# ---- Recompute, collect counts, keep only 3 populations ----
# for (b in seq_along(gs)) try(recompute(gs[[b]]), silent=TRUE)
# counts_all <- dplyr::bind_rows(lapply(seq_along(gs), function(i) {
#   flowWorkspace::gs_pop_get_count_fast(gs[[i]], format="long")
# }))
# 
# root_path   <- root_path_full
# parent_path <- parent_path_full
# child_path  <- child_path_full
# keep_pops   <- c(root_path, parent_path, child_path)
# counts_all  <- counts_all[counts_all$Population %in% keep_pops, , drop=FALSE]
# 
# # ---- Merge design; restrict to T1 (if present) & non-controls; build matrices ----
# if ("fcsName" %in% names(design)) {
#   counts_all <- merge(counts_all, design, by.x="name", by.y="fcsName", all.x=TRUE)
# } else {
#   counts_all$sampleName <- counts_all$name
#   counts_all$control <- FALSE
#   counts_all$timePoint <- NA_character_
#   counts_all$patientType <- NA_character_
# }
# counts_all <- counts_all %>% dplyr::filter(!isTRUE(control), timePoint %in% "T1" | is.na(timePoint))
# counts_all$studyGroup <- factor(ifelse(counts_all$patientType=="Control","TC","DS"),
#                                 levels=c("TC","DS"))
# 
# # Labels for subsets
# path2subset <- setNames(
#   c("CD8Teff/CentralMemory",
#     "CD8Teff/CentralMemory/CD39- and CRTH2-",
#     "CD8Teff/CentralMemory/CD39- and CRTH2-/CCR4+"),
#   keep_pops
# )
# counts_all$subset <- unname(path2subset[counts_all$Population])
# 
# # --- Disambiguate & normalize parent columns ---
# nm <- names(counts_all)
# 
# # If a parent PATH was stuffed into 'ParentCount', rename it to 'ParentPath'
# if ("ParentCount" %in% nm) {
#   pc_head <- head(as.character(counts_all$ParentCount), 50)
#   if (any(grepl("/", pc_head, fixed = TRUE))) {
#     names(counts_all)[match("ParentCount", nm)] <- "ParentPath"
#   }
# }
# 
# # Pick the true numeric parent-count column
# parent_num_col <- if ("ParentCount.1" %in% names(counts_all)) {
#   "ParentCount.1"
# } else if ("ParentCount" %in% names(counts_all)) {
#   "ParentCount"
# } else {
#   stop("No numeric parent count column found (expected ParentCount.1 or ParentCount).")
# }
# 
# # Coerce numeric fields
# to_num <- function(x) suppressWarnings(as.numeric(gsub(",", "", as.character(x))))
# if ("Count" %in% names(counts_all)) counts_all$Count <- to_num(counts_all$Count)
# counts_all$ParentCount <- to_num(counts_all[[parent_num_col]])
# 
# # Optionally drop the duplicate source column if it was '.1'
# if (identical(parent_num_col, "ParentCount.1")) counts_all$ParentCount.1 <- NULL
# 
# # Compute PercentParent cleanly
# counts_all$PercentParent <- with(counts_all,
#                                  ifelse(is.na(ParentCount) | ParentCount == 0, NA_real_, (Count / ParentCount) * 100)
# )
# 
# # (Optional) quick sanity prints
# cat("[CHK] NAs in ParentCount:", sum(is.na(counts_all$ParentCount)), 
#     "  NAs in PercentParent:", sum(is.na(counts_all$PercentParent)), "\n")
# 
# 
# # Wide matrices
# .to_wide <- function(df, value_col) {
#   if (!nrow(df)) return(as.data.frame(matrix(numeric(0), 0, 0)))
#   out <- df %>%
#     dplyr::mutate(sampleName = if ("sampleName" %in% names(.)) sampleName else name) %>%
#     dplyr::select(sampleName, subset, !!sym(value_col)) %>%
#     tidyr::pivot_wider(names_from=sampleName, values_from=!!sym(value_col)) %>%
#     tibble::column_to_rownames("subset")
#   as.data.frame(out)
# }
# pctParent    <- .to_wide(counts_all, "PercentParent")
# parentCounts <- .to_wide(counts_all, "ParentCount")
# popCounts    <- .to_wide(counts_all, "Count")
# allPopCounts <- popCounts
# 
# # ---- Save RAW ----
# counts <- counts_all
# invisible(try(save(counts, file=raw_out), silent=TRUE))
# 
# # ---- Save PROCESSED bundle ----
# design_T1_nonctl <- try(dplyr::filter(design, !control, timePoint=="T1"), silent=TRUE)
# if (inherits(design_T1_nonctl,"try-error")) design_T1_nonctl <- design
# 
# Signatures <- data.frame(
#   subset=c("CD8Teff/CentralMemory",
#            "CD8Teff/CentralMemory/CD39- and CRTH2-",
#            "CD8Teff/CentralMemory/CD39- and CRTH2-/CCR4+"),
#   path  =c(root_path, parent_path, child_path),
#   stringsAsFactors=FALSE
# )
# uniqueSignatures <- Signatures[!duplicated(Signatures$subset), , drop=FALSE]
# 
# matrices <- list(
#   allPopCounts     = allPopCounts,
#   design           = design_T1_nonctl,
#   parentCounts     = parentCounts,
#   pctParent        = pctParent,
#   popCounts        = popCounts,
#   rootPaths        = if (exists("rootPaths")) rootPaths else NULL,
#   Signatures       = Signatures,
#   uniqueSignatures = uniqueSignatures
# )
# invisible(try(save(matrices, file=proc_out), silent=TRUE))
# 
# cat("\n[MINI-IMPACD] Done.\n- RAW:      ", raw_out,
#     "\n- PROCESSED:", proc_out, "\n")
# # ===== END MINI-IMPACD =====


# ---- VERIFY nodes exist, then recompute, then collect counts ----

# 0) Quick scan helpers
present_in_batch <- function(gs_b, path_full) {
  path_full %in% flowWorkspace::gs_get_pop_paths(gs_b, path = "full")
}
child_exists <- function(gs_b) present_in_batch(gs_b, child_path_full)
and_exists   <- function(gs_b) present_in_batch(gs_b, parent_path_full)

# 1) If CCR4+ is registered but wasn’t placed, add it under AND now
idx_ccr4p  <- node_idx(child_label)
for (b in batches) {
  if (!and_exists(gs[[b]])) {
    stop(paste0("[MISS] AND population missing in batch ", b,
                ". We added CD39-/CRTH2- and the AND earlier; ",
                "this implies recompute failed or label mismatch."))
  }
  if (!child_exists(gs[[b]])) {
    if (is.na(idx_ccr4p)) {
      # Try to find any CCR4+ in the registry (sometimes multiple rows exist)
      cand <- which(gateListAll$node == child_label)
      if (length(cand)) idx_ccr4p <- gateListAll$idx[cand[1]]
    }
    if (is.na(idx_ccr4p)) {
      stop("CCR4+ not found in gateListAll. Register a CCR4+ gate object before proceeding.")
    }
    g_ccr <- gatesAll[[b]][[idx_ccr4p]]
    if (is.null(g_ccr)) stop(paste0("CCR4+ gate object is NULL for batch ", b, " at idx ", idx_ccr4p))
    cat("[ADD] batch ", b, " placing CCR4+ under AND\n", sep = "")
    add_node_all_samples(gs[[b]], child_label, g_ccr, parent_path_full)
  }
}

# 2) Recompute WITHOUT silencing; show first failure if any
for (b in seq_along(gs)) {
  cat("[RECOMPUTE] batch ", b, " ... ", sep = "")
  tryCatch({
    recompute(gs[[b]])
    cat("ok\n")
  }, error = function(e) {
    cat("FAIL\n")
    stop(paste0("[RECOMPUTE ERROR batch ", b, "]: ", conditionMessage(e)))
  })
}

# 3) Final presence check (AND + CCR4+) before counting
for (b in batches) {
  pa <- and_exists(gs[[b]])
  pc <- child_exists(gs[[b]])
  cat("[CHECK] batch ", b, " AND=", pa, "  CCR4+=", pc, "\n", sep = "")
  if (!pa || !pc) {
    stop(paste0("After recompute, missing: ",
                if (!pa) "AND " else "",
                if (!pc) "CCR4+ " else "",
                "in batch ", b, "."))
  }
}

# 4) Collect long counts and keep only the three populations
counts_all <- dplyr::bind_rows(lapply(seq_along(gs), function(i) {
  flowWorkspace::gs_pop_get_count_fast(gs[[i]], format = "long")
}))

root_path   <- root_path_full
parent_path <- parent_path_full
child_path  <- child_path_full

# If label drift exists, show the nearest matches (helps when text spacing differs)
if (!any(counts_all$Population == parent_path)) {
  cand_and <- grep("/CD39-.*CRTH2-", counts_all$Population, value = TRUE)
  cat("[NOTE] AND exact path not found in counts; nearby paths:\n")
  print(utils::head(unique(cand_and), 5))
}
if (!any(counts_all$Population == child_path)) {
  cand_ccr <- grep("/CCR4\\+$", counts_all$Population, value = TRUE)
  cat("[NOTE] CCR4+ exact path not found in counts; nearby paths:\n")
  print(utils::head(unique(cand_ccr), 5))
}

keep_pops   <- c(root_path, parent_path, child_path)
counts_all  <- counts_all[counts_all$Population %in% keep_pops, , drop = FALSE]

# 5) Merge design and restrict as before
if ("fcsName" %in% names(design)) {
  counts_all <- merge(counts_all, design, by.x = "name", by.y = "fcsName", all.x = TRUE)
} else {
  counts_all$sampleName <- counts_all$name
  counts_all$control <- FALSE
  counts_all$timePoint <- NA_character_
  counts_all$patientType <- NA_character_
}
counts_all <- counts_all %>% dplyr::filter(!isTRUE(control), timePoint %in% "T1" | is.na(timePoint))
counts_all$studyGroup <- factor(ifelse(counts_all$patientType == "Control","TC","DS"),
                                levels = c("TC","DS"))

# 6) Subset labels
path2subset <- setNames(
  c("CD8Teff/CentralMemory",
    "CD8Teff/CentralMemory/CD39- and CRTH2-",
    "CD8Teff/CentralMemory/CD39- and CRTH2-/CCR4+"),
  keep_pops
)
counts_all$subset <- unname(path2subset[counts_all$Population])

# 7) Parent/Percent fix (your working version)
nm <- names(counts_all)
if ("ParentCount" %in% nm) {
  pc_head <- head(as.character(counts_all$ParentCount), 50)
  if (any(grepl("/", pc_head, fixed = TRUE))) {
    names(counts_all)[match("ParentCount", nm)] <- "ParentPath"
  }
}
parent_num_col <- if ("ParentCount.1" %in% names(counts_all)) "ParentCount.1" else "ParentCount"
to_num <- function(x) suppressWarnings(as.numeric(gsub(",", "", as.character(x))))
if ("Count" %in% names(counts_all)) counts_all$Count <- to_num(counts_all$Count)
counts_all$ParentCount <- to_num(counts_all[[parent_num_col]])
if (identical(parent_num_col, "ParentCount.1")) counts_all$ParentCount.1 <- NULL
counts_all$PercentParent <- with(counts_all,
                                 ifelse(is.na(ParentCount) | ParentCount == 0, NA_real_, (Count / ParentCount) * 100)
)

# 8) Wide matrices + save (unchanged)
.to_wide <- function(df, value_col) {
  if (!nrow(df)) return(as.data.frame(matrix(numeric(0), 0, 0)))
  out <- df %>%
    dplyr::mutate(sampleName = if ("sampleName" %in% names(.)) sampleName else name) %>%
    dplyr::select(sampleName, subset, !!sym(value_col)) %>%
    tidyr::pivot_wider(names_from=sampleName, values_from=!!sym(value_col)) %>%
    tibble::column_to_rownames("subset")
  as.data.frame(out)
}
pctParent    <- .to_wide(counts_all, "PercentParent")
parentCounts <- .to_wide(counts_all, "ParentCount")
popCounts    <- .to_wide(counts_all, "Count")
allPopCounts <- popCounts

counts <- counts_all
invisible(try(save(counts, file=raw_out), silent=TRUE))

design_T1_nonctl <- try(dplyr::filter(design, !control, timePoint=="T1"), silent=TRUE)
if (inherits(design_T1_nonctl,"try-error")) design_T1_nonctl <- design

Signatures <- data.frame(
  subset=c("CD8Teff/CentralMemory",
           "CD8Teff/CentralMemory/CD39- and CRTH2-",
           "CD8Teff/CentralMemory/CD39- and CRTH2-/CCR4+"),
  path  =c(root_path, parent_path, child_path),
  stringsAsFactors=FALSE
)
uniqueSignatures <- Signatures[!duplicated(Signatures$subset), , drop=FALSE]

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
invisible(try(save(matrices, file=proc_out), silent=TRUE))

cat("\n[MINI-IMPACD] Done.\n- RAW:      ", raw_out,
    "\n- PROCESSED:", proc_out, "\n")
