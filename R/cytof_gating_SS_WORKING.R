# cytof_gating_SS_WORKING.R
# "Yesterday-working" supervised-signature gating core.
# Keeps [DEP PROBE] prints and avoids broad refactors.

suppressPackageStartupMessages({
  library(dplyr)
  library(flowCore)
  library(flowWorkspace)
})

getGatingSet <- function(design) {
  gs <- list()
  message("Setting up gating sets for each batch...")
  for (batch_ in unique(design$batch)) {
    samples_ <- dplyr::filter(design, batch == batch_)
    message(paste0("batch: ", batch_, " samples: ", nrow(samples_)))
    flowSet <- read.flowSet(samples_$transformedFcs, truncate_max_range = FALSE)
    gs[[as.character(batch_)]] <- GatingSet(flowSet)
  }
  gs
}

add_new_node_workspace <- function(gs, node, gate, parent) {
  nodeToAdd <- if (identical(parent, "root")) paste0("/", node) else paste0(parent, "/", node)
  existingNodes <- flowWorkspace::gs_get_pop_paths(gs, path = "full")
  if (nodeToAdd %in% existingNodes) return(nodeToAdd)

  # normalize gate list to match sample order in GatingSet
  samps <- flowWorkspace::sampleNames(gs)
  cat("[add_node] parent=", parent, " node=", node, " n_samps=", length(samps), "\n", sep="")
  cat("[add_node] first names(gate): ", paste(head(names(gate)), collapse=", "), "\n", sep="")

  if (!is.list(gate)) gate <- rep(list(gate), length(samps))
  names(gate) <- samps
  gate <- gate[samps]

  # parent must exist (early fail with context)
  if (!(parent %in% existingNodes)) {
    stop(sprintf(
      "Parent '%s' not found in GatingSet. First nodes: %s",
      parent, paste(utils::head(existingNodes, 10), collapse = " | ")
    ))
  }

  flowWorkspace::gs_pop_add(gs, gate, parent = parent)
  nodeToAdd
}

# ---- helpers ----
.get_gate_by_id <- function(gates, label) {
  k <- which(vapply(gates, function(g) {
    tryCatch(identical(flowCore::identifier(g), label), error = function(e) FALSE)
  }, logical(1)))
  if (length(k) == 0) stop(sprintf("Gate with identifier '%s' not found in this batch.", label))
  gates[[k[1]]]
}

.fix_gate_names <- function(gs, gate_obj) {
  samps <- flowWorkspace::sampleNames(gs)
  if (!is.list(gate_obj)) gate_obj <- rep(list(gate_obj), length(samps))
  names(gate_obj) <- samps
  gate_obj[samps]
}

# RA/cellType/parent-aware resolver (gateList row index)
.pick_node_idx <- function(nm, parent_path, gateList, prev_idx = NA_integer_) {
  cand <- which(gateList$node == nm)
  if (length(cand) == 0) return(NA_integer_)
  if (length(cand) == 1) return(cand)

  cellType_ <- ifelse(grepl("CD4", parent_path, fixed = TRUE), "CD4",
                      ifelse(grepl("CD8", parent_path, fixed = TRUE), "CD8", NA))
  RA_ <- ifelse(grepl("RA+-", parent_path, fixed = TRUE), "RA+-",
                ifelse(grepl("RA+", parent_path, fixed = TRUE) &&
                         !grepl("RA+-", parent_path, fixed = TRUE), "RA+", NA))

  if (!is.na(cellType_)) cand <- cand[gateList$cellType[cand] == cellType_]
  if (length(cand) == 1) return(cand)

  if (!is.na(RA_)) cand <- cand[gateList$RA[cand] == RA_]
  if (length(cand) == 1) return(cand)

  if (!is.na(prev_idx)) {
    dep_hits <- vapply(cand, function(i) {
      di <- gateList$dependsOn[[i]]
      if (is.null(di)) return(FALSE)
      if (is.character(di)) return(FALSE)
      prev_idx %in% unlist(di, use.names = FALSE)
    }, logical(1))
    if (any(dep_hits)) return(cand[which(dep_hits)[1]])
  }

  # last resort: first
  cand[1]
}

# Build the concrete root path in gs using either "idx" or "id"
getRootPathTcells <- function(pathToGate, gateList, gates, gs = NULL, resolver = c("idx","id")) {
  resolver <- match.arg(resolver)
  pathToGate <- strsplit(pathToGate, "/", fixed = TRUE)[[1]]
  parent <- "root"
  prev_idx <- NA_integer_

  .canon_ws <- function(s) {
    s <- as.character(s); s[is.na(s)] <- ""
    s <- gsub(intToUtf8(160),  " ", s, fixed = TRUE)  # NBSP
    s <- gsub(intToUtf8(8239), " ", s, fixed = TRUE)  # narrow NBSP
    s <- gsub(intToUtf8(8722), "-", s, fixed = TRUE)  # unicode minus
    s <- gsub("[[:space:]]+", " ", s)
    trimws(s)
  }
  .split_or <- function(s) {
    s1 <- .canon_ws(s)
    parts <- strsplit(s1, " or ", fixed = TRUE)[[1]]
    if (length(parts) >= 2) trimws(parts) else character(0)
  }
  .is_simple_negative <- function(lbl) {
    lbl <- trimws(as.character(lbl))
    endsWith(lbl, "-") &&
      !startsWith(lbl, "Q") &&
      !grepl(":", lbl, fixed = TRUE) &&
      !grepl(",", lbl, fixed = TRUE)
  }

  for (i in seq_along(pathToGate)) {
    nodeToAdd <- pathToGate[i]
    if (is.null(gs)) message(nodeToAdd)

    # ---- UNION HANDLER ----
    if (!is.null(gs)) {
      branches <- .split_or(nodeToAdd)
      if (length(branches) >= 2) {

        # Prefer direct union gate if present. If union is booleanFilter, add branches first.
        direct_union <- tryCatch(.get_gate_by_id(gates, nodeToAdd), error = function(e) NULL)
        if (!is.null(direct_union)) {

          du0 <- direct_union
          if (is.list(du0)) du0 <- du0[[1]]
          is_boolish <- inherits(du0, "booleanFilter") || inherits(du0, "logicalFilter")

          if (is_boolish) {
            for (lbl0 in branches) {
              lbl <- trimws(lbl0)

              # handle "NOT X" branch
              if (startsWith(.canon_ws(lbl), "NOT ")) {
                base <- trimws(sub("NOT ", "", .canon_ws(lbl), fixed = TRUE))
                base_gate <- tryCatch(.get_gate_by_id(gates, base), error = function(e) NULL)
                if (!is.null(base_gate)) {
                  base_gate <- .fix_gate_names(gs, base_gate)
                  add_new_node_workspace(gs, base, base_gate, parent)
                }
                next
              }

              br_gate <- tryCatch(.get_gate_by_id(gates, lbl), error = function(e) NULL)
              if (!is.null(br_gate)) {
                br_gate <- .fix_gate_names(gs, br_gate)
                add_new_node_workspace(gs, lbl, br_gate, parent)
              }
            }
          }

          direct_union <- .fix_gate_names(gs, direct_union)
          parent <- add_new_node_workspace(gs, nodeToAdd, direct_union, parent)
          prev_idx <- NA_integer_
          next
        }

        # Fallback: build boolean union from branch populations (uses stored pop labels)
        kids <- unique(as.character(flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")))
        if (length(kids) == 0) stop(sprintf("No children under parent '%s' while building union '%s'", parent, nodeToAdd))

        # normalize for lookup
        norm <- function(s) .canon_ws(s)
        kids_norm <- vapply(kids, norm, "", USE.NAMES = FALSE)

        stored <- character(0)
        for (lbl0 in branches) {
          lbl <- trimws(lbl0)
          target <- norm(lbl)

          hit <- which(kids_norm == target)
          if (!length(hit)) {
            lastseg <- vapply(strsplit(kids_norm, "/", fixed = TRUE), function(v) v[length(v)], "")
            hit <- which(lastseg == target)
          }
          if (!length(hit)) {
            # if not present, attempt to add it directly, then refresh
            br_gate <- tryCatch(.get_gate_by_id(gates, lbl), error = function(e) NULL)
            if (!is.null(br_gate)) {
              br_gate <- .fix_gate_names(gs, br_gate)
              add_new_node_workspace(gs, lbl, br_gate, parent)
              kids <- unique(as.character(flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")))
              kids_norm <- vapply(kids, norm, "", USE.NAMES = FALSE)
              hit <- which(kids_norm == target)
            }
          }
          if (!length(hit)) stop(sprintf("Union branch '%s' not present under parent '%s'", lbl, parent))
          stored <- c(stored, kids[hit[1]])
        }

        if (length(stored) == 1) {
          # union collapses; descend
          cand <- if (identical(parent, "root")) paste0("/", branches[1]) else paste0(parent, "/", branches[1])
          if (cand %in% flowWorkspace::gs_get_pop_paths(gs, path = "full")) {
            parent <- cand
            prev_idx <- NA_integer_
            next
          }
        }

        expr_str  <- paste(sprintf("`%s`", stored), collapse = " | ")
        expr_lang <- parse(text = expr_str)[[1]]
        union_gate <- eval(substitute(
          flowWorkspace::booleanFilter(v, filterId = w),
          list(v = expr_lang, w = nodeToAdd)
        ))
        union_gate <- .fix_gate_names(gs, union_gate)
        parent <- add_new_node_workspace(gs, nodeToAdd, union_gate, parent)
        prev_idx <- NA_integer_
        next
      }
    }
    # ---- END UNION HANDLER ----

    # Resolve gateList row for this node under this parent
    iGate <- .pick_node_idx(nodeToAdd, parent, gateList, prev_idx)
    if (is.na(iGate)) stop(paste0("Could not resolve gate for node '", nodeToAdd, "' under parent '", parent, "'"))

    cat("\n[DEP PROBE] parent=", parent, " iGate=", iGate, " node=", gateList$node[iGate],
        " type=", gateList$type[iGate], "\n", sep="")

    # add dependencies first
    additionalGates <- unlist(gateList$dependsOn[iGate])
    if (length(additionalGates) >= 1 && !all(is.na(additionalGates))) {
      for (k in seq_along(additionalGates)) {
        dep_row <- NA_integer_
        if (is.character(additionalGates[k])) {
          dep_row <- .pick_node_idx(additionalGates[k], parent, gateList, prev_idx)
        } else {
          dep_row <- as.integer(additionalGates[k])
        }
        if (is.na(dep_row)) next

        dep_label <- gateList$node[dep_row]
        dep_gate_idx <- gateList$idx[dep_row]

        if (!is.null(gs)) {
          if (resolver == "id") {
            gate_obj <- tryCatch(.get_gate_by_id(gates, dep_label), error = function(e) NULL)
            if (!is.null(gate_obj)) {
              gate_obj <- .fix_gate_names(gs, gate_obj)
              add_new_node_workspace(gs, dep_label, gate_obj, parent)
            } else if (.is_simple_negative(dep_label)) {
              # only synthesize if truly missing (rare in this pipeline)
              stop(sprintf("Missing negative gate '%s' in gatesAll; add it upstream.", dep_label))
            } else {
              stop(sprintf("Gate with identifier '%s' not found in this batch.", dep_label))
            }
          } else {
            add_new_node_workspace(gs, dep_label, gates[[dep_gate_idx]], parent)
          }
        }
      }
    }

    # main add
    idx <- gateList$idx[iGate]
    if (is.null(gs)) {
      parent <- if (parent == "root") paste0("/", nodeToAdd) else paste0(parent, "/", nodeToAdd)
      print(parent)
    } else {
      if (resolver == "id") {
        gate_obj <- tryCatch(.get_gate_by_id(gates, nodeToAdd), error = function(e) NULL)
        if (is.null(gate_obj) && .is_simple_negative(nodeToAdd)) {
          stop(sprintf("Missing negative gate '%s' in gatesAll; add it upstream.", nodeToAdd))
        }
        if (is.null(gate_obj)) stop(sprintf("Gate with identifier '%s' not found in this batch.", nodeToAdd))
        gate_obj <- .fix_gate_names(gs, gate_obj)
      } else {
        gate_obj <- gates[[idx]]
      }
      parent <- add_new_node_workspace(gs, nodeToAdd, gate_obj, parent)
    }
    prev_idx <- idx
  }

  parent
}

getRawCounts <- function(gs, design) {
  population_counts <- lapply(unique(design$batch), function(batch_) {
    gs_pop_get_count_fast(gs[[as.character(batch_)]], format = "long")
  })
  counts <- dplyr::bind_rows(population_counts)
  counts$PercentParent <- counts$Count / counts$ParentCount * 100
  counts$PercentParent[is.na(counts$PercentParent)] <- NA
  counts
}

gateSupervisedSignatures <- function(gs, design, signatures, gateListAll, gatesAll) {
  uniqueSignatures <- unique(signatures$path)
  message(paste0("Gating ", length(uniqueSignatures), " unique signatures across all batches."))

  for (signature_ in uniqueSignatures) {
    message(signature_)
    for (batch_ in unique(design$batch)) {
      getRootPathTcells(
        signature_,
        gateListAll,
        gatesAll[[as.character(batch_)]],
        gs[[as.character(batch_)]],
        resolver = "idx"
      )
    }
  }

  for (batch_ in unique(design$batch)) recompute(gs[[as.character(batch_)]])
  getRawCounts(gs, design)
}
