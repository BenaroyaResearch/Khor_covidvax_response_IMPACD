getGatingSet = function(design) {
  gs = list()
  print("Setting up gating sets for each batch...")
  for (batch_ in unique(design$batch)) {
    samples_ = dplyr::filter(design, batch == batch_)
    print(paste0("batch: ", batch_, " samples: ", nrow(samples_)))
    flowSet = read.flowSet(samples_$transformedFcs, truncate_max_range = FALSE)
    gs[[batch_]] = GatingSet(flowSet)
  }
  return(gs)
}

# add_new_node_workspace = function(gs, node, gate, parent) {
#   nodeToAdd <- if (parent == "root") paste0("/", node) else paste0(parent, "/", node)
#   existingNodes = gs_get_pop_paths(gs, path = "full")
#   if (nodeToAdd %in% existingNodes) return(nodeToAdd)
#   gs_pop_add(gs, gate, parent = parent)
#   return(nodeToAdd)
# }

add_new_node_workspace <- function(gs, node, gate, parent) {
  nodeToAdd <- if (identical(parent, "root")) paste0("/", node) else paste0(parent, "/", node)
  existingNodes <- flowWorkspace::gs_get_pop_paths(gs, path = "full")
  if (nodeToAdd %in% existingNodes) return(nodeToAdd)
  
  # ---- DEBUG + normalize gate list names to match the GatingSet ----
  samps <- flowWorkspace::sampleNames(gs)
  cat("[add_node] parent=", parent, " node=", node, " n_samps=", length(samps), "\n", sep="")
  cat("[add_node] first names(gate): ", paste(head(names(gate)), collapse=", "), "\n", sep="")
  
  if (!is.list(gate)) gate <- rep(list(gate), length(samps))
  names(gate) <- samps
  gate <- gate[samps]
  
  # Parent must exist
  if (!(parent %in% existingNodes)) {
    stop(sprintf("Parent '%s' not found in GatingSet. First nodes: %s",
                 parent, paste(utils::head(existingNodes, 10), collapse=" | ")))
  }
  
  flowWorkspace::gs_pop_add(gs, gate, parent = parent)
  nodeToAdd
}


# ---------- NEW: RA/cellType/parent-aware resolver ----------
.pick_node_idx <- function(nm, parent_path, gateList, prev_idx = NA_integer_) {
  cand <- which(gateList$node == nm)
  if (length(cand) == 0) return(NA_integer_)
  if (length(cand) == 1) return(cand)
  
  cellType_ <- ifelse(str_detect(parent_path, "CD4"), "CD4",
                      ifelse(str_detect(parent_path, "CD8"), "CD8", NA))
  RA_ <- ifelse(str_detect(parent_path, "RA\\+-"), "RA+-",
                ifelse(str_detect(parent_path, "RA\\+(?!-)"), "RA+", NA))
  
  if (!is.na(cellType_)) cand <- cand[gateList$cellType[cand] == cellType_]
  if (length(cand) == 1) return(cand)
  
  if (!is.na(RA_))       cand <- cand[gateList$RA[cand] == RA_]
  if (length(cand) == 1) return(cand)
  
  if (!is.na(prev_idx)) {
    dep_hits <- vapply(cand, function(i) {
      di <- gateList$dependsOn[[i]]
      if (is.null(di)) return(FALSE)
      if (is.character(di)) return(FALSE)
      prev_idx %in% unlist(di, use.names = FALSE)
    }, logical(1))
    if (sum(dep_hits) >= 1) return(cand[which(dep_hits)][1])
  }
  
  ph <- which(gateList$parent[cand] == parent_path)
  if (length(ph) >= 1) return(cand[ph[1]])
  
  cand[1]
}
# ----------------------------------------------------------- for supervised signatures, only

# --- helper: make a per-sample gate list named like the gs (GatingSet) ---
.get_gate_by_id <- function(gates, label) {
  k <- which(vapply(gates, function(g)
    tryCatch(identical(flowCore::identifier(g), label), error = function(e) FALSE),
    logical(1)))
  if (length(k) == 0) stop(sprintf("Gate with identifier '%s' not found in this batch.", label))
  gates[[k[1]]]
}

.fix_gate_names <- function(gs, gate_obj) {
  samps <- flowWorkspace::sampleNames(gs)
  if (!is.list(gate_obj)) gate_obj <- rep(list(gate_obj), length(samps))
  names(gate_obj) <- samps
  gate_obj[samps]
}

.make_negative_gate <- function(gs, gates, neg_label, parent) {
  stopifnot(inherits(gs, "GatingSet"))
  
  # Children currently under this parent
  kids <- flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")
  kids <- unique(as.character(kids))
  
  # local normalizer (scoped to this function)
  norm <- function(s) {
    s <- as.character(s)
    s <- gsub(intToUtf8(160),  " ", s, fixed = TRUE)  # NBSP
    s <- gsub(intToUtf8(8239), " ", s, fixed = TRUE)  # NNBSP
    s <- gsub(intToUtf8(8722), "-", s, fixed = TRUE)  # Unicode minus
    s <- gsub("[[:cntrl:]]+", " ", s)
    s <- gsub("[[:space:]]+", " ", s)
    trimws(s)
  }
  kids_norm <- vapply(kids, norm, "", USE.NAMES = FALSE)
  
  # Utility: find a child whose stored label corresponds to target label (e.g., "CD39+")
  find_child_hit <- function(target_lbl) {
    target <- norm(target_lbl)
    hit <- which(kids_norm == target)
    if (!length(hit)) hit <- which(tolower(kids_norm) == tolower(target))
    if (!length(hit)) {
      lastseg <- vapply(strsplit(kids_norm, "/"), function(v) v[length(v)], "")
      hit <- which(lastseg == target | tolower(lastseg) == tolower(target))
    }
    if (!length(hit)) hit <- which(endsWith(kids_norm, paste0("/", target)))
    hit
  }
  # Utility: refresh kids after adding gates
  refresh_kids <- function() {
    kids <<- unique(as.character(flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")))
    kids_norm <<- vapply(kids, norm, "", USE.NAMES = FALSE)
  }
  
  # ---------- Path 1: simple single-marker negative, try mate "X+" or bare "X" ----------
  pos_label <- sub("-$", "+", neg_label)        # e.g., "CD39-" -> "CD39+"
  hit <- find_child_hit(pos_label)
  if (!length(hit)) {
    # try to add the positive by ID, then refresh and look again
    pos_ok <- tryCatch({ .get_gate_by_id(gates, pos_label); TRUE }, error = function(e) FALSE)
    if (pos_ok) {
      pos_gate <- .get_gate_by_id(gates, pos_label)
      pos_gate <- .fix_gate_names(gs, pos_gate)
      add_new_node_workspace(gs, pos_label, pos_gate, parent)
      refresh_kids()
      hit <- find_child_hit(pos_label)
    }
  }
  if (!length(hit)) {
    # try bare mate "X" (some vocabularies use bare)
    pos_alt <- sub("\\+$", "", pos_label)
    hit <- find_child_hit(pos_alt)
    if (!length(hit)) {
      pos_ok2 <- tryCatch({ .get_gate_by_id(gates, pos_alt); TRUE }, error = function(e) FALSE)
      if (pos_ok2) {
        pos_gate <- .get_gate_by_id(gates, pos_alt)
        pos_gate <- .fix_gate_names(gs, pos_gate)
        add_new_node_workspace(gs, pos_alt, pos_gate, parent)
        refresh_kids()
        hit <- find_child_hit(pos_alt)
      }
    }
  }
  if (length(hit)) {
    # single-child complement: !(that exact stored child)
    pos_child <- kids[hit[1]]
    expr_str  <- sprintf("!(`%s`)", pos_child)
    expr_lang <- parse(text = expr_str)[[1]]
    gate_single <- eval(substitute(
      flowWorkspace::booleanFilter(v, filterId = w),
      list(v = expr_lang, w = neg_label)
    ))
    return(.fix_gate_names(gs, gate_single))
  }
  
  # ---------- Path 2: compound negative like "CD14-CD19-" -> NOT (CD14+ OR CD19+) ----------
  base <- sub("-$", "", neg_label)                         # drop trailing '-'
  parts <- strsplit(base, "-", fixed = TRUE)[[1]]          # e.g., c("CD14","CD19")
  parts <- parts[nzchar(parts)]
  
  if (length(parts) >= 2) {
    pos_children <- character(0)
    for (m in parts) {
      cand <- paste0(m, "+")
      h <- find_child_hit(cand)
      if (!length(h)) {
        # try to add this positive by ID (first with +, then bare)
        added <- FALSE
        pos_try1 <- tryCatch({ .get_gate_by_id(gates, cand) }, error = function(e) NULL)
        if (!is.null(pos_try1)) {
          pos_gate <- .fix_gate_names(gs, pos_try1)
          add_new_node_workspace(gs, cand, pos_gate, parent)
          refresh_kids()
          h <- find_child_hit(cand); added <- TRUE
        }
        if (!length(h)) {
          pos_try2 <- tryCatch({ .get_gate_by_id(gates, m) }, error = function(e) NULL)
          if (!is.null(pos_try2)) {
            pos_gate <- .fix_gate_names(gs, pos_try2)
            add_new_node_workspace(gs, m, pos_gate, parent)
            refresh_kids()
            # look for either m+ or bare m
            h <- find_child_hit(cand)
            if (!length(h)) h <- find_child_hit(m)
            added <- TRUE
          }
        }
        if (!length(h) && !added) {
          # leave it; we'll error if none found at the end
        }
      }
      if (length(h)) pos_children <- c(pos_children, kids[h[1]])
    }
    pos_children <- unique(pos_children)
    if (length(pos_children) > 0) {
      inner <- paste(sprintf("`%s`", pos_children), collapse = " | ")
      expr_str  <- sprintf("!(%s)", inner)
      expr_lang <- parse(text = expr_str)[[1]]
      gate_single <- eval(substitute(
        flowWorkspace::booleanFilter(v, filterId = w),
        list(v = expr_lang, w = neg_label)
      ))
      return(.fix_gate_names(gs, gate_single))
    }
  }
  
  # ---------- Give up with a precise diagnostic ----------
  stop(sprintf(
    "Could not synthesize negative gate '%s' under parent '%s'. No suitable positive child found.\nChildren under parent: {%s}",
    neg_label, parent, paste(sort(unique(kids)), collapse = " | ")
  ))
}

# -----------------------------------------------------------for supervised signatures, only
# Build the concrete root path in gs/gates, using resolver to avoid RA mixups
getRootPathTcells = function(pathToGate, gateList, gates, gs = NULL, resolver = c("idx","id")) {
  resolver <- match.arg(resolver)
 pathToGate = str_split(pathToGate, "/")[[1]]
  parent = "root"
  prev_idx <- NA_integer_
  # --- define once, function-scope (no regex) ---
  .parent_has_token <- function(parent_lbl, token){
    p <- gsub("^/+|/+$", "", as.character(parent_lbl))
    if (!nzchar(p)) return(FALSE)
    segs <- strsplit(p, "/", fixed = TRUE)[[1]]
    any(segs == token)
  }
  .is_plusminus_token <- function(lbl){
    lbl <- as.character(lbl)
    endsWith(lbl, "+") || endsWith(lbl, "-") ||
      endsWith(lbl, " low+") || endsWith(lbl, " low-")
  }
  
  for (i in seq_along(pathToGate)) {
    nodeToAdd = pathToGate[i]
    if (is.null(gs)) { message(nodeToAdd) }
    
    # ---- UNION HANDLER (supervised) ----
    if (!is.null(gs) && grepl("\\s+or\\s+", nodeToAdd)) {
      # Split branches, e.g. "Q1: ... or Q2: ..." OR "CD14+ or CD19+" OR "NOT CD14+ or CD19+"
      branches <- strsplit(nodeToAdd, "\\s+or\\s+", perl = TRUE)[[1]]
      branches <- trimws(branches)
      
      stored <- character(length(branches))  # the exact child labels to use in the boolean
      
      # local normalizer for matching children
      .norm <- function(s) {
        s <- as.character(s)
        s <- gsub(intToUtf8(160),  " ", s, fixed = TRUE)
        s <- gsub(intToUtf8(8239), " ", s, fixed = TRUE)
        s <- gsub(intToUtf8(8722), "-", s, fixed = TRUE)
        s <- gsub("[[:cntrl:]]+", " ", s)
        s <- gsub("[[:space:]]+", " ", s)
        trimws(s)
      }
      .find_child <- function(parent, target_lbl) {
        kids <- flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")
        kids <- unique(as.character(kids))
        kids_norm <- vapply(kids, .norm, "", USE.NAMES = FALSE)
        target <- .norm(target_lbl)
        hit <- which(kids_norm == target)
        if (!length(hit)) hit <- which(tolower(kids_norm) == tolower(target))
        if (!length(hit)) {
          lastseg <- vapply(strsplit(kids_norm, "/"), function(v) v[length(v)], "")
          hit <- which(lastseg == target | tolower(lastseg) == tolower(target))
        }
        if (!length(hit)) hit <- which(endsWith(kids_norm, paste0("/", target)))
        if (length(hit)) kids[hit[1]] else NA_character_
      }
      
      # Ensure each branch exists under this parent and capture the STORED child label
      for (j in seq_along(branches)) {
        lbl <- trimws(branches[j])
        
        if (grepl("^NOT\\s+", lbl)) {
          base <- sub("^NOT\\s+", "", lbl)
          
          # Ensure BASE exists under current parent (by ID)
          base_gate <- .get_gate_by_id(gates, base)
          base_gate <- .fix_gate_names(gs, base_gate)
          add_new_node_workspace(gs, base, base_gate, parent)
          
          # Find stored child for BASE under this parent
          base_child <- .find_child(parent, base)
          if (!nzchar(base_child)) {
            stop(sprintf("Union NOT base '%s' not present under parent '%s'.", base, parent))
          }
          
          # Build NOT using the stored child label, add it under its own label `lbl`
          expr_str  <- sprintf("!(`%s`)", base_child)
          expr_lang <- parse(text = expr_str)[[1]]
          not_gate  <- eval(substitute(
            flowWorkspace::booleanFilter(v, filterId = w),
            list(v = expr_lang, w = lbl)
          ))
          not_gate  <- .fix_gate_names(gs, not_gate)
          add_new_node_workspace(gs, lbl, not_gate, parent)
          
          # We can now refer to this NOT child by its own label in the union
          stored[j] <- lbl
          next
        }
        
        # Regular positive branch
        gate_obj <- .get_gate_by_id(gates, lbl)
        gate_obj <- .fix_gate_names(gs, gate_obj)
        add_new_node_workspace(gs, lbl, gate_obj, parent)
        
        # Map lbl -> stored child label under this parent
        s <- .find_child(parent, lbl)
        if (!nzchar(s)) {
          stop(sprintf("Union branch '%s' not present under parent '%s'.", lbl, parent))
        }
        stored[j] <- s
      }
      
      # Optional: quick diag to confirm mapping
      # kids_now <- flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")
      # cat("[UNION MAP] parent=", parent, " stored=", paste(stored, collapse=" | "), "\n", sep="")
      
      # Build union with STORED labels
      expr_str   <- paste(sprintf("`%s`", stored), collapse = " | ")
      expr_lang  <- parse(text = expr_str)[[1]]
      union_gate <- eval(substitute(
        flowWorkspace::booleanFilter(v, filterId = w),
        list(v = expr_lang, w = nodeToAdd)
      ))
      union_gate <- .fix_gate_names(gs, union_gate)
      parent <- add_new_node_workspace(gs, nodeToAdd, union_gate, parent)
      prev_idx <- NA_integer_
      next
    }
    # ---- END UNION HANDLER ----
   
    
      # ---- ALIAS FOR SUPERVISED SIMPLE LABELS (non-union) ----
    # ---- ALIAS / NO-OP COMPARTMENTS (supervised only) ----
    # ---- ALIASES / EXPANDERS (supervised only; non-union) ----
    if (!is.null(gs)) {
      nodeToAdd <- trimws(nodeToAdd)
      
      # A) fix malformed quadrant unions so the UNION handler can catch them next loop
      if (grepl("^CD27\\+\\s+OR\\s+CD62L\\+$", nodeToAdd, perl=TRUE)) {
        nodeToAdd <- "Q2: 155Gd_CD62L+ , 167Er_CD27+ or Q3: 155Gd_CD62L+ , 167Er_CD27-"
        # let the UNION handler handle it on next iteration
        next
      }
      
      # B) compartment headers that are already encoded upstream (skip)
      if (nodeToAdd %in% c(
        "CD8Teff","CD4Teff","CD4Treg","Bcells","NKT","NK","pDC","non-PB",
        "EffectorMemory","CentralMemory","TotalMemory","TrueNaive","StemCellMemory","TEMRA"
      )) {
        prev_idx <- NA_integer_
        next
      }
      
      # C) simple one-to-one label aliases -> gate IDs in your vocab
      alias_map <- c(
        "NonSwitchedMemory" = "NSWM",
        "SwitchedMemory"    = "SWM",
        "PB"                = "PB+",
        "DN"                = "DN B",
        "naive"             = "Naive",
        "Naive"             = "Naive",
        "CD16neg"           = "CD16-",
        "CD16pos"           = "CD16+",
        "CD4SP"             = "CD4+",
        "CD4CD8DN"          = "CD4-/CD8-"
      )
      if (nodeToAdd %in% names(alias_map)) {
        nodeToAdd <- alias_map[[nodeToAdd]]
      }
      
      # D) Th label expanders (replace label with first atom; enqueue remaining atoms)
      th_expand <- function(lbl) switch(lbl,
                                        "Th1"    = c("CXCR3+", "CCR6-"),
                                        "Th17"   = c("CXCR3-", "CCR6+"),
                                        "Th2"    = c("CXCR3-", "CCR6-", "CCR4+"),
                                        "Th1_17" = c("CXCR3+", "CCR6+"),
                                        NULL
      )
      segs <- th_expand(nodeToAdd)
      if (!is.null(segs)) {
        nodeToAdd <- segs[1]
        if (length(segs) > 1) {
          pathToGate <- append(pathToGate, segs[-1], after = i)  # insert immediately after
        }
      }
      
      # E) if this node already exists under parent, just descend into it
      cand <- if (identical(parent,"root")) paste0("/", nodeToAdd) else paste0(parent, "/", nodeToAdd)
      if (cand %in% flowWorkspace::gs_get_pop_paths(gs, path="full")) {
        parent   <- cand        # <<< add this line
        prev_idx <- NA_integer_
        next
      }
      
    }
    # ---- END ALIASES / EXPANDERS ----
     
      # proceed with your existing resolver
  
    iGate <- .pick_node_idx(nodeToAdd, parent, gateList, prev_idx)
    if (is.na(iGate)) {
      stop(paste0("Could not resolve gate for node '", nodeToAdd, "' under parent '", parent, "'"))
    }
    cat("\n[DEP PROBE] parent=", parent,
        " iGate=", iGate,
        " node=", gateList$node[iGate],
        " type=", gateList$type[iGate], "\n", sep="")
    
    # add declared dependencies first
    additionalGates = unlist(gateList$dependsOn[iGate])
    if (length(additionalGates) > 1 | !(any(is.na(additionalGates)))) {
      for (k in seq_along(additionalGates)) {
        if (is.character(additionalGates[k])) {
          idx <- .pick_node_idx(additionalGates[k], parent, gateList, prev_idx)
        } else {
          idx <- gateList$idx[additionalGates[k]]
        }
        if (is.null(gs)) {
          print(paste0("Extra node: ", gateList$node[idx]))
        } else {
          gate_label <- gateList$node[idx]
          
          if (resolver == "id") {
            # ---- SHORT-CIRCUIT: skip impossible or already-satisfied +/- deps at this depth ----
            # if (grepl("^(.*?)(\\s*low)?[\\+\\-]$", gate_label)) {
            #   # If parent already has *the same* state token, dep is satisfied here
            #   if (.parent_has_token(parent, gate_label)) {
            #     next
            #   }
            #   # If parent has the *opposite* state (e.g., PB- parent while dep asks PB+),
            #   # we cannot realize PB+ under this parent: skip to avoid invalid references.
            #   opp <- if (endsWith(gate_label, "+")) sub("\\+$", "-", gate_label) else sub("-$", "+", gate_label)
            #   if (.parent_has_token(parent, opp)) {
            #     next
            #   }
            # }
            if (.is_plusminus_token(gate_label)) {
              if (.parent_has_token(parent, gate_label)) next
              opp <- if (endsWith(gate_label, "+")) sub("\\+$", "-", gate_label) else sub("-$", "+", gate_label)
              if (.parent_has_token(parent, opp)) next
            } else {
              # bare-label guard (handles things like "PB" before aliasing catches everything)
              if (.parent_has_token(parent, paste0(gate_label, "+")) ||
                  .parent_has_token(parent, paste0(gate_label, "-"))) {
                next
              }
            }
            
            # --- helpers local to this block ---
            .norm <- function(s){
              s <- as.character(s)
              s <- gsub(intToUtf8(160),  " ", s, fixed = TRUE)
              s <- gsub(intToUtf8(8239), " ", s, fixed = TRUE)
              s <- gsub(intToUtf8(8722), "-", s, fixed = TRUE)
              s <- gsub("[[:cntrl:]]+", " ", s)
              s <- gsub("[[:space:]]+", " ", s)
              trimws(s)
            }
            .find_child <- function(parent_lbl, target_lbl){
              kids <- flowWorkspace::gs_pop_get_children(gs, parent_lbl, path = "auto")
              kids <- unique(as.character(kids))
              kids_norm <- vapply(kids, .norm, "", USE.NAMES = FALSE)
              target <- .norm(target_lbl)
              hit <- which(kids_norm == target)
              if (!length(hit)) hit <- which(tolower(kids_norm) == tolower(target))
              if (!length(hit)) {
                lastseg <- vapply(strsplit(kids_norm, "/"), function(v) v[length(v)], "")
                hit <- which(lastseg == target | tolower(lastseg) == tolower(target))
              }
              if (!length(hit)) hit <- which(endsWith(kids_norm, paste0("/", target)))
              if (length(hit)) kids[hit[1]] else NA_character_
            }
            
            # --------- UNION dependency (e.g., "A or B" or with "NOT A") ----------
            if (grepl("\\s+or\\s+", gate_label)) {
              branches <- strsplit(gate_label, "\\s+or\\s+", perl = TRUE)[[1]]
              branches <- trimws(branches)
              stored <- character(length(branches))
              
              for (j in seq_along(branches)) {
                lbl <- trimws(branches[j])
                
                if (grepl("^NOT\\s+", lbl)) {
                  base <- sub("^NOT\\s+", "", lbl)
                  base_gate <- .get_gate_by_id(gates, base)
                  base_gate <- .fix_gate_names(gs, base_gate)
                  add_new_node_workspace(gs, base, base_gate, parent)
                  
                  base_child <- .find_child(parent, base)
                  if (!nzchar(base_child)) stop(sprintf("Union dep NOT base '%s' missing under '%s'", base, parent))
                  
                  expr_str  <- sprintf("!(`%s`)", base_child)
                  expr_lang <- parse(text = expr_str)[[1]]
                  not_gate  <- eval(substitute(
                    flowWorkspace::booleanFilter(v, filterId = w),
                    list(v = expr_lang, w = lbl)
                  ))
                  not_gate  <- .fix_gate_names(gs, not_gate)
                  add_new_node_workspace(gs, lbl, not_gate, parent)
                  
                  stored[j] <- lbl
                  next
                }
                
                # regular positive branch
                gate_obj <- .get_gate_by_id(gates, lbl)
                gate_obj <- .fix_gate_names(gs, gate_obj)
                add_new_node_workspace(gs, lbl, gate_obj, parent)
                
                s <- .find_child(parent, lbl)
                if (!nzchar(s)) stop(sprintf("Union dep branch '%s' missing under '%s'", lbl, parent))
                stored[j] <- s
              }
              
              expr_str   <- paste(sprintf("`%s`", stored), collapse = " | ")
              expr_lang  <- parse(text = expr_str)[[1]]
              union_gate <- eval(substitute(
                flowWorkspace::booleanFilter(v, filterId = w),
                list(v = expr_lang, w = gate_label)
              ))
              union_gate <- .fix_gate_names(gs, union_gate)
              add_new_node_workspace(gs, gate_label, union_gate, parent)
              next
            }
            
            # --------- standalone NOT dependency (e.g., "NOT A") ----------
            if (grepl("^NOT\\s+", gate_label)) {
              base <- sub("^NOT\\s+", "", gate_label)
              base_gate <- .get_gate_by_id(gates, base)
              base_gate <- .fix_gate_names(gs, base_gate)
              add_new_node_workspace(gs, base, base_gate, parent)
              
              base_child <- .find_child(parent, base)
              if (!nzchar(base_child)) stop(sprintf("Dep NOT base '%s' missing under '%s'", base, parent))
              
              expr_str  <- sprintf("!(`%s`)", base_child)
              expr_lang <- parse(text = expr_str)[[1]]
              not_gate  <- eval(substitute(
                flowWorkspace::booleanFilter(v, filterId = w),
                list(v = expr_lang, w = gate_label)
              ))
              not_gate  <- .fix_gate_names(gs, not_gate)
              add_new_node_workspace(gs, gate_label, not_gate, parent)
              next
            }
            
            # --------- negative dependency (always rebuild parent-aware) ----------
            if (grepl("-$", gate_label)) {
              gate_obj <- .make_negative_gate(gs, gates, gate_label, parent)
              add_new_node_workspace(gs, gate_label, gate_obj, parent)
              next
            }
            
            # --------- regular gate by ID ----------
            gate_obj <- .get_gate_by_id(gates, gate_label)
            gate_obj <- .fix_gate_names(gs, gate_obj)
            add_new_node_workspace(gs, gate_label, gate_obj, parent)
            
          } else {
            # resolver == "idx" path unchanged
            gate_obj <- gates[[idx]]
            add_new_node_workspace(gs, gate_label, gate_obj, parent)
          }
        }
        
      }
    }
    
    idx <- gateList$idx[iGate]
    if (is.null(gs)) {
      parent <- if (parent == "root") paste0("/", nodeToAdd) else paste0(parent, "/", nodeToAdd)
      print(parent)
    } else {
      # ----------------------------------------------------------- for supervised signatures, only
      gate_label <- nodeToAdd
      if (resolver == "id") {
      
        # ---- SHORT-CIRCUIT for main add (same rationale as deps) ----
        # if (grepl("^(.*?)(\\s*low)?[\\+\\-]$", gate_label)) {
        #   if (.parent_has_token(parent, gate_label)) {
        #     prev_idx <- idx
        #     next
        #   }
        #   opp <- if (endsWith(gate_label, "+")) sub("\\+$", "-", gate_label) else sub("-$", "+", gate_label)
        #   if (.parent_has_token(parent, opp)) {
        #     prev_idx <- idx
        #     next
        #   }
        if (.is_plusminus_token(gate_label)) {
          if (.parent_has_token(parent, gate_label)) { prev_idx <- idx; next }
          opp <- if (endsWith(gate_label, "+")) sub("\\+$", "-", gate_label) else sub("-$", "+", gate_label)
          if (.parent_has_token(parent, opp)) { prev_idx <- idx; next }
        }
        
        
        if (grepl("-$", gate_label)) {
          # Always rebuild negatives with the exact child label present under this parent
          gate_obj <- .make_negative_gate(gs, gates, gate_label, parent)
        } else {
          gate_obj <- try(.get_gate_by_id(gates, gate_label), silent = TRUE)
          if (inherits(gate_obj, "try-error")) {
            stop(sprintf("Gate with identifier '%s' not found in this batch.", gate_label))
          }
          gate_obj <- .fix_gate_names(gs, gate_obj)
        }
        
      } else {
        gate_obj <- gates[[idx]]
      }
      
      parent <- add_new_node_workspace(gs, gate_label, gate_obj, parent)
      # -----------------------------------------------------------for supervised signatures, only
    }
    prev_idx <- idx
  }
  return(parent)
}

getRawCounts = function(gs, design) {
  population_counts = lapply(unique(design$batch), function(batch_) {
    gs_pop_get_count_fast(gs[[batch_]], format = "long")
  })
  counts = bind_rows(population_counts)
  counts$PercentParent = counts$Count / counts$ParentCount * 100
  counts$PercentParent[is.na(counts$PercentParent)] = NA
  return(counts)
}

processGatingPaths = function(summary, max_depth = 1) {
  columns = colnames(summary)
  if (!"path" %in% columns) summary$path = summary$Population
  summary$depth = str_count(summary$path, "/")
  root_path_length = max(summary$depth) - max_depth
  pathing = str_split(str_remove(summary$path, '^/'), "/", simplify = TRUE)
  summary$terminal_node = pathing[cbind(1:nrow(pathing), summary$depth)]
  summary$depth = summary$depth - root_path_length
  if (max_depth == 1) return(summary)
  max_modifiers = max_depth - 1
  for (i_modifier in 1:max_modifiers) {
    column_name = paste0("modifier_", i_modifier)
    summary[[column_name]] = ""
    idx = which(summary$depth > i_modifier)
    summary[idx, column_name] = pathing[cbind(idx, root_path_length + i_modifier)]
  }
  return(summary)
}

assignRoot = function(nodes, rootPaths) {
  escaped_rootPaths <- sapply(rootPaths, function(path) {
    path <- str_replace_all(path, "\\+", "\\\\+")
    path <- str_replace_all(path, "\\-", "\\\\-")
    return(path)
  })
  nodes <- nodes %>%
    rowwise() %>%
    mutate(
      rootPath = {
        match <- sapply(names(escaped_rootPaths), function(x) {
          str_detect(path, paste0(escaped_rootPaths[[x]], "(/|$)"))
        })
        if (any(match)) names(escaped_rootPaths)[which(match)[1]] else NA
      },
      pathInCompartment = ifelse(!is.na(rootPath),
                                 str_remove(path, paste0(escaped_rootPaths[rootPath], "(/|$)")),
                                 NA)
    ) %>% ungroup()
  return(nodes)
}

convertToMatrix = function(counts, depths = c(1, 2, 3)) {
  counts = dplyr::filter(counts, depth %in% depths)
  pctParent    = spread(dplyr::select(counts, sampleName, PercentParent, subset), key = sampleName, value = PercentParent)
  parentCounts = spread(dplyr::select(counts, sampleName, ParentCount,   subset), key = sampleName, value = ParentCount)
  popCounts    = spread(dplyr::select(counts, sampleName, Count,         subset), key = sampleName, value = Count)
  rownames(pctParent)    = pctParent$subset;    pctParent    = dplyr::select(pctParent, -subset)
  rownames(parentCounts) = parentCounts$subset; parentCounts = dplyr::select(parentCounts, -subset)
  rownames(popCounts)    = popCounts$subset;    popCounts    = dplyr::select(popCounts, -subset)
  return(list(pctParent = pctParent, parentCounts = parentCounts, popCounts = popCounts))
}

gateAndSave = function(path_) {
  print(paste0("IMPACD gating all batches for: ", rootPaths$name[path_]) )
  
  gs = getGatingSet(design)
  
  for (batch_ in unique(design$batch)) {
    print(paste0("Batch ", batch_,": root"))
    x_ = getRootPathTcells(rootPaths$path[path_], gateListAll, gatesAll[[batch_]], gs[[batch_]])
    
    print(paste0("Batch ", batch_,": IMPACD"))
    rootPath = str_split(rootPaths$path[path_], "/")[[1]]
    
    # assemble modifiers for this batch
    modifierNodes = dplyr::filter(gateListAll, type == "modifier")
    modifierNodes = dplyr::filter(modifierNodes, !(node %in% rootPath))
    if (any(str_detect(rootPaths$path[path_], "CD27"))) {
      modifierNodes = dplyr::filter(modifierNodes, node != "CD27+")
    }
    
    modifierGates = gatesAll[[batch_]][modifierNodes$idx]
    names(modifierGates) = modifierNodes$node
    
    gatemetadata = data.frame(
      name = modifierNodes$node,
      gate_type = "2D",
      marker1 = NA,
      marker2 = NA,
      original_gate_position = NA,
      logical_gate = FALSE,
      transformed_gate_position = NA
    )
    
    # -------- NEW: prune invalid/missing modifier gates for this batch --------
    ok <- vapply(modifierGates, function(g) !is.null(g) && inherits(g, "filter"), logical(1))
    if (any(!ok)) {
      dropped <- modifierNodes$name[!ok]
      message("Dropping ", sum(!ok), " invalid modifier gate(s) in batch ", batch_, ": ",
              paste(dropped, collapse = ", "))
      modifierNodes <- modifierNodes[ok, , drop = FALSE]
      modifierGates <- modifierGates[ok]
      gatemetadata  <- gatemetadata[ok, , drop = FALSE]
    }
    
    if (length(modifierGates) == 0L) {
      message("No valid modifier gates for batch ", batch_, " — skipping level2Gating for this batch.")
    } else {
      level2_paths = level2Gating(
        gs[[batch_]],
        modifierNodes$node, gatemetadata, modifierGates,
        paste0("/", rootPaths$path[path_]),
        max_depth = 3,
        level1_nodes = modifierNodes$node,
        cellcountCutoff = 0
      )
    }
    # -------------------------------------------------------------------------
  }
  
  # counts and save as before
  counts = getRawCounts(gs, design)
  
  # underscore file name (keep '/' inside matrices for subsets)
  fname = str_replace_all(rootPaths$name[path_], "/", "_")
  dataFileName = paste0(fname, ".Rdata")
  
  # raw counts
  save(counts, file = file.path(rawCountsDir, dataFileName))
  
  # combine with design and build matrices
  counts = merge(counts, design, by.x = "name", by.y = "fcsName")
  colnames(counts)[colnames(counts) == "name"] = "fcsName"
  counts = dplyr::filter(counts, control == FALSE)
  
  nodes = data.frame(path = unique(counts$Population))
  nodes = processGatingPaths(nodes, max_depth = 3)
  nodes = assignRoot(nodes, rootPaths$path[path_])
  nodes$pathInCompartment = str_remove(nodes$pathInCompartment, "^/")
  
  nodes$subset = paste(rootPaths$name[path_], nodes$pathInCompartment, sep = "/")
  nodes$subset = str_remove(nodes$subset, "/$")
  nodes$subset[is.na(nodes$rootPath)] = NA
  
  counts = merge(counts, nodes, by.x = "Population", by.y = "path")
  
  matrices = convertToMatrix(dplyr::filter(counts, !is.na(subset)), depths = c(0, 1, 2, 3))
  matrices[["nodes"]]  = nodes
  matrices[["design"]] = design
  
  # processed counts
  save(matrices, file = file.path(processedCountsDir, dataFileName))
  
  return("Done")
}

gateSupervisedSignatures = function(gs, design, signatures, gateListAll, gatesAll) {
  uniqueSignatures = unique(signatures$path)
  print(paste0("Gating ", length(uniqueSignatures), " unique signatures across all batches."))
  for (signature_ in uniqueSignatures) {
    print(signature_)
    for (batch_ in unique(design$batch)) {
      # use ID-based lookup for supervised signatures
      x_ = getRootPathTcells(signature_, gateListAll, gatesAll[[batch_]], gs[[batch_]], resolver = "id")
    }
  }
  for (batch_ in unique(design$batch)) recompute(gs[[batch_]])
  counts = getRawCounts(gs, design)
  return(counts)
}
