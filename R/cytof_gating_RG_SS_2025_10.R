# =========================
# GATING CORE (DROP-IN)
# =========================

getGatingSet = function(design) {
  gs = list()
  message("Setting up gating sets for each batch...")
  for (batch_ in unique(design$batch)) {
    samples_ = dplyr::filter(design, batch == batch_)
    message(paste0("batch: ", batch_, " samples: ", nrow(samples_)))
    flowSet = read.flowSet(samples_$transformedFcs, truncate_max_range = FALSE)
    gs[[as.character(batch_)]] = GatingSet(flowSet)
  }
  gs
}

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

# ---------- RA/cellType/parent-aware resolver ----------
.pick_node_idx <- function(nm, parent_path, gateList, prev_idx = NA_integer_) {
  cand <- which(gateList$node == nm)
  if (length(cand) == 0) return(NA_integer_)
  if (length(cand) == 1) return(cand)
  
  cellType_ <- ifelse(grepl("CD4", parent_path, fixed = TRUE), "CD4",
                      ifelse(grepl("CD8", parent_path, fixed = TRUE), "CD8", NA))
  RA_ <- ifelse(grepl("RA+-", parent_path, fixed = TRUE), "RA+-",
                ifelse(grepl("RA+", parent_path, fixed = TRUE) && !grepl("RA+-", parent_path, fixed = TRUE), "RA+", NA))
  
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

# --- helpers for gate lookup/naming ---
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

# --- negative builder (handles single and compound negatives) ---
.make_negative_gate <- function(gs, gates, neg_label, parent) {
  stopifnot(inherits(gs, "GatingSet"))
  
  # Children currently under this parent
  kids <- flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")
  kids <- unique(as.character(kids))
  
  # local normalizer (no regex in guards)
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
  
  # find a child whose stored label corresponds to target label (accept last-seg/suffix)
  find_child_hit <- function(target_lbl) {
    target <- norm(target_lbl)
    hit <- which(kids_norm == target)
    if (!length(hit)) hit <- which(tolower(kids_norm) == tolower(target))
    if (!length(hit)) {
      lastseg <- vapply(strsplit(kids_norm, "/", fixed = TRUE), function(v) v[length(v)], "")
      hit <- which(lastseg == target | tolower(lastseg) == tolower(target))
    }
    if (!length(hit)) {
      suff <- paste0("/", target)
      hit <- which(endsWith(kids_norm, suff))
    }
    hit
  }
  refresh_kids <- function() {
    kids <<- unique(as.character(flowWorkspace::gs_pop_get_children(gs, parent, path = "auto")))
    kids_norm <<- vapply(kids, norm, "", USE.NAMES = FALSE)
  }
  
  # Path 1: simple single-marker negative (e.g., CD39-)
  pos_label <- sub("-$", "+", neg_label)
  hit <- find_child_hit(pos_label)
  if (!length(hit)) {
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
    pos_child <- kids[hit[1]]
    expr_str  <- sprintf("!(`%s`)", pos_child)
    expr_lang <- parse(text = expr_str)[[1]]
    gate_single <- eval(substitute(
      flowWorkspace::booleanFilter(v, filterId = w),
      list(v = expr_lang, w = neg_label)
    ))
    return(.fix_gate_names(gs, gate_single))
  }
  
  # Path 2: compound negatives like "CD14-CD19-"
  base  <- sub("-$", "", neg_label)
  parts <- strsplit(base, "-", fixed = TRUE)[[1]]
  parts <- parts[nzchar(parts)]
  
  if (length(parts) >= 2) {
    pos_children <- character(0)
    for (m in parts) {
      cand <- paste0(m, "+")
      h <- find_child_hit(cand)
      if (!length(h)) {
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
            h <- find_child_hit(cand)
            if (!length(h)) h <- find_child_hit(m)
            added <- TRUE
          }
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
  
  stop(sprintf(
    "Could not synthesize negative gate '%s' under parent '%s'. No suitable positive child found.\nChildren under parent: {%s}",
    neg_label, parent, paste(sort(unique(kids)), collapse = " | ")
  ))
}

# -----------------------------------------------------------
# Build the concrete root path in gs/gates (resolver 'idx' or 'id'), regex-free guards
getRootPathTcells = function(pathToGate, gateList, gates, gs = NULL, resolver = c("idx","id")) {
  resolver <- match.arg(resolver)
  pathToGate = strsplit(pathToGate, "/", fixed = TRUE)[[1]]
  parent = "root"
  prev_idx <- NA_integer_
  
  # --- function-scope helpers (no regex in guards) ---
  .is_simple_negative <- function(lbl) {
    lbl <- trimws(as.character(lbl))
    endsWith(lbl, "-") &&
      !startsWith(lbl, "Q") &&                 # don’t treat quadrant names as negatives
      !grepl(":", lbl, fixed = TRUE) &&        # quadrant names have ":" 
      !grepl(",", lbl, fixed = TRUE)           # quadrant names have ","
  }
  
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
  .canon_ws <- function(s) {
    s <- as.character(s); s[is.na(s)] <- ""; s <- gsub("[[:space:]]+", " ", s); trimws(s)
  }
  .split_or <- function(s) {  # detect unions without regex by canonicalizing whitespace
    s1 <- .canon_ws(s)
    parts <- strsplit(s1, " or ", fixed = TRUE)[[1]]
    if (length(parts) >= 2) trimws(parts) else character(0)
  }
  
  for (i in seq_along(pathToGate)) {
    nodeToAdd = pathToGate[i]
    if (is.null(gs)) { message(nodeToAdd) }
    
    # ---- UNION HANDLER (regex-free detection) ----
    if (!is.null(gs)) {
      branches <- .split_or(nodeToAdd)
      if (length(branches) >= 2) {
        # Prefer direct union gate if it exists in gates (avoids boolean reference-node issues)
        # direct_union <- tryCatch(.get_gate_by_id(gates, nodeToAdd), error = function(e) NULL)
        # 
        # if (!is.null(direct_union)) {
        #   # direct_union is a per-sample list after normalization; inspect first element
        #   du0 <- direct_union
        #   if (is.list(du0)) du0 <- du0[[1]]
        #   
        #   # If union is boolean-based, it may reference branch nodes (Q1/Q2) by name.
        #   if (inherits(du0, "booleanFilter")) {
        #     for (lbl0 in branches) {
        #       lbl <- trimws(lbl0)
        #       
        #       br_gate <- tryCatch(.get_gate_by_id(gates, lbl), error = function(e) NULL)
        #       if (!is.null(br_gate)) {
        #         br_gate <- .fix_gate_names(gs, br_gate)
        #         add_new_node_workspace(gs, lbl, br_gate, parent)
        #       }
        #     }
        #   }
        #   
        #   direct_union <- .fix_gate_names(gs, direct_union)
        #   parent <- add_new_node_workspace(gs, nodeToAdd, direct_union, parent)
        #   prev_idx <- NA_integer_
        #   next
        # }
        # direct_union <- tryCatch(.get_gate_by_id(gates, nodeToAdd), error = function(e) NULL)
        # 
        # if (!is.null(direct_union)) {
        #   du0 <- direct_union
        #   if (is.list(du0)) du0 <- du0[[1]]
        #   
        #   # Only use direct union if it's NOT boolean/logical-based.
        #   # Many FlowJo unions are logicalFilter (not booleanFilter).
        #   is_boolish <- inherits(du0, "booleanFilter") || inherits(du0, "logicalFilter")
        #   
        #   if (!is_boolish) {
        #     direct_union <- .fix_gate_names(gs, direct_union)
        #     parent <- add_new_node_workspace(gs, nodeToAdd, direct_union, parent)
        #     prev_idx <- NA_integer_
        #     next
        #   }
        #   # if boolish: fall through to the existing union builder below
        # }
        
        
        stored <- character(0)        # STORED child labels to OR
        kept_labels <- character(0)   # textual labels we actually kept
        
        # alias map as above
        alias_map <- c(
          "NonSwitchedMemory"="NSWM","SwitchedMemory"="SWM","PB"="PB+",
          "DN"="DN B","naive"="Naive","Naive"="Naive",
          "CD16neg"="CD16-","CD16pos"="CD16+",
          "CD4SP"="CD4+","CD4CD8DN"="CD4-/CD8-"
        )
        
        # local normalizer + child finder (unchanged)
        .norm <- function(s) {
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
            lastseg <- vapply(strsplit(kids_norm, "/", fixed = TRUE), function(v) v[length(v)], "")
            hit <- which(lastseg == target | tolower(lastseg) == tolower(target))
          }
          if (!length(hit)) {
            suff <- paste0("/", target); hit <- which(endsWith(kids_norm, suff))
          }
          if (length(hit)) kids[hit[1]] else NA_character_
        }
        
        for (j in seq_along(branches)) {
          lbl0 <- trimws(branches[j])
          lbl  <- if (lbl0 %in% names(alias_map)) alias_map[[lbl0]] else lbl0
          
          # per-branch contradiction guard
          if (.is_plusminus_token(lbl)) {
            opp <- if (endsWith(lbl, "+")) sub("\\+$", "-", lbl) else sub("-$", "+", lbl)
            if (.parent_has_token(parent, opp)) next
          } else {
            if (.parent_has_token(parent, paste0(lbl, "+")) ||
                .parent_has_token(parent, paste0(lbl, "-"))) next
          }
          
          if (startsWith(.canon_ws(lbl), "NOT ")) {
            base <- trimws(sub("^NOT\\s+", "", .canon_ws(lbl)))
            base_gate <- .get_gate_by_id(gates, base)
            base_gate <- .fix_gate_names(gs, base_gate)
            add_new_node_workspace(gs, base, base_gate, parent)
            
            base_child <- .find_child(parent, base)
            if (!nzchar(base_child)) stop(sprintf("Union NOT base '%s' not present under parent '%s'.", base, parent))
            
            expr_str  <- sprintf("!(`%s`)", base_child)
            expr_lang <- parse(text = expr_str)[[1]]
            not_gate  <- eval(substitute(
              flowWorkspace::booleanFilter(v, filterId = w),
              list(v = expr_lang, w = paste0("NOT ", base))
            ))
            not_gate  <- .fix_gate_names(gs, not_gate)
            add_new_node_workspace(gs, paste0("NOT ", base), not_gate, parent)
            stored      <- c(stored, paste0("NOT ", base))
            kept_labels <- c(kept_labels, paste0("NOT ", base))
            next
          }
          
          gate_obj <- .get_gate_by_id(gates, lbl)
          gate_obj <- .fix_gate_names(gs, gate_obj)
          
          # add the child node (idempotent)
          add_new_node_workspace(gs, lbl, gate_obj, parent)
          
          # store the SHORT auto-path child label so booleanFilter doesn't choke
          s <- .find_child(parent, lbl)
          if (!nzchar(s)) stop(sprintf("Union branch '%s' not present under parent '%s'.", lbl, parent))
          
          stored      <- c(stored, s)
          kept_labels <- c(kept_labels, lbl)
          
          
        }
        
        if (length(stored) == 0) {                # no valid branches → nothing to add
          prev_idx <- NA_integer_; next
        }
        if (length(stored) == 1) {                # union collapses to single branch
          # It's already been ensured/added above; just don't build a boolean.
          # Descend into that child if present:
          single <- kept_labels[1]
          cand <- if (identical(parent,"root")) paste0("/", single) else paste0(parent, "/", single)
          if (cand %in% flowWorkspace::gs_get_pop_paths(gs, path="full")) {
            parent <- cand; prev_idx <- NA_integer_; next
          }
          # Fallback: add again (idempotent) then descend
          gate_obj <- .get_gate_by_id(gates, single)
          gate_obj <- .fix_gate_names(gs, gate_obj)
          parent <- add_new_node_workspace(gs, single, gate_obj, parent)
          prev_idx <- NA_integer_; next
        }
        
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
    }
    # ---- END UNION HANDLER ----
    
    
    # ---- ALIASES / EXPANDERS (supervised only; non-union) ----
    if (!is.null(gs)) {
      nodeToAdd <- trimws(nodeToAdd)
      
      # Malformed quadrant union -> rewrite to proper union; detect literally
      if (.canon_ws(nodeToAdd) == "CD27+ OR CD62L+") {
        nodeToAdd <- "Q2: 155Gd_CD62L+ , 167Er_CD27+ or Q3: 155Gd_CD62L+ , 167Er_CD27-"
        next
      }
      
      # compartment headers that are already encoded upstream (skip)
      if (nodeToAdd %in% c(
        "CD8Teff","CD4Teff","CD4Treg","Bcells","NKT","NK","pDC","non-PB",
        "EffectorMemory","CentralMemory","TotalMemory","TrueNaive","StemCellMemory","TEMRA"
      )) { prev_idx <- NA_integer_; next }
      
      # simple one-to-one label aliases -> gate IDs in your vocab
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
      if (nodeToAdd %in% names(alias_map)) nodeToAdd <- alias_map[[nodeToAdd]]
      
      # Th label expanders (replace label with first atom; enqueue remaining atoms)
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
        if (length(segs) > 1) pathToGate <- append(pathToGate, segs[-1], after = i)
      }
      
      # E) if this node already exists under parent, descend into it
      cand <- if (identical(parent,"root")) paste0("/", nodeToAdd) else paste0(parent, "/", nodeToAdd)
      if (cand %in% flowWorkspace::gs_get_pop_paths(gs, path="full")) {
        parent   <- cand
        prev_idx <- NA_integer_
        next
      }
    }
    # ---- END ALIASES / EXPANDERS ----
    
    # Resolve the template row to use
    iGate <- .pick_node_idx(nodeToAdd, parent, gateList, prev_idx)
    if (is.na(iGate)) stop(paste0("Could not resolve gate for node '", nodeToAdd, "' under parent '", parent, "'"))
    
    cat("\n[DEP PROBE] parent=", parent,
        " iGate=", iGate,
        " node=", gateList$node[iGate],
        " type=", gateList$type[iGate], "\n", sep="")
    
    # ---------- DEPENDENCIES (before adding this node) ----------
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
            # Normalize aliases for dependencies
            alias_map <- c(
              "NonSwitchedMemory"="NSWM","SwitchedMemory"="SWM","PB"="PB+",
              "DN"="DN B","naive"="Naive","Naive"="Naive",
              "CD16neg"="CD16-","CD16pos"="CD16+",
              "CD4SP"="CD4+","CD4CD8DN"="CD4-/CD8-"
            )
            if (gate_label %in% names(alias_map)) gate_label <- alias_map[[gate_label]]
            
            # ---- GUARD: +/- deps contradictory or already satisfied (no regex) ----
            if (.is_plusminus_token(gate_label)) {
              if (.parent_has_token(parent, gate_label)) next
              opp <- if (endsWith(gate_label, "+")) sub("\\+$", "-", gate_label) else sub("-$", "+", gate_label)
              if (.parent_has_token(parent, opp)) next
            } else {
              # bare dep like "PB": if ancestry already fixed PB+/PB-, skip
              if (.parent_has_token(parent, paste0(gate_label, "+")) ||
                  .parent_has_token(parent, paste0(gate_label, "-"))) next
            }
            
            # --- deps: helpers (not guards) ---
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
                lastseg <- vapply(strsplit(kids_norm, "/", fixed = TRUE), function(v) v[length(v)], "")
                hit <- which(lastseg == target | tolower(lastseg) == tolower(target))
              }
              if (!length(hit)) {
                suff <- paste0("/", target); hit <- which(endsWith(kids_norm, suff))
              }
              if (length(hit)) kids[hit[1]] else NA_character_
            }
            
            # --------- UNION dependency (e.g., "A or B" or with "NOT A") ----------
            dep_branches <- .split_or(gate_label)
            if (length(dep_branches) >= 2) {
              stored <- character(0)        # STORED child labels to OR
              kept_labels <- character(0)   # textual labels we actually kept (after filters)
              
              # alias map (same as elsewhere)
              alias_map <- c(
                "NonSwitchedMemory"="NSWM","SwitchedMemory"="SWM","PB"="PB+",
                "DN"="DN B","naive"="Naive","Naive"="Naive",
                "CD16neg"="CD16-","CD16pos"="CD16+",
                "CD4SP"="CD4+","CD4CD8DN"="CD4-/CD8-"
              )
              
              for (j in seq_along(dep_branches)) {
                lbl0 <- trimws(dep_branches[j])
                lbl  <- if (lbl0 %in% names(alias_map)) alias_map[[lbl0]] else lbl0
                
                # --- per-branch guard against contradictions (PB+ under .../PB-..., etc.)
                if (.is_plusminus_token(lbl)) {
                  opp <- if (endsWith(lbl, "+")) sub("\\+$", "-", lbl) else sub("-$", "+", lbl)
                  if (.parent_has_token(parent, opp)) {
                    # contradictory branch under this parent; drop it from the union
                    next
                  }
                } else {
                  # bare label like "PB": if ancestry already fixed PB+ or PB-, there is nothing to add
                  if (.parent_has_token(parent, paste0(lbl, "+")) ||
                      .parent_has_token(parent, paste0(lbl, "-"))) {
                    next
                  }
                }
                
                if (startsWith(.canon_ws(lbl), "NOT ")) {
                  # normalize "NOT X"
                  base <- trimws(sub("^NOT\\s+", "", .canon_ws(lbl)))
                  base_gate <- .get_gate_by_id(gates, base)
                  base_gate <- .fix_gate_names(gs, base_gate)
                  add_new_node_workspace(gs, base, base_gate, parent)
                  
                  base_child <- .find_child(parent, base)
                  if (!nzchar(base_child)) stop(sprintf("Union dep NOT base '%s' missing under '%s'", base, parent))
                  
                  expr_str  <- sprintf("!(`%s`)", base_child)
                  expr_lang <- parse(text = expr_str)[[1]]
                  not_gate  <- eval(substitute(
                    flowWorkspace::booleanFilter(v, filterId = w),
                    list(v = expr_lang, w = paste0("NOT ", base))
                  ))
                  not_gate  <- .fix_gate_names(gs, not_gate)
                  add_new_node_workspace(gs, paste0("NOT ", base), not_gate, parent)
                  
                  stored      <- c(stored, paste0("NOT ", base))  # we can refer to NOT node by label
                  kept_labels <- c(kept_labels, paste0("NOT ", base))
                  next
                }
                
                # regular positive branch
                gate_obj <- .get_gate_by_id(gates, lbl)
                gate_obj <- .fix_gate_names(gs, gate_obj)
                add_new_node_workspace(gs, lbl, gate_obj, parent)
                
                s <- .find_child(parent, lbl)
                if (!nzchar(s)) stop(sprintf("Union dep branch '%s' missing under '%s'", lbl, parent))
                stored      <- c(stored, s)
                kept_labels <- c(kept_labels, lbl)
              }
              
              # After filtering impossible branches:
              if (length(stored) == 0) {
                # nothing valid to add for this dependency
                next
              }
              if (length(stored) == 1) {
                # dependency resolved to a single valid branch; ensure it exists and move on
                # (we already added it above)
                next
              }
              
              # Build OR of remaining valid branches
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
            
            
            # --------- standalone NOT dependency ----------
            if (startsWith(.canon_ws(gate_label), "NOT ")) {
              base <- trimws(sub("^NOT\\s+", "", .canon_ws(gate_label)))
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
            if (.is_simple_negative(gate_label)) {
              gate_obj <- .make_negative_gate(gs, gates, gate_label, parent)
              add_new_node_workspace(gs, gate_label, gate_obj, parent)
              next
            }
            
            # --------- regular gate by ID ----------
            gate_obj <- .get_gate_by_id(gates, gate_label)
            gate_obj <- .fix_gate_names(gs, gate_obj)
            add_new_node_workspace(gs, gate_label, gate_obj, parent)
            
          } else {
            # resolver == "idx"
            gate_obj <- gates[[idx]]
            add_new_node_workspace(gs, gate_label, gate_obj, parent)
          }
        }
      }
    }
    
    # ---------- MAIN ADD ----------
    idx <- gateList$idx[iGate]
    if (is.null(gs)) {
      parent <- if (parent == "root") paste0("/", nodeToAdd) else paste0(parent, "/", nodeToAdd)
      print(parent)
    } else {
      gate_label <- nodeToAdd
      if (resolver == "id") {
        # Guard contradictions / already-satisfied states at this depth (no regex)
        if (.is_plusminus_token(gate_label)) {
          if (.parent_has_token(parent, gate_label)) { prev_idx <- idx; next }
          opp <- if (endsWith(gate_label, "+")) sub("\\+$", "-", gate_label) else sub("-$", "+", gate_label)
          if (.parent_has_token(parent, opp)) { prev_idx <- idx; next }
        }
        
        # negatives rebuilt parent-aware; otherwise fetch by ID
        if (.is_simple_negative(gate_label)) {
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
    }
    prev_idx <- idx
  }
  
  parent
}

# =========================
# COUNT HELPERS (unchanged)
# =========================

getRawCounts = function(gs, design) {
  population_counts = lapply(unique(design$batch), function(batch_) {
    gs_pop_get_count_fast(gs[[as.character(batch_)]], format = "long")
  })
  counts = dplyr::bind_rows(population_counts)
  counts$PercentParent = counts$Count / counts$ParentCount * 100
  counts$PercentParent[is.na(counts$PercentParent)] = NA
  counts
}

processGatingPaths = function(summary, max_depth = 1) {
  columns = colnames(summary)
  if (!"path" %in% columns) summary$path = summary$Population
  summary$depth = stringr::str_count(summary$path, "/")
  root_path_length = max(summary$depth) - max_depth
  pathing = stringr::str_split(stringr::str_remove(summary$path, '^/'), "/", simplify = TRUE)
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
  summary
}

assignRoot = function(nodes, rootPaths) {
  escaped_rootPaths <- sapply(rootPaths, function(path) {
    path <- stringr::str_replace_all(path, "\\+", "\\\\+")
    path <- stringr::str_replace_all(path, "\\-", "\\\\-")
    path
  })
  nodes <- nodes %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      rootPath = {
        match <- sapply(names(escaped_rootPaths), function(x) {
          stringr::str_detect(path, paste0(escaped_rootPaths[[x]], "(/|$)"))
        })
        if (any(match)) names(escaped_rootPaths)[which(match)[1]] else NA_character_
      },
      pathInCompartment = ifelse(!is.na(rootPath),
                                 stringr::str_remove(path, paste0(escaped_rootPaths[rootPath], "(/|$)")),
                                 NA_character_)
    ) %>% dplyr::ungroup()
  nodes
}

convertToMatrix = function(counts, depths = c(1, 2, 3)) {
  counts = dplyr::filter(counts, depth %in% depths)
  pctParent    = tidyr::spread(dplyr::select(counts, sampleName, PercentParent, subset), key = sampleName, value = PercentParent)
  parentCounts = tidyr::spread(dplyr::select(counts, sampleName, ParentCount,   subset), key = sampleName, value = ParentCount)
  popCounts    = tidyr::spread(dplyr::select(counts, sampleName, Count,         subset), key = sampleName, value = Count)
  rownames(pctParent)    = pctParent$subset;    pctParent    = dplyr::select(pctParent, -subset)
  rownames(parentCounts) = parentCounts$subset; parentCounts = dplyr::select(parentCounts, -subset)
  rownames(popCounts)    = popCounts$subset;    popCounts    = dplyr::select(popCounts, -subset)
  list(pctParent = pctParent, parentCounts = parentCounts, popCounts = popCounts)
}

gateAndSave = function(path_) {
  message(paste0("IMPACD gating all batches for: ", rootPaths$name[path_]))
  
  gs = getGatingSet(design)
  
  for (batch_ in unique(design$batch)) {
    message(paste0("Batch ", batch_,": root"))
    x_ = getRootPathTcells(rootPaths$path[path_], gateListAll, gatesAll[[as.character(batch_)]], gs[[as.character(batch_)]])
    message(paste0("Batch ", batch_,": IMPACD"))
    rootPath = strsplit(rootPaths$path[path_], "/", fixed = TRUE)[[1]]
    
    modifierNodes = dplyr::filter(gateListAll, type == "modifier")
    modifierNodes = dplyr::filter(modifierNodes, !(node %in% rootPath))
    if (any(stringr::str_detect(rootPaths$path[path_], "CD27"))) {
      modifierNodes = dplyr::filter(modifierNodes, node != "CD27+")
    }
    
    modifierGates = gatesAll[[as.character(batch_)]][modifierNodes$idx]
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
        gs[[as.character(batch_)]],
        modifierNodes$node, gatemetadata, modifierGates,
        paste0("/", rootPaths$path[path_]),
        max_depth = 3,
        level1_nodes = modifierNodes$node,
        cellcountCutoff = 0
      )
    }
  }
  
  counts = getRawCounts(gs, design)
  
  fname = stringr::str_replace_all(rootPaths$name[path_], "/", "_")
  dataFileName = paste0(fname, ".Rdata")
  
  save(counts, file = file.path(rawCountsDir, dataFileName))
  
  counts = merge(counts, design, by.x = "name", by.y = "fcsName")
  colnames(counts)[colnames(counts) == "name"] = "fcsName"
  counts = dplyr::filter(counts, control == FALSE)
  
  nodes = data.frame(path = unique(counts$Population))
  nodes = processGatingPaths(nodes, max_depth = 3)
  nodes = assignRoot(nodes, rootPaths$path[path_])
  nodes$pathInCompartment = stringr::str_remove(nodes$pathInCompartment, "^/")
  
  nodes$subset = paste(rootPaths$name[path_], nodes$pathInCompartment, sep = "/")
  nodes$subset = stringr::str_remove(nodes$subset, "/$")
  nodes$subset[is.na(nodes$rootPath)] = NA
  
  counts = merge(counts, nodes, by.x = "Population", by.y = "path")
  
  matrices = convertToMatrix(dplyr::filter(counts, !is.na(subset)), depths = c(0, 1, 2, 3))
  matrices[["nodes"]]  = nodes
  matrices[["design"]] = design
  
  save(matrices, file = file.path(processedCountsDir, dataFileName))
  
  "Done"
}

gateSupervisedSignatures = function(gs, design, signatures, gateListAll, gatesAll) {
  uniqueSignatures = unique(signatures$path)
  message(paste0("Gating ", length(uniqueSignatures), " unique signatures across all batches."))
  for (signature_ in uniqueSignatures) {
    message(signature_)
    for (batch_ in unique(design$batch)) {
      x_ = getRootPathTcells(signature_, gateListAll, gatesAll[[as.character(batch_)]], gs[[as.character(batch_)]], resolver = "idx")
    }
  }
  for (batch_ in unique(design$batch)) recompute(gs[[as.character(batch_)]])
  counts = getRawCounts(gs, design)
  counts
}
