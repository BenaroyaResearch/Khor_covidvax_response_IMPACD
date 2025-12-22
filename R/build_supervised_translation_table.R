


suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr); library(tidyr); library(purrr)
})
suppressPackageStartupMessages({ library(flowCore); library(flowWorkspace) })

# -------------------------
# CONFIG (edit these paths)
# -------------------------
tablesDir   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables"           # contains supervised_signatures.csv
resultsDir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/supervised_signatures"
dir.create(file.path(resultsDir, "supervised_signatures"), recursive = TRUE, showWarnings = FALSE)

# OPTIONAL: resolve paths & validate atoms if these exist
rootPaths_rdata   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/cache/impacd_objects/rootPaths_FULL_20251020_162840.Rdata"
gateListAll_rdata <- "/Users/rgomez/Khor_covidvax_response_IMPACD/cache/impacd_objects/gateListAll_20251020_160850.Rdata"

# -------------------------
# LOAD INPUT CSV
# -------------------------
csv_path <- file.path(tablesDir, "supervised_signatures.csv")
stopifnot(file.exists(csv_path))
signatures_raw <- readr::read_csv(csv_path, show_col_types = FALSE)

required_cols <- c("root","nodes","as_percent_of","original_path","name","source","comments","timePoint")
if (!all(required_cols %in% names(signatures_raw))) {
  stop("CSV is missing columns: ", paste(setdiff(required_cols, names(signatures_raw)), collapse = ", "))
}


# -------------------------
# OPTIONAL: LOAD AUX OBJECTS IF PROVIDED
# -------------------------
rootPaths   <- NULL
gateListAll <- NULL

safe_load <- function(fp) {
  if (is.na(fp) || !nzchar(fp)) return(NULL)
  if (!file.exists(fp)) stop("Missing file: ", fp)
  e <- new.env(parent = emptyenv()); load(fp, envir = e); as.list(e)
}

if (!is.na(rootPaths_rdata))   { objs <- safe_load(rootPaths_rdata);   if (!is.null(objs$rootPaths))   rootPaths   <- objs$rootPaths }
if (!is.na(gateListAll_rdata)) { objs <- safe_load(gateListAll_rdata); if (!is.null(objs$gateListAll)) gateListAll <- objs$gateListAll }

# ---- INSERT HERE: load gatesAll (and optionally gateListAll/rootPaths) from your bundle ----
gatesAll_bundle <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data_RG_2025_05/CyTOF/CyTOF_gates.Rdata"

if (!is.na(gatesAll_bundle) && file.exists(gatesAll_bundle)) {
  objs <- safe_load(gatesAll_bundle)
  
  # Only set if not already loaded above
  if (!exists("gatesAll") || is.null(gatesAll)) {
    if (!is.null(objs$gatesAll)) {
      gatesAll <- objs$gatesAll
    } else {
      stop("File exists but did not contain 'gatesAll': ", gatesAll_bundle)
    }
  }
  if (is.null(gateListAll) && !is.null(objs$gateListAll)) gateListAll <- objs$gateListAll
  if (is.null(rootPaths)   && !is.null(objs$rootPaths))   rootPaths   <- objs$rootPaths
}

# -------------------------
# HELPERS (minimal/safe)
# -------------------------
first_chr <- function(x) { if (is.null(x) || length(x) == 0) return(NA_character_); as.character(x)[1] }

strip_isotope <- function(x) { stringr::str_replace_all(x, "\\b\\d{2,3}[A-Za-z]{1,2}[_-]", "") }
canon <- function(x) {
  x <- as.character(x)
  x <- stringr::str_replace_all(x, "[\u2010\u2011\u2012\u2013\u2014\u2212]", "-")
  x <- stringr::str_replace_all(x, "\\s+", " ")
  stringr::str_squish(x)
}
safe_detect <- function(x, pattern) {
  z <- first_chr(x)
  if (is.na(z) || !nzchar(z)) return(FALSE)
  stringr::str_detect(z, pattern)
}
resolve_quadrant <- function(qtxt) {
  qtxt <- canon(first_chr(qtxt))
  if (!safe_detect(qtxt, "^Q[1-4]:")) return(NULL)
  s62 <- if (safe_detect(qtxt, "CD62L\\+")) "+" else "-"
  s27 <- if (safe_detect(qtxt, "CD27\\+"))  "+" else "-"
  list(markers = c(paste0("CD62L", s62), paste0("CD27", s27)))
}
alias_map  <- c("Cd Removal" = "Cd Removal")
# --- REPLACE your apply_alias() with this (vectorized + NA-safe) ---
apply_alias <- function(x) {
  z <- as.character(x)
  z[is.na(z)] <- ""                                   # make NA safe
  z <- stringr::str_replace_all(z, "[\\u00A0\\p{Zs}\\p{Cc}]+", " ")
  z <- stringr::str_squish(z)
  zl <- tolower(z)
  out <- z
  out[!is.na(zl) & zl == "cd removal"] <- "Cd Removal"
  out
}


# -------------------------
# PARSERS
# -------------------------

# --- REPLACE your blankish() with this (vectorized + Unicode-robust) ---
blankish <- function(x) {
  z <- as.character(x)
  z[is.na(z)] <- ""
  # normalize NBSP and other odd whitespace/control chars
  z <- stringr::str_replace_all(z, "[\\u00A0\\p{Zs}\\p{Cc}]+", " ")
  z <- stringr::str_squish(z)
  zl <- tolower(z)
  # TRUE for anything that should be treated as "empty"
  nz <- nzchar(zl)
  out <- !(nz) | zl %in% c("na","n/a","null","none")
  out
}


split_segments <- function(nodes) {
  nodes <- canon(first_chr(nodes))
  if (is.na(nodes) || !nzchar(nodes)) return(character(0))
  segs <- stringr::str_split(nodes, "/", simplify = FALSE)[[1]]
  segs <- segs[!is.na(segs)]
  segs <- segs[nzchar(stringr::str_squish(segs))]
  segs
}
parse_segment <- function(seg) {
  seg <- first_chr(seg)
  if (is.na(seg) || !nzchar(stringr::str_squish(seg))) return(list(type = "empty"))
  seg <- canon(seg)
  if (safe_detect(seg, "\\sand\\s")) {
    parts <- stringr::str_split(seg, "\\sand\\s", simplify = FALSE)[[1]]
    parts <- trimws(parts)
    parts <- parts[nzchar(parts)]
    return(list(type = "union", branches = parts))
  } else {
    return(list(type = "atom", value = seg))
  }
}
expand_branch_atoms <- function(branch) {
  branch <- canon(first_chr(branch))
  if (safe_detect(branch, "^Q[1-4]\\:")) {
    # Quadrant branch: encode CD62L/CD27 signs, then keep any trailing atoms
    q <- resolve_quadrant(branch)
    remain <- stringr::str_split(branch, ":", n = 2, simplify = TRUE)[,2]
    remain <- if (is.na(remain)) "" else trimws(remain)
    trail <- if (safe_detect(remain, "/")) stringr::str_split(remain, "/", simplify = FALSE)[[1]] else character(0)
    if (length(trail)) trail <- trimws(trail)
    # drop explicit CD62L/CD27 from the trail; already encoded via quadrant
    trail <- trail[!safe_detect(trail, "CD62L|CD27")]
    atoms <- canon(strip_isotope(c(q$markers, trail)))
    # CLEANUP: drop empty/NA/"NA" tokens so we never emit .../NA
    atoms <- atoms[!is.na(atoms) & nzchar(atoms) & atoms != "NA"]
    return(atoms)
  } else {
    # Plain path branch: split by '/', normalize
    atoms <- canon(strip_isotope(stringr::str_split(branch, "/", simplify = FALSE)[[1]] |> trimws()))
    # CLEANUP: drop empty/NA/"NA" tokens
    atoms <- atoms[!is.na(atoms) & nzchar(atoms) & atoms != "NA"]
    return(atoms)
  }
}

build_parent_terminal <- function(nodes) {
  segs <- split_segments(nodes)
  if (length(segs) == 0) return(list(parent = character(0), terminal = NULL, union_desc = "none"))
  parsed <- lapply(segs, parse_segment)
  keep   <- vapply(parsed, function(x) x$type != "empty", logical(1))
  parsed <- parsed[keep]; segs <- segs[keep]
  last_seg <- parsed[[length(parsed)]]
  parent_segs <- if (length(parsed) > 1) segs[1:(length(parsed)-1)] else character(0)
  if (identical(last_seg$type, "union")) {
    union_desc <- paste0("OR(", paste0(vapply(last_seg$branches, canon, ""), collapse = " | "), ")")
    list(parent = parent_segs, terminal = list(type = "union", branches = lapply(last_seg$branches, expand_branch_atoms)), union_desc = union_desc)
  } else {
    union_in_parent <- any(safe_detect(parent_segs, "\\sand\\s"))
    udesc <- if (union_in_parent) paste0("PARENT_UNION(", paste(parent_segs[safe_detect(parent_segs, "\\sand\\s")], collapse = " | "), ")") else "none"
    list(parent = parent_segs, terminal = list(type = "atom", value = canon(strip_isotope(last_seg$value))), union_desc = udesc)
  }
}
expand_parent_expr <- function(parent_segs) {
  if (length(parent_segs) == 0) return(list())
  purrr::map(parent_segs, function(seg) {
    p <- parse_segment(seg)
    if (p$type == "union") list(type = "union", branches = lapply(p$branches, expand_branch_atoms))
    else                   list(type = "atom",  value    = canon(strip_isotope(p$value)))
  })
}
render_parent_expr <- function(root_name, parent_expr) {
  if (length(parent_expr) == 0) return(root_name)
  parts <- purrr::map_chr(parent_expr, function(x) {
    if (x$type == "atom") x$value else {
      br <- vapply(x$branches, function(b) paste0(b, collapse = "/"), "")
      paste0("(", paste0(br, collapse = " OR "), ")")
    }
  })
  paste0(root_name, "/", paste0(parts, collapse = "/"))
}

# NA-nodes policy (final)
derive_from_root_when_nodes_na <- function(csv_root, csv_as_percent) {
  csv_root <- first_chr(csv_root)
  csv_as_percent <- canon(first_chr(csv_as_percent))
  root_has_slash <- safe_detect(csv_root, "/")
  
  if (!nzchar(csv_as_percent)) {
    if (root_has_slash) {
      bits <- strsplit(csv_root, "/", fixed = TRUE)[[1]]
      terminal_atom <- tail(bits, 1)
      parent_expr_txt <- paste(bits[-length(bits)], collapse = "/")
      return(list(terminal_atom = terminal_atom, parent_expr_txt = parent_expr_txt, denominator_policy = "parent"))
    } else {
      return(list(terminal_atom = csv_root, parent_expr_txt = "Cd Removal", denominator_policy = "PBMC (Cd Removal)"))
    }
  } else {
    pol <- apply_alias(csv_as_percent)
    den_pol <- if (identical(pol, "Cd Removal")) "PBMC (Cd Removal)" else if (safe_detect(pol, "/")) paste0("path:", pol) else paste0("root:", pol)
    terminal_atom <- if (root_has_slash) tail(strsplit(csv_root, "/", fixed = TRUE)[[1]], 1) else csv_root
    return(list(terminal_atom = terminal_atom, parent_expr_txt = NA_character_, denominator_policy = den_pol))
  }
}

choose_denominator <- function(csv_as, default_parent_path) {
  csv_as <- canon(first_chr(csv_as))
  if (blankish(csv_as)) return(list(policy = "parent", parent_path = default_parent_path, note = ""))
  csv_as <- apply_alias(csv_as)
  if (identical(csv_as, "Cd Removal")) return(list(policy = "PBMC (Cd Removal)", parent_path = "Cd Removal", note = "percent of all PBMCs"))
  if (safe_detect(csv_as, "/"))        return(list(policy = paste0("path:", csv_as), parent_path = csv_as, note = "as_percent_of is a path"))
  list(policy = paste0("root:", csv_as), parent_path = csv_as, note = "as_percent_of is a root name")
}
validate_atoms <- function(atoms, gate_nodes) {
  if (is.null(gate_nodes)) return(list(missing = character(0)))
  list(missing = unique(atoms[!atoms %in% gate_nodes]))
}

# -------------------------
# MAIN TRANSLATION
# -------------------------
gate_nodes <- if (!is.null(gateListAll)) unique(as.character(gateListAll$node)) else NULL

out <- signatures_raw %>%
  mutate(
    csv_root       = as.character(root),
    csv_nodes      = as.character(nodes),
    csv_as_percent = as.character(as_percent_of),
    timePoint_csv  = as.character(timePoint),
    timePoint_use  = "T1"  # force T1
  ) %>%
  mutate(
    # length-1 check for nodes
    has_nodes      = map_lgl(csv_nodes, function(x){ z <- first_chr(x); !(is.na(z) | blankish(z)) }),
    parsed         = map(csv_nodes, function(x){ z <- first_chr(x); if (is.na(z) | blankish(z)) NULL else build_parent_terminal(z) }),
    parent_expr_ls = map(parsed, function(x){ if (is.null(x)) list() else expand_parent_expr(x$parent) }),
    terminal_info  = map(parsed, function(x){ if (is.null(x)) NULL else x$terminal }),
    union_logic    = map_chr(parsed, function(x){ if (is.null(x)) "none" else x$union_desc }),
    na_deriv       = pmap(list(csv_root, csv_as_percent, has_nodes), function(r, ap, hn) if (isTRUE(hn)) NULL else derive_from_root_when_nodes_na(r, ap)),
    terminal_atom  = pmap_chr(list(terminal_info, na_deriv), function(ti, nd) {
      if (!is.null(ti)) {
        if (identical(ti$type, "atom")) return(ti$value)
        br <- vapply(ti$branches, function(b) paste0(b, collapse = "/"), ""); return(paste0("UNION{", paste0(br, collapse = " | "), "}"))
      } else if (!is.null(nd)) return(as.character(nd$terminal_atom)) else NA_character_
    }),
    parent_expr_txt = pmap_chr(
      list(csv_root, parent_expr_ls, na_deriv, has_nodes),
      function(r, pels, nd, hn) {
        if (isTRUE(hn)) {
          # nodes present
          if (length(pels) == 0) {
            # no parent segments -> parent is the root
            return(r)
          } else {
            return(render_parent_expr(r, pels))
          }
        } else {
          # nodes = NA -> use the NA-derivation (root/as_percent_of policy)
          return(nd$parent_expr_txt)
        }
      }
    ),
    
    prelim_policy   = ifelse(has_nodes, "parent", map_chr(na_deriv, function(x) if (is.null(x)) "parent" else x$denominator_policy))
  ) %>%
  mutate(
    denom_list = pmap(list(prelim_policy, csv_as_percent, parent_expr_txt), function(pp, ap, pet){
      if (pp == "parent") choose_denominator(ap, pet) else {
        if (pp == "PBMC (Cd Removal)") return(list(policy = pp, parent_path = "Cd Removal", note = "percent of all PBMCs"))
        if (stringr::str_starts(pp, "path:")) return(list(policy = pp, parent_path = sub("^path:", "", pp), note = "as_percent_of is a path"))
        if (stringr::str_starts(pp, "root:")) return(list(policy = pp, parent_path = sub("^root:", "", pp), note = "as_percent_of is a root name"))
        list(policy = pp, parent_path = NA_character_, note = "")
      }
    }),
    denominator_policy   = map_chr(denom_list, "policy"),
    parent_path_selected = map_chr(denom_list, "parent_path"),
    denom_note           = map_chr(denom_list, "note")
  ) %>%
  mutate(
    parent_atoms_all  = map2(parent_expr_ls, has_nodes, function(expr, hn) {
      if (!hn || length(expr) == 0) return(character(0))
      unlist(lapply(expr, function(x) if (x$type == "atom") x$value else unlist(x$branches)))
    }),
    terminal_atoms_all = map2(terminal_info, has_nodes, function(ti, hn) {
      if (!hn || is.null(ti)) return(character(0))
      if (identical(ti$type, "atom")) return(ti$value) else unique(unlist(ti$branches))
    }),
    all_atoms          = map2(parent_atoms_all, terminal_atoms_all, ~ unique(c(.x, .y))),
    missing_atoms      = map_chr(all_atoms, ~ {
      if (is.null(gate_nodes) || length(.x) == 0) "" else paste0(setdiff(.x, gate_nodes), collapse = "; ")
    })
  ) %>%
  dplyr::mutate(
    root_path = if (!is.null(rootPaths)) vapply(csv_root, function(rn){
      idx <- which(as.character(rootPaths$name) == rn)
      if (length(idx) == 1) as.character(rootPaths$path[idx]) else NA_character_
    }, "") else NA_character_,
    
    parent_path_resolved = dplyr::case_when(
      # Use parent (vectorized, no scalar if)
      denominator_policy == "parent" &
        !is.na(root_path) &
        !is.na(parent_expr_txt) &
        nzchar(parent_expr_txt) ~ dplyr::coalesce(
          # A) parent_expr == root  -> just the root_path
          dplyr::if_else(parent_expr_txt == csv_root, root_path, NA_character_),
          # B) parent_expr starts with "root/" -> append the tail after the root
          dplyr::if_else(
            stringr::str_starts(parent_expr_txt, paste0(csv_root, "/")),
            paste0(
              root_path,
              substring(parent_expr_txt, nchar(paste0(csv_root, "/")))
            ),
            NA_character_
          )
        ),
      
      # PBMC / explicit path / explicit root-name policies
      denominator_policy == "PBMC (Cd Removal)" ~ "Cd Removal",
      
      stringr::str_starts(denominator_policy, "path:") ~ parent_path_selected,
      
      stringr::str_starts(denominator_policy, "root:") & !is.null(rootPaths) ~ {
        rn <- sub("^root:", "", denominator_policy)
        vapply(rn, function(z){
          idx <- which(as.character(rootPaths$name) == z)
          if (length(idx) == 1) as.character(rootPaths$path[idx]) else NA_character_
        }, "")
      },
      
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(
    status = dplyr::case_when(
      denominator_policy == "parent" & is.na(parent_path_resolved)                  ~ "unresolved_parent_path",
      stringr::str_starts(denominator_policy, "root:") & is.na(parent_path_resolved)~ "unresolved_denominator_root",
      nzchar(missing_atoms)                                                         ~ "missing_atoms",
      TRUE                                                                          ~ "ok"
    ),
    notes = paste(
      ifelse(union_logic != "none", paste0("[", union_logic, "]"), ""),
      ifelse(denom_note  != "",    paste0("[", denom_note,  "]"), ""),
      sep = " "
    ) %>% stringr::str_squish()
  ) %>%
  transmute(
    csv_root, csv_nodes, csv_as_percent, original_path, name, source, comments,
    timePoint_csv, timePoint_use,
    normalized_nodes = map_chr(csv_nodes, function(x) canon(strip_isotope(first_chr(x)))),
    terminal_atom,
    parent_expr = parent_expr_txt,
    parent_path_resolved,
    union_logic,
    needs_new_negatives = NA_character_,
    missing_atoms,
    denominator_policy,
    root_data_object = csv_root,
    status,
    notes
  )

# -------------------------
# WRITE OUTPUT
# -------------------------
out_path <- file.path(resultsDir, "supervised_signatures", "translation_table.csv")
readr::write_csv(out, out_path)
message("Wrote translation table: ", out_path)



### minimal negative gate builder --------------------------------------------------------- 20 Oct 2025 --------------------

### minimal negative gate builder --------------------------------------------------------- 20 Oct 2025 --------------------

suppressPackageStartupMessages({ library(stringr); library(dplyr) })

# ---- INPUTS assumed in env ----
# gateListAll : data.frame with at least columns 'node', 'type', 'dependsOn' (list-column OK)
# gatesAll    : list of length = nBatches; each [[i]] is a list of filters
# out         : your translation table (from Step 1), with 'normalized_nodes' (or use csv_nodes)

# ---- helpers ----
canon_lbl <- function(x) {
  x <- as.character(x)
  x <- str_replace_all(x, "[\u00A0\\p{Zs}\\p{Cc}]+", " ")
  str_squish(x)
}

# extract ALL atom labels from a nodes string (split on '/', drop blanks)
atoms_from_nodes <- function(nodes) {
  nodes <- canon_lbl(nodes)
  if (is.na(nodes) || !nzchar(nodes)) return(character(0))
  segs <- unlist(str_split(nodes, "/"))
  segs <- canon_lbl(segs)
  segs[nzchar(segs)]
}

# find all needed negatives in your translation table
needed_negatives <- {
  nodes_vec <- if ("normalized_nodes" %in% names(out)) out$normalized_nodes else out$csv_nodes
  atoms <- unlist(lapply(nodes_vec, atoms_from_nodes))
  # keep tokens ending with '-' (e.g., CD39-, CRTH2-, CD38 low-, CD161-)
  negs <- unique(canon_lbl(atoms[str_detect(atoms, "-$")]))
  # don't try to build things like "NOT Q2: ..." here
  negs[!str_detect(negs, "^NOT\\s|^Q[1-4]:")]
}

# map a negative label -> positive mate candidates
pos_candidates <- function(neg) {
  # "CD38 low-" -> "CD38 low+"
  if (str_detect(neg, "\\slow-$")) {
    return(c(str_replace(neg, "\\slow-$", " low+")))
  }
  # plain "MARKER-" -> MARKER+ then MARKER (bare)
  c(str_replace(neg, "-$", "+"),
    str_replace(neg, "-$", ""))
}

# quick lookup in your gate vocabulary
has_gate <- function(lbl) lbl %in% gateListAll$node

# build one boolean gate object for flowWorkspace/openCyto
make_boolean_gate <- function(filter_id, positive_lbl) {
  expr <- paste0("!", positive_lbl)
  # booleanFilter(v, filterId=...) expects a symbol (expr) and filterId
  eval(substitute(booleanFilter(v, filterId = w),
                  list(v = as.symbol(expr), w = filter_id)))
}

# ---- MAIN: create any missing negatives ----
create_missing_negatives <- function(neg_labels) {
  if (length(neg_labels) == 0) {
    message("No negative labels requested.")
    return(invisible(data.frame()))
  }
  
  report <- dplyr::tibble(negative = neg_labels,
                          positive_used = NA_character_,
                          created = FALSE,
                          reason = NA_character_)
  
  for (i in seq_along(neg_labels)) {
    neg <- neg_labels[i]
    if (has_gate(neg)) {
      report$created[i] <- FALSE
      report$reason[i]  <- "already_exists"
      next
    }
    
    pcs <- pos_candidates(neg)
    pos <- pcs[pcs %in% gateListAll$node][1]
    
    if (is.na(pos)) {
      report$reason[i] <- paste0("no_positive_found: tried ", paste(pcs, collapse=" | "))
      next
    }
    
    # build the boolean gate (!pos)
    gate_obj <- try(make_boolean_gate(neg, pos), silent = TRUE)
    if (inherits(gate_obj, "try-error")) {
      report$reason[i] <- paste0("booleanFilter_failed: ", as.character(gate_obj))
      next
    }
    
    # append to every batch
    for (b in seq_along(gatesAll)) {
      gatesAll[[b]][[ length(gatesAll[[b]]) + 1 ]] <- gate_obj
    }
    
    # add metadata row in gateListAll
    new_row <- data.frame(node = neg,
                          idx  = nrow(gateListAll) + 1,
                          dependsOn = NA,   # fill below as list
                          type = "boolean",
                          stringsAsFactors = FALSE)
    
    # rbind (keeping list-column semantics for dependsOn)
    gateListAll <<- dplyr::bind_rows(gateListAll, new_row)
    # set dependsOn to the index of positive gate (or to its label if your downstream expects labels)
    pos_idx <- which(gateListAll$node == pos)[1]
    if (is.null(gateListAll$dependsOn) || length(gateListAll$dependsOn) < nrow(gateListAll)) {
      gateListAll$dependsOn <- as.list(gateListAll$dependsOn)
    }
    gateListAll$dependsOn[[ nrow(gateListAll) ]] <<- pos_idx
    
    report$positive_used[i] <- pos
    report$created[i]       <- TRUE
    report$reason[i]        <- "ok"
  }
  
  report
}
# ------- RUN IT -------
# Negatives to build = every X- we saw in the translation table (including "low-")
negs_to_build <- needed_negatives

msg <- paste0("Will attempt to build ", length(negs_to_build), " negative gates: ",
              paste(head(negs_to_build, 10), collapse=", "),
              if (length(negs_to_build) > 10) " ..." else "")
message(msg)

# Initialize to avoid "object not found" later
neg_build_report <- NULL

# --- PREBUILD NEGATIVES *only* if gatesAll is available ---
if (exists("gatesAll") && !is.null(gatesAll)) {
  neg_build_report <- create_missing_negatives(negs_to_build)
  
  print(neg_build_report %>% count(created, reason))
  neg_build_report %>% dplyr::filter(!created) %>% print(n = 50)
} else {
  message("Skipping negative pre-build: 'gatesAll' not available in this cold run. ",
          "Negatives will be handled during supervised gating IF 'gatesAll' is provided.")
}

# --------------- translation-table cleanup guarded on neg_build_report ---------------
if (!is.null(neg_build_report) && nrow(neg_build_report) > 0) {
  
  # 1) which negatives did we just fix?
  fixed_negs <- neg_build_report %>%
    dplyr::filter(created) %>%
    dplyr::pull(negative) %>%
    unique()
  
  if (length(fixed_negs)) {
    # 2) drop those from missing_atoms (string-safe cleanup)
    drop_pat <- paste0("(^|;\\s*)(",
                       paste(stringr::str_replace_all(fixed_negs, "([+\\-])", "\\\\\\1"), collapse="|"),
                       ")(\\s*;|$)")
    out$missing_atoms <- ifelse(is.na(out$missing_atoms), "", out$missing_atoms)
    repeat {
      new_ma <- stringr::str_trim(stringr::str_replace_all(out$missing_atoms, drop_pat, ";"))
      new_ma <- stringr::str_replace_all(new_ma, "^;|;$|;;+", "") %>% stringr::str_squish()
      if (identical(new_ma, out$missing_atoms)) break
      out$missing_atoms <- new_ma
    }
    
    # 3) recompute status (updated missing_atoms)
    out$status <- dplyr::case_when(
      out$denominator_policy == "parent" & is.na(out$parent_path_resolved)                   ~ "unresolved_parent_path",
      stringr::str_starts(out$denominator_policy, "root:") & is.na(out$parent_path_resolved)~ "unresolved_denominator_root",
      nzchar(out$missing_atoms)                                                              ~ "missing_atoms",
      TRUE                                                                                   ~ "ok"
    )
  }
  
  # 4) re-export the translation table
  out_path <- file.path(resultsDir, "supervised_signatures", "translation_table.csv")
  readr::write_csv(out, out_path)
  message("Rewrote translation table with updated atoms/status: ", out_path)
} else {
  message("No neg_build_report available (or empty); skipping translation-table cleanup for negatives.")
}



suppressPackageStartupMessages({ library(dplyr); library(stringr) })

gate_nodes <- unique(as.character(gateListAll$node))

# remove anything that actually exists now from the missing_atoms column
clean_missing <- function(s) {
  if (is.null(s) || is.na(s) || !nzchar(s)) return("")
  toks <- str_split(s, ";\\s*")[[1]]
  toks <- str_squish(toks)
  toks <- toks[nzchar(toks)]
  keep <- toks[!(toks %in% gate_nodes)]
  paste(keep, collapse = "; ")
}

out$missing_atoms <- vapply(ifelse(is.na(out$missing_atoms), "", out$missing_atoms),
                            clean_missing, "", USE.NAMES = FALSE)

# recompute status (same rules as before, but with refreshed missing_atoms)
out$status <- dplyr::case_when(
  out$denominator_policy == "parent" & is.na(out$parent_path_resolved)                  ~ "unresolved_parent_path",
  stringr::str_starts(out$denominator_policy, "root:") & is.na(out$parent_path_resolved)~ "unresolved_denominator_root",
  nzchar(out$missing_atoms)                                                             ~ "missing_atoms",
  TRUE                                                                                  ~ "ok"
)

# write the refreshed table
out_path <- file.path(resultsDir, "supervised_signatures", "translation_table.csv")
readr::write_csv(out, out_path)
message("Rewrote translation table with refreshed missing_atoms/status: ", out_path)


#### one more hoop to jumpo thru to resolve status == ok #####------------------------------------- 20 oct 2025

suppressPackageStartupMessages({ library(dplyr); library(stringr); library(purrr); library(readr) })

norm <- function(x){
  x <- as.character(x); x[is.na(x)] <- ""
  x <- str_replace_all(x, "[\\u00A0\\p{Zs}\\p{Cc}]+", " ")
  str_squish(x)
}

gate_nodes_norm <- unique(norm(gateListAll$node))

row_is_quadrant <- function(i){
  any(stringr::str_detect(norm(c(out$csv_nodes[i], out$normalized_nodes[i], out$union_logic[i])), "Q[1-4]\\:"))
}

# ---------- 1) Fix bad denominator policies: "root:" (empty) ----------
bad_root <- stringr::str_detect(out$denominator_policy, "^root:\\s*$")
hier_root <- stringr::str_detect(out$csv_root, "/")

out$denominator_policy[ bad_root & hier_root]  <- "parent"              # hierarchical root -> use parent
out$denominator_policy[ bad_root & !hier_root] <- "PBMC (Cd Removal)"   # top-level root -> PBMC

# Recompute parent_path_resolved for rows we just changed (vectorized, no scalar if)
fix_idx <- which(bad_root)
if (length(fix_idx)) {
  rp <- vapply(out$csv_root, function(rn){
    idx <- which(as.character(rootPaths$name) == rn)
    if (length(idx) == 1) as.character(rootPaths$path[idx]) else NA_character_
  }, "")
  out$root_path <- rp
  
  # parent_expr may be NA when parent == root; make it root name for 'parent' rows
  out$parent_expr[fix_idx] <- ifelse(out$denominator_policy[fix_idx] == "parent" & !is.na(out$csv_root[fix_idx]),
                                     out$csv_root[fix_idx],
                                     out$parent_expr[fix_idx])
  
  out$parent_path_resolved <- dplyr::case_when(
    out$denominator_policy == "parent" &
      !is.na(out$root_path) &
      !is.na(out$parent_expr) & nzchar(out$parent_expr) ~ dplyr::coalesce(
        dplyr::if_else(out$parent_expr == out$csv_root, out$root_path, NA_character_),
        dplyr::if_else(stringr::str_starts(out$parent_expr, paste0(out$csv_root, "/")),
                       paste0(out$root_path,
                              substring(out$parent_expr, nchar(paste0(out$csv_root, "/")))),
                       NA_character_)
      ),
    out$denominator_policy == "PBMC (Cd Removal)" ~ "Cd Removal",
    TRUE ~ out$parent_path_resolved
  )
}

# ---------- 2) Clean remaining missing_atoms robustly ----------
clean_missing_row <- function(i){
  s <- norm(out$missing_atoms[i]); if (!nzchar(s)) return("")
  toks <- unlist(str_split(s, "\\s*[;,]\\s*")); toks <- toks[nzchar(toks)]
  # drop tokens that really exist now (exact), or are negs whose +/bare exists
  keep <- vector("logical", length(toks))
  is_q <- row_is_quadrant(i)
  
  for (k in seq_along(toks)) {
    t <- norm(toks[k])
    drop <- FALSE
    if (t %in% gate_nodes_norm) drop <- TRUE
    if (!drop && str_ends(t, "-")) {
      pos  <- norm(str_replace(t, "-$", "+"))
      bare <- norm(str_replace(t, "-$", ""))
      if (t %in% gate_nodes_norm || pos %in% gate_nodes_norm || bare %in% gate_nodes_norm) drop <- TRUE
    }
    # ignore quadrant markers when Q-gates drove this row
    if (!drop && is_q && t %in% c("CD62L+","CD62L-","CD27+","CD27-")) drop <- TRUE
    # ignore the textual union label itself if it snuck in
    if (!drop && stringr::str_detect(t, "^PARENT_UNION\\(")) drop <- TRUE
    keep[k] <- !drop
  }
  paste(toks[keep], collapse = "; ")
}

out$missing_atoms <- vapply(seq_len(nrow(out)), clean_missing_row, "")

# ---------- 3) Recompute status and re-export ----------
out$status <- dplyr::case_when(
  out$denominator_policy == "parent" & is.na(out$parent_path_resolved)                  ~ "unresolved_parent_path",
  stringr::str_starts(out$denominator_policy, "root:") & is.na(out$parent_path_resolved)~ "unresolved_denominator_root",
  nzchar(out$missing_atoms)                                                             ~ "missing_atoms",
  TRUE                                                                                  ~ "ok"
)

out_path <- file.path(resultsDir, "supervised_signatures", "translation_table.csv")
readr::write_csv(out, out_path)
message("Updated translation table: ", out_path)

# Optional: quick summary so you can see what's left
print(out %>% count(status))


suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr); library(tidyr); library(purrr)
})

# ===================== CONFIG =====================
resultsDir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/supervised_signatures"
trans_path  <- file.path(resultsDir, "supervised_signatures", "translation_table.csv")
counts_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"
gating_src  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/R/cytof_gating_RG_SS_2025_10.R" # provides getGatingSet(), gateSupervisedSignatures()

# ===================== LOAD TRANSLATION =====================
stopifnot(file.exists(trans_path))
out <- read_csv(trans_path, show_col_types = FALSE)

# keep exactly what we’re using now: T1 + status ok
trans_ok <- out %>%
  dplyr::filter(timePoint_use == "T1", status == "ok") %>%
  mutate(
    subset_id = paste0(csv_root,
                       ifelse(!is.na(normalized_nodes) & nzchar(normalized_nodes), "/", ""),
                       coalesce(normalized_nodes, "")),
    full_path = ifelse(!is.na(terminal_atom) & nzchar(terminal_atom),
                       paste0(parent_path_resolved, "/", terminal_atom),
                       parent_path_resolved)
  ) %>%
  mutate(subset_id = str_replace(subset_id, "/+$", ""),
         full_path = str_replace(full_path, "/+$", "")) %>%
  distinct(subset_id, full_path, csv_root, terminal_atom,
           parent_path_resolved, denominator_policy, root_data_object = csv_root)

stopifnot(nrow(trans_ok) > 0)

# ===================== TESTING ON ONE SIGNATURE ===================== 22 OCT 2025

# limit to one signature
# trans_ok   <- trans_ok %>% dplyr::slice(1)
# signatures <- trans_ok %>% dplyr::transmute(subset = subset_id, path = full_path)

# ===================== TESTING ON ONE SIGNATURE ===================== 22 OCT 2025 COMMENT OUT WHEN RET TO RUN WHOLE THING


# ---------- LOAD + PREP DESIGN (FULL), then derive T1 later ----------
# ---------- FORCE-VALID GatingSet BUILD ----------
any_counts <- list.files(counts_dir, pattern="\\.Rdata$", full.names=TRUE)
stopifnot(length(any_counts) > 0)
e <- new.env(parent = emptyenv()); load(any_counts[1], envir = e)
design0 <- if (exists("design", envir=e, inherits=FALSE)) e$design else e$matrices$design
rm(e)

design_full <- design0 %>%
  mutate(across(c(sampleName, patientType, timePoint), ~as.character(.)),
         studyGroup = if_else(patientType == "Control", "TC", "DS"))

# 1) pick the real FCS path column
fcs_cols <- c("transformedFcs","transformedFcsPath","rawFcs","rawFcsPath")
fcs_col  <- fcs_cols[fcs_cols %in% names(design_full)][1]
stopifnot(length(fcs_col) == 1)

# 2) swap base dir
old_base <- "/nfs/spribitzer/projects/Khor_covidvax_response/fcs_files/transformed_flow_data/CyTOF"
new_base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/fcs_files_RG_2025_05/transformed_flow_data/CyTOF"
swap_base <- function(x){ x <- as.character(x); hit <- startsWith(x, old_base); x[hit] <- file.path(new_base, basename(x[hit])); x }
design_full[[fcs_col]] <- swap_base(design_full[[fcs_col]])

# 3) keep only rows whose FCS files exist (hard fail if none)
design_full <- design_full %>% dplyr::filter(file.exists(.data[[fcs_col]]))
stopifnot(nrow(design_full) > 0)

# 4) standardize names to FCS basenames (what gs & gate lists use)
design_full <- design_full %>%
  mutate(fcsBase    = basename(.data[[fcs_col]]),
         sampleName = fcsBase,
         fcsName    = fcsBase)

stopifnot(!any(duplicated(design_full$sampleName)))

# 5) ensure column expected by getGatingSet() is present as 'transformedFcs'
design_full$transformedFcs <- design_full[[fcs_col]]

# ===================== TESTING ON ONE SIGNATURE ===================== 22 OCT 2025
# limit to one batch
# one_batch   <- unique(design_full$batch)[1]
# design_full <- design_full %>% dplyr::filter(batch == one_batch)

# ===================== TESTING ON ONE SIGNATURE ===================== 22 OCT 2025 COMMENT OUT WHEN RET TO RUN WHOLE THING

# --- sanitize supervised paths: turn "(CD62L+/CD27+ OR CD62L+/CD27-)" into real union gate label ---
rewrite_unions <- function(p) {
  p <- gsub("\\(\\s*CD62L\\+\\s*/\\s*CD27\\+\\s*OR\\s*CD62L\\+\\s*/\\s*CD27-\\s*\\)",
            "Q2: 155Gd_CD62L+ , 167Er_CD27+ or Q3: 155Gd_CD62L+ , 167Er_CD27-", p, perl = TRUE)
  p <- gsub("\\(\\s*CD62L\\+\\s*/\\s*CD27-\\s*OR\\s*CD62L\\+\\s*/\\s*CD27\\+\\s*\\)",
            "Q3: 155Gd_CD62L+ , 167Er_CD27- or Q2: 155Gd_CD62L+ , 167Er_CD27+", p, perl = TRUE)
  # add more patterns here if you have other quadrant unions
  #p
}

trans_ok <- trans_ok %>%
  mutate(full_path = rewrite_unions(full_path),
         parent_path_resolved = rewrite_unions(parent_path_resolved))


# --- build gs on FULL design; slice to T1 later ---
source(gating_src)  # getGatingSet(), gateSupervisedSignatures()
gs <- getGatingSet(design_full)

# Assert PER-BATCH because gs is a list of GatingSets
stopifnot(all(sapply(gs, function(g) length(flowWorkspace::sampleNames(g)) > 0)))

# Print sample names per batch so we know gs is valid
for (b in seq_along(gs)) {
  cat("[GS] batch", b, " n=", length(flowWorkspace::sampleNames(gs[[b]])),
      " first=", head(flowWorkspace::sampleNames(gs[[b]]), 1), "\n")
}

# signatures from translation table  <-- KEEP THIS
signatures <- trans_ok %>% transmute(subset = subset_id, path = full_path) %>% distinct()

# Require gatesAll for supervised gating  <-- NEW GUARD
if (!exists("gatesAll") || is.null(gatesAll)) {
  stop("Missing required object 'gatesAll'. Supervised gating cannot proceed.\n",
       "Provide a cached gatesAll (e.g., gatesAll_*.Rdata) or run the upstream ",
       "IMPACD gate-construction step to build it.")
}


# ---- Align gatesAll with design_full$batch ----
stopifnot(exists("gatesAll"), is.list(gatesAll), length(gatesAll) > 0)

batches <- sort(unique(design_full$batch))
# If gatesAll has names that match batches, reorder by those names
if (!is.null(names(gatesAll)) && all(nzchar(names(gatesAll)))) {
  idx <- match(as.character(batches), names(gatesAll))
  if (any(is.na(idx))) {
    stop("gatesAll is missing these batches: ",
         paste(setdiff(as.character(batches), names(gatesAll)), collapse=", "))
  }
  gatesAll <- gatesAll[idx]
} else {
  # No names: require 1..length match to batches’ order
  if (length(gatesAll) != length(batches)) {
    stop("gatesAll length (", length(gatesAll),
         ") does not match number of batches (", length(batches), ").")
  }
  # Make the intended mapping explicit to avoid accidental reordering later
  names(gatesAll) <- as.character(batches)
}

# Quick sanity: each batch entry should be a list of 'filter' objects
bad_ct <- vapply(gatesAll, function(L) sum(!vapply(L, function(x) inherits(x, "filter"), logical(1))), integer(1))
if (any(bad_ct > 0)) {
  stop("Non-filter entries found in gatesAll batches: ",
       paste(which(bad_ct > 0), collapse=", "))
}

# gate across FULL design
counts_long_full <- gateSupervisedSignatures(gs, design_full, signatures, gateListAll, gatesAll) %>%
  dplyr::mutate(Population = stringr::str_replace(Population, "^/+", ""),
                path = Population) %>%
  dplyr::left_join(signatures, by = c("path" = "path")) %>%
  dplyr::filter(!is.na(subset)) %>%
  dplyr::left_join(design_full %>% dplyr::select(sampleName, studyGroup, timePoint),
                   by = c("name" = "sampleName"))

# now T1-only for outputs
counts_long <- counts_long_full %>% dplyr::filter(timePoint == "T1")
design      <- design_full         %>% dplyr::filter(timePoint == "T1")


# ===================== BUILD B1 (WIDE WITH METADATA) =====================
meta_cols <- trans_ok %>%
  select(subset_id, csv_root, terminal_atom, parent_path_resolved,
         denominator_policy, root_data_object) %>%
  distinct()

mk_wide_pct <- function(df) {
  df %>%
    select(subset, name, PercentParent) %>%
    distinct() %>%
    pivot_wider(names_from = name, values_from = PercentParent)
}

TC_wide <- counts_long %>% dplyr::filter(studyGroup == "TC") %>% mk_wide_pct()
DS_wide <- counts_long %>% dplyr::filter(studyGroup == "DS") %>% mk_wide_pct()

# left-join metadata, order by subset_id
TC_wide <- meta_cols %>% left_join(TC_wide, by = c("subset_id" = "subset")) %>% arrange(subset_id)
DS_wide <- meta_cols %>% left_join(DS_wide, by = c("subset_id" = "subset")) %>% arrange(subset_id)

write_csv(TC_wide, file.path(resultsDir, "TC_values_wide.csv"))
write_csv(DS_wide, file.path(resultsDir, "DS_values_wide.csv"))

# ===================== COMPANION MATRICES (pct/pop/parent) =====================
mk_mat <- function(df, value){
  w <- df %>%
    select(subset, name, !!sym(value)) %>%
    distinct() %>%
    pivot_wider(names_from = name, values_from = !!sym(value)) %>%
    arrange(subset)
  m <- as.matrix(w[, -1, drop=FALSE]); rownames(m) <- w$subset; m
}

TC <- counts_long %>% dplyr::filter(studyGroup == "TC")
DS <- counts_long %>% dplyr::filter(studyGroup == "DS")

pct_TC <- mk_mat(TC, "PercentParent")
cnt_TC <- mk_mat(TC, "Count")
par_TC <- mk_mat(TC, "ParentCount")

pct_DS <- mk_mat(DS, "PercentParent")
cnt_DS <- mk_mat(DS, "Count")
par_DS <- mk_mat(DS, "ParentCount")

saveRDS(list(pct = pct_TC, pop = cnt_TC, parent = par_TC),
        file = file.path(resultsDir, "TC_matrices.rds"))
saveRDS(list(pct = pct_DS, pop = cnt_DS, parent = par_DS),
        file = file.path(resultsDir, "DS_matrices.rds"))

# also a single .Rdata cache if you prefer:
save(pct_TC, cnt_TC, par_TC, pct_DS, cnt_DS, par_DS, design, signatures,
     file = file.path(resultsDir, "supervised_signatures_TC_DS.Rdata"))

# ===================== BUILD B2 (LONG, TIDY) =====================
common_cols <- design %>% select(sampleName, batch, sex, ageAtDraw)

mk_long <- function(df_grp){
  df_grp %>%
    transmute(subset_id = subset,
              sampleName = name,
              pct        = PercentParent,
              popCount   = Count,
              parentCount= ParentCount) %>%
    distinct() %>%
    left_join(common_cols, by="sampleName")
}

TC_long <- counts_long %>% dplyr::filter(studyGroup == "TC") %>% mk_long()
DS_long <- counts_long %>% dplyr::filter(studyGroup == "DS") %>% mk_long()

write_csv(TC_long, file.path(resultsDir, "TC_values_long.csv"))
write_csv(DS_long, file.path(resultsDir, "DS_values_long.csv"))

# ===================== DONE =====================
cat("\nWROTE:\n",
    "- ", file.path(resultsDir, "TC_values_wide.csv"), "\n",
    "- ", file.path(resultsDir, "DS_values_wide.csv"), "\n",
    "- ", file.path(resultsDir, "TC_matrices.rds"), "\n",
    "- ", file.path(resultsDir, "DS_matrices.rds"), "\n",
    "- ", file.path(resultsDir, "supervised_signatures_TC_DS.Rdata"), "\n",
    "- ", file.path(resultsDir, "TC_values_long.csv"), "\n",
    "- ", file.path(resultsDir, "DS_values_long.csv"), "\n", sep = "")

