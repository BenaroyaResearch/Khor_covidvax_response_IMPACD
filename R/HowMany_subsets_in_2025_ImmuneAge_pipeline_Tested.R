# ============================
# BULLETPROOF: Count "tested" subsets (finite p_age)
# - survives any weird Rdata object types
# - skips broken files, logs why, continues
# - NO file outputs
# ============================

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
  library(tibble)
  library(glue)
})

counts_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"

# ---------- tiny helpers ----------
is_2d <- function(x) {
  is.matrix(x) || (is.data.frame(x) && !is.null(dim(x)) && length(dim(x)) == 2)
}

safe_rownames_char <- function(x) {
  if (is_2d(x) && !is.null(rownames(x))) rownames(x) <- as.character(rownames(x))
  x
}

has_cols <- function(df, cols) all(cols %in% names(df))

# ---------- loader: NEVER stop the whole run ----------
load_rdata_safe2 <- function(path) {
  e <- new.env(parent = emptyenv())
  ok_load <- tryCatch({ load(path, envir = e); TRUE }, error = function(err) err)
  
  if (!isTRUE(ok_load)) {
    return(list(ok = FALSE, reason = paste0("load() error: ", conditionMessage(ok_load)), lst = NULL))
  }
  
  get_obj <- function(nm) {
    if (exists(nm, envir = e, inherits = FALSE)) return(get(nm, envir = e, inherits = FALSE))
    if (exists("matrices", envir = e, inherits = FALSE) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
    NULL
  }
  
  lst <- list(
    pctParent    = get_obj("pctParent"),
    parentCounts = get_obj("parentCounts"),
    popCounts    = get_obj("popCounts"),
    design       = get_obj("design")
  )
  
  # basic presence
  if (is.null(lst$pctParent) || is.null(lst$parentCounts) || is.null(lst$popCounts) || is.null(lst$design)) {
    miss <- names(lst)[vapply(lst, is.null, logical(1))]
    return(list(ok = FALSE, reason = paste0("missing object(s): ", paste(miss, collapse = ", ")), lst = NULL))
  }
  
  # type checks (must be 2D for matrices)
  if (!is_2d(lst$pctParent))    return(list(ok = FALSE, reason = "pctParent is not 2D (matrix/data.frame)", lst = NULL))
  if (!is_2d(lst$parentCounts)) return(list(ok = FALSE, reason = "parentCounts is not 2D (matrix/data.frame)", lst = NULL))
  if (!is_2d(lst$popCounts))    return(list(ok = FALSE, reason = "popCounts is not 2D (matrix/data.frame)", lst = NULL))
  if (!is.data.frame(lst$design)) return(list(ok = FALSE, reason = "design is not a data.frame", lst = NULL))
  
  # coerce rownames to character safely
  lst$pctParent    <- safe_rownames_char(lst$pctParent)
  lst$parentCounts <- safe_rownames_char(lst$parentCounts)
  lst$popCounts    <- safe_rownames_char(lst$popCounts)
  
  list(ok = TRUE, reason = NA_character_, lst = lst)
}

# ---------- one subset: return p_age or NA; NEVER error ----------
get_p_age_one_subset2 <- function(subset_name, lst) {
  # guard: subset exists everywhere
  rn_pct <- rownames(lst$pctParent)
  rn_par <- rownames(lst$parentCounts)
  rn_pop <- rownames(lst$popCounts)
  if (is.null(rn_pct) || is.null(rn_par) || is.null(rn_pop)) return(NA_real_)
  if (!(subset_name %in% rn_pct && subset_name %in% rn_par && subset_name %in% rn_pop)) return(NA_real_)
  
  des <- lst$design
  req_cols <- c("sampleName","sex","patientType","timePoint","batch","ageAtDraw")
  if (!has_cols(des, req_cols)) return(NA_real_)
  
  des2 <- tryCatch(
    des %>%
      mutate(
        sampleName = as.character(sampleName),
        sex        = factor(sex),
        patientType= as.character(patientType),
        timePoint  = as.character(timePoint),
        batch      = factor(batch),
        ageAtDraw  = suppressWarnings(as.numeric(ageAtDraw))
      ) %>%
      dplyr::filter(patientType == "Control", timePoint == "T1"),
    error = function(e) NULL
  )
  if (is.null(des2) || nrow(des2) == 0) return(NA_real_)
  
  samp <- des2$sampleName
  if (length(samp) == 0) return(NA_real_)
  
  # sample alignment: must exist in all matrices
  cn <- colnames(lst$pctParent)
  if (is.null(cn) || !all(samp %in% cn)) return(NA_real_)
  if (!all(samp %in% colnames(lst$parentCounts)) || !all(samp %in% colnames(lst$popCounts))) return(NA_real_)
  
  # median popCount filter
  pop_vec <- suppressWarnings(as.numeric(lst$popCounts[subset_name, samp, drop = TRUE]))
  med_pop <- suppressWarnings(stats::median(pop_vec, na.rm = TRUE))
  if (!is.finite(med_pop) || med_pop <= 10) return(NA_real_)
  
  # y and weights
  y_vec <- suppressWarnings(as.numeric(lst$pctParent[subset_name, samp, drop = TRUE]))
  w_vec <- suppressWarnings(as.numeric(lst$parentCounts[subset_name, samp, drop = TRUE]))
  if (any(is.na(y_vec)) || any(is.na(w_vec))) return(NA_real_)
  
  df <- des2 %>% mutate(y = y_vec, wt = w_vec)
  
  # weights sanity
  if (any(!is.finite(df$wt)) || all(df$wt <= 0)) return(NA_real_)
  if (any(!is.finite(df$ageAtDraw))) return(NA_real_)
  
  fit <- tryCatch(
    lmer(
      y ~ ageAtDraw + sex + (1 | batch),
      data = df,
      weights = wt,
      REML = TRUE,
      control = lmerControl(check.conv.singular = "ignore")
    ),
    warning = function(w) {
      # swallow warnings, still attempt fit
      invokeRestart("muffleWarning")
    },
    error = function(e) NULL
  )
  if (is.null(fit)) return(NA_real_)
  
  co <- tryCatch(coef(summary(fit)), error = function(e) NULL)
  if (is.null(co) || !"ageAtDraw" %in% rownames(co)) return(NA_real_)
  
  pval <- suppressWarnings(as.numeric(co["ageAtDraw", "Pr(>|t|)"]))
  if (!is.finite(pval)) NA_real_ else pval
}

# ---------- main ----------
rdata_files <- list.files(counts_dir, pattern = "\\.Rdata$", full.names = TRUE)
if (length(rdata_files) == 0L) stop("No .Rdata files found in counts_dir")

counts_tbl <- list()
skip_tbl   <- list()

for (f in rdata_files) {
  file_tag <- tools::file_path_sans_ext(basename(f))
  message(glue("Processing: {file_tag}"))
  
  loaded <- load_rdata_safe2(f)
  if (!isTRUE(loaded$ok)) {
    skip_tbl[[file_tag]] <- tibble(file = file_tag, reason = loaded$reason)
    next
  }
  lst <- loaded$lst
  
  # define candidate subsets robustly
  rn1 <- rownames(lst$pctParent)
  rn2 <- rownames(lst$popCounts)
  rn3 <- rownames(lst$parentCounts)
  if (is.null(rn1) || is.null(rn2) || is.null(rn3)) {
    skip_tbl[[file_tag]] <- tibble(file = file_tag, reason = "one or more matrices missing rownames")
    next
  }
  
  subsets <- Reduce(intersect, list(rn1, rn2, rn3))
  if (length(subsets) == 0) {
    counts_tbl[[file_tag]] <- tibble(file = file_tag, n_tested_subsets = 0L)
    next
  }
  
  # NEVER let one subset crash the whole file
  pvals <- sapply(subsets, function(ss) {
    tryCatch(get_p_age_one_subset2(ss, lst), error = function(e) NA_real_)
  })
  n_tested <- sum(is.finite(pvals))
  
  counts_tbl[[file_tag]] <- tibble(file = file_tag, n_tested_subsets = as.integer(n_tested))
}

counts_df <- dplyr::bind_rows(counts_tbl) %>%
  dplyr::arrange(dplyr::desc(n_tested_subsets))

cat("\nPer-file tested subsets (finite p_age):\n")
print(counts_df, n = Inf)

cat("\nTOTAL tested subsets across all files (sum): ",
    sum(counts_df$n_tested_subsets, na.rm = TRUE), "\n", sep = "")

skip_df <- dplyr::bind_rows(skip_tbl)
if (nrow(skip_df) > 0) {
  cat("\nFILES SKIPPED (so you know what broke, without breaking the run):\n")
  print(skip_df, n = Inf)
} else {
  cat("\nNo files were skipped.\n")
}
