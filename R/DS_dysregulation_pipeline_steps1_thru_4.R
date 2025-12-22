###############################################################################
##  DS Dysregulation Pipeline – Steps 1-7 (now collects candidates + evidence)
##  * Builds one tidy table per TP (B + T subsets combined)
##  * MAD screen inside DS
##  * limma DS vs Control for each TP
##  * Collects candidate subsets + evidence table
###############################################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
  library(limma)
  library(ggrepel)
})

## ── 0.  USER-SET PATHS & CONSTANTS ─────────────────────────────────────────
rdata_t_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
rdata_b_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file      <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"


sig_dir_t <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/age_and_abTitre_corr"
sig_dir_b <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/age_and_abTitre_corr"

out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/B_and_Tcell_combined/DS_screens"
plot_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/B_andTcell_combined/DS_screens"
dir.create(out_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

control_label <- "Control"
ds_label      <- "Down Syndrome"
age_col       <- "ageAtDraw"
donor_col     <- "khorLabId"

## ── 1.  LOAD MATRICES & DESIGNS ────────────────────────────────────────────
load(rdata_t_file)
pct_t  <- matrices$pctParent
pc_t   <- matrices$popCounts
des_t  <- matrices$design %>% mutate(across(where(is.character), trimws))

load(rdata_b_file)
pct_b  <- matrices$pctParent
pc_b   <- matrices$popCounts
des_b  <- matrices$design %>% mutate(across(where(is.character), trimws))

design <- bind_rows(des_t, des_b) %>% distinct(sampleName, .keep_all = TRUE)

## ── 2.  BUILD log2-T3 IgG LOOK-UP ──────────────────────────────────────────
ab_wide <- design %>%
  select(khorLabId = {{donor_col}}, timePoint, testId) %>%
  left_join(read_csv(ab_file, show_col_types = FALSE), by = "testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  filter(!is.na(titre_log2)) %>%
  group_by(khorLabId, timePoint) %>%
  summarise(titre_log2 = mean(titre_log2), .groups = "drop") %>%
  pivot_wider(names_from = timePoint, values_from = titre_log2, names_prefix = "IgG_")

## helper: pull %parent with pop-count gate
grab_pct <- function(sids, pct_mat, pc_mat, smp_vec){
  ok_rows <- sids[sids %in% rownames(pct_mat)]
  if(!length(ok_rows)) return(tibble())
  cols <- intersect(smp_vec, colnames(pct_mat))
  if(!length(cols)) return(tibble())
  mat <- pct_mat[ok_rows, cols, drop = FALSE]
  pc  <- pc_mat [ok_rows, cols, drop = FALSE]
  mat[pc < 10] <- NA
  as_tibble(t(mat), rownames = "sampleName") |>
    pivot_longer(-sampleName, names_to = "subset", values_to = "pct_parent")
}

## ── 3.  MAIN LOOP BY TP ────────────────────────────────────────────────────
all_cands   <- list()   # stores vectors of candidates per TP
evidence_ls <- list()   # stores evidence rows
grab_tt_row <- function(tt_tbl, subset_name){
  tt_tbl %>% filter(subset == subset_name) %>% slice(1)
}

for(tp in c("T1","T2","T3")){
  message("▶ ", tp)
  
  ## 3a. sig subset lists ----------------------------------------------------
  sig_t <- read_csv(file.path(sig_dir_t,
                              glue("AgeAndTitreCorr_{tp}_CD4ROplus_sigOnly.csv")),
                    show_col_types = FALSE)
  sig_b <- read_csv(file.path(sig_dir_b,
                              glue("AgeAndTitreCorr_{tp}_Bcell_plus_sigOnly.csv")),
                    show_col_types = FALSE)
  subset_vec <- union(sig_t$subset, sig_b$subset)
  
  ## 3b-d. build wide_tbl (unchanged) ---------------------------------------
  smp_tp   <- design %>% filter(timePoint == tp) %>% pull(sampleName)
  long_t   <- grab_pct(subset_vec, pct_t, pc_t, smp_tp)
  long_b   <- grab_pct(subset_vec, pct_b, pc_b, smp_tp)
  long_all <- bind_rows(long_t, long_b)
  
  meta_tp <- design %>%
    filter(sampleName %in% smp_tp) %>%
    select(sampleName, {{donor_col}}, all_of(age_col),
           patientType, timePoint) %>%
    left_join(ab_wide %>% select(khorLabId, IgG_T3),
              by = setNames("khorLabId", donor_col))
  
  wide_tbl <- long_all %>%
    pivot_wider(names_from = subset, values_from = pct_parent) %>%
    left_join(meta_tp, by = "sampleName") %>%
    select(sampleName, !!donor_col, timePoint,
           age = all_of(age_col), IgG_T3, patientType, everything())
  
  write_csv(wide_tbl,
            file.path(out_dir, glue("CombinedTable_{tp}.csv")))
  
  ## 3e. MAD screen ----------------------------------------------------------
  ds_rows <- wide_tbl %>% filter(patientType == ds_label)
  mad_tbl <- ds_rows %>%
    select(all_of(subset_vec)) %>%
    summarise(across(everything(), \(x) mad(x, constant = 1, na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "subset", values_to = "MAD_DS") %>%
    arrange(desc(MAD_DS)) %>%
    mutate(rank = row_number(),
           flag_top20pc = rank <= ceiling(0.20*n()))
  
  write_csv(mad_tbl,
            file.path(out_dir, glue("MAD_Ranking_{tp}.csv")))
  
  ## --- capture MAD evidence -----------------------------------------------
  evidence_ls[[length(evidence_ls)+1]] <-
    mad_tbl %>%
    filter(flag_top20pc) %>%
    transmute(subset,
              tp        = tp,
              flag_type = "High MAD",
              MAD_DS,
              log2FC = NA_real_,
              P      = NA_real_,
              FDR    = NA_real_)
  
  ## 3f. limma DS vs Ctrl ----------------------------------------------------
  design_mat <- model.matrix(~ patientType + age, data = wide_tbl)
  rownames(design_mat) <- wide_tbl$sampleName
  
  expr_mat <- wide_tbl %>%
    select(all_of(subset_vec)) %>% as.matrix()
  rownames(expr_mat) <- wide_tbl$sampleName
  expr_mat <- log2(t(expr_mat) + 0.1)
  
  stopifnot(all(colnames(expr_mat) == rownames(design_mat)))
  tt <- eBayes(lmFit(expr_mat, design_mat)) |>
    topTable(coef = "patientTypeDown Syndrome",
             number = Inf, adjust.method = "fdr") |>
    rownames_to_column("subset") |>
    rename(log2FC = logFC,
           P      = P.Value,
           FDR    = adj.P.Val) |>
    mutate(sig = FDR < 0.05)
  
  ## -- keep a copy of this TP's limma table for possible manual add -----------
  if(tp == "T3"){                            # we only need the row from T3
    cd38_row <- grab_tt_row(tt, "antigen-specific/CD38+/CD73+/IgG+")
  }
  
  
  write_csv(tt,
            file.path(out_dir, glue("DiffAbund_Limma_{tp}.csv")))
  
  ## --- capture limma evidence ---------------------------------------------
  evidence_ls[[length(evidence_ls)+1]] <-
    tt %>%
    filter(FDR < 0.05) %>%
    transmute(subset,
              tp        = tp,
              flag_type = "limma",
              MAD_DS    = NA_real_,
              log2FC,
              P,
              FDR)
  
  ## 3g. candidate list for this TP -----------------------------------------
  cand_tp <- union(mad_tbl$subset[mad_tbl$flag_top20pc],
                   tt$subset[tt$FDR < 0.05])
  all_cands[[tp]] <- cand_tp
  message("   candidates in ", tp, ": ",
          if(length(cand_tp)) paste(cand_tp, collapse = "; ") else "none")
  
  ## 3h. volcano -------------------------------------------------------------
  ggplot(tt, aes(log2FC, -log10(P), colour = sig,
                 label = if_else(sig, subset, ""))) +
    geom_point(size = 2, alpha = 0.8) +
    geom_text_repel(max.overlaps = Inf, min.segment.length = 0) +
    scale_colour_manual(values = c(`TRUE`="#D62728",`FALSE`="grey50")) +
    geom_vline(xintercept = 0, linetype = "dotted") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(title = glue("{tp}: DS vs Control (limma)"),
         x = "log2 FC (DS – Control)", y = "–log10 P") +
    theme_bw(9)
  
  ggsave(file.path(plot_dir, glue("Volcano_Limma_{tp}.png")),
         width = 5, height = 4, dpi = 300)
}

## ── 4.  Combine evidence & candidates ─────────────────────────────────────
cand_union   <- Reduce(union,  all_cands)

## --------------------------------------------------------------------------
## FORCE-ADD CD38+ CD73+ IgG+
## --------------------------------------------------------------------------
forced_subset <- "antigen-specific/CD38+/CD73+/IgG+"

if(!forced_subset %in% cand_union){
  cand_union <- c(cand_union, forced_subset)
  
  extra_row <- if(exists("cd38_row") && nrow(cd38_row)){
    cd38_row %>%
      transmute(subset,
                tp        = "T3",
                flag_type = "manual-add",
                MAD_DS    = NA_real_,
                log2FC,
                P,
                FDR)
  } else {
    tibble(subset    = forced_subset,
           tp        = "T3",
           flag_type = "manual-add",
           MAD_DS    = NA_real_,
           log2FC    = NA_real_,
           P         = NA_real_,
           FDR       = NA_real_)
  }
  
  evidence_ls[[length(evidence_ls)+1]] <- extra_row   # <-- add row here
}
## build table once, after any manual add
evidence_tbl <- bind_rows(evidence_ls) %>%             # <-- single bind_rows
  arrange(tp, desc(flag_type == "limma"), subset)


write_csv(evidence_tbl,
          file.path(out_dir, "Candidate_Subset_Evidence_AllTPs.csv"))

message("\nOverall candidate pool (MAD ∪ limma across all TPs):\n  ",
        paste(cand_union, collapse = "; "))
message("\nEvidence table written to:\n  ",
        file.path(out_dir, "Candidate_Subset_Evidence_AllTPs.csv"))

###############################################################################
## 6.  LASSO inside DS cohort – do candidate subsets still predict?         ##
###############################################################################
suppressPackageStartupMessages(library(glmnet))

## --- 6.0  DS master table --------------------------------------------------
ds_all <- design %>%
  filter(patientType == ds_label) %>%
  left_join(
    bind_rows(lapply(c("T1","T2","T3"), function(tp){
      read_csv(file.path(out_dir, glue("CombinedTable_{tp}.csv")),
               show_col_types = FALSE) %>%
        filter(patientType == ds_label)
    })),
    by = "sampleName"
  ) %>%
  rename(timePoint = timePoint.x)          # keep the real time-point column

## helper: median-impute any NA in a matrix ----------------------------------
na2med <- function(mat){
  apply(mat, 2, function(col){
    col[is.na(col)] <- median(col, na.rm = TRUE); col
  })
}

#################### 6.1  LASSO for Age  ######################################
X_age <- ds_all %>% select(all_of(cand_union)) %>% as.matrix() %>% na2med()
y_age <- ds_all[[age_col]]

cv_age <- cv.glmnet(X_age, y_age,
                    alpha = 1, family = "gaussian",
                    standardize = TRUE, nfolds = 5)

beta_age <- coef(cv_age, s = "lambda.min")
beta_age <- beta_age[beta_age[,1] != 0, , drop = FALSE]

cat("\nLASSO-Age  – non-zero β:\n"); print(beta_age)

#################### 6.2  LASSO for log2 T3 IgG  ##############################

## ---- NEW ❶  keep rows with a real titre ----------------------------------
ds_IgG <- ds_all %>% filter(!is.na(IgG_T3))   # 253 rows in your quick-check

## ---- NEW ❷  build predictor matrix from those rows ------------------------
X_IgG <- ds_IgG %>% select(all_of(cand_union)) %>% as.matrix() %>% na2med()
y_IgG <- ds_IgG$IgG_T3                        # now length(y) == nrow(X)

## ---- run glmnet -----------------------------------------------------------
cv_IgG <- cv.glmnet(X_IgG, y_IgG,
                    alpha = 1, family = "gaussian",
                    standardize = TRUE, nfolds = 5)

beta_IgG <- coef(cv_IgG, s = "lambda.min")
beta_IgG <- beta_IgG[beta_IgG[,1] != 0 , , drop = FALSE]

cat("\nLASSO-IgG  – non-zero β:\n"); print(beta_IgG)




#################### 6.3  write coefficient tables ###########################

beta_age_df <- data.frame(
  term  = rownames(beta_age),
  coef  = as.numeric(beta_age)
)

beta_IgG_df <- data.frame(
  term  = rownames(beta_IgG),
  coef  = as.numeric(beta_IgG)
)

write_csv(beta_age_df,
          file.path(out_dir, "LASSO_coefficients_Age.csv"))

write_csv(beta_IgG_df,
          file.path(out_dir, "LASSO_coefficients_IgG.csv"))


#################### 6.4  RANDOM-FOREST in DS cohort #########################
suppressPackageStartupMessages(library(randomForest))

## helper: tidy importance ----------------------------------------------------
rf_imp_tbl <- function(rf_obj){
  imp <- importance(rf_obj, type = 1)          # %IncMSE for regression
  tibble(subset = rownames(imp),
         IncMSE = imp[,1]) %>%
    arrange(desc(IncMSE))
}

set.seed(8675309)     # reproducible trees – phone-number optional

## ---------- Age model -------------------------------------------------------
rf_age <- randomForest(
  x = X_age, y = y_age,
  ntree = 2000,                            # plenty of trees
  mtry  = floor(sqrt(ncol(X_age))),        # √p rule-of-thumb
  importance = TRUE, keep.inbag = TRUE
)

imp_age_df <- rf_imp_tbl(rf_age)

write_csv(imp_age_df,
          file.path(out_dir, "RF_importance_Age.csv"))

cat("\nRF-Age – top predictors:\n")
print(head(imp_age_df, 15))

## ---------- IgG model -------------------------------------------------------
rf_IgG <- randomForest(
  x = X_IgG, y = y_IgG,
  ntree = 2000,
  mtry  = floor(sqrt(ncol(X_IgG))),
  importance = TRUE, keep.inbag = TRUE
)

imp_IgG_df <- rf_imp_tbl(rf_IgG)

write_csv(imp_IgG_df,
          file.path(out_dir, "RF_importance_IgG.csv"))

cat("\nRF-IgG – top predictors:\n")
print(head(imp_IgG_df, 15))


###############################################################################
## 7.  Interaction-term LASSO  (Controls ∪ DS) – FIXED                       ##
###############################################################################
suppressPackageStartupMessages(library(glmnet))

## ---- 7.0  Build one master table ------------------------------------------
both_all <- left_join(
  design,                                        # meta (has patientType)
  bind_rows(lapply(c("T1","T2","T3"), function(tp){
    read_csv(file.path(out_dir, glue("CombinedTable_{tp}.csv")),
             show_col_types = FALSE)
  })),
  by = "sampleName",
  suffix = c(".meta", ".tbl")                    # make suffixes explicit
) %>%
  mutate(
    ## collapse patientType (suffixes *do* exist for this one)
    patientType = coalesce(patientType.meta, patientType.tbl),
    
    ## IgG_T3 is already unsuffixed – just keep it
    #  (if you later add titres to the design table, you can switch to
    #   coalesce(IgG_T3.tbl, IgG_T3.meta, IgG_T3) for safety)
    is_DS       = as.integer(patientType == ds_label)
  ) %>%
  select(-patientType.meta, -patientType.tbl)   # drop the dupes


## sanity check
stopifnot(c("patientType", "is_DS", "IgG_T3") %in% names(both_all))

## ---- 7.1  Predictor matrix (main + interaction) ---------------------------
cand_vec <- cand_union[cand_union %in% colnames(both_all)]

subs_mat <- both_all %>%
  select(all_of(cand_vec)) %>%
  as.matrix() %>%
  na2med()

X_main <- scale(subs_mat)                        # z-score predictors
X_int  <- X_main * both_all$is_DS               # interaction terms
colnames(X_int) <- paste0(colnames(X_main), "_xDS")

X_full <- cbind(X_main, X_int)

## ---- helper to fit + tidy --------------------------------------------------
fit_interact <- function(X, y, tag){
  ok <- complete.cases(y)
  cv <- cv.glmnet(X[ok, ], y[ok],
                  alpha = 1, family = "gaussian",
                  standardize = FALSE, nfolds = 10)
  b  <- coef(cv, s = "lambda.min")
  tibble(term  = rownames(b),
         coef  = as.numeric(b)) %>%
    filter(term != "(Intercept)", coef != 0) %>%
    mutate(subset      = str_remove(term, "_xDS$"),
           is_interact = str_detect(term, "_xDS$"),
           outcome     = tag)
}

## ---- 7.2  Age model -------------------------------------------------------
beta_age_tbl <- fit_interact(X_full, both_all[[age_col]], "Age")
write_csv(beta_age_tbl,
          file.path(out_dir, "LASSO_interaction_coefficients_Age.csv"))

## ---- 7.3  IgG model -------------------------------------------------------
beta_IgG_tbl <- fit_interact(X_full, both_all$IgG_T3, "IgG_T3")
write_csv(beta_IgG_tbl,
          file.path(out_dir, "LASSO_interaction_coefficients_IgG.csv"))

## ---- 7.4  Summarise preserved / flipped / lost ----------------------------
flag_tbl <- function(bt){
  bt %>%
    group_by(subset) %>%
    summarise(main_coef = sum(coef[!is_interact]),
              int_coef  = sum(coef[ is_interact]),
              status = case_when(
                main_coef != 0 & abs(int_coef) < 1e-8               ~ "preserved",
                main_coef != 0 & int_coef != 0 &
                  sign(main_coef) != sign(int_coef)                  ~ "flipped",
                main_coef != 0 & int_coef != 0                       ~ "amplified/dampened",
                main_coef == 0 & int_coef != 0                       ~ "emerges_in_DS",
                TRUE                                                 ~ "wiped_out"
              ),
              .groups = "drop")
}

summary_age <- flag_tbl(beta_age_tbl)
summary_IgG <- flag_tbl(beta_IgG_tbl)

write_csv(summary_age,
          file.path(out_dir, "Interaction_LASSO_summary_Age.csv"))
write_csv(summary_IgG,
          file.path(out_dir, "Interaction_LASSO_summary_IgG.csv"))

cat("\nΔβ signals – Age:\n")
print(summary_age %>% filter(status != "preserved") %>%
        arrange(desc(abs(int_coef))) %>% head(10))

cat("\nΔβ signals – IgG:\n")
print(summary_IgG %>% filter(status != "preserved") %>%
        arrange(desc(abs(int_coef))) %>% head(10))

################ plot DS vs controls interaction LASSO results #######################
suppressPackageStartupMessages(library(tidyverse))

## ---- 1.  load the interaction tables --------------------------------------
β_age <- read_csv(file.path(out_dir, "LASSO_interaction_coefficients_Age.csv"))
β_IgG <- read_csv(file.path(out_dir, "LASSO_interaction_coefficients_IgG.csv"))

tidy_tbl <- bind_rows(β_age, β_IgG) %>% 
  group_by(outcome, subset) %>%                     # outcome column is in the csv
  summarise(
    ctrl_coef = sum(coef[!is_interact]),            # main effect = controls
    ds_coef   = ctrl_coef + sum(coef[is_interact]), # add interaction for DS
    .groups   = "drop"
  ) %>% 
  mutate(
    direction = ifelse(ds_coef > ctrl_coef, "Up in DS", "Down in DS"),
    subset    = fct_reorder(subset, ds_coef)        # nicer ordering
  )

## ---- 2.  dumbbell with plain ggplot ---------------------------------------
ggplot(tidy_tbl) +
  geom_segment(aes(x = ctrl_coef, xend = ds_coef,
                   y = subset,  yend = subset),
               colour = "grey60", linewidth = 0.9) +
  geom_point(aes(x = ctrl_coef, y = subset),
             shape = 21, fill = "white", colour = "black", size = 3) +
  geom_point(aes(x = ds_coef, y = subset, colour = direction),
             shape = 16, size = 3) +
  scale_colour_manual(values = c("Up in DS"   = "#377eb8",
                                 "Down in DS" = "#e41a1c")) +
  labs(title = "Subset trajectories: Controls → Down-syndrome",
       x = "Coefficient (β)",
       y = NULL,
       colour = NULL) +
  facet_wrap(~ outcome, scales = "free_x") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom",
        panel.spacing   = unit(1, "lines"))


###############################################################################
## Spearman grids (Age & IgG_T3) per subset across T1/T2/T3, Ctrl vs DS
## - Reads subsets from either interaction summary CSV (both have same 7)
## - >10 events gate, n >= 3 per group for stats
## - BH FDR within {outcome x group}
## - One plot per timepoint + age or T1-T3 titre; DS & TC combined
###############################################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})
plot_out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/B_andTcell_combined/DS_screens/interaction_lasso_spearman_corr"
dir.create(plot_out_dir, recursive = TRUE, showWarnings = FALSE)

## ====== sanity (we assume your objects already exist; bail if not) =========
need_objs <- c("design","pct_t","pc_t","pct_b","pc_b","ab_wide")
stopifnot(all(need_objs %in% ls()))

library(magrittr)

make_interaction_spearman_panels <- function() {
  col_map <- c("Control" = "#4DBBD5", "Down Syndrome" = "#E6847D")
  timepoints <- c("T1","T2","T3")
  
  # 1) Read subset list (7 rows)
  subset_csv <- file.path(out_dir, "Interaction_LASSO_summary_IgG.csv")
  subset_list <- readr::read_csv(subset_csv, show_col_types = FALSE) |>
    dplyr::distinct(subset) |>
    dplyr::pull(subset)
  
  # 2) Helpers (reuse your existing ones)
  spearman_stats <- function(df, xcol, label){
    xsym <- rlang::sym(xcol)
    
    df %>%
      dplyr::filter(is.finite(pct_parent), is.finite(!!xsym)) %>%
      dplyr::group_by(subset, tp, patientType) %>%
      dplyr::summarise(
        n   = dplyr::n(),
        ok  = (n() >= 3) &&
          (dplyr::n_distinct(!!xsym) > 1) &&
          (dplyr::n_distinct(pct_parent) > 1),
        rho = if (ok) suppressWarnings(stats::cor(!!xsym, pct_parent, method = "spearman")) else NA_real_,
        p   = if (ok) suppressWarnings(stats::cor.test(!!xsym, pct_parent, method = "spearman")$p.value) else NA_real_,
        .groups = "drop"
      ) %>%
      dplyr::mutate(outcome = label) %>%
      dplyr::select(subset, tp, patientType, n, rho, p, outcome)
  }
  
  get_subset_tp <- function(subset_id, tp){
    is_tcell <- grepl("^CD4RO\\+", subset_id)
    mat_pct  <- if (is_tcell) pct_t else pct_b
    mat_pc   <- if (is_tcell) pc_t  else pc_b
    if (!subset_id %in% rownames(mat_pct)) return(tibble())
    meta <- design %>%
      dplyr::filter(timePoint == tp) %>%
      { if (is_tcell) dplyr::filter(., conditionLong == "spike") else . } %>%
      dplyr::select(sampleName, patientType, !!donor_col, dplyr::all_of(age_col))
    smp <- intersect(meta$sampleName, colnames(mat_pct))
    if (!length(smp)) return(tibble())
    tibble(sampleName = smp,
           pct_parent = as.numeric(mat_pct[subset_id, smp]),
           pop_count  = as.numeric(mat_pc [subset_id, smp])) |>
      dplyr::mutate(pct_parent = ifelse(pop_count > 10, pct_parent, NA_real_)) |>
      dplyr::left_join(meta, by = "sampleName") |>
      dplyr::left_join(ab_wide |>
                         dplyr::select(khorLabId, IgG_T3),
                       by = setNames("khorLabId", donor_col)) |>
      dplyr::mutate(tp = tp, subset = subset_id) |>
      dplyr::select(subset, tp, sampleName, patientType, !!donor_col,
                    age = dplyr::all_of(age_col), IgG_T3, pct_parent)
  }
  
  # 3) Output dir
  plot_out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/B_andTcell_combined/DS_screens/interaction_lasso_spearman_corr"
  dir.create(plot_out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 4) Main
  for (sid in subset_list) {
    message("▶ ", sid)
    long_df <- purrr::map_dfr(timepoints, ~ get_subset_tp(sid, .x))
    if (!nrow(long_df)) { message("   (no rows after gating)"); next }
    
    plot_df <- dplyr::bind_rows(
      long_df |> dplyr::transmute(subset, tp, patientType, x = age,    y = pct_parent, outcome = "Age"),
      long_df |> dplyr::transmute(subset, tp, patientType, x = IgG_T3, y = pct_parent, outcome = "IgG_T3")
    )
    
    st_age <- spearman_stats(long_df, "age",    "Age")
    st_igg <- spearman_stats(long_df, "IgG_T3", "IgG_T3")
    stats <- dplyr::bind_rows(st_age, st_igg) %>%
      dplyr::group_by(outcome, patientType) %>%
      dplyr::mutate(fdr = if (all(is.na(p))) NA_real_ else p.adjust(p, method = "BH")) %>%
      dplyr::ungroup()
    
    stats_lab <- stats |>
      dplyr::mutate(
        lab  = ifelse(is.na(rho) | is.na(fdr),
                      "ρ = NA,  q = NA",
                      glue::glue("ρ = {sprintf('%.2f', rho)},  q = {signif(fdr, 2)}")),
        vjust = ifelse(patientType == "Control", 1.10, 2.35)
      ) |>
      dplyr::select(subset, tp, outcome, patientType, lab, vjust)
    
    for (outc in c("Age","IgG_T3")) {
      for (tp_i in timepoints) {
        dat_panel <- plot_df |> dplyr::filter(subset == sid, outcome == outc, tp == tp_i)
        n_complete <- sum(!is.na(dat_panel$x) & !is.na(dat_panel$y))
        message(sprintf("   • %s | %s  (rows=%d, complete=%d)",
                        outc, tp_i, nrow(dat_panel), n_complete))
        
        x_lab <- if (outc == "Age") "Age (years)" else "log₂ Spike-IgG titre (T3)"
        
        if (n_complete == 0) {
          p <- ggplot() +
            annotate("text", x = 0, y = 0, label = "No points after >10-event gate", size = 4) +
            labs(title = sid, x = x_lab, y = "% parent") +
            theme_bw() +
            theme(axis.text = element_blank(),
                  axis.ticks = element_blank(),
                  panel.grid = element_blank(),
                  legend.position = "bottom",
                  plot.title = element_text(size = 6))
        } else {
          lab_panel <- stats_lab %>% filter(subset == sid, outcome == outc, tp == tp_i)
          
          # panel-specific limits (+ a little padding)
          x_rng <- range(dat_panel$x, na.rm = TRUE)
          y_rng <- range(dat_panel$y, na.rm = TRUE)
          if (!is.finite(diff(x_rng)) || diff(x_rng) == 0) x_rng <- x_rng + c(-0.5, 0.5)
          if (!is.finite(diff(y_rng)) || diff(y_rng) == 0) y_rng <- y_rng + c(-0.5, 0.5)
          pad_x <- max(0.05 * diff(x_rng), 0.1)
          pad_y <- max(0.05 * diff(y_rng), 0.1)
          
          p <- ggplot(dat_panel, aes(x = x, y = y, colour = patientType, fill = patientType))
          p <- p + geom_smooth(method = "lm", se = FALSE)
          p <- p + geom_point(shape = 21, size = 3, colour = "black")
          p <- p + scale_colour_manual(values = col_map, guide = "none")
          p <- p + scale_fill_manual(values = col_map)
          p <- p + geom_text(
            data = lab_panel,
            aes(x = Inf, y = Inf, label = lab, colour = patientType, vjust = vjust),
            hjust = 1.05, size = 3.5, inherit.aes = FALSE
          )
          p <- p + labs(title = sid, x = x_lab, y = "% parent")
          p <- p + theme_bw() +
            theme(legend.position = "bottom",
                  plot.title = element_text(size = 6),
                  panel.grid.minor = element_blank())
          p <- p + coord_cartesian(
            xlim = x_rng + c(-pad_x, pad_x),
            ylim = y_rng + c(-pad_y, pad_y),
            clip = "off"
          )
        }
        
        out_file <- file.path(plot_out_dir,
                              sprintf("%s_%s_%s.png", make.names(sid), outc, tp_i))
        ggplot2::ggsave(out_file, plot = p, width = 5, height = 4, dpi = 300)
        message("      saved: ", out_file)
      }
    }
  }
  message("✓ Done. Wrote panels to: ", plot_out_dir)
}
make_interaction_spearman_panels()


################ manual pull of pop Counts for sus subsets #######################

target_subset <- "antigen-specific/CD38+/CD73+/IgG+"

counts_all <- tibble(
  sampleName = colnames(pc_b),                       # every sample in matrix
  pop_count  = as.numeric(pc_b[target_subset, ])
) %>%
  left_join(design %>%
              select(sampleName, {{donor_col}}, patientType, timePoint),
            by = "sampleName")

write_csv(counts_all,
          file.path(out_dir, "PopCounts_CD38_CD73_IgG_allTP.csv"))

