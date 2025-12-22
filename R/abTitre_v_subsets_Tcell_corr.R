
library(tidyverse)

## 1. paths ---------------------------------------------------
out_dir     <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"  # Spike-IgG titres

## 2. load matrices & metadata --------------------------------
load(rdata_file)        # matrices$pctParent, matrices$popCounts, matrices$design
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))

grp_col   <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"
donor_col <- "khorLabId"     # per-person ID

## 3. build T3-titre lookup (duplicates collapsed by mean) ----

ab_wide <- design %>%
  select(khorLabId, timePoint, testId) %>%
  left_join(read_csv(ab_file, show_col_types = FALSE), by = "testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  filter(!is.na(titre_log2)) %>%
  group_by(khorLabId, timePoint) %>%                # collapse dups
  summarise(titre_log2 = mean(titre_log2), .groups = "drop") %>%
  pivot_wider(names_from = timePoint, values_from = titre_log2)

## 4. find eligible subset IDs -------------------------------


# NEW LINE ↓ – build a one‑column lookup of all subset names
node_df <- tibble(subset = rownames(pctParent))
# Keep only rows that:
#   • live in the antigen_specific compartment
#   • whose *terminal* marker (3rd segment) is NOT CD154+ or CD69+
#       pattern: CD4RO+/antigen_specific/<terminal>/<mod1>/<mod2> …
antigen_rows <- node_df %>%
  filter(grepl("^CD4RO\\+/antigen_specific/", subset, ignore.case = FALSE)) %>%
  # drop rows that contain /CD154+ or /CD69+ in ANY slot
  filter(!grepl("/(CD154\\+|CD69\\+)", subset))


ids <- intersect(antigen_rows$subset, rownames(pctParent))
stopifnot(length(ids) > 0)

## 5. helper --------------------------------------------------
corr_one <- function(sid, tp_subset) {
  # build %parent table for this subset at one TP
  df_tmp <- tibble(sampleName = colnames(pctParent),
                   pct_parent = as.numeric(pctParent[sid, ]),
                   pop_count  = as.numeric(popCounts[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    filter(conditionLong  == "spike",
           timePoint      == tp_subset,
           .data[[grp_col]] == "Control",
           pop_count      > 10) %>%
    select(!!donor_col := .data[[donor_col]], pct_parent)
  
  # join T3 titre
  vec <- left_join(ab_wide, df_tmp, by = donor_col) %>%
    transmute(x = .data$T3, y = pct_parent)          # x = titre_T3
  
  ok <- complete.cases(vec)
  if (sum(ok) < 3 || sd(vec$y[ok]) == 0) return(NULL)
  
  ct <- cor.test(vec$x[ok], vec$y[ok], method = "spearman")
  tibble(
    subset    = sid,
    tp_subset = tp_subset,
    outcome   = "T3_titre_log2",
    n         = sum(ok),
    rho       = unname(ct$estimate),
    pval      = ct$p.value
  )
}

## 6. run correlations ---------------------------------------
timepoints <- c("T1","T2","T3")

for (tp in timepoints) {
  
  sig_rows <- map_dfr(ids, ~corr_one(.x, tp)) %>%
    filter(!is.na(pval) & pval < 0.05)
  
  if (nrow(sig_rows)) {
    sig_rows %>%
      arrange(pval) %>%
      write_csv(file.path(out_dir,
                          glue::glue("TitreCorr_{tp}_CD4RO+_sigOnly_min10ev.csv")))
    message("✓ ", tp, ": saved ", nrow(sig_rows),
            " significant titre correlations (count>10).")
  } else {
    message("⚠ ", tp, ": no significant titre correlations (count>10).")
  }
}

# how many unique subsets hit across all TPs?
library(readr)
hits <- list.files(out_dir, "^TitreCorr_.*csv$", full.names = TRUE) %>%
  map_dfr(read_csv, show_col_types = FALSE)
cat("Total unique sig subsets =", length(unique(hits$subset)), "\n")


# ------------------------------------------------------------
# Prevalence & CV for age‑significant subsets only
# Control donors, min pop_count >10
# ------------------------------------------------------------
library(tidyverse)

## 1. paths ---------------------------------------------------
sig_files <- c(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/TitreCorr_T1_CD4RO+_sigOnly_min10ev.csv",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/TitreCorr_T2_CD4RO+_sigOnly_min10ev.csv",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/TitreCorr_T3_CD4RO+_sigOnly_min10ev.csv"
)

out_dir1 <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22"
out_dir2 <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Tcell/abTitre_correlated"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
load(rdata_file)                         # pctParent, popCounts, design
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
donor_col <- "khorLabId"

design %>% 
  select(sampleName, !!donor_col := .data[[donor_col]]) %>% 
  head()

grp_col   <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

library(readr)
library(purrr)
library(dplyr)
library(tidyr)

# ## 1. read all sig-CSV files into one tbl --------------------
# sig_tbl  <- sig_files |>
#   map_dfr(read_csv, show_col_types = FALSE)   # cols: subset, timePoint, …

## 1. read all sig-CSV files into one tbl --------------------
sig_tbl <- sig_files |>
  map_dfr(read_csv, show_col_types = FALSE) |>
  # apply the same “no CD154+/CD69+ terminal” rule
  filter(!grepl("^CD4RO\\+/antigen_specific/(CD154\\+|CD69\\+)/", subset))

## 2. build a named list:  timePoint → character vector of subsets
sig_by_tp <- split(sig_tbl$subset, sig_tbl$tp_subset)
# sig_by_tp[["T1"]] is the character vector of T1-significant subsets, etc.

## sanity
str(sig_by_tp, max.level = 1)
donor_col <- "khorLabId"   # per-person column
grp_col   <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"
timepoints <- c("T1","T2","T3")

subset_stats <- function(tp) {                 # ① note: no ids arg here
  ids <- sig_by_tp[[tp]]                       #   pull the right ID vector
  if (length(ids) == 0) return(tibble())       #   skip if none for that TP
  
  ## -- sample list ----------------------------------------------------------
  df_samp <- tibble(sampleName = colnames(pctParent)) %>%
    left_join(design, by = "sampleName") %>%
    filter(timePoint      == tp,
           conditionLong  == "spike",
           .data[[grp_col]] == "Control") %>%
    select(sampleName, !!donor_col := .data[[donor_col]])
  
  donors_tp <- n_distinct(df_samp[[donor_col]])
  samp       <- df_samp$sampleName
  
  ## -- long format with %parent + counts ------------------------------------
  long_df <- df_samp %>%
    bind_cols(
      t(pctParent[ids, samp, drop = FALSE]) %>% 
        as.data.frame(check.names = FALSE) %>% setNames(ids),
      t(popCounts[ids, samp, drop = FALSE]) %>% 
        as.data.frame(check.names = FALSE) %>% setNames(paste0(ids, "_cnt"))
    ) %>%
    pivot_longer(-c(sampleName, {{ donor_col }}),
                 names_to = "key", values_to = "value") %>%
    separate(key, into = c("subset","type"), sep = "_cnt$", fill = "right") %>%
    mutate(type = if_else(is.na(type), "pct", "cnt")) %>%
    pivot_wider(names_from = type, values_from = value) %>%
    filter(cnt > 10)
  
  ## -- per-subset summary ----------------------------------------------------
  long_df %>%
    group_by(subset) %>%
    summarise(
      n_present  = n_distinct(.data[[donor_col]][pct > 0]),
      donors_tp  = donors_tp,
      prevalence = n_present / donors_tp,
      mean_pct   = mean(pct, na.rm = TRUE),
      sd_pct     = sd(pct,  na.rm = TRUE),
      cv         = sd_pct / mean_pct,
      .groups    = "drop"
    ) %>%
    mutate(timePoint = tp)
}

## 3. run for T1-T3 -----------------------------------------------------------
stats_all <- map_dfr(timepoints, subset_stats)

write_csv(stats_all,
          file.path(out_dir1, "CD4RO+_SigSubsets_prevalence_cv.csv"))

## 5. sweep CV cut‑offs (prevalence fixed at ≥25%) ----------
grid <- seq(0.05, 0.35, 0.05)
grid_res <- tidyr::crossing(timePoint = timepoints, cv_cut = grid) |>
  left_join(stats_all, by = "timePoint") |>
  filter(prevalence >= 0.25) |>
  group_by(timePoint, cv_cut) |>
  summarise(n_keep = sum(cv >= cv_cut, na.rm = TRUE), .groups = "drop")

print(grid_res)

ggplot(grid_res, aes(cv_cut, n_keep, colour = timePoint)) +
  geom_line() + geom_point(size = 2) +
  scale_x_continuous(breaks = grid) +
  labs(title = "Sig CD4RO+ subsets surviving prevalence ≥25% vs CV cut-off",
       x = "CV cut‑off", y = "# subsets kept") +
  theme_bw()

ggsave(file.path(out_dir2, "CV_cutoff_elbow_sigSubsets.png"),
       width = 7, height = 4, dpi = 300)


### filter subsets for CV = 20% and prevalence >= 25%
cv_thresh <- 0.30   
keep_subset_ids <- stats_all |>
  filter(prevalence >= 0.25, cv >= cv_thresh) |>
  pull(subset) |> unique()
length(keep_subset_ids)

library(tidyverse)

infile  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_SigSubsets_prevalence_cv.csv"
outfile <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_SigSubsets_prevalence_cv_FILTERED.csv"

cv_thresh <- 0.30       # chosen CV cut‑off
prev_thresh <- 0.25     # prevalence cut‑off

read_csv(infile, show_col_types = FALSE) |>
  filter(prevalence >= prev_thresh,
         cv         >= cv_thresh) |>
  write_csv(outfile)

message("✓ Filtered file saved to:\n", outfile)


#####univariate screen vs Ab outcome ########################################
library(tidyverse)

## 0. paths & inputs ----------------------------------------------------------
rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"
out_csv    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_abTitre_only_UniVar_screen_sig.csv"

load(rdata_file)                         # pctParent, popCounts, design
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)

grp_col <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

## 1. build titre lookup (0 & 151 → NA) --------------------------------------
titre_long <- design %>%
  select(khorLabId, timePoint, testId) %>%
  left_join(ab_df, by = "testId") %>%
  mutate(
    titre_raw  = Covid_ab_in_plasma,

    titre_log2 = log2(titre_raw)
  ) %>%
  select(khorLabId, timePoint, titre_log2)

ab_wide <- titre_long %>% 
  pivot_wider(names_from  = timePoint,
              values_from = titre_log2,
              values_fn   = mean)      # ← ADD THIS ARG

## 2. candidate subset IDs (86 after CV filter) ------------------------------
keep_ids <- read_csv(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_SigSubsets_prevalence_cv_FILTERED.csv",
  show_col_types = FALSE
)$subset %>% unique()

## 3. helper: correlate one subset vs one outcome ----------------------------
corr_one <- function(sid, tp_subset, outcome_col) {

  sub_df <- tibble(sampleName = colnames(pctParent),
                   pct_parent = as.numeric(pctParent[sid, ]),
                   pop_count  = as.numeric(popCounts[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    filter(conditionLong == "spike") %>%          # ← ADD THIS LINE
    filter(timePoint == tp_subset,
           .data[[grp_col]] == "Control",
           pop_count > 10) %>%
    select(khorLabId, pct_parent)

  vec <- left_join(ab_wide, sub_df, by = "khorLabId") %>%
    transmute(x = .data[[outcome_col]], y = pct_parent)

  ok <- complete.cases(vec$x, vec$y)
  if (sum(ok) < 3 || sd(vec$y[ok]) == 0) return(NULL)

  ct <- cor.test(vec$x[ok], vec$y[ok], method = "spearman")
  tibble(
    subset    = sid,
    tp_subset = tp_subset,
    outcome   = outcome_col,
    n         = sum(ok),
    rho       = unname(ct$estimate),
    pval      = ct$p.value
  )
}

## 4. run correlations -------------------------------------------------------
res <- map_dfr(keep_ids, \(sid) {
  bind_rows(
    corr_one(sid, "T3", "T3"),          # subset@T3   vs titre_T3
       corr_one(sid, "T1", "T3"),          # subset@T1   vs titre_T3
    corr_one(sid, "T2", "T3")           # subset@T2   vs titre_T3
  )
}) %>%
  filter(!is.na(pval),
         abs(rho) >= 0.45,
         pval < 0.05) %>%
  arrange(outcome, desc(abs(rho)))

write_csv(res, out_csv)
message("✓ finished: ", nrow(res),
        " significant subset‑outcome pairs saved → ", out_csv)

########## Univariate screen vs ab titre w fdr adjustment ##########----------------------------------------------
# #-------------------------------------------------------------------------------------------

library(tidyverse)

## 0. paths & inputs ----------------------------------------------------------
rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"
out_csv    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/fdr_adj_CD4RO+_UniVar_screen_sig.csv"

load(rdata_file)                         # pctParent, popCounts, design
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)

grp_col <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

## 1. build titre lookup --------------------------------------
titre_long <- design %>%
  select(khorLabId, timePoint, testId) %>%
  left_join(ab_df, by = "testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  group_by(khorLabId, timePoint) %>%            # ← NEW
  summarise(titre_log2 = mean(titre_log2, na.rm = TRUE),
            .groups = "drop")                   # collapse dups

ab_wide <- titre_long %>%
  pivot_wider(names_from = timePoint, values_from = titre_log2)


## 2. candidate subset IDs (53after CV filter) ------------------------------
keep_ids <- read_csv(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/CD4RO+_SigSubsets_prevalence_cv_FILTERED.csv",
  show_col_types = FALSE
)$subset %>% unique()

## 3. helper: correlate one subset vs one outcome ----------------------------
corr_one <- function(sid, tp_subset) {

  df_tmp <- tibble(sampleName = colnames(pctParent),
                   pct_parent = as.numeric(pctParent[sid, ]),
                   pop_count  = as.numeric(popCounts[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    filter(conditionLong  == "spike",
           timePoint      == tp_subset,
           .data[[grp_col]] == "Control",
           pop_count      > 10) %>%
    group_by(!!donor_col := .data[[donor_col]]) %>%       # <- NEW
    summarise(pct_parent = mean(pct_parent, na.rm = TRUE),# one value per donor
              .groups = "drop")

  vec <- left_join(ab_wide, df_tmp, by = donor_col) %>%
    transmute(x = T3, y = pct_parent)

  ok <- complete.cases(vec)
  if (sum(ok) < 3 || sd(vec$y[ok]) == 0) return(NULL)

  ct <- cor.test(vec$x[ok], vec$y[ok], method = "spearman")
  tibble(
    subset    = sid,
    tp_subset = tp_subset,
    outcome   = "T3",
    n         = sum(ok),             # now ≤ real donor count (~32)
    rho       = unname(ct$estimate),
    pval      = ct$p.value
  )
}

## ---------- 4. run correlations & apply FDR ------------------------------
res <- map_dfr(keep_ids, \(sid) {
  bind_rows(
    corr_one(sid, "T3"),   # subset @ T3 vs titre_T3
    corr_one(sid, "T1"),   # subset @ T1 vs titre_T3
    corr_one(sid, "T2")    # subset @ T2 vs titre_T3
  )
}) %>%
  filter(!is.na(pval), abs(rho) >= 0.45) %>%
  mutate(fdr = p.adjust(pval, method = "BH")) %>%
  filter(fdr < 0.05) %>%
  arrange(fdr, desc(abs(rho)))


write_csv(res, out_csv)   # will contain subset, rho, pval, fdr, …
message("✓ finished: ", nrow(res),
        " subset‑outcome pairs passed |ρ|≥0.45 & FDR<0.05 → ", out_csv)


##### univariate results plots ###############################################
library(tidyverse)
library(glue)

sig_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_abTitre_only_UniVar_screen_sig.csv"
plot_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Tcell/abTitre_correlated"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

sig_tbl <- read_csv(sig_file, show_col_types = FALSE) %>%
  #filter(fdr < 0.05)                              # ← keep FDR‑sig only
  filter(pval < 0.05)              # ← was fdr < 0.05
nice_outcome <- function(x){
  switch(x,
         "T3"        = "log₂ Spike‑IgG (T3)", x)
}
nice_tp <- function(tp) paste0("Subset @ ", tp)

# ---------- titre lookup  ------------------------------------
# 1. remove rows that have NA titre BEFORE pivot_wider()
titre_long <- design %>%
  select(khorLabId, timePoint, testId) %>%
  left_join(ab_df, by = "testId") %>%
  mutate(titre_raw = Covid_ab_in_plasma,
         titre_log2 = log2(titre_raw)) %>%
  filter(!is.na(titre_log2))            # ← drop NA titre rows here

dup_check <- titre_long %>% 
  count(khorLabId, timePoint) %>% 
  filter(n > 1)

if (nrow(dup_check) == 0) {
  message("✅ No duplicates left; safe to pivot_wider() directly")
  ab_wide <- titre_long %>% 
    pivot_wider(names_from = timePoint,
                values_from = titre_log2)
} else {
  message("⚠ Duplicates still present—collapse them with a summary")
  ab_wide <- titre_long %>% 
    group_by(khorLabId, timePoint) %>% 
    summarise(titre_log2 = mean(titre_log2), .groups = "drop") %>%
    pivot_wider(names_from = timePoint,
                values_from = titre_log2)
}
# 
# ab_wide <- titre_long %>%
#   pivot_wider(names_from = timePoint, values_from = titre_log2)

# ---------- loop over each significant row ----------------------------------
for (i in seq_len(nrow(sig_tbl))) {
  
  row <- sig_tbl[i, ]
  sid <- row$subset
  tp  <- row$tp_subset
  out <- row$outcome
  
  sub_df <- tibble(sampleName = colnames(pctParent),
                   pct_parent = as.numeric(pctParent[sid, ]),
                   pop_count  = as.numeric(popCounts[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    filter(conditionLong == "spike") %>%          # ← ADD THIS LINE
    filter(timePoint == tp, pop_count > 10) %>%
    select(khorLabId, pct_parent, .data[[grp_col]]) %>%
    rename(group = .data[[grp_col]])
  
  dat <- left_join(ab_wide, sub_df, by = "khorLabId") %>%
    filter(!is.na(pct_parent), !is.na(.data[[out]]))
  if (nrow(dat) < 3) next
  
  ctl <- dat %>% filter(group == "Control")
  ct  <- cor.test(ctl[[out]], ctl$pct_parent, method = "spearman")
  label_txt <- glue("ρ = {round(ct$estimate, 2)},  p = {signif(row$pval, 3)}")
  #                  ^----------------------------^   ^--------------^
  #                         keep rho                       swap fdr→pval + label
  
  #label_txt <- glue("ρ = {round(ct$estimate, 2)},  FDR = {signif(row$fdr, 3)}")
  
  p <- ggplot(dat, aes(.data[[out]], pct_parent,
                       colour = group, fill = group)) +
    geom_smooth(method = "lm", se = FALSE) +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map) +
    scale_fill_manual(values   = col_map) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
             label = label_txt, size = 3.5) +
    labs(title = glue("{sid}\n{nice_tp(tp)} vs {nice_outcome(out)}"),
         x     = nice_outcome(out),
         y     = "% parent") +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 6))
  
  ggsave(file.path(plot_dir,
                   glue("CD4RO+_UNIVAR_{make.names(sid)}_{tp}_{out}.png")),
         plot = p, width = 6, height = 4, dpi = 300)
}

message("✓ plots written to: ", plot_dir)

##### univariate results plots (FDR‑significant only) #########################
# library(tidyverse)
# library(glue)
# 
# sig_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/Flow/Tcell/2025_07_17/CD4O+_ageSubsets_v_abTitre_UniVar_screen_sig_not_fdr_adj.csv"
# plot_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Tcell/Spike_specific_Age_and_abTitre_correlated"
# dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
# col_map <- c("Control" = "#4DBBD5",
#              "Down Syndrome" = "#E6847D")
# sig_tbl <- read_csv(sig_file, show_col_types = FALSE) %>%
#   filter(fdr < 0.05)                              # ← keep FDR‑sig only
# 
# nice_outcome <- function(x){
#   switch(x,
#          "T3"        = "log₂ Spike‑IgG (T3)", x)
# }
# nice_tp <- function(tp) paste0("Subset @ ", tp)
# 
# # ---------- titre lookup  ------------------------------------
# # 1. remove rows that have NA titre BEFORE pivot_wider()
# titre_long <- design %>%
#   select(khorLabId, timePoint, testId) %>%
#   left_join(ab_df, by = "testId") %>%
#   mutate(titre_raw = Covid_ab_in_plasma,
#          titre_log2 = log2(titre_raw)) %>%
#   filter(!is.na(titre_log2))            # ← drop NA titre rows here
# 
# dup_check <- titre_long %>% 
#   count(khorLabId, timePoint) %>% 
#   filter(n > 1)
# 
# if (nrow(dup_check) == 0) {
#   message("✅ No duplicates left; safe to pivot_wider() directly")
#   ab_wide <- titre_long %>% 
#     pivot_wider(names_from = timePoint,
#                 values_from = titre_log2)
# } else {
#   message("⚠ Duplicates still present—collapse them with a summary")
#   ab_wide <- titre_long %>% 
#     group_by(khorLabId, timePoint) %>% 
#     summarise(titre_log2 = mean(titre_log2), .groups = "drop") %>%
#     pivot_wider(names_from = timePoint,
#                 values_from = titre_log2)
# }
# # 
# # ab_wide <- titre_long %>%
# #   pivot_wider(names_from = timePoint, values_from = titre_log2)
# 
# # ---------- loop over each significant row ----------------------------------
# for (i in seq_len(nrow(sig_tbl))) {
#   
#   row <- sig_tbl[i, ]
#   sid <- row$subset
#   tp  <- row$tp_subset
#   out <- row$outcome
#   
#   sub_df <- tibble(sampleName = colnames(pctParent),
#                    pct_parent = as.numeric(pctParent[sid, ]),
#                    pop_count  = as.numeric(popCounts[sid, ])) %>%
#     left_join(design, by = "sampleName") %>%
#     filter(timePoint == tp, pop_count > 10) %>%
#     select(khorLabId, pct_parent, .data[[grp_col]]) %>%
#     rename(group = .data[[grp_col]])
#   
#   dat <- left_join(ab_wide, sub_df, by = "khorLabId") %>%
#     filter(!is.na(pct_parent), !is.na(.data[[out]]))
#   if (nrow(dat) < 3) next
#   
#   ctl <- dat %>% filter(group == "Control")
#   ct  <- cor.test(ctl[[out]], ctl$pct_parent, method = "spearman")
#   label_txt <- glue("ρ = {round(ct$estimate, 2)},  FDR = {signif(row$fdr, 3)}")
#   
#   p <- ggplot(dat, aes(.data[[out]], pct_parent,
#                        colour = group, fill = group)) +
#     geom_smooth(method = "lm", se = FALSE) +
#     geom_point(shape = 21, size = 3, colour = "black") +
#     scale_colour_manual(values = col_map) +
#     scale_fill_manual(values   = col_map) +
#     annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
#              label = label_txt, size = 3.5) +
#     labs(title = glue("{sid}\n{nice_tp(tp)} vs {nice_outcome(out)}"),
#          x     = nice_outcome(out),
#          y     = "% parent") +
#     theme_bw() +
#     theme(legend.position = "bottom",
#           plot.title = element_text(size = 6))
#   
#   ggsave(file.path(plot_dir,
#                    glue("CD4RO+_UNIVAR_{make.names(sid)}_{tp}_{out}.png")),
#          plot = p, width = 6, height = 4, dpi = 300)
# }
# 
# message("✓ plots written to: ", plot_dir)
# 
