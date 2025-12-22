###############################################################################
##  DS Dysregulation Pipeline – Steps 1-3                                    ##
##  * Builds one tidy table per TP (B + T subsets combined)                  ##
##  * Runs MAD screen inside DS only                                         ##
##  * Spits out ranking CSVs + quick MAD plots                               ##
###############################################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})

## ── 0.  USER-SET PATHS & CONSTANTS  ────────────────────────────────────────
# base input files (same as your earlier runs)
rdata_t_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
rdata_b_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file      <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

sig_dir_t <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/age_and_abTitre_corr"
sig_dir_b <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/age_and_abTitre_corr"

out_dir   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/B_and_Tcell_combined/DS_screens"
plot_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/B_andTcell_combined/DS_screens"

dir.create(out_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

control_label <- "Control"
ds_label      <- "Down Syndrome"
age_col       <- "ageAtDraw"      # tweak if needed
donor_col     <- "khorLabId"      # unique donor ID

## ── 1.  LOAD MATRICES & DESIGNS  ───────────────────────────────────────────
load(rdata_t_file)   # -> matrices (pctParent, popCounts, design)
pct_t  <- matrices$pctParent
pc_t   <- matrices$popCounts
des_t  <- matrices$design %>% mutate(across(where(is.character), trimws))

load(rdata_b_file)
pct_b  <- matrices$pctParent
pc_b   <- matrices$popCounts
des_b  <- matrices$design %>% mutate(across(where(is.character), trimws))

# reconcile design info (one row per sampleName)
design <- bind_rows(des_t, des_b) %>%
  distinct(sampleName, .keep_all = TRUE)

## ── 2.  BUILD log2-T3 IgG LOOK-UP  ─────────────────────────────────────────
ab_wide <- design %>%
  select(khorLabId = {{donor_col}}, timePoint, testId) %>%
  left_join(read_csv(ab_file, show_col_types = FALSE), by = "testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  filter(!is.na(titre_log2)) %>%
  group_by(khorLabId, timePoint) %>%
  summarise(titre_log2 = mean(titre_log2), .groups = "drop") %>%
  pivot_wider(names_from = timePoint, values_from = titre_log2, names_prefix = "IgG_")

## helper: pull %parent with pop-count gate
grab_pct <- function(sids, pct_mat, pc_mat, smp_vec) {
  ok_rows <- sids[sids %in% rownames(pct_mat)]
  if (!length(ok_rows)) return(tibble())
  
  cols <- intersect(smp_vec, colnames(pct_mat))
  if (!length(cols))  return(tibble())          # no samples from this matrix
  
  mat <- pct_mat[ok_rows, cols, drop = FALSE]   # ← use cols
  pc  <- pc_mat [ok_rows, cols, drop = FALSE]
  
  mat[pc < 10] <- NA
  as_tibble(t(mat), rownames = "sampleName") |>
    pivot_longer(-sampleName, names_to = "subset", values_to = "pct_parent")
}


## ── 3.  MAIN LOOP BY TIME-POINT  ───────────────────────────────────────────
for (tp in c("T1", "T2", "T3")) {
  message("▶ ", tp)
  
  ## 3a.  READ sig-only subset lists ----------------------------------------
  sig_t <- read_csv(file.path(sig_dir_t,
                              glue("AgeAndTitreCorr_{tp}_CD4ROplus_sigOnly.csv")),
                    show_col_types = FALSE)
  sig_b <- read_csv(file.path(sig_dir_b,
                              glue("AgeAndTitreCorr_{tp}_Bcell_plus_sigOnly.csv")),
                    show_col_types = FALSE)
  subset_vec <- union(sig_t$subset, sig_b$subset)
  
  ## 3b.  Build long table of %parents --------------------------------------
  smp_tp   <- design %>% filter(timePoint == tp) %>% pull(sampleName)
  long_t   <- grab_pct(subset_vec, pct_t, pc_t, smp_tp)
  long_b   <- grab_pct(subset_vec, pct_b, pc_b, smp_tp)
  
  long_all <- bind_rows(long_t, long_b)  # rows: sample × subset
  
  ## 3c.  Pivot to wide donor-level matrix ----------------------------------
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
  
  ## 3d.  SAVE tidy table ----------------------------------------------------
  write_csv(wide_tbl,
            file.path(out_dir, glue("CombinedTable_{tp}.csv")))
  
  ## 3e.  MAD screen inside DS ----------------------------------------------
  ds_rows <- wide_tbl %>% filter(patientType == ds_label)
  
  mad_tbl <- ds_rows %>%
    select(all_of(subset_vec)) %>%
    summarise(across(everything(),
                     \(x) mad(x, constant = 1, na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "subset",
                 values_to = "MAD_DS") %>%
    arrange(desc(MAD_DS)) %>%
    mutate(rank         = row_number(),
           flag_top20pc = rank <= ceiling(0.20 * n()))
  
  ## 3f.  OUTPUT ranking CSV & quick plot -----------------------------------
  write_csv(mad_tbl,
            file.path(out_dir, glue("MAD_Ranking_{tp}.csv")))
  
  ggplot(mad_tbl, aes(x = reorder(subset, MAD_DS), y = MAD_DS)) +
    geom_point(size = 3) +
    coord_flip() +
    geom_hline(yintercept = quantile(mad_tbl$MAD_DS, 0.80), linetype = "dashed") +
    labs(x = NULL, y = "MAD (DS)", title = glue("{tp}: per-subset MAD")) +
    theme_bw(9)
  
  # ggplot(mad_tbl, aes(MAD_DS)) +
  #   geom_histogram(bins = 30, colour = "black", fill = "#E6847D") +
  #   labs(title = glue("{tp}: MAD distribution (DS only)"),
  #        x = "Median Absolute Deviation", y = "Subset count") +
  #   theme_bw(base_size = 10)
  
  ggsave(file.path(plot_dir, glue("MAD_Dist_{tp}.png")),
         width = 5, height = 4, dpi = 300)   # ← new line, no “+”
  
  
  message("   ✓ table, ranking & plot saved\n")
}

message("🎉  Steps 1-3 complete.  Artifacts live in:\n   ", out_dir,
        "\nPlots in:\n   ", plot_dir)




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

