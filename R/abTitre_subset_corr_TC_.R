# =====================================================================
#   ANTIGEN‑SPECIFIC B‑CELL SUBSETS vs VAX Ab TITRE  •  July‑2025
#   ──────────────────────────────────────────────────────────────
#   1.  Spearman screen (T1‑T3, Controls, min 10 events)
#   2.  Prevalence (≥25%) + CV filter (≥0.20)
#   3.  Univariate outcome screen  + BH‑FDR
# =====================================================================

suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ggpubr))  # for nice plots if you want more

## ── 0. PATHS ───────────────────────────────────────────────────────────────
base_plot <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Bcell/abTitre_correlated"
base_res  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/abTitre_correlated"
dir.create(base_plot, recursive = TRUE, showWarnings = FALSE)
dir.create(base_res,  recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## ── 1. LOAD MATRICES & TITLE TABLE ─────────────────────────────────────────
load(rdata_file)                       # gives 'matrices' list
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))

grp_col <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

ab_df <- read_csv(ab_file, show_col_types = FALSE)

# Build long-format titre table with log2 transform
titre_long <- design %>% 
  dplyr::select(khorLabId, timePoint, testId) %>% 
  left_join(ab_df, by = "testId") %>% 
  mutate(titre_raw  = Covid_ab_in_plasma,
         titre_log2 = log2(titre_raw)) %>% 
  dplyr::select(khorLabId, timePoint, titre_log2)

## ── 2. FIND ANTIGEN‑SPECIFIC NODE IDS ──────────────────────────────────────
node_df <- as.data.frame(matrices$node) %>% 
  mutate(node_id    = rownames(.),
         excel_path = paste0(compartment, "/", pathInCompartment))

antigen_rows <- filter(node_df, grepl("antigen", compartment, ignore.case = TRUE))

ids <- antigen_rows$node_id[antigen_rows$node_id %in% rownames(pctParent)]
if (!length(ids)) {
  ids <- antigen_rows$excel_path[antigen_rows$excel_path %in% rownames(pctParent)]
}
stopifnot(length(ids) > 0)

## ── 3. SPEARMAN SCREEN:  (T1/T2/T3 subsets  ↔  T3 Ab titre) ───────────────
subset_tps <- c("T1", "T2", "T3")          # when subset was measured
titre_tp   <- "T3"                         # ALWAYS use Ab titre at T3

for (tp_sub in subset_tps) {
  
  row_bin <- list()                        # collect every p‑value
  
  for (sid in ids) {
    
    # ── build data: subset %parent at tp_sub  +  titre_log2 at T3 ──────────
    df_tmp <- tibble(
      sampleName = colnames(pctParent),
      pct_parent = as.numeric(pctParent[sid, ]),
      pop_count  = as.numeric(popCounts[sid, ])
    ) %>% 
      left_join(design, by = "sampleName") %>% 
      filter(timePoint == tp_sub,
             .data[[grp_col]] == "Control",
             pop_count > 10) %>% 
      transmute(khorLabId, pct_parent) %>% 
      left_join(filter(titre_long, timePoint == titre_tp),   # <-- always T3
                by = "khorLabId") %>% 
      filter(complete.cases(titre_log2, pct_parent))
    
    if (nrow(df_tmp) < 3 || sd(df_tmp$pct_parent) == 0) next
    
    ct <- cor.test(df_tmp$titre_log2,
                   df_tmp$pct_parent,
                   method = "spearman")
    
    # keep every test result – don't pre‑filter
    row_bin[[length(row_bin) + 1]] <- tibble(
      subset      = sid,
      tp_subset   = tp_sub,
      tp_titre    = titre_tp,
      n           = nrow(df_tmp),
      rho         = unname(ct$estimate),
      pval        = ct$p.value
    )
  } # end subset loop
  
  if (length(row_bin)) {
    out_df <- bind_rows(row_bin) |>
      mutate(fdr = p.adjust(pval, method = "BH")) |>
      #filter(fdr <= 0.05) |>                      # keep FDR‑controlled hits
      
      filter(pval < 0.05) |>                      # keep nominally‑sig hits
      arrange(pval)
    
    if (nrow(out_df)) {
      write_csv(out_df,
                file.path(base_res,
                          sprintf("AbCorr_subset%s_vsTitreT3_min10ev_FDR.csv",
                                  tp_sub)))
      message("✓ ", tp_sub, ": saved ", nrow(out_df),
              " correlations with pval < 0.05 (fdr column retained).")
    } else {
      message("⚠ ", tp_sub, ": nothing passed pval < 0.05.")
    }
  } else {
    message("⚠ ", tp_sub, ": no correlations passed basic QC.")
  }
  
}  # ← this closes the for‑loop over tp_sub

####### how many unique subsets there is?????

library(tidyverse)

# paths to the three CSVs you just wrote
csv_paths <- file.path(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/abTitre_correlated",
  c("AbCorr_subsetT1_vsTitreT3_min10ev_FDR.csv",
    "AbCorr_subsetT2_vsTitreT3_min10ev_FDR.csv",
    "AbCorr_subsetT3_vsTitreT3_min10ev_FDR.csv")
)

unique_subsets <- csv_paths %>%          # read all three
  map_dfr(read_csv, show_col_types = FALSE) %>%  # stack them
  pull(subset) %>%                       # grab subset names
  unique()                               # remove duplicates

length(unique_subsets)   # prints the total unique count

write_lines(unique_subsets,
            "/tmp/unique_sig_subsets.txt")


## ── 4. PREVALENCE & CV FOR SIG SUBSETS ─────────────────────────────────────
library(tidyverse)

## 1.  Collect the three per‑TP result files -------------------------------
sig_files <- list.files(
  base_res,                                            # same folder you wrote to
  pattern = "^AbCorr_subset(T1|T2|T3)_vsTitreT3_min10ev_FDR\\.csv$",
  full.names = TRUE
)

# quick sanity check
stopifnot(length(sig_files) == 3)

## 2.  Extract the subset column and make it unique ------------------------
sig_ids <- sig_files %>% 
  map_dfr(read_csv, show_col_types = FALSE) %>% 
  pull(subset) %>% 
  unique()

length(sig_ids)        # prints how many unique subsets survived the P<0.05 gate


message("→ ", length(sig_ids), " unique titre‑linked subsets to evaluate")

subset_stats <- function(tp, ids) {
  df <- tibble(sampleName = colnames(pctParent)) %>%
    left_join(design, by = "sampleName") %>%
    filter(timePoint == tp,
           .data[[grp_col]] == "Control") %>%
    dplyr::select(sampleName)
  
  samp <- df$sampleName
  
  df %>%
    bind_cols(
      t(pctParent[ids, samp, drop = FALSE]) %>% 
        as.data.frame() %>% setNames(ids),
      t(popCounts[ids, samp, drop = FALSE]) %>% 
        as.data.frame() %>% setNames(paste0(ids, "_cnt"))
    ) %>%
    pivot_longer(-sampleName, names_to = "key", values_to = "value") %>%
    separate(key, into = c("subset","type"), sep = "_cnt$", fill = "right") %>%
    mutate(type = if_else(is.na(type), "pct", "cnt")) %>%
    pivot_wider(names_from = type, values_from = value) %>%
    filter(cnt > 10) %>%
    group_by(subset) %>%
    summarise(
      n_present  = n(),
      donors_tp  = n_distinct(design$sampleName[design$timePoint == tp &
                                                  design[[grp_col]] == "Control"]),
      prevalence = n_present / donors_tp,
      mean_pct   = mean(pct, na.rm = TRUE),
      sd_pct     = sd(pct,   na.rm = TRUE),
      cv         = sd_pct / mean_pct,
      .groups = "drop"
    ) %>%
    mutate(timePoint = tp)
}

stats_all <- map_dfr(subset_tps, subset_stats, ids = sig_ids)


write_csv(stats_all,
          file.path(base_res, "SigSubsets_prevalence_cv.csv"))

## ── 4a.  CV CUT‑OFF ELBOW PLOT ─────────────────────────────────────────────
grid <- seq(0.05, 0.35, 0.05)
grid_res <- tidyr::crossing(timePoint = subset_tps, cv_cut = grid) %>%  # <- fix
  left_join(stats_all, by = "timePoint") %>%
  filter(prevalence >= 0.40) %>%
  group_by(timePoint, cv_cut) %>%
  summarise(n_keep = sum(cv >= cv_cut, na.rm = TRUE), .groups = "drop")


ggplot(grid_res, aes(cv_cut, n_keep, colour = timePoint)) +
  geom_line() + geom_point(size = 2) +
  scale_x_continuous(breaks = grid) +
  labs(title = "Sig subsets surviving prevalence ≥40% vs CV cut‑off",
       x = "CV cut‑off", y = "# subsets kept") +
  theme_bw()

ggsave(file.path(base_plot, "40_prev_CV_cutoff_elbow_sigSubsets.png"),
       width = 7, height = 4, dpi = 300)

## ── 4b.  FINAL FILTER: prevalence ≥25%, CV ≥0.20 ─────────────────────────
cv_thresh   <- 0.20
prev_thresh <- 0.25

good_rows <- stats_all %>% 
  filter(!is.na(cv),                          # toss NA CVs
         prevalence >= prev_thresh,
         cv         >= cv_thresh)

write_csv(good_rows,
          file.path(base_res, "SigSubsets_prevalence_cv_FILTERED.csv"))

message("✓ ", n_distinct(good_rows$subset), " unique subsets, ",
        nrow(good_rows), " subset‑timepoint rows kept (prev ≥25%, CV ≥0.20)")

# ---- tighten gates -------------------------------------------------
prev_cut <- 0.40
cv_cut   <- 0.25
rho_cut  <- 0.55      # use the rho column from your correlation CSV

good_rows <- stats_all %>% 
  filter(!is.na(cv),
         prevalence >= prev_cut,
         cv         >= cv_cut) %>%          # gate 1 & 2
  inner_join(                               # add rho so we can gate 3
    read_csv(
      file.path(base_res,
                "AbCorr_subsetT1_vsTitreT3_min10ev_FDR.csv"),
      show_col_types = FALSE) %>%
      bind_rows(
        read_csv(file.path(base_res,
                           "AbCorr_subsetT2_vsTitreT3_min10ev_FDR.csv")),
        read_csv(file.path(base_res,
                           "AbCorr_subsetT3_vsTitreT3_min10ev_FDR.csv"))
      ),
    by = c("subset", "timePoint" = "tp_subset")
  ) %>% 
  filter(abs(rho) >= rho_cut)               # gate 3

n_final <- n_distinct(good_rows$subset)
message("→ ", n_final, " unique subsets remain")

write_csv(good_rows,
          file.path(base_res, "SigSubsets_prev40_CV25_rho55.csv"))


## Assumes:  base_plot, base_res, titre_long, pctParent, popCounts, design,
##           grp_col, col_map, subset_tps are already in memory
##           and SigSubsets_prev40_CV25_rho55.csv exists in `base_res`.
## ── 0. PATHS ───────────────────────────────────────────────────────────────
base_plot <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Bcell/abTitre_correlated"
base_res  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/abTitre_correlated"
dir.create(base_plot, recursive = TRUE, showWarnings = FALSE)
dir.create(base_res,  recursive = TRUE, showWarnings = FALSE)
col_map <- c("Control" = "#4DBBD5",
             "Down Syndrome" = "#E6847D")
library(tidyverse)
library(ggpubr)        # for ggplot2/ggsave

# 1. read the “good” subset list ------------------------------------------------
good <- read_csv(file.path(base_res, "SigSubsets_prev40_CV25_rho55.csv"),
                 show_col_types = FALSE)

# 2. helper to build one plot ---------------------------------------------------
plot_subset <- function(sid, tp) {
  dat <- tibble(
    sampleName = colnames(pctParent),
    pct_parent = as.numeric(pctParent[sid, ]),
    pop_count  = as.numeric(popCounts[sid, ])
  ) %>%
    left_join(design, by = "sampleName") %>%
    filter(timePoint == tp,
           .data[[grp_col]] %in% c("Control", "Down Syndrome"),  # keep both groups
           pop_count > 10) %>%
    transmute(khorLabId, group = .data[[grp_col]], pct_parent) %>%
    left_join(filter(titre_long, timePoint == "T3"), by = "khorLabId") %>%
    drop_na(titre_log2, pct_parent)
  
  if (nrow(dat) < 3) return(invisible(NULL))  # nothing to plot
  
  ## --- MIN‑CHANGES START ---------------------------------------------------
  ct <- cor.test(dat$titre_log2, dat$pct_parent, method = "spearman")     # NEW
  label_txt <- sprintf("ρ = %.2f,  p = %.3g", unname(ct$estimate), ct$p.value)
  ## --- MIN‑CHANGES END -----------------------------------------------------
  
  
  ggplot(dat, aes(titre_log2, pct_parent, colour = group, fill = group)) +
    geom_smooth(method = "lm", se = FALSE) +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map, guide = "none") +# <‑ hide 2nd legend
    scale_fill_manual(values = col_map) +
    #scale_fill_manual(values = col_map, guide = "none") +   # <‑ hide 2nd legend
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
             label = label_txt, size = 3.5) +
    labs(title = sprintf("%s  (%s vs T3 titre)", sid, tp),
         x     = "log₂ Spike‑IgG titre (T3)",
         y     = "% parent") +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 6))
}

# 3. iterate and save -----------------------------------------------------------
plot_dir <- base_plot           # same folder you already created
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

purrr::pwalk(good[, c("subset", "timePoint")],
             function(subset, timePoint) {
               p <- plot_subset(subset, timePoint)
               if (!is.null(p)) {
                 ggsave(file.path(plot_dir,
                                  sprintf("Bcell_%s_%s_vsTitreT3.png",
                                          make.names(subset), timePoint)),
                        plot = p, width = 6, height = 4, dpi = 300)
               }
             })

