###############################################################################
##  CD4RO+  ANTIGEN‑SPEC CORRELATIONS  –  DS vs Control, spike T1‑T3
##  (plot both groups whenever ≥1 is significant, p < 0.05)
###############################################################################
library(tidyverse)
library(readxl)
library(ggpubr)
library(stringr)

## 1.  COLOURS -----------------------------------------------------------------
col_map <- c("Control"       = "#4DBBD5",
             "Down Syndrome" = "#E6847D")

## 2.  PATHS -------------------------------------------------------------------
base_flow_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/CD4RO+"
timepoint_dirs <- c("antigen_specific_T1_spike",
                    "antigen_specific_T2_spike",
                    "antigen_specific_T3_spike")

out_base_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Tcell_corr_plots"

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## 3.  LOAD DATA ---------------------------------------------------------------
load(rdata_file)                 # matrices$pctParent, matrices$design
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)

grp_col <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

## 4.  MAIN LOOP OVER T‑POINT FOLDERS -----------------------------------------
for (tp_dir in timepoint_dirs) {
  
  tp_path  <- file.path(base_flow_path, tp_dir)
  mod_path <- file.path(tp_path, "modifierAnalysis")
  
  # first .xlsx is sufficient
  xlsx_file <- list.files(mod_path, "\\.xlsx$", full.names = TRUE) %>%
    discard(~ grepl("~\\$", basename(.x))) %>% first()
  if (is.null(xlsx_file)) {
    message("No workbook in ", tp_dir, " — skipping."); next
  }
  
  hit_subs <- read_xlsx(xlsx_file) %>% pull(subset) %>% unique()
  tp_label <- str_extract(tp_dir, "T[0-9]")
  out_dir  <- file.path(out_base_path, tp_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  summary_rows <- list()
  
  for (sid in hit_subs) {
    if (!sid %in% rownames(pctParent)) next
    
    long_df <- tibble(sampleName = colnames(pctParent),
                      pct_parent = as.numeric(pctParent[sid, ])) %>%
      left_join(design, by = "sampleName") %>%
      left_join(ab_df,  by = "testId")  %>%
      filter(timePoint == tp_label,
             conditionLong == "spike",
             .data[[grp_col]] %in% c("Control", "Down Syndrome")) %>%
      filter(complete.cases(Covid_ab_in_plasma, pct_parent))
    
    if (n_distinct(long_df[[grp_col]]) < 2 || nrow(long_df) < 3) next
    
    stats_all <- long_df %>%
      group_by(.data[[grp_col]]) %>%
      summarise(
        n    = n(),
        rho  = cor(Covid_ab_in_plasma, pct_parent,
                   method = "spearman", use = "complete.obs"),
        pval = cor.test(Covid_ab_in_plasma, pct_parent,
                        method = "spearman")$p.value,
        .groups = "drop"
      ) %>%
      mutate(subset = sid, .before = 1)
    
    # skip subset if neither group is significant
    if (all(stats_all$pval >= 0.05 | is.na(stats_all$pval))) next
    
    # CSV: keep only sig rows
    summary_rows[[length(summary_rows) + 1]] <- filter(stats_all, pval < 0.05)
    
    # ----- plot all rows (sig + non‑sig) -------------------------------------
    label_txt <- paste(stats_all[[grp_col]],
                       sprintf("ρ=%.2f, P=%.3g",
                               stats_all$rho, stats_all$pval),
                       collapse = "\n")
    
    g <- ggplot(long_df,
                aes(Covid_ab_in_plasma, pct_parent,
                    colour = .data[[grp_col]], fill = .data[[grp_col]])) +
      geom_smooth(method = "lm", se = FALSE) +
      geom_point(shape = 21, size = 3, colour = "black") +
      scale_colour_manual(values = col_map) +
      scale_fill_manual(values   = col_map) +
      annotate("text", x = Inf, y = Inf,
               hjust = 1.05, vjust = 1.05,
               label = label_txt, size = 3.5) +
      labs(title = paste(sid, "- DS vs Control (sig overlay)"),
           x = "Covid Ab titre", y = "% parent (flow)") +
      theme_bw() +
      theme(legend.position = "bottom")
    
    ggsave(file.path(out_dir, paste0("SIG_", make.names(sid), ".png")),
           plot = g, width = 7, height = 5, dpi = 300)
  }
  
  # write summary
  if (length(summary_rows)) {
    bind_rows(summary_rows) %>%
      arrange(pval) %>%
      write_csv(file.path(out_dir, "correlation_summary_sigOnly.csv"))
  }
  
  message("✓ Finished spike correlations for ", tp_dir)
}

###############################################################################
##  CD4RO+  ALL SPIKE global‑SPEC CORRELATIONS  –  DS vs Control, spike T3
##  (plot both groups whenever ≥1 is significant, p < 0.05)
###############################################################################

library(tidyverse)
library(ggpubr)

## 1.  COLOURS -----------------------------------------------------------------
col_map <- c("Control" = "#4DBBD5", "Down Syndrome" = "#E6847D")

## 2.  PATHS -------------------------------------------------------------------
out_base_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Tcell_corr_plots"
dir.create(out_base_path, recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## 3.  LOAD DATA ---------------------------------------------------------------
load(rdata_file)
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)

grp_col  <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"
tp_label <- "T1"
out_dir  <- file.path(out_base_path, "global_T1_allSpike")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## 4.  global‑SPEC ROWS (rownames contain “global”) --------------------------
ids <- rownames(pctParent)[grepl("global", rownames(pctParent), ignore.case = TRUE)]
stopifnot(length(ids) > 0)

## 5.  MAIN LOOP ---------------------------------------------------------------
summary_rows <- list()

for (sid in ids) {
  
  long_df <- tibble(sampleName = colnames(pctParent),
                    pct_parent = as.numeric(pctParent[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    left_join(ab_df,  by = "testId") %>%
    filter(timePoint == tp_label,
           conditionLong == "spike",
           .data[[grp_col]] %in% c("Control", "Down Syndrome")) %>%
    filter(complete.cases(Covid_ab_in_plasma, pct_parent))
  
  if (n_distinct(long_df[[grp_col]]) < 2 || nrow(long_df) < 3) next
  
  stats_all <- long_df %>%
    group_by(.data[[grp_col]]) %>%
    summarise(
      n = n(),
      rho  = if (n >= 3 &&
                 sd(Covid_ab_in_plasma) != 0 &&
                 sd(pct_parent) != 0)
        cor(Covid_ab_in_plasma, pct_parent,
            method = "spearman", use = "complete.obs")
      else NA_real_,
      pval = if (!is.na(rho))
        cor.test(Covid_ab_in_plasma, pct_parent,
                 method = "spearman")$p.value
      else NA_real_,
      .groups = "drop"
    ) %>%
    mutate(subset = sid, .before = 1)
  
  # skip subset if neither group is significant
  if (all(is.na(stats_all$pval) | stats_all$pval >= 0.05)) next
  
  # CSV keeps only significant rows
  summary_rows[[length(summary_rows) + 1]] <- filter(stats_all, pval < 0.05)
  
  label_txt <- paste(stats_all[[grp_col]],
                     sprintf("ρ=%.2f, P=%.3g", stats_all$rho, stats_all$pval),
                     collapse = "\n")
  
  g <- ggplot(long_df,
              aes(Covid_ab_in_plasma, pct_parent,
                  colour = .data[[grp_col]], fill = .data[[grp_col]])) +
    geom_smooth(method = "lm", se = FALSE) +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map) +
    scale_fill_manual(values   = col_map) +
    annotate("text", x = Inf, y = Inf,
             hjust = 1.05, vjust = 1.05,
             label = label_txt, size = 3.5) +
    labs(title = paste(sid, "- DS vs Control (sig overlay, T1 spike)"),
         x = "Covid Ab titre", y = "% parent (flow)") +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 11))   # ← add this line
  
  ggsave(file.path(out_dir, paste0("SIG_", make.names(sid), ".png")),
         plot = g, width = 7, height = 5, dpi = 300)
}

## 6.  SUMMARY CSV -------------------------------------------------------------
if (length(summary_rows)) {
  bind_rows(summary_rows) %>%
    arrange(pval) %>%
    write_csv(file.path(out_dir, "correlation_summary_sigOnly.csv"))
}

message("✓ Finished: all global‑specific spike subsets at T1 (DS vs Control)")


###############################################################################
##  CD4RO+  ALL SPIKE global& Ag‑SPEC CORRELATIONS  –  match T1 subsets to T3 titres
##  30 jun 2025 (plot both groups whenever ≥1 is significant, p < 0.05)
###############################################################################

library(tidyverse)
library(ggpubr)

## 1.  COLOURS -----------------------------------------------------------------
col_map <- c("Control" = "#4DBBD5", "Down Syndrome" = "#E6847D")

## 2.  PATHS -------------------------------------------------------------------
out_base_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Tcell_corr_plots"
dir.create(out_base_path, recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## 3.  LOAD DATA ---------------------------------------------------------------
load(rdata_file)
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)
## --- Build lookup: khorLabId → T3 titre --------------------------------------
t3_ab <- design %>%
  filter(timePoint == "T3") %>%              # keep only the T3 rows
  distinct(khorLabId, .keep_all = TRUE) %>%  # one row per donor
  select(khorLabId, testId) %>%              # donor ↔ T3 tube
  left_join(ab_df, by = "testId") %>%        # add titre
  select(khorLabId, Covid_ab_in_plasma)

grp_col  <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"
tp_label <- "T1"
out_dir  <- file.path(out_base_path, "antigen_T1vsT3_allSpike")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## 4.  antigen‑SPEC ROWS (rownames contain “antigen”) --------------------------
ids <- rownames(pctParent)[grepl("antigen", rownames(pctParent), ignore.case = TRUE)]
stopifnot(length(ids) > 0)

## 5.  MAIN LOOP ---------------------------------------------------------------
summary_rows <- list()

for (sid in ids) {
  
  long_df <- tibble(sampleName = colnames(pctParent),
                    pct_parent = as.numeric(pctParent[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    left_join(t3_ab,  by = "khorLabId") %>%  # attach T3 titre by donor
    filter(timePoint == tp_label,
           conditionLong == "spike",
           .data[[grp_col]] %in% c("Control", "Down Syndrome")) %>%
    filter(complete.cases(Covid_ab_in_plasma, pct_parent))
  
  if (n_distinct(long_df[[grp_col]]) < 2 || nrow(long_df) < 3) next
  
  stats_all <- long_df %>%
    group_by(.data[[grp_col]]) %>%
    summarise(
      n = n(),
      rho  = if (n >= 3 &&
                 sd(Covid_ab_in_plasma) != 0 &&
                 sd(pct_parent) != 0)
        cor(Covid_ab_in_plasma, pct_parent,
            method = "spearman", use = "complete.obs")
      else NA_real_,
      pval = if (!is.na(rho))
        cor.test(Covid_ab_in_plasma, pct_parent,
                 method = "spearman")$p.value
      else NA_real_,
      .groups = "drop"
    ) %>%
    mutate(subset = sid, .before = 1)
  
  # skip subset if neither group is significant
  if (all(is.na(stats_all$pval) | stats_all$pval >= 0.05)) next
  
  # CSV keeps only significant rows
  summary_rows[[length(summary_rows) + 1]] <- filter(stats_all, pval < 0.05)
  
  label_txt <- paste(stats_all[[grp_col]],
                     sprintf("ρ=%.2f, P=%.3g", stats_all$rho, stats_all$pval),
                     collapse = "\n")
  
  g <- ggplot(long_df,
              aes(Covid_ab_in_plasma, pct_parent,
                  colour = .data[[grp_col]], fill = .data[[grp_col]])) +
    geom_smooth(method = "lm", se = FALSE) +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map) +
    scale_fill_manual(values   = col_map) +
    annotate("text", x = Inf, y = Inf,
             hjust = 1.05, vjust = 1.05,
             label = label_txt, size = 3.5) +
    labs(title = paste(sid, "- DS vs Control (T1 subset vs T3 titre)"),
         x     = "Covid Ab titre (T3)",
         y     = "% parent (T1 flow)") +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 11))   # ← add this line
  
  ggsave(file.path(out_dir, paste0("SIG_T1vT3_", make.names(sid), ".png")),
         plot = g, width = 7, height = 5, dpi = 300)
}

## 6.  SUMMARY CSV -------------------------------------------------------------
if (length(summary_rows)) {
  bind_rows(summary_rows) %>%
    arrange(pval) %>%
    write_csv(file.path(out_dir, "correlation_summary_T1vT3_sigOnly.csv"))
  
}

message("✓ Finished: all antigen‑specific spike subsets at T1 (DS vs Control)")
