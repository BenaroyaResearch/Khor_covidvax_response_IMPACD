###############################################################################
##  B‑CELL antigen‑SPEC CORRELATIONS  –  DS vs Control,  T3
##  (plot both groups whenever ≥1 has p < 0.05)
###############################################################################
library(tidyverse)
library(readxl)
library(ggpubr)

## 1.  COLOURS -----------------------------------------------------------------
col_map <- c("Control"       = "#4DBBD5",
             "Down Syndrome" = "#E6847D")

## 2.  PATHS -------------------------------------------------------------------
out_base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Bcell_corr_plots"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"


## 3.  LOAD DATA ---------------------------------------------------------------
load(rdata_file)
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
#ab_df     <- read_csv(ab_file, show_col_types = FALSE)
## ---- Build T3‑titre lookup ---------------------------
# design must have patientId + timePoint + testId
t3_ab <- design %>% 
  filter(timePoint == "T3") %>%          # keep only the T3 rows
  select(sampleName, testId) %>%          #    ↳ one row per donor
  left_join(ab_df, by = "testId") %>%    # bring in the titre
  select(sampleName, Covid_ab_in_plasma)  # keep what we need

grp_col <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

## 4.  antigen‑SUBSET ROWS ------------------------------------------------------
node_df <- as.data.frame(matrices$node) %>%
  mutate(node_id    = rownames(.),
         excel_path = paste0(compartment, "/", pathInCompartment))

antigen_rows <- filter(node_df, grepl("antigen", compartment, ignore.case = TRUE))

ids <- antigen_rows$node_id[antigen_rows$node_id %in% rownames(pctParent)]
if (!length(ids))
  ids <- antigen_rows$excel_path[antigen_rows$excel_path %in% rownames(pctParent)]
stopifnot(length(ids) > 0)

## 5.  OUTPUT DIR --------------------------------------------------------------
#out_dir <- file.path(out_base, "ALL_antigen_T3_sigOverlay")
out_dir <- file.path(out_base, "ALL_antigen_T1vsT3_sigOverlay") #T1 subsets vs T3 ab titre
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## 6.  MAIN LOOP ---------------------------------------------------------------
summary_rows <- list()

for (sid in ids) {
  
  long_df <- tibble(sampleName = colnames(pctParent),
                    pct_parent = as.numeric(pctParent[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    left_join(t3_ab,  by = "sampleName") %>%   # correct T3 titre
    #filter(timePoint == "T3",
           filter(timePoint == "T1",          # use T1 flow data
           .data[[grp_col]] %in% c("Control", "Down Syndrome")) %>%
    filter(complete.cases(Covid_ab_in_plasma, pct_parent))
  
  if (n_distinct(long_df[[grp_col]]) < 2 || nrow(long_df) < 3) next
  
  stats_all <- long_df %>%
        group_by(.data[[grp_col]]) %>%
        summarise(
            n = sum(complete.cases(Covid_ab_in_plasma, pct_parent)),
            rho  = if (n >= 3 &&
                                         sd(Covid_ab_in_plasma, na.rm = TRUE) > 0 &&
                                         sd(pct_parent,        na.rm = TRUE) > 0)
      cor(Covid_ab_in_plasma, pct_parent, method = "spearman")
   else NA_real_,
  pval = if (n >= 3 &&
                   sd(Covid_ab_in_plasma, na.rm = TRUE) > 0 &&
             sd(pct_parent,        na.rm = TRUE) > 0)
                 cor.test(Covid_ab_in_plasma, pct_parent,
                          method = "spearman")$p.value
        else NA_real_,
     .groups = "drop"
     ) %>%
    mutate(subset = sid, .before = 1)
  
  # keep subset only if at least one group is significant
  if (all(stats_all$pval >= 0.05 | is.na(stats_all$pval))) next   ### ← changed
  
  # CSV gets only the significant rows (same behaviour as before)  ### ← changed
  summary_rows[[length(summary_rows) + 1]] <- filter(stats_all, pval < 0.05)
  
  label_txt <- paste(stats_all[[grp_col]],
                     sprintf("ρ=%.2f, P=%.3g", stats_all$rho, stats_all$pval),
                     collapse = "\n")
  
  g <- ggplot(long_df,                                         ### ← changed
              aes(Covid_ab_in_plasma, pct_parent,
                  colour = .data[[grp_col]], fill = .data[[grp_col]])) +
    geom_smooth(method = "lm", se = FALSE) +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map) +
    scale_fill_manual(values   = col_map) +
    annotate("text", x = Inf, y = Inf,
             hjust = 1.05, vjust = 1.05,
             label = label_txt, size = 3.5) +
    # labs(title = paste(sid, "- DS vs Control (sig overlay)"),
    #      x = "Covid Ab titre", y = "% parent (flow)") +
    labs(title = paste(sid, "- DS vs Control (T1 subset vs T3 titre)"),
         x     = "Covid Ab titre (T3)",
         y     = "% parent (T1 flow)") +
    theme_bw() +
    theme(legend.position = "bottom")
  
  #ggsave(file.path(out_dir, paste0("SIG_", make.names(sid), ".png")),
         ggsave(file.path(out_dir, paste0("SIG_T1vT3_", make.names(sid), ".png")), #T1 subsets vs T3 ab titre
         plot = g, width = 7, height = 5, dpi = 300)
}

## 7.  SUMMARY CSV -------------------------------------------------------------
if (length(summary_rows)) {
  bind_rows(summary_rows) %>%
    arrange(pval) %>%
    #write_csv(file.path(out_dir, "correlation_summary_sigOnly.csv"))
  write_csv(file.path(out_dir, "correlation_summary_T1vT3_sigOnly.csv")) #T1 subsets vs T3 ab titre
}

message("✓ Plotted sig groups **and** overlaid the other group when ≥1 is significant")


###############################################################################
##  B‑CELL antigen‑SPEC CORRELATIONS  –  DS vs Control
##     T1 antigen‑specific subsets   vs   T3 Covid Ab titres
###############################################################################
library(tidyverse)
library(readxl)
library(ggpubr)

## 1.  COLOURS -----------------------------------------------------------------
col_map <- c("Control" = "#4DBBD5",
             "Down Syndrome" = "#E6847D")

## 2.  PATHS -------------------------------------------------------------------
out_base   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Bcell_corr_plots"
rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

## 3.  LOAD DATA ---------------------------------------------------------------
load(rdata_file)
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)

# ── Build lookup:  khorLabId → T3 titre --------------------------------------
t3_ab <- design %>%
  filter(timePoint == "T3") %>%              # serum tubes
  distinct(khorLabId, .keep_all = TRUE) %>%  # one row per donor
  select(khorLabId, testId) %>%
  left_join(ab_df, by = "testId") %>%        # add titre
  select(khorLabId, Covid_ab_in_plasma)

grp_col <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

## 4.  ANTIGEN‑SUBSET ROWS -----------------------------------------------------
node_df <- as.data.frame(matrices$node) %>%
  mutate(node_id    = rownames(.),
         excel_path = paste0(compartment, "/", pathInCompartment))

antigen_rows <- filter(node_df, grepl("antigen", compartment, ignore.case = TRUE))
ids <- antigen_rows$node_id[antigen_rows$node_id %in% rownames(pctParent)]
if (!length(ids))
  ids <- antigen_rows$excel_path[antigen_rows$excel_path %in% rownames(pctParent)]
stopifnot(length(ids) > 0)

## 5.  OUTPUT DIR --------------------------------------------------------------
out_dir <- file.path(out_base, "ALL_antigen_T1vsT3_sigOverlay")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## 6.  MAIN LOOP ---------------------------------------------------------------
summary_rows <- list()

for (sid in ids) {
  
  long_df <- tibble(sampleName = colnames(pctParent),
                    pct_parent = as.numeric(pctParent[sid, ])) %>%
    left_join(design, by = "sampleName") %>%     # brings in khorLabId + timePoint
    left_join(t3_ab,  by = "khorLabId") %>%      # ⭐ attach T3 titre by donor
    filter(timePoint == "T1",
           .data[[grp_col]] %in% c("Control", "Down Syndrome")) %>%
    filter(complete.cases(Covid_ab_in_plasma, pct_parent))
  
  if (n_distinct(long_df[[grp_col]]) < 2 || nrow(long_df) < 3) next
  
  stats_all <- long_df %>%
    group_by(.data[[grp_col]]) %>%
    summarise(
      n = n(),
      rho  = if (n >= 3 &&
                 sd(Covid_ab_in_plasma) > 0 &&
                 sd(pct_parent)        > 0)
        cor(Covid_ab_in_plasma, pct_parent, method = "spearman")
      else NA_real_,
      pval = if (n >= 3 &&
                 sd(Covid_ab_in_plasma) > 0 &&
                 sd(pct_parent)        > 0)
        cor.test(Covid_ab_in_plasma, pct_parent,
                 method = "spearman")$p.value
      else NA_real_,
      .groups = "drop"
    ) %>%
    mutate(subset = sid, .before = 1)
  
  if (all(stats_all$pval >= 0.05 | is.na(stats_all$pval))) next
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
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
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

## 7.  SUMMARY CSV -------------------------------------------------------------
if (length(summary_rows)) {
  bind_rows(summary_rows) %>%
    arrange(pval) %>%
    write_csv(file.path(out_dir, "correlation_summary_T1vT3_sigOnly.csv"))
}

message("✓ Plotted sig groups **and** overlaid the other group when ≥1 is significant")
