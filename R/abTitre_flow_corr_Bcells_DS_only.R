###############################################################################
##  DS‑ONLY CORRELATIONS  –  antigen‑specific B‑cells @ T3  (June 2025)
# T1 subsets vs T3 Ab titres 30 Jun 2025
###############################################################################
library(tidyverse)
library(readxl)      # read_xlsx()
library(ggpubr)      # stat_cor()
library(stringr)

## ─── 1.  COLOURS ──────────────────────────────────────────────────────────────
colors  <- list(studyGroup = c("Control"      = "#4DBBD5",
                               "Down Syndrome" = "#E6847D"))
ds_hex  <- colors$studyGroup[["Down Syndrome"]]

## ─── 2.  PATHS ────────────────────────────────────────────────────────────────
base_flow_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB"
#timepoint_dirs <- c("antigen-specific_T3")         # single folder
timepoint_dirs <- c("antigen-specific_T1")         # single folder
out_base_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Bcell_corr_plots"

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## ─── 3.  LOAD DATA ────────────────────────────────────────────────────────────
load(rdata_file)                           # matrices$pctParent, matrices$design
pctParent <- matrices$pctParent
design    <- matrices$design %>% 
  mutate(across(where(is.character), trimws)) %>% 
  distinct(sampleName, .keep_all = TRUE)

ab_df <- read_csv(ab_file, show_col_types = FALSE)
  # If your titre sheet ever grows a timePoint column, this keeps us bullet‑proof:
  if ("timePoint" %in% names(ab_df)) {
    ab_df <- ab_df %>% filter(timePoint == "T3")
  }

## ─── 4.  PLOTTER ──────────────────────────────────────────────────────────────
make_cor_plot <- function(df, subset_name, tp_label, fill_col, rho, pval) {
  ggplot(df, aes(x = Covid_ab_in_plasma, y = pct_parent)) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, colour = "grey40") +
    geom_point(shape = 21, size = 3, fill = fill_col,
               colour = "black", alpha = 0.85) +
    annotate("text", x = Inf, y = Inf, hjust = 2.05, vjust = 2.05,
             label = sprintf("ρ = %.2f\nP = %.3g", rho, pval), size = 4) +
    labs(title = paste(subset_name, "-", tp_label),
         x     = "Covid Ab titre (T3)",
         #x     = "Covid Ab titre",
         y     = "% parent (flow)") +
    theme_bw()
}

## ─── 5.  OUTER LOOP ───────────────────────────────────────────────────────────
for (tp_dir in timepoint_dirs) {
  
  tp_path  <- file.path(base_flow_path, tp_dir)
  mod_path <- file.path(tp_path, "modifierAnalysis")
  xls_files <- list.files(mod_path, pattern = "\\.xlsx$", full.names = TRUE) %>% 
    discard(~ grepl("~\\$", basename(.x)))
  
  if (!length(xls_files)) {
    message("No modifierAnalysis .xlsx in ", tp_path, " — skipping.")
    next
  }
  
  ## ---- Excel “hit” paths ----------------------------------------------------
  hit_subs <- read_xlsx(xls_files[1]) %>% pull(subset) %>% unique()
  
  ## ---- Build lookup: Excel path → node_id -----------------------------------
  node_df <- as.data.frame(matrices$node)
  node_df$node_id <- rownames(node_df)
  
  ag_lookup <- node_df %>% 
    filter(grepl("antigen", compartment, ignore.case = TRUE)) %>% 
    mutate(excel_path = paste0(compartment, "/", pathInCompartment))
  
  hit_ids <- ag_lookup %>% 
    filter(excel_path %in% hit_subs) %>% 
    pull(node_id)
  
  ## ‑‑‑ If IDs missing, fall back to *paths* held in pctParent ---------------
  if (!any(hit_ids %in% rownames(pctParent))) {
    hit_paths <- ag_lookup %>% 
      filter(node_id %in% hit_ids) %>% 
      pull(excel_path)
    
    if (any(hit_paths %in% rownames(pctParent))) {
      message("Matching pctParent rows by excel_path instead of node_id")
      hit_ids <- hit_paths         # now using paths
    } else {
      message("No matched rows in pctParent for ", tp_dir, " — skipping.")
      next
    }
  }
  
  ## ---- Output dir & bookkeeping --------------------------------------------
  tp_label <- str_extract(tp_dir, "T[0-9]")
  out_dir  <- file.path(out_base_path, tp_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  res_tbl <- list()
  
  ## ─── 5a.  INNER LOOP over matched subsets ----------------------------------
  for (sub in hit_ids) {
    
    if (!sub %in% rownames(pctParent)) next   # safety
    
    design_filt <- design %>% 
      filter(patientType == "Down Syndrome",
             timePoint   == tp_label) %>% 
      dplyr::select(sampleName, testId)
    
    if (!nrow(design_filt)) next
    
    samples <- design_filt$sampleName
    pct_vec <- as.numeric(pctParent[sub, samples, drop = FALSE])
    
    long_df <- tibble(sampleName = samples,
                      pct_parent = pct_vec) %>% 
      left_join(design_filt, by = "sampleName") %>% 
      left_join(ab_df,      by = "testId")
    
    if (nrow(long_df) < 4 ||
        sd(long_df$Covid_ab_in_plasma, na.rm = TRUE) == 0) next
    
    ## Spearman
    cor_res <- cor.test(long_df$Covid_ab_in_plasma,
                        long_df$pct_parent,
                        method = "spearman")
    
    res_tbl[[length(res_tbl) + 1]] <-
      tibble(timePoint = tp_label,
             subset    = sub,
             rho       = unname(cor_res$estimate),
             p_value   = cor_res$p.value,
             n         = nrow(long_df))
    
    ## Plot
    g <- make_cor_plot(long_df, sub, tp_label, ds_hex,
                       rho = res_tbl[[length(res_tbl)]]$rho,
                       pval = res_tbl[[length(res_tbl)]]$p_value)
    ggsave(file.path(out_dir, paste0(tp_dir, "_", make.names(sub), ".png")),
           plot = g, width = 7, height = 5, dpi = 300)
  }
  
  ## Summary CSV
  if (length(res_tbl)) {
    bind_rows(res_tbl) %>% 
      arrange(p_value) %>% 
      write_csv(file.path(out_dir, "correlation_summary.csv"))
  }
  
  message("✓ Finished DS correlations for ", tp_dir)
}



########### diagnostics
# run this once
node_df <- as.data.frame(matrices$node)
node_df$node_id <- rownames(node_df)

str(node_df[1:3, ])           # first few rows, all columns

PATHCOL <- "path"   # ← change if it’s called something else
head(
  node_df %>% 
    filter(grepl("antigen", compartment, ignore.case = TRUE)) %>% 
    dplyr::select(node_id, compartment, !!PATHCOL),
  10
)
node_df %>%
  filter(grepl("antigen", compartment, ignore.case = TRUE)) %>%
  transmute(node_id,
            excel_style = paste0(compartment, "/", pathInCompartment)) %>%
  head(6)
hit_subs %>% head(10)
ag_lookup$excel_path %>% head(10)

