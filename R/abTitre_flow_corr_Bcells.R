###############################################################################
##  DS-ONLY CORRELATIONS  –  now with trend-lines + CSV summaries (June 2025)
###############################################################################
library(tidyverse)
library(readxl)      # read_xlsx()
library(ggpubr)      # stat_cor()
library(stringr)

## ─── 1.  COLOURS ──────────────────────────────────────────────────────────────
colors  <- list(studyGroup = c("Control" = "#4DBBD5",
                               "Down Syndrome" = "#E6847D"))
ds_hex  <- colors$studyGroup[["Down Syndrome"]]

## ─── 2.  PATHS  (EDIT THESE) ─────────────────────────────────────────────────
## ─── 2.  PATHS  (EDIT THESE) ────────────────────────────────────────────────
base_flow_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/Bcells_non-PB"

timepoint_dirs <- c("antigen-specific_T3")          # ← **just T3**

out_base_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Bcell_corr_plots"

rdata_file     <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"

ab_file        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## ─── 3.  LOAD DATA ───────────────────────────────────────────────────────────
load(rdata_file)                    # gives matrices$pctParent, matrices$design
pctParent <- matrices$pctParent
design    <- matrices$design %>% 
  mutate(across(where(is.character), trimws)) %>% 
  distinct(sampleName, .keep_all = TRUE)

ab_df <- read_csv(ab_file, show_col_types = FALSE)   # keeps testId header

## ─── 4.  PLOTTER ─────────────────────────────────────────────────────────────
make_cor_plot <- function(df, subset_name, tp_label, fill_col, rho, pval) {
  lbl <- sprintf("ρ = %.2f\nP = %.3g", rho, pval)
  
  ggplot(df, aes(x = Covid_ab_in_plasma, y = pct_parent)) +
    geom_smooth(method = "lm", se = FALSE,
                #linetype = "dashed", 
                linewidth = 0.7, colour = "grey40") +
    geom_point(shape = 21, size = 3, fill = fill_col,
               colour = "black", alpha = 0.85) +
    annotate("text", x = Inf, y = Inf, hjust = 2.05, vjust = 2.05,
             label = lbl, size = 4) +
    labs(title = paste(subset_name, "-", tp_label),
         x     = "Covid Ab titre",
         y     = "% parent (flow)") +
    theme_bw()
}

## ─── 5.  OUTER LOOP  –  one pass per time-point dir ─────────────────────────
for (tp_dir in timepoint_dirs) {
  
  ## Hard-wire the modifierAnalysis workbook -------------------------------
  xls_files <- c("/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/antigen-specific_T3/modifierAnalysis/Bcells_non-PB_antigen-specific_T3_modifierAnalysis.xlsx")
  
  if (!file.exists(xls_files[1])) {
    stop("ModifierAnalysis workbook not found: ", xls_files[1])
  # tp_path   <- file.path(base_flow_path, tp_dir)
  # mod_path  <- file.path(tp_path, "modifierAnalysis")
  # 
  # xls_files <- list.files(mod_path, pattern = "\\.xlsx$", full.names = TRUE)
  # xls_files <- xls_files[!grepl("~\\$", basename(xls_files))]     # drop temp files
  # 
  # if (!length(xls_files)) {
  #   message("No modifierAnalysis .xlsx in ", tp_path, " — skipping.")
  #   next
  }
  
  hit_subs  <- read_xlsx(xls_files[1]) %>% pull(subset) %>% unique()
  
  ## ─── Look inside the node-level metadata ────────────────────────────────────
  node_df <- as.data.frame(matrices$node)
  node_df$node_id <- rownames(node_df)
  
  ag_lookup <- node_df %>% 
    filter(grepl("antigen", compartment, ignore.case = TRUE))
  
  hit_ids <- ag_lookup %>% 
    filter(path %in% hit_subs) %>%          # ‘path’ = replace with real column
    pull(node_id)
  
  if (!length(hit_ids)) {
    stop("Excel hit paths didn’t match any antigen-specific node IDs.")
  }
  
  # ag_subs <- node_df %>% 
  #   filter(compartment == "antigen-specific") %>%   # <- column lives here
  #   pull(subset)                                    # names of the subsets
  ## 1) Pull the antigen-specific subset names cleanly
  ag_subs <- node_df %>%                     # data-frame, NOT a list
    filter(grepl("antigen", compartment, ignore.case = TRUE)) %>% 
    pull(subset)                             # vector of subset names
  
  ## 2) Optional sanity check – run these *outside* the pipe
  cat("Excel subsets but not in node_df:\n")
  print(setdiff(hit_subs, ag_subs))
  
  cat("\nnode_df antigen subsets but not in Excel:\n")
  print(setdiff(ag_subs, hit_subs))
  
  
  hit_subs  <- intersect(hit_subs, ag_subs)
  
  if (!length(hit_subs)) {
    stop("None of the hit subsets are antigen-specific – double-check your inputs.")
  }
  tp_label  <- str_extract(tp_dir, "T[0-9]")
  out_dir   <- file.path(out_base_path, tp_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  res_tbl <- list()   # <- will hold one row per subset for the summary CSV
  
  ## ─── 5a.  INNER LOOP  –  one pass per subset hit ──────────────────────────
  for (sub in hit_ids) {      # sub is now a numeric node_id
    if (!sub %in% rownames(pctParent)) {
      warning("Subset ", sub, " not in pctParent — skipped.")
      next
    }
    # design_filt already fixed; messages fixed
  
    
    design_filt <- design %>% 
      filter(patientType   == "Down Syndrome",
             timePoint     == tp_label) %>% 
      select(sampleName, testId)
    
    if (!nrow(design_filt)) {
      message("No DS samples at ", tp_label, " — ", sub, " skipped.")
      next
    }
    
    samples  <- design_filt$sampleName
    pct_vec  <- as.numeric(pctParent[sub, samples, drop = FALSE])
    
    long_df  <- tibble(sampleName = samples,
                       pct_parent = pct_vec) %>% 
      left_join(design_filt, by = "sampleName") %>% 
      left_join(ab_df,      by = "testId")
    
    if (nrow(long_df) < 4 ||
        sd(long_df$Covid_ab_in_plasma, na.rm = TRUE) == 0) {
      message("Too few DS spike samples for ", sub, " @ ", tp_label)
      next
    }
    
    ## ----  Spearman once, reuse for plot & CSV  -----------------------------
    cor_res <- cor.test(long_df$Covid_ab_in_plasma,
                        long_df$pct_parent,
                        method = "spearman")
    rho  <- unname(cor_res$estimate)
    pval <- cor_res$p.value
    npts <- nrow(long_df)
    
    # collect for summary CSV
    res_tbl[[length(res_tbl) + 1]] <-
      tibble(timePoint = tp_label,
             subset    = sub,
             rho       = rho,
             p_value   = pval,
             n         = npts)
    
    ## ----  Plot & save  ------------------------------------------------------
    g <- make_cor_plot(long_df, sub, tp_label, ds_hex, rho, pval)
    
    file_stub <- paste(tp_dir, make.names(sub), sep = "_")
    out_file  <- file.path(out_dir, paste0(file_stub, ".png"))
    
    ggsave(out_file, plot = g, width = 7, height = 5, dpi = 300)
  }  # ← end subset loop
  
  ## ─── 5b.  Write per-time-point summary CSV  ───────────────────────────────
  if (length(res_tbl)) {
    bind_rows(res_tbl) %>% 
      arrange(p_value) %>% 
      write_csv(file.path(out_dir, "correlation_summary.csv"))
  }
  
  message("✓ Finished DS spike correlations for ", tp_dir)
}  # ← end time-point loop
