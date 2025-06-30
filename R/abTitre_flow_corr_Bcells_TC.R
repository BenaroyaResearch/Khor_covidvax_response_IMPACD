###############################################################################
##  B‑CELL ANTIGEN‑SPEC CORRELATIONS  –  Controls, T3
###############################################################################
library(tidyverse)
library(readxl)
library(ggpubr)
library(stringr)

## ─── 1.  COLOURS ─────────────────────────────────────────────────────────────
colors <- c("Control" = "#4DBBD5",
            "Down Syndrome" = "#E6847D")

ctrl_hex <- colors["Control"]   # <- use this for Control‑only fill colour

## ─── 2.  PATHS (unchanged) ───────────────────────────────────────────────────
base_flow_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB"
tp_dir   <- "antigen-specific_T3"
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Bcell_corr_plots"

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## ─── 3.  LOAD DATA (unchanged) ───────────────────────────────────────────────
load(rdata_file)
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)

## helper: Control filter once
ctrl_design <- design %>% filter(patientType == "Control", timePoint == "T3")

## ─── 4.  LOOKUP & Excel hits (unchanged) ─────────────────────────────────────
node_df <- as.data.frame(matrices$node); node_df$node_id <- rownames(node_df)
node_df$excel_path <- paste0(node_df$compartment, "/", node_df$pathInCompartment)
antigen_tbl <- filter(node_df, grepl("antigen", compartment, ignore.case = TRUE))

hit_paths <- read_xlsx(
  list.files(file.path(base_flow_path, tp_dir, "modifierAnalysis"),
             "\\.xlsx$", full.names = TRUE)[1]
) %>% pull(subset) %>% unique()

hit_ids <- antigen_tbl %>% filter(excel_path %in% hit_paths) %>% pull(node_id)
if (!any(hit_ids %in% rownames(pctParent)))                                       
  hit_ids <- antigen_tbl %>% filter(excel_path %in% hit_paths) %>% pull(excel_path)

## ─── 5.  OUTPUT DIR ──────────────────────────────────────────────────────────
out_dir <- file.path(out_dir, "Control_only", tp_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()

## ─── 6.  MAIN LOOP  –  Control only ─────────────────────────────────────────
for (sid in hit_ids) {
  
  if (!sid %in% rownames(pctParent)) next
  
  samples <- ctrl_design$sampleName
  pct_vec <- as.numeric(pctParent[sid, samples])
  
  long_df <- tibble(sampleName = samples,
                    pct_parent = pct_vec) %>%
    left_join(ctrl_design, by = "sampleName") %>%
    left_join(ab_df,       by = "testId")      %>%
    filter(!is.na(Covid_ab_in_plasma))
  
  if (nrow(long_df) < 4 || sd(long_df$Covid_ab_in_plasma) == 0) next
  
  cor_res <- cor.test(long_df$Covid_ab_in_plasma,
                      long_df$pct_parent,
                      method = "spearman")
  
  summary_rows[[length(summary_rows) + 1]] <-
    tibble(subset = sid,
           rho    = unname(cor_res$estimate),
           p_value = cor_res$p.value,
           n = nrow(long_df))
  
  g <- ggplot(long_df, aes(Covid_ab_in_plasma, pct_parent)) +
    geom_smooth(method = "lm", se = FALSE, colour = "grey40") +
    geom_point(shape = 21, size = 3, fill = ctrl_hex,
               colour = "black", alpha = 0.85) +
    annotate("text", x = Inf, y = Inf, hjust = 2.05, vjust = 2.05,
             label = sprintf("ρ = %.2f\nP = %.3g",
                             cor_res$estimate, cor_res$p.value), size = 4) +
    labs(title = paste(sid, "- Control"),
         x = "Covid Ab titre", y = "% parent (flow)") +
    theme_bw()
  
  ggsave(file.path(out_dir, paste0("CONTROL_", make.names(sid), ".png")),
         plot = g, width = 7, height = 5, dpi = 300)
}

## ─── 7.  SUMMARY CSV ────────────────────────────────────────────────────────
if (length(summary_rows)) {
  bind_rows(summary_rows) %>% arrange(p_value) %>%
    write_csv(file.path(out_dir, "Control_correlation_summary.csv"))
}

message("✓ Finished Control‑only plots for antigen‑specific T3")
