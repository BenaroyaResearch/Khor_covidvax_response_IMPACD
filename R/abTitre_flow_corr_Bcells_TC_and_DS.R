###############################################################################
##  DS vs Control correlations – antigen‑specific B‑cells @ T3  (June 2025)
###############################################################################
library(tidyverse)
library(readxl)
library(ggpubr)
library(stringr)

## ─── 1.  COLOURS ─────────────────────────────────────────────────────────────
colors <- c("Control" = "#4DBBD5",
            "Down Syndrome" = "#E6847D")

## ─── 2.  PATHS ───────────────────────────────────────────────────────────────
base_flow_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB"
tp_folder      <- "antigen-specific_T3"
out_base_path  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Bcell_corr_plots"

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

## ─── 3.  LOAD DATA ───────────────────────────────────────────────────────────
load(rdata_file)                    # matrices$pctParent, matrices$design
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))

# detect grouping column once
group_col <- if ("patientType" %in% names(design)) {
  "patientType"
} else if ("studyGroup" %in% names(design)) {
  "studyGroup"
} else {
  stop("Neither 'patientType' nor 'studyGroup' column found in design.")
}

ab_df <- read_csv(ab_file, show_col_types = FALSE)

## ─── 4.  LOOKUP: Excel path → node_id ────────────────────────────────────────
node_df <- as.data.frame(matrices$node)
node_df$node_id    <- rownames(node_df)
node_df$excel_path <- paste0(node_df$compartment, "/", node_df$pathInCompartment)
antigen_tbl        <- filter(node_df, grepl("antigen", compartment, ignore.case = TRUE))

## ─── 5.  Excel “hit” subsets ─────────────────────────────────────────────────
xlsx_files <- list.files(file.path(base_flow_path, tp_folder, "modifierAnalysis"),
                         pattern = "\\.xlsx$", full.names = TRUE)
xlsx_files <- xlsx_files[!grepl("~\\$", basename(xlsx_files))]   # drop temp files
if (!length(xlsx_files)) stop("No modifierAnalysis .xlsx found.")

hit_paths <- read_xlsx(xlsx_files[1]) %>% pull(subset) %>% unique()

hit_ids <- antigen_tbl %>%
  filter(excel_path %in% hit_paths) %>%
  pull(node_id)

# if pctParent stores paths, switch
if (!any(hit_ids %in% rownames(pctParent))) {
  hit_ids <- antigen_tbl %>%
    filter(excel_path %in% hit_paths) %>%
    pull(excel_path)
}

if (!length(hit_ids)) stop("No antigen‑specific hits found in pctParent.")

## ─── 6.  OUTPUT DIR ─────────────────────────────────────────────────────────
out_dir <- file.path(out_base_path, "DUAL_overlay", tp_folder)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ─── 7.  MAIN LOOP ───────────────────────────────────────────────────────────
summary_rows <- list()

for (sid in hit_ids) {
  
  if (!sid %in% rownames(pctParent)) next   # safety
  
  # samples & %parent vector
  samples  <- colnames(pctParent)
  pct_vec  <- as.numeric(pctParent[sid, ])
  
  long_df <- tibble(sampleName = samples,
                    pct_parent = pct_vec) %>%
    left_join(design, by = "sampleName") %>%
    left_join(ab_df,   by = "testId")   %>%
    filter(timePoint == "T3",
           .data[[group_col]] %in% c("Control", "Down Syndrome"),
           !is.na(Covid_ab_in_plasma))
  
  if (n_distinct(long_df[[group_col]]) < 2) next
  if (nrow(long_df) < 4 ||
      sd(long_df$Covid_ab_in_plasma) == 0) next
  
  # Spearman per group
  stats <- long_df %>%
    group_by(.data[[group_col]]) %>%
    summarise(
      rho  = cor(Covid_ab_in_plasma, pct_parent,
                 method = "spearman", use = "complete.obs"),
      pval = cor.test(Covid_ab_in_plasma, pct_parent,
                      method = "spearman")$p.value,
      n    = n(),
              .groups = "drop") %>%
    mutate(subset = sid, .before = 1)
  
  summary_rows[[length(summary_rows) + 1]] <- stats
  
  # build plot
  lbl <- paste(stats[[group_col]],
               sprintf("ρ=%.2f, P=%.3g", stats$rho, stats$pval),
               collapse = "\n")
  
  g <- ggplot(long_df,
              aes(Covid_ab_in_plasma, pct_parent,
                  colour = .data[[group_col]], fill = .data[[group_col]])) +
    geom_smooth(method = "lm", se = FALSE) +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = colors) +
    scale_fill_manual(values   = colors) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
             label = lbl, size = 3.5) +
    labs(title = paste(sid, "- DS vs Control"),
         x = "Covid Ab titre",
         y = "% parent (flow)") +
    theme_bw() +
    theme(legend.position = "bottom")
  
  ggsave(file.path(out_dir, paste0("DUAL_", make.names(sid), ".png")),
         plot = g, width = 7, height = 5, dpi = 300)
}

## ─── 8.  SUMMARY CSV ─────────────────────────────────────────────────────────
if (length(summary_rows)) {
  bind_rows(summary_rows) %>%
    arrange(pval) %>%
    write_csv(file.path(out_dir, "correlation_summary.csv"))
}


