###############################################################################
## Manuscript figures (nearSig_v1): Heatmap, Δ-correlation forest, Headliners
###############################################################################
suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
  library(patchwork)
  library(rlang)
  library(scales)
})
########### requires loading data and directories from DS_dysreg_pipeline_manual_subsets.R first ############
## ── paths ──────────────────────────────────────────────────────────────────
fig_dir <- file.path(plot_dir, glue("manuscript_figs_{tag}"))
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

## ── settings ───────────────────────────────────────────────────────────────
alpha_q <- 0.05
tp_levels <- c("T1","T2","T3")
grp_levels <- c(control_label, ds_label)   # e.g., "Control", "Down Syndrome"
ctl  <- control_label
ds   <- ds_label
colnm <- function(prefix, grp) paste0(prefix, ".", grp)   # e.g., "sig_best.Control"

## optional: flag redundancy (you can extend this vector)
redundant_subsets <- c("antigen-specific/CD21+/CD73+/CXCR5+")

## ── helpers reused from your codebase ──────────────────────────────────────
# pull one subset @ TP with gating and add IgG_T3; same logic as earlier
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

# Spearman per subset×tp×group; returns rho, p, n and present flag
spearman_stats_one <- function(df){
  df %>%
    dplyr::group_by(subset, tp, patientType) %>%
    dplyr::summarise(
      n_present = sum(is.finite(pct_parent)),                   # any data after gate?
      present   = n_present > 0,
      n         = sum(is.finite(pct_parent) & is.finite(IgG_T3)),
      ok        = (n >= 3) &&
        (dplyr::n_distinct(IgG_T3) > 1) &&
        (dplyr::n_distinct(pct_parent) > 1),
      rho = if (ok) suppressWarnings(stats::cor(IgG_T3, pct_parent,
                                                method = "spearman",
                                                use    = "complete.obs")) else NA_real_,
      p         = if (ok) suppressWarnings(stats::cor.test(IgG_T3, pct_parent, method = "spearman")$p.value) else NA_real_,
      .groups = "drop"
    )
}

## ---- SETTINGS you asked for ------------------------------------------------

selected_subsets <- c(
  "antigen-specific/CD39+",
  "antigen-specific/CD11c+/CD95+/CD71+",
  "antigen-specific/CXCR3+/CD39+",
  "antigen-specific/CD38+/CD73+/IgG+",
  "antigen-specific/IgD+/CXCR5+",
  "CD4RO+/antigen_specific/OX40+/ICOS+",
  "CD4RO+/antigen_specific/OX40+/CD38+"
)

# keep only those that actually exist in either matrix (skip quietly)
present_ids <- union(rownames(pct_t), rownames(pct_b))
subset_list <- selected_subsets[selected_subsets %in% present_ids]

## ---- BUILD long df & stats (unchanged except for complete.obs already fixed)
heat_df <- purrr::map_dfr(subset_list, function(sid){
  purrr::map_dfr(tp_levels, ~ get_subset_tp(sid, .x))
})

stats_tbl <- spearman_stats_one(heat_df) %>%
  mutate(patientType = factor(patientType, levels = grp_levels),
         tp          = factor(tp, levels = tp_levels)) %>%
  group_by(patientType) %>%
  mutate(q = if (all(is.na(p))) NA_real_ else p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  # label scheme: ** (q<0.01), * (q<0.05), n (q>0.05 & p<0.05)
  mutate(sig_lab = case_when(
    n < 3 | is.na(p) ~ "",
    q < 0.01         ~ "**",
    q < 0.05         ~ "*",
    p < 0.05         ~ "n",
    TRUE             ~ ""
  ))

## ---- FIXED row order = your list (top→bottom as given)
row_order <- rev(subset_list)  # heatmap prints top=first level, so reverse
stats_tbl <- stats_tbl %>%
  mutate(subset = factor(subset, levels = row_order))

## ---- HEATMAP (no category strip, text labels, big size) -------------------
p_heat <- ggplot(stats_tbl, aes(tp, subset)) +
  geom_tile(aes(fill = rho), color = "white", linewidth = 0.3) +
  # "Ø" when no %parent survived >10-event gate
  geom_text(data = subset(stats_tbl, !present), label = "Ø", size = 4.2) +
  # significance labels: **, *, n
  geom_text(aes(label = sig_lab), size = 5.5, fontface = "bold") +
  scale_fill_gradient2(high = "#2166AC", low = "#B2182B", mid = "white",
                       midpoint = 0, limits = c(-1,1), oob = scales::squish,
                       name = expression(rho), na.value = "grey90") +
  facet_grid(. ~ patientType, switch = "x") +
  labs(x = NULL, y = NULL) +
  theme_bw(11) +
  theme(panel.grid = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        legend.position = "right",
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        plot.margin = margin(5, 5, 5, 5))

## ---- SPARKLINE (kept, minimal; shows rho across T1–T3 per row) ------------
spark_df <- stats_tbl %>%
  select(subset, tp, patientType, rho) %>%
  mutate(subset = factor(subset, levels = row_order),
         row_id = as.numeric(subset),
         x      = as.numeric(factor(tp, levels = tp_levels)),
         y      = row_id + 0.35 * pmax(pmin(replace_na(rho, 0), 1), -1))

p_spark <- ggplot(spark_df, aes(x, y, group = interaction(subset, patientType))) +
  geom_path(aes(linetype = patientType), linewidth = 0.6, na.rm = TRUE) +
  geom_point(aes(shape = patientType), size = 1.8, na.rm = TRUE) +
  scale_x_continuous(breaks = 1:3, labels = tp_levels,
                     expand = expansion(mult = c(0.05,0.1))) +
  scale_y_continuous(limits = c(0.5, length(levels(spark_df$subset)) + 0.5),
                     breaks = seq_along(levels(spark_df$subset)),
                     labels = rep("", length(levels(spark_df$subset)))) +
  labs(x = NULL, y = NULL, linetype = NULL, shape = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(),
        legend.position = "bottom",
        plot.margin = margin(5, 5, 5, 5))

## ---- ASSEMBLE (no sidebar) ------------------------------------------------
fig_heatmap <- p_heat + p_spark + patchwork::plot_layout(widths = c(5.3, 1.9))

ggsave(file.path(fig_dir, glue("Fig_heatmap_rho_byGroup_byTP_{tag}.png")),
       fig_heatmap, width = 9.5, height = 6.2, dpi = 300)
ggsave(file.path(fig_dir, glue("Fig_heatmap_rho_byGroup_byTP_{tag}.pdf")),
       fig_heatmap, width = 9.5, height = 6.2)


###############################################################################
## 3) Headliner mini-panels: raw scatter + LM per group with ρ & q badges
###############################################################################
message("• Building headliner slopegraphs…")

# helper: compute stats labels for one subset@tp
corr_label_tbl <- function(sid, tp){
  df <- get_subset_tp(sid, tp)
  spearman_stats_one(df) %>%
    mutate(lab = ifelse(is.na(rho) | is.na(p), "ρ=NA, p=NA",
                        glue("ρ={sprintf('%.2f', rho)}, q={signif(p.adjust(p, 'BH'), 2)}")))
}

# font sizes (tweak if you want)
BASE_SIZE   <- 11   # ggplot base
TITLE_SIZE  <- 15   # panel titles
STATS_SIZE  <- 5.2  # "ρ=…, q=…" labels
MISSING_SIZE<- 6    # "Ø" marker

shorten_subset <- function(x) {
  x %>%
    stringr::str_replace_all("(?i)antigen[-_]specific/", "") %>%  # drop both hyphen/underscore forms
    stringr::str_replace_all("//+", "/")                          # clean any double slashes
}


plot_scatter_one <- function(sid, tp, title_extra = NULL){
  df <- get_subset_tp(sid, tp) %>%
    dplyr::mutate(patientType = factor(patientType, levels = grp_levels))
  
  # 1) NEW: shorten title BEFORE ggplot
  short_sid <- gsub("(?i)antigen[-_]specific/", "", sid, perl = TRUE)
  short_sid <- gsub("//+", "/", short_sid)
  
  lab_tbl <- spearman_stats_one(df) %>%
    dplyr::mutate(
      lab = ifelse(is.na(rho) | is.na(p),
                   "ρ=NA, q=NA",
                   glue::glue("ρ={sprintf('%.2f', rho)}, q={signif(p.adjust(p, 'BH'), 2)}"))
    )
  
  n_any <- df %>%
    dplyr::group_by(patientType) %>%
    dplyr::summarise(present = sum(is.finite(pct_parent)) > 0, .groups = "drop")
  
  df_smooth <- df %>% dplyr::filter(is.finite(IgG_T3), is.finite(pct_parent))
  
  ggplot(df, aes(IgG_T3, pct_parent, color = patientType, fill = patientType)) +
    geom_smooth(data = df_smooth, method = "lm", se = FALSE, linewidth = 0.9, show.legend = FALSE) +
    geom_point(shape = 21, size = 3.2, color = "black", alpha = 0.9, show.legend = FALSE) +
    geom_text(
      data = lab_tbl,
      aes(x = Inf, y = Inf,
          label = lab,
          vjust = ifelse(patientType == control_label, 1.15, 2.35)),
      hjust = 1.03, size = STATS_SIZE, inherit.aes = FALSE
    ) +
    geom_text(
      data = n_any %>% dplyr::filter(!present) %>% dplyr::mutate(x = -Inf, y = -Inf),
      aes(x = x, y = y), label = "Ø", hjust = -0.2, vjust = -0.6,
      size = MISSING_SIZE, inherit.aes = FALSE
    ) +
    scale_colour_manual(values = setNames(c("#4DBBD5", "#E6847D"), grp_levels)) +
    scale_fill_manual(values   = setNames(c("#4DBBD5", "#E6847D"), grp_levels)) +
    # 2) CHANGED: use short_sid inside labs(), no assignment here
    labs(title = paste0(short_sid, if (!is.null(title_extra)) paste0("  ", title_extra) else ""),
         x = "log2 Spike-IgG (T3)", y = "% parent") +
    theme_bw(BASE_SIZE) +
    theme(plot.title = element_text(size = TITLE_SIZE, face = "bold"))
}




# Four headliners
sid1 <- "antigen-specific/CD39+"
sid2 <- "antigen-specific/CD11c+/CD95+/CD71+"
sid3 <- "antigen-specific/CD38+/CD73+/IgG+"
sid4 <- "antigen-specific/IgD+/CXCR5+"

p1 <- plot_scatter_one(sid1, "T2", "(TC↓ vs DS flat @T2)")
p2 <- plot_scatter_one(sid2, "T2", "(TC↓ vs DS flat @T2)")
p3 <- plot_scatter_one(sid3, "T3", "(present TC, Ø in DS @T3)")

# For the time-shift, show T1 and T3 side-by-side
p4a <- plot_scatter_one(sid4, "T1", "(TC strongest @T1)")
p4b <- plot_scatter_one(sid4, "T3", "(DS strongest @T3)")
p4 <- p4a + p4b + plot_layout(ncol = 2, widths = c(1,1))

# five separate panels for readability
fig_headliners <- (p1 | p2 | p3) /
  (p4a | p4b | patchwork::plot_spacer())

ggsave(file.path(fig_dir, glue("Fig_headliners_{tag}.png")), fig_headliners,
       width = 16, height = 9, dpi = 300)
ggsave(file.path(fig_dir, glue("Fig_headliners_{tag}.pdf")), fig_headliners,
       width = 16, height = 9)


message("✓ Wrote figures to: ", fig_dir)
