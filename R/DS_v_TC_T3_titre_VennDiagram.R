

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(ggforce)
  library(ggrepel)
  library(tidyr)
})

# ------------------------------#
#   INPUT + PREPROCESSING       #
# ------------------------------#

csv_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/DS_TC_Flow_titre_VennDiagram_20251204.csv"  # adjust path

raw <- read_csv(csv_fp, show_col_types = FALSE) %>%
  mutate(
    timePoint   = factor(timePoint, levels = c("T1", "T2", "T3")),
    # strip everything up to and including "antigen_specific/"
    label_clean = str_replace(subset, ".*antigen_specific/", "")
  )

# Group-specific FDR filtering:
#   TC: FDR < 0.05
#   DS: keep all
fdr_thresh_TC <- 0.05

dat_TC <- raw %>%
  filter(Group == "TC", FDR_screen < fdr_thresh_TC)

dat_DS <- raw %>%
  filter(Group == "DS")   # no FDR filter

dat_filt <- bind_rows(dat_TC, dat_DS)

# Determine membership per timepoint
venn_all <- dat_filt %>%
  group_by(timePoint, label_clean, lineage2) %>%
  summarise(
    in_TC = any(Group == "TC"),
    in_DS = any(Group == "DS"),
    .groups = "drop"
  ) %>%
  mutate(
    region = case_when(
      in_TC & in_DS ~ "both",
      in_TC & !in_DS ~ "TC_only",
      !in_TC & in_DS ~ "DS_only",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(region))

# lineage colours (dark, readable on white)
pal_lineage2 <- c(
  "Bcells"  = "#00008B",  # dark blue
  "CD4Teff" = "#B8860B"   # dark goldenrod
)

# ------------------------------#
#     PLOTTING FUNCTION         #
# ------------------------------#
make_venn_for_timepoint <- function(tp_label) {
  df_tp <- venn_all %>% filter(timePoint == tp_label)
  if (nrow(df_tp) == 0) {
    return(
      ggplot() +
        theme_void() +
        ggtitle(paste("No titre-correlated subsets at", tp_label))
    )
  }
  
  # Geometry
  R_circle <- 1.6        # larger radius
  cx_TC    <- -1.2
  cx_DS    <-  1.2
  cx_both  <-  0.0       # unused (no overlap)
  y_span   <- 1.3        # vertical range for labels inside circle
  
  # Assign coordinates per region
  df_tp <- df_tp %>%
    group_by(region) %>%
    arrange(lineage2, label_clean, .by_group = TRUE) %>%
    mutate(
      # y positions: if only 1 label in this region, put it at 0;
      # otherwise, spread evenly from +y_span to -y_span
      y = if (dplyr::n() == 1) {
        0
      } else {
        seq(from = y_span, to = -y_span, length.out = dplyr::n())
      }
    ) %>%
    ungroup() %>%
    mutate(
      x = case_when(
        region == "TC_only" ~ cx_TC,
        region == "DS_only" ~ cx_DS,
        region == "both"    ~ cx_both
      )
    )
  
  # Circle centers
  centers <- tibble::tibble(
    group = c("TC", "DS"),
    x0    = c(cx_TC, cx_DS),
    y0    = c(0, 0)
  )
  
  # Counts per region
  counts <- df_tp %>%
    group_by(region) %>%
    summarise(n = n(), .groups = "drop")
  
  n_TC_only <- counts$n[counts$region == "TC_only"]
  n_DS_only <- counts$n[counts$region == "DS_only"]
  n_TC_only <- ifelse(length(n_TC_only) == 0, 0, n_TC_only)
  n_DS_only <- ifelse(length(n_DS_only) == 0, 0, n_DS_only)
  
  # Manual lineage key (top-left)
  lineage_label_df <- tibble::tibble(
    lineage2 = c("Bcells", "CD4Teff"),
    x        = c(-2.7, -2.7),
    y        = c(1.8, 1.6),
    label    = c("Bcells", "CD4Teff")
  )
  
  p <- ggplot() +
    # TC circle
    ggforce::geom_circle(
      data = centers[centers$group == "TC", ],
      aes(x0 = x0, y0 = y0, r = R_circle),
      inherit.aes = FALSE,
      size   = 0.7,
      colour = "#0533ff",
      fill   = NA
    ) +
    # DS circle
    ggforce::geom_circle(
      data = centers[centers$group == "DS", ],
      aes(x0 = x0, y0 = y0, r = R_circle),
      inherit.aes = FALSE,
      size   = 0.7,
      colour = "#ff2600",
      fill   = NA
    ) +
    # n = counts below circles
    annotate(
      "text",
      x = cx_TC,
      y = -R_circle - 0.25,
      label = paste0("n = ", n_TC_only),
      colour = "#0533ff",
      size = 3
    ) +
    annotate(
      "text",
      x = cx_DS,
      y = -R_circle - 0.25,
      label = paste0("n = ", n_DS_only),
      colour = "#ff2600",
      size = 3
    ) +
    # points anchoring labels
    geom_point(
      data = df_tp,
      aes(x = x, y = y, colour = lineage2),
      size = 0.8,
      alpha = 0.4,
      show.legend = FALSE
    ) +
    # subset labels (small, dark)
    ggrepel::geom_text_repel(
      data = df_tp,
      aes(x = x, y = y, label = label_clean, colour = lineage2),
      size          = 1.8,
      max.overlaps  = Inf,
      box.padding   = 0.15,
      point.padding = 0.05,
      segment.size  = 0.2,
      segment.alpha = 0.5,
      show.legend   = FALSE
    ) +
    # lineage key
    geom_text(
      data = lineage_label_df,
      aes(x = x, y = y, label = label, colour = lineage2),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 3
    ) +
    scale_colour_manual(
      values = pal_lineage2,
      guide  = "none"
    ) +
    coord_equal(
      xlim   = c(-3, 3),
      ylim   = c(-2.1, 2.1),
      expand = FALSE
    ) +
    theme_void() +
    theme(
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      plot.title       = element_text(size = 14, face = "bold", hjust = 0.5)
    ) +
    ggtitle(paste("Titre-correlated subsets, time point", tp_label))
  
  return(p)
}



# ------------------------------#
#     MAKE / SAVE EACH PLOT     #
# ------------------------------#

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow"

# (optional, but nice: create dir if it doesn't exist)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

for (tp in levels(venn_all$timePoint)) {
  p_tp <- make_venn_for_timepoint(tp)
  
  ggsave(
    filename = file.path(out_dir, paste0("Venn_DS_vs_TC_T3_titre_", tp, ".pdf")),
    plot     = p_tp,
    width    = 5,
    height   = 5
  )
  ggsave(
    filename = file.path(out_dir, paste0("Venn_DS_vs_TC_T3_titre_", tp, ".png")),
    plot     = p_tp,
    width    = 5,
    height   = 5,
    dpi      = 300
  )
}
