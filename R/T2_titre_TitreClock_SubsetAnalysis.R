# ============================
# Terminal-node frequencies (per lineage) + single polar plot (T2 TC subsets)
# ============================
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr)
  library(tibble); library(ggplot2); library(scales)
})

# ---- Paths ----
in_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig.csv"

out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_csv <- file.path(out_dir, "terminalNode_freq_by_lineage_T2_TC.csv")
png_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage_T2_TC.png")
pdf_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage_T2_TC.pdf")

# ---- Palette (lineage) ----
pal_lineage2 <- c(
  "Bcells"  = "#7788DD",
  "CD8Teff" = "#88CCEE",
  "CD4Teff" = "#DDCC77",
  "CD4Treg" = "#1B9E77",  # deep teal (replacement)
  "NK"      = "#BF6A40",
  "pDC"     = "#AA44CC"
)



# ---- Read & validate ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)

# Accept either `lineage` (expected for this T2 table) or `lineage2` (older tables)
if ("lineage" %in% names(df)) {
  df <- df %>% mutate(lineage2 = lineage)
} else if (!("lineage2" %in% names(df))) {
  stop("Missing required lineage column: expected 'lineage' (preferred) or 'lineage2'.")
}

needed <- c("lineage2", "terminal_node", "subset")
miss   <- setdiff(needed, names(df))
if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

clean_chr <- function(x) stringr::str_squish(as.character(x))
df <- df %>% mutate(
  lineage2      = clean_chr(lineage2),
  terminal_node = clean_chr(terminal_node),
  subset        = clean_chr(subset)
)

# Optional: restrict to palette-defined lineages (prevents “mystery” legend entries)
df <- df %>% filter(lineage2 %in% names(pal_lineage2))

# # ---- Frequencies (row counts as-is; denom = all rows within lineage2) ----
# freq_tbl <- df %>%
#   filter(lineage2 != "", terminal_node != "") %>%
#   group_by(lineage2) %>% mutate(denom_lineage2 = n()) %>%
#   group_by(lineage2, terminal_node, denom_lineage2) %>%
#   summarise(n = n(), .groups = "drop") %>%
#   mutate(prop = n / denom_lineage2)

# ---- Frequencies ----
freq_tbl <- df %>%
  filter(lineage2 != "", terminal_node != "") %>%
  group_by(lineage2, terminal_node) %>%
  summarise(n = n(), .groups = "drop")

# ---- DROP rare combos: n < 4 ----
freq_tbl <- freq_tbl %>%
  filter(n >= 4)

# ---- Recompute denom + prop AFTER filtering (so plot proportions are consistent) ----
freq_tbl <- freq_tbl %>%
  group_by(lineage2) %>%
  mutate(
    denom_lineage2 = sum(n),
    prop = n / denom_lineage2
  ) %>%
  ungroup()


readr::write_csv(freq_tbl %>% arrange(lineage2, desc(prop), terminal_node), freq_csv)

# ---- Order nodes by overall max proportion ----
node_order <- freq_tbl %>%
  group_by(terminal_node) %>%
  summarise(max_prop = max(prop), .groups = "drop") %>%
  arrange(desc(max_prop), terminal_node) %>%
  pull(terminal_node)

# ---- Staggered x positions (centered per node) ----
lineage_levels <- names(pal_lineage2)
offset_map <- c(-0.175, -0.105, -0.035, 0.035, 0.105, 0.175)
names(offset_map) <- lineage_levels

w <- 0.7

plot_dat <- freq_tbl %>%
  mutate(
    lineage2      = factor(lineage2, levels = lineage_levels),
    terminal_node = factor(terminal_node, levels = node_order),
    x_base        = as.numeric(terminal_node),
    x_pos         = x_base + as.numeric(offset_map[as.character(lineage2)])
  )

# ---- Rings ----
ring_breaks <- c(0.10, 0.30, 0.50, 0.70, 0.90, 1.00)

# ---- Plot ----
p <- ggplot(plot_dat) +
  geom_col(
    aes(x = x_pos, y = prop, fill = lineage2,
        group = interaction(terminal_node, lineage2)),
    width = w,
    color = "black",
    linewidth = 0.3,
    alpha = 0.8
  ) +
  coord_polar() +
  coord_polar(clip = "off") +   # optional but helps avoid edge clipping artifacts
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +
  scale_y_continuous(
    limits = c(0, 1.02),
    breaks = ring_breaks,
    minor_breaks = NULL,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    breaks = seq_along(node_order),
    labels = node_order,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(title = "TitreClock (T2, TC): Terminal-node frequency within each lineage", x = NULL, y = NULL) +
  theme_bw() +
  theme(
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.7),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor.x = element_blank(),
    plot.title   = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text.x  = element_text(size = 20, face = "bold", margin = margin(t = 6)),
    axis.text.y  = element_text(size = 16),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 15)
  )

ggsave(png_out, plot = p, width = 15, height = 13, dpi = 500)
ggsave(pdf_out, plot = p, width = 15, height = 13)

message("Wrote table: ", freq_csv)
message("Wrote plot:  ", png_out)
message("Wrote plot:  ", pdf_out)
