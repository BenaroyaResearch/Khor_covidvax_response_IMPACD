# ============================TitreClock================================================================================

# ============================
# Terminal-node frequencies (per lineage2) + single polar plot
# ============================
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr)
  library(tibble); library(ggplot2); library(scales)
})

# ---- Paths ----
in_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED.csv"
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_csv <- file.path(out_dir, "terminalNode_freq_by_lineage2.csv")
png_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis.png")
pdf_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis.pdf")

# ---- Palette (lineage2) ----
pal_lineage2 <- c(
  "Bcells"  = "#7788DD",
  "CD8" = "#88CCEE",
  "CD4" = "#DDCC77",
  "NK"      = "#BF6A40",
   "NKT"     = "#55BF40"
)

# ---- Read & validate ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)
needed <- c("lineage2","terminal_node","subset")
miss   <- setdiff(needed, names(df))
if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

clean_chr <- function(x) stringr::str_squish(as.character(x))
df <- df %>% mutate(
  lineage2      = clean_chr(lineage2),
  terminal_node = clean_chr(terminal_node),
  subset        = clean_chr(subset)
)#%>% 
  #filter(!(lineage2 %in% c("NK","NKT")))   # <— add this line

# ---- Frequencies (row counts as-is; denom = all rows within lineage2) ----
freq_tbl <- df %>%
  filter(lineage2 != "", terminal_node != "") %>%
  group_by(lineage2) %>% mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, terminal_node, denom_lineage2) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2)

readr::write_csv(freq_tbl %>% arrange(lineage2, desc(prop), terminal_node), freq_csv)

# ---- Order nodes by overall max proportion ----
node_order <- freq_tbl %>%
  group_by(terminal_node) %>%
  summarise(max_prop = max(prop), .groups = "drop") %>%
  arrange(desc(max_prop), terminal_node) %>%
  pull(terminal_node)

# ---- Staggered x positions (still centered per node) ----
lineage_levels <- names(pal_lineage2)
#offset_map <- c(-0.18, -0.09, 0, 0.09, 0.18)  # small angular nudges
# after (fatter wedges, gentler nudge)
offset_map <- c(-0.14, -0.07, 0, 0.07, 0.14)
w <- 0.7
names(offset_map) <- lineage_levels

plot_dat <- freq_tbl %>%
  mutate(
    lineage2      = factor(lineage2, levels = lineage_levels),
    terminal_node = factor(terminal_node, levels = node_order),
    x_base        = as.numeric(terminal_node),
    x_pos         = x_base + as.numeric(offset_map[as.character(lineage2)])
  )

# ---- Bullseye rings at 20/40/80/100 ----
ring_breaks <- c(0.30, 0.60,0.90)
# Replace your label_map lines with this:
# labs_in  <- levels(plot_dat$x_label)
# labs_out <- sub("[+＋]+\\s*$", "", sub("^.*\\|\\s*", "", labs_in))  # drop lineage, then trailing +/＋
# names(labs_out) <- labs_in
# ---- Plot (axis labels used; no geom_text outside) ----
p <- ggplot(plot_dat) +
  geom_col(
    aes(x = x_pos, y = prop, fill = lineage2, 
        group = interaction(terminal_node, lineage2)),
    width = w,
    color = "black",      # thin black stroke
    linewidth = 0.3,
    alpha = 0.8          # semi-transparent fill so overlaps show
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +  # <— was scale_color_manual
  scale_y_continuous(
    limits = c(0, .95),
    breaks = ring_breaks,
    #labels = scales::percent_format(accuracy = 1),
    minor_breaks = NULL,
    expand = expansion(mult = c(0, 0))
  ) +
  # scale_x_discrete(labels = labs_out) +   # <— show only terminal_node on axis
  # labs(
  #   title = "Immune Age: Terminal-node frequency within each lineage",
  #   x = NULL, y = NULL
  # ) +
   scale_x_continuous(
    breaks = seq_along(node_order),
    labels = node_order,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(title = "TitreClock: Terminal-node frequency within each lineage", x = NULL, y = NULL) +
    
    theme_bw() +
      theme(
        panel.grid.major.y = element_line(color = "grey80", linewidth = 0.7),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
        panel.grid.minor.x = element_blank(),
        
    plot.title   = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text.x  = element_text(size = 20, face = "bold", margin = margin(t = 6)),  # nudge labels off ring
    axis.text.y  = element_text(size = 16),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 15)
  )

ggsave(png_out, plot = p, width = 15, height = 13, dpi = 500)
ggsave(pdf_out, plot = p, width = 15, height = 13)
message("Wrote table: ", freq_csv)
message("Wrote plot:  ", png_out)
message("Wrote plot:  ", pdf_out)

# ============================
# Modifier-node frequencies (pooled modifier_1 & modifier_2) by lineage2
# Plot filters out modifiers with prop < 0.10
# ============================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(tibble); library(ggplot2); library(scales)
})

# ---- Paths ----
in_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED.csv"
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_csv <- file.path(out_dir, "modifierNode_freq_by_lineage2.csv")
png_out  <- file.path(out_dir, "circular_modifierNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis_prop10.png")
pdf_out  <- file.path(out_dir, "circular_modifierNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis_prop10.pdf")

# ---- Palette for lineage2 ----
pal_lineage2 <- c(
  "Bcells"  = "#7788DD",
  "CD8" = "#88CCEE",
  "CD4" = "#DDCC77",
   "NK"      = "#BF6A40",
  "NKT"     = "#55BF40"
)

# ---- Read & validate ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)
needed <- c("lineage2","modifier_1","modifier_2","subset")
miss   <- setdiff(needed, names(df))
if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

clean_chr <- function(x) stringr::str_squish(as.character(x))
df <- df %>%
  mutate(
    lineage2   = clean_chr(lineage2),
    modifier_1 = clean_chr(modifier_1),
    modifier_2 = clean_chr(modifier_2),
    subset     = clean_chr(subset)
  )#%>% 
  #filter(!(lineage2 %in% c("NK","NKT")))   # <— add this line

# ---- Pool modifiers: each non-empty modifier counts as one occurrence
mods_long <- df %>%
  select(lineage2, subset, modifier_1, modifier_2) %>%
  pivot_longer(
    cols = c(modifier_1, modifier_2),
    names_to = "modifier_slot",
    values_to = "modifier_node",
    values_drop_na = FALSE
  ) %>%
  mutate(modifier_node = clean_chr(modifier_node)) %>%
  filter(!is.na(modifier_node), modifier_node != "", modifier_node != "NA")

# ---- Frequencies (denominator = total modifier OCCURRENCES per lineage2)
freq_tbl <- mods_long %>%
  filter(lineage2 != "") %>%
  group_by(lineage2) %>%
  mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, modifier_node, denom_lineage2, .add = FALSE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2)

# Write the full frequency table (unfiltered)
readr::write_csv(freq_tbl %>% arrange(lineage2, desc(prop), modifier_node), freq_csv)

# ---- === Plot filter: keep only modifiers with prop >= 0.10 ===
freq_plot <- freq_tbl %>% filter(prop >= 0.06)
if (nrow(freq_plot) == 0) {
  stop("Nothing to plot: all modifiers have prop < 0.10 after pooling modifier_1/modifier_2.")
}

# Order modifier nodes for plotting (based on filtered set)
node_order <- freq_plot %>%
  group_by(modifier_node) %>%
  summarise(max_prop = max(prop), .groups = "drop") %>%
  arrange(desc(max_prop), modifier_node) %>%
  pull(modifier_node)

# ---- Prepare plotting data with slight angular staggering per lineage
lineage_levels <- names(pal_lineage2)
offset_map <- c(-0.14, -0.07, 0, 0.07, 0.14)  # small nudges
names(offset_map) <- lineage_levels

plot_dat <- freq_plot %>%
  mutate(
    lineage2      = factor(lineage2, levels = lineage_levels),
    modifier_node = factor(modifier_node, levels = node_order),
    x_base        = as.numeric(modifier_node),
    x_pos         = x_base + as.numeric(offset_map[as.character(lineage2)])
  )

# ---- Bullseye rings: 20/40/80/100
ring_breaks <- c(0.20, 0.40, 0.60)

# ---- Plot (labels on axis; thick staggered outlines)
p <- ggplot(plot_dat) +
  geom_col(
    aes(x = x_pos, y = prop, fill = lineage2, 
        group = interaction(modifier_node, lineage2)),
    width = .7,
    color = "black",      # thin black stroke
    linewidth = 0.3,
    alpha = 0.8          # semi-transparent fill so overlaps show
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +  # <— was scale_color_manual
  scale_y_continuous(
    limits = c(0, .6),
    breaks = ring_breaks,
    #labels = scales::percent_format(accuracy = 1),
    minor_breaks = NULL,
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_x_continuous(
    breaks  = seq_along(node_order),
    labels  = node_order,
    expand  = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    title = "TitreClock: Modifier-node frequency within each lineage",
    x = NULL, y = NULL
  ) +
  theme_bw() +
  theme(
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.7),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor.x = element_blank(),
    
    plot.title   = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text.x  = element_text(size = 19, face = "bold", margin = margin(t = 6)),
    axis.text.y  = element_text(size = 16),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 15)
  )

# ---- Save
ggsave(png_out, plot = p, width = 15, height = 13, dpi = 500)
ggsave(pdf_out, plot = p, width = 15, height = 13)

message("Wrote table (unfiltered): ", freq_csv)
message("Wrote plot: ", png_out)
message("Wrote plot: ", pdf_out)

# ============================ImmuneAgeClock================================================================================
# ============================
# Immune-age: terminal_node frequencies by lineage2
# Polar plot: thicker outlines, slight staggering, rings at 20/40/80/100
#excluding NK and NKT cells for now
# ============================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(stringr)
  library(tibble); library(ggplot2); library(scales)
})

# ---- Paths ----
in_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED_uniqueRootTerminal.csv"
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_csv <- file.path(out_dir, "terminalNode_freq_by_lineage2_ImmuneAge.csv")
png_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_ImmuneAge_OUTLINE_STAGGER_labelsAxis.png")
pdf_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_ImmuneAge_OUTLINE_STAGGER_labelsAxis.pdf")

# ---- Palette (lineage2) ----
# pal_lineage2 <- c(
#   "Bcells"  = "#7788DD",
#   "CD8" = "#88CCEE",
#   "CD4" = "#DDCC77",
#   "NK"      = "#BF6A40",
#   "NKT"     = "#55BF40"
# )

# --- restrict palette/levels to what remains ---
pal_lineage2 <- c(
  "Bcells"  = "#7788DD",
  "CD8" = "#88CCEE",
  "CD4" = "#DDCC77"
  #"NK"      = "#BF6A40",
  #"NKT"     = "#55BF40"
)
lineage_levels <- setdiff(names(pal_lineage2), c("NK","NKT"))   # <— drop NK/NKT
pal_use <- pal_lineage2[lineage_levels]


# ---- Read & validate ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)
needed <- c("lineage2","terminal_node","subset")
miss   <- setdiff(needed, names(df))
if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

clean_chr <- function(x) stringr::str_squish(as.character(x))
# df <- df %>% mutate(
#   lineage2      = clean_chr(lineage2),
#   terminal_node = clean_chr(terminal_node),
#   subset        = clean_chr(subset)
# )

# --- after reading/cleaning df, exclude NK/NKT ---
df <- df %>%
  mutate(
    lineage2      = stringr::str_squish(as.character(lineage2)),
    terminal_node = stringr::str_squish(as.character(terminal_node)),
    subset        = stringr::str_squish(as.character(subset))
  ) %>%
  filter(!(lineage2 %in% c("NK", "NKT")))   # <— EXCLUDE HERE

# ---- Frequencies (row counts as-is; denom = all rows within lineage2) ----
freq_tbl <- df %>%
  filter(lineage2 != "", terminal_node != "") %>%
  group_by(lineage2) %>% mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, terminal_node, denom_lineage2) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2)
# keep writing the full table if you want
# readr::write_csv(freq_tbl, freq_csv)

# MINIMAL FILTER: drop rows with n == 1 before plotting
freq_tbl <- dplyr::filter(freq_tbl, n > 1)

# Write frequency table
readr::write_csv(freq_tbl %>% arrange(lineage2, desc(prop), terminal_node), freq_csv)

# ---- Order nodes by overall max proportion (visual priority) ----
node_order <- freq_tbl %>%
  group_by(terminal_node) %>%
  summarise(max_prop = max(prop), .groups = "drop") %>%
  arrange(desc(max_prop), terminal_node) %>%
  pull(terminal_node)

# ---- Prepare plotting data with slight angular staggering per lineage ----
lineage_levels <- names(pal_lineage2)
offset_map <- c(-0.14, -0.07, 0, 0.07, 0.14); names(offset_map) <- lineage_levels

# plot_dat <- freq_tbl %>%
#   mutate(
#     lineage2      = factor(lineage2, levels = lineage_levels),
#     terminal_node = factor(terminal_node, levels = node_order),
#     x_base        = as.numeric(terminal_node),
#     x_pos         = x_base + as.numeric(offset_map[as.character(lineage2)])
#   )

# when setting factors for plotting
plot_dat <- freq_tbl %>%
  mutate(
    lineage2      = factor(lineage2, levels = lineage_levels),  # uses pal_use levels
    terminal_node = factor(terminal_node, levels = node_order),
    x_base        = as.numeric(terminal_node),
    x_pos         = x_base + c(-0.18, -0.09, 0)[as.integer(lineage2)]  # <— 3 offsets now
  )

# ---- Bullseye rings: 20/40/80/100 ----
ring_breaks <- c(0.10, 0.20, 0.30)

# ---- Plot ----

  p <- ggplot(plot_dat) +
  geom_col(
    aes(x = x_pos, y = prop, fill = lineage2, 
        group = interaction(terminal_node, lineage2)),
    width = 0.7,
    color = "black",      # thin black stroke
    linewidth = 0.3,
    alpha = 0.80         # semi-transparent fill so overlaps show
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +  # <— was scale_color_manual
  scale_x_continuous(
    breaks  = seq_along(node_order),
    labels  = node_order,
    expand  = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    title = "Immune-Age: Terminal-node frequency within each lineage",
    x = NULL, y = NULL
  ) +
  theme_bw() +
  theme(
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.7),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor.x = element_blank(),
    plot.title   = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text.x  = element_text(size = 21, face = "bold", margin = margin(t = 6)),
    axis.text.y  = element_text(size = 16),
    legend.title = element_text(size = 20, face = "bold"),
    legend.text  = element_text(size = 20)
  )

# ---- Save ----
ggsave(png_out, plot = p, width = 15, height = 13, dpi = 500)
ggsave(pdf_out, plot = p, width = 15, height = 13)

message("Wrote table: ", freq_csv)
message("Wrote plot:  ", png_out)
message("Wrote plot:  ", pdf_out)


# ============================
# Modifier-node frequencies (pooled modifier_1 & modifier_2) by lineage2
# Plot filters out modifiers with prop < 0.10
# ============================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(tibble); library(ggplot2); library(scales)
})

# ---- Paths ----
in_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED_uniqueRootTerminal.csv"
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_csv <- file.path(out_dir, "modifierNode_freq_by_lineage2.csv")
png_out  <- file.path(out_dir, "circular_modifierNode_prop_by_lineage2_ImmuneAge_OUTLINE_STAGGER_labelsAxis_prop10.png")
pdf_out  <- file.path(out_dir, "circular_modifierNode_prop_by_lineage2_ImmunaAge_OUTLINE_STAGGER_labelsAxis_prop10.pdf")

# ---- Palette for lineage2 ----
pal_lineage2 <- c(
  "Bcells"  = "#7788DD",
  "CD8" = "#88CCEE",
  "CD4" = "#DDCC77"
  # "NK"      = "#BF6A40",
  # "NKT"     = "#55BF40"
)

# ---- Read & validate ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)
needed <- c("lineage2","modifier_1","modifier_2","subset")
miss   <- setdiff(needed, names(df))
if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

clean_chr <- function(x) stringr::str_squish(as.character(x))
df <- df %>%
  mutate(
    lineage2   = clean_chr(lineage2),
    modifier_1 = clean_chr(modifier_1),
    modifier_2 = clean_chr(modifier_2),
    subset     = clean_chr(subset)
  )%>% 
  filter(!(lineage2 %in% c("NK","NKT")))   # <— add this line

# ---- Pool modifiers: each non-empty modifier counts as one occurrence
mods_long <- df %>%
  select(lineage2, subset, modifier_1, modifier_2) %>%
  pivot_longer(
    cols = c(modifier_1, modifier_2),
    names_to = "modifier_slot",
    values_to = "modifier_node",
    values_drop_na = FALSE
  ) %>%
  mutate(modifier_node = clean_chr(modifier_node)) %>%
  filter(!is.na(modifier_node), modifier_node != "", modifier_node != "NA")

# ---- Frequencies (denominator = total modifier OCCURRENCES per lineage2)
freq_tbl <- mods_long %>%
  filter(lineage2 != "") %>%
  group_by(lineage2) %>%
  mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, modifier_node, denom_lineage2, .add = FALSE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2)

# Write the full frequency table (unfiltered)
readr::write_csv(freq_tbl %>% arrange(lineage2, desc(prop), modifier_node), freq_csv)

# ---- === Plot filter: keep only modifiers with prop >= 0.10 ===
freq_plot <- freq_tbl %>% filter(prop >= 0.04)
if (nrow(freq_plot) == 0) {
  stop("Nothing to plot: all modifiers have prop < 0.10 after pooling modifier_1/modifier_2.")
}

# Order modifier nodes for plotting (based on filtered set)
node_order <- freq_plot %>%
  group_by(modifier_node) %>%
  summarise(max_prop = max(prop), .groups = "drop") %>%
  arrange(desc(max_prop), modifier_node) %>%
  pull(modifier_node)

# ---- Prepare plotting data with slight angular staggering per lineage
lineage_levels <- names(pal_lineage2)
offset_map <- c(-0.14, -0.07, 0, 0.07, 0.14)  # small nudges
names(offset_map) <- lineage_levels

plot_dat <- freq_plot %>%
  mutate(
    lineage2      = factor(lineage2, levels = lineage_levels),
    modifier_node = factor(modifier_node, levels = node_order),
    x_base        = as.numeric(modifier_node),
    x_pos         = x_base + as.numeric(offset_map[as.character(lineage2)])
  )

# ---- Bullseye rings: 20/40/80/100
ring_breaks <- c(0.10, 0.20, 0.30,1)

# ---- Plot (labels on axis; thick staggered outlines)
p <- ggplot(plot_dat) +
  geom_col(
    aes(x = x_pos, y = prop, fill = lineage2, 
        group = interaction(modifier_node, lineage2)),
    width = 0.7,
    color = "black",      # thin black stroke
    linewidth = 0.3,
    alpha = 0.80         # semi-transparent fill so overlaps show
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +  # <— was scale_color_manual
  scale_x_continuous(
    breaks  = seq_along(node_order),
    labels  = node_order,
    expand  = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    title = "TitreClock: Modifier-node frequency within each lineage",
    x = NULL, y = NULL
  ) +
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

# ---- Save
ggsave(png_out, plot = p, width = 15, height = 13, dpi = 500)
ggsave(pdf_out, plot = p, width = 15, height = 13)

message("Wrote table (unfiltered): ", freq_csv)
message("Wrote plot: ", png_out)
message("Wrote plot: ", pdf_out)


# Diff Code

# ============================
# Terminal-node frequencies (per lineage2) + single polar plot
# ============================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(forcats)
})

# ---- Paths ----
in_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED.csv"
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_csv <- file.path(out_dir, "terminalNode_freq_by_lineage2.csv")
png_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2.png")
pdf_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2.pdf")

# ---- Palette (lineage2) ----
pal_lineage2 <- c(
  "Bcells"  = "#7788DD",
  "CD8" = "#88CCEE",
  "CD4" = "#DDCC77",
  "NK"      = "#BF6A40",
  "NKT"     = "#55BF40"
)

# ---- Read & validate ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)

needed <- c("lineage2", "terminal_node", "subset")
missing_cols <- setdiff(needed, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns in input CSV: ", paste(missing_cols, collapse = ", "))
}

# ---- Clean minimal fields ----
clean_chr <- function(x) {
  x <- as.character(x)
  x <- stringr::str_squish(x)
  x
}

df <- df %>%
  mutate(
    lineage2      = clean_chr(lineage2),
    terminal_node = clean_chr(terminal_node),
    subset        = clean_chr(subset)
  )

# ---- Compute frequencies ----
# Row counts "as-is" per your instruction.
# Denominator = total rows within each lineage2.
freq_tbl <- df %>%
  filter(!is.na(lineage2), lineage2 != "", !is.na(terminal_node), terminal_node != "") %>%
  group_by(lineage2) %>%
  mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, terminal_node, denom_lineage2, .add = FALSE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2) %>%
  arrange(lineage2, desc(prop), terminal_node)

# Write frequency table
readr::write_csv(freq_tbl, freq_csv)



# ---- Prepare plotting data (unchanged structure) ----
plot_dat <- freq_tbl %>%
  mutate(
    lineage2      = factor(lineage2, levels = names(pal_lineage2)),
    terminal_node = factor(terminal_node),
    x_label       = paste(lineage2, terminal_node, sep = " | ")
  ) %>%
  arrange(lineage2, desc(prop), terminal_node) %>%
  mutate(x_label = factor(x_label, levels = x_label))

# Replace your label_map lines with this:
labs_in  <- levels(plot_dat$x_label)
labs_out <- sub("[+＋]+\\s*$", "", sub("^.*\\|\\s*", "", labs_in))  # drop lineage, then trailing +/＋
names(labs_out) <- labs_in
# Bullseye breaks
rad_breaks <- c(0.20, 0.40, 0.60, 0.80, 1.00)

# ---- Plot (only 3 small tweaks) ----
p <- ggplot(plot_dat) +
  geom_bar(
    aes(x = x_label, y = prop, fill = lineage2),
    stat = "identity",
    width = 1,
    color = "black",        # <— thin black outline
    linewidth = 0.25
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = rad_breaks,
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_discrete(labels = labs_out)+   # <— show only terminal_node on axis
  labs(
    title = "TitreClock: Terminal-node frequency within each lineage",
    x = NULL, y = NULL
  ) +
  theme_bw() +
  theme(
    # Bullseye grid visible
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.6),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.35), # spokes
    panel.grid.minor.x = element_blank(),
    
    plot.title   = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.text.x  = element_text(size = 14, face = "bold"),  # <— larger node labels
    axis.text.y  = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12)
  )



# ---- Save ----
ggsave(png_out, plot = p, width = 11, height = 8.5, dpi = 500)
ggsave(pdf_out, plot = p, width = 11, height = 8.5)

message("Wrote table: ", freq_csv)
message("Wrote plot:  ", png_out)
message("Wrote plot:  ", pdf_out)




# ============================
#Immune Age
# Terminal-node frequencies (per lineage2) + single polar plot
# ============================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(forcats)
})

# ---- Paths ----
in_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/MASTER_age_screen_significant_global_PRUNED_uniqueRootTerminal.csv"
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_csv <- file.path(out_dir, "terminalNode_freq_by_lineage2.csv")
png_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_ImmuneAge.png")
pdf_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_ImmuneAge.pdf")

# ---- Palette (lineage2) ----
pal_lineage2 <- c(
  "Bcells"  = "#7788DD",
  "CD8" = "#88CCEE",
  "CD4" = "#DDCC77"
  #"NK"      = "#BF6A40",
  #"NKT"     = "#55BF40"
)

# ---- Read & validate ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)

needed <- c("lineage2", "terminal_node", "subset")
missing_cols <- setdiff(needed, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns in input CSV: ", paste(missing_cols, collapse = ", "))
}

# ---- Clean minimal fields ----
clean_chr <- function(x) {
  x <- as.character(x)
  x <- stringr::str_squish(x)
  x
}

df <- df %>%
  mutate(
    lineage2      = clean_chr(lineage2),
    terminal_node = clean_chr(terminal_node),
    subset        = clean_chr(subset)
  )

# ---- Compute frequencies ----
# Row counts "as-is" per your instruction.
# Denominator = total rows within each lineage2.
freq_tbl <- df %>%
  filter(!is.na(lineage2), lineage2 != "", !is.na(terminal_node), terminal_node != "") %>%
  group_by(lineage2) %>%
  mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, terminal_node, denom_lineage2, .add = FALSE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2) %>%
  arrange(lineage2, desc(prop), terminal_node)

# Write frequency table
readr::write_csv(freq_tbl, freq_csv)

# ✅ Only keep terminal_nodes with n >= 2
freq_tbl <- dplyr::filter(freq_tbl, n >= 2)

# ---- Prepare plotting data (unchanged structure) ----
plot_dat <- freq_tbl %>%
  mutate(
    lineage2      = factor(lineage2, levels = names(pal_lineage2)),
    terminal_node = factor(terminal_node),
    x_label       = paste(lineage2, terminal_node, sep = " | ")
  ) %>%
  arrange(lineage2, desc(prop), terminal_node) %>%
  mutate(x_label = factor(x_label, levels = x_label))

# Strip lineage from axis labels (display only the node text)
#label_map <- sub("^.*\\|\\s*", "", levels(plot_dat$x_label))
# Replace your label_map lines with this:
labs_in  <- levels(plot_dat$x_label)
labs_out <- sub("[+＋]+\\s*$", "", sub("^.*\\|\\s*", "", labs_in))  # drop lineage, then trailing +/＋
names(labs_out) <- labs_in
# Bullseye breaks
#rad_breaks <- c(0.20, 0.40, 0.60, 0.80, 1.00)

# ---- Plot (only 3 small tweaks) ----
p <- ggplot(plot_dat) +
  geom_bar(
    aes(x = x_label, y = prop, fill = lineage2),
    stat = "identity",
    width = 1,
    color = "black",        # <— thin black outline
    linewidth = 0.25
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +
  scale_y_continuous(
    limits = c(0, 0.2),
    #breaks = rad_breaks,
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_discrete(labels = labs_out) +   # <— show only terminal_node on axis
  labs(
    title = "Immune Age: Terminal-node frequency within each lineage",
    x = NULL, y = NULL
  ) +
  theme_bw() +
  theme(
    # Bullseye grid visible
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.6),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.35), # spokes
    panel.grid.minor.x = element_blank(),
    
    plot.title   = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.text.x  = element_text(size = 14, face = "bold"),  # <— larger node labels
    axis.text.y  = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 12)
  )


# ---- Save ----
ggsave(png_out, plot = p, width = 11, height = 8.5, dpi = 500)
ggsave(pdf_out, plot = p, width = 11, height = 8.5)

message("Wrote table: ", freq_csv)
message("Wrote plot:  ", png_out)
message("Wrote plot:  ", pdf_out)


# ============================TitreClock================================================================================
# TitreClock: TERMINAL + MODIFIER plots with:
# 1) shared y-axis scale (radial)
# 2) shared clock-face markers (union of plotted nodes) at identical positions
# ======================================================================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(tibble); library(ggplot2); library(scales)
})

# ---- Paths ----
in_csv  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED.csv"
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/subset_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Outputs (keep your existing filenames)
term_freq_csv <- file.path(out_dir, "terminalNode_freq_by_lineage2.csv")
term_png_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis.png")
term_pdf_out  <- file.path(out_dir, "circular_terminalNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis.pdf")

mod_freq_csv  <- file.path(out_dir, "modifierNode_freq_by_lineage2.csv")
mod_png_out   <- file.path(out_dir, "circular_modifierNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis_prop10.png")
mod_pdf_out   <- file.path(out_dir, "circular_modifierNode_prop_by_lineage2_OUTLINE_STAGGER_labelsAxis_prop10.pdf")

# ---- Palette (lineage2) ----
pal_lineage2 <- c(
  "Bcells" = "#7788DD",
  "CD8"    = "#88CCEE",
  "CD4"    = "#DDCC77",
  "NK"     = "#BF6A40",
  "NKT"    = "#55BF40"
)
lineage_levels <- names(pal_lineage2)

# ---- Helpers ----
clean_chr <- function(x) stringr::str_squish(as.character(x))

# ---- Read & clean ----
df <- readr::read_csv(in_csv, show_col_types = FALSE)
needed <- c("lineage2","terminal_node","modifier_1","modifier_2","subset")
miss   <- setdiff(needed, names(df))
if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))

df <- df %>%
  mutate(
    lineage2      = clean_chr(lineage2),
    terminal_node = clean_chr(terminal_node),
    modifier_1    = clean_chr(modifier_1),
    modifier_2    = clean_chr(modifier_2),
    subset        = clean_chr(subset)
  )

# ----------------------------------------------------------------------------------------------------------------------
# TERMINAL frequencies
# ----------------------------------------------------------------------------------------------------------------------
term_freq_tbl <- df %>%
  dplyr::filter(lineage2 != "", terminal_node != "", !is.na(lineage2), !is.na(terminal_node)) %>%
  group_by(lineage2) %>% mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, terminal_node, denom_lineage2) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2)

readr::write_csv(term_freq_tbl %>% arrange(lineage2, desc(prop), terminal_node), term_freq_csv)

# ----------------------------------------------------------------------------------------------------------------------
# MODIFIER frequencies (pooled modifier_1 + modifier_2) + plot filter
# ----------------------------------------------------------------------------------------------------------------------
mods_long <- df %>%
  select(lineage2, subset, modifier_1, modifier_2) %>%
  pivot_longer(
    cols = c(modifier_1, modifier_2),
    names_to = "modifier_slot",
    values_to = "modifier_node",
    values_drop_na = FALSE
  ) %>%
  mutate(modifier_node = clean_chr(modifier_node)) %>%
  dplyr::filter(lineage2 != "", !is.na(lineage2)) %>%
  dplyr::filter(!is.na(modifier_node), modifier_node != "", modifier_node != "NA")

mod_freq_tbl <- mods_long %>%
  group_by(lineage2) %>%
  mutate(denom_lineage2 = n()) %>%
  group_by(lineage2, modifier_node, denom_lineage2, .add = FALSE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop = n / denom_lineage2)

readr::write_csv(mod_freq_tbl %>% arrange(lineage2, desc(prop), modifier_node), mod_freq_csv)

# Your plot filter (note: your comment says 0.10 but code is 0.06; keeping code truth)
mod_freq_plot <- mod_freq_tbl %>% dplyr::filter(prop >= 0.06)
if (nrow(mod_freq_plot) == 0) {
  stop("Nothing to plot: all modifiers have prop < 0.06 after pooling modifier_1/modifier_2.")
}

# ----------------------------------------------------------------------------------------------------------------------
# SHARED CLOCK FACE (union of plotted nodes) + shared Y scale
# ----------------------------------------------------------------------------------------------------------------------
term_nodes_plotted <- term_freq_tbl %>%
  dplyr::filter(!is.na(terminal_node), terminal_node != "") %>%
  distinct(terminal_node) %>% pull(terminal_node)

mod_nodes_plotted <- mod_freq_plot %>%
  dplyr::filter(!is.na(modifier_node), modifier_node != "") %>%
  distinct(modifier_node) %>% pull(modifier_node)

node_union <- union(term_nodes_plotted, mod_nodes_plotted)

# Order by combined "visual priority": max(prop) across either plot, then alpha
term_max <- term_freq_tbl %>%
  dplyr::filter(terminal_node %in% node_union) %>%
  group_by(node = terminal_node) %>%
  summarise(max_prop = max(prop), .groups = "drop")

mod_max <- mod_freq_plot %>%
  dplyr::filter(modifier_node %in% node_union) %>%
  group_by(node = modifier_node) %>%
  summarise(max_prop = max(prop), .groups = "drop")

node_order_shared <- bind_rows(term_max, mod_max) %>%
  group_by(node) %>%
  summarise(max_prop = max(max_prop, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(max_prop), node) %>%
  pull(node)

# Shared y-limit = max(prop) across BOTH plots (with a tiny headroom so top bar doesn't kiss the border)
y_max_shared <- max(
  max(term_freq_tbl$prop, na.rm = TRUE),
  max(mod_freq_plot$prop, na.rm = TRUE)
)
y_lim_shared <- c(0, y_max_shared * 1.02)

# Shared rings (3 rings like your terminal plot, scaled to the shared max)
ring_breaks_shared <- y_max_shared * c(0.30, 0.60, 0.90)

# Shared staggering settings
offset_map <- c(-0.14, -0.07, 0, 0.07, 0.14)
names(offset_map) <- lineage_levels
w <- 0.7

# ----------------------------------------------------------------------------------------------------------------------
# TERMINAL plot data: complete union nodes so every marker exists even if no bar
# ----------------------------------------------------------------------------------------------------------------------
term_plot_dat <- tidyr::expand_grid(
  lineage2      = lineage_levels,
  terminal_node = node_order_shared
) %>%
  left_join(
    term_freq_tbl %>% select(lineage2, terminal_node, n, denom_lineage2, prop),
    by = c("lineage2", "terminal_node")
  ) %>%
  mutate(
    n             = ifelse(is.na(n), 0L, n),
    prop          = ifelse(is.na(prop), 0, prop),
    lineage2      = factor(lineage2, levels = lineage_levels),
    terminal_node = factor(terminal_node, levels = node_order_shared),
    x_base        = as.numeric(terminal_node),
    x_pos         = x_base + as.numeric(offset_map[as.character(lineage2)])
  )

p_term <- ggplot(term_plot_dat) +
  geom_col(
    aes(x = x_pos, y = prop, fill = lineage2,
        group = interaction(terminal_node, lineage2)),
    width = w,
    color = "black",
    linewidth = 0.3,
    alpha = 0.8
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +
  scale_y_continuous(
    limits = y_lim_shared,
    breaks = ring_breaks_shared,
    minor_breaks = NULL,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    limits = c(0.5, length(node_order_shared) + 0.5),
    breaks = seq_along(node_order_shared),
    labels = node_order_shared,
    expand = expansion(mult = c(0, 0))
  )+
  labs(title = "TitreClock: Terminal-node frequency within each lineage", x = NULL, y = NULL) +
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

ggsave(term_png_out, plot = p_term, width = 15, height = 13, dpi = 500)
ggsave(term_pdf_out, plot = p_term, width = 15, height = 13)

message("Wrote table: ", term_freq_csv)
message("Wrote plot:  ", term_png_out)
message("Wrote plot:  ", term_pdf_out)

# ----------------------------------------------------------------------------------------------------------------------
# MODIFIER plot data: complete union nodes so every marker exists even if no bar (after prop filter)
# ----------------------------------------------------------------------------------------------------------------------
mod_plot_dat <- tidyr::expand_grid(
  lineage2      = lineage_levels,
  modifier_node = node_order_shared
) %>%
  left_join(
    mod_freq_plot %>% select(lineage2, modifier_node, n, denom_lineage2, prop),
    by = c("lineage2", "modifier_node")
  ) %>%
  mutate(
    n             = ifelse(is.na(n), 0L, n),
    prop          = ifelse(is.na(prop), 0, prop),
    lineage2      = factor(lineage2, levels = lineage_levels),
    modifier_node = factor(modifier_node, levels = node_order_shared),
    x_base        = as.numeric(modifier_node),
    x_pos         = x_base + as.numeric(offset_map[as.character(lineage2)])
  )

p_mod <- ggplot(mod_plot_dat) +
  geom_col(
    aes(x = x_pos, y = prop, fill = lineage2,
        group = interaction(modifier_node, lineage2)),
    width = w,
    color = "black",
    linewidth = 0.3,
    alpha = 0.8
  ) +
  coord_polar() +
  scale_fill_manual(values = pal_lineage2, drop = FALSE, name = "Lineage") +
  scale_y_continuous(
    limits = y_lim_shared,
    breaks = ring_breaks_shared,
    minor_breaks = NULL,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    limits = c(0.5, length(node_order_shared) + 0.5),
    breaks = seq_along(node_order_shared),
    labels = node_order_shared,
    expand = expansion(mult = c(0, 0))
  )+
  labs(title = "TitreClock: Modifier-node frequency within each lineage", x = NULL, y = NULL) +
  theme_bw() +
  theme(
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.7),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor.x = element_blank(),
    plot.title   = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text.x  = element_text(size = 19, face = "bold", margin = margin(t = 6)),
    axis.text.y  = element_text(size = 16),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 15)
  )

ggsave(mod_png_out, plot = p_mod, width = 15, height = 13, dpi = 500)
ggsave(mod_pdf_out, plot = p_mod, width = 15, height = 13)

message("Wrote table (unfiltered): ", mod_freq_csv)
message("Wrote plot: ", mod_png_out)
message("Wrote plot: ", mod_pdf_out)


