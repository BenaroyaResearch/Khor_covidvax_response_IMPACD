library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)

nsin  <- read.csv("/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/PA679511_PA001_V2_igg_NSI-nor.csv")
snr   <- read.csv("/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/PA679511_PA001_V2_igg_SNR.csv")

# nsin and snr currently: rows = antigens, columns = ID + BENC1-1...BENC1-28

nsin_long <- nsin |>
  rename(antigen = ID) |>
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "NSI_nor")

snr_long <- snr |>
  rename(antigen = ID) |>
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "SNR")

dat <- nsin_long |>
  left_join(snr_long, by = c("antigen", "Ab_ID"))
annot <- read.csv("/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/PA679511_PA001_V2_igg_anno.csv",
                  strip.white = TRUE)

annot <- annot |>
  mutate(
    Ab_ID = trimws(Ab_ID),      # kill leading / trailing spaces, just in case
    Ab_ID = make.names(Ab_ID)   # convert BENC1-1 -> BENC1.1, etc., to match nsin
  )

dat <- dat |> left_join(annot, by = "Ab_ID")
dat |> count(v_region_type)

# primary hit definition by vendor: hit = SNR >= 3
dat <- dat |>
  mutate(
    hit = SNR >= 3
  )

#Do the COVID antibodies that use autoimmune V-regions show autoreactivity?

#compute hits across all Ags then summarize within the autoimmmune V group how many / what fraction of autoimmuneV has any hit = True
# then compare to non autoimmune group descriptively
per_ab <- dat |>
  group_by(Ab_ID, v_region_type) |>
  summarise(
    n_hits = sum(hit), 
    total_ags = n(),
    prop_hits = n_hits / total_ags,
    .groups = "drop"
  ) |>
  mutate(has_any_hit = n_hits > 0)

out<-"/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
out_path <- file.path(out, "per_ab.csv")
readr::write_csv(per_ab, out_path)

#If they show autoreactivity, what is the pattern?

auto_dat <- dat |> filter(v_region_type == "autoimmune_V")

#for each Ag, count how many autoimmune-V Abs hit it
auto_ag <- auto_dat |>
  group_by(antigen) |>
  summarise(
    n_hits = sum(hit),
    prop_hits = mean(hit),
    mean_NSI = mean(NSI_nor[hit], na.rm = TRUE),
    .groups = "drop"
  )

out_path <- file.path(out, "auto_ag.csv")
readr::write_csv(auto_ag, out_path)

#Is autoreactivity increased compared to Abs with non-autoimmune V-regions?
# define autoreactivity score per Ab
per_ab <- dat |>
  group_by(Ab_ID, v_region_type) |>
  summarise(
    n_hits    = sum(hit),
    prop_hits = mean(hit),
    sum_NSI   = sum(NSI_nor * as.numeric(hit)),
    mean_NSI_hit = ifelse(n_hits > 0, mean(NSI_nor[hit], na.rm = TRUE), 0),
    .groups = "drop"
  )
wilcox.test(n_hits ~ v_region_type, data = per_ab)
wilcox.test(prop_hits ~ v_region_type, data = per_ab)
wilcox.test(sum_NSI ~ v_region_type, data = per_ab)


####### NSI-nor heatmap: autoimmuneV Abs x Ags

# ---- subset to autoimmune-V antibodies ----
auto_dat <- dat |>
  filter(v_region_type == "autoimmune_V")

# ---- build wide matrix: rows = antigens, cols = Abs ----
auto_mat_nsi <- auto_dat |>
  select(antigen, Ab_ID, NSI_nor) |>
  distinct() |>                     # just in case there are duplicates
  pivot_wider(
    names_from  = Ab_ID,
    values_from = NSI_nor
  )

# first column is antigen; make it rownames, then drop it
auto_mat_nsi <- auto_mat_nsi |>
  as.data.frame()

rownames(auto_mat_nsi) <- auto_mat_nsi$antigen
auto_mat_nsi$antigen   <- NULL

# convert to matrix
auto_mat_nsi <- as.matrix(auto_mat_nsi)

# ---- handle NA values (e.g., replace with 0 or a small number) ----
# here I replace NA with 0; you can choose something else if you prefer
auto_mat_nsi[is.na(auto_mat_nsi)] <- 0

# ---- make the heatmap ----
pheatmap(
  auto_mat_nsi,
  cluster_rows   = TRUE,   # cluster antigens
  cluster_cols   = TRUE,   # cluster antibodies
  scale          = "none", # don't re-scale NSI_nor; it's already normalized
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs Autoantigen panel (NSI-nor)"
)

# ---- build binary hit matrix ----
auto_mat_hit <- auto_dat |>
  select(antigen, Ab_ID, hit) |>
  distinct() |>
  pivot_wider(
    names_from  = Ab_ID,
    values_from = hit
  )

auto_mat_hit <- auto_mat_hit |>
  as.data.frame()

rownames(auto_mat_hit) <- auto_mat_hit$antigen
auto_mat_hit$antigen   <- NULL

# convert logical to numeric 0/1 for plotting
auto_mat_hit <- as.matrix(auto_mat_hit)
auto_mat_hit <- ifelse(auto_mat_hit, 1, 0)

# ---- define colors: 0 = no hit, 1 = hit ----
hit_colors <- c("0" = "white", "1" = "black")

pheatmap(
  auto_mat_hit,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  color          = c("white", "black"), # maps 0 -> white, 1 -> black
  legend_breaks  = c(0, 1),
  legend_labels  = c("no hit", "hit"),
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs Autoantigen panel (SNR ≥ 3 hits)"
)




library(dplyr)
library(tidyr)
library(pheatmap)

# ---------------------------
# Define hits (if not already done)
# ---------------------------
dat <- dat |>
  mutate(hit = SNR >= 3)

# ---------------------------
# Restrict to autoimmune-V antibodies
# ---------------------------
# auto_dat <- dat |>
#   filter(v_region_type == "autoimmune_V")

# ---------------------------
# Build NSI-nor matrix: rows = antigens, cols = Abs
# ---------------------------
auto_mat_nsi <- auto_dat |>
  select(antigen, Ab_ID, NSI_nor) |>
  distinct() |>
  pivot_wider(
    names_from  = Ab_ID,
    values_from = NSI_nor
  ) |>
  as.data.frame()

rownames(auto_mat_nsi) <- auto_mat_nsi$antigen
auto_mat_nsi$antigen   <- NULL

auto_mat_nsi <- as.matrix(auto_mat_nsi)
auto_mat_nsi[is.na(auto_mat_nsi)] <- 0

# ---------------------------
# Column annotations (heavy_V_gene)
# ---------------------------
auto_annot_col <- auto_dat |>
  select(Ab_ID, heavy_V_gene) |>
  distinct() |>
  as.data.frame()

rownames(auto_annot_col) <- auto_annot_col$Ab_ID
auto_annot_col$Ab_ID     <- NULL
auto_annot_col$heavy_V_gene <- as.factor(auto_annot_col$heavy_V_gene)

# Make sure annotation rows line up with matrix columns
auto_annot_col <- auto_annot_col[colnames(auto_mat_nsi), , drop = FALSE]

# ---------------------------
# NSI-nor heatmap with column annotation
# ---------------------------
pheatmap(
  auto_mat_nsi,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  annotation_col = auto_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs autoantigens (NSI-nor)"
)


# ---------------------------
# Build hit matrix (0/1)
# ---------------------------
auto_mat_hit <- auto_dat |>
  select(antigen, Ab_ID, hit) |>
  distinct() |>
  pivot_wider(
    names_from  = Ab_ID,
    values_from = hit
  ) |>
  as.data.frame()

rownames(auto_mat_hit) <- auto_mat_hit$antigen
auto_mat_hit$antigen   <- NULL

auto_mat_hit <- as.matrix(auto_mat_hit)
auto_mat_hit <- ifelse(auto_mat_hit, 1, 0)

# Make sure annotation rows again line up with columns
auto_annot_col <- auto_annot_col[colnames(auto_mat_hit), , drop = FALSE]

# ---------------------------
# Hit heatmap
# ---------------------------
pheatmap(
  auto_mat_hit,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  color          = c("black", "green"),
  legend_breaks  = c(0, 1),
  legend_labels  = c("no hit", "hit"),
  annotation_col = auto_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs autoantigens (SNR ≥ 3 hits)"
)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------
# NSI-nor heatmap: PNG
# ---------------------------
png(file.path(out_dir, "PA001_V2_autoV_NSI_heatmap.png"),
    width = 2400, height = 3200, res = 300)
pheatmap(
  auto_mat_nsi,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  annotation_col = auto_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs autoantigens (NSI-nor)"
)
dev.off()

# ---------------------------
# NSI-nor heatmap: PDF
# ---------------------------
pdf(file.path(out_dir, "PA001_V2_autoV_NSI_heatmap.pdf"),
    width = 8, height = 11)
pheatmap(
  auto_mat_nsi,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  annotation_col = auto_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs autoantigens (NSI-nor)"
)
dev.off()

# ---------------------------
# Hit heatmap: PNG
# ---------------------------
png(file.path(out_dir, "PA001_V2_autoV_hit_heatmap.png"),
    width = 2400, height = 3200, res = 300)
pheatmap(
  auto_mat_hit,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  color          = c("black", "green"),
  legend_breaks  = c(0, 1),
  legend_labels  = c("no hit", "hit"),
  annotation_col = auto_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs autoantigens (SNR ≥ 3 hits)"
)
dev.off()

# ---------------------------
# Hit heatmap: PDF
# ---------------------------
pdf(file.path(out_dir, "PA001_V2_autoV_hit_heatmap.pdf"),
    width = 8, height = 11)
pheatmap(
  auto_mat_hit,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  color          = c("white", "black"),
  legend_breaks  = c(0, 1),
  legend_labels  = c("no hit", "hit"),
  annotation_col = auto_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "Autoimmune-V COVID Abs vs autoantigens (SNR ≥ 3 hits)"
)
dev.off()





library(dplyr)
library(tidyr)
library(pheatmap)

# ---------------------------
# Define hits (if not already done)
# ---------------------------
dat <- dat |>
  mutate(hit = SNR >= 3)

# ---------------------------
# NSI-nor matrix for ALL antibodies
# ---------------------------
all_mat_nsi <- dat |>
  select(antigen, Ab_ID, NSI_nor) |>
  distinct() |>
  pivot_wider(
    names_from  = Ab_ID,
    values_from = NSI_nor
  ) |>
  as.data.frame()

rownames(all_mat_nsi) <- all_mat_nsi$antigen
all_mat_nsi$antigen   <- NULL

all_mat_nsi <- as.matrix(all_mat_nsi)
all_mat_nsi[is.na(all_mat_nsi)] <- 0

# ---------------------------
# Column annotations for ALL antibodies
# ---------------------------
all_annot_col <- dat |>
  select(Ab_ID, v_region_type, heavy_V_gene) |>
  distinct() |>
  as.data.frame()

rownames(all_annot_col) <- all_annot_col$Ab_ID
all_annot_col$Ab_ID     <- NULL

all_annot_col$v_region_type <- as.factor(all_annot_col$v_region_type)
all_annot_col$heavy_V_gene  <- as.factor(all_annot_col$heavy_V_gene)

# align annotation rows with matrix columns
all_annot_col <- all_annot_col[colnames(all_mat_nsi), , drop = FALSE]

# ---------------------------
# NSI-nor heatmap (ALL Abs)
# ---------------------------
pheatmap(
  all_mat_nsi,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  annotation_col = all_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "All COVID Abs vs autoantigens (NSI-nor)"
)

# ---------------------------
# Hit matrix (0/1) for ALL antibodies
# ---------------------------
all_mat_hit <- dat |>
  select(antigen, Ab_ID, hit) |>
  distinct() |>
  pivot_wider(
    names_from  = Ab_ID,
    values_from = hit
  ) |>
  as.data.frame()

rownames(all_mat_hit) <- all_mat_hit$antigen
all_mat_hit$antigen   <- NULL

all_mat_hit <- as.matrix(all_mat_hit)
all_mat_hit <- ifelse(all_mat_hit, 1, 0)

# re-align annotations to these columns (just in case column order changed)
all_annot_col <- all_annot_col[colnames(all_mat_hit), , drop = FALSE]

# ---------------------------
# Hit heatmap (ALL Abs)
# ---------------------------
pheatmap(
  all_mat_hit,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  color          = c("black", "green"),
  legend_breaks  = c(0, 1),
  legend_labels  = c("no hit", "hit"),
  annotation_col = all_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "All COVID Abs vs autoantigens (SNR ≥ 3 hits)"
)


out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------
# NSI-nor (ALL Abs) — PNG
# ---------------------------
png(file.path(out_dir, "PA001_V2_ALL_NSI_heatmap.png"),
    width = 2400, height = 3200, res = 300)
pheatmap(
  all_mat_nsi,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  annotation_col = all_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "All COVID Abs vs autoantigens (NSI-nor)"
)
dev.off()

# ---------------------------
# NSI-nor (ALL Abs) — PDF
# ---------------------------
pdf(file.path(out_dir, "PA001_V2_ALL_NSI_heatmap.pdf"),
    width = 8, height = 11)
pheatmap(
  all_mat_nsi,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  annotation_col = all_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "All COVID Abs vs autoantigens (NSI-nor)"
)
dev.off()

# ---------------------------
# Hit heatmap (ALL Abs) — PNG
# ---------------------------
png(file.path(out_dir, "PA001_V2_ALL_hit_heatmap.png"),
    width = 2400, height = 3200, res = 300)
pheatmap(
  all_mat_hit,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  color          = c("black", "green"),
  legend_breaks  = c(0, 1),
  legend_labels  = c("no hit", "hit"),
  annotation_col = all_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "All COVID Abs vs autoantigens (SNR ≥ 3 hits)"
)
dev.off()

# ---------------------------
# Hit heatmap (ALL Abs) — PDF
# ---------------------------
pdf(file.path(out_dir, "PA001_V2_ALL_hit_heatmap.pdf"),
    width = 8, height = 11)
pheatmap(
  all_mat_hit,
  cluster_rows   = TRUE,
  cluster_cols   = TRUE,
  scale          = "none",
  color          = c("black", "green"),
  legend_breaks  = c(0, 1),
  legend_labels  = c("no hit", "hit"),
  annotation_col = all_annot_col,
  fontsize_row   = 6,
  fontsize_col   = 8,
  main           = "All COVID Abs vs autoantigens (SNR ≥ 3 hits)"
)
dev.off()







library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)
library(purrr)

# ============================
# 0. Setup
# ============================
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Define hits if not already defined
# hit = TRUE when SNR >= 3 (above background)
if (!"hit" %in% names(dat)) {
  if (!"SNR" %in% names(dat)) {
    stop("dat must contain SNR to define 'hit'.")
  }
  dat <- dat |>
    mutate(hit = SNR >= 3)
}

# ============================
# 1. Per-antibody autoreactivity scores
# ============================

per_ab <- dat |>
  group_by(Ab_ID, v_region_type) |>
  summarise(
    n_hits       = sum(hit),                              # number of antigens with SNR ≥ 3
    prop_hits    = mean(hit),                             # fraction of antigens with SNR ≥ 3
    sum_NSI      = sum(NSI_nor * as.numeric(hit)),        # total NSI_nor over hits
    mean_NSI_hit = ifelse(n_hits > 0,
                          mean(NSI_nor[hit], na.rm = TRUE),
                          0),
    .groups = "drop"
  )

# Save raw per-Ab scores
write_csv(per_ab,
          file.path(out_dir, "PA001_V2_perAb_autoreactivity_scores.csv"))

# ============================
# 2. Wilcoxon tests for each score
# ============================

metrics <- c("n_hits", "prop_hits", "sum_NSI", "mean_NSI_hit")

wilcox_results <- map_dfr(metrics, function(m) {
  f <- as.formula(paste(m, "~ v_region_type"))
  wt <- wilcox.test(f, data = per_ab, exact = FALSE)  # exact=FALSE to avoid ties warning
  tibble(
    metric       = m,
    W_stat       = unname(wt$statistic),
    p_value      = wt$p.value,
    alternative  = wt$alternative,
    method       = wt$method
  )
})

# Save Wilcoxon summary
write_csv(wilcox_results,
          file.path(out_dir, "PA001_V2_autoreactivity_wilcox_summary.csv"))

wilcox_results
# glance at this in the console if you like

# Helper: grab p-value per metric as nicely formatted text
p_text <- function(metric_name) {
  p <- wilcox_results$p_value[wilcox_results$metric == metric_name]
  paste0("Wilcoxon p = ", signif(p, 3))
}

# ============================
# 3. Plotting function
# ============================

# Generic function to make a box+jitter plot for one metric
plot_metric <- function(metric_name, y_label, title) {
  p_label <- p_text(metric_name)
  
  ggplot(per_ab, aes(x = v_region_type, y = .data[[metric_name]],
                     fill = v_region_type)) +
    geom_boxplot(alpha = 0.5, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
    labs(
      x = "V-region category",
      y = y_label,
      title = title,
      subtitle = p_label,
      caption = paste(
        "Scores:",
        "n_hits = number of autoantigens with SNR ≥ 3 per antibody;",
        "prop_hits = n_hits / total antigens on the array;",
        "sum_NSI = sum of NSI_nor over hit antigens.",
        "P-values: two-sided Wilcoxon rank-sum test comparing autoimmune_V vs non-autoimmune V-region antibodies."
      )
    ) +
    theme_bw(base_size = 9) +
    theme(
      legend.position = "none",
      plot.title      = element_text(hjust = 0.5),
      plot.subtitle   = element_text(hjust = 0.5)
    )
}

# ============================
# 4. Make plots
# ============================

p_n_hits <- plot_metric(
  metric_name = "n_hits",
  y_label     = "Number of autoreactive hits (SNR ≥ 3)",
  title       = "Breadth of autoreactivity per antibody"
)

p_prop_hits <- plot_metric(
  metric_name = "prop_hits",
  y_label     = "Fraction of antigens with SNR ≥ 3",
  title       = "Fraction of panel recognized per antibody"
)

p_sum_NSI <- plot_metric(
  metric_name = "sum_NSI",
  y_label     = "Sum of NSI-nor over hits",
  title       = "Total autoreactive signal per antibody"
)

# If sum_NSI is very skewed, you could add a log10 scale:
# p_sum_NSI <- p_sum_NSI + scale_y_continuous(trans = "log10")

# ============================
# 5. Save plots (PNG + PDF)
# ============================

# Helper to save both formats
save_plot_both <- function(plot_obj, base_name, width = 5, height = 4) {
  # PNG at 300 dpi
  ggsave(
    filename = file.path(out_dir, paste0(base_name, ".png")),
    plot     = plot_obj,
    width    = width,
    height   = height,
    dpi      = 300
  )
  
  # PDF vector
  ggsave(
    filename = file.path(out_dir, paste0(base_name, ".pdf")),
    plot     = plot_obj,
    width    = width,
    height   = height,
    device   = cairo_pdf
  )
}

save_plot_both(p_n_hits,    "PA001_V2_autoreactivity_n_hits")
save_plot_both(p_prop_hits, "PA001_V2_autoreactivity_prop_hits")
save_plot_both(p_sum_NSI,   "PA001_V2_autoreactivity_sum_NSI")






#### checking if SNR >=3 also had NSI-nor>500

library(dplyr)

# Make an explicit SNR group
dat_snr <- dat |>
  mutate(
    SNR_group = if_else(SNR >= 3, "SNR>=3", "SNR<3"),
    NSI_ge_500 = NSI_nor >= 500
  )

# Summary: how does NSI_nor behave in each SNR group?
snr_nsi_summary <- dat_snr |>
  group_by(SNR_group) |>
  summarise(
    n_pairs          = n(),
    min_NSI          = min(NSI_nor, na.rm = TRUE),
    q1_NSI           = quantile(NSI_nor, 0.25, na.rm = TRUE),
    median_NSI       = median(NSI_nor, na.rm = TRUE),
    mean_NSI         = mean(NSI_nor, na.rm = TRUE),
    q3_NSI           = quantile(NSI_nor, 0.75, na.rm = TRUE),
    max_NSI          = max(NSI_nor, na.rm = TRUE),
    n_NSI_ge_500     = sum(NSI_ge_500, na.rm = TRUE),
    prop_NSI_ge_500  = mean(NSI_ge_500, na.rm = TRUE),
    .groups = "drop"
  )

snr_nsi_summary


# SNR>=3 but NSI_nor < 500
discordant_highSNR_lowNSI <- dat_snr |>
  filter(SNR >= 3, NSI_nor < 500) |>
  arrange(NSI_nor)

# SNR<3 but NSI_nor >= 500
discordant_lowSNR_highNSI <- dat_snr |>
  filter(SNR < 3, NSI_nor >= 500) |>
  arrange(desc(NSI_nor))

discordant_highSNR_lowNSI
discordant_lowSNR_highNSI

library(ggplot2)

ggplot(dat_snr, aes(x = SNR_group, y = NSI_nor)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.4) +
  geom_hline(yintercept = 500, linetype = "dashed") +
  scale_y_continuous(trans = "log10") +  # log if NSI_nor is very skewed
  labs(
    x = "SNR group",
    y = "NSI-nor",
    title = "NSI-nor values by SNR group",
    subtitle = "Dashed line = NSI-nor 500 threshold"
  ) +
  theme_bw()

dev.list()
dev.cur()

while (!is.null(dev.list())) dev.off()
plot(1:10)

library(dplyr)
library(ggplot2)

# ---------- 1. Prep data ----------
dat_snr <- dat |>
  mutate(
    SNR_group  = if_else(SNR >= 3, "SNR>=3", "SNR<3"),
    SNR_group  = factor(SNR_group, levels = c("SNR<3", "SNR>=3")),
    NSI_ge_500 = NSI_nor >= 500
  )

# ---------- 2. Make the plot ----------
p_nsi_snr <- ggplot(dat_snr, aes(x = SNR_group, y = NSI_nor)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
  geom_hline(yintercept = 500, linetype = "dashed") +
  scale_y_continuous(trans = "log10") +   # comment this out if you don’t want log scale
  labs(
    x = "SNR group",
    y = "NSI-nor",
    title = "NSI-nor values by SNR group",
    subtitle = "Dashed line indicates NSI-nor = 500 threshold"
  ) +
  theme_bw(base_size = 9)

p_nsi_snr  # will show in RStudio

# ---------- 3. Export PNG + PDF ----------
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# PNG
ggsave(
  filename = file.path(out_dir, "PA001_V2_NSI_by_SNRgroup.png"),
  plot     = p_nsi_snr,
  width    = 5,
  height   = 4,
  dpi      = 300
)

# PDF
ggsave(
  filename = file.path(out_dir, "PA001_V2_NSI_by_SNRgroup.pdf"),
  plot     = p_nsi_snr,
  width    = 5,
  height   = 4,
  device   = cairo_pdf
)



# ------------------------------------------------------------------
# 0. Keep only reacting pairs: SNR >= 3
#    This automatically drops autoantigens that have no hits at all.
# ------------------------------------------------------------------

library(dplyr)
library(purrr)
library(readr)

# ------------------------------------------------------------------
# 0. Keep only reacting pairs: SNR >= 3
#    This automatically drops autoantigens that have no hits at all.
# ------------------------------------------------------------------
dat_hits <- dat %>%
  filter(SNR >= 3)

# Output dir
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------
# Helper for per-antigen Wilcoxon (g1 vs g2, based on heavy_V_gene)
# ------------------------------------------------------------------
test_per_antigen_V <- function(df, g1, g2) {
  df_sub <- df %>% filter(heavy_V_gene %in% c(g1, g2))
  
  n1 <- sum(df_sub$heavy_V_gene == g1)
  n2 <- sum(df_sub$heavy_V_gene == g2)
  
  med1 <- ifelse(n1 > 0, median(df_sub$NSI_nor[df_sub$heavy_V_gene == g1], na.rm = TRUE), NA_real_)
  med2 <- ifelse(n2 > 0, median(df_sub$NSI_nor[df_sub$heavy_V_gene == g2], na.rm = TRUE), NA_real_)
  
  if (n1 < 2 | n2 < 2) {
    return(tibble(
      heavy_V_1      = g1,
      heavy_V_2      = g2,
      n_1            = n1,
      n_2            = n2,
      median_NSI_1   = med1,
      median_NSI_2   = med2,
      p_value        = NA_real_,
      method         = NA_character_
    ))
  }
  
  wt <- wilcox.test(NSI_nor ~ heavy_V_gene, data = df_sub, exact = FALSE)
  
  tibble(
    heavy_V_1      = g1,
    heavy_V_2      = g2,
    n_1            = n1,
    n_2            = n2,
    median_NSI_1   = med1,
    median_NSI_2   = med2,
    p_value        = wt$p.value,
    method         = wt$method
  )
}

# ------------------------------------------------------------------
# 1 & 2. For each antigen, compare NSI-nor:
#    (a) IGHV1-69 vs IGHV1-46
#    (b) IGHV1-69 vs IGHV4-34
#    Only among SNR>=3 hits.
# ------------------------------------------------------------------
res_169_vs_146 <- dat_hits %>%
  group_by(antigen) %>%
  group_modify(~ test_per_antigen_V(.x, "IGHV1-69", "IGHV1-46")) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

res_169_vs_434 <- dat_hits %>%
  group_by(antigen) %>%
  group_modify(~ test_per_antigen_V(.x, "IGHV1-69", "IGHV4-34")) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

write_csv(res_169_vs_146,
          file.path(out_dir, "PA001_V2_perAntigen_IGHV1-69_vs_IGHV1-46_NSInor_hits.csv"))
write_csv(res_169_vs_434,
          file.path(out_dir, "PA001_V2_perAntigen_IGHV1-69_vs_IGHV4-34_NSInor_hits.csv"))

# ------------------------------------------------------------------
# 3. Within IGHV1-46 only, compare NSI-nor for CSR vs min_SHM
#    (again, only among SNR>=3 hits).
# ------------------------------------------------------------------
test_per_antigen_146 <- function(df) {
  df_sub <- df %>% filter(notes %in% c("CSR", "min_SHM"))
  
  n_csr <- sum(df_sub$notes == "CSR")
  n_min <- sum(df_sub$notes == "min_SHM")
  
  med_csr <- ifelse(n_csr > 0, median(df_sub$NSI_nor[df_sub$notes == "CSR"], na.rm = TRUE), NA_real_)
  med_min <- ifelse(n_min > 0, median(df_sub$NSI_nor[df_sub$notes == "min_SHM"], na.rm = TRUE), NA_real_)
  
  if (n_csr < 2 | n_min < 2) {
    return(tibble(
      n_CSR          = n_csr,
      n_min_SHM      = n_min,
      median_NSI_CSR = med_csr,
      median_NSI_min = med_min,
      p_value        = NA_real_,
      method         = NA_character_
    ))
  }
  
  wt <- wilcox.test(NSI_nor ~ notes, data = df_sub, exact = FALSE)
  
  tibble(
    n_CSR          = n_csr,
    n_min_SHM      = n_min,
    median_NSI_CSR = med_csr,
    median_NSI_min = med_min,
    p_value        = wt$p.value,
    method         = wt$method
  )
}

res_146_CSR_vs_min <- dat_hits %>%
  filter(heavy_V_gene == "IGHV1-46") %>%
  group_by(antigen) %>%
  group_modify(~ test_per_antigen_146(.x)) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

write_csv(res_146_CSR_vs_min,
          file.path(out_dir, "PA001_V2_perAntigen_IGHV1-46_CSR_vs_minSHM_NSInor_hits.csv"))


library(dplyr)
library(readr)
library(ggplot2)
library(ggrepel)
library(purrr)

#-----------------------------------
# Paths
#-----------------------------------
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#-----------------------------------
# Helper: generic volcano plot maker
#-----------------------------------
make_volcano <- function(df, comp_label, group1_label, group2_label,
                         out_stub, out_dir,
                         n_label = 10,
                         fdr_cutoff = 0.1) {
  
  df2 <- df %>%
    # protect against zeros
    mutate(
      log2FC        = log2(median_NSI_1 + 1) - log2(median_NSI_2 + 1),
      neg_log10_FDR = -log10(p_adj_BH),
      sig           = !is.na(p_adj_BH) & p_adj_BH < fdr_cutoff &
        !is.na(log2FC)
    )
  
  # Summary counts table
  summary_tbl <- df2 %>%
    summarise(
      n_tested     = sum(!is.na(p_value)),
      n_sig_FDR10  = sum(p_adj_BH < 0.10, na.rm = TRUE),
      n_sig_FDR05  = sum(p_adj_BH < 0.05, na.rm = TRUE)
    )
  
  write_csv(summary_tbl,
            file.path(out_dir, paste0(out_stub, "_summary_counts.csv")))
  
  # choose points to label
  top_labs <- df2 %>%
    filter(sig) %>%
    arrange(p_adj_BH) %>%
    slice_head(n = n_label)
  
  p <- ggplot(df2, aes(x = log2FC, y = neg_log10_FDR)) +
    geom_hline(yintercept = -log10(fdr_cutoff),
               linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
    geom_point(aes(colour = sig), size = 1.7, alpha = 0.8) +
    scale_colour_manual(
      values = c(`FALSE` = "grey70", `TRUE` = "red"),
      guide  = "none"
    ) +
    geom_text_repel(
      data      = top_labs,
      aes(label = antigen),
      size      = 3,
      max.overlaps = Inf,
      box.padding = 0.3,
      point.padding = 0.2
    ) +
    labs(
      title    = comp_label,
      subtitle = paste0(group1_label, " vs ", group2_label,
                        " (per-antigen median NSI-nor)"),
      x        = paste0("log2 fold-change (", group1_label, " / ", group2_label, ")"),
      y        = expression(-log[10]("FDR (BH-adjusted)")),
      caption  = paste(
        "Each point is one autoantigen; log2 fold-change is based on per-antigen",
        "median NSI-nor among SNR≥3 hits in the two groups.",
        "Dashed horizontal line indicates FDR =", fdr_cutoff,
        "based on two-sided Wilcoxon rank-sum tests."
      )
    ) +
    theme_bw(base_size = 9) +
    theme(
      plot.title    = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  # save PNG + PDF
  ggsave(file.path(out_dir, paste0(out_stub, "_volcano.png")),
         plot = p, width = 6, height = 5, dpi = 300)
  ggsave(file.path(out_dir, paste0(out_stub, "_volcano.pdf")),
         plot = p, width = 6, height = 5, device = cairo_pdf)
  
  p
}

#-----------------------------------
# 1) IGHV1-69 vs IGHV1-46
#-----------------------------------
res_69_46 <- read_csv(file.path(out_dir,
                                "PA001_V2_perAntigen_IGHV1-69_vs_IGHV1-46_NSInor_hits.csv"),
                      show_col_types = FALSE)

# Make sure column names match what the helper expects:
# antigen, median_NSI_1 (IGHV1-69), median_NSI_2 (IGHV1-46), p_value, p_adj_BH
p_69_46 <- make_volcano(
  df           = res_69_46,
  comp_label   = "Per-antigen NSI-nor: IGHV1-69 vs IGHV1-46",
  group1_label = "IGHV1-69",
  group2_label = "IGHV1-46",
  out_stub     = "PA001_V2_IGHV1-69_vs_IGHV1-46_NSInor",
  out_dir      = out_dir
)

#-----------------------------------
# 2) IGHV1-69 vs IGHV4-34
#-----------------------------------
res_69_434 <- read_csv(file.path(out_dir,
                                 "PA001_V2_perAntigen_IGHV1-69_vs_IGHV4-34_NSInor_hits.csv"),
                       show_col_types = FALSE)

p_69_434 <- make_volcano(
  df           = res_69_434,
  comp_label   = "Per-antigen NSI-nor: IGHV1-69 vs IGHV4-34",
  group1_label = "IGHV1-69",
  group2_label = "IGHV4-34",
  out_stub     = "PA001_V2_IGHV1-69_vs_IGHV4-34_NSInor",
  out_dir      = out_dir
)

#-----------------------------------
# 3) Within IGHV1-46: CSR vs min_SHM
#-----------------------------------
res_146 <- read_csv(file.path(out_dir,
                              "PA001_V2_perAntigen_IGHV1-46_CSR_vs_minSHM_NSInor_hits.csv"),
                    show_col_types = FALSE)

# For this file we have median_NSI_CSR, median_NSI_min, etc.
res_146_long <- res_146 %>%
  rename(
    median_NSI_1 = median_NSI_CSR,
    median_NSI_2 = median_NSI_min
  )

p_146 <- make_volcano(
  df           = res_146_long,
  comp_label   = "Per-antigen NSI-nor: IGHV1-46 CSR vs min_SHM",
  group1_label = "CSR IGHV1-46",
  group2_label = "min_SHM IGHV1-46",
  out_stub     = "PA001_V2_IGHV1-46_CSR_vs_minSHM_NSInor",
  out_dir      = out_dir
)

# If you want to quickly view them in RStudio:
p_69_46
p_69_434
p_146



# -------------------------------
#  PCA
# -------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(readr)
library(tibble)

# -------------------------------
# 0. Paths
# -------------------------------
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------
# 1. Prepare data for PCA
# -------------------------------
# Ensure we have a 'hit' column
if (!"hit" %in% names(dat)) {
  dat <- dat %>%
    mutate(hit = SNR >= 3)
}

# Only use these heavy V genes
V_keep <- c("IGHV1-46", "IGHV1-69", "IGHV4-34")  # includes your 1-46, 1-69, 4-34 set

dat_pca <- dat %>%
  filter(heavy_V_gene %in% V_keep) %>%
  # Use NSI-nor for hits, 0 for non-hits so PCA reflects binding profile
  mutate(NSI_for_pca = if_else(hit, NSI_nor, 0)) %>%
  select(Ab_ID, heavy_V_gene, antigen, NSI_for_pca)

# Per-antibody meta (one row per Ab)
meta_ab <- dat_pca %>%
  select(Ab_ID, heavy_V_gene) %>%
  distinct()

# Wide matrix: rows = Ab_ID, columns = autoantigens
wide_mat <- dat_pca %>%
  select(Ab_ID, antigen, NSI_for_pca) %>%
  distinct() %>%
  pivot_wider(
    names_from  = antigen,
    values_from = NSI_for_pca,
    values_fill = 0
  ) %>%
  as.data.frame()

rownames(wide_mat) <- wide_mat$Ab_ID
wide_mat$Ab_ID <- NULL

mat <- as.matrix(wide_mat)
# ---- NEW: remove constant / zero-variance antigens ----
col_sd <- apply(mat, 2, sd, na.rm = TRUE)
table(col_sd == 0)  # just to see how many are being dropped

mat_filt <- mat[, col_sd > 0, drop = FALSE]

# optional: message on how many antigens kept
cat("Antigens kept for PCA:", ncol(mat_filt),
    "of", ncol(mat), "total\n")
# -------------------------------
# 2. Run PCA
# -------------------------------
pca_res <- prcomp(mat_filt, center = TRUE, scale. = TRUE)

scores <- pca_res$x %>%
  as.data.frame() %>%
  rownames_to_column("Ab_ID") %>%
  left_join(meta_ab, by = "Ab_ID")

# % variance explained for axis labels
var_expl <- (pca_res$sdev^2) / sum(pca_res$sdev^2)
pc1_lab  <- paste0("PC1 (", round(var_expl[1] * 100, 1), "%)")
pc2_lab  <- paste0("PC2 (", round(var_expl[2] * 100, 1), "%)")

# -------------------------------
# 3. Plot PC1 vs PC2, colored by heavy_V_gene
# -------------------------------
p_pca <- ggplot(scores, aes(x = PC1, y = PC2, color = heavy_V_gene, label = Ab_ID)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_text_repel(size = 3, max.overlaps = Inf) +
  labs(
    title    = "PCA of autoantigen-binding profiles",
    subtitle = "Antibodies using IGHV1-46, IGHV1-69, IGHV4-34 (NSI-nor for SNR≥3 hits; 0 otherwise)",
    x        = pc1_lab,
    y        = pc2_lab,
    color    = "heavy_V_gene",
    caption  = "Each point is one mAb; PCA was performed on per-antigen NSI-nor profiles (hits only)."
  ) +
  theme_bw(base_size = 9) +
  theme(
    plot.title    = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

p_pca  # view in RStudio

# -------------------------------
# 4. Save PNG + PDF
# -------------------------------
ggsave(
  filename = file.path(out_dir, "PA001_V2_PCA_IGHV1-46_1-69_4-34_NSInor_hits.png"),
  plot     = p_pca,
  width    = 6,
  height   = 5,
  dpi      = 300
)

ggsave(
  filename = file.path(out_dir, "PA001_V2_PCA_IGHV1-46_1-69_4-34_NSInor_hits.pdf"),
  plot     = p_pca,
  width    = 6,
  height   = 5,
  device   = cairo_pdf
)


library(dplyr)
library(readr)
library(ggplot2)
library(ggrepel)
library(tibble)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# =========================
# Generic Δ-median volcano
# =========================
make_volcano_diff <- function(df, comp_label, group1_label, group2_label,
                              out_stub, out_dir,
                              n_label = 10,
                              fdr_cutoff = 0.1) {
  
  df2 <- df %>%
    mutate(
      diff_median   = median_NSI_1 - median_NSI_2,  # Δ median NSI-nor
      neg_log10_FDR = -log10(p_adj_BH),
      sig           = !is.na(p_adj_BH) & p_adj_BH < fdr_cutoff & !is.na(diff_median)
    )
  
  # summary of how many tests / sig antigens
  summary_tbl <- df2 %>%
    summarise(
      n_tested     = sum(!is.na(p_value)),
      n_sig_FDR10  = sum(p_adj_BH < 0.10, na.rm = TRUE),
      n_sig_FDR05  = sum(p_adj_BH < 0.05, na.rm = TRUE)
    )
  write_csv(summary_tbl,
            file.path(out_dir, paste0(out_stub, "_summary_counts.csv")))
  
  # label top significant antigens (lowest FDR)
  top_labs <- df2 %>%
    filter(sig) %>%
    arrange(p_adj_BH) %>%
    slice_head(n = n_label)
  
  p <- ggplot(df2, aes(x = diff_median, y = neg_log10_FDR)) +
    geom_hline(yintercept = -log10(fdr_cutoff),
               linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
    geom_point(aes(colour = sig), size = 1.7, alpha = 0.8) +
    scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "red"),
                        guide = "none") +
    geom_text_repel(
      data        = top_labs,
      aes(label   = antigen),
      size        = 3,
      max.overlaps = Inf,
      box.padding = 0.3,
      point.padding = 0.2
    ) +
    labs(
      title    = comp_label,
      subtitle = paste0(group1_label, " vs ", group2_label,
                        " (per-antigen median NSI-nor, SNR≥3 hits)"),
      x        = paste0("Difference in median NSI-nor (", group1_label,
                        " − ", group2_label, ")"),
      y        = expression(-log[10]("FDR (BH-adjusted)")),
      caption  = paste(
        "x-axis is the difference in per-Ag",
        "median NSI-nor between the two mAbs among SNR≥3 hits.",
        "Horizontal dashed line marks FDR =", fdr_cutoff,
        "from Mann-Whitney tests."
      )
    ) +
    theme_bw(base_size = 7) +
    theme(
      plot.title    = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  # save PNG + PDF
  ggsave(file.path(out_dir, paste0(out_stub, "_volcano.png")),
         plot = p, width = 6, height = 5, dpi = 300)
  ggsave(file.path(out_dir, paste0(out_stub, "_volcano.pdf")),
         plot = p, width = 6, height = 5, device = cairo_pdf)
  
  p
}

# =========================
# 1) IGHV1-69 vs IGHV1-46
# =========================
res_69_46 <- read_csv(
  file.path(out_dir, "PA001_V2_perAntigen_IGHV1-69_vs_IGHV1-46_NSInor_hits.csv"),
  show_col_types = FALSE
)

p_69_46 <- make_volcano_diff(
  df           = res_69_46,
  comp_label   = "Per-antigen NSI-nor: IGHV1-69 vs IGHV1-46",
  group1_label = "IGHV1-69",
  group2_label = "IGHV1-46",
  out_stub     = "PA001_V2_IGHV1-69_vs_IGHV1-46_NSInor",
  out_dir      = out_dir
)

# =========================
# 2) IGHV1-69 vs IGHV4-34
# =========================
res_69_434 <- read_csv(
  file.path(out_dir, "PA001_V2_perAntigen_IGHV1-69_vs_IGHV4-34_NSInor_hits.csv"),
  show_col_types = FALSE
)

p_69_434 <- make_volcano_diff(
  df           = res_69_434,
  comp_label   = "Per-antigen NSI-nor: IGHV1-69 vs IGHV4-34",
  group1_label = "IGHV1-69",
  group2_label = "IGHV4-34",
  out_stub     = "PA001_V2_IGHV1-69_vs_IGHV4-34_NSInor",
  out_dir      = out_dir
)

# =========================
# 3) IGHV1-46: CSR vs min_SHM
# =========================
res_146 <- read_csv(
  file.path(out_dir, "PA001_V2_perAntigen_IGHV1-46_CSR_vs_minSHM_NSInor_hits.csv"),
  show_col_types = FALSE
)

# rename so the helper can treat CSR as group1, min_SHM as group2
res_146_long <- res_146 %>%
  rename(
    median_NSI_1 = median_NSI_CSR,
    median_NSI_2 = median_NSI_min
  )

p_146 <- make_volcano_diff(
  df           = res_146_long,
  comp_label   = "Per-antigen NSI-nor: IGHV1-46 CSR vs min_SHM",
  group1_label = "CSR IGHV1-46",
  group2_label = "min_SHM IGHV1-46",
  out_stub     = "PA001_V2_IGHV1-46_CSR_vs_minSHM_NSInor",
  out_dir      = out_dir
)

# =========================
# 4) IGHV4-34 vs IGHV1-46
# =========================
res_434_146 <- read_csv(
  file.path(out_dir, "PA001_V2_perAntigen_IGHV4-34_vs_IGHV1-46_NSInor_hits.csv"),
  show_col_types = FALSE
)

p_434_146 <- make_volcano_diff(
  df           = res_434_146,
  comp_label   = "Per-antigen NSI-nor: IGHV4-34 vs IGHV1-46",
  group1_label = "IGHV4-34",
  group2_label = "IGHV1-46",
  out_stub     = "PA001_V2_IGHV4-34_vs_IGHV1-46_NSInor",
  out_dir      = out_dir
)

# If you want to see them in RStudio:
p_69_46
p_69_434
p_146
p_434_146
