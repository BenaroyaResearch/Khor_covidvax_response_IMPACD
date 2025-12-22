# ================================================================================
# 2025 Dec 18 (updated)
# Quanzhen Li combined hit threshold (antigen retention):
#   keep antigen if ANY measurement passes: NSI_nor > 500, SBR > 1.2, SNR > 3
#
# For kept antigens:
#   - per-antigen MW tests (two-sided) on NSI_nor between V-gene pairs
#   - MW uses ALL rows for that antigen (incl below-threshold)
#   - Plot only antigens with p < 0.05 AND (median(NSI_nor) > 500 in EITHER group)
#   - Facet labels include MW p-value
#   - Export PNG + PDF + stats table
# ================================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(readxl)
})

# -----------------------------
# 0) Paths
# -----------------------------
base_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD"
tab_dir  <- file.path(base_dir, "tables_RG_2025_05")

nsi_path  <- file.path(tab_dir, "PA679511_PA001_V2_igg_NSI-nor.csv")
snr_path  <- file.path(tab_dir, "PA679511_PA001_V2_igg_SNR.csv")
xlsx_path <- file.path(tab_dir, "PA679511_PA001-V2_IgG data.xlsx")
anno_path <- file.path(tab_dir, "PA679511_PA001_V2_igg_anno.csv")

out_dir <- file.path(base_dir, "results_RG_2025_05", "PA679511_PA001_V2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1) Read NSI, SNR, SBR, annotation (preserve column names)
# -----------------------------
nsin <- read.csv(nsi_path, check.names = FALSE)
snr  <- read.csv(snr_path, check.names = FALSE)

# SBR from Excel sheet "IgG_SBR"
sbr <- read_excel(xlsx_path, sheet = "IgG_SBR", .name_repair = "minimal")

# Assume first column is antigen in all tables
nsin_long <- nsin %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "NSI_nor")

snr_long <- snr %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "SNR")

sbr_long <- sbr %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "SBR")

dat <- nsin_long %>%
  left_join(snr_long, by = c("antigen", "Ab_ID")) %>%
  left_join(sbr_long, by = c("antigen", "Ab_ID"))

annot <- read.csv(anno_path, strip.white = TRUE, check.names = FALSE) %>%
  mutate(Ab_ID = trimws(Ab_ID))

dat <- dat %>%
  mutate(Ab_ID = trimws(Ab_ID)) %>%
  left_join(annot, by = "Ab_ID")

# Safety check (will print counts; helps catch Ab_ID join issues)
message("Rows with missing heavy_V_gene after annotation join: ",
        sum(is.na(dat$heavy_V_gene)))

# -----------------------------
# 2) Apply Quanzhen Li combined threshold (for antigen retention only)
# -----------------------------
ns_thr  <- 500
sbr_thr <- 1.2
snr_thr <- 3

dat <- dat %>%
  mutate(hit_qz = (NSI_nor > ns_thr) & (SBR > sbr_thr) & (SNR > snr_thr))

# Keep only antigens with ≥1 hit_qz (any Ab_ID)
antigens_keep <- dat %>%
  group_by(antigen) %>%
  summarise(any_hit_qz = any(hit_qz, na.rm = TRUE), .groups = "drop") %>%
  filter(any_hit_qz) %>%
  pull(antigen)

dat_f <- dat %>%
  filter(antigen %in% antigens_keep)

message("Antigens retained after Quanzhen Li filter: ", length(unique(dat_f$antigen)))

# -----------------------------
# 3) Helper: per-antigen MW + sig-only facet boxplots w/ median gate
# -----------------------------
make_boxplots_for_pair_sigOnly_medianGate <- function(df,
                                                      v1, v2,
                                                      label1, label2,
                                                      out_stub,
                                                      out_dir,
                                                      p_cutoff = 0.05,
                                                      median_cutoff = 500) {
  
  df_sub <- df %>%
  filter(heavy_V_gene %in% c(v1, v2)) %>%
  mutate(heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))) %>%
  filter(is.finite(NSI_nor)) %>%
  mutate(NSI_qz = if_else(hit_qz %in% TRUE, NSI_nor, 0))

  
  # Per-antigen stats: n, medians (by group), MW p
  stats_tbl <- df_sub %>%
    group_by(antigen) %>%
    group_modify(~{
      n1 <- sum(.x$heavy_V_gene == v1, na.rm = TRUE)
      n2 <- sum(.x$heavy_V_gene == v2, na.rm = TRUE)
      
      med1 <- suppressWarnings(median(.x$NSI_nor[.x$heavy_V_gene == v1], na.rm = TRUE))
      med2 <- suppressWarnings(median(.x$NSI_nor[.x$heavy_V_gene == v2], na.rm = TRUE))
      
      # median gate for plotting: EITHER group median > 500 (computed on ALL rows)
      pass_median_gate <- is.finite(med1) && is.finite(med2) && (max(med1, med2) > median_cutoff)
      
      if (n1 >= 2 && n2 >= 2) {
        wt <- wilcox.test(NSI_nor ~ heavy_V_gene, data = .x, exact = FALSE)
        tibble(
          n_v1 = n1,
          n_v2 = n2,
          median_v1 = med1,
          median_v2 = med2,
          p_value = wt$p.value,
          pass_median_gate = pass_median_gate
        )
      } else {
        tibble(
          n_v1 = n1,
          n_v2 = n2,
          median_v1 = med1,
          median_v2 = med2,
          p_value = NA_real_,
          pass_median_gate = pass_median_gate
        )
      }
    }) %>%
    ungroup() %>%
    mutate(
      sig = !is.na(p_value) & (p_value < p_cutoff),
      plot_me = sig & pass_median_gate,
      antigen_label_all = ifelse(
        is.na(p_value),
        paste0(antigen, "\nMW p = NA"),
        paste0(antigen, "\nMW p = ", signif(p_value, 2))
      )
    )
  
  # Save full stats table (all antigens that made it to df_sub)
  write_csv(stats_tbl, file.path(out_dir, paste0(out_stub, "_stats.csv")))
  
  # Restrict to those that should be plotted
  sig_tbl <- stats_tbl %>%
    filter(plot_me) %>%
    mutate(antigen_label = paste0(antigen, "\nMW p = ", signif(p_value, 2)))
  
  if (nrow(sig_tbl) == 0) {
    message("No antigens passed (p < ", p_cutoff,
            " AND either-group median(NSI_nor) > ", median_cutoff,
            ") for ", out_stub, " — stats written, no figure created.")
    return(NULL)
  }
  
  df_plot <- df_sub %>%
    inner_join(sig_tbl %>% select(antigen, antigen_label), by = "antigen")
  
  p <- ggplot(df_plot, aes(x = heavy_V_gene, y = NSI_nor, fill = heavy_V_gene)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
    facet_wrap(~ antigen_label, scales = "free_y") +
    labs(
      title    = paste0("Autoantigen NSI-nor: ", label1, " vs ", label2),
      subtitle = paste0(
        "Shown: MW p < ", p_cutoff,
        " AND either-group median(NSI-nor) > ", median_cutoff,
        " | Antigens retained by ≥1 (NSI>500, SBR>1.2, SNR>3) hit"
      ),
      x        = "Heavy-chain V gene",
      y        = "NSI-nor"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "none",
      plot.title      = element_text(hjust = 0.5),
      plot.subtitle   = element_text(hjust = 0.5),
      strip.text      = element_text(size = 8)
    )
  
  # Export PNG + PDF
  ggsave(
    filename = file.path(out_dir, paste0(out_stub, "_sigOnly_medianGT", median_cutoff, ".png")),
    plot     = p,
    width    = 15,
    height   = 10,
    dpi      = 300
  )
  
  # Use base pdf device (more portable than cairo_pdf)
  ggsave(
    filename = file.path(out_dir, paste0(out_stub, "_sigOnly_medianGT", median_cutoff, ".pdf")),
    plot     = p,
    width    = 15,
    height   = 10,
    device   = "pdf"
  )
  
  p
}

# -----------------------------
# 4) Run the two comparisons
# -----------------------------
p_434_169_sig <- make_boxplots_for_pair_sigOnly_medianGate(
  df       = dat_f,
  v1       = "IGHV4-34",
  v2       = "IGHV1-69",
  label1   = "IGHV4-34 (autoimmune_V)",
  label2   = "IGHV1-69 (non_autoimmune)",
  out_stub = "PA001_V2_boxplots_IGHV4-34_vs_IGHV1-69_NSI",
  out_dir  = out_dir,
  p_cutoff = 0.05,
  median_cutoff = 500
)

p_146_169_sig <- make_boxplots_for_pair_sigOnly_medianGate(
  df       = dat_f,
  v1       = "IGHV1-46",
  v2       = "IGHV1-69",
  label1   = "IGHV1-46 (autoimmune_V)",
  label2   = "IGHV1-69 (non_autoimmune)",
  out_stub = "PA001_V2_boxplots_IGHV1-46_vs_IGHV1-69_NSI",
  out_dir  = out_dir,
  p_cutoff = 0.05,
  median_cutoff = 500
)

# View in RStudio (if non-NULL)
p_434_169_sig
p_146_169_sig


# =========================================================================================
# 18 Dec 2025
# Forest plot of per-autoantigen median difference (v1 − v2) with bootstrap 95% CI
# Volcano plot (median difference vs −log10(MW p))
# Raincloud-style stacked plot (distribution per antigen, two V-gene groups) using ggdist
# =========================================================================================

#install.packages("ggdist")
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(readxl)
  library(ggdist)   # raincloud-style stats
})

# =========================
# 0) Paths
# =========================
base_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD"
tab_dir  <- file.path(base_dir, "tables_RG_2025_05")

nsi_path  <- file.path(tab_dir, "PA679511_PA001_V2_igg_NSI-nor.csv")
snr_path  <- file.path(tab_dir, "PA679511_PA001_V2_igg_SNR.csv")
xlsx_path <- file.path(tab_dir, "PA679511_PA001-V2_IgG data.xlsx")
anno_path <- file.path(tab_dir, "PA679511_PA001_V2_igg_anno.csv")

out_dir <- file.path(base_dir, "results_RG_2025_05", "PA679511_PA001_V2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# =========================
# 1) Read NSI, SNR, SBR, annotation (preserve column names)
# =========================
nsin <- read.csv(nsi_path, check.names = FALSE)
snr  <- read.csv(snr_path, check.names = FALSE)
sbr  <- read_excel(xlsx_path, sheet = "IgG_SBR", .name_repair = "minimal")

nsin_long <- nsin %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "NSI_nor")

snr_long <- snr %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "SNR")

sbr_long <- sbr %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "SBR")

dat <- nsin_long %>%
  left_join(snr_long, by = c("antigen", "Ab_ID")) %>%
  left_join(sbr_long, by = c("antigen", "Ab_ID"))

annot <- read.csv(anno_path, strip.white = TRUE, check.names = FALSE) %>%
  mutate(Ab_ID = trimws(Ab_ID))

dat <- dat %>%
  mutate(Ab_ID = trimws(Ab_ID)) %>%
  left_join(annot, by = "Ab_ID")

message("Rows with missing heavy_V_gene after annotation join: ",
        sum(is.na(dat$heavy_V_gene)))

# =========================
# 2) Quanzhen Li hit + antigen retention
# =========================
ns_thr  <- 500
sbr_thr <- 1.2
snr_thr <- 3

dat <- dat %>%
  mutate(hit_qz = (NSI_nor > ns_thr) & (SBR > sbr_thr) & (SNR > snr_thr))

antigens_keep <- dat %>%
  group_by(antigen) %>%
  summarise(any_hit_qz = any(hit_qz, na.rm = TRUE), .groups = "drop") %>%
  filter(any_hit_qz) %>%
  pull(antigen)

dat_f <- dat %>% filter(antigen %in% antigens_keep)

message("Antigens retained after Quanzhen Li filter: ", length(unique(dat_f$antigen)))

# =========================
# 3) Utilities
# =========================

# Heuristic “related antigen family” grouping (edit this list anytime)
antigen_family <- function(x) {
  if (startsWith(x, "Collagen")) return("Collagen")
  if (startsWith(x, "Fibrinogen")) return("Fibrinogen")
  if (startsWith(x, "Histone")) return("Histone")
  if (startsWith(x, "Ribo")) return("Ribosomal/Phospho")
  if (startsWith(x, "U1-")) return("U1-snRNP")
  if (startsWith(x, "CENP")) return("Centromere")
  return("Other")
}

# Bootstrap CI for median difference (median(v1) - median(v2))
boot_median_diff_ci <- function(x1, x2, B = 2000, conf = 0.95, seed = 1) {
  x1 <- x1[is.finite(x1)]
  x2 <- x2[is.finite(x2)]
  if (length(x1) < 2 || length(x2) < 2) return(c(NA_real_, NA_real_))
  
  set.seed(seed)
  d <- replicate(B, {
    m1 <- median(sample(x1, size = length(x1), replace = TRUE), na.rm = TRUE)
    m2 <- median(sample(x2, size = length(x2), replace = TRUE), na.rm = TRUE)
    m1 - m2
  })
  alpha <- (1 - conf) / 2
  stats::quantile(d, probs = c(alpha, 1 - alpha), na.rm = TRUE, names = FALSE)
}

summarise_pair <- function(df, v1, v2,
                           p_cutoff = 0.05,
                           median_cutoff = 500,
                           B = 2000,
                           seed = 1) {
  
  df_sub <- df %>%
    filter(heavy_V_gene %in% c(v1, v2)) %>%
    mutate(heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2)))
  
  stats_tbl <- df_sub %>%
    group_by(antigen) %>%
    group_modify(~{
      n1 <- sum(.x$heavy_V_gene == v1, na.rm = TRUE)
      n2 <- sum(.x$heavy_V_gene == v2, na.rm = TRUE)
      
      x1 <- .x$NSI_nor[.x$heavy_V_gene == v1]
      x2 <- .x$NSI_nor[.x$heavy_V_gene == v2]
      
      med1 <- suppressWarnings(median(x1, na.rm = TRUE))
      med2 <- suppressWarnings(median(x2, na.rm = TRUE))
      effect <- med1 - med2
      
      pass_n <- (n1 >= 2) & (n2 >= 2)
      pass_median_gate <- is.finite(med1) && is.finite(med2) && (max(med1, med2) > median_cutoff)
      
      if (pass_n) {
        wt <- wilcox.test(NSI_nor ~ heavy_V_gene, data = .x, exact = FALSE)
        ci <- boot_median_diff_ci(x1, x2, B = B, conf = 0.95, seed = seed)
        
        tibble(
          n_v1 = n1, n_v2 = n2,
          median_v1 = med1, median_v2 = med2,
          effect_median_diff = effect,
          ci_low = ci[1], ci_high = ci[2],
          p_value = wt$p.value,
          pass_median_gate = pass_median_gate
        )
      } else {
        tibble(
          n_v1 = n1, n_v2 = n2,
          median_v1 = med1, median_v2 = med2,
          effect_median_diff = effect,
          ci_low = NA_real_, ci_high = NA_real_,
          p_value = NA_real_,
          pass_median_gate = pass_median_gate
        )
      }
    }) %>%
    ungroup() %>%
    mutate(
      sig = !is.na(p_value) & (p_value < p_cutoff),
      plot_me = sig & pass_median_gate,
      family = vapply(as.character(antigen), antigen_family, character(1))
    )
  
  list(df_sub = df_sub, stats_tbl = stats_tbl)
}

order_antigens <- function(stats_plot) {
  # Order by family (heuristic) then by effect size (descending) within family
  fam_levels <- c("Collagen", "Fibrinogen", "Histone", "Ribosomal/Phospho", "U1-snRNP", "Centromere", "Other")
  stats_plot %>%
    mutate(family = factor(family, levels = fam_levels)) %>%
    arrange(family, desc(effect_median_diff)) %>%
    pull(antigen) %>%
    unique()
}

# =========================
# 4) Plot builders
# =========================

make_forest <- function(stats_tbl, v1, v2, out_stub, out_dir) {
  stats_plot <- stats_tbl %>% filter(plot_me)
  
  if (nrow(stats_plot) == 0) {
    message("Forest: no antigens to plot for ", out_stub)
    return(NULL)
  }
  
  ord <- order_antigens(stats_plot)
  stats_plot <- stats_plot %>%
    mutate(antigen_f = factor(antigen, levels = ord))
  
  p <- ggplot(stats_plot, aes(y = antigen_f, x = effect_median_diff)) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2) +
    geom_point(size = 2) +
    labs(
      title = paste0("Per-autoantigen median(NSI-nor) difference: ", v1, " − ", v2),
      subtitle = "Shown: MW p < 0.05 AND either-group median(NSI-nor) > 500; CI = bootstrap 95%",
      x = "Median difference in NSI-nor",
      y = "Autoantigen"
    ) +
    theme_bw(base_size = 10)
  
  ggsave(file.path(out_dir, paste0(out_stub, "_forest_medianDiff.png")),
         p, width = 10, height = max(4, 0.28 * nrow(stats_plot) + 1), dpi = 300)
  ggsave(file.path(out_dir, paste0(out_stub, "_forest_medianDiff.pdf")),
         p, width = 10, height = max(4, 0.28 * nrow(stats_plot) + 1), device = "pdf")
  
  p
}

make_volcano <- function(stats_tbl, v1, v2, out_stub, out_dir) {
  stats_plot <- stats_tbl %>% filter(plot_me)
  
  if (nrow(stats_plot) == 0) {
    message("Volcano: no antigens to plot for ", out_stub)
    return(NULL)
  }
  
  # Label all plotted antigens (since the set is already filtered)
  p <- ggplot(stats_plot, aes(x = effect_median_diff, y = -log10(p_value))) +
    geom_hline(yintercept = -log10(0.05), linewidth = 0.4) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    geom_point(size = 2) +
    geom_text(aes(label = antigen), nudge_y = 0.05, size = 3, check_overlap = TRUE) +
    labs(
      title = paste0("Volcano: ", v1, " vs ", v2, " (per autoantigen)"),
      subtitle = "Only plotted antigens are included (MW p < 0.05 AND either-group median(NSI-nor) > 500)",
      x = paste0("Median(NSI-nor) difference: ", v1, " − ", v2),
      y = expression(-log[10]("MW p-value"))
    ) +
    theme_bw(base_size = 10)
  
  ggsave(file.path(out_dir, paste0(out_stub, "_volcano_medianDiff.png")),
         p, width = 7, height = 5, dpi = 300)
  ggsave(file.path(out_dir, paste0(out_stub, "_volcano_medianDiff.pdf")),
         p, width = 7, height = 5, device = "pdf")
  
  p
}

make_raincloud <- function(df_sub, stats_tbl, v1, v2, out_stub, out_dir) {
  stats_plot <- stats_tbl %>% filter(plot_me)
  
  if (nrow(stats_plot) == 0) {
    message("Raincloud: no antigens to plot for ", out_stub)
    return(NULL)
  }
  
  ord <- order_antigens(stats_plot)
  
  df_plot <- df_sub %>%
    semi_join(stats_plot %>% select(antigen), by = "antigen") %>%
    mutate(
      antigen_f = factor(antigen, levels = ord),
      heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))
    )
  
  # “Single plot” stacked by antigen: distribution + points
  p <- ggplot(df_plot, aes(x = NSI_nor, y = antigen_f, fill = heavy_V_gene)) +
    ggdist::stat_halfeye(
      aes(slab_alpha = after_stat(pdf)),
      position = position_dodge(width = 0.7),
      justification = -0.15,
      point_interval = "median_qi",
      .width = 0.5
    ) +
    geom_point(
      aes(color = heavy_V_gene),
      position = position_jitterdodge(jitter.width = 0, jitter.height = 0.12, dodge.width = 0.7),
      size = 1.2,
      alpha = 0.7,
      show.legend = FALSE
    ) +
    labs(
      title = paste0("Raincloud-style NSI-nor distributions by autoantigen: ", v1, " vs ", v2),
      subtitle = "Shown: MW p < 0.05 AND either-group median(NSI-nor) > 500; NSI-nor on linear scale",
      x = "NSI-nor",
      y = "Autoantigen",
      fill = "Heavy-chain V gene"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "top"
    )
  
  ggsave(file.path(out_dir, paste0(out_stub, "_raincloud_stacked.png")),
         p, width = 10, height = max(4, 0.30 * length(ord) + 1), dpi = 300)
  ggsave(file.path(out_dir, paste0(out_stub, "_raincloud_stacked.pdf")),
         p, width = 10, height = max(4, 0.30 * length(ord) + 1), device = "pdf")
  
  p
}

# =========================
# 5) Run both comparisons separately
# =========================

run_all_three_plots <- function(df, v1, v2, out_stub, out_dir,
                                p_cutoff = 0.05, median_cutoff = 500,
                                B = 2000, seed = 1) {
  
  res <- summarise_pair(df, v1, v2, p_cutoff = p_cutoff, median_cutoff = median_cutoff, B = B, seed = seed)
  df_sub <- res$df_sub
  stats_tbl <- res$stats_tbl
  
  # Keep a CSV of the per-antigen stats used for these plots (handy for PI questions)
  readr::write_csv(stats_tbl, file.path(out_dir, paste0(out_stub, "_stats_for_singlePlots.csv")))
  
  p1 <- make_forest(stats_tbl, v1, v2, out_stub, out_dir)
  p2 <- make_volcano(stats_tbl, v1, v2, out_stub, out_dir)
  p5 <- make_raincloud(df_sub, stats_tbl, v1, v2, out_stub, out_dir)
  
  list(forest = p1, volcano = p2, raincloud = p5, stats = stats_tbl)
}

# (1) IGHV4-34 vs IGHV1-69
res_434_169 <- run_all_three_plots(
  df       = dat_f,
  v1       = "IGHV4-34",
  v2       = "IGHV1-69",
  out_stub = "PA001_V2_IGHV4-34_vs_IGHV1-69",
  out_dir  = out_dir,
  p_cutoff = 0.05,
  median_cutoff = 500,
  B = 2000,
  seed = 1
)

# (2) IGHV1-46 vs IGHV1-69
res_146_169 <- run_all_three_plots(
  df       = dat_f,
  v1       = "IGHV1-46",
  v2       = "IGHV1-69",
  out_stub = "PA001_V2_IGHV1-46_vs_IGHV1-69",
  out_dir  = out_dir,
  p_cutoff = 0.05,
  median_cutoff = 500,
  B = 2000,
  seed = 1
)

# View in RStudio
res_434_169$forest
res_434_169$volcano
res_434_169$raincloud

res_146_169$forest
res_146_169$volcano
res_146_169$raincloud


# =========================================================================================
# 18 Dec 2025
# PLOTZ: 
# Two-column median heatmap + p track (patchwork)
# Dumbbell (medians) + IQR segments
# Barcode-style raw ticks + medians
# =========================================================================================

# 
# suppressPackageStartupMessages({
#   library(dplyr)
#   library(tidyr)
#   library(ggplot2)
#   library(readr)
#   library(patchwork)
# })
# 
# # -----------------------------
# # USER-SET OUTPUT DIR
# # -----------------------------
# out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# 
# # -----------------------------
# # Hard requirements check
# # -----------------------------
# req_cols <- c("antigen", "heavy_V_gene", "NSI_nor", "hit_qz")
# miss <- setdiff(req_cols, names(dat_f))
# if (length(miss) > 0) stop("dat_f is missing required columns: ", paste(miss, collapse = ", "))
# 
# # -----------------------------
# # Plotting rules (from you)
# # -----------------------------
# p_cutoff      <- 0.05
# median_cutoff <- 500
# min_n_per_grp <- 2
# 
# # -----------------------------
# # Heuristic family grouping for nicer ordering
# # (edit/extend as you like)
# # -----------------------------
# antigen_family <- function(x) {
#   if (startsWith(x, "Collagen")) return("Collagen")
#   if (startsWith(x, "Fibrinogen")) return("Fibrinogen")
#   if (startsWith(x, "Histone")) return("Histone")
#   if (grepl("^Ribo", x)) return("Ribosomal/Phospho")
#   if (grepl("^U1-", x)) return("U1-snRNP")
#   if (grepl("^CENP", x)) return("Centromere")
#   return("Other")
# }
# 
# order_antigens <- function(stats_plot) {
#   fam_levels <- c("Collagen", "Fibrinogen", "Histone", "Ribosomal/Phospho", "U1-snRNP", "Centromere", "Other")
#   stats_plot %>%
#     mutate(
#       family = factor(family, levels = fam_levels),
#       antigen = as.character(antigen)
#     ) %>%
#     arrange(family, desc(effect_median_diff), antigen) %>%
#     pull(antigen) %>%
#     unique()
# }
# 
# # -----------------------------
# # Core summarization for a V-gene pair
# # Implements:
# # - MW uses ALL rows (within the pair) for retained antigens
# # - n>=2 per group
# # - keep for plotting: p<0.05 AND either median>500
# # -----------------------------
# summarise_pair <- function(df, v1, v2) {
#   
#   df_sub <- df %>%
#     filter(heavy_V_gene %in% c(v1, v2)) %>%
#     mutate(heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))) %>%
#     filter(is.finite(NSI_nor))
#   
#   stats_tbl <- df_sub %>%
#     group_by(antigen) %>%
#     group_modify(~{
#       n1 <- sum(.x$heavy_V_gene == v1)
#       n2 <- sum(.x$heavy_V_gene == v2)
#       
#       x1 <- .x$NSI_nor[.x$heavy_V_gene == v1]
#       x2 <- .x$NSI_nor[.x$heavy_V_gene == v2]
#       
#       med1 <- median(x1, na.rm = TRUE)
#       med2 <- median(x2, na.rm = TRUE)
#       eff  <- med1 - med2
#       
#       q1_1 <- quantile(x1, 0.25, na.rm = TRUE, names = FALSE)
#       q3_1 <- quantile(x1, 0.75, na.rm = TRUE, names = FALSE)
#       q1_2 <- quantile(x2, 0.25, na.rm = TRUE, names = FALSE)
#       q3_2 <- quantile(x2, 0.75, na.rm = TRUE, names = FALSE)
#       
#       pass_n <- (n1 >= min_n_per_grp) & (n2 >= min_n_per_grp)
#       pass_median_gate <- is.finite(med1) && is.finite(med2) && (max(med1, med2) > median_cutoff)
#       
#       if (pass_n) {
#         wt <- wilcox.test(NSI_nor ~ heavy_V_gene, data = .x, exact = FALSE)
#         tibble(
#           n_v1 = n1, n_v2 = n2,
#           median_v1 = med1, median_v2 = med2,
#           q25_v1 = q1_1, q75_v1 = q3_1,
#           q25_v2 = q1_2, q75_v2 = q3_2,
#           effect_median_diff = eff,
#           p_value = wt$p.value,
#           pass_median_gate = pass_median_gate
#         )
#       } else {
#         tibble(
#           n_v1 = n1, n_v2 = n2,
#           median_v1 = med1, median_v2 = med2,
#           q25_v1 = q1_1, q75_v1 = q3_1,
#           q25_v2 = q1_2, q75_v2 = q3_2,
#           effect_median_diff = eff,
#           p_value = NA_real_,
#           pass_median_gate = pass_median_gate
#         )
#       }
#     }) %>%
#     ungroup() %>%
#     mutate(
#       sig = !is.na(p_value) & (p_value < p_cutoff),
#       plot_me = sig & pass_median_gate,
#       family = vapply(as.character(antigen), antigen_family, character(1))
#     )
#   # ---- DEBUG: inspect specific antigens (raw medians used for plot_me gate)
#   dbg_antigens <- c("KU (P70/P80)", "Collagen III", "Collagen I", "BPI", "AQP4")
#   
#   message("\n==== DEBUG: raw NSI_nor medians + n (used for pass_median_gate) ====")
#   
#   stats_tbl %>%
#     filter(antigen %in% dbg_antigens) %>%
#     arrange(antigen) %>%
#     mutate(
#       med_max = pmax(median_v1, median_v2),
#       pass_gate_expected = is.finite(med_max) & (med_max > median_cutoff)
#     ) %>%
#     select(antigen, n_v1, n_v2, median_v1, median_v2, med_max, pass_median_gate, pass_gate_expected, p_value) %>%
#     print(n = Inf)
#   
#   # Per antigen x gene summaries (for heat/dot)
#   sum_tbl <- df_sub %>%
#     group_by(antigen, heavy_V_gene) %>%
#     summarise(
#       median_nsi = median(NSI_nor, na.rm = TRUE),
#       frac_hit_qz = mean(hit_qz %in% TRUE, na.rm = TRUE),  # fraction TRUE among rows
#       n = dplyr::n(),
#       .groups = "drop"
#     )
#   
#   message("\n==== DEBUG: hit-thresholded medians used for dot color (median_NSI_qz) ====")
#   
#   sum_tbl %>%
#     filter(antigen %in% dbg_antigens) %>%
#     arrange(antigen, heavy_V_gene) %>%
#     select(antigen, heavy_V_gene, median_NSI_qz, median_NSI_qz_cap, frac_hit_qz, n) %>%
#     print(n = Inf)
#   
#   list(df_sub = df_sub, stats_tbl = stats_tbl, sum_tbl = sum_tbl)
# }
# 
# # -----------------------------
# # Figure components: p-value side track
# # -----------------------------
# p_track_plot <- function(stats_plot) {
#   dfp <- stats_plot %>%
#     mutate(
#       neglogp = -log10(p_value),
#       p_lab = ifelse(is.na(p_value), "NA", formatC(p_value, format = "g", digits = 2))
#     )
#   
#   ggplot(dfp, aes(y = antigen_f, x = neglogp)) +
#     geom_vline(xintercept = -log10(p_cutoff), linewidth = 0.4) +
#     geom_point(size = 2) +
#     geom_text(aes(label = p_lab), hjust = -0.1, size = 3) +
#     scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
#     labs(x = expression(-log[10](p)), y = NULL) +
#     theme_bw(base_size = 10) +
#     theme(
#       axis.text.y = element_blank(),
#       axis.ticks.y = element_blank(),
#       panel.grid.major.y = element_blank(),
#       plot.margin = margin(5, 10, 5, 5)
#     )
# }
# 
# # -----------------------------
# # OPTION 1: Two-column median heatmap + p track (patchwork)
# # -----------------------------
# make_heatmap_plus_ptrack <- function(sum_plot, stats_plot, v1, v2, title_stub) {
#   
#   p_heat <- ggplot(sum_plot, aes(x = heavy_V_gene, y = antigen_f, fill = median_nsi)) +
#     geom_tile(color = "white", linewidth = 0.4) +
#     geom_text(aes(label = round(median_nsi, 0)), size = 3) +
#     labs(
#       title = title_stub,
#       subtitle = paste0("Tiles = median(NSI-nor); rows shown: MW p < ", p_cutoff,
#                         " AND either-group median(NSI-nor) > ", median_cutoff),
#       x = "Heavy-chain V gene",
#       y = "Autoantigen",
#       fill = "Median\nNSI-nor"
#     ) +
#     theme_bw(base_size = 10) +
#     theme(
#       plot.margin = margin(5, 5, 5, 5),
#       axis.text.y = element_text(size = 9)
#     )
#   
#   p_p <- p_track_plot(stats_plot)
#   
#   p_heat + p_p + plot_layout(widths = c(4.2, 1.2))
# }
# 
# # -----------------------------
# # OPTION 2: Dot-heatmap (size=frac_hit_qz, color=median) + p track
# # -----------------------------
# make_dotheat_plus_ptrack <- function(sum_plot, stats_plot, title_stub) {
#   
#   p_dot <- ggplot(sum_plot, aes(x = heavy_V_gene, y = antigen_f)) +
#     geom_point(aes(size = frac_hit_qz, color = median_nsi), alpha = 0.95) +
#     scale_size_continuous(range = c(2, 9), limits = c(0, 1)) +
#     labs(
#       title = title_stub,
#       subtitle = paste0("Dot color = median(NSI-nor); dot size = fraction passing hit_qz; ",
#                         "rows shown: MW p < ", p_cutoff, " AND either-group median(NSI-nor) > ", median_cutoff),
#       x = "Heavy-chain V gene",
#       y = "Autoantigen",
#       size = "Frac hit_qz",
#       color = "Median NSI-nor"
#     ) +
#     theme_bw(base_size = 10) +
#     theme(
#       plot.margin = margin(5, 5, 5, 5),
#       axis.text.y = element_text(size = 9)
#     )
#   
#   p_p <- p_track_plot(stats_plot)
#   
#   p_dot + p_p + plot_layout(widths = c(4.2, 1.2))
# }
# 
# # -----------------------------
# # OPTION 3: Dumbbell (medians) + IQR segments
# # -----------------------------
# make_dumbbell <- function(stats_plot, v1, v2, title_stub) {
#   
#   # Long format for per-group medians + IQR, per antigen
#   df_long <- stats_plot %>%
#     select(antigen, antigen_f, p_value,
#            median_v1, median_v2, q25_v1, q75_v1, q25_v2, q75_v2) %>%
#     mutate() %>%
#     pivot_longer(
#       cols = c(median_v1, median_v2, q25_v1, q75_v1, q25_v2, q75_v2),
#       names_to = "metric",
#       values_to = "value"
#     )
#   
#   df_meds <- stats_plot %>%
#     select(antigen, antigen_f, p_value, median_v1, median_v2) %>%
#     pivot_longer(cols = c(median_v1, median_v2), names_to = "grp", values_to = "median") %>%
#     mutate(
#       heavy_V_gene = ifelse(grp == "median_v1", v1, v2),
#       heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))
#     )
#   
#   df_iqr <- stats_plot %>%
#     select(antigen, antigen_f, q25_v1, q75_v1, q25_v2, q75_v2) %>%
#     pivot_longer(cols = c(q25_v1, q75_v1, q25_v2, q75_v2), names_to = "metric", values_to = "val") %>%
#     mutate(
#       heavy_V_gene = case_when(
#         metric %in% c("q25_v1", "q75_v1") ~ v1,
#         TRUE ~ v2
#       ),
#       which = case_when(
#         grepl("^q25", metric) ~ "q25",
#         TRUE ~ "q75"
#       )
#     ) %>%
#     select(antigen, antigen_f, heavy_V_gene, which, val) %>%
#     pivot_wider(names_from = which, values_from = val) %>%
#     mutate(heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2)))
#   
#   # segments connecting medians
#   df_seg <- stats_plot %>%
#     mutate(x1 = median_v1, x2 = median_v2) %>%
#     select(antigen_f, x1, x2)
#   
#   ggplot() +
#     geom_segment(data = df_seg, aes(y = antigen_f, yend = antigen_f, x = x1, xend = x2),
#                  linewidth = 0.7, alpha = 0.6) +
#     geom_segment(data = df_iqr, aes(y = antigen_f, yend = antigen_f, x = q25, xend = q75, color = heavy_V_gene),
#                  linewidth = 3, alpha = 0.35) +
#     geom_point(data = df_meds, aes(y = antigen_f, x = median, color = heavy_V_gene),
#                size = 2.5) +
#     labs(
#       title = title_stub,
#       subtitle = paste0("Dots = medians; thick faint bars = IQR; rows shown: MW p < ", p_cutoff,
#                         " AND either-group median(NSI-nor) > ", median_cutoff),
#       x = "NSI-nor",
#       y = "Autoantigen",
#       color = "Heavy-chain V gene"
#     ) +
#     theme_bw(base_size = 10) +
#     theme(legend.position = "top")
# }
# 
# # -----------------------------
# # OPTION 4: Barcode-style raw ticks + medians
# # -----------------------------
# make_barcode <- function(df_plot_raw, stats_plot, v1, v2, title_stub) {
#   
#   # Add a small y-offset by group so both groups are readable per antigen row
#   df_plot_raw <- df_plot_raw %>%
#     mutate(
#       heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2)),
#       y_group = as.numeric(heavy_V_gene),
#       y_off = ifelse(y_group == 1, -0.18, 0.18),
#       antigen_y = as.numeric(antigen_f) + y_off
#     )
#   
#   df_meds <- stats_plot %>%
#     select(antigen_f, median_v1, median_v2) %>%
#     pivot_longer(cols = c(median_v1, median_v2), names_to = "grp", values_to = "median") %>%
#     mutate(
#       heavy_V_gene = ifelse(grp == "median_v1", v1, v2),
#       heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2)),
#       y_group = as.numeric(heavy_V_gene),
#       y_off = ifelse(y_group == 1, -0.18, 0.18),
#       antigen_y = as.numeric(antigen_f) + y_off
#     )
#   
#   ggplot() +
#     # raw ticks
#     geom_point(
#       data = df_plot_raw,
#       aes(x = NSI_nor, y = antigen_y, color = heavy_V_gene),
#       shape = 124, size = 4, alpha = 0.7
#     ) +
#     # median markers
#     geom_point(
#       data = df_meds,
#       aes(x = median, y = antigen_y, color = heavy_V_gene),
#       size = 2.5
#     ) +
#     scale_y_continuous(
#       breaks = seq_along(levels(df_plot_raw$antigen_f)),
#       labels = levels(df_plot_raw$antigen_f)
#     ) +
#     labs(
#       title = title_stub,
#       subtitle = paste0("Ticks = individual Ab measurements; dots = medians; rows shown: MW p < ", p_cutoff,
#                         " AND either-group median(NSI-nor) > ", median_cutoff),
#       x = "NSI-nor",
#       y = "Autoantigen",
#       color = "Heavy-chain V gene"
#     ) +
#     theme_bw(base_size = 10) +
#     theme(
#       legend.position = "top",
#       panel.grid.major.y = element_blank()
#     )
# }
# 
# # -----------------------------
# # Runner: makes all 4 options for a pair and saves PNG+PDF
# # -----------------------------
# run_all_4 <- function(df, v1, v2, label_stub) {
#   
#   res <- summarise_pair(df, v1, v2)
#   df_sub   <- res$df_sub
#   stats_tbl <- res$stats_tbl
#   sum_tbl  <- res$sum_tbl
#   
#   # restrict to the same antigen set as your facet plots (plot_me)
#   stats_plot <- stats_tbl %>% filter(plot_me)
#   
#   # Write the stats used
#   write_csv(
#     stats_tbl,
#     file.path(out_dir, paste0(label_stub, "_stats_allAntigens_inPair.csv"))
#   )
#   write_csv(
#     stats_plot,
#     file.path(out_dir, paste0(label_stub, "_stats_PLOTTED_only.csv"))
#   )
#   
#   if (nrow(stats_plot) == 0) {
#     message("No antigens pass plotting filters for ", label_stub, " (stats CSVs still written).")
#     return(invisible(NULL))
#   }
#   
#   # order antigens: family grouping then effect size
#   ord <- order_antigens(stats_plot)
#   stats_plot <- stats_plot %>% mutate(antigen_f = factor(antigen, levels = ord))
#   
#   sum_plot <- sum_tbl %>%
#     semi_join(stats_plot %>% select(antigen), by = "antigen") %>%
#     mutate(
#       antigen_f = factor(antigen, levels = ord),
#       heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))
#     )
#   
#   df_plot_raw <- df_sub %>%
#     semi_join(stats_plot %>% select(antigen), by = "antigen") %>%
#     mutate(
#       antigen_f = factor(antigen, levels = ord),
#       heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))
#     )
#   
#   n_ant <- length(ord)
#   h_tall <- max(4.5, 0.35 * n_ant + 1.2)
#   
#   # OPTION 1
#   p1_title <- paste0("Option 1: Median heatmap + p track — ", v1, " vs ", v2)
#   p1 <- make_heatmap_plus_ptrack(sum_plot, stats_plot, v1, v2, p1_title)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT1_heatmap_ptrack.png")), p1, width = 11, height = h_tall, dpi = 300)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT1_heatmap_ptrack.pdf")), p1, width = 11, height = h_tall, device = "pdf")
#   
#   # OPTION 2
#   p2_title <- paste0("Option 2: Dot-heatmap (size=hit fraction) + p track — ", v1, " vs ", v2)
#   p2 <- make_dotheat_plus_ptrack(sum_plot, stats_plot, p2_title)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT2_dotheat_ptrack.png")), p2, width = 11, height = h_tall, dpi = 300)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT2_dotheat_ptrack.pdf")), p2, width = 11, height = h_tall, device = "pdf")
#   
#   # OPTION 3
#   p3_title <- paste0("Option 3: Dumbbell medians + IQR — ", v1, " vs ", v2)
#   p3 <- make_dumbbell(stats_plot, v1, v2, p3_title)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT3_dumbbell.png")), p3, width = 10, height = h_tall, dpi = 300)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT3_dumbbell.pdf")), p3, width = 10, height = h_tall, device = "pdf")
#   
#   # OPTION 4
#   p4_title <- paste0("Option 4: Barcode raw ticks + medians — ", v1, " vs ", v2)
#   p4 <- make_barcode(df_plot_raw, stats_plot, v1, v2, p4_title)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT4_barcode.png")), p4, width = 10, height = h_tall, dpi = 300)
#   ggsave(file.path(out_dir, paste0(label_stub, "_OPT4_barcode.pdf")), p4, width = 10, height = h_tall, device = "pdf")
#   
#   list(opt1 = p1, opt2 = p2, opt3 = p3, opt4 = p4)
# }
# 
# # -----------------------------
# # Run BOTH comparisons (as you requested)
# # -----------------------------
# plots_434_169 <- run_all_4(
#   df = dat_f,
#   v1 = "IGHV4-34",
#   v2 = "IGHV1-69",
#   label_stub = "PA001_V2_IGHV4-34_vs_IGHV1-69_singleFigOptions"
# )
# 
# plots_146_169 <- run_all_4(
#   df = dat_f,
#   v1 = "IGHV1-46",
#   v2 = "IGHV1-69",
#   label_stub = "PA001_V2_IGHV1-46_vs_IGHV1-69_singleFigOptions"
# )
# 
# # View in RStudio
# plots_434_169$opt1; plots_434_169$opt2; plots_434_169$opt3; plots_434_169$opt4
# plots_146_169$opt1; plots_146_169$opt2; plots_146_169$opt3; plots_146_169$opt4


# =========================================================================================
# 19 Dec 2025
# re-revised dot-heatmap with capped median NSI-nor with thresholded display: ≤500 shown as black;
# 500→1500 scales black→red (cap at 1500).black→red palette
#
# =========================================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

# ---- output dir ----
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- thresholds / rules (yours) ----
p_cutoff      <- 0.05
median_cutoff <- 500
min_n_per_grp <- 2
cap_nsi <- 1500 #Cap Median NSI-nor to make red pop on dot-heatmap

# ---- required cols ----
req_cols <- c("antigen", "heavy_V_gene", "NSI_nor", "hit_qz")
miss <- setdiff(req_cols, names(dat_f))
if (length(miss) > 0) stop("dat_f missing required columns: ", paste(miss, collapse = ", "))

# -----------------------------
# Summarise a V-gene pair (same stats logic as before)
# -----------------------------
summarise_pair_for_dotheat <- function(df, v1, v2) {
  
  df_sub <- df %>%
    filter(heavy_V_gene %in% c(v1, v2)) %>%
    mutate(heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))) %>%
    filter(is.finite(NSI_nor)) %>%
    mutate(NSI_qz = if_else(hit_qz %in% TRUE, NSI_nor, 0))
  
  
  # per-antigen MW p-values (ALL rows in pair; n>=2 per group)
  stats_tbl <- df_sub %>%
    group_by(antigen) %>%
    group_modify(~{
      n1 <- sum(.x$heavy_V_gene == v1)
      n2 <- sum(.x$heavy_V_gene == v2)
      
      x1 <- .x$NSI_qz[.x$heavy_V_gene == v1]
      x2 <- .x$NSI_qz[.x$heavy_V_gene == v2]
      med1 <- median(x1, na.rm = TRUE)
      med2 <- median(x2, na.rm = TRUE)
      
      
      pass_n <- (n1 >= min_n_per_grp) & (n2 >= min_n_per_grp)
      pass_median_gate <- is.finite(med1) && is.finite(med2) && (max(med1, med2) > median_cutoff)
      
      if (pass_n) {
        wt <- wilcox.test(NSI_nor ~ heavy_V_gene, data = .x, exact = FALSE)
        tibble(
          n_v1 = n1, n_v2 = n2,
          median_v1 = med1, median_v2 = med2,
          p_value = wt$p.value,
          pass_median_gate = pass_median_gate
        )
      } else {
        tibble(
          n_v1 = n1, n_v2 = n2,
          median_v1 = med1, median_v2 = med2,
          p_value = NA_real_,
          pass_median_gate = pass_median_gate
        )
      }
    }) %>%
    ungroup() %>%
    mutate(
      sig = !is.na(p_value) & (p_value < p_cutoff),
      plot_me = sig & pass_median_gate
    )
  
  # Per antigen × V gene summaries for dot-heatmap
  # IMPORTANT: color variable uses NSI_qz = NSI_nor if hit_qz else 0
  # sum_tbl <- df_sub %>%
  #   mutate(NSI_qz = if_else(hit_qz %in% TRUE, NSI_nor, 0)) %>%
  #   group_by(antigen, heavy_V_gene) %>%
  #   summarise(
  #     median_NSI_qz = median(NSI_qz, na.rm = TRUE),
  #     frac_hit_qz   = mean(hit_qz %in% TRUE, na.rm = TRUE),
  #     n             = dplyr::n(),
  #     .groups = "drop"
  #   )
  
  # ---- DEBUG: inspect specific antigens (raw medians used for plot_me gate)
  dbg_antigens <- c("KU (P70/P80)", "Collagen III", "Collagen I", "BPI", "AQP4")
  
  message("\n==== DEBUG: raw NSI_nor medians + n (used for pass_median_gate) ====")
  
  stats_tbl %>%
    filter(antigen %in% dbg_antigens) %>%
    arrange(antigen) %>%
    mutate(
      med_max = pmax(median_v1, median_v2),
      pass_gate_expected = is.finite(med_max) & (med_max > median_cutoff)
    ) %>%
    select(antigen, n_v1, n_v2, median_v1, median_v2, med_max, pass_median_gate, pass_gate_expected, p_value) %>%
    print(n = Inf)
  
  sum_tbl <- df_sub %>%
    mutate(NSI_qz = if_else(hit_qz %in% TRUE, NSI_nor, 0)) %>%
    group_by(antigen, heavy_V_gene) %>%
    summarise(
      median_NSI_qz = median(NSI_qz, na.rm = TRUE),
      frac_hit_qz   = mean(hit_qz %in% TRUE, na.rm = TRUE),
      n             = dplyr::n(),
      .groups = "drop"
    ) %>%
    mutate(
      # cap for consistent scaling across plots (raw units)
      median_NSI_qz_cap = pmin(median_NSI_qz, cap_nsi)
    )
    # mutate(
    #   # cap for consistent scaling across plots
    #   median_NSI_qz_cap = pmin(median_NSI_qz, cap_nsi),
    #   # map <=500 to 0 (black); 500->1500 becomes 0->1000 for black->red gradient
    #   median_NSI_color  = pmax(0, median_NSI_qz_cap - median_cutoff)
    # )
    # 
  message("\n==== DEBUG: hit-thresholded medians used for dot color (median_NSI_qz) ====")
  
  sum_tbl %>%
    filter(antigen %in% dbg_antigens) %>%
    arrange(antigen, heavy_V_gene) %>%
    select(antigen, heavy_V_gene, median_NSI_qz, median_NSI_qz_cap, frac_hit_qz, n) %>%
    print(n = Inf)
  
  list(df_sub = df_sub, stats_tbl = stats_tbl, sum_tbl = sum_tbl)
}

# -----------------------------
# Make dot-heatmap with stars (no p-track)
# -----------------------------
# make_dotheat_with_stars <- function(sum_plot, stats_plot, v1, v2, title_stub) {
#   
#   # black->red palette (same scheme as your other heatmap)
#   col_fun <- colorRampPalette(c("black", "red"))
#   colors  <- col_fun(100)
#   
#   # # significance stars from MW p-values
#   # stars_df <- stats_plot %>%
#   #   mutate(
#   #     star = dplyr::case_when(
#   #       p_value < 0.01 ~ "**",
#   #       p_value < 0.05 ~ "*",
#   #       TRUE ~ ""
#   #     ),
#   #     # put between the two discrete x positions (1 and 2)
#   #     x_star = 1.5
#   #   )
#   
#   # color scale limits based on what will be plotted
#   #no longer using max_col at all, because the color scale is fixed to limits = c(0, cap_nsi) (0–1500) 
#   #with a pinned black segment up to 500.
#   # max_col <- max(sum_plot$median_NSI_color, na.rm = TRUE)
#   # if (!is.finite(max_col)) max_col <- 1
#   
#   ggplot(sum_plot, aes(x = heavy_V_gene, y = antigen_f)) +
#     #geom_point(aes(size = frac_hit_qz, color = median_NSI_color), alpha = 0.95) +
#     geom_point(aes(size = frac_hit_qz, color = median_NSI_qz_cap), alpha = 0.95) +
#     
#     # stars between dots
#     # geom_text(
#     #   data = stars_df,
#     #   aes(x = x_star, y = antigen_f, label = star),
#     #   inherit.aes = FALSE,
#     #   size = 6
#     # ) +
#     scale_size_continuous(range = c(2, 10), limits = c(0, 1)) +
#     scale_color_gradientn(
#       colors = colors,
#       limits = c(0, max_col)
#     ) +
#     labs(
#       title = title_stub,
#       subtitle = "Color: median NSI-nor (≤500 black; cap 1500). Size: fraction meeting hit threshold.",
#       x = "Heavy-chain V gene",
#       y = "Autoantigen",
#       size  = "Fraction of measurements\nmeeting hit threshold",
#       color = "Median NSI-nor\n(≤500 black;\ncap 1500)"
#     ) +
#     theme_bw(base_size = 10) +
#     theme(
#       legend.position = "right",
#       axis.text.y = element_text(size = 9),
#       plot.title = element_text(hjust = 0.5),
#       plot.subtitle = element_text(hjust = 0.5)
#     )
# }


make_dotheat_with_stars <- function(sum_plot, stats_plot, v1, v2, title_stub) {
  
  col_fun <- colorRampPalette(c("black", "red"))
  colors  <- col_fun(100)
  
  ggplot(sum_plot, aes(x = heavy_V_gene, y = antigen_f)) +
    geom_point(aes(size = frac_hit_qz, color = median_NSI_qz_cap), alpha = 0.95) +
    scale_size_continuous(range = c(2, 10), limits = c(0, 1)) +
    scale_color_gradientn(
      colors = c("black", "black", "red"),
      values = scales::rescale(c(0, median_cutoff, cap_nsi)),
      limits = c(0, cap_nsi),
      oob    = scales::squish,
      breaks = c(0, 500, 1000, 1500)
    ) +
    labs(
      title = title_stub,
      subtitle = "Color: median NSI-nor (≤500 black; cap 1500). Size: fraction meeting hit threshold.",
      x = "Heavy-chain V gene",
      y = "Autoantigen",
      size  = "Fraction of measurements\nmeeting hit threshold",
      color = "Median NSI-nor\n(≤500 black;\ncap 1500)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "right",
      axis.text.y = element_text(size = 9),
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5)
    )
}

# -----------------------------
# Runner for one comparison
# -----------------------------
run_dotheat_star_fig <- function(df, v1, v2, out_stub) {
  
  res <- summarise_pair_for_dotheat(df, v1, v2)
  
  # keep only the exact antigen set you were plotting before
  stats_plot <- res$stats_tbl %>% filter(plot_me)
  
  message("\n==== DEBUG: stats_plot (PLOTTED antigen set) ====")
  message("nrow(stats_plot) = ", nrow(stats_plot))
  print(
    stats_plot %>%
      select(antigen, n_v1, n_v2, median_v1, median_v2, p_value, pass_median_gate, plot_me) %>%
      arrange(antigen),
    n = Inf
  )
  
  if (nrow(stats_plot) == 0) {
    message("No antigens pass plotting filters for ", out_stub, " (stats CSV written).")
    write_csv(res$stats_tbl, file.path(out_dir, paste0(out_stub, "_stats_allAntigens_inPair.csv")))
    return(invisible(NULL))
  }
  
  # order = existing order in your figure (uses whatever factor order you want);
  # Here: keep the antigen ordering as it appears in stats_plot after sorting by antigen name.
  # If you want your earlier “family grouping + effect size” order, tell me and I’ll slot it back in.
  ord <- stats_plot %>% arrange(antigen) %>% pull(antigen) %>% unique()
  
  stats_plot <- stats_plot %>% mutate(antigen_f = factor(antigen, levels = ord))
  sum_plot <- res$sum_tbl %>%
    semi_join(stats_plot %>% select(antigen), by = "antigen") %>%
    mutate(
      antigen_f = factor(antigen, levels = ord),
      heavy_V_gene = factor(heavy_V_gene, levels = c(v1, v2))
    )
  
  message("\n==== DEBUG: sum_plot (what ggplot receives) ====")
  message("nrow(sum_plot) = ", nrow(sum_plot))
  print(sum_plot %>% select(antigen, heavy_V_gene, median_NSI_qz, median_NSI_qz_cap, frac_hit_qz) %>% arrange(antigen, heavy_V_gene),
        n = Inf)
  # write tables for provenance
  write_csv(res$stats_tbl, file.path(out_dir, paste0(out_stub, "_stats_allAntigens_inPair.csv")))
  write_csv(stats_plot,    file.path(out_dir, paste0(out_stub, "_stats_PLOTTED_only.csv")))
  write_csv(sum_plot,      file.path(out_dir, paste0(out_stub, "_cellSummary_forDotHeat.csv")))
  
  p <- make_dotheat_with_stars(
    sum_plot = sum_plot,
    stats_plot = stats_plot,
    v1 = v1, v2 = v2,
    title_stub = paste0("Dot-heatmap (hit fraction) — ", v1, " vs ", v2)
  )
  
  ggsave(file.path(out_dir, paste0(out_stub, "_dotHeat_stars_blackRed.png")),
         p, width = 10, height = max(4.8, 0.35 * length(ord) + 1.2), dpi = 300)
  ggsave(file.path(out_dir, paste0(out_stub, "_dotHeat_stars_blackRed.pdf")),
         p, width = 10, height = max(4.8, 0.35 * length(ord) + 1.2), device = "pdf")
  
  p
}

# -----------------------------
# Run BOTH comparisons
# -----------------------------
p_146_169 <- run_dotheat_star_fig(
  df = dat_f,
  v1 = "IGHV1-46",
  v2 = "IGHV1-69",
  out_stub = "PA001_V2_IGHV1-46_vs_IGHV1-69"
)

p_434_169 <- run_dotheat_star_fig(
  df = dat_f,
  v1 = "IGHV4-34",
  v2 = "IGHV1-69",
  out_stub = "PA001_V2_IGHV4-34_vs_IGHV1-69"
)

p_146_169
p_434_169

