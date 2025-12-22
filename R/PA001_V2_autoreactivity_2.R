# ================================================================================
# 2025 Dec 11
# Drop autoantigens that never hit (no SNR ≥ 3 for any Ab).
# For each remaining autoantigen, compare NSI-nor between:
# IGHV4-34 (autoimmune_V) vs IGHV1-69 (non_autoimmune)
# IGHV1-46 (autoimmune_V) vs IGHV1-69 (non_autoimmune)
# Make facet boxplots for each comparison (one panel per antigen), with 
# Mann–Whitney p-values in the facet label, and export PNG + PDF + a stats table.
# ================================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(purrr)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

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
# dat <- dat |>
#   mutate(
#     hit = SNR >= 3
#   )

# -----------------------------
# 0. Keep only autoantigens with at least one SNR>=3 hit
# -----------------------------
antigens_keep <- dat %>%
  group_by(antigen) %>%
  summarise(any_hit = any(SNR >= 3, na.rm = TRUE), .groups = "drop") %>%
  filter(any_hit) %>%
  pull(antigen)

dat_f <- dat %>%
  filter(antigen %in% antigens_keep)

# -----------------------------
# Helper: make per-antigen boxplots + stats for a given V-gene pair
# -----------------------------
make_boxplots_for_pair <- function(df, v1, v2,
                                   label1, label2,
                                   out_stub,
                                   out_dir) {
  
  df_sub <- df %>%
    filter(heavy_V_gene %in% c(v1, v2)) %>%
    mutate(heavy_V_gene = droplevels(factor(heavy_V_gene,
                                            levels = c(v1, v2))))
  
  # Per-antigen Mann–Whitney stats
  stats_tbl <- df_sub %>%
    group_by(antigen) %>%
    group_modify(~ {
      n1 <- sum(.x$heavy_V_gene == v1)
      n2 <- sum(.x$heavy_V_gene == v2)
      
      if (n1 >= 2 && n2 >= 2) {
        wt <- wilcox.test(NSI_nor ~ heavy_V_gene, data = .x, exact = FALSE)
        tibble(
          n_v1    = n1,
          n_v2    = n2,
          p_value = wt$p.value
        )
      } else {
        tibble(
          n_v1    = n1,
          n_v2    = n2,
          p_value = NA_real_
        )
      }
    }) %>%
    ungroup() %>%
    mutate(
      antigen_label = ifelse(
        is.na(p_value),
        paste0(antigen, "\nMW p = NA"),
        paste0(antigen, "\nMW p = ", signif(p_value, 2))
      )
    )
  
  # Save stats table
  write_csv(
    stats_tbl,
    file.path(out_dir, paste0(out_stub, "_stats.csv"))
  )
  
  # Join labels back to data for plotting
  df_plot <- df_sub %>%
    left_join(stats_tbl %>% select(antigen, antigen_label),
              by = "antigen")
  
  # Boxplots faceted by antigen
  p <- ggplot(df_plot,
              aes(x = heavy_V_gene, y = NSI_nor, fill = heavy_V_gene)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
    facet_wrap(~ antigen_label, scales = "free_y") +
    labs(
      title    = paste0("Autoantigen NSI-nor: ", label1, " vs ", label2),
      subtitle = "Only autoantigens with at least one SNR ≥ 3 measurement included",
      x        = "Heavy-chain V gene",
      y        = "NSI-nor",
      caption  = paste(
        "Each panel shows NSI-nor values for one autoantigen across antibodies using",
        label1, "and", label2, ".",
        "p-values are from two-sided Mann–Whitney (Wilcoxon rank-sum) tests",
        "comparing NSI-nor between the two V-gene groups for that antigen."
      )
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
    filename = file.path(out_dir, paste0(out_stub, ".png")),
    plot     = p,
    width    = 15,
    height   = 10,
    dpi      = 300
  )
  
  ggsave(
    filename = file.path(out_dir, paste0(out_stub, ".pdf")),
    plot     = p,
    width    = 15,
    height   = 10,
    device   = cairo_pdf
  )
  
  p
}

# -----------------------------
# 1) IGHV4-34 (autoimmune_V) vs IGHV1-69 (non_autoimmune)
# -----------------------------
p_434_169_boxes <- make_boxplots_for_pair(
  df       = dat_f,
  v1       = "IGHV4-34",
  v2       = "IGHV1-69",
  label1   = "IGHV4-34 (autoimmune_V)",
  label2   = "IGHV1-69 (non_autoimmune)",
  out_stub = "PA001_V2_boxplots_IGHV4-34_vs_IGHV1-69_NSI",
  out_dir  = out_dir
)

# -----------------------------
# 2) IGHV1-46 (autoimmune_V) vs IGHV1-69 (non_autoimmune)
# -----------------------------
p_146_169_boxes <- make_boxplots_for_pair(
  df       = dat_f,
  v1       = "IGHV1-46",
  v2       = "IGHV1-69",
  label1   = "IGHV1-46 (autoimmune_V)",
  label2   = "IGHV1-69 (non_autoimmune)",
  out_stub = "PA001_V2_boxplots_IGHV1-46_vs_IGHV1-69_NSI",
  out_dir  = out_dir
)

# To view in RStudio:
p_434_169_boxes
p_146_169_boxes


# -----------------------------
# only mann whitney p<0.05 plotted
# -----------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(purrr)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 0. Keep only autoantigens with at least one SNR>=3 hit
# -----------------------------
antigens_keep <- dat %>%
  group_by(antigen) %>%
  summarise(any_hit = any(SNR >= 3, na.rm = TRUE), .groups = "drop") %>%
  filter(any_hit) %>%
  pull(antigen)

dat_f <- dat %>%
  filter(antigen %in% antigens_keep)

# -----------------------------
# Helper: per-antigen MW + boxplots for p < 0.05 only
# -----------------------------
make_boxplots_for_pair_sigOnly <- function(df, v1, v2,
                                           label1, label2,
                                           out_stub,
                                           out_dir,
                                           p_cutoff = 0.05) {
  
  df_sub <- df %>%
    filter(heavy_V_gene %in% c(v1, v2)) %>%
    mutate(
      heavy_V_gene = droplevels(factor(heavy_V_gene,
                                       levels = c(v1, v2)))
    )
  
  # Per-antigen Mann–Whitney stats
  stats_tbl <- df_sub %>%
    group_by(antigen) %>%
    group_modify(~ {
      n1 <- sum(.x$heavy_V_gene == v1)
      n2 <- sum(.x$heavy_V_gene == v2)
      
      if (n1 >= 2 && n2 >= 2) {
        wt <- wilcox.test(NSI_nor ~ heavy_V_gene, data = .x, exact = FALSE)
        tibble(
          n_v1    = n1,
          n_v2    = n2,
          p_value = wt$p.value
        )
      } else {
        tibble(
          n_v1    = n1,
          n_v2    = n2,
          p_value = NA_real_
        )
      }
    }) %>%
    ungroup() %>%
    mutate(
      antigen_label_all = ifelse(
        is.na(p_value),
        paste0(antigen, "\nMW p = NA"),
        paste0(antigen, "\nMW p = ", signif(p_value, 2))
      )
    )
  
  # Save full stats table (all antigens)
  write_csv(
    stats_tbl,
    file.path(out_dir, paste0(out_stub, "_stats.csv"))
  )
  
  # Restrict to significant antigens for plotting
  sig_tbl <- stats_tbl %>%
    filter(!is.na(p_value) & p_value < p_cutoff) %>%
    mutate(
      antigen_label = paste0(antigen, "\nMW p = ", signif(p_value, 2))
    )
  
  if (nrow(sig_tbl) == 0) {
    message("No antigens with p < ", p_cutoff, " for ", out_stub,
            " — no boxplot figure created.")
    return(NULL)
  }
  
  df_plot <- df_sub %>%
    inner_join(sig_tbl %>% select(antigen, antigen_label),
               by = "antigen")
  
  p <- ggplot(df_plot,
              aes(x = heavy_V_gene, y = NSI_nor, fill = heavy_V_gene)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
    facet_wrap(~ antigen_label, scales = "free_y") +
    labs(
      title    = paste0("Autoantigen NSI-nor: ", label1, " vs ", label2),
      subtitle = paste0(
        "Only autoAgs with Mann–Whitney p < ",
        p_cutoff, " (and at least one SNR ≥ 3 hit) are shown"
      ),
      x        = "Heavy-chain V gene",
      y        = "NSI-nor",
      caption  = paste(
        "Each panel shows NSI-nor values for one autoAg across Abs using",
        label1, "and", label2, "."
      )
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
    filename = file.path(out_dir, paste0(out_stub, "_pLT", p_cutoff, ".png")),
    plot     = p,
    width    = 8,
    height   = 6,
    dpi      = 300
  )
  
  ggsave(
    filename = file.path(out_dir, paste0(out_stub, "_pLT", p_cutoff, ".pdf")),
    plot     = p,
    width    = 8,
    height   = 6,
    device   = cairo_pdf
  )
  
  p
}

# -----------------------------
# 1) IGHV4-34 (autoimmune_V) vs IGHV1-69 (non_autoimmune)
# -----------------------------
p_434_169_sig <- make_boxplots_for_pair_sigOnly(
  df       = dat_f,
  v1       = "IGHV4-34",
  v2       = "IGHV1-69",
  label1   = "IGHV4-34 (autoimmune_V)",
  label2   = "IGHV1-69 (non_autoimmune)",
  out_stub = "PA001_V2_boxplots_IGHV4-34_vs_IGHV1-69_NSI",
  out_dir  = out_dir,
  p_cutoff = 0.05
)

# -----------------------------
# 2) IGHV1-46 (autoimmune_V) vs IGHV1-69 (non_autoimmune)
# -----------------------------
p_146_169_sig <- make_boxplots_for_pair_sigOnly(
  df       = dat_f,
  v1       = "IGHV1-46",
  v2       = "IGHV1-69",
  label1   = "IGHV1-46 (autoimmune_V)",
  label2   = "IGHV1-69 (non_autoimmune)",
  out_stub = "PA001_V2_boxplots_IGHV1-46_vs_IGHV1-69_NSI",
  out_dir  = out_dir,
  p_cutoff = 0.05
)

# View in RStudio (if any sig antigens exist)
p_434_169_sig
p_146_169_sig

# -----------------------------
# all autoAgs combined and plotted
# -----------------------------

library(dplyr)
library(ggplot2)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Keep only autoantigens with at least one SNR>=3 hit
antigens_keep <- dat %>%
  group_by(antigen) %>%
  summarise(any_hit = any(SNR >= 3, na.rm = TRUE), .groups = "drop") %>%
  filter(any_hit) %>%
  pull(antigen)

# 2. Restrict to hits and the three V genes of interest
dat_pool <- dat %>%
  filter(
    antigen %in% antigens_keep,
    SNR >= 3,
    heavy_V_gene %in% c("IGHV4-34", "IGHV1-46", "IGHV1-69")
  ) %>%
  mutate(heavy_V_gene = factor(heavy_V_gene,
                               levels = c("IGHV4-34", "IGHV1-46", "IGHV1-69")))

# 3. Pairwise Mann–Whitney tests on pooled NSI-nor
mw_434_169 <- wilcox.test(
  NSI_nor ~ heavy_V_gene,
  data = filter(dat_pool, heavy_V_gene %in% c("IGHV4-34", "IGHV1-69")),
  exact = FALSE
)

mw_146_169 <- wilcox.test(
  NSI_nor ~ heavy_V_gene,
  data = filter(dat_pool, heavy_V_gene %in% c("IGHV1-46", "IGHV1-69")),
  exact = FALSE
)

mw_434_169
mw_146_169

# 4. Single pooled boxplot
p_pooled <- ggplot(dat_pool,
                   aes(x = heavy_V_gene, y = NSI_nor, fill = heavy_V_gene)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.4) +
  labs(
    title    = "Pooled autoAg NSI-nor by V gene",
    subtitle = "All autoAgs with ≥1 SNR≥3 hit; only hit measurements shown",
    x        = "Heavy-chain V gene",
    y        = "NSI-nor",
    caption  = paste(
      "Pooled NSI-nor across all retained autoAgs.",
      "Pairwise Mann–Whitney tests:",
      "IGHV4-34 vs IGHV1-69 p =", signif(mw_434_169$p.value, 3), ";",
      "IGHV1-46 vs IGHV1-69 p =", signif(mw_146_169$p.value, 3), "."
    )
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5)
  )

p_pooled  # view in RStudio

# 5. Export PNG + PDF
ggsave(
  filename = file.path(out_dir, "PA001_V2_pooled_NSI_by_Vgene.png"),
  plot     = p_pooled,
  width    = 5,
  height   = 4,
  dpi      = 300
)

ggsave(
  filename = file.path(out_dir, "PA001_V2_pooled_NSI_by_Vgene.pdf"),
  plot     = p_pooled,
  width    = 5,
  height   = 4,
  device   = cairo_pdf
)

library(dplyr)
library(ggplot2)
library(ggpubr)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Keep autoantigens with at least one SNR>=3 hit
antigens_keep <- dat %>%
  group_by(antigen) %>%
  summarise(any_hit = any(SNR >= 3, na.rm = TRUE), .groups = "drop") %>%
  filter(any_hit) %>%
  pull(antigen)

# 2. Pooled data: only hits, only three V genes
dat_pool <- dat %>%
  filter(
    antigen %in% antigens_keep,
    SNR >= 3,
    heavy_V_gene %in% c("IGHV4-34", "IGHV1-46", "IGHV1-69")
  ) %>%
  mutate(
    heavy_V_gene = factor(
      heavy_V_gene,
      levels = c("IGHV4-34", "IGHV1-46", "IGHV1-69")
    )
  )

# 3. Define the pairwise comparisons we care about
my_comparisons <- list(
  c("IGHV4-34", "IGHV1-69"),  # autoimmune vs non
  c("IGHV1-46", "IGHV1-69")   # autoimmune vs non
)

# (Optional) exact p-values in console
mw_434_169 <- wilcox.test(
  NSI_nor ~ heavy_V_gene,
  data = filter(dat_pool, heavy_V_gene %in% c("IGHV4-34", "IGHV1-69")),
  exact = FALSE
)
mw_146_169 <- wilcox.test(
  NSI_nor ~ heavy_V_gene,
  data = filter(dat_pool, heavy_V_gene %in% c("IGHV1-46", "IGHV1-69")),
  exact = FALSE
)
mw_434_169
mw_146_169

# 4. Pooled boxplot with significance bars + nicely formatted p labels
p_pooled <- ggplot(dat_pool,
                   aes(x = heavy_V_gene, y = NSI_nor, fill = heavy_V_gene)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.4) +
  stat_compare_means(
    comparisons   = my_comparisons,
    method        = "wilcox.test",
    label         = "p = ..p.format..",  # show "p = 0.14" etc.
    tip.length    = 0.01,
    step.increase = 0.1
  ) +
  # add vertical padding so stats don't hit the frame
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  labs(
    title    = "Pooled autoantigen NSI-nor by V gene",
    subtitle = "All autoantigens with ≥1 SNR≥3 hit; only hit measurements shown",
    x        = "Heavy-chain V gene",
    y        = "NSI-nor",
    caption  = paste(
      "Pooled NSI-nor across all retained autoantigens.",
      "Horizontal brackets show two-sided Mann–Whitney (Wilcoxon rank-sum) tests for",
      "IGHV4-34 vs IGHV1-69 and IGHV1-46 vs IGHV1-69."
    )
  ) +
  theme_bw(base_size = 9) +
  theme(
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5)
  )

p_pooled  # view in RStudio

# 5. Export PNG + PDF
ggsave(
  filename = file.path(out_dir, "PA001_V2_pooled_NSI_by_Vgene_withStats.png"),
  plot     = p_pooled,
  width    = 5,
  height   = 4,
  dpi      = 300
)

ggsave(
  filename = file.path(out_dir, "PA001_V2_pooled_NSI_by_Vgene_withStats.pdf"),
  plot     = p_pooled,
  width    = 5,
  height   = 4,
  device   = cairo_pdf
)


#==============================================================================
# 2025 Dec 11
# wo “thresholded” versions of the full autoAg heatmap:
# NSI-nor ≥ 500 → red, <500 → black (ignoring SNR).
# Same, but only if SNR ≥ 3; otherwise drop to black.
# Columns should be ordered by V gene (4-34, 1-46, 1-69) and then clone name.
#==============================================================================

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

library(dplyr)
library(tidyr)
library(pheatmap)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#-------------------------------
# 0. Column order and annotation
#-------------------------------
# Order columns by heavy_V_gene, then Ab_ID
# col_info <- dat %>%
#   select(Ab_ID, heavy_V_gene, v_region_type) %>%
#   distinct() %>%
#   mutate(
#     heavy_V_gene = factor(heavy_V_gene,
#                           levels = c("IGHV4-34", "IGHV1-46", "IGHV1-69"))
#   ) %>%
#   arrange(heavy_V_gene, Ab_ID)
# 
# col_order <- col_info$Ab_ID
# 
# annot_col <- col_info %>%
#   as.data.frame()
# rownames(annot_col) <- annot_col$Ab_ID
# annot_col$Ab_ID <- NULL
# 
# #-------------------------------
# # 1. Base NSI matrix (all Abs × all autoAgs)
# #-------------------------------
# base_mat <- dat %>%
#   select(antigen, Ab_ID, NSI_nor) %>%
#   distinct() %>%
#   tidyr::pivot_wider(names_from = Ab_ID, values_from = NSI_nor)
# 
# # antigen -> rownames, everything else numeric
# rownames(base_mat) <- base_mat$antigen
# base_mat$antigen   <- NULL
# 
# # force to numeric matrix (this kills any list/factor nonsense)
# base_mat <- base_mat %>%
#   mutate(across(everything(), as.numeric)) %>%
#   as.matrix()
# 
# # reorder columns by V gene / clone
# base_mat <- base_mat[, col_order, drop = FALSE]
# 
# # replace NAs with 0
# base_mat[is.na(base_mat)] <- 0
# 
# #-------------------------------
# # 2. Thresholding + capping
# #-------------------------------
# ns_thr  <- 500
# cap_val <- 5000
# 
# # Version 1: NSI_nor >= 500 -> red; <500 -> black (ignore SNR)
# mat_v1 <- ifelse(base_mat < ns_thr, 0, pmin(base_mat, cap_val))
# 
# # Version 2: NSI>=500 AND SNR>=3 -> value; else 0
# mat_v2_long <- dat %>%
#   mutate(
#     val = dplyr::if_else(SNR >= 3 & NSI_nor >= ns_thr,
#                          pmin(NSI_nor, cap_val),
#                          0)
#   ) %>%
#   select(antigen, Ab_ID, val) %>%
#   distinct() %>%
#   tidyr::pivot_wider(names_from = Ab_ID, values_from = val)
# 
# rownames(mat_v2_long) <- mat_v2_long$antigen
# mat_v2_long$antigen   <- NULL
# 
# mat_v2_long <- mat_v2_long %>%
#   mutate(across(everything(), as.numeric)) %>%
#   as.matrix()
# 
# # align to base_mat row/column order
# mat_v2 <- mat_v2_long[rownames(base_mat), col_order, drop = FALSE]
# mat_v2[is.na(mat_v2)] <- 0
# 
# #-------------------------------
# # 3. Color scale: black -> red, capped
# #-------------------------------
# col_fun  <- colorRampPalette(c("black", "red"))
# n_colors <- 100
# colors   <- col_fun(n_colors)
# breaks   <- seq(0, cap_val, length.out = n_colors + 1)
# 
# # #-------------------------------
# # # 4. Heatmap 1: NSI>=500 only (no SNR filter)
# # #-------------------------------
# # pheatmap(
# #   mat_v1,
# #   cluster_rows   = TRUE,
# #   cluster_cols   = FALSE,     # preserve V-gene / clone ordering
# #   color          = colors,
# #   breaks         = breaks,
# #   annotation_col = annot_col,
# #   show_rownames  = TRUE,
# #   show_colnames  = TRUE,
# #   fontsize_row   = 6,
# #   fontsize_col   = 8,
# #   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 \nno SNR filter, capped at 5000)"
# # )
# # 
# # png(file.path(out_dir, "PA001_V2_heatmap_NSInor500_all.png"),
# #     width = 2400, height = 3200, res = 300)
# # pheatmap(
# #   mat_v1,
# #   cluster_rows   = TRUE,
# #   cluster_cols   = FALSE,
# #   color          = colors,
# #   breaks         = breaks,
# #   annotation_col = annot_col,
# #   show_rownames  = TRUE,
# #   show_colnames  = TRUE,
# #   fontsize_row   = 6,
# #   fontsize_col   = 8,
# #   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 \nno SNR filter, capped at 5000)"
# # )
# # dev.off()
# # 
# # pdf(file.path(out_dir, "PA001_V2_heatmap_NSInor500_all.pdf"),
# #     width = 8, height = 11)
# # pheatmap(
# #   mat_v1,
# #   cluster_rows   = TRUE,
# #   cluster_cols   = FALSE,
# #   color          = colors,
# #   breaks         = breaks,
# #   annotation_col = annot_col,
# #   show_rownames  = TRUE,
# #   show_colnames  = TRUE,
# #   fontsize_row   = 6,
# #   fontsize_col   = 8,
# #   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 \nno SNR filter, capped at 5000)"
# # )
# # dev.off()
# # 
# # #-------------------------------
# # # 5. Heatmap 2: NSI>=500 AND SNR>=3
# # #-------------------------------
# # pheatmap(
# #   mat_v2,
# #   cluster_rows   = TRUE,
# #   cluster_cols   = FALSE,
# #   color          = colors,
# #   breaks         = breaks,
# #   annotation_col = annot_col,
# #   show_rownames  = TRUE,
# #   show_colnames  = TRUE,
# #   fontsize_row   = 6,
# #   fontsize_col   = 8,
# #   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 & SNR ≥ 3 \nvalues capped at 5000)"
# # )
# # 
# # png(file.path(out_dir, "PA001_V2_heatmap_NSInor500_SNR3.png"),
# #     width = 2400, height = 3200, res = 300)
# # pheatmap(
# #   mat_v2,
# #   cluster_rows   = TRUE,
# #   cluster_cols   = FALSE,
# #   color          = colors,
# #   breaks         = breaks,
# #   annotation_col = annot_col,
# #   show_rownames  = TRUE,
# #   show_colnames  = TRUE,
# #   fontsize_row   = 6,
# #   fontsize_col   = 8,
# #   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 & SNR ≥ 3 \nvalues capped at 5000)"
# # )
# # dev.off()
# # 
# # pdf(file.path(out_dir, "PA001_V2_heatmap_NSInor500_SNR3.pdf"),
# #     width = 8, height = 11)
# # pheatmap(
# #   mat_v2,
# #   cluster_rows   = TRUE,
# #   cluster_cols   = FALSE,
# #   color          = colors,
# #   breaks         = breaks,
# #   annotation_col = annot_col,
# #   show_rownames  = TRUE,
# #   show_colnames  = TRUE,
# #   fontsize_row   = 6,
# #   fontsize_col   = 8,
# #   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 & SNR ≥ 3 \nvalues capped at 5000)"
# # )
# # dev.off()
# 
# 
# # check dimensions
# n_row_v1 <- nrow(mat_v1)
# n_row_v2 <- nrow(mat_v2)
# 
# # ------------- Heatmap 1: NSI >= 500 (no SNR filter) -------------
# pheatmap(
#   mat_v1,
#   cluster_rows   = n_row_v1 > 1,   # only cluster if >=2 rows
#   cluster_cols   = FALSE,
#   color          = colors,
#   breaks         = breaks,
#   annotation_col = annot_col,
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   fontsize_row   = 6,
#   fontsize_col   = 8,
#   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 \nno SNR filter, capped at 5000)"
# )
# 
# png(file.path(out_dir, "PA001_V2_heatmap_NSInor500_all.png"),
#     width = 2400, height = 3200, res = 300)
# pheatmap(
#   mat_v1,
#   cluster_rows   = n_row_v1 > 1,
#   cluster_cols   = FALSE,
#   color          = colors,
#   breaks         = breaks,
#   annotation_col = annot_col,
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   fontsize_row   = 6,
#   fontsize_col   = 8,
#   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 \nno SNR filter, capped at 5000)"
# )
# dev.off()
# 
# # ------------- Heatmap 2: NSI >= 500 AND SNR >= 3 -------------
# pheatmap(
#   mat_v2,
#   cluster_rows   = n_row_v2 > 1,
#   cluster_cols   = FALSE,
#   color          = colors,
#   breaks         = breaks,
#   annotation_col = annot_col,
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   fontsize_row   = 6,
#   fontsize_col   = 8,
#   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 & SNR ≥ 3 \nvalues capped at 5000)"
# )
# 
# png(file.path(out_dir, "PA001_V2_heatmap_NSInor500_SNR3.png"),
#     width = 2400, height = 3200, res = 300)
# pheatmap(
#   mat_v2,
#   cluster_rows   = n_row_v2 > 1,
#   cluster_cols   = FALSE,
#   color          = colors,
#   breaks         = breaks,
#   annotation_col = annot_col,
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   fontsize_row   = 6,
#   fontsize_col   = 8,
#   main           = "All COVID Abs vs autoantigens (NSI_nor ≥ 500 & SNR ≥ 3 \nvalues capped at 5000)"
# )
# dev.off()


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(pheatmap)
})

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/PA679511_PA001_V2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------
# 0. Column order + annotations
# -------------------------------
col_info <- dat %>%
  select(Ab_ID, heavy_V_gene, v_region_type) %>%
  distinct() %>%
  mutate(
    heavy_V_gene = factor(
      heavy_V_gene,
      levels = c("IGHV4-34", "IGHV1-46", "IGHV1-69")
    )
  ) %>%
  arrange(heavy_V_gene, Ab_ID)

# Only keep columns that actually exist in the data
col_order <- intersect(col_info$Ab_ID, unique(dat$Ab_ID))

annot_col <- col_info %>%
  filter(Ab_ID %in% col_order) %>%
  as.data.frame()
rownames(annot_col) <- annot_col$Ab_ID
annot_col$Ab_ID <- NULL

# -------------------------------
# 1. Build NSI_nor and SNR matrices
# -------------------------------
# NSI_nor
nsi_df <- dat %>%
  select(antigen, Ab_ID, NSI_nor) %>%
  distinct() %>%
  pivot_wider(names_from = Ab_ID, values_from = NSI_nor)

rownames(nsi_df) <- nsi_df$antigen
nsi_df$antigen   <- NULL

nsi_df <- nsi_df %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

# subset / reorder columns
nsi_df <- nsi_df[, col_order, drop = FALSE]
nsi_df[is.na(nsi_df)] <- 0

# SNR
snr_df <- dat %>%
  select(antigen, Ab_ID, SNR) %>%
  distinct() %>%
  pivot_wider(names_from = Ab_ID, values_from = SNR)

rownames(snr_df) <- snr_df$antigen
snr_df$antigen   <- NULL

snr_df <- snr_df %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

snr_df <- snr_df[rownames(nsi_df), col_order, drop = FALSE]
snr_df[is.na(snr_df)] <- 0

# Quick sanity check (optional)
# dim(nsi_df); dim(snr_df)

# -------------------------------
# 2. Thresholding + capping
# -------------------------------
ns_thr  <- 500   # threshold for "reactive"
cap_val <- 5000  # cap so bright binders don't wash out others

# Version 1: NSI >= 500 -> keep (capped), else 0; ignore SNR
mat_v1 <- nsi_df
mat_v1[mat_v1 < ns_thr] <- 0
mat_v1[mat_v1 > cap_val] <- cap_val

# Version 2: same, but require SNR >= 3
mat_v2 <- nsi_df
mat_v2[snr_df < 3] <- 0           # drop low SNR to 0
mat_v2[mat_v2 < ns_thr] <- 0
mat_v2[mat_v2 > cap_val] <- cap_val

# Make sure matrices are numeric and non-empty
stopifnot(is.matrix(mat_v1), is.matrix(mat_v2))

# -------------------------------
# 3. Color scale (black -> red)
# -------------------------------
col_fun <- colorRampPalette(c("black", "red"))
colors  <- col_fun(100)

# To avoid clustering errors if only 1 row is left
cluster_rows_v1 <- nrow(mat_v1) > 1
cluster_rows_v2 <- nrow(mat_v2) > 1

library(dplyr)
library(tidyr)

# Rebuild a wide NSI table to recover antigen ordering
nsi_tmp <- dat %>%
  select(antigen, Ab_ID, NSI_nor) %>%
  distinct() %>%
  pivot_wider(names_from = Ab_ID, values_from = NSI_nor)

# antigen column is the row label we want
antigen_names <- nsi_tmp$antigen

# sanity: same number of rows?
stopifnot(nrow(mat_v1) == length(antigen_names),
          nrow(mat_v2) == length(antigen_names))

# assign rownames to both matrices
rownames(mat_v1) <- antigen_names
rownames(mat_v2) <- antigen_names

# -------------------------------
# 4. Heatmap 1: NSI >= 500 (no SNR filter)
# -------------------------------
pheatmap(
  mat_v1,
  cluster_rows   = cluster_rows_v1,
  cluster_cols   = FALSE,
  color          = colors,
  annotation_col = annot_col,
  show_rownames  = TRUE,
  show_colnames  = TRUE,
  fontsize_row   = 6,
  fontsize_col   = 8,
  border_color   = NA,   # <—— add this
  main           = "NSI_nor ≥ 500 (capped at 5000), no SNR filter"
)

png(file.path(out_dir, "PA001_V2_heatmap_NSInor500_all.png"),
    width = 2400, height = 3200, res = 300)
pheatmap(
  mat_v1,
  cluster_rows   = cluster_rows_v1,
  cluster_cols   = FALSE,
  color          = colors,
  annotation_col = annot_col,
  show_rownames  = TRUE,
  show_colnames  = TRUE,
  fontsize_row   = 6,
  fontsize_col   = 8,
  border_color   = NA,   # <—— add this
  main           = "NSI_nor ≥ 500 (capped at 5000), no SNR filter"
)
dev.off()

# -------------------------------
# 5. Heatmap 2: NSI >= 500 AND SNR >= 3
# -------------------------------
pheatmap(
  mat_v2,
  cluster_rows   = cluster_rows_v2,
  cluster_cols   = FALSE,
  color          = colors,
  annotation_col = annot_col,
  show_rownames  = TRUE,
  show_colnames  = TRUE,
  fontsize_row   = 6,
  fontsize_col   = 8,
  border_color   = NA,   # <—— add this
  main           = "NSI_nor ≥ 500 (capped at 5000) & SNR ≥ 3"
)

png(file.path(out_dir, "PA001_V2_heatmap_NSInor500_SNR3.png"),
    width = 2400, height = 3200, res = 300)
pheatmap(
  mat_v2,
  cluster_rows   = cluster_rows_v2,
  cluster_cols   = FALSE,
  color          = colors,
  annotation_col = annot_col,
  show_rownames  = TRUE,
  show_colnames  = TRUE,
  fontsize_row   = 6,
  fontsize_col   = 8,
  border_color   = NA,   # <—— add this
  main           = "NSI_nor ≥ 500 (capped at 5000) & SNR ≥ 3"
)
dev.off()
