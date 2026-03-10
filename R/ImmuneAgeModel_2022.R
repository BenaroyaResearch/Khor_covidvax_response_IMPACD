suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr)
  library(ggplot2); library(scales)
})

# ---- same dirs you already use ----
base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/supervised_signatures"
cluster_dirs <- c(
  file.path(base, "Unfiltered_6_cluster_STM"),
  file.path(base, "Unfiltered_10_cluster_STM")
)

reexport_panels <- function(cluster_dir) {
  
  clock_dir <- file.path(cluster_dir, "Clock")
  dirs <- list(pca = file.path(clock_dir, "PCA"))
  dir.create(dirs$pca, recursive = TRUE, showWarnings = FALSE)
  
  step2_fp <- file.path(clock_dir, "STEP2_cache.rds")
  if (!file.exists(step2_fp)) stop("Missing: ", step2_fp, "\nRun Step 2 once before re-exporting plots.")
  
  cache2 <- readRDS(step2_fp)
  z_ctrl <- cache2$z_ctrl
  z_ds   <- cache2$z_ds
  d_t1   <- cache2$design_t1
  run_tag <- cache2$run_tag
  
  # ---- age tables (T1) ----
  age_ctrl <- d_t1 %>%
    filter(patientType == "Control", sampleName %in% colnames(z_ctrl)) %>%
    transmute(sampleName, Age = suppressWarnings(as.numeric(ageAtDraw))) %>%
    filter(is.finite(Age))
  
  age_ds <- d_t1 %>%
    filter(patientType == "Down Syndrome", sampleName %in% colnames(z_ds)) %>%
    transmute(sampleName, Age = suppressWarnings(as.numeric(ageAtDraw))) %>%
    filter(is.finite(Age))
  
  # ---- PCA on controls; project DS ----
  X_ctrl   <- t(z_ctrl)
  pca_ctrl <- prcomp(X_ctrl, center = FALSE, scale. = FALSE)
  pc_ctrl  <- pca_ctrl$x
  
  pc_ds <- if (ncol(z_ds) > 0) predict(pca_ctrl, newdata = t(z_ds)) else
    matrix(numeric(), nrow = 0, ncol = ncol(pc_ctrl),
           dimnames = list(character(), colnames(pc_ctrl)))
  
  # ---- data frames for plots ----
  df_ctrl <- tibble(sampleName = rownames(pc_ctrl),
                    PC1 = pc_ctrl[, "PC1", drop = TRUE]) %>%
    left_join(age_ctrl, by = "sampleName")
  
  df_ds <- tibble(sampleName = rownames(pc_ds),
                  PC1 = if (nrow(pc_ds) > 0) pc_ds[, "PC1", drop = TRUE] else numeric()) %>%
    left_join(age_ds, by = "sampleName")
  
  # shared axes (critical for TC vs DS comparison)
  xlim_shared <- range(c(df_ctrl$PC1, df_ds$PC1), na.rm = TRUE)
  ylim_shared <- range(c(df_ctrl$Age, df_ds$Age), na.rm = TRUE)
  
  # ---- clock + DiffAge ----
  clock_fit <- lm(Age ~ PC1, data = df_ctrl)
  df_ctrl$ControlAge <- predict(clock_fit, newdata = df_ctrl)
  df_ds$ControlAge   <- if (nrow(df_ds) > 0) predict(clock_fit, newdata = df_ds) else numeric()
  df_ctrl$DiffAge    <- df_ctrl$ControlAge - df_ctrl$Age
  df_ds$DiffAge      <- df_ds$ControlAge   - df_ds$Age
  
  r2_ctrl <- round(summary(clock_fit)$r.squared, 2)
  
  # ============================================================
  # 09 ENERO 2026 PLOTTING AESTHETICS
  # ============================================================
  base_size <- 8
  pal_group <- c(TC = "#0533ff", DS = "#ff2600")
  axis_lw   <- 0.125
  smooth_lw <- 0.25
  
  corr_geom_point <- function(pt_size, group_label) {
    geom_point(shape = 16, size = pt_size, color = pal_group[group_label])
  }
  
  corr_geom_smooth <- geom_smooth(
    method = "lm", se = TRUE,
    color = "black", fill = "grey75", alpha = 0.35,
    linewidth = smooth_lw
  )
  
  corr_annotate_text <- function(x_annot, y_annot, label) {
    annotate("text", x = x_annot, y = y_annot, label = label,
             hjust = 0, vjust = 1, size = 3)
  }
  
  corr_theme <- theme_classic(base_size = base_size) +
    theme(
      axis.line  = element_line(linewidth = axis_lw, color = "black"),
      axis.ticks = element_line(linewidth = axis_lw, color = "black"),
      plot.title.position = "plot"
    )
  
  # ---- Scatter panels ----
  p_tc <- ggplot(df_ctrl, aes(x = PC1, y = Age)) +
    corr_geom_point(pt_size = 6, group_label = "TC") +
    corr_geom_smooth +
    corr_annotate_text(-Inf, Inf, paste0("R^2 = ", r2_ctrl)) +
    coord_cartesian(xlim = xlim_shared, ylim = ylim_shared) +
    labs(title = paste0("Controls (TC): Age vs PC1 — ", run_tag),
         x = "PC1", y = "Age (years)") +
    corr_theme
  
  p_ds <- ggplot(df_ds, aes(x = PC1, y = Age)) +
    corr_geom_point(pt_size = 6, group_label = "DS") +
    geom_abline(intercept = coef(clock_fit)[1], slope = coef(clock_fit)[2],
                color = "black", linewidth = smooth_lw) +
    coord_cartesian(xlim = xlim_shared, ylim = ylim_shared) +
    labs(title = paste0("Down Syndrome (DS): Age vs PC1 (projected) — ", run_tag),
         x = "PC1", y = "Age (years)") +
    corr_theme
  
  # ---- DiffAge boxplot (TC first; tight jitter; computed median Δ) ----
  df_box <- bind_rows(
    df_ctrl %>% transmute(Group = "TC", DiffAge),
    df_ds   %>% transmute(Group = "DS", DiffAge)
  ) %>%
    mutate(Group = factor(Group, levels = c("TC", "DS")))  # TC first
  
  pval  <- tryCatch(wilcox.test(DiffAge ~ Group, data = df_box)$p.value,
                    error = function(e) NA_real_)
  p_lab <- if (is.na(pval)) "p = NA" else paste0("p = ", formatC(pval, format = "g", digits = 2))
  
  med_TC    <- median(df_ctrl$DiffAge, na.rm = TRUE)
  med_DS    <- median(df_ds$DiffAge,   na.rm = TRUE)
  delta_med <- med_DS - med_TC
  delta_lab <- paste0(sprintf("%+.1f", delta_med), " years (DS \u2212 TC)")
  
  box_w    <- 0.50
  inset    <- 0.04
  jitter_w <- (box_w / 2) - inset
  set.seed(1)
  
  yrng   <- range(df_box$DiffAge, na.rm = TRUE)
  y_line <- yrng[2] + 0.10 * diff(yrng)
  y_text <- y_line + 0.04 * diff(yrng)
  
  x_min2 <- 1 + inset
  x_max2 <- 2 - inset
  x_mid  <- (x_min2 + x_max2) / 2
  
  p_box <- ggplot(df_box, aes(x = Group, y = DiffAge)) +
    geom_point(aes(color = Group), shape = 16, size = 6, alpha = 1,
               position = position_jitter(width = jitter_w, height = 0)) +
    geom_boxplot(aes(group = Group), color = "black", fill = NA,
                 outlier.shape = NA, width = box_w, linewidth = 0.55) +
    scale_color_manual(values = pal_group) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title.position = "plot",
      axis.line = element_line(linewidth = 0.125, color = "black"),
      panel.border = element_rect(linewidth = 0.125, color = "black", fill = NA),
      axis.ticks = element_line(linewidth = 0.125, color = "black"),
      plot.margin = margin(t = 14, r = 8, b = 8, l = 8)
    ) +
    labs(title = paste0("Immune age \u2013 chronological age (DiffAge) — ", run_tag),
         x = NULL, y = "DiffAge (years)") +
    geom_segment(aes(x = x_min2, xend = x_max2, y = y_line, yend = y_line),
                 inherit.aes = FALSE, linewidth = 0.45, color = "black") +
    geom_text(aes(x = x_mid, y = y_text, label = p_lab),
              inherit.aes = FALSE, size = 4.2, color = "black") +
    geom_text(aes(x = x_mid, y = y_line - 0.06 * diff(yrng), label = delta_lab),
              inherit.aes = FALSE, size = 3, color = "black") +
    coord_cartesian(ylim = c(yrng[1], y_text + 0.03 * diff(yrng)))
  
  # ---- re-export only ----
  ggsave(file.path(dirs$pca, "panel_TC_PC1_vs_Age.pdf"),  p_tc,  width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(dirs$pca, "panel_DS_PC1_vs_Age.pdf"),  p_ds,  width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(dirs$pca, "panel_DiffAge_boxplot.pdf"), p_box, width = 5.0, height = 4.8, device = cairo_pdf)
  
  ggsave(file.path(dirs$pca, "panel_TC_PC1_vs_Age.png"),  p_tc,  width = 5.5, height = 4.5, dpi = 300)
  ggsave(file.path(dirs$pca, "panel_DS_PC1_vs_Age.png"),  p_ds,  width = 5.5, height = 4.5, dpi = 300)
  ggsave(file.path(dirs$pca, "panel_DiffAge_boxplot.png"), p_box, width = 5.0, height = 4.8, dpi = 300)
  
  message("Re-exported panels -> ", dirs$pca)
  invisible(TRUE)
}

purrr::walk(cluster_dirs, reexport_panels)
message("Done re-exporting for all cluster dirs.")


med_TC    <- median(df_ctrl$DiffAge, na.rm = TRUE)
med_DS    <- median(df_ds$DiffAge,   na.rm = TRUE)
delta_med <- med_DS - med_TC
delta_lab <- paste0(sprintf("%+.1f", delta_med), " years (DS − TC)")
