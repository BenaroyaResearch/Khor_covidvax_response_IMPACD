# ============================================================
# CyTof + VAX TitreClock PC1 vs Age / ControlAge (TC-fit only)
# 8 PDFs total (TC/DS × {Composite,CyTOF} × {Age,ControlAge})
# Fits are ALWAYS TC-only; DS plots overlay TC fit + CI ribbon
# Writes:
#   (1) merged plotting table CSV per pipeline (composite + cytof)
#   (2) model stats CSV per pipeline (slopes/R²/p for Age + ControlAge fits)
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})

# ----------------------------
# INPUTS (your paths)
# ----------------------------
fp_comp_tc <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG/tables/tc_compositePC1_log2Titre_ControlTitre_Diff.csv"
fp_comp_ds <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG/tables/ds_compositePC1_log2Titre_ControlTitre_Diff.csv"

fp_cyto_tc <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/BRI_2025_CyTOF_TitreClock_T3_IgG/tables/tc_PC1_log2Titre_ControlTitre_DiffT3.csv"
fp_cyto_ds <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/BRI_2025_CyTOF_TitreClock_T3_IgG/tables/ds_PC1_log2Titre_ControlTitre_DiffT3.csv"

fp_age_tc  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/2025_Unfiltered_controls_PC1_Age_ControlAge_DiffAge.csv"
fp_age_ds  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/2025_Unfiltered_ds_PC1_Age_ControlAge_DiffAge.csv"

out_root <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/CyTof_and_VAX_TitreClock_vs_Age_2025ImmuneAge"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
tbl_dir <- file.path(out_root, "tables")
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Aesthetics (match titreclock correlation style)
# ----------------------------
pal_group <- c(TC = "#0533ff", DS = "#ff2600")

base_size <- 8
axis_lw   <- 0.125
smooth_lw <- 0.25
pt_size   <- 6

corr_geom_smooth <- geom_smooth(
  method    = "lm",
  se        = TRUE,
  color     = "black",
  fill      = "grey75",
  alpha     = 0.35,
  linewidth = smooth_lw
)

corr_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black")
  )

safe_ggsave_pdf <- function(path, plot, w, h) {
  ggsave(path, plot, width = w, height = h, device = cairo_pdf)
}

# ----------------------------
# Helpers
# ----------------------------
stop_if_missing <- function(fp) {
  if (!file.exists(fp)) stop("Missing file: ", fp)
}

pick_id_col <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) {
    stop("Could not find an ID column in df. Tried: ",
         paste(candidates, collapse = ", "),
         "\nHave columns: ", paste(names(df), collapse = " | "))
  }
  hit[1]
}

extract_pc1 <- function(df) {
  if ("PC1" %in% names(df)) return(df)
  cand <- intersect(names(df), c("pc1","Pc1","PC_1","CompPC1","CompositePC1"))
  if (length(cand) == 0) {
    stop("PC1 column not found. Have columns: ", paste(names(df), collapse = " | "))
  }
  names(df)[names(df) == cand[1]] <- "PC1"
  df
}

fit_stats <- function(fit, pipeline, xvar, n_fit) {
  sm <- summary(fit)
  co <- sm$coefficients
  rmse <- sqrt(mean(residuals(fit)^2))
  tibble(
    pipeline = pipeline,
    xvar = xvar,
    n_TC_fit = n_fit,
    intercept = unname(coef(fit)[1]),
    slope = unname(coef(fit)[2]),
    slope_SE = co[2, "Std. Error"],
    slope_t  = co[2, "t value"],
    slope_p  = co[2, "Pr(>|t|)"],
    r_squared = sm$r.squared,
    adj_r_squared = sm$adj.r.squared,
    rmse = rmse,
    AIC = AIC(fit),
    BIC = BIC(fit)
  )
}

# Build one plot (TC or DS), overlaying TC fit when requested
make_corr_plot <- function(df_points, df_tc_fit, xvar, group_label, pipeline_label,
                           x_limits, y_limits, r2_lab) {
  
  stopifnot(xvar %in% c("Age","ControlAge"))
  
  p <- ggplot(df_points, aes(x = .data[[xvar]], y = PC1)) +
    geom_point(shape = 16, size = pt_size, color = pal_group[group_label]) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    labs(
      title = paste0(group_label, ": PC1 vs ", xvar, " — ", pipeline_label),
      x = xvar,
      y = "PC1"
    ) +
    corr_theme
  
  if (group_label == "TC") {
    p <- p + corr_geom_smooth
  } else {
    # Use aes_string here to avoid any nonstandard eval surprises
    p <- p + geom_smooth(
      data = df_tc_fit,
      mapping = aes_string(x = xvar, y = "PC1"),
      method = "lm",
      se = TRUE,
      color = "black",
      fill = "grey75",
      alpha = 0.35,
      linewidth = smooth_lw,
      inherit.aes = FALSE
    )
  }
  
  x_anno <- x_limits[1] + 0.02 * diff(x_limits)
  y_anno <- y_limits[2] - 0.02 * diff(y_limits)
  
  p + annotate("text", x = x_anno, y = y_anno, hjust = 0, vjust = 1,
               label = r2_lab, size = 3)
}

# ----------------------------
# Load Age tables (key = sampleName)
# ----------------------------
stop_if_missing(fp_age_tc)
stop_if_missing(fp_age_ds)

age_tc <- readr::read_csv(fp_age_tc, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    Age = suppressWarnings(as.numeric(Age)),
    ControlAge = suppressWarnings(as.numeric(ControlAge))
  ) %>%
  select(sampleName, Age, ControlAge)

age_ds <- readr::read_csv(fp_age_ds, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    Age = suppressWarnings(as.numeric(Age)),
    ControlAge = suppressWarnings(as.numeric(ControlAge))
  ) %>%
  select(sampleName, Age, ControlAge)

# ----------------------------
# Pipeline runner
# ----------------------------
run_pipeline <- function(pipeline_label, fp_tc, fp_ds, out_prefix) {
  
  stop_if_missing(fp_tc)
  stop_if_missing(fp_ds)
  
  tc0 <- readr::read_csv(fp_tc, show_col_types = FALSE)
  ds0 <- readr::read_csv(fp_ds, show_col_types = FALSE)
  
  tc0 <- extract_pc1(tc0)
  ds0 <- extract_pc1(ds0)
  
  # Prefer pct_col (per your instruction), else fall back to sampleName
  id_tc <- pick_id_col(tc0, c("pct_col", "sampleName"))
  id_ds <- pick_id_col(ds0, c("pct_col", "sampleName"))
  
  tc <- tc0 %>%
    transmute(
      id_raw = as.character(.data[[id_tc]]),
      PC1 = suppressWarnings(as.numeric(PC1))
    ) %>%
    left_join(age_tc, by = c("id_raw" = "sampleName")) %>%
    mutate(Group = "TC", pipeline = pipeline_label)
  
  ds <- ds0 %>%
    transmute(
      id_raw = as.character(.data[[id_ds]]),
      PC1 = suppressWarnings(as.numeric(PC1))
    ) %>%
    left_join(age_ds, by = c("id_raw" = "sampleName")) %>%
    mutate(Group = "DS", pipeline = pipeline_label)
  
  # merged plotting table (even if Age missing; plots/fits filter finite)
  merged <- bind_rows(tc, ds) %>%
    select(pipeline, Group, id_raw, PC1, Age, ControlAge)
  
  readr::write_csv(
    merged,
    file.path(tbl_dir, paste0(out_prefix, "_merged_plotting_table_PC1_Age_ControlAge.csv"))
  )
  
  stats_all <- list()
  
  for (xvar in c("Age", "ControlAge")) {
    
    df_tc_fit <- tc %>%
      dplyr::filter(is.finite(PC1), is.finite(.data[[xvar]]))
    
    if (nrow(df_tc_fit) < 3) {
      stop("Too few TC rows with finite PC1 + ", xvar, " for pipeline ", pipeline_label,
           ". n = ", nrow(df_tc_fit))
    }
    
    # ---- FIX: base-R formula (no .data inside lm)
    fml <- stats::reformulate(xvar, response = "PC1")
    fit <- stats::lm(fml, data = df_tc_fit)
    
    stats_all[[xvar]] <- fit_stats(fit, pipeline = pipeline_label, xvar = xvar, n_fit = nrow(df_tc_fit))
    
    r2 <- summary(fit)$r.squared
    r2_lab <- paste0("R² = ", formatC(r2, digits = 3, format = "f"))
    
    df_tc_plot <- tc %>% dplyr::filter(is.finite(PC1), is.finite(.data[[xvar]]))
    df_ds_plot <- ds %>% dplyr::filter(is.finite(PC1), is.finite(.data[[xvar]]))
    
    x_all <- c(df_tc_plot[[xvar]], df_ds_plot[[xvar]])
    y_all <- c(df_tc_plot$PC1,     df_ds_plot$PC1)
    
    x_rng <- range(x_all, na.rm = TRUE)
    y_rng <- range(y_all, na.rm = TRUE)
    
    x_pad <- 0.02 * diff(x_rng)
    y_pad <- 0.02 * diff(y_rng)
    if (!is.finite(x_pad) || x_pad == 0) x_pad <- 0.5
    if (!is.finite(y_pad) || y_pad == 0) y_pad <- 0.5
    
    x_limits <- x_rng + c(-x_pad, x_pad)
    y_limits <- y_rng + c(-y_pad, y_pad)
    
    # TC plot
    p_tc <- make_corr_plot(
      df_points = df_tc_plot,
      df_tc_fit = df_tc_fit,
      xvar = xvar,
      group_label = "TC",
      pipeline_label = pipeline_label,
      x_limits = x_limits,
      y_limits = y_limits,
      r2_lab = r2_lab
    )
    safe_ggsave_pdf(
      file.path(out_root, paste0(out_prefix, "_TC_PC1_vs_", xvar, ".pdf")),
      p_tc, w = 5.6, h = 4.6
    )
    
    # DS plot (overlay TC fit + CI)
    if (nrow(df_ds_plot) == 0) {
      message("NOTE: No DS rows with finite PC1 + ", xvar, " after join for pipeline ", pipeline_label,
              ". Skipping DS plot for this xvar.")
    } else {
      p_ds <- make_corr_plot(
        df_points = df_ds_plot,
        df_tc_fit = df_tc_fit,
        xvar = xvar,
        group_label = "DS",
        pipeline_label = pipeline_label,
        x_limits = x_limits,
        y_limits = y_limits,
        r2_lab = r2_lab
      )
      safe_ggsave_pdf(
        file.path(out_root, paste0(out_prefix, "_DS_PC1_vs_", xvar, ".pdf")),
        p_ds, w = 5.6, h = 4.6
      )
    }
  }
  
  stats_tbl <- bind_rows(stats_all)
  readr::write_csv(
    stats_tbl,
    file.path(tbl_dir, paste0(out_prefix, "_TC_model_stats_PC1_vs_Age_and_ControlAge.csv"))
  )
  
  message("DONE pipeline: ", pipeline_label, " -> plots in ", out_root, " ; tables in ", tbl_dir)
}

# ----------------------------
# RUN BOTH PIPELINES
# ----------------------------
run_pipeline(
  pipeline_label = "VAX composite supervised signature",
  fp_tc = fp_comp_tc,
  fp_ds = fp_comp_ds,
  out_prefix = "VAX_COMPOSITE"
)

run_pipeline(
  pipeline_label = "CyTOF TitreClock",
  fp_tc = fp_cyto_tc,
  fp_ds = fp_cyto_ds,
  out_prefix = "CYTOF"
)

message("ALL DONE -> ", out_root)


# ----------------------------------------------------------------------------------------------------
# 
# ------------------------------------------------------------------------------------------------------
# ============================================================
# Sex-covariate models (TC-fit only):
#   (1) lm(PC1 ~ Age + sex)
#   (2) lm(PC1 ~ ControlAge + sex)
# Pipelines:
#   - VAX composite supervised signature
#   - CyTOF TitreClock
# Outputs:
#   - 8 PDFs (TC/DS × {Composite,CyTOF} × {Age,ControlAge})
#   - merged plotting table CSV per pipeline
#   - model coef + fit stats tables per pipeline
# Output location:
#   <base_dir>/sex_covariate/
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(ggplot2)
})

# ----------------------------
# INPUTS (your paths)
# ----------------------------
fp_comp_tc <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG/tables/tc_compositePC1_log2Titre_ControlTitre_Diff.csv"
fp_comp_ds <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG/tables/ds_compositePC1_log2Titre_ControlTitre_Diff.csv"

fp_cyto_tc <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/BRI_2025_CyTOF_TitreClock_T3_IgG/tables/tc_PC1_log2Titre_ControlTitre_DiffT3.csv"
fp_cyto_ds <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/BRI_2025_CyTOF_TitreClock_T3_IgG/tables/ds_PC1_log2Titre_ControlTitre_DiffT3.csv"

fp_age_tc  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/2025_Unfiltered_controls_PC1_Age_ControlAge_DiffAge.csv"
fp_age_ds  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/2025_Unfiltered_ds_PC1_Age_ControlAge_DiffAge.csv"

# Base output dir (the one you used before)
base_out <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/CyTof_and_VAX_TitreClock_vs_Age_2025ImmuneAge"
out_root <- file.path(base_out, "sex_covariate")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
tbl_dir <- file.path(out_root, "tables")
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Aesthetics (match titreclock correlation style)
# ----------------------------
pal_group <- c(TC = "#0533ff", DS = "#ff2600")
base_size <- 8
axis_lw   <- 0.125
pt_size   <- 6

corr_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black")
  )

safe_ggsave_pdf <- function(path, plot, w, h) {
  ggsave(path, plot, width = w, height = h, device = cairo_pdf)
}

# ----------------------------
# Helpers
# ----------------------------
stop_if_missing <- function(fp) {
  if (!file.exists(fp)) stop("Missing file: ", fp)
}

pick_id_col <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) {
    stop("Could not find an ID column in df. Tried: ",
         paste(candidates, collapse = ", "),
         "\nHave columns: ", paste(names(df), collapse = " | "))
  }
  hit[1]
}

extract_pc1 <- function(df) {
  if ("PC1" %in% names(df)) return(df)
  cand <- intersect(names(df), c("pc1","Pc1","PC_1","CompPC1","CompositePC1"))
  if (length(cand) == 0) {
    stop("PC1 column not found. Have columns: ", paste(names(df), collapse = " | "))
  }
  names(df)[names(df) == cand[1]] <- "PC1"
  df
}

pick_sex_col <- function(df) {
  # robustly accept common variants
  cand <- intersect(names(df), c("sex","Sex","SEX","gender","Gender","GENDER"))
  if (length(cand) == 0) {
    stop("Sex column not found in Age table. Expected one of: sex, Sex, SEX, gender, Gender, GENDER.\n",
         "Have columns: ", paste(names(df), collapse = " | "))
  }
  cand[1]
}

fit_stats_glance <- function(fit, pipeline, xvar, n_fit) {
  sm <- summary(fit)
  rmse <- sqrt(mean(residuals(fit)^2))
  tibble(
    pipeline = pipeline,
    model = paste0("PC1 ~ ", xvar, " + sex"),
    xvar = xvar,
    n_TC_fit = n_fit,
    r_squared = sm$r.squared,
    adj_r_squared = sm$adj.r.squared,
    rmse = rmse,
    AIC = AIC(fit),
    BIC = BIC(fit)
  )
}

coef_table <- function(fit, pipeline, xvar, n_fit) {
  sm <- summary(fit)
  co <- as.data.frame(sm$coefficients)
  co$term <- rownames(co)
  rownames(co) <- NULL
  tibble(
    pipeline = pipeline,
    model = paste0("PC1 ~ ", xvar, " + sex"),
    xvar = xvar,
    n_TC_fit = n_fit
  ) %>%
    bind_cols(as_tibble(co) %>%
                rename(
                  estimate = Estimate,
                  std_error = `Std. Error`,
                  t_value = `t value`,
                  p_value = `Pr(>|t|)`
                ) %>%
                select(term, estimate, std_error, t_value, p_value))
}

# Build TC-fit prediction grid (sex-stratified lines + CI) for plotting
pred_grid_with_ci <- function(fit, xvar, x_limits, sex_levels, sex_col = "sex") {
  x_seq <- seq(from = x_limits[1], to = x_limits[2], length.out = 200)
  
  grid <- expand.grid(
    x = x_seq,
    sex = sex_levels,
    stringsAsFactors = FALSE
  )
  names(grid)[names(grid) == "x"] <- xvar
  names(grid)[names(grid) == "sex"] <- sex_col
  
  pr <- predict(fit, newdata = grid, se.fit = TRUE)
  grid$fit <- as.numeric(pr$fit)
  grid$se  <- as.numeric(pr$se.fit)
  grid$lwr <- grid$fit - 1.96 * grid$se
  grid$upr <- grid$fit + 1.96 * grid$se
  grid
}

# Plot: points (TC or DS) + TC-fit sex-stratified lines + CI ribbons
make_plot_sex_cov <- function(df_points, grid_pred, xvar, group_label, pipeline_label,
                              x_limits, y_limits, r2_lab) {
  stopifnot(xvar %in% c("Age","ControlAge"))
  
  p <- ggplot(df_points, aes(x = .data[[xvar]], y = PC1)) +
    geom_point(shape = 16, size = pt_size, color = pal_group[group_label]) +
    # CI ribbons per sex (all grey, so it doesn't turn into a confetti plot)
    geom_ribbon(
      data = grid_pred,
      aes_string(x = xvar, ymin = "lwr", ymax = "upr", group = "sex"),
      inherit.aes = FALSE,
      fill = "grey75",
      alpha = 0.25
    ) +
    # fitted lines per sex (black; separated by linetype)
    geom_line(
      data = grid_pred,
      aes_string(x = xvar, y = "fit", linetype = "sex", group = "sex"),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.25
    ) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    labs(
      title = paste0(group_label, ": PC1 vs ", xvar, " (sex-adjusted TC fit) — ", pipeline_label),
      subtitle = "TC fit: PC1 ~ x + sex; black lines are sex strata; DS points overlay TC fit",
      x = xvar,
      y = "PC1"
    ) +
    corr_theme +
    theme(legend.title = element_blank())
  
  x_anno <- x_limits[1] + 0.02 * diff(x_limits)
  y_anno <- y_limits[2] - 0.02 * diff(y_limits)
  
  p + annotate("text", x = x_anno, y = y_anno, hjust = 0, vjust = 1,
               label = r2_lab, size = 3)
}

# ----------------------------
# Load Age tables (+ detect sex column)
# ----------------------------
stop_if_missing(fp_age_tc)
stop_if_missing(fp_age_ds)

age_tc0 <- readr::read_csv(fp_age_tc, show_col_types = FALSE)
age_ds0 <- readr::read_csv(fp_age_ds, show_col_types = FALSE)

sex_col_tc <- pick_sex_col(age_tc0)
sex_col_ds <- pick_sex_col(age_ds0)

age_tc <- age_tc0 %>%
  mutate(
    sampleName = as.character(sampleName),
    Age = suppressWarnings(as.numeric(Age)),
    ControlAge = suppressWarnings(as.numeric(ControlAge)),
    sex = as.character(.data[[sex_col_tc]])
  ) %>%
  select(sampleName, Age, ControlAge, sex)

age_ds <- age_ds0 %>%
  mutate(
    sampleName = as.character(sampleName),
    Age = suppressWarnings(as.numeric(Age)),
    ControlAge = suppressWarnings(as.numeric(ControlAge)),
    sex = as.character(.data[[sex_col_ds]])
  ) %>%
  select(sampleName, Age, ControlAge, sex)

# ----------------------------
# Pipeline runner (sex covariate)
# ----------------------------
run_pipeline_sex <- function(pipeline_label, fp_tc, fp_ds, out_prefix) {
  
  stop_if_missing(fp_tc)
  stop_if_missing(fp_ds)
  
  tc0 <- readr::read_csv(fp_tc, show_col_types = FALSE)
  ds0 <- readr::read_csv(fp_ds, show_col_types = FALSE)
  
  tc0 <- extract_pc1(tc0)
  ds0 <- extract_pc1(ds0)
  
  # Prefer pct_col (your rule), else fall back to sampleName
  id_tc <- pick_id_col(tc0, c("pct_col", "sampleName"))
  id_ds <- pick_id_col(ds0, c("pct_col", "sampleName"))
  
  tc <- tc0 %>%
    transmute(
      id_raw = as.character(.data[[id_tc]]),
      PC1 = suppressWarnings(as.numeric(PC1))
    ) %>%
    left_join(age_tc, by = c("id_raw" = "sampleName")) %>%
    mutate(Group = "TC", pipeline = pipeline_label)
  
  ds <- ds0 %>%
    transmute(
      id_raw = as.character(.data[[id_ds]]),
      PC1 = suppressWarnings(as.numeric(PC1))
    ) %>%
    left_join(age_ds, by = c("id_raw" = "sampleName")) %>%
    mutate(Group = "DS", pipeline = pipeline_label)
  
  # merged plotting table
  merged <- bind_rows(tc, ds) %>%
    select(pipeline, Group, id_raw, PC1, Age, ControlAge, sex)
  
  readr::write_csv(
    merged,
    file.path(tbl_dir, paste0(out_prefix, "_SEXcov_merged_plotting_table_PC1_Age_ControlAge_sex.csv"))
  )
  
  coef_out <- list()
  glance_out <- list()
  
  for (xvar in c("Age", "ControlAge")) {
    
    df_tc_fit <- tc %>%
      dplyr::filter(is.finite(PC1), is.finite(.data[[xvar]]), !is.na(sex), sex != "")
    
    if (nrow(df_tc_fit) < 3) {
      stop("Too few TC rows with finite PC1 + ", xvar, " + sex for pipeline ", pipeline_label,
           ". n = ", nrow(df_tc_fit))
    }
    
    # enforce sex as factor for modeling + stable level order
    df_tc_fit <- df_tc_fit %>%
      mutate(sex = factor(as.character(sex)))
    
    # model: PC1 ~ x + sex (TC-only)
    fml <- stats::reformulate(c(xvar, "sex"), response = "PC1")
    fit <- stats::lm(fml, data = df_tc_fit)
    
    # R² label (TC model)
    r2 <- summary(fit)$r.squared
    r2_lab <- paste0("R² = ", formatC(r2, digits = 3, format = "f"))
    
    coef_out[[xvar]] <- coef_table(fit, pipeline_label, xvar, nrow(df_tc_fit))
    glance_out[[xvar]] <- fit_stats_glance(fit, pipeline_label, xvar, nrow(df_tc_fit))
    
    # plotting datasets (require sex too, otherwise points would be “non-modelable”)
    df_tc_plot <- tc %>%
      dplyr::filter(is.finite(PC1), is.finite(.data[[xvar]]), !is.na(sex), sex != "") %>%
      mutate(sex = factor(as.character(sex), levels = levels(df_tc_fit$sex)))
    
    df_ds_plot <- ds %>%
      dplyr::filter(is.finite(PC1), is.finite(.data[[xvar]]), !is.na(sex), sex != "") %>%
      mutate(sex = factor(as.character(sex), levels = levels(df_tc_fit$sex)))
    
    # shared axis limits (TC+DS) for this pipeline + xvar
    x_all <- c(df_tc_plot[[xvar]], df_ds_plot[[xvar]])
    y_all <- c(df_tc_plot$PC1,     df_ds_plot$PC1)
    
    x_rng <- range(x_all, na.rm = TRUE)
    y_rng <- range(y_all, na.rm = TRUE)
    
    x_pad <- 0.02 * diff(x_rng); if (!is.finite(x_pad) || x_pad == 0) x_pad <- 0.5
    y_pad <- 0.02 * diff(y_rng); if (!is.finite(y_pad) || y_pad == 0) y_pad <- 0.5
    
    x_limits <- x_rng + c(-x_pad, x_pad)
    y_limits <- y_rng + c(-y_pad, y_pad)
    
    # sex-stratified prediction grid across the x-range
    sex_levels <- levels(df_tc_fit$sex)
    grid_pred <- pred_grid_with_ci(fit, xvar, x_limits, sex_levels, sex_col = "sex")
    
    # ---- TC plot ----
    p_tc <- make_plot_sex_cov(
      df_points = df_tc_plot,
      grid_pred = grid_pred,
      xvar = xvar,
      group_label = "TC",
      pipeline_label = pipeline_label,
      x_limits = x_limits,
      y_limits = y_limits,
      r2_lab = r2_lab
    )
    
    safe_ggsave_pdf(
      file.path(out_root, paste0(out_prefix, "_SEXcov_TC_PC1_vs_", xvar, ".pdf")),
      p_tc, w = 5.9, h = 4.8
    )
    
    # ---- DS plot ----
    if (nrow(df_ds_plot) == 0) {
      message("NOTE: No DS rows with finite PC1 + ", xvar, " + sex after join for pipeline ", pipeline_label,
              ". Skipping DS plot for this xvar.")
    } else {
      p_ds <- make_plot_sex_cov(
        df_points = df_ds_plot,
        grid_pred = grid_pred,  # TC-derived model lines
        xvar = xvar,
        group_label = "DS",
        pipeline_label = pipeline_label,
        x_limits = x_limits,
        y_limits = y_limits,
        r2_lab = r2_lab
      )
      
      safe_ggsave_pdf(
        file.path(out_root, paste0(out_prefix, "_SEXcov_DS_PC1_vs_", xvar, ".pdf")),
        p_ds, w = 5.9, h = 4.8
      )
    }
  }
  
  # Write model tables
  readr::write_csv(
    bind_rows(coef_out),
    file.path(tbl_dir, paste0(out_prefix, "_SEXcov_TC_model_coefs_PC1_vs_Age_or_ControlAge_plus_sex.csv"))
  )
  readr::write_csv(
    bind_rows(glance_out),
    file.path(tbl_dir, paste0(out_prefix, "_SEXcov_TC_model_fitstats_PC1_vs_Age_or_ControlAge_plus_sex.csv"))
  )
  
  message("DONE (sex covariate) pipeline: ", pipeline_label, " -> ", out_root)
}

# ----------------------------
# RUN BOTH PIPELINES (sex covariate)
# ----------------------------
run_pipeline_sex(
  pipeline_label = "VAX composite supervised signature",
  fp_tc = fp_comp_tc,
  fp_ds = fp_comp_ds,
  out_prefix = "VAX_COMPOSITE"
)

run_pipeline_sex(
  pipeline_label = "CyTOF TitreClock",
  fp_tc = fp_cyto_tc,
  fp_ds = fp_cyto_ds,
  out_prefix = "CYTOF"
)

message("ALL DONE (sex covariate) -> ", out_root)





