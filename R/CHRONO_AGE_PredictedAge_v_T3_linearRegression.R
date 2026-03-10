
# ===== Predicted ages (UNFILTERED and DS-FILTERED) vs T3 Ab titre (proper T3 mapping via khorLabId) =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(ggplot2); library(broom); library(tibble)
})

# -------------------- INPUTS --------------------
# Predicted ages (UNFILTERED)
unf_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/controls_PC1_Age_ControlAge_DiffAge.csv"
unf_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/ds_PC1_Age_ControlAge_DiffAge.csv"

# Predicted ages (DS-FILTERED)
dsf_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/controls_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"
dsf_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"

# Design and mapping tables
rdata_design <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/Bcells.Rdata"  # matrices$design
tp_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/timePoints.csv"     # testId,timePoint
map_fp       <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/testId_sampleName_timePoints_khorLabId.csv" # testId,sampleName,timePoints,khorLabId
ab_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"       # testId,Covid_ab_in_plasma

# Outputs
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------- STYLE (MATCH YOUR "CURRENT CORRECT" TEMPLATES) --------------------
base_size <- 8
axis_lw   <- 0.125
smooth_lw <- 0.25
pt_size_scatter <- 6
pt_size_box     <- 6
y_lim_lm <- c(1.7, 7.3)  # match attached plot y-scale

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")  # same as your templates

corr_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black")
  )

# theme_bw + thin border look (your boxplot template)
box_theme <- theme_bw(base_size = base_size) +
  theme(
    panel.grid   = element_blank(),
    legend.position = "none",
    plot.title      = element_text(hjust = 0),
    axis.line    = element_line(linewidth = axis_lw, color = "black"),
    panel.border = element_rect(linewidth = axis_lw, color = "black", fill = NA),
    axis.ticks   = element_line(linewidth = axis_lw, color = "black"),
    plot.margin  = margin(t = 14, r = 8, b = 8, l = 8)
  )

# -------------------- LOAD DESIGN AND MAPS --------------------
e <- new.env(parent = emptyenv()); load(rdata_design, envir = e)
design <- get("matrices", envir = e)$design %>%
  mutate(across(where(is.character), trimws)) %>%
  select(sampleName, khorLabId, patientType) %>%
  mutate(Group = case_when(patientType == "Control" ~ "TC",
                           patientType == "Down Syndrome" ~ "DS",
                           TRUE ~ NA_character_)) %>%
  select(sampleName, khorLabId, Group) %>%
  distinct()

timepoints <- read_csv(tp_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  dplyr::filter(timePoint == "T3") %>%
  select(testId_T3 = testId) %>%
  distinct()

map_tbl <- read_csv(map_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId, sampleName, timePoints, khorLabId) %>%
  dplyr::filter(timePoints == "T3") %>%
  rename(testId_T3 = testId) %>%
  distinct()

# Keep only rows whose testId_T3 is actually in the T3 whitelist
map_T3 <- map_tbl %>%
  semi_join(timepoints, by = "testId_T3") %>%
  select(khorLabId, testId_T3) %>%
  distinct()

# Sanity: each khorLabId must map to at most one T3 testId
dup_khor <- map_T3 %>% count(khorLabId) %>% dplyr::filter(n > 1)
if (nrow(dup_khor) > 0) {
  stop(sprintf("Multiple T3 testIds for these khorLabId values (first few shown): %s",
               paste(head(dup_khor$khorLabId, 10), collapse = ", ")))
}

ab_df <- read_csv(ab_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId_T3 = testId, Covid_ab_in_plasma) %>%
  semi_join(timepoints, by = "testId_T3")

# Final T3 titre lookup by khorLabId
titre_by_khor <- map_T3 %>%
  left_join(ab_df, by = "testId_T3") %>%
  dplyr::filter(!is.na(Covid_ab_in_plasma)) %>%
  mutate(log2_titre = log2(Covid_ab_in_plasma)) %>%
  select(khorLabId, log2_titre)

# -------------------- LOAD PREDICTED AGE TABLES --------------------
read_pred <- function(fp, group_label) {
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(across(where(is.character), trimws)) %>%
    select(sampleName, Age, PredictedAge = ControlAge) %>%
    mutate(Group = group_label)
}
unf_tc <- read_pred(unf_tc_fp, "TC")
unf_ds <- read_pred(unf_ds_fp, "DS")
dsf_tc <- read_pred(dsf_tc_fp, "TC")
dsf_ds <- read_pred(dsf_ds_fp, "DS")

# -------------------- JOIN: sampleName -> khorLabId -> T3 titre --------------------
join_with_titre <- function(df_pred, model_tag) {
  df_pred %>%
    left_join(design, by = c("sampleName","Group")) %>%     # adds khorLabId
    dplyr::filter(!is.na(khorLabId)) %>%
    left_join(titre_by_khor, by = "khorLabId") %>%
    dplyr::filter(is.finite(log2_titre)) %>%
    mutate(Model = model_tag)
}

unf_all <- bind_rows(
  join_with_titre(unf_tc, "UNFILTERED"),
  join_with_titre(unf_ds, "UNFILTERED")
)
dsf_all <- bind_rows(
  join_with_titre(dsf_tc, "DS-FILTERED"),
  join_with_titre(dsf_ds, "DS-FILTERED")
)

# Chronological age DF from union of all predicted-age tables
chrono_all <- bind_rows(unf_tc, unf_ds, dsf_tc, dsf_ds) %>%
  distinct(sampleName, Age, Group) %>%
  left_join(design, by = c("sampleName","Group")) %>%
  dplyr::filter(!is.na(khorLabId)) %>%
  left_join(titre_by_khor, by = "khorLabId") %>%
  dplyr::filter(is.finite(Age), is.finite(log2_titre))

# enforce Group order everywhere (TC first, DS second)
order_groups <- function(df) {
  df %>% mutate(Group = factor(Group, levels = c("TC","DS")))
}
unf_all    <- order_groups(unf_all)
dsf_all    <- order_groups(dsf_all)
chrono_all <- order_groups(chrono_all)
unf_tc <- order_groups(unf_tc); unf_ds <- order_groups(unf_ds)
dsf_tc <- order_groups(dsf_tc); dsf_ds <- order_groups(dsf_ds)

# -------------------- LINEAR MODELS (within Group) --------------------
fit_lm_by_group <- function(df, xvar, model_tag) {
  df %>%
    dplyr::filter(Group %in% c("TC","DS")) %>%
    group_by(Group) %>%
    group_modify(~{
      d <- .x %>% dplyr::filter(complete.cases(.data[[xvar]], log2_titre))
      n <- nrow(d)
      if (n < 3) {
        return(tibble(
          n = n, variable = xvar, model = model_tag,
          r2 = NA_real_, adj_r2 = NA_real_, rmse = NA_real_,
          resid_sd = NA_real_, resid_se = NA_real_,
          f_stat = NA_real_, f_p = NA_real_, aic = NA_real_, bic = NA_real_,
          intercept = NA_real_, intercept_se = NA_real_, intercept_t = NA_real_, intercept_p = NA_real_,
          slope = NA_real_, slope_se = NA_real_, slope_t = NA_real_, slope_p = NA_real_
        ))
      }
      fit <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = d)
      gl <- broom::glance(fit)
      td <- broom::tidy(fit)
      b0 <- td %>% dplyr::filter(term == "(Intercept)")
      b1 <- td %>% dplyr::filter(term != "(Intercept)")
      res <- stats::residuals(fit)
      tibble(
        n = n,
        variable = xvar, model = model_tag,
        r2 = gl$r.squared, adj_r2 = gl$adj.r.squared,
        rmse = sqrt(mean(res^2)),
        resid_sd = stats::sd(res),
        resid_se = gl$sigma,
        f_stat = gl$statistic, f_p = gl$p.value, aic = gl$AIC, bic = gl$BIC,
        intercept = b0$estimate, intercept_se = b0$std.error, intercept_t = b0$statistic, intercept_p = b0$p.value,
        slope     = b1$estimate, slope_se     = b1$std.error, slope_t     = b1$statistic, slope_p     = b1$p.value
      )
    }) %>%
    ungroup()
}

tab_unf_pred <- fit_lm_by_group(unf_all, "PredictedAge", "UNFILTERED")
tab_dsf_pred <- fit_lm_by_group(dsf_all, "PredictedAge", "DS-FILTERED")
tab_chrono   <- fit_lm_by_group(chrono_all, "Age",         "Chronological")

# -------------------- ADD FDR (BH) --------------------
all_tabs <- bind_rows(
  tab_unf_pred %>% mutate(block = "UNFILTERED"),
  tab_dsf_pred %>% mutate(block = "DS-FILTERED"),
  tab_chrono   %>% mutate(block = "Chronological")
) %>%
  mutate(
    p_raw_slope = slope_p,
    q_bh_slope  = ifelse(is.finite(p_raw_slope), p.adjust(p_raw_slope, method = "BH"), NA_real_)
  )

tab_unf_pred <- all_tabs %>% dplyr::filter(block == "UNFILTERED")    %>% select(-block)
tab_dsf_pred <- all_tabs %>% dplyr::filter(block == "DS-FILTERED")   %>% select(-block)
tab_chrono   <- all_tabs %>% dplyr::filter(block == "Chronological") %>% select(-block)

# -------------------- WRITE TABLES (include q) --------------------
write_stats_split <- function(tab, stem) {
  for (g in c("TC","DS")) {
    out <- tab %>% dplyr::filter(as.character(Group) == g)
    readr::write_csv(out, file.path(out_dir, paste0(stem, "_", g, ".csv")))
  }
}
write_stats_split(tab_unf_pred, "lm_UNFILTERED_predAge_vs_T3")
write_stats_split(tab_dsf_pred, "lm_DSFILTERED_predAge_vs_T3")
write_stats_split(tab_chrono,   "lm_CHRONO_age_vs_T3")

# -------------------- FORMATTERS (ROBUST, NO %||%) --------------------
.scalar_num <- function(x) suppressWarnings(as.numeric(x[1]))

fmt_num <- function(x, digits = 2) {
  v <- .scalar_num(x)
  if (is.na(v)) return("NA")
  sprintf(paste0("%.", digits, "f"), v)
}

fmt_pval <- function(x) {
  v <- .scalar_num(x)
  if (is.na(v)) return("NA")
  v <- max(0, min(1, v))
  if (v < 1e-4) return(formatC(v, format = "e", digits = 2))
  sprintf("%.3f", v)
}

subtitle_from_tabs <- function(tc_row, ds_row) {
  r2_tc   <- .scalar_num(tc_row$r2)
  r2_ds   <- .scalar_num(ds_row$r2)
  rmse_tc <- .scalar_num(tc_row$rmse)
  rmse_ds <- .scalar_num(ds_row$rmse)
  p_tc    <- .scalar_num(tc_row$slope_p)
  p_ds    <- .scalar_num(ds_row$slope_p)
  q_tc    <- .scalar_num(tc_row$q_bh_slope)
  q_ds    <- .scalar_num(ds_row$q_bh_slope)
  
  sprintf(
    "Linear regression within groups | TC: R^2=%s, RMSE=%s, p=%s, q=%s    DS: R^2=%s, RMSE=%s, p=%s, q=%s",
    fmt_num(r2_tc), fmt_num(rmse_tc), fmt_pval(p_tc), fmt_pval(q_tc),
    fmt_num(r2_ds), fmt_num(rmse_ds), fmt_pval(p_ds), fmt_pval(q_ds)
  )
}

# -------------------- PLOTTING: SCATTER/REGRESSION (MATCH CORR AESTHETICS) --------------------
plot_scatter <- function(df, xvar, title_txt, subt, stem) {
  
  d <- df %>%
    dplyr::filter(Group %in% c("TC","DS")) %>%
    dplyr::filter(complete.cases(.data[[xvar]], log2_titre)) %>%
    mutate(Group = factor(as.character(Group), levels = c("TC","DS")))
  
  # --------------------------
  # TC-only plot (TC points + TC lm + CI)
  # --------------------------
  d_tc <- d %>% dplyr::filter(Group == "TC")
  p_tc <- ggplot(d_tc, aes(x = .data[[xvar]], y = log2_titre)) +
    geom_point(color = pal_grp[["TC"]], shape = 16, size = pt_size_scatter, alpha = 1) +
    geom_smooth(
      method    = "lm",
      se        = TRUE,
      color     = "black",
      fill      = "grey75",
      alpha     = 0.35,
      linewidth = smooth_lw
    ) +
    labs(
      title = paste0(title_txt, " (TC only)"),
      subtitle = subt,
      x = if (xvar == "Age") "Chronological age (years)" else "Predicted age (years)",
      y = "T3 Ab titre (log2)"
    ) +
    corr_theme +
    theme(
      plot.title.position = "plot",
      plot.subtitle = element_text(size = 7),
      axis.title   = element_text(size = 8),
      axis.text    = element_text(size = 8)
    ) +
    coord_cartesian(ylim = y_lim_lm)
  
  ggsave(file.path(out_dir, paste0(stem, "_TC.pdf")), p_tc,
         width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, "_TC.png")), p_tc,
         width = 5.5, height = 4.5, dpi = 300)
  
  # --------------------------
  # DS-only plot (DS points over TC line + CI)
  # --------------------------
  d_ds <- d %>% dplyr::filter(Group == "DS")
  
  # Fit TC line (to draw on DS plot)
  if (nrow(d_tc) >= 3) {
    fit_tc <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = d_tc)
    
    xgrid <- seq(min(d[[xvar]], na.rm = TRUE), max(d[[xvar]], na.rm = TRUE), length.out = 200)
  
    
    # name the column in newdata to match xvar
    newdf <- data.frame(xgrid)
    names(newdf) <- xvar
    pred <- stats::predict(fit_tc, newdata = newdf, interval = "confidence")
    
    ci_df <- tibble::tibble(
      x = xgrid,
      y = pred[, "fit"],
      ymin = pred[, "lwr"],
      ymax = pred[, "upr"]
    )
  } else {
    ci_df <- tibble::tibble(x = numeric(0), y = numeric(0), ymin = numeric(0), ymax = numeric(0))
  }
  
  p_ds <- ggplot(d_ds, aes(x = .data[[xvar]], y = log2_titre)) +
    geom_ribbon(
      data = ci_df,
      aes(x = x, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      fill = "grey75",
      alpha = 0.35
    ) +
    geom_line(
      data = ci_df,
      aes(x = x, y = y),
      inherit.aes = FALSE,
      color = "black",
      linewidth = smooth_lw
    ) +
    geom_point(color = pal_grp[["DS"]], shape = 16, size = pt_size_scatter, alpha = 1) +
    labs(
      title = paste0(title_txt, " (DS over TC fit)"),
      subtitle = subt,
      x = if (xvar == "Age") "Chronological age (years)" else "Predicted age (years)",
      y = "T3 Ab titre (log2)"
    ) +
    corr_theme +
    theme(
      plot.title.position = "plot",
      plot.subtitle = element_text(size = 7),
      axis.title   = element_text(size = 8),
      axis.text    = element_text(size = 8)
    ) +
    coord_cartesian(ylim = y_lim_lm)
  
  ggsave(file.path(out_dir, paste0(stem, "_DS.pdf")), p_ds,
         width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, "_DS.png")), p_ds,
         width = 5.5, height = 4.5, dpi = 300)
}


tc1 <- tab_unf_pred %>% dplyr::filter(as.character(Group) == "TC")
ds1 <- tab_unf_pred %>% dplyr::filter(as.character(Group) == "DS")
plot_scatter(
  unf_all, "PredictedAge",
  "UNFILTERED model: Predicted age vs T3 Ab titre (log2)",
  subtitle_from_tabs(tc1, ds1),
  "PLOT_UNFILTERED_predAge_vs_T3"
)

tc2 <- tab_dsf_pred %>% dplyr::filter(as.character(Group) == "TC")
ds2 <- tab_dsf_pred %>% dplyr::filter(as.character(Group) == "DS")
plot_scatter(
  dsf_all, "PredictedAge",
  "DS-FILTERED model: Predicted age vs T3 Ab titre (log2)",
  subtitle_from_tabs(tc2, ds2),
  "PLOT_DSFILTERED_predAge_vs_T3"
)

tc3 <- tab_chrono %>% dplyr::filter(as.character(Group) == "TC")
ds3 <- tab_chrono %>% dplyr::filter(as.character(Group) == "DS")
plot_scatter(
  chrono_all, "Age",
  "Chronological age vs T3 Ab titre (log2)",
  subtitle_from_tabs(tc3, ds3),
  "PLOT_CHRONO_age_vs_T3"
)

message("Wrote regression tables and scatter plots to: ", out_dir)

# ---------- Residuals (aligned to TC line) ----------
build_and_plot_residuals <- function(df_in, xvar, title_txt, out_stem) {
  
  df_in <- df_in %>%
    dplyr::filter(Group %in% c("TC","DS")) %>%
    mutate(Group = factor(as.character(Group), levels = c("TC","DS")))
  
  # 1) Fit TC line
  df_tc <- df_in %>% dplyr::filter(Group == "TC") %>%
    dplyr::filter(complete.cases(.data[[xvar]], log2_titre))
  n_tc <- nrow(df_tc)
  if (n_tc < 3) {
    warning(sprintf("Not enough TC samples to fit %s residuals (n_TC=%d). Skipping.", xvar, n_tc))
    return(invisible(NULL))
  }
  
  fit_tc <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = df_tc)
  coefs  <- stats::coef(fit_tc)
  b0 <- unname(coefs[1]); b1 <- unname(coefs[2])
  
  ci <- suppressWarnings(stats::confint(fit_tc))
  ci_b0 <- unname(ci["(Intercept)", ])
  ci_b1 <- unname(ci[xvar, ])
  
  r2      <- summary(fit_tc)$r.squared
  rmse_tc <- sqrt(mean(stats::residuals(fit_tc)^2))
  
  # 2) Compute aligned residuals for ALL samples vs the TC line
  df_pred <- df_in %>%
    dplyr::filter(complete.cases(.data[[xvar]], log2_titre)) %>%
    mutate(
      pred_tc_line = b0 + b1 * .data[[xvar]],
      residual     = log2_titre - pred_tc_line
    )
  
  # 3) Per-group summary
  res_summ <- df_pred %>%
    group_by(Group) %>%
    summarise(
      n          = n(),
      mean       = mean(residual, na.rm = TRUE),
      sd         = stats::sd(residual, na.rm = TRUE),
      se_mean    = sd / sqrt(n),
      median     = stats::median(residual, na.rm = TRUE),
      iqr        = stats::IQR(residual, na.rm = TRUE),
      p_above0   = mean(residual >  0, na.rm = TRUE),
      p_below0   = mean(residual <  0, na.rm = TRUE),
      .groups = "drop"
    )
  
  # 4) DS vs TC Wilcoxon + HL median difference
  wilc <- tryCatch(
    stats::wilcox.test(residual ~ Group, data = df_pred,
                       conf.int = TRUE, conf.level = 0.95, exact = FALSE),
    error = function(e) NULL
  )
  
  ds  <- df_pred$residual[df_pred$Group == "DS"]
  tc  <- df_pred$residual[df_pred$Group == "TC"]
  cohens_d <- hedges_g <- NA_real_
  if (length(ds) > 1 && length(tc) > 1) {
    m1 <- mean(ds);  m2 <- mean(tc)
    s1 <- stats::sd(ds); s2 <- stats::sd(tc)
    n1 <- sum(!is.na(ds)); n2 <- sum(!is.na(tc))
    sp <- sqrt(((n1-1)*s1^2 + (n2-1)*s2^2) / (n1+n2-2))
    if (is.finite(sp) && sp > 0) {
      cohens_d <- (m1 - m2) / sp
      J <- 1 - 3/(4*(n1+n2)-9)
      hedges_g <- cohens_d * J
    }
  }
  
  comp_row <- tibble(
    xvar = xvar,
    comparison     = "DS minus TC",
    wilcoxon_p     = ifelse(is.null(wilc), NA_real_, wilc$p.value),
    HL_median_diff = ifelse(is.null(wilc), NA_real_, unname(wilc$estimate)),
    HL_conf_low    = ifelse(is.null(wilc) || is.null(wilc$conf.int), NA_real_, wilc$conf.int[1]),
    HL_conf_high   = ifelse(is.null(wilc) || is.null(wilc$conf.int), NA_real_, wilc$conf.int[2]),
    cohens_d       = cohens_d,
    hedges_g       = hedges_g
  )
  
  # 5) Write per-subject and fit stats
  write_csv(df_pred %>% arrange(Group, sampleName),
            file.path(out_dir, paste0(out_stem, "_perSubject.csv")))
  
  fit_tab <- tibble(
    model      = sprintf("TC_line(log2_titre ~ %s) [aligned]", xvar),
    n_TC       = n_tc,
    slope      = b1,  slope_lo = ci_b1[1], slope_hi = ci_b1[2],
    intercept  = b0,  int_lo   = ci_b0[1], int_hi   = ci_b0[2],
    r_squared  = r2,  rmse     = rmse_tc
  )
  write_csv(fit_tab, file.path(out_dir, paste0(out_stem, "_TCline_fit_stats.csv")))
  
  # 6) Save residual summaries and comparison
  write_csv(res_summ, file.path(out_dir, paste0(out_stem, "_summary_by_group.csv")))
  write_csv(comp_row, file.path(out_dir, paste0(out_stem, "_group_comparison_rawP.csv")))
  
  # 7) Boxplot aesthetics to match your template (TC first, DS second) + p-bar
  dodge_w  <- 0.70  # kept for consistency, though we only have 2 groups here
  box_w    <- 0.50
  inset    <- 0.04
  jitter_w <- (box_w / 2) - inset   # keeps dots within/near box width
  
  set.seed(1)  # stable jitter across exports (optional but matches your reference)
  
  
  p_label <- if (is.null(wilc) || !is.finite(wilc$p.value)) {
    "p = NA"
  } else {
    paste0("p = ", formatC(wilc$p.value, format = "g", digits = 2))
  }
  
  yrng   <- range(df_pred$residual, na.rm = TRUE)
  y_line <- yrng[2] + 0.10 * diff(yrng)
  y_text <- y_line + 0.04 * diff(yrng)
  
  x_min2 <- 1 + inset
  x_max2 <- 2 - inset
  x_mid  <- (x_min2 + x_max2) / 2
  p_resid <- ggplot(df_pred, aes(x = Group, y = residual)) +
    geom_point(
      aes(color = Group),
      shape = 16,
      size  = pt_size_box,
      alpha = 1,
      position = position_jitter(width = jitter_w, height = 0)
    ) +
    geom_boxplot(
      color = "black",
      fill  = NA,
      outlier.shape = NA,
      width = box_w,
      linewidth = 0.55
    ) +
    scale_color_manual(values = pal_grp, guide = "none") +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    labs(
      title = title_txt,
      x = NULL,
      y = sprintf("Residual (observed - predicted from TC line using %s)", xvar)
    ) +
    box_theme+
    
    
    geom_segment(
      aes(x = x_min2, xend = x_max2, y = y_line, yend = y_line),
      inherit.aes = FALSE,
      linewidth = 0.45,
      color = "black"
    ) +
    geom_text(
      aes(x = x_mid, y = y_text, label = p_label),
      inherit.aes = FALSE,
      size = 4.2,
      color = "black"
    ) +
    coord_cartesian(ylim = c(yrng[1], y_text + 0.03 * diff(yrng)))
  
  ggsave(file.path(out_dir, paste0(out_stem, ".pdf")), p_resid,
         width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(out_stem, ".png")), p_resid,
         width = 5.5, height = 4.5, dpi = 300)
  
  invisible(list(df_pred = df_pred, comp = comp_row))
}

# ---- Residuals panels (aligned to TC line) ----
res_chrono <- build_and_plot_residuals(
  df_in = chrono_all, xvar = "Age",
  title_txt = "Residuals from TC line using Chronological age",
  out_stem = "PLOT_residuals_CHRONO_linearRegression"
)

res_unf <- build_and_plot_residuals(
  df_in = unf_all, xvar = "PredictedAge",
  title_txt = "Residuals from TC line using UNFILTERED Predicted age",
  out_stem = "PLOT_residuals_UNFILTERED_linearRegression"
)

res_dsf <- build_and_plot_residuals(
  df_in = dsf_all, xvar = "PredictedAge",
  title_txt = "Residuals from TC line using DS-FILTERED Predicted age",
  out_stem = "PLOT_residuals_DSFILTERED_linearRegression"
)

# ---- Add BH-FDR across the three residual comparisons and write consolidated CSV ----
res_rows <- bind_rows(
  if (!is.null(res_chrono)) mutate(res_chrono$comp, panel = "CHRONO") else NULL,
  if (!is.null(res_unf))    mutate(res_unf$comp,    panel = "UNFILTERED") else NULL,
  if (!is.null(res_dsf))    mutate(res_dsf$comp,    panel = "DS-FILTERED") else NULL
)

if (!is.null(res_rows) && nrow(res_rows) > 0) {
  res_rows <- res_rows %>%
    mutate(q_bh = stats::p.adjust(wilcoxon_p, method = "BH"))
  write_csv(res_rows, file.path(out_dir, "RESIDUALS_group_comparisons_allPanels_rawP_and_BHq.csv"))
}

message("Wrote residual tables and plots to: ", out_dir)

######### two tables for my poster 2025 nov 08 #### =============================================================
suppressPackageStartupMessages({ library(readr); library(dplyr); library(stringr); library(tidyr) })

stopifnot(dir.exists(out_dir))

read_lm_pair <- function(stem){
  bind_rows(
    read_csv(file.path(out_dir, paste0(stem, "_TC.csv")), show_col_types = FALSE),
    read_csv(file.path(out_dir, paste0(stem, "_DS.csv")), show_col_types = FALSE)
  )
}

# --------------- LINEAR MODELS TABLE ---------------
lm_all <- bind_rows(
  read_lm_pair("lm_CHRONO_age_vs_T3")         %>% mutate(Predictor = "Chronological age"),
  read_lm_pair("lm_UNFILTERED_predAge_vs_T3") %>% mutate(Predictor = "Predicted age (UNFILTERED)"),
  read_lm_pair("lm_DSFILTERED_predAge_vs_T3") %>% mutate(Predictor = "Predicted age (DS-FILTERED)")
)

lm_tbl <- lm_all %>%
  transmute(
    Predictor, Group, n,
    slope, slope_lo = slope - 1.96 * slope_se, slope_hi = slope + 1.96 * slope_se,
    r2, rmse, resid_sd, resid_se,
    p = slope_p,
    q_bh = q_bh_slope
  ) %>%
  mutate(Group = factor(as.character(Group), levels = c("TC","DS"))) %>%
  arrange(
    match(Predictor, c("Chronological age","Predicted age (UNFILTERED)","Predicted age (DS-FILTERED)")),
    Group
  )

lm_tbl_pretty <- lm_tbl %>%
  mutate(
    across(c(slope, slope_lo, slope_hi), ~round(.x, 3)),
    across(c(r2), ~round(.x, 2)),
    across(c(rmse, resid_sd, resid_se), ~round(.x, 2)),
    p = signif(p, 3),
    q_bh = signif(q_bh, 3)
  )

write_csv(lm_tbl,         file.path(out_dir, "POSTER_linear_models_full.csv"))
write_csv(lm_tbl_pretty,  file.path(out_dir, "POSTER_linear_models_pretty.csv"))

# --------------- RESIDUAL COMPARISONS TABLE ---------------
res_comp <- read_csv(
  file.path(out_dir, "RESIDUALS_group_comparisons_allPanels_rawP_and_BHq.csv"),
  show_col_types = FALSE
)

panel_map <- c("CHRONO"="Chronological age",
               "UNFILTERED"="Predicted age (UNFILTERED)",
               "DS-FILTERED"="Predicted age (DS-FILTERED)")

res_tbl <- res_comp %>%
  transmute(
    Predictor = recode(panel, !!!panel_map),
    HL_log2_diff = HL_median_diff,     # DS − TC (log2)
    HL_95CI_lo   = HL_conf_low,
    HL_95CI_hi   = HL_conf_high,
    Fold_change  = 2^(HL_median_diff), # DS / TC (fold)
    p = wilcoxon_p,
    q_bh = q_bh
  ) %>%
  arrange(match(Predictor, c("Chronological age","Predicted age (UNFILTERED)","Predicted age (DS-FILTERED)")))

res_tbl_pretty <- res_tbl %>%
  mutate(
    across(c(HL_log2_diff, HL_95CI_lo, HL_95CI_hi), ~round(.x, 2)),
    Fold_change = round(Fold_change, 2),
    p = signif(p, 3),
    q_bh = signif(q_bh, 3)
  )

write_csv(res_tbl,        file.path(out_dir, "POSTER_residuals_full.csv"))
write_csv(res_tbl_pretty, file.path(out_dir, "POSTER_residuals_pretty.csv"))


# ============================================================
# APPEND: Chronological age + sex vs T3 Ab titre (side-by-side vs Age-only)
# - Fits within Group (TC, DS): log2_titre ~ Age + sex
# - Uses Option B residuals: TC-calibrated model (Age + sex) applied to ALL
# - Writes: stats tables + residual tables + residual plot
# - Filenames end with _SEXADJ
# ============================================================

# ---- Pull sex from matrices$design and join onto chrono_all (key = sampleName) ----
sex_tbl <- get("matrices", envir = e)$design %>%
  mutate(across(where(is.character), trimws)) %>%
  transmute(
    sampleName = as.character(sampleName),
    sex = tolower(as.character(sex))
  ) %>%
  dplyr::filter(sex %in% c("female","male")) %>%
  distinct(sampleName, .keep_all = TRUE)

chrono_sex <- chrono_all %>%
  left_join(sex_tbl, by = "sampleName") %>%
  dplyr::filter(sex %in% c("female","male")) %>%
  mutate(sex = factor(sex, levels = c("female","male")))

# Fair comparison: force BOTH models to use identical rows (complete cases incl sex)
chrono_sex_cc <- chrono_sex %>%
  dplyr::filter(complete.cases(Age, log2_titre, sex))

# ---- Fitters (within Group) ----
fit_lm_by_group_formula <- function(df, fml, model_tag) {
  df %>%
    dplyr::filter(Group %in% c("TC","DS")) %>%
    dplyr::group_by(Group) %>%
    dplyr::group_modify(~{
      d <- .x %>% dplyr::filter(complete.cases(model.matrix(fml, data = .x), log2_titre))
      n <- nrow(d)
      if (n < 3) {
        return(tibble(
          n = n, model = model_tag,
          r2 = NA_real_, adj_r2 = NA_real_, rmse = NA_real_,
          resid_sd = NA_real_, resid_se = NA_real_,
          f_stat = NA_real_, f_p = NA_real_, aic = NA_real_, bic = NA_real_,
          term = NA_character_, estimate = NA_real_, std_error = NA_real_, statistic = NA_real_, p_value = NA_real_
        ))
      }
      fit <- stats::lm(fml, data = d)
      gl  <- broom::glance(fit)
      td  <- broom::tidy(fit)
      res <- stats::residuals(fit)
      td %>%
        transmute(
          n = n, model = model_tag,
          r2 = gl$r.squared, adj_r2 = gl$adj.r.squared,
          rmse = sqrt(mean(res^2)),
          resid_sd = stats::sd(res),
          resid_se = gl$sigma,
          f_stat = gl$statistic, f_p = gl$p.value, aic = gl$AIC, bic = gl$BIC,
          term,
          estimate,
          std_error = std.error,
          statistic,
          p_value = p.value
        )
    }) %>%
    dplyr::ungroup()
}

# Age-only on the SAME sample set as the sex-adjusted model
tab_chrono_cc_long <- fit_lm_by_group_formula(
  chrono_sex_cc,
  stats::reformulate("Age", response = "log2_titre"),
  "Chronological_CC_AgeOnly"
)

# Age + sex (sex-adjusted)
tab_chrono_sexadj_long <- fit_lm_by_group_formula(
  chrono_sex_cc,
  log2_titre ~ Age + sex,
  "Chronological_CC_AgePlusSex"
)

# ---- Convert long tidy tables into wide “one row per group per model” summary ----
summarize_lm_long <- function(tab_long) {
  # one row per Group x model
  base <- tab_long %>%
    distinct(Group, model, n, r2, adj_r2, rmse, resid_sd, resid_se, f_stat, f_p, aic, bic)
  
  # pull coefficients
  coef_wide <- tab_long %>%
    dplyr::filter(!is.na(term)) %>%
    select(Group, model, term, estimate, std_error, statistic, p_value) %>%
    tidyr::pivot_wider(
      names_from  = term,
      values_from = c(estimate, std_error, statistic, p_value),
      names_glue  = "{term}__{.value}"
    )
  
  left_join(base, coef_wide, by = c("Group","model"))
}

tab_chrono_cc  <- summarize_lm_long(tab_chrono_cc_long)
tab_chrono_sa  <- summarize_lm_long(tab_chrono_sexadj_long)

# Add BH-FDR for Age p-values (and sex term p-values when present) within each model
add_bh <- function(tab, age_term = "Age", sex_term = "sexmale") {
  age_p_col <- paste0(age_term, "__p_value")
  sex_p_col <- paste0(sex_term, "__p_value")
  tab %>%
    mutate(
      p_age = .data[[age_p_col]],
      q_bh_age = ifelse(is.finite(p_age), p.adjust(p_age, method = "BH"), NA_real_),
      p_sex = if (sex_p_col %in% names(.)) .data[[sex_p_col]] else NA_real_,
      q_bh_sex = ifelse(is.finite(p_sex), p.adjust(p_sex, method = "BH"), NA_real_)
    )
}

tab_chrono_cc <- add_bh(tab_chrono_cc)
tab_chrono_sa <- add_bh(tab_chrono_sa)

# ---- Write out sex-adjusted stats tables (split like your existing pattern) ----
write_stats_split_wide <- function(tab, stem) {
  for (g in c("TC","DS")) {
    out <- tab %>% dplyr::filter(as.character(Group) == g)
    readr::write_csv(out, file.path(out_dir, paste0(stem, "_", g, ".csv")))
  }
}

write_stats_split_wide(tab_chrono_sa, "lm_CHRONO_age_SEXADJ_vs_T3")

# ---- Side-by-side comparison table (Age-only vs Age+sex) ----
# Keep the key fields you’re likely to want on a poster
extract_compare <- function(tab, label) {
  tab %>%
    transmute(
      Group,
      Model = label,
      n, r2, rmse,
      slope_age = Age__estimate,
      slope_age_se = Age__std_error,
      p_age = p_age,
      q_bh_age = q_bh_age,
      sex_eff_male = if ("sexmale__estimate" %in% names(.)) sexmale__estimate else NA_real_,
      sex_eff_male_se = if ("sexmale__std_error" %in% names(.)) sexmale__std_error else NA_real_,
      p_sex = p_sex,
      q_bh_sex = q_bh_sex
    )
}

compare_tbl <- bind_rows(
  extract_compare(tab_chrono_cc, "Age only (CC-matched)"),
  extract_compare(tab_chrono_sa, "Age + sex (CC-matched)")
) %>%
  mutate(Group = factor(as.character(Group), levels = c("TC","DS"))) %>%
  arrange(Group, match(Model, c("Age only (CC-matched)", "Age + sex (CC-matched)")))

compare_tbl_pretty <- compare_tbl %>%
  mutate(
    across(c(slope_age, slope_age_se, sex_eff_male, sex_eff_male_se), ~round(.x, 3)),
    across(c(r2, rmse), ~round(.x, 2)),
    across(c(p_age, q_bh_age, p_sex, q_bh_sex), ~signif(.x, 3))
  )

write_csv(compare_tbl,        file.path(out_dir, "CHRONO_vs_CHRONO_SEXADJ_SIDE_BY_SIDE_full.csv"))
write_csv(compare_tbl_pretty, file.path(out_dir, "CHRONO_vs_CHRONO_SEXADJ_SIDE_BY_SIDE_pretty.csv"))

# ---- Residuals (Option B): TC reference model log2_titre ~ Age + sex ----
build_and_plot_residuals_sexadj <- function(df_in, title_txt, out_stem) {
  
  df_in <- df_in %>%
    dplyr::filter(Group %in% c("TC","DS")) %>%
    mutate(
      Group = factor(as.character(Group), levels = c("TC","DS")),
      sex   = factor(as.character(sex), levels = c("female","male"))
    ) %>%
    dplyr::filter(complete.cases(Age, log2_titre, sex))
  
  # 1) Fit TC model (needs both sex levels in TC)
  df_tc <- df_in %>%
    dplyr::filter(Group == "TC") %>%
    dplyr::filter(complete.cases(Age, log2_titre, sex))
  
  n_tc <- nrow(df_tc)
  if (n_tc < 3) {
    warning(sprintf("Not enough TC samples to fit Age+sex residuals (n_TC=%d). Skipping.", n_tc))
    return(invisible(NULL))
  }
  if (length(unique(df_tc$sex)) < 2) {
    warning("TC has <2 sex levels; cannot fit log2_titre ~ Age + sex (contrasts). Skipping sex-adjusted residuals.")
    return(invisible(NULL))
  }
  
  fit_tc <- stats::lm(log2_titre ~ Age + sex, data = df_tc)
  
  # coefficient table + confint
  td <- broom::tidy(fit_tc)
  ci <- suppressWarnings(stats::confint(fit_tc))
  
  r2      <- summary(fit_tc)$r.squared
  rmse_tc <- sqrt(mean(stats::residuals(fit_tc)^2))
  
  # 2) Predict from TC model for ALL samples (uses their own sex)
  df_pred <- df_in %>%
    mutate(
      pred_tc_plane = stats::predict(fit_tc, newdata = df_in),
      residual      = log2_titre - pred_tc_plane
    )
  
  # 3) Per-group summary
  res_summ <- df_pred %>%
    group_by(Group) %>%
    summarise(
      n          = n(),
      mean       = mean(residual, na.rm = TRUE),
      sd         = stats::sd(residual, na.rm = TRUE),
      se_mean    = sd / sqrt(n),
      median     = stats::median(residual, na.rm = TRUE),
      iqr        = stats::IQR(residual, na.rm = TRUE),
      p_above0   = mean(residual >  0, na.rm = TRUE),
      p_below0   = mean(residual <  0, na.rm = TRUE),
      .groups = "drop"
    )
  
  # 4) DS vs TC Wilcoxon + HL median difference
  wilc <- tryCatch(
    stats::wilcox.test(residual ~ Group, data = df_pred,
                       conf.int = TRUE, conf.level = 0.95, exact = FALSE),
    error = function(e) NULL
  )
  
  ds  <- df_pred$residual[df_pred$Group == "DS"]
  tc  <- df_pred$residual[df_pred$Group == "TC"]
  cohens_d <- hedges_g <- NA_real_
  if (length(ds) > 1 && length(tc) > 1) {
    m1 <- mean(ds);  m2 <- mean(tc)
    s1 <- stats::sd(ds); s2 <- stats::sd(tc)
    n1 <- sum(!is.na(ds)); n2 <- sum(!is.na(tc))
    sp <- sqrt(((n1-1)*s1^2 + (n2-1)*s2^2) / (n1+n2-2))
    if (is.finite(sp) && sp > 0) {
      cohens_d <- (m1 - m2) / sp
      J <- 1 - 3/(4*(n1+n2)-9)
      hedges_g <- cohens_d * J
    }
  }
  
  comp_row <- tibble(
    xvar = "Age+sex",
    comparison     = "DS minus TC",
    wilcoxon_p     = ifelse(is.null(wilc), NA_real_, wilc$p.value),
    HL_median_diff = ifelse(is.null(wilc), NA_real_, unname(wilc$estimate)),
    HL_conf_low    = ifelse(is.null(wilc) || is.null(wilc$conf.int), NA_real_, wilc$conf.int[1]),
    HL_conf_high   = ifelse(is.null(wilc) || is.null(wilc$conf.int), NA_real_, wilc$conf.int[2]),
    cohens_d       = cohens_d,
    hedges_g       = hedges_g
  )
  
  # 5) Write per-subject residuals and fit stats
  write_csv(df_pred %>% arrange(Group, sampleName),
            file.path(out_dir, paste0(out_stem, "_perSubject.csv")))
  
  # Fit stats table (store Age and sexmale terms if present)
  get_term <- function(term_name, field) {
    v <- td %>% dplyr::filter(term == term_name) %>% pull(.data[[field]])
    if (length(v) == 0) return(NA_real_)
    as.numeric(v[1])
  }
  
  fit_tab <- tibble(
    model      = "TC_plane(log2_titre ~ Age + sex) [aligned]",
    n_TC       = n_tc,
    r_squared  = r2,
    rmse       = rmse_tc,
    intercept  = get_term("(Intercept)", "estimate"),
    int_lo     = if ("(Intercept)" %in% rownames(ci)) unname(ci["(Intercept)", 1]) else NA_real_,
    int_hi     = if ("(Intercept)" %in% rownames(ci)) unname(ci["(Intercept)", 2]) else NA_real_,
    slope_Age  = get_term("Age", "estimate"),
    age_lo     = if ("Age" %in% rownames(ci)) unname(ci["Age", 1]) else NA_real_,
    age_hi     = if ("Age" %in% rownames(ci)) unname(ci["Age", 2]) else NA_real_,
    sexmale    = get_term("sexmale", "estimate"),
    sex_lo     = if ("sexmale" %in% rownames(ci)) unname(ci["sexmale", 1]) else NA_real_,
    sex_hi     = if ("sexmale" %in% rownames(ci)) unname(ci["sexmale", 2]) else NA_real_
  )
  write_csv(fit_tab, file.path(out_dir, paste0(out_stem, "_TCplane_fit_stats.csv")))
  
  # 6) Save summaries and comparison
  write_csv(res_summ, file.path(out_dir, paste0(out_stem, "_summary_by_group.csv")))
  write_csv(comp_row, file.path(out_dir, paste0(out_stem, "_group_comparison_rawP.csv")))
  
  # 7) Plot residuals (same aesthetics) + p-bar + dashed y=0
  dodge_w  <- 0.70
  box_w    <- 0.50
  inset    <- 0.04
  jitter_w <- (box_w / 2) - inset
  
  set.seed(1)
  
  p_label <- if (is.null(wilc) || !is.finite(wilc$p.value)) {
    "p = NA"
  } else {
    paste0("p = ", formatC(wilc$p.value, format = "g", digits = 2))
  }
  
  yrng   <- range(df_pred$residual, na.rm = TRUE)
  y_line <- yrng[2] + 0.10 * diff(yrng)
  y_text <- y_line + 0.04 * diff(yrng)
  
  x_min2 <- 1 + inset
  x_max2 <- 2 - inset
  x_mid  <- (x_min2 + x_max2) / 2
  
  p_resid <- ggplot(df_pred, aes(x = Group, y = residual)) +
    geom_point(
      aes(color = Group),
      shape = 16,
      size  = pt_size_box,
      alpha = 1,
      position = position_jitter(width = jitter_w, height = 0)
    ) +
    geom_boxplot(
      color = "black",
      fill  = NA,
      outlier.shape = NA,
      width = box_w,
      linewidth = 0.55
    ) +
    scale_color_manual(values = pal_grp, guide = "none") +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
    labs(
      title = title_txt,
      x = NULL,
      y = "Residual (observed - predicted from TC plane using Age + sex)"
    ) +
    box_theme +
    geom_segment(
      aes(x = x_min2, xend = x_max2, y = y_line, yend = y_line),
      inherit.aes = FALSE,
      linewidth = 0.45,
      color = "black"
    ) +
    geom_text(
      aes(x = x_mid, y = y_text, label = p_label),
      inherit.aes = FALSE,
      size = 4.2,
      color = "black"
    ) +
    coord_cartesian(ylim = c(yrng[1], y_text + 0.03 * diff(yrng)))
  
  ggsave(file.path(out_dir, paste0(out_stem, ".pdf")), p_resid,
         width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(out_stem, ".png")), p_resid,
         width = 5.5, height = 4.5, dpi = 300)
  
  invisible(list(df_pred = df_pred, comp = comp_row))
}

# ---- Run sex-adjusted chrono residual panel ----
res_chrono_sexadj <- build_and_plot_residuals_sexadj(
  df_in = chrono_sex_cc,
  title_txt = "Residuals from TC plane using Chronological age + sex",
  out_stem = "PLOT_residuals_CHRONO_linearRegression_SEXADJ"
)

# ---- Optional: a tiny comparison CSV of DS-vs-TC residual shifts (Age-only vs Age+sex) ----
res_comp_two <- bind_rows(
  if (!is.null(res_chrono)) tibble(panel = "CHRONO_AgeOnly", res_chrono$comp) else NULL,
  if (!is.null(res_chrono_sexadj)) tibble(panel = "CHRONO_AgePlusSex", res_chrono_sexadj$comp) else NULL
)

if (!is.null(res_comp_two) && nrow(res_comp_two) > 0) {
  res_comp_two <- res_comp_two %>%
    mutate(q_bh = stats::p.adjust(wilcoxon_p, method = "BH"))
  write_csv(res_comp_two, file.path(out_dir, "RESIDUALS_CHRONO_AgeOnly_vs_AgePlusSex_rawP_and_BHq.csv"))
}

message("Wrote chrono+sex regression + residual outputs to: ", out_dir)


# ---- Print age ranges by cohort (TC vs DS) ----
# expects you already have chrono_all (or chrono_sex) in memory

suppressPackageStartupMessages({ library(dplyr) })

age_ranges <- chrono_all %>%
  mutate(Group = factor(as.character(Group), levels = c("TC","DS"))) %>%
  group_by(Group) %>%
  summarise(
    n     = sum(is.finite(Age)),
    min   = min(Age, na.rm = TRUE),
    q1    = quantile(Age, 0.25, na.rm = TRUE),
    median= median(Age, na.rm = TRUE),
    mean  = mean(Age, na.rm = TRUE),
    q3    = quantile(Age, 0.75, na.rm = TRUE),
    max   = max(Age, na.rm = TRUE),
    .groups = "drop"
  )

print(age_ranges)

