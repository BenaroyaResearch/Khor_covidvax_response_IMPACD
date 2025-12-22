# ===== Predicted ages (UNFILTERED and DS-FILTERED) vs T3 Ab titre (proper T3 mapping via khorLabId) =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr); library(ggplot2); library(broom)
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

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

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
  filter(timePoint == "T3") %>%
  select(testId_T3 = testId) %>%
  distinct()

map_tbl <- read_csv(map_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId, sampleName, timePoints, khorLabId) %>%
  filter(timePoints == "T3") %>%
  rename(testId_T3 = testId) %>%
  distinct()

# Keep only rows whose testId_T3 is actually in the T3 whitelist
map_T3 <- map_tbl %>%
  semi_join(timepoints, by = "testId_T3") %>%
  select(khorLabId, testId_T3) %>%
  distinct()

# Sanity: each khorLabId must map to at most one T3 testId
dup_khor <- map_T3 %>% count(khorLabId) %>% filter(n > 1)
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
  filter(!is.na(Covid_ab_in_plasma)) %>%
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
    left_join(design, by = c("sampleName","Group")) %>%     # adds khorLabId (and double-checks Group)
    filter(!is.na(khorLabId)) %>%
    left_join(titre_by_khor, by = "khorLabId") %>%
    filter(is.finite(log2_titre)) %>%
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
  filter(!is.na(khorLabId)) %>%
  left_join(titre_by_khor, by = "khorLabId") %>%
  filter(is.finite(Age), is.finite(log2_titre))

# -------------------- LINEAR MODELS (within Group) --------------------
fit_lm_by_group <- function(df, xvar, model_tag) {
  df %>%
    dplyr::filter(Group %in% c("TC","DS")) %>%
    dplyr::group_by(Group) %>%
    dplyr::group_modify(~{
      d <- .x %>% dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre))
      n <- nrow(d)
      if (n < 3) {
        return(tibble::tibble(
          n = n, variable = xvar, model = model_tag,
          r2 = NA_real_, adj_r2 = NA_real_, rmse = NA_real_,
          resid_sd = NA_real_, resid_se = NA_real_,
          f_stat = NA_real_, f_p = NA_real_, aic = NA_real_, bic = NA_real_,
          intercept = NA_real_, intercept_se = NA_real_, intercept_t = NA_real_, intercept_p = NA_real_,
          slope = NA_real_, slope_se = NA_real_, slope_t = NA_real_, slope_p = NA_real_
        ))
      }
      #fit <- stats::lm(log2_titre ~ d[[xvar]], data = d)
      fit <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = d)
      gl <- broom::glance(fit)
      td <- broom::tidy(fit)
      b0 <- td %>% dplyr::filter(term == "(Intercept)")
      b1 <- td %>% dplyr::filter(term != "(Intercept)")
      res <- stats::residuals(fit)
      tibble::tibble(
        n = n,
        variable = xvar, model = model_tag,
        r2 = gl$r.squared, adj_r2 = gl$adj.r.squared,
        rmse = sqrt(mean(res^2)),                  # training RMSE
        resid_sd = stats::sd(res),                 # SD of residuals
        resid_se = gl$sigma,                       # residual standard error (df-corrected)
        f_stat = gl$statistic, f_p = gl$p.value, aic = gl$AIC, bic = gl$BIC,
        intercept = b0$estimate, intercept_se = b0$std.error, intercept_t = b0$statistic, intercept_p = b0$p.value,
        slope     = b1$estimate, slope_se     = b1$std.error, slope_t     = b1$statistic, slope_p     = b1$p.value
      )
    }) %>%
    dplyr::ungroup()
}


tab_unf_pred <- fit_lm_by_group(unf_all, "PredictedAge", "UNFILTERED")
tab_dsf_pred <- fit_lm_by_group(dsf_all, "PredictedAge", "DS-FILTERED")
tab_chrono   <- fit_lm_by_group(chrono_all, "Age",         "Chronological")

# -------------------- ADD FDR (BH) --------------------
# By default I control FDR across all six slope tests shown together.
all_tabs <- bind_rows(
  tab_unf_pred %>% mutate(block = "UNFILTERED"),
  tab_dsf_pred %>% mutate(block = "DS-FILTERED"),
  tab_chrono   %>% mutate(block = "Chronological")
)

all_tabs <- all_tabs %>%
  mutate(p_raw_slope = slope_p,
         q_bh_slope = ifelse(is.finite(p_raw_slope), p.adjust(p_raw_slope, method = "BH"), NA_real_))

# split back to the three tables (with q included)
tab_unf_pred <- all_tabs %>% filter(block == "UNFILTERED")   %>% select(-block)
tab_dsf_pred <- all_tabs %>% filter(block == "DS-FILTERED")  %>% select(-block)
tab_chrono   <- all_tabs %>% filter(block == "Chronological")%>% select(-block)

# -------------------- WRITE TABLES (now include q) --------------------
write_stats_split <- function(tab, stem) {
  for (g in c("TC","DS")) {
    out <- tab %>% filter(Group == g)
    readr::write_csv(out, file.path(out_dir, paste0(stem, "_", g, ".csv")))
  }
}
write_stats_split(tab_unf_pred, "lm_UNFILTERED_predAge_vs_T3")
write_stats_split(tab_dsf_pred, "lm_DSFILTERED_predAge_vs_T3")
write_stats_split(tab_chrono,   "lm_CHRONO_age_vs_T3")

# -------------------- PLOTTING (R^2, RMSE, p, FDR q in subtitle) --------------------

# --- safe formatters (scalarize + clamp) ---
.scalar_num <- function(x) suppressWarnings(as.numeric(x[1]))
.clamp01    <- function(z) max(0, min(1, z))

fmt_num <- function(x, digits = 2) {
  v <- .scalar_num(x)
  if (is.na(v)) return("NA")
  sprintf(paste0("%.", digits, "f"), v)
}

fmt_pval <- function(x) {
  v <- .scalar_num(x)
  if (is.na(v)) return("NA")
  v <- max(0, min(1, v))             # keep in [0,1]
  if (v < 1e-4) return(formatC(v, format = "e", digits = 2))
  sprintf("%.3f", v)
}

subtitle_from_tabs <- function(tc_row, ds_row) {
  # pull scalars safely
  r2_tc  <- .clamp01(.scalar_num(tc_row$r2))
  r2_ds  <- .clamp01(.scalar_num(ds_row$r2))
  rmse_tc<- .scalar_num(tc_row$rmse)
  rmse_ds<- .scalar_num(ds_row$rmse)
  p_tc   <- .scalar_num(tc_row$slope_p)
  p_ds   <- .scalar_num(ds_row$slope_p)
  
  sprintf(
    "Linear regression within groups | TC: R^2=%s, RMSE=%s, p=%s    DS: R^2=%s, RMSE=%s, p=%s",
    fmt_num(r2_tc), fmt_num(rmse_tc), fmt_pval(p_tc) %||% 0L,
    fmt_num(r2_ds), fmt_num(rmse_ds), fmt_pval(p_ds)%||% 0L
  )
}

plot_scatter <- function(df, xvar, title_txt, subt, stem) {
  p <- ggplot(df %>% filter(Group %in% c("TC","DS"))) +
    # Points: red/blue fill by Group, thin black outline
    geom_point(aes(x = .data[[xvar]], y = log2_titre, fill = Group),
               shape = 21, size = 3, alpha = 0.9, color = "black", stroke = 0.35) +
    # Regression lines: keep group-colored lines, but don't add a second legend
    geom_smooth(aes(x = .data[[xvar]], y = log2_titre, color = Group),
                method = "lm", se = TRUE, linewidth = 0.7, show.legend = FALSE) +
    # Scales: one legend driven by fill; keep your palette
    scale_fill_manual(values = pal_grp, name = NULL) +
    scale_color_manual(values = pal_grp, guide = "none") +
    labs(title = title_txt, subtitle = subt,
         x = if (xvar == "Age") "Chronological age (years)" else "Predicted age (years)",
         y = "T3 Ab titre (log2)") +
    theme_classic(base_size = 12) +
    theme(
      plot.title.position = "plot",
      legend.position = "right",
      # Remove gray shading on legend background & keys
      legend.background = element_blank(),
      legend.key = element_rect(fill = NA, color = NA),
      # Typography tweaks
      plot.subtitle = element_text(size = 9),
      axis.title   = element_text(size = 14),
      axis.text    = element_text(size = 13)
    ) +
    # Ensure legend points show the black outline in the key
    guides(fill = guide_legend(override.aes = list(shape = 21, color = "black", stroke = 0.35)))
  
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = 7.6, height = 5.6, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = 7.6, height = 5.6, dpi = 300)
}


# Build subtitles from the updated tables (with q)
tc1 <- tab_unf_pred %>% filter(Group == "TC")
ds1 <- tab_unf_pred %>% filter(Group == "DS")
plot_scatter(unf_all, "PredictedAge",
             "UNFILTERED model: Predicted age vs T3 Ab titre (log2)",
             subtitle_from_tabs(tc1, ds1),
             "PLOT_UNFILTERED_predAge_vs_T3")

tc2 <- tab_dsf_pred %>% filter(Group == "TC")
ds2 <- tab_dsf_pred %>% filter(Group == "DS")
plot_scatter(dsf_all, "PredictedAge",
             "DS-FILTERED model: Predicted age vs T3 Ab titre (log2)",
             subtitle_from_tabs(tc2, ds2),
             "PLOT_DSFILTERED_predAge_vs_T3")

tc3 <- tab_chrono %>% filter(Group == "TC")
ds3 <- tab_chrono %>% filter(Group == "DS")
plot_scatter(chrono_all, "Age",
             "Chronological age vs T3 Ab titre (log2)",
             subtitle_from_tabs(tc3, ds3),
             "PLOT_CHRONO_age_vs_T3")

message("Wrote tables and plots to: ", out_dir)

# ---------- Residuals (aligned to TC line) ----------

build_and_plot_residuals <- function(df_in, xvar, title_txt, out_stem) {
  # 1) Fit TC line
  df_tc <- df_in %>% dplyr::filter(Group == "TC") %>%
    dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre))
  n_tc <- nrow(df_tc)
  if (n_tc < 3) {
    warning(sprintf("Not enough TC samples to fit %s residuals (n_TC=%d). Skipping.", xvar, n_tc))
    return(invisible(NULL))
  }
  
  # --- FIX: use reformulate so the variable name is captured properly ---
  fit_tc <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = df_tc)
  
  coefs  <- stats::coef(fit_tc)
  b0 <- unname(coefs[1]); b1 <- unname(coefs[2])
  
  ci <- suppressWarnings(stats::confint(fit_tc))
  # --- FIX: pull the slope CI by rowname == xvar (not numeric index) ---
  ci_b0 <- unname(ci["(Intercept)", ])
  ci_b1 <- unname(ci[xvar, ])
  r2      <- summary(fit_tc)$r.squared
  rmse_tc <- sqrt(mean(stats::residuals(fit_tc)^2))
  
  # 2) Compute aligned residuals for ALL samples vs the TC line
  df_pred <- df_in %>%
    dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre)) %>%
    dplyr::mutate(
      pred_tc_line = b0 + b1 * .data[[xvar]],
      residual     = log2_titre - pred_tc_line
    )
  
  # 3) Per-group summary
  res_summ <- df_pred %>%
    dplyr::group_by(Group) %>%
    dplyr::summarise(
      n          = dplyr::n(),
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
  wilc <- tryCatch(stats::wilcox.test(residual ~ Group, data = df_pred,
                                      conf.int = TRUE, conf.level = 0.95, exact = FALSE),
                   error = function(e) NULL)
  ds  <- df_pred$residual[df_pred$Group=="DS"]
  tc  <- df_pred$residual[df_pred$Group=="TC"]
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
  
  comp_row <- tibble::tibble(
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
  readr::write_csv(df_pred %>% dplyr::arrange(Group, sampleName),
                   file.path(out_dir, paste0(out_stem, "_perSubject.csv")))
  
  fit_tab <- tibble::tibble(
    model      = sprintf("TC_line(log2_titre ~ %s) [aligned]", xvar),
    n_TC       = n_tc,
    slope      = b1,  slope_lo = ci_b1[1], slope_hi = ci_b1[2],
    intercept  = b0,  int_lo   = ci_b0[1], int_hi   = ci_b0[2],
    r_squared  = r2,  rmse     = rmse_tc
  )
  readr::write_csv(fit_tab, file.path(out_dir, paste0(out_stem, "_TCline_fit_stats.csv")))
  
  # 6) Save residual summaries and comparison
  readr::write_csv(res_summ, file.path(out_dir, paste0(out_stem, "_summary_by_group.csv")))
  readr::write_csv(comp_row, file.path(out_dir, paste0(out_stem, "_group_comparison_rawP.csv")))
  
  # 7) Subtitle
  fmt_p <- function(x) { if (is.na(x)) "NA" else if (x < 1e-4) formatC(x, format = "e", digits = 2) else sprintf("%.3f", x) }
  wilc_p <- if (is.null(wilc)) NA_real_ else wilc$p.value
  diff_med <- ifelse(is.null(wilc), NA_real_, comp_row$HL_median_diff)
  subt <- sprintf("Mann–Whitney p = %s; median(DS) − median(TC) = %s",
                  fmt_p(wilc_p),
                  ifelse(is.na(diff_med), "NA", sprintf("%.2f", diff_med)))
  
  # 8) Plot (points with thin black outlines, same typography tweaks)
  p_resid <- ggplot(df_pred, aes(Group, residual, fill = Group)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
    geom_boxplot(width = 0.55, color = "black", alpha= 0.7,outlier.shape = NA, linewidth = 0.6) +
    geom_point(position = position_jitter(width = 0.10),
               size = 3, shape = 21, stroke = 0.35,
               alpha = 0.85, color = "black") +
    scale_fill_manual(values = pal_grp, guide = "none") +
    labs(title = title_txt, subtitle = subt, x = NULL,
         y = sprintf("Residual (observed - predicted from %s)", xvar)) +
    theme_classic(base_size = 12) +
    theme(
      plot.title.position = "plot",
      legend.background = element_blank(),
      legend.key = element_rect(fill = NA, color = NA),
      plot.subtitle = element_text(size = 10),
      axis.title   = element_text(size = 12),
      axis.text    = element_text(size = 13)
    )
  
  ggplot2::ggsave(file.path(out_dir, paste0(out_stem, ".pdf")), p_resid,
                  width = 6.4, height = 5.2, device = cairo_pdf)
  ggplot2::ggsave(file.path(out_dir, paste0(out_stem, ".png")), p_resid,
                  width = 6.4, height = 5.2, dpi = 300)
  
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
res_rows <- dplyr::bind_rows(
  if (!is.null(res_chrono)) dplyr::mutate(res_chrono$comp, panel = "CHRONO") else NULL,
  if (!is.null(res_unf))    dplyr::mutate(res_unf$comp,    panel = "UNFILTERED") else NULL,
  if (!is.null(res_dsf))    dplyr::mutate(res_dsf$comp,    panel = "DS-FILTERED") else NULL
)

if (!is.null(res_rows) && nrow(res_rows) > 0) {
  res_rows <- res_rows %>%
    dplyr::mutate(q_bh = stats::p.adjust(wilcoxon_p, method = "BH"))
  readr::write_csv(res_rows, file.path(out_dir, "RESIDUALS_group_comparisons_allPanels_rawP_and_BHq.csv"))
}

######### two tables for my poster 2025 nov 08 #### =============================================================
#================================================================================================================

suppressPackageStartupMessages({ library(readr); library(dplyr); library(stringr); library(tidyr) })

# --------------- paths ---------------
# Use your existing out_dir variable
stopifnot(dir.exists(out_dir))

# Helper to read a pair (TC/DS) for a model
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

# compute 95% CI for slope from SE (Wald)
lm_tbl <- lm_all %>%
  transmute(
    Predictor, Group, n,
    slope, slope_lo = slope - 1.96 * slope_se, slope_hi = slope + 1.96 * slope_se,
    r2, rmse, resid_sd, resid_se,
    p = slope_p,
    q_bh = q_bh_slope
  ) %>%
  arrange(match(Predictor, c("Chronological age","Predicted age (UNFILTERED)","Predicted age (DS-FILTERED)")),
          factor(Group, levels = c("TC","DS")))

# nicify numbers for poster (keep full-precision in CSV; rounded copy for quick view)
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
res_comp <- read_csv(file.path(out_dir, "RESIDUALS_group_comparisons_allPanels_rawP_and_BHq.csv"),
                     show_col_types = FALSE)

# Map panel names to human labels, compute fold-change from log2 diff
panel_map <- c("CHRONO"="Chronological age",
               "UNFILTERED"="Predicted age (UNFILTERED)",
               "DS-FILTERED"="Predicted age (DS-FILTERED)")

res_tbl <- res_comp %>%
  transmute(
    Predictor = recode(panel, !!!panel_map),
    HL_log2_diff = HL_median_diff,                          # DS − TC (log2)
    HL_95CI_lo   = HL_conf_low,
    HL_95CI_hi   = HL_conf_high,
    Fold_change  = 2^(HL_median_diff),                      # DS / TC (fold)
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
