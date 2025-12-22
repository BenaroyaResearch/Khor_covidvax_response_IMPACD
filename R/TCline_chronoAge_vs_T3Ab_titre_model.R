# ===== TC chronological-age line as a predictive baseline for T3 Ab titre =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(stringr)
})

# -------------------- INPUTS --------------------
rdata_design <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/Bcells.Rdata"  # matrices$design
tp_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/timePoints.csv"     # testId,timePoint
map_fp       <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/testId_sampleName_timePoints_khorLabId.csv" # testId,sampleName,timePoints,khorLabId
ab_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"       # testId,Covid_ab_in_plasma

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_Titre_TCline"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# -------------------- LOAD DESIGN & MAP TO T3 --------------------
e <- new.env(parent = emptyenv()); load(rdata_design, envir = e)
design <- get("matrices", envir = e)$design %>%
  mutate(across(where(is.character), trimws)) %>%
  transmute(
    sampleName  = as.character(sampleName),
    khorLabId   = as.character(khorLabId),
    Age         = suppressWarnings(as.numeric(ageAtDraw)),
    Group       = case_when(
      patientType == "Control" ~ "TC",
      patientType == "Down Syndrome" ~ "DS",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Group)) %>%
  distinct(sampleName, .keep_all = TRUE)

# T3 whitelist (by testId)
t3_ids <- read_csv(tp_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  filter(timePoint == "T3") %>%
  transmute(testId_T3 = testId) %>%
  distinct()

# khorLabId -> T3 testId via mapping CSV (restrict to T3 and whitelist)
map_T3 <- read_csv(map_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  filter(timePoints == "T3") %>%
  transmute(khorLabId = as.character(khorLabId), testId_T3 = testId) %>%
  inner_join(t3_ids, by = "testId_T3") %>%
  distinct()

# each khorLabId must map to at most one T3 testId
dup_k <- map_T3 %>% count(khorLabId) %>% filter(n > 1)
if (nrow(dup_k) > 0) {
  stop(sprintf("Multiple T3 testIds for these khorLabId values (first 10): %s",
               paste(head(dup_k$khorLabId, 10), collapse = ", ")))
}

# T3 Ab titres (keep only T3 testIds)
t3_titre <- read_csv(ab_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  transmute(testId_T3 = testId, Covid_ab_in_plasma = as.numeric(Covid_ab_in_plasma)) %>%
  inner_join(t3_ids, by = "testId_T3") %>%
  distinct()

# Final T3 titre by khorLabId
titre_by_khor <- map_T3 %>%
  left_join(t3_titre, by = "testId_T3") %>%
  filter(is.finite(Covid_ab_in_plasma)) %>%
  mutate(log2_titre = log2(Covid_ab_in_plasma)) %>%
  select(khorLabId, log2_titre)

# -------------------- BUILD ANALYSIS DF --------------------
df <- design %>%
  left_join(titre_by_khor, by = "khorLabId") %>%
  filter(is.finite(Age), is.finite(log2_titre), Group %in% c("TC","DS")) %>%
  select(sampleName, Group, Age, log2_titre, khorLabId)

# ==================== COHORT AUDIT AND ENFORCED MATCHING ====================
# Place this block right after df is constructed and before any modeling/plots.

# 0) Helpers and paths (same as earlier run)
pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

unf_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/controls_PC1_Age_ControlAge_DiffAge.csv"
unf_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/ds_PC1_Age_ControlAge_DiffAge.csv"
dsf_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/controls_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"
dsf_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"

read_pred <- function(fp) suppressMessages(readr::read_csv(fp, show_col_types = FALSE)) %>%
  dplyr::mutate(sampleName = trimws(as.character(sampleName)),
                Age = suppressWarnings(as.numeric(Age)))

# 1) Baseline cohort (used by earlier plots): donors appearing in ANY prediction export
pred_union <- dplyr::bind_rows(
  read_pred(unf_tc_fp) %>% dplyr::mutate(Group = "TC"),
  read_pred(unf_ds_fp) %>% dplyr::mutate(Group = "DS"),
  read_pred(dsf_tc_fp) %>% dplyr::mutate(Group = "TC"),
  read_pred(dsf_ds_fp) %>% dplyr::mutate(Group = "DS")
) %>%
  dplyr::distinct(sampleName, Group)

baseline_cohort <- pred_union %>%
  dplyr::inner_join(design %>% dplyr::select(sampleName, Group, khorLabId),
                    by = c("sampleName","Group")) %>%
  dplyr::filter(!is.na(khorLabId)) %>%
  dplyr::distinct(khorLabId, Group)

# 2) Current cohort from the TC-line pipeline (before dedup)
current_cohort <- df %>%
  dplyr::distinct(khorLabId, Group)

# 3) Who differs? (per group)
diff_tbl <- dplyr::full_join(baseline_cohort %>% dplyr::mutate(in_baseline = TRUE),
                             current_cohort  %>% dplyr::mutate(in_current  = TRUE),
                             by = c("khorLabId","Group")) %>%
  dplyr::mutate(in_baseline = !is.na(in_baseline),
                in_current  = !is.na(in_current))

# 4) Build reason flags for every donor (objective provenance)
#    - in_pred_exports: ever present in prediction exports (via sampleName)
#    - in_design: present in matrices$design with matching Group
#    - has_T3_map: khorLabId → T3 testId mapping exists (map_T3)
#    - has_T3_titre: a T3 testId has a non-missing titre (titre_by_khor)
#    - in_df_current: made it into df (design+T3 join filter)
#    - dup_T3_map: khorLabId appeared >1 time in map_T3 (should be 0 here)
#    - dup_design_names: multiple sampleName rows for the same khorLabId in design

# keys for joins
pred_with_khor <- pred_union %>%
  dplyr::inner_join(design %>% dplyr::select(sampleName, Group, khorLabId),
                    by = c("sampleName","Group")) %>%
  dplyr::distinct(khorLabId, Group)

map_counts <- map_T3 %>% dplyr::count(khorLabId, name = "n_T3_ids")

design_counts <- design %>% dplyr::count(khorLabId, Group, name = "n_design_rows")

audit_all <- diff_tbl %>%
  dplyr::left_join(pred_with_khor %>% dplyr::mutate(in_pred_exports = TRUE),
                   by = c("khorLabId","Group")) %>%
  dplyr::left_join(design %>% dplyr::distinct(khorLabId, Group) %>% dplyr::mutate(in_design = TRUE),
                   by = c("khorLabId","Group")) %>%
  dplyr::left_join(map_counts, by = "khorLabId") %>%
  dplyr::left_join(titre_by_khor %>% dplyr::mutate(has_T3_titre = TRUE) %>% dplyr::select(khorLabId, has_T3_titre),
                   by = "khorLabId") %>%
  dplyr::left_join(design_counts, by = c("khorLabId","Group")) %>%
  dplyr::left_join(df %>% dplyr::distinct(khorLabId, Group) %>%
                     dplyr::mutate(in_df_current = TRUE),
                   by = c("khorLabId","Group")) %>%
  dplyr::mutate(
    in_pred_exports = !is.na(in_pred_exports),
    in_design       = !is.na(in_design),
    has_T3_map      = !is.na(n_T3_ids) & n_T3_ids >= 1,
    dup_T3_map      = !is.na(n_T3_ids) & n_T3_ids > 1,
    has_T3_titre    = !is.na(has_T3_titre),
    dup_design_names= !is.na(n_design_rows) & n_design_rows > 1,
    in_df_current   = !is.na(in_df_current)
  )

# 5) Write explicit rosters and the audit matrix
readr::write_csv(baseline_cohort %>% dplyr::arrange(Group, khorLabId),
                 file.path(out_dir, "COHORT_baseline_from_prediction_exports.csv"))
readr::write_csv(current_cohort  %>% dplyr::arrange(Group, khorLabId),
                 file.path(out_dir, "COHORT_current_from_design_T3.csv"))
readr::write_csv(audit_all %>% dplyr::arrange(Group, dplyr::desc(in_baseline), dplyr::desc(in_current), khorLabId),
                 file.path(out_dir, "AUDIT_cohort_differences_and_reasons.csv"))

# 6) ENFORCE exact match to earlier plot: keep only donors in the baseline cohort
df <- df %>%
  dplyr::inner_join(baseline_cohort, by = c("khorLabId","Group"))

# From here on, proceed exactly as before (dedup to one row per khorLabId, TC fit, plots, etc.)

# # -------------------- FIT TC-ONLY MODEL --------------------
# tc_df <- df %>% filter(Group == "TC")
# if (nrow(tc_df) < 3) stop("Not enough TC samples with T3 titres to fit the model.")
# 
# fit_tc <- lm(log2_titre ~ Age, data = tc_df)
# co <- coef(fit_tc); b0 <- unname(co[["(Intercept)"]]); b1 <- unname(co[["Age"]])
# 
# # Predictions for everyone using the TC line
# df <- df %>%
#   mutate(
#     pred_tc_line = b0 + b1 * Age,
#     residual     = log2_titre - pred_tc_line
#   )
# 
# # -------------------- WRITE TABLES --------------------
# # 1) Per-subject table
# full_tab <- df %>%
#   arrange(Group, sampleName) %>%
#   select(sampleName, Group, Age, log2_titre, pred_tc_line, residual, khorLabId)
# write_csv(full_tab, file.path(out_dir, "TCline_predicted_vs_observed_T3titre_perSubject.csv"))
# 
# # 2) Summary table + Wilcoxon test of residuals (DS vs TC)
# sum_tab <- df %>%
#   group_by(Group) %>%
#   summarise(
#     n = n(),
#     mean_residual = mean(residual),
#     median_residual = median(residual),
#     sd_residual = sd(residual),
#     .groups = "drop"
#   )
# 
# wilc_p <- tryCatch(wilcox.test(residual ~ Group, data = df)$p.value, error = function(e) NA_real_)
# diff_med <- with(sum_tab, median_residual[Group=="DS"] - median_residual[Group=="TC"])
# 
# sum_out <- sum_tab %>%
#   mutate(wilcoxon_p_DS_minus_TC = ifelse(Group=="DS", wilc_p, NA_real_),
#          median_diff_DS_minus_TC = ifelse(Group=="DS", diff_med, NA_real_))
# write_csv(sum_out, file.path(out_dir, "TCline_residuals_summary.csv"))
# 
# # -------------------- PLOTS --------------------
# # A) Scatter with the TC line and 95% CI (from TC fit), over both groups
# # build CI from the TC model across the joint Age range
# age_seq <- seq(min(df$Age, na.rm = TRUE), max(df$Age, na.rm = TRUE), length.out = 200)
# pred_ci <- predict(fit_tc, newdata = data.frame(Age = age_seq), se.fit = TRUE)
# crit <- qt(0.975, df = nrow(tc_df) - 2)
# ci_df <- data.frame(
#   Age = age_seq,
#   fit = pred_ci$fit,
#   lwr = pred_ci$fit - crit * pred_ci$se.fit,
#   upr = pred_ci$fit + crit * pred_ci$se.fit
# )
# 
# p_scatter <- ggplot(df, aes(x = Age, y = log2_titre, color = Group)) +
#   geom_ribbon(data = ci_df, aes(x = Age, ymin = lwr, ymax = upr),
#               inherit.aes = FALSE, fill = "grey75", alpha = 0.35) +
#   geom_abline(intercept = b0, slope = b1, color = "black", linewidth = 0.9) +
#   geom_point(alpha = 0.9, size = 2.4) +
#   scale_color_manual(values = pal_grp, name = NULL) +
#   labs(
#     title = "Chronological age → TC line predicting T3 Ab titre (log2)",
#     subtitle = sprintf("TC fit: log2(titre) = %.2f + %.3f × Age  |  TC n=%d  |  DS n=%d",
#                        b0, b1, sum(df$Group=="TC"), sum(df$Group=="DS")),
#     x = "Chronological age (years)",
#     y = "T3 Ab titre (log2)"
#   ) +
#   theme_classic(base_size = 10) +
#   theme(plot.title.position = "plot", legend.position = "right")
# 
# ggsave(file.path(out_dir, "PLOT_TCline_scatter.pdf"), p_scatter, width = 7.6, height = 5.6, device = cairo_pdf)
# ggsave(file.path(out_dir, "PLOT_TCline_scatter.png"), p_scatter, width = 7.6, height = 5.6, dpi = 300)
# 
# # B) Residuals by group (boxplot + jitter)
# p_resid <- ggplot(df, aes(x = Group, y = residual, fill = Group, color = Group)) +
#   geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
#   geom_boxplot(outlier.shape = NA, alpha = 0.25, width = 0.55) +
#   geom_jitter(width = 0.10, size = 2.0, alpha = 0.85) +
#   scale_fill_manual(values = pal_grp, guide = "none") +
#   scale_color_manual(values = pal_grp, guide = "none") +
#   labs(
#     title = "Residuals from TC chronological-age line",
#     subtitle = sprintf("Wilcoxon DS vs TC: p = %s; median(DS) − median(TC) = %.2f",
#                        ifelse(is.na(wilc_p), "NA", format.pval(wilc_p, digits = 2)),
#                        diff_med),
#     x = NULL,
#     y = "Residual (observed log2 titre − TC-line predicted)"
#   ) +
#   theme_classic(base_size = 10) +
#   theme(plot.title.position = "plot")
# 
# ggsave(file.path(out_dir, "PLOT_TCline_residuals_boxplot.pdf"), p_resid, width = 6.4, height = 5.2, device = cairo_pdf)
# ggsave(file.path(out_dir, "PLOT_TCline_residuals_boxplot.png"), p_resid, width = 6.4, height = 5.2, dpi = 300)
# 
# message("Wrote tables and plots to: ", out_dir)


# -------------------- DEDUP TO ONE ROW PER DONOR (khorLabId) --------------------
# If a donor has >1 T1 sampleName, keep a single representative row per donor.
# This makes counts consistent with earlier plots and prevents inflation.
# df_dedup <- df %>%
#   arrange(khorLabId, sampleName) %>%
#   distinct(khorLabId, .keep_all = TRUE)
# 
# tc_df <- df_dedup %>% filter(Group == "TC")
# ds_df <- df_dedup %>% filter(Group == "DS")
# 
# stopifnot(nrow(tc_df) >= 3)
# 
# # -------------------- FIT TC-ONLY MODEL (OLS) + STATS --------------------
# fit_tc <- lm(log2_titre ~ Age, data = tc_df)
# co     <- coef(fit_tc); b0 <- unname(co[["(Intercept)"]]); b1 <- unname(co[["Age"]])
# 
# # 95% CIs for slope/intercept
# ci      <- confint(fit_tc)
# ci_b0   <- ci["(Intercept)", ]
# ci_b1   <- ci["Age", ]
# 
# # R-squared and RMSE
# summ     <- summary(fit_tc)
# r2       <- unname(summ$r.squared)
# rmse_fun <- function(obs, pred) sqrt(mean((obs - pred)^2, na.rm = TRUE))
# rmse     <- rmse_fun(tc_df$log2_titre, fitted(fit_tc))
# 
# # Spearman rho, p, and 95% CI via Fisher z (TC only, as requested)
# sp_tc <- suppressWarnings(cor.test(tc_df$Age, tc_df$log2_titre, method = "spearman"))
# rho   <- unname(sp_tc$estimate)
# pval  <- sp_tc$p.value
# n_tc  <- nrow(tc_df)
# # Fisher z CI for Spearman (approximate, using rho as if Pearson)
# z     <- atanh(rho)
# se    <- 1 / sqrt(n_tc - 3)
# z_lo  <- z - 1.96 * se
# z_hi  <- z + 1.96 * se
# rho_lo <- tanh(z_lo)
# rho_hi <- tanh(z_hi)
# 
# # Predictions/residuals for EVERYONE using the TC line (deduped)
# df_pred <- df_dedup %>%
#   mutate(pred_tc_line = b0 + b1 * Age,
#          residual     = log2_titre - pred_tc_line)
# 
# # -------------------- WRITE TABLES --------------------
# # Per-subject table (deduped)
# full_tab <- df_pred %>%
#   arrange(Group, sampleName) %>%
#   select(sampleName, Group, Age, log2_titre, pred_tc_line, residual, khorLabId)
# write_csv(full_tab, file.path(out_dir, "TCline_predicted_vs_observed_T3titre_perSubject.csv"))
# 
# # Summary per group + Wilcoxon on residuals (DS vs TC)
# sum_tab <- df_pred %>%
#   group_by(Group) %>%
#   summarise(
#     n = n(),
#     mean_residual   = mean(residual),
#     median_residual = median(residual),
#     sd_residual     = sd(residual),
#     .groups = "drop"
#   )
# 
# wilc <- tryCatch(wilcox.test(residual ~ Group, data = df_pred), error = function(e) NULL)
# wilc_p <- if (is.null(wilc)) NA_real_ else wilc$p.value
# diff_med <- with(sum_tab, median_residual[Group=="DS"] - median_residual[Group=="TC"])
# 
# sum_out <- sum_tab %>%
#   mutate(wilcoxon_p_DS_minus_TC = ifelse(Group=="DS", wilc_p, NA_real_),
#          median_diff_DS_minus_TC = ifelse(Group=="DS", diff_med, NA_real_))
# write_csv(sum_out, file.path(out_dir, "TCline_residuals_summary.csv"))
# 
# # Model-level fit stats (TC line)
# fit_tab <- tibble::tibble(
#   model      = "TC_line(log2_titre ~ Age)",
#   n_TC       = n_tc,
#   slope      = b1,
#   slope_lo   = ci_b1[1],
#   slope_hi   = ci_b1[2],
#   intercept  = b0,
#   int_lo     = ci_b0[1],
#   int_hi     = ci_b0[2],
#   r_squared  = r2,
#   rmse       = rmse,
#   spearman_rho = rho,
#   rho_lo     = rho_lo,
#   rho_hi     = rho_hi,
#   p_value    = pval
# )
# write_csv(fit_tab, file.path(out_dir, "TCline_fit_stats.csv"))
# 
# # -------------------- PLOTS --------------------
# pal_grp <- c(TC = "#0533ff", DS = "#ff2600")
# 
# # A) Scatter with single TC line + 95% CI from TC model; counts reflect deduped data
# age_seq <- seq(min(df_pred$Age, na.rm = TRUE), max(df_pred$Age, na.rm = TRUE), length.out = 200)
# pred_ci <- predict(fit_tc, newdata = data.frame(Age = age_seq), se.fit = TRUE)
# crit    <- qt(0.975, df = n_tc - 2)
# ci_df   <- data.frame(
#   Age = age_seq,
#   fit = pred_ci$fit,
#   lwr = pred_ci$fit - crit * pred_ci$se.fit,
#   upr = pred_ci$fit + crit * pred_ci$se.fit
# )
# 
# subtitle_scatter <- sprintf(
#   "TC fit: log2(titre) = %.2f %s %.3f × Age  |  Spearman ρ=%.2f (95%% CI %.2f–%.2f), p=%s  |  TC n=%d  |  DS n=%d",
#   b0, ifelse(b1 >= 0, "+", "−"), abs(b1),
#   rho, rho_lo, rho_hi, format.pval(pval, digits = 2),
#   sum(df_pred$Group == "TC"), sum(df_pred$Group == "DS")
# )
# 
# p_scatter <- ggplot(df_pred, aes(x = Age, y = log2_titre, color = Group)) +
#   geom_ribbon(data = ci_df, aes(x = Age, ymin = lwr, ymax = upr),
#               inherit.aes = FALSE, fill = "grey75", alpha = 0.35) +
#   geom_abline(intercept = b0, slope = b1, color = "black", linewidth = 0.9) +
#   geom_point(alpha = 0.9, size = 2.4) +
#   scale_color_manual(values = pal_grp, name = NULL) +
#   labs(
#     title = "Chronological age → TC line predicting T3 Ab titre (log2)",
#     subtitle = subtitle_scatter,
#     x = "Chronological age (years)",
#     y = "T3 Ab titre (log2)"
#   ) +
#   theme_classic(base_size = 10) +
#   theme(plot.title.position = "plot", legend.position = "right")
# 
# ggsave(file.path(out_dir, "PLOT_TCline_scatter.pdf"), p_scatter, width = 7.6, height = 5.6, device = cairo_pdf)
# ggsave(file.path(out_dir, "PLOT_TCline_scatter.png"), p_scatter, width = 7.6, height = 5.6, dpi = 300)
# 
# # B) Residuals boxplot in the style of your DiffAge example
# subtitle_box <- sprintf("Mann–Whitney p = %s\nmedian(DS) − median(TC) = %.2f",
#                         format.pval(wilc_p, digits = 2), diff_med)
# 
# p_resid <- ggplot(df_pred, aes(x = Group, y = residual, fill = Group)) +
#   geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
#   geom_boxplot(width = 0.55, color = "black", outlier.shape = NA, linewidth = 0.6) +
#   geom_point(position = position_jitter(width = 0.10), size = 2.2, color = "black", alpha = 0.85) +
#   scale_fill_manual(values = pal_grp, guide = "none") +
#   labs(
#     title = "Residuals from TC chronological-age line",
#     subtitle = subtitle_box,
#     x = NULL,
#     y = "Residual (observed log2 titre − TC-line predicted)"
#   ) +
#   theme_classic(base_size = 10) +
#   theme(plot.title.position = "plot")
# 
# ggsave(file.path(out_dir, "PLOT_TCline_residuals_boxplot.pdf"), p_resid, width = 6.4, height = 5.2, device = cairo_pdf)
# ggsave(file.path(out_dir, "PLOT_TCline_residuals_boxplot.png"), p_resid, width = 6.4, height = 5.2, dpi = 300)

# ==================== AUDIT: reconcile DS n with prior plot ====================
# Prior plot (n_DS = 21) was based on the UNION of prediction exports, joined to T3.
# Rebuild that "baseline cohort" of DS donors used earlier, then align to it here.

# Paths to the prediction exports used in the earlier analysis
unf_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/controls_PC1_Age_ControlAge_DiffAge.csv"
unf_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/ds_PC1_Age_ControlAge_DiffAge.csv"
dsf_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/controls_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"
dsf_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered/ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"

read_pred <- function(fp) suppressMessages(readr::read_csv(fp, show_col_types = FALSE)) %>%
  dplyr::mutate(sampleName = trimws(as.character(sampleName)),
                Age = suppressWarnings(as.numeric(Age)))

# Union of all prediction tables (what the earlier pipeline used)
pred_union <- dplyr::bind_rows(
  read_pred(unf_tc_fp) %>% dplyr::mutate(Group = "TC"),
  read_pred(unf_ds_fp) %>% dplyr::mutate(Group = "DS"),
  read_pred(dsf_tc_fp) %>% dplyr::mutate(Group = "TC"),
  read_pred(dsf_ds_fp) %>% dplyr::mutate(Group = "DS")
) %>%
  dplyr::distinct(sampleName, Group)

# Map prediction sampleName→khorLabId to get the baseline DS donor set
baseline_ds_khor <- pred_union %>%
  dplyr::inner_join(design %>% dplyr::select(sampleName, Group, khorLabId),
                    by = c("sampleName","Group")) %>%
  dplyr::filter(Group == "DS", !is.na(khorLabId)) %>%
  dplyr::distinct(khorLabId) %>%
  dplyr::pull(khorLabId)

# Current DS donors in the TC-line analysis (dedup to donors)
current_ds_khor <- df %>%
  dplyr::filter(Group == "DS") %>%
  dplyr::distinct(khorLabId) %>%
  dplyr::pull(khorLabId)

# DS donors present now but NOT in the earlier baseline
extra_ds_khor <- setdiff(current_ds_khor, baseline_ds_khor)

# Write an audit table explaining why they'll be excluded
audit_tbl <- df %>%
  dplyr::filter(Group == "DS", khorLabId %in% extra_ds_khor) %>%
  dplyr::distinct(khorLabId, sampleName) %>%
  dplyr::mutate(reason = "Excluded to match earlier analysis: donor absent from prediction exports used previously")
readr::write_csv(audit_tbl,
                 file.path(out_dir, "AUDIT_DS_excluded_vs_prior_plot.csv"))

# Apply exclusion so DS n matches the earlier plot set
df_aligned <- df %>%
  dplyr::filter(!(Group == "DS" & khorLabId %in% extra_ds_khor))

# ==================== FIT TC-ONLY MODEL (aligned cohort) ====================
# Dedup to one row per donor
df_dedup <- df_aligned %>%
  dplyr::arrange(khorLabId, sampleName) %>%
  dplyr::distinct(khorLabId, .keep_all = TRUE)

tc_df <- df_dedup %>% dplyr::filter(Group == "TC")
ds_df <- df_dedup %>% dplyr::filter(Group == "DS")
stopifnot(nrow(tc_df) >= 3)

fit_tc <- lm(log2_titre ~ Age, data = tc_df)
co     <- coef(fit_tc); b0 <- unname(co[["(Intercept)"]]); b1 <- unname(co[["Age"]])
ci      <- confint(fit_tc)
ci_b0   <- ci["(Intercept)", ]; ci_b1 <- ci["Age", ]
summ     <- summary(fit_tc)
r2       <- unname(summ$r.squared)
rmse_fun <- function(obs, pred) sqrt(mean((obs - pred)^2, na.rm = TRUE))
rmse_tc  <- rmse_fun(tc_df$log2_titre, fitted(fit_tc))

# Spearman stats (TC only)
sp_tc <- suppressWarnings(cor.test(tc_df$Age, tc_df$log2_titre, method = "spearman"))
rho <- unname(sp_tc$estimate); pval <- sp_tc$p.value; n_tc <- nrow(tc_df)
z <- atanh(rho); se <- 1/sqrt(n_tc - 3); rho_lo <- tanh(z - 1.96*se); rho_hi <- tanh(z + 1.96*se)

# Predictions/residuals for aligned cohort
df_pred <- df_dedup %>%
  dplyr::mutate(pred_tc_line = b0 + b1 * Age,
                residual     = log2_titre - pred_tc_line)

# Save per-subject (aligned) and TC-line fit stats
readr::write_csv(df_pred %>% dplyr::arrange(Group, sampleName),
                 file.path(out_dir, "TCline_perSubject_ALIGNED.csv"))
fit_tab <- tibble::tibble(
  model      = "TC_line(log2_titre ~ Age) [aligned]",
  n_TC       = n_tc,
  slope      = b1,  slope_lo = ci_b1[1], slope_hi = ci_b1[2],
  intercept  = b0,  int_lo   = ci_b0[1], int_hi   = ci_b0[2],
  r_squared  = r2,  rmse     = rmse_tc,
  spearman_rho = rho, rho_lo = rho_lo, rho_hi = rho_hi, p_value = pval
)
readr::write_csv(fit_tab, file.path(out_dir, "TCline_fit_stats_ALIGNED.csv"))

# ===== Residuals fit summary (per group) + group comparison =====
# Requires: df_pred with columns Group, residual, Age (already built above)

# per-group summary stats
res_summ <- df_pred %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    n          = dplyr::n(),
    mean       = mean(residual, na.rm = TRUE),
    sd         = sd(residual,   na.rm = TRUE),
    se_mean    = sd / sqrt(n),
    median     = median(residual, na.rm = TRUE),
    iqr        = IQR(residual,    na.rm = TRUE),
    p_above0   = mean(residual >  0, na.rm = TRUE),
    p_below0   = mean(residual <  0, na.rm = TRUE),
    .groups = "drop"
  )

# Wilcoxon (Mann–Whitney) DS vs TC with Hodges–Lehmann median difference
wilc <- tryCatch(wilcox.test(residual ~ Group, data = df_pred,
                             conf.int = TRUE, conf.level = 0.95, exact = FALSE),
                 error = function(e) NULL)

# Cohen's d (Hedges g) for residuals (DS minus TC)
cohens_d <- NA_real_; hedges_g <- NA_real_
if (all(c("DS","TC") %in% res_summ$Group)) {
  ds <- df_pred$residual[df_pred$Group=="DS"]
  tc <- df_pred$residual[df_pred$Group=="TC"]
  m1 <- mean(ds); m2 <- mean(tc)
  s1 <- sd(ds);  s2 <- sd(tc)
  n1 <- sum(!is.na(ds)); n2 <- sum(!is.na(tc))
  sp <- sqrt(((n1-1)*s1^2 + (n2-1)*s2^2) / (n1+n2-2))
  cohens_d <- (m1 - m2) / sp
  J <- 1 - 3/(4*(n1+n2)-9)   # small-sample correction
  hedges_g <- cohens_d * J
}

# assemble comparison row
comp_row <- tibble::tibble(
  comparison           = "DS minus TC",
  wilcoxon_p           = ifelse(is.null(wilc), NA_real_, wilc$p.value),
  HL_median_diff       = ifelse(is.null(wilc), NA_real_, unname(wilc$estimate)), # DS - TC median
  HL_conf_low          = ifelse(is.null(wilc) || is.null(wilc$conf.int), NA_real_, wilc$conf.int[1]),
  HL_conf_high         = ifelse(is.null(wilc) || is.null(wilc$conf.int), NA_real_, wilc$conf.int[2]),
  cohens_d             = cohens_d,
  hedges_g             = hedges_g
)

# write tables
readr::write_csv(res_summ,
                 file.path(out_dir, "RESIDUALS_fit_summary_by_group_ALIGNED.csv"))
readr::write_csv(comp_row,
                 file.path(out_dir, "RESIDUALS_group_comparison_ALIGNED.csv"))

# optional: concise console line
if (!is.null(wilc)) {
  cat(sprintf("Residuals summary written. Wilcoxon p = %s; HL median diff (DS−TC) = %.2f [%s, %s]; Hedges g = %.2f\n",
              format.pval(wilc$p.value, digits = 2),
              comp_row$HL_median_diff,
              ifelse(is.na(comp_row$HL_conf_low), "NA", sprintf("%.2f", comp_row$HL_conf_low)),
              ifelse(is.na(comp_row$HL_conf_high),"NA", sprintf("%.2f", comp_row$HL_conf_high)),
              hedges_g))
}


# ==================== PLOTS (aligned) ====================
pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# Scatter with TC line + 95% CI, counts reflect aligned cohort
age_seq <- seq(min(df_pred$Age, na.rm = TRUE), max(df_pred$Age, na.rm = TRUE), length.out = 200)
pred_ci <- predict(fit_tc, newdata = data.frame(Age = age_seq), se.fit = TRUE)
crit    <- qt(0.975, df = n_tc - 2)
ci_df   <- data.frame(Age = age_seq,
                      fit = pred_ci$fit,
                      lwr = pred_ci$fit - crit*pred_ci$se.fit,
                      upr = pred_ci$fit + crit*pred_ci$se.fit)

subtitle_scatter <- sprintf(
  "TC fit: log2(titre) = %.2f %s %.3f × Age  |  Spearman ρ=%.2f (95%% CI %.2f–%.2f), p=%s  |  TC n=%d  |  DS n=%d",
  b0, ifelse(b1 >= 0, "+", "−"), abs(b1),
  rho, rho_lo, rho_hi, format.pval(pval, digits = 2),
  sum(df_pred$Group=="TC"), sum(df_pred$Group=="DS")
)

p_scatter <- ggplot(df_pred, aes(Age, log2_titre, color = Group)) +
  geom_ribbon(data = ci_df, aes(Age, ymin = lwr, ymax = upr),
              inherit.aes = FALSE, fill = "grey75", alpha = 0.35) +
  geom_abline(intercept = b0, slope = b1, color = "black", linewidth = 0.9) +
  geom_point(alpha = 0.9, size = 2.4) +
  scale_color_manual(values = pal_grp, name = NULL) +
  labs(title = "Chronological age → TC line predicting T3 Ab titre (log2) [aligned]",
       subtitle = subtitle_scatter,
       x = "Chronological age (years)", y = "T3 Ab titre (log2)") +
  theme_classic(base_size = 10) +
  theme(plot.title.position = "plot", legend.position = "right")

ggsave(file.path(out_dir, "PLOT_TCline_scatter_ALIGNED.pdf"), p_scatter, width = 7.6, height = 5.6, device = cairo_pdf)
ggsave(file.path(out_dir, "PLOT_TCline_scatter_ALIGNED.png"), p_scatter, width = 7.6, height = 5.6, dpi = 300)

# Residuals boxplot (aligned)
wilc <- tryCatch(wilcox.test(residual ~ Group, data = df_pred), error = function(e) NULL)
wilc_p <- if (is.null(wilc)) NA_real_ else wilc$p.value
sum_tab <- df_pred %>% dplyr::group_by(Group) %>%
  dplyr::summarise(n = dplyr::n(),
                   median_residual = median(residual),
                   .groups = "drop")
diff_med <- with(sum_tab, median_residual[Group=="DS"] - median_residual[Group=="TC"])

p_resid <- ggplot(df_pred, aes(Group, residual, fill = Group)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_boxplot(width = 0.55,color = "black", outlier.shape = NA, linewidth = 0.6) +
  geom_point(position = position_jitter(width = 0.10), size = 2.2, color = "black", alpha = 0.85) +
  scale_fill_manual(values = pal_grp, guide = "none") +
  labs(
    title = "Residuals from TC chronological-age line (aligned)",
    subtitle = sprintf("Mann–Whitney p = %s; median(DS) − median(TC) = %.2f",
                       format.pval(wilc_p, digits = 2), diff_med),
    x = NULL, y = "Residual (observed log2 titre − TC-line predicted)"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title.position = "plot")

ggsave(file.path(out_dir, "PLOT_TCline_residuals_boxplot_ALIGNED.pdf"), p_resid, width = 6.4, height = 5.2, device = cairo_pdf)
ggsave(file.path(out_dir, "PLOT_TCline_residuals_boxplot_ALIGNED.png"), p_resid, width = 6.4, height = 5.2, dpi = 300)

# # ==================== Observed vs Predicted evaluation (per group) ====================
# # Metrics: Pearson r, RMSE, MAE, bias (mean residual)
# mae_fun <- function(obs, pred) mean(abs(obs - pred), na.rm = TRUE)
# bias_fun <- function(obs, pred) mean(obs - pred, na.rm = TRUE)
# 
# metrics <- df_pred %>%
#   dplyr::group_by(Group) %>%
#   dplyr::summarise(
#     n    = dplyr::n(),
#     r    = suppressWarnings(cor(log2_titre, pred_tc_line, method = "pearson", use = "complete.obs")),
#     rmse = rmse_fun(log2_titre, pred_tc_line),
#     mae  = mae_fun(log2_titre, pred_tc_line),
#     bias = bias_fun(log2_titre, pred_tc_line),
#     .groups = "drop"
#   )
# readr::write_csv(metrics, file.path(out_dir, "Observed_vs_Predicted_metrics_ALIGNED.csv"))
# 
# sub_ovp <- sprintf("Pearson r / RMSE / MAE / bias  |  TC: %.2f / %.2f / %.2f / %.2f    DS: %.2f / %.2f / %.2f / %.2f",
#                    metrics$r[metrics$Group=="TC"],  metrics$rmse[metrics$Group=="TC"],
#                    metrics$mae[metrics$Group=="TC"],metrics$bias[metrics$Group=="TC"],
#                    metrics$r[metrics$Group=="DS"],  metrics$rmse[metrics$Group=="DS"],
#                    metrics$mae[metrics$Group=="DS"],metrics$bias[metrics$Group=="DS"])
# 
# p_ovp <- ggplot(df_pred, aes(x = pred_tc_line, y = log2_titre, color = Group)) +
#   geom_abline(slope = 1, intercept = 0, color = "black", linetype = 2) +
#   geom_point(alpha = 0.9, size = 2.4) +
#   scale_color_manual(values = pal_grp, name = NULL) +
#   labs(title = "Observed vs TC-line predicted T3 Ab titre (log2) [aligned]",
#        subtitle = sub_ovp,
#        x = "Predicted (TC line) log2 titre",
#        y = "Observed log2 titre") +
#   theme_classic(base_size = 10) +
#   theme(plot.title.position = "plot", legend.position = "right")
# 
# ggsave(file.path(out_dir, "PLOT_Observed_vs_Predicted_ALIGNED.pdf"), p_ovp, width = 7.2, height = 5.6, device = cairo_pdf)
# ggsave(file.path(out_dir, "PLOT_Observed_vs_Predicted_ALIGNED.png"), p_ovp, width = 7.2, height = 5.6, dpi = 300)
# 

# ==================== Observed vs Predicted evaluation (per group) ====================
# Spearman rho and p per group on Observed vs Predicted (identity-line scatter)

# per-group Spearman
sp_tab <- df_pred %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    n   = dplyr::n(),
    rho = suppressWarnings(cor(log2_titre, pred_tc_line, method = "spearman", use = "complete.obs")),
    p   = tryCatch(cor.test(log2_titre, pred_tc_line, method = "spearman")$p.value,
                   error = function(e) NA_real_),
    .groups = "drop"
  )

# write the table
readr::write_csv(sp_tab, file.path(out_dir, "Observed_vs_Predicted_Spearman_ALIGNED.csv"))

# build subtitle
fmtp <- function(x) if (is.na(x)) "NA" else format.pval(x, digits = 2)
sub_ovp <- sprintf("Spearman rho / p   |   TC: %.2f / %s    DS: %.2f / %s",
                   sp_tab$rho[sp_tab$Group=="TC"], fmtp(sp_tab$p[sp_tab$Group=="TC"]),
                   sp_tab$rho[sp_tab$Group=="DS"], fmtp(sp_tab$p[sp_tab$Group=="DS"]))

# identity-line scatter
p_ovp <- ggplot(df_pred, aes(x = pred_tc_line, y = log2_titre, color = Group)) +
  geom_abline(slope = 1, intercept = 0, color = "black", linetype = 2) +  # identity line y = x
  geom_point(alpha = 0.9, size = 2.4) +
  scale_color_manual(values = pal_grp, name = NULL) +
  labs(title = "Observed vs TC-line predicted T3 Ab titre (log2) [aligned]",
       subtitle = sub_ovp,
       x = "Predicted (TC line) log2 titre",
       y = "Observed log2 titre") +
  theme_classic(base_size = 10) +
  theme(plot.title.position = "plot", legend.position = "right")

ggsave(file.path(out_dir, "PLOT_Observed_vs_Predicted_ALIGNED.pdf"), p_ovp, width = 7.2, height = 5.6, device = cairo_pdf)
ggsave(file.path(out_dir, "PLOT_Observed_vs_Predicted_ALIGNED.png"), p_ovp, width = 7.2, height = 5.6, dpi = 300)














































































































































