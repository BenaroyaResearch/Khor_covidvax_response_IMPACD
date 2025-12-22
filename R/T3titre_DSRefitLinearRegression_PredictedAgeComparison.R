# ============================
# DS & TC model comparison on observed log2 T3 titre
# One-predictor OLS: y ~ PredictedT3_titre | PredictedAge | Age
# Reports R2, adjR2, RMSE, MAE, slope p, calibration intercept/slope
# 10-fold CV (repeated) for RMSE/MAE with 95% CIs
# ============================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(broom); library(purrr); library(tibble)
})

# ---------- Paths ----------
root <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05"
tc_titre_fp <- file.path(root, "vax_response/CyTOF/Unfiltered/TitreClock/tc_PC1_log2Titre_ControlTitre_DiffT3.csv")
ds_titre_fp <- file.path(root, "vax_response/CyTOF/Unfiltered/TitreClock/ds_PC1_log2Titre_ControlTitre_DiffT3.csv")

tc_age_fp   <- file.path(root, "Age/CyTOF/Clock_0.75_unfiltered/controls_PC1_Age_ControlAge_DiffAge.csv")
ds_age_fp   <- file.path(root, "Age/CyTOF/Clock_0.75_unfiltered/ds_PC1_Age_ControlAge_DiffAge.csv")

out_dir <- file.path(root, "vax_response/CyTOF/Unfiltered/TitreClock/ModelComparison_DS_vs_TC")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------- Load data ----------
load_titre <- function(fp, grp) {
  readr::read_csv(fp, show_col_types = FALSE) %>%
    transmute(sampleName = as.character(sampleName),
              Group      = grp,
              log2_titre = as.numeric(log2_titre),
              PredictedT3_titre = as.numeric(ControlTitre))
}
load_age <- function(fp, grp) {
  readr::read_csv(fp, show_col_types = FALSE) %>%
    transmute(sampleName = as.character(sampleName),
              Group      = grp,
              Age        = as.numeric(Age),
              PredictedAge = as.numeric(ControlAge))
}

df_titre <- bind_rows(
  load_titre(tc_titre_fp, "TC"),
  load_titre(ds_titre_fp, "DS")
)
df_age <- bind_rows(
  load_age(tc_age_fp, "TC"),
  load_age(ds_age_fp, "DS")
)

dat <- df_titre %>%
  inner_join(df_age, by = c("sampleName","Group")) %>%
  filter(Group %in% c("TC","DS")) %>%
  distinct()

stopifnot(all(c("log2_titre","PredictedT3_titre","PredictedAge","Age") %in% names(dat)))

# ---------- Utilities ----------
rmse <- function(e) sqrt(mean(e^2))
mae  <- function(e) mean(abs(e))

fit_one <- function(df, outcome, predictor) {
  d <- df %>% filter(complete.cases(.data[[outcome]], .data[[predictor]]))
  n <- nrow(d)
  if (n < 3) {
    return(list(
      n = n, fit = NULL, stats = tibble(n=n, r2=NA, adj_r2=NA, rmse=NA, mae=NA,
                                        slope=NA, slope_se=NA, slope_p=NA,
                                        intercept=NA, intercept_se=NA),
      preds = tibble()
    ))
  }
  f  <- lm(reformulate(predictor, response = outcome), data = d)
  gl <- glance(f); td <- tidy(f)
  b0 <- td %>% filter(term=="(Intercept)")
  b1 <- td %>% filter(term!="(Intercept)")
  e  <- resid(f)
  stats <- tibble(
    n = n,
    r2 = gl$r.squared, adj_r2 = gl$adj.r.squared,
    rmse = rmse(e), mae = mae(e),
    slope = b1$estimate, slope_se = b1$std.error, slope_p = b1$p.value,
    intercept = b0$estimate, intercept_se = b0$std.error
  )
  preds <- tibble(
    sampleName = d$sampleName,
    y_obs = d[[outcome]],
    x_pred = d[[predictor]],
    y_hat_in = as.numeric(predict(f, newdata = d))
  )
  list(n=n, fit=f, stats=stats, preds=preds)
}

# 10-fold CV (repeated) for a single (outcome, predictor) within a group
cv_metrics <- function(df, outcome, predictor, k = 10, repeats = 50, seed = 123) {
  d <- df %>% filter(complete.cases(.data[[outcome]], .data[[predictor]]))
  n <- nrow(d)
  if (n < 3) {
    return(tibble(k=k, repeats=repeats, n=n,
                  RMSE_mean=NA, RMSE_lo=NA, RMSE_hi=NA,
                  MAE_mean=NA,  MAE_lo=NA,  MAE_hi=NA))
  }
  k_use <- min(k, n) # guard if n < k
  set.seed(seed)
  rmse_vec <- numeric(0); mae_vec <- numeric(0)
  for (r in seq_len(repeats)) {
    # random fold assignment each repeat
    fold_id <- sample(rep(1:k_use, length.out = n))
    for (fold in 1:k_use) {
      train <- d[fold_id != fold, , drop=FALSE]
      test  <- d[fold_id == fold, , drop=FALSE]
      # if a tiny fold has <2 rows, skip that fold
      if (nrow(test) < 1 || nrow(train) < 2) next
      f <- lm(reformulate(predictor, response = outcome), data = train)
      yhat <- as.numeric(predict(f, newdata = test))
      err  <- test[[outcome]] - yhat
      rmse_vec <- c(rmse_vec, rmse(err))
      mae_vec  <- c(mae_vec,  mae(err))
    }
  }
  # 95% CI from empirical distribution
  qs_rmse <- quantile(rmse_vec, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  qs_mae  <- quantile(mae_vec,  c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  tibble(k = k_use, repeats = repeats, n = n,
         RMSE_mean = mean(rmse_vec, na.rm = TRUE),
         RMSE_lo   = qs_rmse[1], RMSE_hi = qs_rmse[2],
         MAE_mean  = mean(mae_vec,  na.rm = TRUE),
         MAE_lo    = qs_mae[1],  MAE_hi  = qs_mae[2])
}

run_block <- function(df_group, group_lab, outcome = "log2_titre",
                      predictors = c("PredictedT3_titre","PredictedAge","Age"),
                      k = 10, repeats = 50, seed = 123) {
  rows <- list()
  detail_list <- list()
  for (pred in predictors) {
    fit <- fit_one(df_group, outcome, pred)
    cv  <- cv_metrics(df_group, outcome, pred, k = k, repeats = repeats, seed = seed)
    # row <- fit$stats %>%
    #   mutate(Group = group_lab, outcome = outcome, predictor = pred) %>%
    #   bind_cols(cv)
    stats <- fit$stats %>% rename(n_obs = n)
    cv    <- cv        %>% rename(n_cv  = n)
    
    row <- stats %>%
      mutate(Group = group_lab, outcome = outcome, predictor = pred) %>%
      bind_cols(cv) %>%
      mutate(n = dplyr::coalesce(n_obs, n_cv)) %>%
      select(-n_obs, -n_cv)
    
    rows[[pred]] <- row
    # per-sample diagnostics (in-sample preds)
    detail_list[[pred]] <- fit$preds %>% mutate(Group = group_lab, predictor = pred)
  }
  list(summary = bind_rows(rows), details = bind_rows(detail_list))
}

# ---------- Run for DS and TC ----------
blocks <- list()
details <- list()
for (g in c("DS","TC")) {
  df_g <- dat %>% filter(Group == g)
  res <- run_block(df_g, group_lab = g,
                   outcome = "log2_titre",
                   predictors = c("PredictedT3_titre","PredictedAge","Age"),
                   k = 10, repeats = 50, seed = 123)
  blocks[[g]] <- res$summary
  details[[g]]<- res$details
}

# --- DIAGNOSTIC: what columns do we have? ---
cat("blocks$DS cols:\n"); print(names(blocks$DS))
cat("blocks$TC cols:\n"); print(names(blocks$TC))

summary_all <- dplyr::bind_rows(blocks$DS, blocks$TC)

# Required columns in final table
needed <- c("Group","predictor","n",
            "r2","adj_r2","rmse","mae",
            "slope","slope_se","slope_p","intercept","intercept_se",
            "k","repeats","RMSE_mean","RMSE_lo","RMSE_hi","MAE_mean","MAE_lo","MAE_hi")

# Create any missing columns as NA of the right type
for (nm in needed) {
  if (!nm %in% names(summary_all)) {
    summary_all[[nm]] <- NA_real_
  }
}
# Group/predictor should be character (not numeric NA we just made)
if (!"Group" %in% names(summary_all)) summary_all$Group <- NA_character_
if (!"predictor" %in% names(summary_all)) summary_all$predictor <- NA_character_

summary_all <- summary_all %>%
  dplyr::select(dplyr::any_of(needed)) %>%
  dplyr::arrange(Group, match(predictor, c("PredictedT3_titre","PredictedAge","Age")))

str(blocks$DS); str(blocks$TC)

# Check row counts per predictor and group
print(blocks$DS %>% count(predictor))
print(blocks$TC %>% count(predictor))

summary_all <- bind_rows(blocks$DS, blocks$TC) %>%
  select(Group, predictor, n,
         r2, adj_r2, rmse, mae,
         slope, slope_se, slope_p, intercept, intercept_se,
         k, repeats, RMSE_mean, RMSE_lo, RMSE_hi, MAE_mean, MAE_lo, MAE_hi) %>%
  arrange(Group, match(predictor, c("PredictedT3_titre","PredictedAge","Age")))

# ---------- Write outputs ----------
readr::write_csv(summary_all, file.path(out_dir, "MODEL_COMPARISON_DS_TC_log2T3_single_predictor.csv"))
readr::write_csv(details$DS,  file.path(out_dir, "DETAIL_DS_inSamplePreds_byPredictor.csv"))
readr::write_csv(details$TC,  file.path(out_dir, "DETAIL_TC_inSamplePreds_byPredictor.csv"))

# Also write a "pretty" rounded table for a quick look
summary_pretty <- summary_all %>%
  mutate(
    across(c(r2, adj_r2), ~round(.x, 3)),
    across(c(rmse, mae, RMSE_mean, MAE_mean, RMSE_lo, RMSE_hi, MAE_lo, MAE_hi), ~round(.x, 2)),
    slope_p = signif(slope_p, 3),
    slope   = round(slope, 3),
    intercept = round(intercept, 3)
  )
readr::write_csv(summary_pretty, file.path(out_dir, "MODEL_COMPARISON_DS_TC_log2T3_single_predictor_PRETTY.csv"))

message("Wrote: ", out_dir)

# ============================
# Plots + Residuals (TC anchor) for: PredictedT3_titre, PredictedAge, Age
# ============================
suppressPackageStartupMessages({ library(ggplot2); library(broom) })

pal_grp   <- c(TC = "#0533ff", DS = "#ff2600")
base_size <- 10
pt_size   <- 3
pt_stroke <- 0.35

# Helper: compact subtitle from stats rows
fmt_num <- function(x, d=2) ifelse(is.finite(x), sprintf(paste0("%.",d,"f"), x), "NA")
fmt_p   <- function(x) if (!is.finite(x)) "NA" else if (x < 1e-4) formatC(x, format="e", digits=2) else sprintf("%.3f", x)

subtitle_from_rows <- function(row_tc, row_ds) {
  sprintf("TC: R^2=%s, RMSE=%s, p=%s    DS: R^2=%s, RMSE=%s, p=%s",
          fmt_num(row_tc$r2,3), fmt_num(row_tc$rmse,2), fmt_p(row_tc$slope_p),
          fmt_num(row_ds$r2,3), fmt_num(row_ds$rmse,2), fmt_p(row_ds$slope_p))
}

# Refit per-group lines (just to ensure exact match to what’s plotted here)
# fit_lm_by_group <- function(df, xvar) {
#   df %>%
#     dplyr::filter(Group %in% c("TC","DS")) %>%
#     dplyr::group_by(Group) %>%
#     dplyr::group_modify(~{
#       d <- .x %>% dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre))
#       if (nrow(d) < 3) return(tibble::tibble(Group = .y$Group, r2=NA, rmse=NA, slope_p=NA))
#       fit <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = d)
#       gl  <- broom::glance(fit)
#       tibble::tibble(Group = .y$Group, r2 = gl$r.squared, rmse = sqrt(mean(residuals(fit)^2)),
#                      slope_p = broom::tidy(fit) %>% dplyr::filter(term != "(Intercept)") %>% dplyr::pull(p.value))
#     }) %>%
#     dplyr::ungroup()
# }
fit_lm_by_group <- function(df, xvar) {
  df %>%
    dplyr::filter(Group %in% c("TC","DS")) %>%
    dplyr::group_by(Group) %>%
    dplyr::group_modify(~{
      d <- .x %>% dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre))
      if (nrow(d) < 3) {
        return(tibble::tibble(r2 = NA_real_, rmse = NA_real_, slope_p = NA_real_))
      }
      fit <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = d)
      gl  <- broom::glance(fit)
      slp <- broom::tidy(fit) %>% dplyr::filter(term != "(Intercept)") %>% dplyr::pull(p.value)
      tibble::tibble(r2 = gl$r.squared,
                     rmse = sqrt(mean(residuals(fit)^2)),
                     slope_p = slp)
    }) %>%
    dplyr::ungroup()
}


# Scatter with separate lines & 95% CI ribbons
plot_scatter <- function(df, xvar, title_txt, subt, stem) {
  p <- ggplot(df %>% dplyr::filter(Group %in% c("TC","DS")),
              aes(x = .data[[xvar]], y = log2_titre, fill = Group)) +
    geom_point(shape = 21, size = pt_size, stroke = pt_stroke, color = "black", alpha = 0.9) +
    geom_smooth(aes(color = Group), method = "lm", se = TRUE, linewidth = 0.7, show.legend = FALSE) +
    scale_fill_manual(values = pal_grp, name = NULL) +
    scale_color_manual(values = pal_grp, guide = "none") +
    labs(title = title_txt, subtitle = subt,
         x = dplyr::case_when(
           xvar == "PredictedT3_titre" ~ "Predicted T3 Ab titre (log2)",
           xvar == "PredictedAge"      ~ "Predicted age (immune-age clock)",
           xvar == "Age"               ~ "Chronological age (years)",
           TRUE ~ xvar
         ),
         y = "Observed T3 Ab titre (log2)") +
    theme_classic(base_size = base_size) +
    theme(plot.title.position = "plot",
          legend.position = "right",
          legend.background = element_blank(),
          legend.key = element_rect(fill = NA, color = NA),
          plot.subtitle = element_text(size = base_size - 1)) +
    guides(fill = guide_legend(override.aes = list(shape = 21, color = "black", stroke = pt_stroke)))
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = 7.6, height = 5.6, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = 7.6, height = 5.6, dpi = 300)
}

# Residuals anchored to the TC fit (observed - predicted from TC line)
build_and_plot_residuals <- function(df_in, xvar, title_txt, out_stem) {
  df_tc <- df_in %>% dplyr::filter(Group == "TC") %>%
    dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre))
  n_tc <- nrow(df_tc)
  if (n_tc < 3) {
    warning(sprintf("Not enough TC samples to fit residual panel for %s (n_TC=%d). Skipping.", xvar, n_tc))
    return(invisible(NULL))
  }
  fit_tc <- stats::lm(stats::reformulate(xvar, response = "log2_titre"), data = df_tc)
  b0 <- unname(coef(fit_tc)[1]); b1 <- unname(coef(fit_tc)[2])
  ci <- suppressWarnings(stats::confint(fit_tc))
  ci_b0 <- if ("(Intercept)" %in% rownames(ci)) unname(ci["(Intercept)",]) else c(NA,NA)
  ci_b1 <- if (xvar %in% rownames(ci))          unname(ci[xvar,])          else c(NA,NA)
  r2      <- summary(fit_tc)$r.squared
  rmse_tc <- sqrt(mean(residuals(fit_tc)^2))
  
  df_pred <- df_in %>% dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre)) %>%
    dplyr::mutate(pred_tc_line = b0 + b1 * .data[[xvar]],
                  residual     = log2_titre - pred_tc_line)
  
  # Per-group summary
  res_summ <- df_pred %>%
    dplyr::group_by(Group) %>%
    dplyr::summarise(
      n          = dplyr::n(),
      mean       = mean(residual, na.rm = TRUE),
      sd         = stats::sd(residual, na.rm = TRUE),
      se_mean    = sd / sqrt(n),
      median     = stats::median(residual, na.rm = TRUE),
      iqr        = stats::IQR(residual, na.rm = TRUE),
      .groups = "drop"
    )
  
  # DS vs TC Wilcoxon + Hodges–Lehmann
  wilc <- tryCatch(stats::wilcox.test(residual ~ Group, data = df_pred,
                                      conf.int = TRUE, conf.level = 0.95, exact = FALSE),
                   error = function(e) NULL)
  fmt_p <- function(x) { if (is.null(x) || !is.finite(x)) "NA"
    else if (x < 1e-4) formatC(x, format="e", digits=2) else sprintf("%.3f", x) }
  subt <- sprintf("Mann–Whitney p = %s; median(DS) − median(TC) = %s",
                  fmt_p(if (is.null(wilc)) NA_real_ else wilc$p.value),
                  if (is.null(wilc)) "NA" else sprintf("%.2f", unname(wilc$estimate)))
  
  # Save CSVs
  readr::write_csv(df_pred %>% dplyr::arrange(Group, sampleName),
                   file.path(out_dir, paste0(out_stem, "_perSubject.csv")))
  fit_tab <- tibble::tibble(
    model      = sprintf("TC_line: observed log2_titre ~ %s", xvar),
    n_TC       = n_tc,
    slope      = b1,  slope_lo = ci_b1[1], slope_hi = ci_b1[2],
    intercept  = b0,  int_lo   = ci_b0[1], int_hi   = ci_b0[2],
    r_squared  = r2,  rmse     = rmse_tc
  )
  readr::write_csv(fit_tab,  file.path(out_dir, paste0(out_stem, "_TCline_fit_stats.csv")))
  readr::write_csv(res_summ, file.path(out_dir, paste0(out_stem, "_summary_by_group.csv")))
  if (!is.null(wilc)) {
    readr::write_csv(tibble::tibble(
      xvar = xvar,
      comparison     = "DS minus TC",
      wilcoxon_p     = wilc$p.value,
      HL_median_diff = unname(wilc$estimate),
      HL_conf_low    = wilc$conf.int[1],
      HL_conf_high   = wilc$conf.int[2]
    ), file.path(out_dir, paste0(out_stem, "_group_comparison_rawP.csv")))
  }
  
  # Plot residuals
  p_resid <- ggplot(df_pred, aes(Group, residual, fill = Group)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
    geom_boxplot(width = 0.55, color = "black", alpha= 0.7, outlier.shape = NA, linewidth = 0.6) +
    geom_point(position = position_jitter(width = 0.10),
               size = pt_size, shape = 21, stroke = pt_stroke,
               alpha = 0.85, color = "black") +
    scale_fill_manual(values = pal_grp, guide = "none") +
    labs(title = title_txt, subtitle = subt, x = NULL,
         y = sprintf("Residual (observed − predicted from TC line on %s)", xvar)) +
    theme_classic(base_size = base_size) +
    theme(plot.title.position = "plot")
  ggplot2::ggsave(file.path(out_dir, paste0(out_stem, ".pdf")), p_resid,
                  width = 6.4, height = 5.2, device = cairo_pdf)
  ggplot2::ggsave(file.path(out_dir, paste0(out_stem, ".png")), p_resid,
                  width = 6.4, height = 5.2, dpi = 300)
  
  invisible(list(df_pred = df_pred, fit_stats = fit_tab, summaries = res_summ))
}

# ---------- Run for each predictor ----------
predictors <- c("PredictedT3_titre","PredictedAge","Age")

for (xvar in predictors) {
  # Data for plotting
  df_xy <- dat %>% dplyr::filter(stats::complete.cases(.data[[xvar]], log2_titre))
  
  # Build subtitle from freshly refit group lines (for exact consistency with the plot)
  stats_now <- fit_lm_by_group(df_xy, xvar)
  tc_row <- stats_now %>% dplyr::filter(Group=="TC") %>% dplyr::slice(1)
  ds_row <- stats_now %>% dplyr::filter(Group=="DS") %>% dplyr::slice(1)
  subt   <- subtitle_from_rows(tc_row, ds_row)
  
  # Scatter with separate group fits
  ttl <- dplyr::case_when(
    xvar == "PredictedT3_titre" ~ "Observed T3 Ab titre (log2) vs Predicted T3 titre (log2)",
    xvar == "PredictedAge"      ~ "Observed T3 Ab titre (log2) vs Predicted age",
    xvar == "Age"               ~ "Observed T3 Ab titre (log2) vs Chronological age",
    TRUE ~ paste("Observed T3 Ab titre (log2) vs", xvar)
  )
  stem_scatter <- paste0("SCATTER_log2T3_vs_", xvar, "_byGroup")
  plot_scatter(df_xy, xvar, ttl, subt, stem_scatter)
  
  # Residuals anchored to TC line
  stem_resid <- paste0("RESIDUALS_TCanchor_log2T3_on_", xvar)
  build_and_plot_residuals(df_xy, xvar, paste0("Residuals vs TC line (", xvar, ")"), stem_resid)
}


#========= POSTER figure ======================================================================

# ============================
# Panel E — Effect bars: DS–TC gap by predictor (Nature-style)
# ============================
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(stringr)
})

# ---- IO ----
root    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/TitreClock"
in_csv  <- file.path(root, "ModelComparison_DS_vs_TC/RESIDUALS_group_comparisons_allPanels_rawP_and_BHq.csv")
out_dir <- file.path(root, "ModelComparison_DS_vs_TC/plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load residual DS–TC comparisons; fallback to your values ----
if (file.exists(in_csv)) {
  comp <- read_csv(in_csv, show_col_types = FALSE) %>%
    mutate(Predictor = recode(panel,
                              "CHRONO"      = "Chronological age",
                              "UNFILTERED"  = "Predicted age (immune-age)",
                              "TITRECLOCK"  = "Predicted T3 titre (TitreClock)",
                              .default = NA_character_)) %>%
    filter(!is.na(Predictor)) %>%
    select(Predictor,
           HL_median_diff = HL_median_diff,
           HL_conf_low    = HL_conf_low,
           HL_conf_high   = HL_conf_high,
           p              = wilcoxon_p)
} else {
  comp <- tibble(
    Predictor      = c("Chronological age", "Predicted age (immune-age)", "Predicted T3 titre (TitreClock)"),
    HL_median_diff = c(-1.16, -0.32, -0.62),
    HL_conf_low    = c(NA, NA, NA),
    HL_conf_high   = c(NA, NA, NA),
    p              = c(0.007, 0.479, 0.101)
  )
}

# Ensure order: Age first, Immune-age second, TitreClock third
comp <- comp %>%
  mutate(Predictor = factor(Predictor,
                            levels = c("Chronological age",
                                       "Predicted age (immune-age)",
                                       "Predicted T3 titre (TitreClock)"))) %>%
  mutate(Fold = 2^(HL_median_diff),
         sig  = case_when(is.na(p) ~ "n/a",
                          p < 0.05 ~ "p < 0.05",
                          TRUE     ~ "ns"))

# ---- Plot ----
base_size <- 10
col_map   <- c("p < 0.05" = "#D55E00",  # red-orange for significant
               "ns"       = "#7A7A7A",  # neutral gray
               "n/a"      = "#CFCFCF")

p_effect <- ggplot(comp, aes(y = Predictor, x = HL_median_diff, fill = sig)) +
  # zero line
  geom_vline(xintercept = 0, linetype = 2, color = "grey65", linewidth = 0.5) +
  # bar (thick) to visualize effect size direction/magnitude
  geom_col(width = 0.55, color = "black", linewidth = 0.25) +
  # CI as thin overlay (only if present)
  geom_errorbar(aes(xmin = HL_conf_low, xmax = HL_conf_high),
                width = 0.12, linewidth = 0.4, color = "black", na.rm = TRUE) +
  # labels: log2 Δ, fold, p
  geom_text(aes(label = paste0(
    ifelse(is.finite(HL_median_diff), sprintf("%+.2f", HL_median_diff), "NA"),
    " (×", ifelse(is.finite(Fold), sprintf("%.2f", Fold), "NA"), ")",
    ifelse(is.finite(p), paste0(", p=", formatC(p, format = "g", digits = 3)), "")
  )),
  hjust = ifelse(comp$HL_median_diff < 0, 1.02, -0.02),
  vjust = 0.5, size = 3.2, color = "black") +
  scale_fill_manual(values = col_map, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.10, 0.12))) +
  labs(
    title    = "Does anything beat chronological age at explaining T3 antibodies?",
    subtitle = "Bars show DS–TC median residual (observed − predicted from the TC line). 0 = no group gap; left of 0 = DS lower than TC expectation.",
    x = "DS–TC median residual (log2)", y = NULL
  ) +
  theme_classic(base_size = base_size) +
  theme(plot.title.position = "plot",
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank())

ggsave(file.path(out_dir, "PanelE_effect-bars_DSminusTC.pdf"), p_effect, width = 7.6, height = 3.6, device = cairo_pdf)
ggsave(file.path(out_dir, "PanelE_effect-bars_DSminusTC.png"),  p_effect, width = 7.6, height = 3.6, dpi = 300)

message("Wrote: ", file.path(out_dir, "PanelE_effect-bars_DSminusTC.{pdf,png}"))

# ---- (Optional) tiny caption table for slide corner ----
cap_tbl <- comp %>%
  transmute(
    Predictor,
    `DS–TC Δ (log2)` = sprintf("%+.2f", HL_median_diff),
    `Fold (DS/TC)`   = sprintf("×%.2f", Fold),
    `p (Wilcoxon)`   = ifelse(is.finite(p), formatC(p, format="g", digits=3), "NA")
  )
write_csv(cap_tbl, file.path(out_dir, "PanelE_effect-bars_DSminusTC_table.csv"))


# ============================
# Panel E — Ordered effect bars with inline notes
# ============================
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(stringr); library(tidyr)
})

# ---- Input (use your numbers directly) ----
comp <- tibble::tibble(
  Predictor       = c("Chronological age",
                      "Predicted T3 titre (TitreClock)",
                      "Predicted age (immune-age)"),
  HL_median_diff  = c(-1.16, -0.62, -0.32), # DS–TC median residual (obs − pred from TC line)
  p               = c(0.007, 0.101, 0.479)
) %>%
  mutate(
    Fold = 2^(HL_median_diff),
    note = c("Largest gap (~2.3× lower, p=0.007)",
             "Gap remains (~1.5×, p=0.10)",
             "Gap minimal (~1.25×, ns)"),
    sig  = case_when(p < 0.05 ~ "p < 0.05", TRUE ~ "ns")
  )

# ---- Order bars by decreasing gap magnitude (chrono → titre → immune-age) ----
comp <- comp %>%
  mutate(Predictor = factor(
    Predictor,
    levels = c("Chronological age",
               "Predicted T3 titre (TitreClock)",
               "Predicted age (immune-age)")
  ))

# ---- Plot styling ----
base_size <- 10
pt_stroke <- 0.35
col_map   <- c("p < 0.05" = "#D55E00", "ns" = "#7A7A7A")

# Compute x positions for annotation (to the left of 0 for negative bars)
label_x <- function(x) x - 0.05  # small nudge further left than bar end

p <- ggplot(comp, aes(y = Predictor, x = HL_median_diff, fill = sig)) +
  # Zero line: no group gap
  geom_vline(xintercept = 0, linetype = 2, color = "grey60", linewidth = 0.5) +
  # Effect bar
  geom_col(width = 0.55, color = "black", linewidth = 0.25) +
  # Inline label: log2 gap + fold + short note
  geom_text(aes(
    x = label_x(HL_median_diff),
    label = paste0(sprintf("%+.2f", HL_median_diff),
                   " (×", sprintf("%.2f", Fold), ")  •  ", note)
  ),
  hjust = 1, vjust = 0.5, size = 3.2, color = "black"
  ) +
  scale_fill_manual(values = col_map, guide = "none") +
  scale_x_continuous(
    name = "DS–TC median residual (log2 titre)",  # units on x
    expand = expansion(mult = c(0.10, 0.12))
  ) +
  labs(
    title    = "Which model reduces the DS–TC gap? Closer to 0 means better explains DS antibody levels.",
    y        = "Predictor"                        # units on y
  ) +
  theme_classic(base_size = base_size) +
  theme(
    plot.title.position = "plot",
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )

# ---- Save ----
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/TitreClock/ModelComparison_DS_vs_TC/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "PanelE_effect-bars_ordered.pdf"), p, width = 8.0, height = 3.8, device = cairo_pdf)
ggsave(file.path(out_dir, "PanelE_effect-bars_ordered.png"), p, width = 8.0, height = 3.8, dpi = 300)
message("Wrote: ", file.path(out_dir, "PanelE_effect-bars_ordered.{pdf,png}"))



# ============================
# Panel E — Ordered effect bars (minimal)
# ============================
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tibble)
})

# DS–TC median residuals (obs − pred from TC line), log2 units
comp <- tibble(
  Predictor       = c("Chronological age",
                      "Predicted T3 titre (TitreClock)",
                      "Predicted age (immune-age)"),
  HL_median_diff  = c(-1.16, -0.62, -0.32),
  p               = c(0.007, 0.101, 0.479)
) %>%
  mutate(
    Predictor = factor(Predictor, levels = c(
      "Chronological age",
      "Predicted T3 titre (TitreClock)",
      "Predicted age (immune-age)"
    )),
    sig = ifelse(p < 0.05, "p < 0.05", "ns")
  )

base_size <- 10
col_map   <- c("p < 0.05" = "#D55E00", "ns" = "#7A7A7A")

p <- ggplot(comp, aes(y = Predictor, x = HL_median_diff, fill = sig)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60", linewidth = 0.5) +
  geom_col(width = 0.55, color = "black", linewidth = 0.25) +
  scale_fill_manual(values = col_map, guide = "none") +
  scale_x_continuous(name = "DS–TC median residual (log2 titre)",
                     expand = expansion(mult = c(0.10, 0.10))) +
  scale_y_discrete(position = "right", name = "Predictor") +  # ← y-axis on the right
  labs(title = "Closer to 0 \u2192 better explains DS Ab titre.") +
  theme_classic(base_size = base_size) +
  theme(
    plot.title.position = "plot",
    axis.line.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

# Save where you need
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/TitreClock/ModelComparison_DS_vs_TC/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "PanelE_effect-bars_ordered_MIN.pdf"), p, width = 8.0, height = 3.8, device = cairo_pdf)
ggsave(file.path(out_dir, "PanelE_effect-bars_ordered_MIN.png"), p, width = 8.0, height = 3.8, dpi = 300)
