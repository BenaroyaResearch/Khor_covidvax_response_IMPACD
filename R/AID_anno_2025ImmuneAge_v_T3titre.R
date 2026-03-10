# ============================================================
# UNFILTERED PredictedAge vs T3 titre:
# DS-only points (AID+ = triangles) + TC lm line + gray CI
# Cold-runnable
# ============================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(ggplot2); library(broom); library(tibble)
})

# -------------------- INPUTS --------------------
unf_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/controls_PC1_Age_ControlAge_DiffAge.csv"
unf_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/ds_PC1_Age_ControlAge_DiffAge.csv"

rdata_design <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/Bcells.Rdata"  # matrices$design
tp_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/timePoints.csv"     # testId,timePoint
map_fp       <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/testId_sampleName_timePoints_khorLabId.csv" # testId,sampleName,timePoints,khorLabId
ab_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"       # testId,Covid_ab_in_plasma

aid_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/AID_sensitivity_20260216/DS_joined_with_AID_byKhorLabId.csv"

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------- STYLE (match your current templates) --------------------
base_size <- 8
axis_lw   <- 0.125
smooth_lw <- 0.25
pt_size_scatter <- 6

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

corr_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black")
  )

# -------------------- LOAD DESIGN (sampleName <-> khorLabId <-> Group) --------------------
e <- new.env(parent = emptyenv()); load(rdata_design, envir = e)
design <- get("matrices", envir = e)$design %>%
  mutate(across(where(is.character), trimws)) %>%
  select(sampleName, khorLabId, patientType) %>%
  mutate(Group = case_when(
    patientType == "Control" ~ "TC",
    patientType == "Down Syndrome" ~ "DS",
    TRUE ~ NA_character_
  )) %>%
  select(sampleName, khorLabId, Group) %>%
  distinct()

# -------------------- T3 whitelist + mapping + titre --------------------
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

map_T3 <- map_tbl %>%
  semi_join(timepoints, by = "testId_T3") %>%
  select(khorLabId, testId_T3) %>%
  distinct()

dup_khor <- map_T3 %>% count(khorLabId) %>% dplyr::filter(n > 1)
if (nrow(dup_khor) > 0) {
  stop(sprintf(
    "Multiple T3 testIds for these khorLabId values (first few): %s",
    paste(head(dup_khor$khorLabId, 10), collapse = ", ")
  ))
}

ab_df <- read_csv(ab_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId_T3 = testId, Covid_ab_in_plasma) %>%
  semi_join(timepoints, by = "testId_T3")

titre_by_khor <- map_T3 %>%
  left_join(ab_df, by = "testId_T3") %>%
  dplyr::filter(!is.na(Covid_ab_in_plasma)) %>%
  mutate(log2_titre = log2(Covid_ab_in_plasma)) %>%
  select(khorLabId, log2_titre)

# -------------------- LOAD UNFILTERED predicted ages --------------------
read_pred <- function(fp, group_label) {
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(across(where(is.character), trimws)) %>%
    select(sampleName, PredictedAge = ControlAge) %>%
    mutate(Group = group_label)
}

unf_tc <- read_pred(unf_tc_fp, "TC")
unf_ds <- read_pred(unf_ds_fp, "DS")

join_with_titre <- function(df_pred) {
  df_pred %>%
    left_join(design, by = c("sampleName","Group")) %>%
    dplyr::filter(!is.na(khorLabId)) %>%
    left_join(titre_by_khor, by = "khorLabId") %>%
    dplyr::filter(is.finite(PredictedAge), is.finite(log2_titre))
}

tc_df <- join_with_titre(unf_tc)
ds_df <- join_with_titre(unf_ds)

# -------------------- LOAD AID table (DS only) + join by khorLabId --------------------
aid_tbl <- read_csv(aid_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws))

if (!("khorLabId" %in% names(aid_tbl))) stop("AID table is missing column: khorLabId")
if (!("AID_pos"  %in% names(aid_tbl))) stop("AID table is missing column: AID_pos")

aid_tbl <- aid_tbl %>%
  transmute(
    khorLabId,
    AID_pos = {
      v <- AID_pos
      if (is.logical(v)) v else {
        vv <- toupper(as.character(v))
        vv %in% c("TRUE","T","1","YES","Y")
      }
    }
  ) %>%
  distinct()

ds_df <- ds_df %>%
  left_join(aid_tbl, by = "khorLabId") %>%
  mutate(
    AID_pos = ifelse(is.na(AID_pos), FALSE, AID_pos),
    AID_pos = factor(AID_pos, levels = c(FALSE, TRUE))
  )

# -------------------- PLOT: DS points only + TC lm line/CI --------------------
p <- ggplot() +
  # TC line + CI (fit on TC only)
  geom_smooth(
    data      = tc_df,
    mapping   = aes(x = PredictedAge, y = log2_titre),
    method    = "lm",
    se        = TRUE,
    color     = "black",
    fill      = "grey75",
    alpha     = 0.35,
    linewidth = smooth_lw
  ) +
  # DS points with AID shape
  geom_point(
    data    = ds_df,
    mapping = aes(x = PredictedAge, y = log2_titre, shape = AID_pos),
    color   = pal_grp["DS"],
    size    = pt_size_scatter,
    alpha   = 1,
    stroke = 0.6
  ) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), guide = "none") +
  labs(
    title = "UNFILTERED model: DS only (AID+ annotated) with TC lm fit",
    subtitle = "DS points only; TC linear fit with 95% CI; AID+ DS donors are triangles",
    x = "Predicted age (years)",
    y = "T3 Ab titre (log2)"
  ) +
  corr_theme +
  theme(
    plot.title.position = "plot",
    plot.subtitle = element_text(size = 7),
    axis.title   = element_text(size = 8),
    axis.text    = element_text(size = 8)
  )

out_stem <- "PLOT_UNFILTERED_predAge_vs_T3_DSonly_TCline_AIDshape"
ggsave(file.path(out_dir, paste0(out_stem, ".pdf")), p,
       width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, paste0(out_stem, ".png")), p,
       width = 5.5, height = 4.5, dpi = 300)

message("Wrote: ", file.path(out_dir, paste0(out_stem, ".pdf")))
message("Wrote: ", file.path(out_dir, paste0(out_stem, ".png")))


# ============================
# TC-only plot (UNFILTERED PredictedAge vs T3) + TC-only stats in subtitle
# Requires: tc_df, out_dir, pal_grp, pt_size_scatter, smooth_lw, corr_theme
# ============================

# local formatters (self-contained)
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

# ensure complete cases
d_tc <- tc_df %>% dplyr::filter(is.finite(PredictedAge), is.finite(log2_titre))

if (nrow(d_tc) < 3) {
  warning(sprintf("Not enough TC samples to plot TC-only lm (n=%d). Skipping.", nrow(d_tc)))
} else {
  
  fit_tc <- stats::lm(log2_titre ~ PredictedAge, data = d_tc)
  gl_tc  <- broom::glance(fit_tc)
  td_tc  <- broom::tidy(fit_tc) %>% dplyr::filter(term == "PredictedAge")
  
  rmse_tc <- sqrt(mean(stats::residuals(fit_tc)^2))
  p_tc    <- .scalar_num(td_tc$p.value)
  q_tc    <- if (is.finite(p_tc)) stats::p.adjust(p_tc, method = "BH") else NA_real_
  
  subt_tc <- sprintf(
    "Linear regression within TC | n=%d, R^2=%s, RMSE=%s, p=%s, q=%s",
    nrow(d_tc), fmt_num(gl_tc$r.squared), fmt_num(rmse_tc), fmt_pval(p_tc), fmt_pval(q_tc)
  )
  
  p_tc_only <- ggplot(d_tc, aes(x = PredictedAge, y = log2_titre)) +
    geom_point(color = pal_grp["TC"], shape = 16, size = pt_size_scatter, alpha = 1) +
    geom_smooth(
      method    = "lm",
      se        = TRUE,
      color     = "black",
      fill      = "grey75",
      alpha     = 0.35,
      linewidth = smooth_lw
    ) +
    labs(
      title = "UNFILTERED model: TC only — Predicted age vs T3 Ab titre (log2)",
      subtitle = subt_tc,
      x = "Predicted age (years)",
      y = "T3 Ab titre (log2)"
    ) +
    corr_theme +
    theme(
      plot.title.position = "plot",
      plot.subtitle = element_text(size = 7),
      axis.title   = element_text(size = 8),
      axis.text    = element_text(size = 8)
    )
  
  out_stem_tc <- "PLOT_UNFILTERED_predAge_vs_T3_TConly"
  ggsave(file.path(out_dir, paste0(out_stem_tc, ".pdf")), p_tc_only,
         width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(out_stem_tc, ".png")), p_tc_only,
         width = 5.5, height = 4.5, dpi = 300)
  
  message("Wrote: ", file.path(out_dir, paste0(out_stem_tc, ".pdf")))
  message("Wrote: ", file.path(out_dir, paste0(out_stem_tc, ".png")))
}

