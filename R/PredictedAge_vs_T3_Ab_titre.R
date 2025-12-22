
# ===== Predicted ages (UNFILTERED and DS-FILTERED) vs T3 Ab titre (proper T3 mapping via khorLabId) =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr); library(ggplot2)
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
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_Titre_Corr_via_khorLabId"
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

# -------------------- CORRELATIONS (Spearman, by Group) --------------------
corr_by_group <- function(df, xvar, tag_label) {
  df %>%
    filter(Group %in% c("TC","DS")) %>%
    group_by(Group) %>%
    summarise(
      n   = sum(complete.cases(.data[[xvar]], log2_titre)),
      rho = suppressWarnings(cor(.data[[xvar]], log2_titre, method = "spearman", use = "complete.obs")),
      p   = tryCatch(cor.test(.data[[xvar]], log2_titre, method = "spearman")$p.value, error = function(e) NA_real_),
      variable = xvar,
      model = tag_label,
      .groups = "drop"
    )
}

tab_unf_pred <- corr_by_group(unf_all, "PredictedAge", "UNFILTERED")
tab_dsf_pred <- corr_by_group(dsf_all, "PredictedAge", "DS-FILTERED")
tab_chrono   <- corr_by_group(chrono_all, "Age",         "Chronological")

# -------------------- WRITE 6 TABLES --------------------
write_corr_split <- function(tab, stem) {
  for (g in c("TC","DS")) {
    write_csv(tab %>% filter(Group == g),
              file.path(out_dir, paste0(stem, "_", g, ".csv")))
  }
}
write_corr_split(tab_unf_pred, "corr_UNFILTERED_predAge_vs_T3")
write_corr_split(tab_dsf_pred, "corr_DSFILTERED_predAge_vs_T3")
write_corr_split(tab_chrono,   "corr_CHRONO_age_vs_T3")

# -------------------- PLOTTING --------------------
fmt_p <- function(p) if (is.na(p)) "NA" else format.pval(p, digits = 2, eps = 1e-300)
subtitle_from_tabs <- function(tc, ds) {
  sprintf("Spearman within groups | TC: rho=%.2f (p=%s), n=%d    DS: rho=%.2f (p=%s), n=%d",
          tc$rho, fmt_p(tc$p), tc$n, ds$rho, fmt_p(ds$p), ds$n)
}
plot_scatter <- function(df, xvar, title_txt, subt, stem) {
  p <- ggplot(df %>% filter(Group %in% c("TC","DS")),
              aes(x = .data[[xvar]], y = log2_titre, color = Group)) +
    geom_point(alpha = 0.9, size = 2.3) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.7) +
    scale_color_manual(values = pal_grp, name = NULL) +
    labs(title = title_txt, subtitle = subt,
         x = if (xvar == "Age") "Chronological age (years)" else "Predicted age (years)",
         y = "T3 Ab titre (log2)") +
    theme_classic(base_size = 12) +
    theme(plot.title.position = "plot", legend.position = "right")
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = 7.6, height = 5.6, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = 7.6, height = 5.6, dpi = 300)
}

tc1 <- tab_unf_pred %>% filter(Group == "TC"); ds1 <- tab_unf_pred %>% filter(Group == "DS")
plot_scatter(unf_all, "PredictedAge",
             "UNFILTERED model: Predicted age vs T3 Ab titre (log2)",
             subtitle_from_tabs(tc1, ds1),
             "PLOT_UNFILTERED_predAge_vs_T3")

tc2 <- tab_dsf_pred %>% filter(Group == "TC"); ds2 <- tab_dsf_pred %>% filter(Group == "DS")
plot_scatter(dsf_all, "PredictedAge",
             "DS-FILTERED model: Predicted age vs T3 Ab titre (log2)",
             subtitle_from_tabs(tc2, ds2),
             "PLOT_DSFILTERED_predAge_vs_T3")

tc3 <- tab_chrono %>% filter(Group == "TC"); ds3 <- tab_chrono %>% filter(Group == "DS")
plot_scatter(chrono_all, "Age",
             "Chronological age vs T3 Ab titre (log2)",
             subtitle_from_tabs(tc3, ds3),
             "PLOT_CHRONO_age_vs_T3")

message("Wrote tables and plots to: ", out_dir)

