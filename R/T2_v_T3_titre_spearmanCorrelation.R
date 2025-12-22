suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(broom)
})

# ---------- INPUTS ----------
rdata_design <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/Bcells.Rdata"  # matrices$design
tp_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/timePoints.csv"     # testId,timePoint
map_fp       <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/testId_sampleName_timePoints_khorLabId.csv"
t2_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer_T2_updated.csv"
t3_fp        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"

# reuse the same output dir you already defined for the T2 analyses
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T2_titre_linearRegression"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# ---------- DESIGN: get Group per khorLabId ----------
e <- new.env(parent = emptyenv()); load(rdata_design, envir = e)
design <- get("matrices", envir = e)$design %>%
  mutate(across(where(is.character), trimws)) %>%
  select(sampleName, khorLabId, patientType) %>%
  mutate(
    Group = case_when(
      patientType == "Control" ~ "TC",
      patientType == "Down Syndrome" ~ "DS",
      TRUE ~ NA_character_
    )
  ) %>%
  select(sampleName, khorLabId, Group) %>%
  distinct()

# ---------- TIMEPOINT MAPS (T2 & T3) ----------
tp_tbl <- read_csv(tp_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws))

# T2
tp_T2 <- tp_tbl %>%
  filter(timePoint == "T2") %>%
  transmute(testId_T2 = testId) %>%
  distinct()

map_T2 <- read_csv(map_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId, sampleName, timePoints, khorLabId) %>%
  filter(timePoints == "T2") %>%
  rename(testId_T2 = testId) %>%
  semi_join(tp_T2, by = "testId_T2") %>%
  select(khorLabId, testId_T2) %>%
  distinct()

# T3
tp_T3 <- tp_tbl %>%
  filter(timePoint == "T3") %>%
  transmute(testId_T3 = testId) %>%
  distinct()

map_T3 <- read_csv(map_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId, sampleName, timePoints, khorLabId) %>%
  filter(timePoints == "T3") %>%
  rename(testId_T3 = testId) %>%
  semi_join(tp_T3, by = "testId_T3") %>%
  select(khorLabId, testId_T3) %>%
  distinct()

# ---------- TITRE TABLES (T2 & T3) ----------
t2_ab <- read_csv(t2_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId_T2 = testId, Covid_ab_in_plasma_T2 = Covid_ab_in_plasma) %>%
  semi_join(tp_T2, by = "testId_T2")

t3_ab <- read_csv(t3_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws)) %>%
  select(testId_T3 = testId, Covid_ab_in_plasma_T3 = Covid_ab_in_plasma) %>%
  semi_join(tp_T3, by = "testId_T3")

# ---------- BUILD PER-SUBJECT T2 & T3 TABLE ----------
t2_by_khor <- map_T2 %>%
  left_join(t2_ab, by = "testId_T2") %>%
  filter(!is.na(Covid_ab_in_plasma_T2)) %>%
  mutate(log2_T2 = log2(Covid_ab_in_plasma_T2))

t3_by_khor <- map_T3 %>%
  left_join(t3_ab, by = "testId_T3") %>%
  filter(!is.na(Covid_ab_in_plasma_T3)) %>%
  mutate(log2_T3 = log2(Covid_ab_in_plasma_T3))

# subjects with both T2 and T3
t2t3_by_khor <- full_join(t2_by_khor, t3_by_khor, by = "khorLabId") %>%
  left_join(design %>% select(khorLabId, Group) %>% distinct(), by = "khorLabId") %>%
  filter(is.finite(log2_T2), is.finite(log2_T3)) %>%
  select(khorLabId, Group,
         testId_T2, Covid_ab_in_plasma_T2, log2_T2,
         testId_T3, Covid_ab_in_plasma_T3, log2_T3) %>%
  arrange(Group, khorLabId)

# write per-subject table for sanity
write_csv(t2t3_by_khor,
          file.path(out_dir, "T2_T3_titre_perSubject_khorLabId_Group.csv")
)

# ---------- SPEARMAN CORRELATIONS (BY GROUP) ----------

run_spearman <- function(df) {
  n <- nrow(df)
  if (n < 3) {
    return(tibble(
      n       = n,
      rho     = NA_real_,
      p_value = NA_real_
    ))
  }
  ct <- suppressWarnings(cor.test(df$log2_T2, df$log2_T3,
                                  method = "spearman", exact = FALSE))
  tibble(
    n       = n,
    rho     = unname(ct$estimate),
    p_value = ct$p.value
  )
}

# By Group (TC / DS)
cor_by_group <- t2t3_by_khor %>%
  filter(Group %in% c("TC", "DS")) %>%
  group_by(Group) %>%
  group_modify(~ run_spearman(.x)) %>%
  ungroup() %>%
  select(Group, n, rho, p_value)

print(cor_by_group)

write_csv(
  cor_by_group,
  file.path(out_dir, "T2_T3_titre_Spearman_correlations_byGroup.csv")
)

# pull rows for subtitle
tc_row <- cor_by_group %>% filter(Group == "TC")
ds_row <- cor_by_group %>% filter(Group == "DS")

subt_txt <- sprintf(
  "Spearman ρ: TC = %.2f (p = %.3f);  DS = %.2f (p = %.3f)",
  tc_row$rho, tc_row$p_value,
  ds_row$rho, ds_row$p_value
)

# ---------- SCATTER PLOT (T2 vs T3, with per-group lines) ----------

p_cor <- ggplot(t2t3_by_khor %>% filter(Group %in% c("TC","DS")),
                aes(x = log2_T2, y = log2_T3, fill = Group)) +
  #geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey50") +
  geom_point(shape = 21, size = 3, alpha = 0.9,
             color = "black", stroke = 0.35) +
  # optional: add separate linear trends per group for visual reference
  geom_smooth(aes(color = Group),
              method = "lm", se = TRUE, linewidth = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = pal_grp, name = NULL) +
  scale_color_manual(values = pal_grp, guide = "none") +
  labs(
    title    = "Correlation of T2 vs T3 Ab titre (log2)",
    subtitle = subt_txt,
    x = "T2 Ab titre (log2)",
    y = "T3 Ab titre (log2)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title.position = "plot",
    legend.position = "right",
    legend.background = element_blank(),
    legend.key = element_rect(fill = NA, color = NA),
    axis.title   = element_text(size = 14),
    axis.text    = element_text(size = 13),
    plot.subtitle = element_text(size = 10)
  )

ggsave(file.path(out_dir, "PLOT_T2_vs_T3_titre_Spearman_byGroup.pdf"),
       p_cor, width = 6.4, height = 5.2, device = cairo_pdf)
ggsave(file.path(out_dir, "PLOT_T2_vs_T3_titre_Spearman_byGroup.png"),
       p_cor, width = 6.4, height = 5.2, dpi = 300)


message("Finished T2–T3 Spearman correlations; results in: ", out_dir)
