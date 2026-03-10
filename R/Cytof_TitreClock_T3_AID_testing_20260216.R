# ============================================================
# AID Sensitivity for TitreClock (T3; no refitting)
# - Uses existing outputs:
#     tc_PC1_log2Titre_ControlTitre_DiffT3.csv
#     ds_PC1_log2Titre_ControlTitre_DiffT3.csv
# - Adds khorLabId via titre_csv (source of truth)
# - Joins AID by khorLabId (subject-level)
# - Tests DS-only AID influence on:
#     ControlTitre, DiffT3_titre
# - Sensitivity: DS vs TC DiffT3_titre with/without DS AID+
# - Outputs: CSV + PDF + TXT (NO PNG)
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readxl)
})

# ----------------------------
# Paths
# ----------------------------
root_out  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered"
clock_dir <- file.path(root_out, "TitreClock")

tc_out <- file.path(clock_dir, "tc_PC1_log2Titre_ControlTitre_DiffT3.csv")
ds_out <- file.path(clock_dir, "ds_PC1_log2Titre_ControlTitre_DiffT3.csv")

titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"
aid_xlsx  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/Age_and_AID_20260216.xlsx"

out_dir <- file.path(clock_dir, "AID_sensitivity_20260216")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(tc_out), file.exists(ds_out), file.exists(titre_csv), file.exists(aid_xlsx))

# ----------------------------
# Helpers (no regex)
# ----------------------------
norm_sex <- function(x) {
  v <- tolower(trimws(as.character(x)))
  v[v %in% c("f","female")] <- "female"
  v[v %in% c("m","male")]   <- "male"
  v[!(v %in% c("female","male"))] <- NA_character_
  v
}

# ----------------------------
# Read existing TitreClock outputs (authoritative)
# ----------------------------
tc <- readr::read_csv(tc_out, show_col_types = FALSE) %>%
  mutate(
    sampleName   = as.character(sampleName),
    PC1          = suppressWarnings(as.numeric(PC1)),
    log2_titre   = suppressWarnings(as.numeric(log2_titre)),
    ControlTitre = suppressWarnings(as.numeric(ControlTitre)),
    DiffT3_titre = suppressWarnings(as.numeric(DiffT3_titre))
  ) %>%
  filter(is.finite(PC1), is.finite(log2_titre), is.finite(ControlTitre), is.finite(DiffT3_titre))

ds <- readr::read_csv(ds_out, show_col_types = FALSE) %>%
  mutate(
    sampleName   = as.character(sampleName),
    PC1          = suppressWarnings(as.numeric(PC1)),
    log2_titre   = suppressWarnings(as.numeric(log2_titre)),
    ControlTitre = suppressWarnings(as.numeric(ControlTitre)),
    DiffT3_titre = suppressWarnings(as.numeric(DiffT3_titre))
  ) %>%
  filter(is.finite(PC1), is.finite(log2_titre), is.finite(ControlTitre), is.finite(DiffT3_titre))

# ----------------------------
# Bring in khorLabId (+ Age/Group if you want) from titre_csv
# ----------------------------
titre_map <- readr::read_csv(titre_csv, show_col_types = FALSE) %>%
  transmute(
    sampleName = as.character(sampleName),
    Group      = as.character(Group),
    khorLabId  = as.character(khorLabId),
    Age        = suppressWarnings(as.numeric(Age))
  ) %>%
  distinct(sampleName, .keep_all = TRUE)

# Guards: mapping coverage
tc2 <- tc %>% left_join(titre_map, by = "sampleName")
ds2 <- ds %>% left_join(titre_map, by = "sampleName")

if (sum(!is.na(tc2$khorLabId)) == 0) stop("0 TC rows mapped to khorLabId via titre_csv. sampleName mismatch.")
if (sum(!is.na(ds2$khorLabId)) == 0) stop("0 DS rows mapped to khorLabId via titre_csv. sampleName mismatch.")

# If duplicates by subject exist (shouldn't here, but safe), collapse to subject-level median
tc_subj <- tc2 %>%
  filter(!is.na(khorLabId)) %>%
  group_by(khorLabId) %>%
  summarise(
    Age        = median(Age, na.rm = TRUE),
    log2_titre = median(log2_titre, na.rm = TRUE),
    ControlTitre = median(ControlTitre, na.rm = TRUE),
    DiffT3_titre = median(DiffT3_titre, na.rm = TRUE),
    n_tests    = n(),
    .groups = "drop"
  )

ds_subj <- ds2 %>%
  filter(!is.na(khorLabId)) %>%
  group_by(khorLabId) %>%
  summarise(
    Age        = median(Age, na.rm = TRUE),
    log2_titre = median(log2_titre, na.rm = TRUE),
    ControlTitre = median(ControlTitre, na.rm = TRUE),
    DiffT3_titre = median(DiffT3_titre, na.rm = TRUE),
    n_tests    = n(),
    .groups = "drop"
  )

# ----------------------------
# Read AID sheet (subject-level)
# ----------------------------
aid <- readxl::read_excel(aid_xlsx) %>%
  mutate(
    Group     = as.character(Group),
    khorLabId = as.character(khorLabId),
    Sex       = norm_sex(Sex),
    Age_sheet = suppressWarnings(as.numeric(Age)),
    AID       = as.character(AID),
    AID_clean = trimws(AID),
    AID_pos   = !is.na(AID_clean) & (AID_clean != "N"),
    Sex       = factor(Sex, levels = c("female","male"))
  ) %>%
  select(Group, khorLabId, Sex, Age_sheet, AID_clean, AID_pos)

aid_ds <- aid %>% filter(Group == "DS")
aid_tc <- aid %>% filter(Group == "TC")

# Guard: AID sheet should be 1 row per khorLabId per group
dup_aid_ds <- aid_ds %>% count(khorLabId) %>% filter(!is.na(khorLabId), n > 1)
if (nrow(dup_aid_ds) > 0) {
  stop("Duplicate DS khorLabId rows in AID sheet. Examples: ",
       paste(head(dup_aid_ds$khorLabId, 10), collapse = ", "))
}

# ----------------------------
# Join AID into subject-level TitreClock tables
# ----------------------------
dsj <- ds_subj %>%
  left_join(aid_ds %>% select(khorLabId, AID_clean, AID_pos, Sex), by = "khorLabId")

# Join completeness
n_ds_total   <- nrow(ds_subj)
n_ds_joined  <- sum(!is.na(dsj$AID_pos))
n_ds_missing <- sum(is.na(dsj$AID_pos))
if (n_ds_joined == 0) stop("Join failed: 0 DS subjects matched AID sheet by khorLabId.")

# Keep only DS with AID labels for AID tests
ds_use <- dsj %>%
  filter(!is.na(AID_pos)) %>%
  mutate(
    AID_pos = factor(AID_pos, levels = c(FALSE, TRUE)),
    Sex     = factor(Sex, levels = c("female","male"))
  )

# ----------------------------
# Tests
# ----------------------------

# (1) DS: AID enrichment by sex (subject-level)
mat_fisher <- aid_ds %>%
  filter(!is.na(Sex), !is.na(AID_pos)) %>%
  mutate(Sex = factor(Sex, levels = c("female","male"))) %>%
  count(Sex, AID_pos) %>%
  tidyr::complete(Sex, AID_pos, fill = list(n = 0)) %>%
  arrange(Sex, AID_pos)

m <- matrix(mat_fisher$n, nrow = 2, byrow = TRUE,
            dimnames = list(sex = c("female","male"),
                            AID_pos = c("FALSE","TRUE")))

fisher_res <- tryCatch(fisher.test(m), error = function(e) NULL)

# (2) DS-only: Wilcoxon
wilc_diff  <- tryCatch(wilcox.test(DiffT3_titre ~ AID_pos, data = ds_use)$p.value, error = function(e) NA_real_)
wilc_ctrl  <- tryCatch(wilcox.test(ControlTitre ~ AID_pos, data = ds_use)$p.value, error = function(e) NA_real_)

# (3) DS-only: LM (include Sex; include Age if finite and not all missing)
has_age <- all(is.finite(ds_use$Age))
fit_diff <- if (has_age) {
  tryCatch(lm(DiffT3_titre ~ AID_pos + Sex + Age, data = ds_use), error = function(e) NULL)
} else {
  tryCatch(lm(DiffT3_titre ~ AID_pos + Sex, data = ds_use), error = function(e) NULL)
}

fit_ctrl <- if (has_age) {
  tryCatch(lm(ControlTitre ~ AID_pos + Sex + Age, data = ds_use), error = function(e) NULL)
} else {
  tryCatch(lm(ControlTitre ~ AID_pos + Sex, data = ds_use), error = function(e) NULL)
}

fit_diff_int <- if (has_age) {
  tryCatch(lm(DiffT3_titre ~ AID_pos * Sex + Age, data = ds_use), error = function(e) NULL)
} else {
  tryCatch(lm(DiffT3_titre ~ AID_pos * Sex, data = ds_use), error = function(e) NULL)
}

# Effect sizes (medians)
med_tbl <- ds_use %>%
  group_by(AID_pos) %>%
  summarise(
    n = n(),
    med_DiffT3 = median(DiffT3_titre, na.rm = TRUE),
    med_ControlTitre = median(ControlTitre, na.rm = TRUE),
    .groups = "drop"
  )

delta_med_diff <- (med_tbl$med_DiffT3[med_tbl$AID_pos == "TRUE"] -
                     med_tbl$med_DiffT3[med_tbl$AID_pos == "FALSE"])
delta_med_ctrl <- (med_tbl$med_ControlTitre[med_tbl$AID_pos == "TRUE"] -
                     med_tbl$med_ControlTitre[med_tbl$AID_pos == "FALSE"])

# (4) Sensitivity: DS vs TC DiffT3 with/without DS AID+
tc_all <- tc_subj %>% transmute(Group = "TC", DiffT3_titre) %>% filter(is.finite(DiffT3_titre))
ds_all <- ds_subj %>% transmute(Group = "DS", DiffT3_titre) %>% filter(is.finite(DiffT3_titre))
ds_aidneg <- ds_use %>% filter(AID_pos == "FALSE") %>% transmute(Group = "DS", DiffT3_titre)

p_ds_vs_tc_all <- tryCatch(wilcox.test(DiffT3_titre ~ Group, data = bind_rows(tc_all, ds_all))$p.value,
                           error = function(e) NA_real_)
p_dsAidneg_vs_tc <- tryCatch(wilcox.test(DiffT3_titre ~ Group, data = bind_rows(tc_all, ds_aidneg))$p.value,
                             error = function(e) NA_real_)

med_ds <- median(ds_all$DiffT3_titre, na.rm = TRUE)
med_tc <- median(tc_all$DiffT3_titre, na.rm = TRUE)
med_dsAidneg <- median(ds_aidneg$DiffT3_titre, na.rm = TRUE)

delta_ds_tc_all <- med_ds - med_tc
delta_ds_tc_aidneg <- med_dsAidneg - med_tc

# ----------------------------
# Write outputs (tables)
# ----------------------------
write_csv(titre_map %>% arrange(sampleName), file.path(out_dir, "map_sampleName_to_khorLabId_fromTitreCSV.csv"))
write_csv(ds2 %>% arrange(khorLabId, sampleName), file.path(out_dir, "DS_perSample_TitreClock_withKhorLabId.csv"))
write_csv(tc2 %>% arrange(khorLabId, sampleName), file.path(out_dir, "TC_perSample_TitreClock_withKhorLabId.csv"))

write_csv(ds_subj %>% arrange(khorLabId), file.path(out_dir, "DS_subjectLevel_TitreClock_medians.csv"))
write_csv(tc_subj %>% arrange(khorLabId), file.path(out_dir, "TC_subjectLevel_TitreClock_medians.csv"))
write_csv(dsj %>% arrange(khorLabId), file.path(out_dir, "DS_subjectLevel_TitreClock_joinedAID.csv"))

res <- tibble::tibble(
  metric = c(
    "DS subjects (TitreClock) total",
    "DS subjects matched AID",
    "DS subjects missing AID",
    "DS: Fisher AID_pos ~ sex p (from AID sheet)",
    "DS: Wilcoxon DiffT3_titre ~ AID_pos p",
    "DS: Wilcoxon ControlTitre ~ AID_pos p",
    "DS: Δ median DiffT3_titre (AID+ − AID−)",
    "DS: Δ median ControlTitre (AID+ − AID−)",
    "DS vs TC: Wilcoxon DiffT3_titre (all DS) p",
    "DS vs TC: Δ median DiffT3_titre (DS − TC) all DS",
    "DS(AID−) vs TC: Wilcoxon DiffT3_titre p",
    "DS(AID−) vs TC: Δ median DiffT3_titre (DS − TC) DS(AID−)"
  ),
  value = c(
    n_ds_total,
    n_ds_joined,
    n_ds_missing,
    if (is.null(fisher_res)) NA_real_ else unname(fisher_res$p.value),
    wilc_diff,
    wilc_ctrl,
    delta_med_diff,
    delta_med_ctrl,
    p_ds_vs_tc_all,
    delta_ds_tc_all,
    p_dsAidneg_vs_tc,
    delta_ds_tc_aidneg
  )
)
write_csv(res, file.path(out_dir, "AID_sensitivity_TitreClock_tests.csv"))

# ----------------------------
# Text report (model summaries)
# ----------------------------
sink(file.path(out_dir, "AID_sensitivity_TitreClock_report.txt"))
cat("AID sensitivity analysis — TitreClock (T3)\n")
cat("Outputs: ", out_dir, "\n\n", sep = "")

cat("JOIN SUMMARY (DS subject-level TitreClock -> AID by khorLabId):\n")
cat("  DS subjects total:     ", n_ds_total, "\n", sep = "")
cat("  DS matched to AID:     ", n_ds_joined, "\n", sep = "")
cat("  DS missing AID label:  ", n_ds_missing, "\n\n", sep = "")

cat("DS: AID enrichment by sex (subject-level from AID sheet)\n")
print(m)
if (!is.null(fisher_res)) cat("\nFisher p = ", signif(fisher_res$p.value, 4), "\n\n", sep = "")

cat("DS-only: AID effect on TitreClock endpoints\n")
cat("Wilcoxon DiffT3_titre ~ AID_pos p = ", signif(wilc_diff, 4), "\n", sep = "")
cat("Wilcoxon ControlTitre ~ AID_pos p = ", signif(wilc_ctrl, 4), "\n\n", sep = "")
cat("Medians by AID_pos:\n")
print(med_tbl)
cat("\nΔ median DiffT3_titre (AID+ − AID−) = ", sprintf("%+.4f", delta_med_diff), "\n", sep = "")
cat("Δ median ControlTitre (AID+ − AID−) = ", sprintf("%+.4f", delta_med_ctrl), "\n\n", sep = "")

cat("Linear models (DS only):\n\n")
cat("DiffT3 model:\n")
if (!is.null(fit_diff)) print(summary(fit_diff)) else cat("Model failed.\n")
cat("\nControlTitre model:\n")
if (!is.null(fit_ctrl)) print(summary(fit_ctrl)) else cat("Model failed.\n")
cat("\nInteraction check (DiffT3):\n")
if (!is.null(fit_diff_int)) print(summary(fit_diff_int)) else cat("Model failed.\n")

cat("\nSensitivity: DS vs TC on DiffT3_titre\n")
cat("  Wilcoxon (all DS vs TC) p = ", signif(p_ds_vs_tc_all, 4), "\n", sep = "")
cat("  Δ median DiffT3_titre (DS − TC), all DS = ", sprintf("%+.4f", delta_ds_tc_all), "\n", sep = "")
cat("  Wilcoxon (DS AID− only vs TC) p = ", signif(p_dsAidneg_vs_tc, 4), "\n", sep = "")
cat("  Δ median DiffT3_titre (DS − TC), DS AID− only = ", sprintf("%+.4f", delta_ds_tc_aidneg), "\n", sep = "")
sink()

# ----------------------------
# Plots (PDF only)
# ----------------------------
base_size <- 10
axis_lw   <- 0.20
plot_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black"),
    plot.title.position = "plot"
  )

# DiffT3 by AID
p_diff <- ggplot(ds_use, aes(x = AID_pos, y = DiffT3_titre)) +
  geom_point(shape = 16, size = 3.6, alpha = 0.95,
             position = position_jitter(width = 0.12, height = 0)) +
  geom_boxplot(outlier.shape = NA, fill = NA, color = "black", width = 0.55, linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
  labs(
    title = "DS (subject-level): DiffT3_titre by autoimmune disease status",
    subtitle = paste0("Wilcoxon p = ", formatC(wilc_diff, format = "g", digits = 3),
                      " | Δ median (AID+ − AID−) = ", sprintf("%+.3f", delta_med_diff)),
    x = "AID_pos (FALSE = no AID, TRUE = AID)",
    y = "DiffT3_titre (ControlTitre − log2_titre)"
  ) +
  plot_theme
ggsave(file.path(out_dir, "plot_DS_subjectLevel_DiffT3_by_AIDpos.pdf"),
       p_diff, width = 7.0, height = 5.2, device = cairo_pdf)

# ControlTitre by AID
p_ctrl <- ggplot(ds_use, aes(x = AID_pos, y = ControlTitre)) +
  geom_point(shape = 16, size = 3.6, alpha = 0.95,
             position = position_jitter(width = 0.12, height = 0)) +
  geom_boxplot(outlier.shape = NA, fill = NA, color = "black", width = 0.55, linewidth = 0.45) +
  labs(
    title = "DS (subject-level): ControlTitre by autoimmune disease status",
    subtitle = paste0("Wilcoxon p = ", formatC(wilc_ctrl, format = "g", digits = 3),
                      " | Δ median (AID+ − AID−) = ", sprintf("%+.3f", delta_med_ctrl)),
    x = "AID_pos (FALSE = no AID, TRUE = AID)",
    y = "ControlTitre (predicted log2 titre)"
  ) +
  plot_theme
ggsave(file.path(out_dir, "plot_DS_subjectLevel_ControlTitre_by_AIDpos.pdf"),
       p_ctrl, width = 7.0, height = 5.2, device = cairo_pdf)

# DiffT3 by AID, split by sex (sheet sex)
p_diff_sex <- ggplot(ds_use, aes(x = AID_pos, y = DiffT3_titre)) +
  geom_point(shape = 16, size = 3.4, alpha = 0.95,
             position = position_jitter(width = 0.12, height = 0)) +
  geom_boxplot(outlier.shape = NA, fill = NA, color = "black", width = 0.55, linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
  facet_wrap(~ Sex) +
  labs(
    title = "DS (subject-level): DiffT3_titre by AID status, split by sex",
    subtitle = "Quick visual check for sex-confounding",
    x = "AID_pos",
    y = "DiffT3_titre (ControlTitre − log2_titre)"
  ) +
  plot_theme
ggsave(file.path(out_dir, "plot_DS_subjectLevel_DiffT3_by_AIDpos_facetSex.pdf"),
       p_diff_sex, width = 8.4, height = 5.2, device = cairo_pdf)

message("Done. Wrote CSV tables + PDF plots + TXT report to: ", out_dir)
