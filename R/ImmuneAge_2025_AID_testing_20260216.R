# ============================================================
# AID Sensitivity for ImmuneAge 2025 model (T1; no refitting)
# JOIN KEY = khorLabId (subject-level), recovered from STEP2_cache.rds designs
# Outputs: CSV tables + PDF plots + TXT report (NO PNG)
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
immune_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered"
ds_fp      <- file.path(immune_dir, "ds_PC1_Age_ControlAge_DiffAge.csv")
tc_fp      <- file.path(immune_dir, "controls_PC1_Age_ControlAge_DiffAge.csv")
cache2_fp  <- file.path(immune_dir, "STEP2_cache.rds")

aid_xlsx   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/Age_and_AID_20260216.xlsx"

out_dir <- file.path(immune_dir, "AID_sensitivity_20260216")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(ds_fp), file.exists(tc_fp), file.exists(cache2_fp), file.exists(aid_xlsx))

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

rmse_fun <- function(a, p) sqrt(mean((p - a)^2, na.rm = TRUE))

# Choose khorLabId column from a design table (literal matching, multiple fallbacks)
pick_khor_col <- function(nms) {
  candidates <- c("khorLabId", "KhorLabId", "khorLabID", "KhorLabID", "labid", "LabId", "labId")
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

# ----------------------------
# Read immune-age outputs (authoritative)
# ----------------------------
ds <- readr::read_csv(ds_fp, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    sex = norm_sex(sex),
    Age = suppressWarnings(as.numeric(Age)),
    ControlAge = suppressWarnings(as.numeric(ControlAge)),
    DiffAge = suppressWarnings(as.numeric(DiffAge))
  ) %>%
  filter(is.finite(Age), is.finite(ControlAge), is.finite(DiffAge), !is.na(sex)) %>%
  mutate(sex = factor(sex, levels = c("female","male")))

tc <- readr::read_csv(tc_fp, show_col_types = FALSE) %>%
  mutate(
    sampleName = as.character(sampleName),
    sex = norm_sex(sex),
    Age = suppressWarnings(as.numeric(Age)),
    ControlAge = suppressWarnings(as.numeric(ControlAge)),
    DiffAge = suppressWarnings(as.numeric(DiffAge))
  ) %>%
  filter(is.finite(Age), is.finite(ControlAge), is.finite(DiffAge), !is.na(sex)) %>%
  mutate(sex = factor(sex, levels = c("female","male")))

# ----------------------------
# Recover sampleName -> khorLabId from cached designs
# ----------------------------
cache2 <- readRDS(cache2_fp)
stopifnot("src_cache" %in% names(cache2))
src_cache <- cache2$src_cache
stopifnot(is.list(src_cache), length(src_cache) > 0)

# Build a mapping table from ALL designs (T1 only), keep distinct sampleName
map_list <- lapply(names(src_cache), function(sf) {
  des <- src_cache[[sf]]$design
  if (is.null(des)) return(NULL)
  
  nms <- names(des)
  khc <- pick_khor_col(nms)
  if (is.na(khc)) {
    stop("Could not find khorLabId column in design for file '", sf, "'. Columns include:\n  - ",
         paste(nms, collapse = " | "))
  }
  
  # timepoint column name used in your pipeline is timePoint
  if (!("sampleName" %in% nms) || !("timePoint" %in% nms)) {
    stop("Design for file '", sf, "' missing required columns sampleName/timePoint. Has:\n  - ",
         paste(nms, collapse = " | "))
  }
  
  des %>%
    transmute(
      sampleName = as.character(sampleName),
      timePoint  = as.character(timePoint),
      khorLabId  = as.character(.data[[khc]])
    ) %>%
    filter(timePoint == "T1") %>%
    select(sampleName, khorLabId)
})

map_tbl <- bind_rows(map_list) %>%
  filter(!is.na(sampleName), !is.na(khorLabId)) %>%
  distinct(sampleName, .keep_all = TRUE)

if (nrow(map_tbl) == 0) {
  stop("Recovered 0 sampleName->khorLabId mappings from STEP2_cache designs at T1.")
}

# Build a mapping table from ALL designs (T1 only)
map_all <- bind_rows(map_list) %>%
  dplyr::filter(!is.na(sampleName), !is.na(khorLabId))

# Guard ONLY if a sampleName maps to >1 distinct khorLabId (true conflict)
conflicts <- map_all %>%
  dplyr::group_by(sampleName) %>%
  dplyr::summarise(n_khor = dplyr::n_distinct(khorLabId), .groups = "drop") %>%
  dplyr::filter(n_khor > 1)

if (nrow(conflicts) > 0) {
  bad <- head(conflicts$sampleName, 10)
  stop(
    "Found sampleName -> multiple khorLabId conflicts (this would corrupt the join). Examples:\n  - ",
    paste(bad, collapse = "\n  - ")
  )
}

# Now safely dedupe to one row per sampleName (benign repeats across files)
map_tbl <- map_all %>%
  dplyr::distinct(sampleName, .keep_all = TRUE)

if (nrow(map_tbl) == 0) {
  stop("Recovered 0 sampleName->khorLabId mappings from STEP2_cache designs at T1.")
}

# Attach khorLabId to ds/tc
ds2 <- ds %>% left_join(map_tbl, by = "sampleName")
tc2 <- tc %>% left_join(map_tbl, by = "sampleName")

n_ds_k <- sum(!is.na(ds2$khorLabId))
n_tc_k <- sum(!is.na(tc2$khorLabId))
if (n_ds_k == 0) stop("0 DS rows got khorLabId after joining from designs. sampleName mismatch vs cache designs.")
if (n_tc_k == 0) stop("0 TC rows got khorLabId after joining from designs. sampleName mismatch vs cache designs.")

# ----------------------------
# Read AID sheet (now includes khorLabId)
# ----------------------------
aid <- readxl::read_excel(aid_xlsx) %>%
  mutate(
    Group     = as.character(Group),
    khorLabId = as.character(khorLabId),
    Sex       = norm_sex(Sex),
    Age_sheet = suppressWarnings(as.numeric(Age)),
    AID       = as.character(AID)
  ) %>%
  select(Group, khorLabId, Sex, Age_sheet, AID) %>%
  mutate(
    AID_clean = trimws(AID),
    AID_pos   = !is.na(AID_clean) & (AID_clean != "N"),
    Sex       = factor(Sex, levels = c("female","male"))
  )

stopifnot(all(c("Group","khorLabId","AID_pos") %in% names(aid)))

aid_ds <- aid %>% filter(Group == "DS")
aid_tc <- aid %>% filter(Group == "TC")

# Guard: duplicates by subject in AID sheet (should be 1 row per khorLabId)
dup_aid_ds <- aid_ds %>% count(khorLabId) %>% filter(!is.na(khorLabId), n > 1)
if (nrow(dup_aid_ds) > 0) {
  stop("Duplicate DS khorLabId rows in AID sheet. Examples: ",
       paste(head(dup_aid_ds$khorLabId, 10), collapse = ", "))
}

# ----------------------------
# Join DS predictions to DS AID labels by khorLabId
# ----------------------------
dsj <- ds2 %>%
  left_join(
    aid_ds %>% select(khorLabId, AID_clean, AID_pos, Sex, Age_sheet),
    by = "khorLabId"
  )

n_ds_total <- nrow(ds2)
n_ds_joined <- sum(!is.na(dsj$AID_pos))
n_ds_missing <- sum(is.na(dsj$AID_pos))

if (n_ds_joined == 0) {
  stop("Join failed: 0 DS samples matched AID sheet by khorLabId. Check khorLabId values in designs vs Excel.")
}

# Optional mismatch check: DS sex in immune table vs sheet Sex (where present)
sex_mismatch <- dsj %>%
  filter(!is.na(Sex), !is.na(sex)) %>%
  summarise(
    mismatch = sum(as.character(Sex) != as.character(sex)),
    n_compared = n()
  ) %>%
  as.list()

# ----------------------------
# Write joined tables
# ----------------------------
write_csv(dsj %>% arrange(khorLabId), file.path(out_dir, "DS_joined_with_AID_byKhorLabId.csv"))
write_csv(tc2 %>% arrange(khorLabId), file.path(out_dir, "TC_predictions_withKhorLabId.csv"))
write_csv(map_tbl %>% arrange(sampleName), file.path(out_dir, "map_sampleName_to_khorLabId_T1.csv"))

# ----------------------------
# DS-only tests: AID enrichment by sex (subject-level)
# ----------------------------
# Use aid_ds for subject-level distribution (cleanest)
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

# ----------------------------
# DS-only tests: does AID shift DiffAge / ControlAge?
# NOTE: dsj may contain multiple tests per subject; we must aggregate to subject-level.
# Strategy: collapse to ONE row per khorLabId using median across that subject's tests.
# ----------------------------
ds_subj <- dsj %>%
  filter(!is.na(AID_pos), !is.na(khorLabId)) %>%
  group_by(khorLabId) %>%
  summarise(
    sex = dplyr::first(sex),            # from immune table (per test, but should be stable)
    Age = median(Age, na.rm = TRUE),
    ControlAge = median(ControlAge, na.rm = TRUE),
    DiffAge = median(DiffAge, na.rm = TRUE),
    AID_pos = dplyr::first(AID_pos),
    AID_clean = dplyr::first(AID_clean),
    n_tests = dplyr::n(),
    .groups = "drop"
  ) %>%
  mutate(
    AID_pos = factor(AID_pos, levels = c(FALSE, TRUE)),
    sex = factor(sex, levels = c("female","male"))
  )

write_csv(ds_subj %>% arrange(khorLabId), file.path(out_dir, "DS_subjectLevel_medians_withAID.csv"))

wilc_diff <- tryCatch(wilcox.test(DiffAge ~ AID_pos, data = ds_subj)$p.value, error = function(e) NA_real_)
wilc_ctrl <- tryCatch(wilcox.test(ControlAge ~ AID_pos, data = ds_subj)$p.value, error = function(e) NA_real_)

fit_diff <- tryCatch(lm(DiffAge ~ AID_pos + sex + Age, data = ds_subj), error = function(e) NULL)
fit_ctrl <- tryCatch(lm(ControlAge ~ AID_pos + sex + Age, data = ds_subj), error = function(e) NULL)

fit_diff_int <- tryCatch(lm(DiffAge ~ AID_pos * sex + Age, data = ds_subj), error = function(e) NULL)
fit_ctrl_int <- tryCatch(lm(ControlAge ~ AID_pos * sex + Age, data = ds_subj), error = function(e) NULL)

med_tbl <- ds_subj %>%
  group_by(AID_pos) %>%
  summarise(
    n = n(),
    med_DiffAge = median(DiffAge, na.rm = TRUE),
    med_ControlAge = median(ControlAge, na.rm = TRUE),
    .groups = "drop"
  )

delta_med_diff <- (med_tbl$med_DiffAge[med_tbl$AID_pos == "TRUE"] -
                     med_tbl$med_DiffAge[med_tbl$AID_pos == "FALSE"])
delta_med_ctrl <- (med_tbl$med_ControlAge[med_tbl$AID_pos == "TRUE"] -
                     med_tbl$med_ControlAge[med_tbl$AID_pos == "FALSE"])

# ----------------------------
# Sensitivity: DS vs TC DiffAge with/without DS AID+
# Also subject-level collapse to avoid per-test pseudo-replication.
# ----------------------------
tc_subj <- tc2 %>%
  filter(!is.na(khorLabId)) %>%
  group_by(khorLabId) %>%
  summarise(
    Age = median(Age, na.rm = TRUE),
    ControlAge = median(ControlAge, na.rm = TRUE),
    DiffAge = median(DiffAge, na.rm = TRUE),
    n_tests = n(),
    .groups = "drop"
  )

write_csv(tc_subj %>% arrange(khorLabId), file.path(out_dir, "TC_subjectLevel_medians.csv"))

ds_all <- ds_subj %>% transmute(Group = "DS", DiffAge) %>% filter(is.finite(DiffAge))
tc_all <- tc_subj %>% transmute(Group = "TC", DiffAge) %>% filter(is.finite(DiffAge))
ds_aidneg <- ds_subj %>% filter(AID_pos == "FALSE") %>% transmute(Group = "DS", DiffAge)

p_ds_vs_tc_all <- tryCatch(wilcox.test(DiffAge ~ Group, data = bind_rows(tc_all, ds_all))$p.value,
                           error = function(e) NA_real_)
p_dsAidneg_vs_tc <- tryCatch(wilcox.test(DiffAge ~ Group, data = bind_rows(tc_all, ds_aidneg))$p.value,
                             error = function(e) NA_real_)

med_ds <- median(ds_all$DiffAge, na.rm = TRUE)
med_tc <- median(tc_all$DiffAge, na.rm = TRUE)
med_dsAidneg <- median(ds_aidneg$DiffAge, na.rm = TRUE)

delta_ds_tc_all <- med_ds - med_tc
delta_ds_tc_aidneg <- med_dsAidneg - med_tc

# ----------------------------
# Results table (single CSV)
# ----------------------------
res <- tibble::tibble(
  metric = c(
    "DS join (per-test table): n_rows_DS_predictions",
    "DS join (per-test table): n_rows_matched_AID",
    "DS join (per-test table): n_rows_missing_AID",
    "Sex mismatch (immune vs sheet) count (where sheet Sex present)",
    "Sex mismatch n compared",
    "DS subjects (collapsed): n_subjects_total_matched",
    "DS: Fisher AID_pos ~ sex p (subject-level from sheet)",
    "DS: Wilcoxon DiffAge ~ AID_pos p (subject-level)",
    "DS: Wilcoxon ControlAge ~ AID_pos p (subject-level)",
    "DS: Δ median DiffAge (AID+ − AID−) subject-level",
    "DS: Δ median ControlAge (AID+ − AID−) subject-level",
    "DS vs TC: Wilcoxon DiffAge (all DS) p (subject-level)",
    "DS vs TC: Δ median DiffAge (DS − TC) all DS (subject-level)",
    "DS(AID−) vs TC: Wilcoxon DiffAge p (subject-level)",
    "DS(AID−) vs TC: Δ median DiffAge (DS − TC) DS(AID−) (subject-level)"
  ),
  value = c(
    n_ds_total,
    n_ds_joined,
    n_ds_missing,
    sex_mismatch$mismatch,
    sex_mismatch$n_compared,
    nrow(ds_subj),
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

write_csv(res, file.path(out_dir, "AID_sensitivity_tests_subjectLevel.csv"))

# ----------------------------
# Text report with model summaries
# ----------------------------
sink(file.path(out_dir, "AID_sensitivity_report_subjectLevel.txt"))
cat("AID sensitivity analysis (T1) — subject-level join on khorLabId\n")
cat("Outputs: ", out_dir, "\n\n", sep = "")

cat("JOIN SUMMARY (per-test DS predictions -> AID by khorLabId):\n")
cat("  DS prediction rows: ", n_ds_total, "\n", sep = "")
cat("  matched AID rows:   ", n_ds_joined, "\n", sep = "")
cat("  missing AID rows:   ", n_ds_missing, "\n\n", sep = "")

cat("Sex mismatch (immune table vs sheet Sex, where sheet provided): ",
    sex_mismatch$mismatch, " / ", sex_mismatch$n_compared, "\n\n", sep = "")

cat("DS: AID enrichment by sex (subject-level from AID sheet)\n")
print(m)
if (!is.null(fisher_res)) {
  cat("\nFisher test p = ", signif(fisher_res$p.value, 4), "\n\n", sep = "")
} else {
  cat("\nFisher test failed.\n\n")
}

cat("DS SUBJECT-LEVEL (median across tests per khorLabId):\n")
cat("  n subjects matched: ", nrow(ds_subj), "\n\n", sep = "")

cat("DS: Effect of AID on DiffAge / ControlAge (subject-level)\n")
cat("Wilcoxon DiffAge ~ AID_pos p = ", signif(wilc_diff, 4), "\n", sep = "")
cat("Wilcoxon ControlAge ~ AID_pos p = ", signif(wilc_ctrl, 4), "\n\n", sep = "")
cat("Medians by AID_pos:\n")
print(med_tbl)
cat("\nΔ median DiffAge (AID+ − AID−) = ", sprintf("%+.3f", delta_med_diff), "\n", sep = "")
cat("Δ median ControlAge (AID+ − AID−) = ", sprintf("%+.3f", delta_med_ctrl), "\n\n", sep = "")

cat("Linear models (DS only, subject-level):\n\n")
cat("lm(DiffAge ~ AID_pos + sex + Age)\n")
if (!is.null(fit_diff)) print(summary(fit_diff)) else cat("Model failed.\n")
cat("\n\nlm(ControlAge ~ AID_pos + sex + Age)\n")
if (!is.null(fit_ctrl)) print(summary(fit_ctrl)) else cat("Model failed.\n")

cat("\n\nInteraction checks:\n")
cat("\nlm(DiffAge ~ AID_pos * sex + Age)\n")
if (!is.null(fit_diff_int)) print(summary(fit_diff_int)) else cat("Model failed.\n")
cat("\n\nlm(ControlAge ~ AID_pos * sex + Age)\n")
if (!is.null(fit_ctrl_int)) print(summary(fit_ctrl_int)) else cat("Model failed.\n")

cat("\n\nSensitivity: DS vs TC on DiffAge (subject-level)\n")
cat("  Wilcoxon (all DS vs TC) p = ", signif(p_ds_vs_tc_all, 4), "\n", sep = "")
cat("  Δ median DiffAge (DS − TC), all DS = ", sprintf("%+.3f", delta_ds_tc_all), "\n", sep = "")
cat("  Wilcoxon (DS AID− only vs TC) p = ", signif(p_dsAidneg_vs_tc, 4), "\n", sep = "")
cat("  Δ median DiffAge (DS − TC), DS AID− only = ", sprintf("%+.3f", delta_ds_tc_aidneg), "\n", sep = "")
sink()

# ----------------------------
# Plots (PDF only) — subject-level DS only
# ----------------------------
base_size <- 10
axis_lw   <- 0.20
plot_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black"),
    plot.title.position = "plot"
  )

p_diff <- ggplot(ds_subj, aes(x = AID_pos, y = DiffAge)) +
  geom_point(shape = 16, size = 3.6, alpha = 0.95,
             position = position_jitter(width = 0.12, height = 0)) +
  geom_boxplot(outlier.shape = NA, fill = NA, color = "black", width = 0.55, linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
  labs(
    title = "DS (subject-level): DiffAge by autoimmune disease status",
    subtitle = paste0("Wilcoxon p = ", formatC(wilc_diff, format = "g", digits = 3),
                      " | Δ median (AID+ − AID−) = ", sprintf("%+.2f", delta_med_diff), " years"),
    x = "AID_pos (FALSE = no AID, TRUE = AID)",
    y = "DiffAge (ControlAge − Age)"
  ) +
  plot_theme

ggsave(file.path(out_dir, "plot_DS_subjectLevel_DiffAge_by_AIDpos.pdf"),
       p_diff, width = 6.8, height = 5.2, device = cairo_pdf)

p_ctrlage <- ggplot(ds_subj, aes(x = AID_pos, y = ControlAge)) +
  geom_point(shape = 16, size = 3.6, alpha = 0.95,
             position = position_jitter(width = 0.12, height = 0)) +
  geom_boxplot(outlier.shape = NA, fill = NA, color = "black", width = 0.55, linewidth = 0.45) +
  labs(
    title = "DS (subject-level): ControlAge by autoimmune disease status",
    subtitle = paste0("Wilcoxon p = ", formatC(wilc_ctrl, format = "g", digits = 3),
                      " | Δ median (AID+ − AID−) = ", sprintf("%+.2f", delta_med_ctrl), " years"),
    x = "AID_pos (FALSE = no AID, TRUE = AID)",
    y = "ControlAge (predicted years)"
  ) +
  plot_theme

ggsave(file.path(out_dir, "plot_DS_subjectLevel_ControlAge_by_AIDpos.pdf"),
       p_ctrlage, width = 6.8, height = 5.2, device = cairo_pdf)

p_diff_sex <- ggplot(ds_subj, aes(x = AID_pos, y = DiffAge)) +
  geom_point(shape = 16, size = 3.4, alpha = 0.95,
             position = position_jitter(width = 0.12, height = 0)) +
  geom_boxplot(outlier.shape = NA, fill = NA, color = "black", width = 0.55, linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey45") +
  facet_wrap(~ sex) +
  labs(
    title = "DS (subject-level): DiffAge by AID status, split by sex",
    subtitle = "If AID is confounding sex effects, this shows it (subject-level)",
    x = "AID_pos",
    y = "DiffAge (ControlAge − Age)"
  ) +
  plot_theme

ggsave(file.path(out_dir, "plot_DS_subjectLevel_DiffAge_by_AIDpos_facetSex.pdf"),
       p_diff_sex, width = 8.2, height = 5.2, device = cairo_pdf)

message("Done. Wrote CSV tables + PDF plots + TXT report to: ", out_dir)
