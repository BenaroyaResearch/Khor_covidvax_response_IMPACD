# ==================================================================================================
# T2 TitreClock (TC PCA->PC1->log2_titre) + Predicted-vs-Observed (TC fit + DS refit) + Residuals
# Cold runnable, single script
# ==================================================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(stringr)
})

# -----------------------------
# 0) CONFIG: paths
# -----------------------------
counts_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"

tc_hits_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal_FDRglobal_lt_0.05.csv"

t2_titre_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T2_titre_linearRegression/CHECK_T2_titre_mapping_Chronological_model.csv"

out_root <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/TitreClock"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

plots_dir <- file.path(out_root, "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# plotting palette
pal_group <- c(TC = "#0533ff", DS = "#ff2600")

# -----------------------------
# 1) Helpers
# -----------------------------
load_rdata_safe <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  
  get_obj <- function(nm) {
    if (exists(nm, envir = e)) return(get(nm, envir = e))
    if (exists("matrices", envir = e) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
    stop("Required object '", nm, "' not found in: ", basename(path))
  }
  
  list(
    pctParent = get_obj("pctParent"),
    design    = get_obj("design")
  )
}

rmse <- function(obs, pred) {
  sqrt(mean((obs - pred)^2, na.rm = TRUE))
}

safe_filename <- function(x) {
  # no regex-heavy transforms; keep it simple and deterministic
  x <- gsub("/", "_", x, fixed = TRUE)
  x <- gsub(" ", "_", x, fixed = TRUE)
  x <- gsub(":", "-", x, fixed = TRUE)
  x <- gsub(",", "_", x, fixed = TRUE)
  x
}

fmt_p <- function(p, digits = 3) {
  if (!is.finite(p)) return("NA")
  # clamp to [0,1] so we never print nonsense
  p <- max(min(p, 1), 0)
  format.pval(p, digits = digits, eps = 1e-300)
}

theme_pub <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 2),
      plot.subtitle = element_text(size = base_size),
      axis.title    = element_text(size = base_size + 1),
      axis.text     = element_text(size = base_size),
      legend.text   = element_text(size = base_size),
      plot.margin   = margin(t = 14, r = 10, b = 8, l = 10)
    )
}

# -----------------------------
# 2) Read inputs (source-of-truth)
# -----------------------------
stopifnot(file.exists(tc_hits_path), file.exists(t2_titre_path))

tc_hits <- readr::read_csv(tc_hits_path, show_col_types = FALSE) %>%
  mutate(file = as.character(file),
         subset = as.character(subset)) %>%
  distinct(file, subset, .keep_all = TRUE)

# T2 titre table (source of truth)
t2_tbl <- readr::read_csv(t2_titre_path, show_col_types = FALSE) %>%
  mutate(
    Group      = as.character(Group),
    sampleName = as.character(sampleName),
    khorLabId  = as.character(khorLabId),
    log2_titre = as.numeric(log2_titre)
  )

stopifnot(all(c("Group","sampleName","khorLabId","log2_titre") %in% names(t2_tbl)))

tc_samples_all <- t2_tbl %>% filter(Group == "TC") %>% pull(sampleName) %>% unique()
ds_samples_all <- t2_tbl %>% filter(Group == "DS") %>% pull(sampleName) %>% unique()

if (length(tc_samples_all) == 0) stop("No TC samples found in T2 titre table.")
# DS can be empty; we will still run TC-only pieces if so.

# -----------------------------
# 3) Scan relevant Rdata objects; collect per-file T1 sample lists
#    and cache pctParent matrices
# -----------------------------
files_needed <- unique(tc_hits$file)

src_cache <- setNames(vector("list", length(files_needed)), files_needed)

for (sf in files_needed) {
  rdata_path <- file.path(counts_dir, paste0(sf, ".Rdata"))
  if (!file.exists(rdata_path)) {
    stop("Missing Rdata for file '", sf, "': ", rdata_path)
  }
  
  lst <- load_rdata_safe(rdata_path)
  
  des <- lst$design %>%
    mutate(sampleName = as.character(sampleName),
           timePoint  = as.character(timePoint))
  
  if (!("timePoint" %in% names(des))) stop("design missing 'timePoint' in: ", sf)
  if (!("sampleName" %in% names(des))) stop("design missing 'sampleName' in: ", sf)
  
  t1_samples <- des %>% filter(timePoint == "T1") %>% pull(sampleName) %>% unique()
  
  tc_t1 <- intersect(t1_samples, tc_samples_all)
  ds_t1 <- intersect(t1_samples, ds_samples_all)
  
  src_cache[[sf]] <- list(
    pct = lst$pctParent,
    tc  = tc_t1,
    ds  = ds_t1
  )
}

# -----------------------------
# 4) Define the sample columns used for matrices
#    You requested: TC complete cases per feature.
#    Practical interpretation here: use the TC sample intersection across all relevant files,
#    then drop any feature with missing values across those TC samples.
# -----------------------------
tc_lists <- lapply(src_cache, `[[`, "tc")
tc_lists <- tc_lists[lengths(tc_lists) > 0]

if (length(tc_lists) == 0) stop("No TC@T1 samples found across the relevant Rdata files.")

tc_cols <- Reduce(intersect, tc_lists)
if (length(tc_cols) < 3) {
  stop("Too few TC samples after intersecting across files (n = ", length(tc_cols), ").")
}

# DS columns: do the same intersection approach for consistency; allow DS to be empty.
ds_cols <- character()
ds_lists <- lapply(src_cache, `[[`, "ds")
ds_lists <- ds_lists[lengths(ds_lists) > 0]
if (length(ds_lists) > 0) {
  ds_cols <- Reduce(intersect, ds_lists)
}

# -----------------------------
# 5) Build raw matrices (rows = subsets, cols = samples), separately for TC and DS
# -----------------------------
features <- tc_hits %>% transmute(file = file, feature = subset)

mat_tc <- matrix(NA_real_, nrow = nrow(features), ncol = length(tc_cols),
                 dimnames = list(features$feature, tc_cols))
mat_ds <- matrix(NA_real_, nrow = nrow(features), ncol = length(ds_cols),
                 dimnames = list(features$feature, ds_cols))

for (i in seq_len(nrow(features))) {
  sf   <- features$file[i]
  feat <- features$feature[i]
  
  pct <- src_cache[[sf]]$pct
  
  # TC fill
  if (length(tc_cols) > 0) {
    if (feat %in% rownames(pct)) {
      keep <- intersect(tc_cols, colnames(pct))
      if (length(keep) == length(tc_cols)) {
        mat_tc[feat, tc_cols] <- as.numeric(pct[feat, tc_cols, drop = TRUE])
      } else {
        # if any missing columns, keep NA (this will get dropped by complete-case rule)
        mat_tc[feat, keep] <- as.numeric(pct[feat, keep, drop = TRUE])
      }
    }
  }
  
  # DS fill
  if (length(ds_cols) > 0) {
    if (feat %in% rownames(pct)) {
      keep <- intersect(ds_cols, colnames(pct))
      if (length(keep) == length(ds_cols)) {
        mat_ds[feat, ds_cols] <- as.numeric(pct[feat, ds_cols, drop = TRUE])
      } else {
        mat_ds[feat, keep] <- as.numeric(pct[feat, keep, drop = TRUE])
      }
    }
  }
}

# Enforce: TC complete cases per feature (no NA in TC across chosen TC sample set)
keep_feat_complete <- which(apply(mat_tc, 1, function(x) all(is.finite(x))))
if (length(keep_feat_complete) == 0) stop("After TC complete-case filtering, 0 features remain.")

mat_tc <- mat_tc[keep_feat_complete, , drop = FALSE]
if (length(ds_cols) > 0) {
  mat_ds <- mat_ds[rownames(mat_tc), , drop = FALSE]
}

# Write raw matrices
write_csv(
  tibble(feature = rownames(mat_tc)) %>% bind_cols(as_tibble(mat_tc)),
  file.path(out_root, "raw_T1_tc_matrix_T2hits.csv")
)
write_csv(
  tibble(feature = rownames(mat_ds)) %>% bind_cols(as_tibble(mat_ds)),
  file.path(out_root, "raw_T1_ds_matrix_T2hits.csv")
)
write_csv(tibble(sampleName = tc_cols), file.path(out_root, "samples_TC_T1_used.csv"))
write_csv(tibble(sampleName = ds_cols), file.path(out_root, "samples_DS_T1_used.csv"))

saveRDS(list(mat_tc = mat_tc, mat_ds = mat_ds), file.path(out_root, "STEP1_raw_matrices.rds"))

# -----------------------------
# 6) TC-anchored z-scoring (drop sd=0 features), DS impute z NA -> 0
# -----------------------------
mu_tc <- apply(mat_tc, 1, mean)
sd_tc <- apply(mat_tc, 1, sd)

keep_sd <- which(is.finite(sd_tc) & sd_tc > 0)
if (length(keep_sd) == 0) stop("All remaining features have sd=0/NA in TC after complete-case filtering.")

mat_tc <- mat_tc[keep_sd, , drop = FALSE]
mu_tc  <- mu_tc[keep_sd]
sd_tc  <- sd_tc[keep_sd]

if (length(ds_cols) > 0) {
  mat_ds <- mat_ds[rownames(mat_tc), , drop = FALSE]
}

z_tc <- sweep(sweep(mat_tc, 1, mu_tc, `-`), 1, sd_tc, `/`)

z_ds <- matrix(numeric(0), nrow = nrow(z_tc), ncol = 0,
               dimnames = list(rownames(z_tc), character()))
if (length(ds_cols) > 0) {
  z_ds <- sweep(sweep(mat_ds, 1, mu_tc, `-`), 1, sd_tc, `/`)
  if (anyNA(z_ds)) {
    z_ds[is.na(z_ds)] <- 0
  }
}

write_csv(tibble(feature = names(mu_tc), mu_ctrl = mu_tc, sd_ctrl = sd_tc),
          file.path(out_root, "control_means_sds_T2.csv"))
write_csv(tibble(feature = rownames(z_tc)) %>% bind_cols(as_tibble(z_tc)),
          file.path(out_root, "z_TC_T2.csv"))
write_csv(tibble(feature = rownames(z_ds)) %>% bind_cols(as_tibble(z_ds)),
          file.path(out_root, "z_DS_T2.csv"))

saveRDS(list(z_tc = z_tc, z_ds = z_ds, mu_ctrl = mu_tc, sd_ctrl = sd_tc),
        file.path(out_root, "STEP2_z_matrices.rds"))

# -----------------------------
# 7) PCA on TC only; project DS; fit TC titre model log2_titre ~ PC1
# -----------------------------
X_tc <- t(z_tc)  # samples x features
pca_tc <- prcomp(X_tc, center = FALSE, scale. = FALSE)
pc_tc  <- pca_tc$x

pc_ds <- matrix(numeric(0), nrow = 0, ncol = ncol(pc_tc),
                dimnames = list(character(), colnames(pc_tc)))
if (length(ds_cols) > 0) {
  pc_ds <- predict(pca_tc, newdata = t(z_ds))
}

write_csv(as_tibble(pca_tc$rotation, rownames = "feature"),
          file.path(out_root, "pca_loadings_rotation_T2.csv"))
write_csv(as_tibble(pc_tc, rownames = "sampleName"),
          file.path(out_root, "pc_scores_TC_T2.csv"))
if (nrow(pc_ds) > 0) {
  write_csv(as_tibble(pc_ds, rownames = "sampleName"),
            file.path(out_root, "pc_scores_DS_T2.csv"))
}

# join titres (by sampleName for modelling; khorLabId is available but not required here)
titre_tc <- t2_tbl %>% filter(Group == "TC") %>%
  select(sampleName, log2_titre) %>% distinct(sampleName, .keep_all = TRUE)

titre_ds <- t2_tbl %>% filter(Group == "DS") %>%
  select(sampleName, log2_titre) %>% distinct(sampleName, .keep_all = TRUE)

df_tc <- tibble(sampleName = rownames(pc_tc),
                PC1 = as.numeric(pc_tc[, "PC1"])) %>%
  left_join(titre_tc, by = "sampleName") %>%
  filter(is.finite(PC1), is.finite(log2_titre))

if (nrow(df_tc) < 3) stop("Too few TC samples with both PC1 and T2 log2_titre after joins (n < 3).")

fit_tc_pc1 <- lm(log2_titre ~ PC1, data = df_tc)

df_tc$PredT2_from_PC1_TCline <- predict(fit_tc_pc1, newdata = df_tc)
df_tc$DiffT2 <- df_tc$PredT2_from_PC1_TCline - df_tc$log2_titre

df_ds <- tibble(sampleName = rownames(pc_ds),
                PC1 = if (nrow(pc_ds) > 0) as.numeric(pc_ds[, "PC1"]) else numeric(0)) %>%
  left_join(titre_ds, by = "sampleName") %>%
  filter(is.finite(PC1), is.finite(log2_titre))

if (nrow(df_ds) > 0) {
  df_ds$PredT2_from_PC1_TCline <- predict(fit_tc_pc1, newdata = df_ds)
  df_ds$DiffT2 <- df_ds$PredT2_from_PC1_TCline - df_ds$log2_titre
}

capture.output(print(summary(fit_tc_pc1)),
               file = file.path(out_root, "lm_fit_TC_log2T2_vs_PC1_summary.txt"))

write_csv(df_tc, file.path(out_root, "TC_PC1_log2T2_PredT2_DiffT2.csv"))
write_csv(df_ds, file.path(out_root, "DS_PC1_log2T2_PredT2_DiffT2.csv"))

# -----------------------------
# 8) Plot Set 1: TitreClock (PC1 calibration + DS projection + DiffT2)
#    FORCE identical axes for TC and DS PC1 plots
# -----------------------------
r2_tc_pc1 <- summary(fit_tc_pc1)$r.squared

# shared limits across BOTH groups (PC1 and log2_titre)
pc1_all <- c(df_tc$PC1, df_ds$PC1)
tit_all <- c(df_tc$log2_titre, df_ds$log2_titre)

xlim_pc1 <- range(pc1_all, na.rm = TRUE)
ylim_tit <- range(tit_all, na.rm = TRUE)

# add small padding so points don’t sit on the border
pad_rng <- function(r, frac = 0.05) {
  if (!all(is.finite(r))) return(r)
  w <- diff(r)
  if (!is.finite(w) || w == 0) return(r)
  c(r[1] - frac*w, r[2] + frac*w)
}
xlim_pc1 <- pad_rng(xlim_pc1, 0.05)
ylim_tit <- pad_rng(ylim_tit, 0.05)

# Panel A: TC PC1 vs log2_titre with fit
pA <- ggplot(df_tc, aes(x = PC1, y = log2_titre)) +
  geom_point(shape = 21, size = 2.6, stroke = 0.3, color = "black", fill = pal_group["TC"]) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey75", alpha = 0.35) +
  labs(title = "Controls (TC): T2 log2 titre vs PC1",
       subtitle = paste0("R^2 = ", sprintf("%.3f", r2_tc_pc1)),
       x = "PC1", y = "T2 log2 titre") +
  coord_cartesian(xlim = xlim_pc1, ylim = ylim_tit) +
  theme_pub(base_size = 10)

ggsave(file.path(plots_dir, "T2_panelA_TC_PC1_vs_log2Titre.png"), pA,
       width = 6.0, height = 4.6, dpi = 300, limitsize = FALSE)
ggsave(file.path(plots_dir, "T2_panelA_TC_PC1_vs_log2Titre.pdf"), pA,
       width = 6.0, height = 4.6, limitsize = FALSE)

# Panel B: DS PC1 vs log2_titre with TC line overlaid (same axes as Panel A)
pB <- ggplot(df_ds, aes(x = PC1, y = log2_titre)) +
  geom_point(shape = 21, size = 2.6, stroke = 0.3, color = "black", fill = pal_group["DS"]) +
  geom_abline(intercept = coef(fit_tc_pc1)[1], slope = coef(fit_tc_pc1)[2], color = "black") +
  labs(title = "Down Syndrome (DS): T2 log2 titre vs PC1 (TC line shown)",
       x = "PC1", y = "T2 log2 titre") +
  coord_cartesian(xlim = xlim_pc1, ylim = ylim_tit) +
  theme_pub(base_size = 10)

ggsave(file.path(plots_dir, "T2_panelB_DS_PC1_vs_log2Titre_TCline.png"), pB,
       width = 6.0, height = 4.6, dpi = 300, limitsize = FALSE)
ggsave(file.path(plots_dir, "T2_panelB_DS_PC1_vs_log2Titre_TCline.pdf"), pB,
       width = 6.0, height = 4.6, limitsize = FALSE)

# -----------------------------
# 9) Plot Set 2: Predicted vs Observed (TC fit + DS refit) + TC-aligned residuals
#     Predicted = TitreClock predicted titre from TC PC1 model (log2)
# -----------------------------
df_predobs <- bind_rows(
  df_tc %>% transmute(Group = "TC", sampleName, Observed = log2_titre, Predicted = PredT2_from_PC1_TCline),
  df_ds %>% transmute(Group = "DS", sampleName, Observed = log2_titre, Predicted = PredT2_from_PC1_TCline)
) %>%
  filter(is.finite(Observed), is.finite(Predicted))

# Fit observed ~ predicted per group (for scatter panel)
df_tc_po <- df_predobs %>% filter(Group == "TC")
df_ds_po <- df_predobs %>% filter(Group == "DS")

fit_tc_po <- lm(Observed ~ Predicted, data = df_tc_po)
fit_ds_po <- if (nrow(df_ds_po) >= 3) lm(Observed ~ Predicted, data = df_ds_po) else NULL

# Metrics
tc_po_r2   <- summary(fit_tc_po)$r.squared
tc_po_rmse <- rmse(df_tc_po$Observed, predict(fit_tc_po, newdata = df_tc_po))
tc_po_p    <- coef(summary(fit_tc_po))["Predicted", "Pr(>|t|)"]

ds_po_r2 <- NA_real_; ds_po_rmse <- NA_real_; ds_po_p <- NA_real_
if (!is.null(fit_ds_po)) {
  ds_po_r2   <- summary(fit_ds_po)$r.squared
  ds_po_rmse <- rmse(df_ds_po$Observed, predict(fit_ds_po, newdata = df_ds_po))
  ds_po_p    <- coef(summary(fit_ds_po))["Predicted", "Pr(>|t|)"]
}

# Panel D: Observed vs Predicted with separate fits + CIs
subtitle_metrics <- paste0(
  "TC: R^2=", sprintf("%.3f", tc_po_r2),
  ", RMSE=", sprintf("%.2f", tc_po_rmse),
  ", p=", fmt_p(tc_po_p, digits=4),
  " | DS: R^2=", ifelse(is.na(ds_po_r2), "NA", sprintf("%.3f", ds_po_r2)),
  ", RMSE=", ifelse(is.na(ds_po_rmse), "NA", sprintf("%.2f", ds_po_rmse)),
  ", p=", ifelse(is.na(ds_po_p), "NA", fmt_p(ds_po_p, digits=4))
)


pD <- ggplot(df_predobs, aes(x = Predicted, y = Observed, color = Group)) +
  geom_point(size = 2.2, alpha = 0.9) +
  geom_smooth(data = df_tc_po, method = "lm", se = TRUE, linewidth = 0.9) +
  {if (!is.null(fit_ds_po)) geom_smooth(data = df_ds_po, method = "lm", se = TRUE, linewidth = 0.9) } +
  scale_color_manual(values = pal_group) +
  labs(
    title = "Observed T2 titre (log2) vs TitreClock-predicted T2 titre (log2)",
    subtitle = subtitle_metrics,
    x = "Predicted T2 titre (log2) from TC PC1 model",
    y = "Observed T2 titre (log2)"
  ) +
  theme_pub(base_size = 10) +
  theme(legend.title = element_blank())

ggsave(file.path(plots_dir, "T2_panelD_Observed_vs_Predicted_TCfit_DSrefit.png"), pD,
       width = 6.8, height = 5.6, dpi = 300, limitsize = FALSE)
ggsave(file.path(plots_dir, "T2_panelD_Observed_vs_Predicted_TCfit_DSrefit.pdf"), pD,
       width = 6.8, height = 5.6, limitsize = FALSE)


# Residuals against TC regression line in Predicted space:
# residual = observed − (TC-fit prediction at that sample’s Predicted value)
df_predobs$TCline_at_Predicted <- predict(fit_tc_po, newdata = df_predobs)
df_predobs$Residual_TCline <- df_predobs$Observed - df_predobs$TCline_at_Predicted

mw_p2 <- if (nrow(df_predobs) > 0 && length(unique(df_predobs$Group)) == 2) {
  wilcox.test(Residual_TCline ~ Group, data = df_predobs)$p.value
} else {
  NA_real_
}

med_tc <- median(df_predobs$Residual_TCline[df_predobs$Group == "TC"], na.rm = TRUE)
med_ds <- median(df_predobs$Residual_TCline[df_predobs$Group == "DS"], na.rm = TRUE)
med_shift <- med_ds - med_tc

p_lab2 <- if (is.na(mw_p2)) "Mann–Whitney p = NA" else paste0("Mann–Whitney p = ", format.pval(mw_p2, digits = 3))
title2 <- paste0("Residuals vs TC line (Observed − TCline-at-Predicted)\n",
                 p_lab2, "; median(DS) − median(TC) = ", sprintf("%.2f", med_shift))

y_anno2 <- max(df_predobs$Residual_TCline, na.rm = TRUE)

pE <- ggplot(df_predobs, aes(x = Group, y = Residual_TCline, fill = Group)) +
  geom_boxplot(width = 0.55, alpha = 0.9, colour = "black", outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2.6, alpha = 0.9) +
  scale_fill_manual(values = pal_group) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  labs(title = title2, x = NULL, y = "Residual (log2)") +
  theme_pub(base_size=10) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold"))

ggsave(file.path(plots_dir, "T2_panelE_Residuals_vs_TCline_boxplot.png"), pE,
       width = 6.0, height = 4.8, dpi = 300, limitsize = FALSE)
ggsave(file.path(plots_dir, "T2_panelE_Residuals_vs_TCline_boxplot.pdf"), pE,
       width = 6.0, height = 4.8, limitsize = FALSE)

# -----------------------------
# 10) Write a compact summary table (like your slide table)
# -----------------------------
summary_tbl <- tibble(
  Fit = c("TC rule (Observed~Predicted, train/test in TC)", "DS refit (Observed~Predicted, DS line)"),
  Group_Used_To_Fit = c("TC", "DS"),
  n = c(nrow(df_tc_po), nrow(df_ds_po)),
  R2 = c(tc_po_r2, ds_po_r2),
  RMSE = c(tc_po_rmse, ds_po_rmse),
  Slope = c(coef(fit_tc_po)[["Predicted"]], if (!is.null(fit_ds_po)) coef(fit_ds_po)[["Predicted"]] else NA_real_),
  Intercept = c(coef(fit_tc_po)[["(Intercept)"]], if (!is.null(fit_ds_po)) coef(fit_ds_po)[["(Intercept)"]] else NA_real_),
  Slope_p = c(tc_po_p, ds_po_p),
  `median(DS)-median(TC)_Residual_TCline` = c(NA_real_, med_shift),
  MannWhitney_p_Residual_TCline = c(NA_real_, mw_p2)
)

write_csv(summary_tbl, file.path(out_root, "T2_predobs_fit_summary_table.csv"))
write_csv(df_predobs, file.path(out_root, "T2_predobs_with_TCline_residuals_perSample.csv"))

message("DONE: T2 TitreClock + Pred-vs-Obs + residuals written to: ", out_root)
message("Plots in: ", plots_dir)
