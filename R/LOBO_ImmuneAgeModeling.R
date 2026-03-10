# ===== STEP 1: build raw matrices for Controls@T1 and Down Syndrome@T1 =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
})

# Paths / dirs
base        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
counts_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"
tall_75_path<- file.path(base, "Cluster_0.75_results/MASTER_age_screen_significant_global_clusters_TALL.csv")
out_dir     <- file.path(base, "Clock_0.75_unfiltered")
dir.create(out_dir, showWarnings = FALSE)

# Load 31 tall features
T75 <- read_csv(tall_75_path, show_col_types = FALSE)
if ("subset" %in% names(T75) && !"feature" %in% names(T75)) T75 <- dplyr::rename(T75, feature = subset)
stopifnot(all(c("feature","file") %in% names(T75)))
tall31 <- T75 %>% select(file, feature) %>% distinct()

# Loader (local env)
load_rdata_safe <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  get_obj <- function(nm) {
    if (exists(nm, envir = e, inherits = FALSE)) return(get(nm, envir = e))
    if (exists("matrices", envir = e, inherits = FALSE) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
    stop(paste0("Required object '", nm, "' not found in ", basename(path)))
  }
  list(pctParent = get_obj("pctParent"),
       design    = get_obj("design"))
}

# Collect per-file assets
files_needed <- unique(tall31$file)
src_cache <- setNames(vector("list", length(files_needed)), files_needed)

for (sf in files_needed) {
  rdata_path <- file.path(counts_dir, paste0(sf, ".Rdata"))
  if (!file.exists(rdata_path)) stop("Missing Rdata: ", rdata_path)
  lst <- load_rdata_safe(rdata_path)
  
  des <- lst$design %>%
    mutate(sampleName  = as.character(sampleName),
           patientType = as.character(patientType),
           timePoint   = as.character(timePoint),
           ageAtDraw   = suppressWarnings(as.numeric(ageAtDraw)))
  
  src_cache[[sf]] <- list(
    mat    = lst$pctParent,
    design = des,
    ctrl   = des %>% filter(patientType == "Control",        timePoint == "T1") %>% pull(sampleName),
    ds     = des %>% filter(patientType == "Down Syndrome",  timePoint == "T1") %>% pull(sampleName)
  )
}

# Union sample columns across all files
all_ctrl_cols <- unique(unlist(lapply(src_cache, `[[`, "ctrl")))
all_ds_cols   <- unique(unlist(lapply(src_cache, `[[`, "ds")))
if (length(all_ctrl_cols) == 0) stop("No Control@T1 samples found.")
if (length(all_ds_cols)   == 0) message("Note: no Down Syndrome @ T1 samples found across these files.")

# Helper to extract a vector for one feature from one file
get_vec <- function(sf, feat, samples) {
  src <- src_cache[[sf]]
  if (!feat %in% rownames(src$mat)) stop("Feature not found in pctParent: ", sf, " :: ", feat)
  v <- as.numeric(src$mat[feat, samples, drop = TRUE]); names(v) <- samples
  v
}

# Build raw matrices (features × samples) in the order of tall31
features <- tall31$feature

mat_ctrl <- matrix(NA_real_, nrow = length(features), ncol = length(all_ctrl_cols),
                   dimnames = list(features, all_ctrl_cols))
mat_ds   <- matrix(NA_real_, nrow = length(features), ncol = length(all_ds_cols),
                   dimnames = list(features, all_ds_cols))

for (i in seq_len(nrow(tall31))) {
  sf   <- tall31$file[i]
  feat <- tall31$feature[i]
  if (length(src_cache[[sf]]$ctrl)) {
    v <- get_vec(sf, feat, src_cache[[sf]]$ctrl)
    mat_ctrl[feat, names(v)] <- v
  }
  if (length(src_cache[[sf]]$ds)) {
    v <- get_vec(sf, feat, src_cache[[sf]]$ds)
    mat_ds[feat, names(v)] <- v
  }
}

# Write outputs (tables + manifests + cache)
write_csv(tibble(feature = rownames(mat_ctrl)) %>%
            bind_cols(as_tibble(mat_ctrl, rownames = NULL)),
          file.path(out_dir, "raw_ctrl_matrix.csv"))

write_csv(tibble(feature = rownames(mat_ds)) %>%
            bind_cols(as_tibble(mat_ds, rownames = NULL)),
          file.path(out_dir, "raw_ds_matrix.csv"))

# Sample manifests
samples_ctrl <- tibble(sampleName = all_ctrl_cols)
samples_ds   <- tibble(sampleName = all_ds_cols)
write_csv(samples_ctrl, file.path(out_dir, "samples_ctrl.csv"))
write_csv(samples_ds,   file.path(out_dir, "samples_ds.csv"))

# Cache everything needed for next steps
saveRDS(list(src_cache = src_cache,
             tall31    = tall31,
             mat_ctrl  = mat_ctrl,
             mat_ds    = mat_ds),
        file = file.path(out_dir, "STEP1_cache.rds"))

message("STEP 1 complete. Wrote raw matrices and manifests to: ", out_dir)

# ===== STEP 2: control-anchored z-scaling + QC tables + ComplexHeatmap =====
suppressPackageStartupMessages({
  library(readr); library(dplyr)
  library(ComplexHeatmap); library(circlize)
})

base    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
out_dir <- file.path(base, "Clock_0.75_unfiltered")

cache <- readRDS(file.path(out_dir, "STEP1_cache.rds"))
mat_ctrl <- cache$mat_ctrl
mat_ds   <- cache$mat_ds

# Control-only μ, σ
mu_ctrl <- apply(mat_ctrl, 1, function(x) mean(x, na.rm = TRUE))
sd_ctrl <- apply(mat_ctrl, 1, function(x) sd(x,   na.rm = TRUE))

# Drop sd==0/NA
keep <- which(is.finite(sd_ctrl) & sd_ctrl > 0)
if (length(keep) < nrow(mat_ctrl)) {
  dropped <- setdiff(rownames(mat_ctrl), rownames(mat_ctrl)[keep])
  message("Dropping ", length(dropped), " feature(s) with sd=0/NA in Controls: ",
          paste(dropped, collapse=" | "))
  mat_ctrl <- mat_ctrl[keep, , drop = FALSE]
  mat_ds   <- mat_ds[keep,   , drop = FALSE]
  mu_ctrl  <- mu_ctrl[keep]; sd_ctrl <- sd_ctrl[keep]
}

# Z-score using control stats
z_ctrl <- sweep(sweep(mat_ctrl, 1, mu_ctrl, `-`), 1, sd_ctrl, `/`)
z_ds   <- sweep(sweep(mat_ds,   1, mu_ctrl, `-`), 1, sd_ctrl, `/`)

# Conservative DS imputation: z=0 for any missing DS entries
if (anyNA(z_ds)) {
  n_na <- sum(is.na(z_ds))
  message("Imputing ", n_na, " NA(s) in DS z-matrix to 0 (control mean).")
  z_ds[is.na(z_ds)] <- 0
}

# Write QC tables
write_csv(tibble(feature = names(mu_ctrl), mu_ctrl = mu_ctrl, sd_ctrl = sd_ctrl),
          file.path(out_dir, "control_means_sds.csv"))
write_csv(tibble(feature = rownames(z_ctrl)) %>% bind_cols(as_tibble(z_ctrl)),
          file.path(out_dir, "z_ctrl.csv"))
write_csv(tibble(feature = rownames(z_ds)) %>% bind_cols(as_tibble(z_ds)),
          file.path(out_dir, "z_ds.csv"))

# ---- Heatmaps (ComplexHeatmap) ----
# Controls
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(grid) })

# Shared color function
col_fun <- colorRamp2(c(-2, 0, 2), c("#2166AC", "#FFFFFF", "#B2182B"))

# ---- Controls heatmap (labels left; legend bottom) ----
ht_ctrl <- Heatmap(
  z_ctrl,
  name = "z",
  col = col_fun,
  show_row_names   = TRUE,
  show_column_names= FALSE,
  row_names_side   = "left",          # << move subset names to the left
  row_dend_side    = "left",
  row_names_gp     = gpar(fontsize = 9),
  column_title     = "Controls @ T1 (z-scored by control μ,σ)",
  heatmap_legend_param = list(
    title = "z", at = c(-2,0,2),
    legend_direction = "horizontal"   # works with legend at bottom
  )
)

pdf(file.path(out_dir, "heatmap_z_ctrl.pdf"), width = 9, height = 10)
draw(ht_ctrl, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
dev.off()

png(file.path(out_dir, "heatmap_z_ctrl.png"), width = 1200, height = 1300, res = 150)
draw(ht_ctrl, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
dev.off()

# ---- Down Syndrome heatmap (same layout) ----
if (ncol(z_ds) > 0) {
  ht_ds <- Heatmap(
    z_ds,
    name = "z",
    col = col_fun,
    show_row_names   = TRUE,
    show_column_names= FALSE,
    row_names_side   = "left",
    row_dend_side    = "left",
    row_names_gp     = gpar(fontsize = 9),
    column_title     = "Down Syndrome @ T1 (z-scored by control μ,σ)",
    heatmap_legend_param = list(
      title = "z", at = c(-2,0,2),
      legend_direction = "horizontal"
    )
  )
  
  pdf(file.path(out_dir, "heatmap_z_ds.pdf"), width = 9, height = 10)
  draw(ht_ds, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
  dev.off()
  
  png(file.path(out_dir, "heatmap_z_ds.png"), width = 1200, height = 1300, res = 150)
  draw(ht_ds, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
  dev.off()
}


# Cache for step 3
saveRDS(list(z_ctrl = z_ctrl, z_ds = z_ds, mu_ctrl = mu_ctrl, sd_ctrl = sd_ctrl,
             src_cache = cache$src_cache),
        file = file.path(out_dir, "STEP2_cache.rds"))
message("STEP 2 complete. Wrote z-matrices + heatmaps to: ", out_dir)
# Row means (Controls only) should be ~0; row SD ~1 (allowing for finite-sample fuzz)
row_mean_ctrl <- rowMeans(z_ctrl, na.rm = TRUE)
row_sd_ctrl   <- apply(z_ctrl, 1, sd, na.rm = TRUE)

summary(abs(row_mean_ctrl))
summary(row_sd_ctrl)
cat("Max |row mean|:", round(max(abs(row_mean_ctrl)), 3), "\n")
cat("Row SD range :", round(range(row_sd_ctrl), 3), "\n")



# ===== STEP 3: PCA on controls; project DS; build clock; plots =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(scales)
})
# --- Parse batch token like "B17" from sampleName without regex ---
get_batch_from_sample <- function(sampleName) {
  parts <- strsplit(as.character(sampleName), "_", fixed = TRUE)
  vapply(parts, function(x) {
    # find token that starts with "B" and has an integer after it
    idx <- which(startsWith(x, "B"))
    if (length(idx) == 0) return(NA_character_)
    # choose the first valid B<number>
    for (j in idx) {
      tok <- x[[j]]
      if (nchar(tok) < 2) next
      num <- suppressWarnings(as.integer(substr(tok, 2, nchar(tok))))
      if (!is.na(num)) return(paste0("B", num))
    }
    NA_character_
  }, FUN.VALUE = character(1))
}

base    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
out_dir <- file.path(base, "Clock_0.75_unfiltered")
pal     <- c(TC = "#0533ff", DS = "#ff2600")

cache2  <- readRDS(file.path("/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/STEP2_cache.rds"))
z_ctrl  <- cache2$z_ctrl
z_ds    <- cache2$z_ds
src_cache <- cache2$src_cache

# PCA on controls (already standardized)
X_ctrl  <- t(z_ctrl)
pca_ctrl <- prcomp(X_ctrl, center = FALSE, scale. = FALSE)
pc_ctrl <- pca_ctrl$x

# Project DS
pc_ds <- if (ncol(z_ds) > 0) predict(pca_ctrl, newdata = t(z_ds)) else
  matrix(numeric(), nrow = 0, ncol = ncol(pc_ctrl),
         dimnames = list(character(), colnames(pc_ctrl)))




# Explained variance + scree
expl_var <- tibble(PC = paste0("PC", seq_along(pca_ctrl$sdev)),
                   sdev = pca_ctrl$sdev,
                   var_explained = (pca_ctrl$sdev^2) / sum(pca_ctrl$sdev^2),
                   cum_var = cumsum(var_explained))
write_csv(expl_var, file.path("/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered/pca_explained_variance.csv"))

p_scree <- ggplot(expl_var, aes(x = seq_along(PC), y = var_explained)) +
  geom_col(fill = "#606dbc", width = 0.7) +
  geom_line(aes(y = cum_var), color = "grey30") +
  geom_point(aes(y = cum_var), color = "grey30", size = 1.6) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "PC", y = "Variance explained", title = "PCA scree (Controls @ T1)") +
  theme_classic(base_size = 13)
ggsave(file.path(out_dir, "pca_scree.pdf"), p_scree, width = 6, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, "pca_scree.png"), p_scree, width = 6, height = 4.5, dpi = 300)

# Save loadings and scores
write_csv(as_tibble(pca_ctrl$rotation, rownames = "feature"),
          file.path(out_dir, "pca_loadings_rotation.csv"))
write_csv(as_tibble(pc_ctrl, rownames = "sampleName"),
          file.path(out_dir, "pc_scores_controls.csv"))
if (nrow(pc_ds) > 0)
  write_csv(as_tibble(pc_ds, rownames = "sampleName"),
            file.path(out_dir, "pc_scores_ds.csv"))

# Ages (align)
# Ages + sex (align)
get_meta_tbl <- function(sf, pool) {
  src_cache[[sf]]$design %>%
    filter(sampleName %in% pool) %>%
    transmute(
      sampleName = as.character(sampleName),
      Age = suppressWarnings(as.numeric(ageAtDraw)),
      sex = tolower(as.character(sex))
    )
}

meta_ctrl <- bind_rows(lapply(names(src_cache), get_meta_tbl, pool = colnames(z_ctrl))) %>%
  distinct(sampleName, .keep_all = TRUE) %>%
  filter(is.finite(Age), sex %in% c("female","male")) %>%
  mutate(sex = factor(sex, levels = c("female","male")))

meta_ds <- bind_rows(lapply(names(src_cache), get_meta_tbl, pool = colnames(z_ds))) %>%
  distinct(sampleName, .keep_all = TRUE) %>%
  filter(is.finite(Age), sex %in% c("female","male")) %>%
  mutate(sex = factor(sex, levels = levels(meta_ctrl$sex)))

# ============================================================
# PCA score plots (PC1 vs PC2) — Controls trained PCA
#   - Plot 1: Controls only (colored + labeled by Age)
#   - Plot 2: Controls + projected DS (same space)
# ============================================================

# Guard: need at least 2 PCs to make a PC1 vs PC2 plot
if (ncol(pc_ctrl) < 2) {
  stop("PCA returned <2 components; cannot plot PC1 vs PC2. ncol(pc_ctrl) = ", ncol(pc_ctrl))
}

# % variance for axis labels
var_pct <- (pca_ctrl$sdev^2) / sum(pca_ctrl$sdev^2)
pc1_lab <- paste0("PC1 (", scales::percent(var_pct[1], accuracy = 0.1), ")")
pc2_lab <- paste0("PC2 (", scales::percent(var_pct[2], accuracy = 0.1), ")")

# Controls scores + Age
df_pca_ctrl <- tibble::tibble(
  sampleName = rownames(pc_ctrl),
  PC1 = pc_ctrl[, "PC1", drop = TRUE],
  PC2 = pc_ctrl[, "PC2", drop = TRUE]
) %>%
  dplyr::left_join(meta_ctrl %>% dplyr::select(sampleName, Age), by = "sampleName") %>%
  dplyr::filter(is.finite(PC1), is.finite(PC2), is.finite(Age))
# Add Batch
df_pca_ctrl <- df_pca_ctrl %>%
  dplyr::mutate(Batch = get_batch_from_sample(sampleName)) %>%
  dplyr::filter(!is.na(Batch)) %>%
  dplyr::mutate(Batch = factor(Batch, levels = sort(unique(Batch))))

p_pca_ctrl_byBatch <- ggplot2::ggplot(df_pca_ctrl, ggplot2::aes(x = PC1, y = PC2)) +
  ggplot2::geom_point(ggplot2::aes(color = Batch), size = 4.0, alpha = 0.95) +
  ggplot2::labs(
    title = "Controls PCA (PC1 vs PC2) colored by Batch",
    subtitle = "If batch drives PC2/PC1, you’ll see separation by color",
    x = pc1_lab, y = pc2_lab
  ) +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(plot.title.position = "plot")

ggplot2::ggsave(
  file.path(out_dir, "pca_scores_PC1_PC2_controls_byBatch.pdf"),
  p_pca_ctrl_byBatch, width = 7.0, height = 5.5, device = cairo_pdf
)
# Does Batch explain PC2?
fit_pc2_batch <- lm(PC2 ~ Batch, data = df_pca_ctrl)
fit_pc2_age_batch <- lm(PC2 ~ Age + Batch, data = df_pca_ctrl)

capture.output(summary(fit_pc2_batch),
               file = file.path(out_dir, "lm_PC2_byBatch_controls.txt"))
capture.output(summary(fit_pc2_age_batch),
               file = file.path(out_dir, "lm_PC2_byAgePlusBatch_controls.txt"))

# Optional: also check PC1 (since PC1 is your “age axis”)
fit_pc1_batch <- lm(PC1 ~ Batch, data = df_pca_ctrl)
fit_pc1_age_batch <- lm(PC1 ~ Age + Batch, data = df_pca_ctrl)

capture.output(summary(fit_pc1_batch),
               file = file.path(out_dir, "lm_PC1_byBatch_controls.txt"))
capture.output(summary(fit_pc1_age_batch),
               file = file.path(out_dir, "lm_PC1_byAgePlusBatch_controls.txt"))

p_pca_ctrl <- ggplot2::ggplot(df_pca_ctrl, ggplot2::aes(x = PC1, y = PC2)) +
  ggplot2::geom_point(ggplot2::aes(color = Age), size = 4.0, alpha = 0.95) +
  ggplot2::scale_color_gradient(
    low  = "yellow",
    high = "purple",
    name = "Age"
  ) +
  ggplot2::labs(
    title = "PCA scores (Controls @ T1): PC1 vs PC2",
    subtitle = "Points colored by chronological age",
    x = pc1_lab, y = pc2_lab
  ) +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(plot.title.position = "plot")


ggplot2::ggsave(
  file.path(out_dir, "pca_scores_PC1_PC2_controls_Age.pdf"),
  p_pca_ctrl, width = 7.0, height = 5.5, device = cairo_pdf
)

# Controls + projected DS (if present)
if (nrow(pc_ds) > 0) {
  
  if (ncol(pc_ds) < 2) {
    stop("DS projection returned <2 components; cannot plot PC1 vs PC2. ncol(pc_ds) = ", ncol(pc_ds))
  }
  
  df_pca_ds <- tibble::tibble(
    sampleName = rownames(pc_ds),
    PC1 = pc_ds[, "PC1", drop = TRUE],
    PC2 = pc_ds[, "PC2", drop = TRUE]
  ) %>%
    dplyr::left_join(meta_ds %>% dplyr::select(sampleName, Age), by = "sampleName") %>%
    dplyr::filter(is.finite(PC1), is.finite(PC2), is.finite(Age))
  
  df_pca_both <- dplyr::bind_rows(
    df_pca_ctrl %>% dplyr::mutate(Group = "TC"),
    df_pca_ds   %>% dplyr::mutate(Group = "DS")
  ) %>%
    dplyr::mutate(Group = factor(Group, levels = c("TC","DS")))
  
  p_pca_both <- ggplot2::ggplot(df_pca_both, ggplot2::aes(x = PC1, y = PC2)) +
    ggplot2::geom_point(ggplot2::aes(color = Age, shape = Group), size = 4.0, alpha = 0.95) +
    ggplot2::scale_color_gradient(
      low  = "yellow",
      high = "purple",
      name = "Age"
    ) +
    ggplot2::scale_shape_manual(values = c(TC = 16, DS = 17)) +
    ggplot2::labs(
      title = "PCA scores (Controls trained) with DS projection: PC1 vs PC2",
      subtitle = "Color = age; shape = group",
      x = pc1_lab, y = pc2_lab
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(plot.title.position = "plot")
  
  
  ggplot2::ggsave(
    file.path(out_dir, "pca_scores_PC1_PC2_controlsPlusDS_Age.pdf"),
    p_pca_both, width = 7.0, height = 5.5, device = cairo_pdf
  )
}

df_ctrl <- tibble(sampleName = rownames(pc_ctrl), PC1 = pc_ctrl[, "PC1", drop = TRUE]) %>%
  left_join(meta_ctrl, by = "sampleName")

df_ds <- tibble(sampleName = rownames(pc_ds), PC1 = pc_ds[, "PC1", drop = TRUE]) %>%
  left_join(meta_ds, by = "sampleName")

# ---- Shared axes for TC + DS (PC1 vs Age) ----
xlim_shared <- range(c(df_ctrl$PC1, df_ds$PC1), na.rm = TRUE)
ylim_shared <- range(c(df_ctrl$Age, df_ds$Age), na.rm = TRUE)

# Clock: Age ~ PC1 (Controls)
clock_fit <- lm(Age ~ PC1 + sex, data = df_ctrl)
# ---- Single "overall" line from the sex-adjusted model: marginalize over sex in CONTROLS ----
# Assumes df_ctrl$sex is a factor with levels c("female","male") (female ref)
co <- coef(clock_fit)

b0   <- unname(co["(Intercept)"])
bPC1 <- unname(co["PC1"])

# coefficient name for male effect depends on factor coding; with levels c("female","male") it's usually "sexmale"
sex_term_name <- paste0("sex", levels(df_ctrl$sex)[2])
bMale <- if (sex_term_name %in% names(co)) unname(co[sex_term_name]) else 0

# proportion male among controls used in the fit (non-missing sex)
p_male <- mean(df_ctrl$sex == levels(df_ctrl$sex)[2], na.rm = TRUE)

# single marginal intercept (averaged over sex distribution in controls)
intercept_overall <- b0 + bMale * p_male
slope_overall     <- bPC1

# ---- 95% CI band for the sex-marginalized control line ----
Vb    <- vcov(clock_fit)
dfres <- df.residual(clock_fit)
tcrit <- qt(0.975, df = dfres)

pc_grid <- seq(xlim_shared[1], xlim_shared[2], length.out = 200)

coef_names <- names(co)

make_xvec <- function(pc1_val) {
  x <- rep(0, length(coef_names))
  names(x) <- coef_names
  if ("(Intercept)" %in% coef_names) x["(Intercept)"] <- 1
  if ("PC1" %in% coef_names)         x["PC1"] <- pc1_val
  if (sex_term_name %in% coef_names) x[sex_term_name] <- p_male
  x
}

fit_vec <- numeric(length(pc_grid))
se_vec  <- numeric(length(pc_grid))

for (i in seq_along(pc_grid)) {
  x <- make_xvec(pc_grid[i])
  fit_vec[i] <- sum(x * co[names(x)])
  se_vec[i]  <- sqrt(as.numeric(t(x) %*% Vb[names(x), names(x), drop = FALSE] %*% x))
}

df_ci <- tibble(
  PC1 = pc_grid,
  fit = fit_vec,
  lwr = fit_vec - tcrit * se_vec,
  upr = fit_vec + tcrit * se_vec
)


df_ctrl$ControlAge <- predict(clock_fit, newdata = df_ctrl)
df_ds$ControlAge   <- predict(clock_fit, newdata = df_ds)
df_ctrl$DiffAge    <- df_ctrl$ControlAge - df_ctrl$Age
df_ds$DiffAge      <- df_ds$ControlAge   - df_ds$Age
# ============================================================
# Chronological age vs immune age (ControlAge) — plot + export
# ============================================================
stopifnot("ControlAge" %in% names(df_ctrl), "ControlAge" %in% names(df_ds))

df_pred <- bind_rows(
  df_ctrl %>% transmute(Group = "TC", Age, ControlAge),
  df_ds   %>% transmute(Group = "DS", Age, ControlAge)
) %>%
  filter(is.finite(Age), is.finite(ControlAge)) %>%
  mutate(Group = factor(Group, levels = c("TC","DS")))

p_pred <- ggplot(df_pred, aes(x = Age, y = ControlAge, color = Group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  geom_point(size = 2.8, alpha = 0.9) +
  stat_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  scale_color_manual(values = pal, name = "Group") +
  coord_equal() +
  labs(
    title = "Chronological age vs immune age (control-trained clock)",
    subtitle = "Immune age = predicted age from controls-fit model: Age ~ PC1 + sex",
    x = "Chronological age (years)",
    y = "Immune age (predicted years)"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title.position = "plot")

ggsave(file.path(out_dir, "panel_ChronoAge_vs_ImmuneAge.pdf"), p_pred, width = 7.5, height = 6.0, device = cairo_pdf)
ggsave(file.path(out_dir, "panel_ChronoAge_vs_ImmuneAge.png"), p_pred, width = 7.5, height = 6.0, dpi = 300)

# Save clock summary + per-sample tables
capture.output(print(summary(clock_fit)),
               file = file.path(out_dir, "clock_fit_summary.txt"))
write_csv(df_ctrl, file.path(out_dir, "controls_PC1_Age_ControlAge_DiffAge.csv"))
write_csv(df_ds,   file.path(out_dir, "ds_PC1_Age_ControlAge_DiffAge.csv"))

# r^2 for annotation
r2_ctrl <- round(summary(clock_fit)$r.squared, 2)


# ============================================================
# STEP 3: Plots (UPDATED to match 09 ENERO 2026 aesthetics)
#   - Scatter panels use "CURRENT CORRECT CORRELATION PLOTTING AESTHETICS"
#   - DiffAge boxplot uses "CURRENT CORRECT BOXPLOT AESTHETICS"
# ============================================================

# ----------------------------
# A) CORRELATION AESTHETICS (scatter panels)
# ----------------------------
base_size <- 8
pal_group <- c(TC = "#0533ff", DS = "#ff2600")
pt_sizes  <- c(6, 9)

axis_lw   <- 0.125
smooth_lw <- 0.25

corr_geom_point <- function(pt_size, group_label) {
  geom_point(
    shape = 16,
    size  = pt_size,
    color = pal_group[group_label]
  )
}

corr_geom_smooth <- geom_smooth(
  method    = "lm",
  se        = TRUE,
  color     = "black",
  fill      = "grey75",
  alpha     = 0.35,
  linewidth = smooth_lw
)

corr_annotate_text <- function(x_annot, y_annot, label) {
  annotate(
    "text",
    x = x_annot, y = y_annot, label = label,
    hjust = 0, vjust = 1,
    size = 3
  )
}

corr_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black"),
    plot.title.position = "plot"
  )
# ---- Shared axes for TC + DS (PC1 vs Age) ----
xlim_shared <- range(c(df_ctrl$PC1, df_ds$PC1), na.rm = TRUE)
ylim_shared <- range(c(df_ctrl$Age, df_ds$Age), na.rm = TRUE)



p_tc <- ggplot(df_ctrl, aes(x = PC1, y = Age)) +
  geom_ribbon(
    data = df_ci,
    aes(x = PC1, ymin = lwr, ymax = upr),
    inherit.aes = FALSE,
    fill = "grey75",
    alpha = 0.35
  ) +
  corr_geom_point(pt_size = 6, group_label = "TC") +
  geom_abline(
    intercept = intercept_overall,
    slope     = slope_overall,
    color = "black",
    linewidth = smooth_lw
  ) +
  corr_annotate_text(
    x_annot = -Inf, y_annot = Inf,
    label   = paste0("R^2 = ", r2_ctrl)
  ) +
  coord_cartesian(xlim = xlim_shared, ylim = ylim_shared) +
  labs(title = "Controls (TC): Age vs PC1", x = "PC1", y = "Age (years)") +
  corr_theme



p_ds <- ggplot(df_ds, aes(x = PC1, y = Age)) +
  geom_ribbon(
    data = df_ci,
    aes(x = PC1, ymin = lwr, ymax = upr),
    inherit.aes = FALSE,
    fill = "grey75",
    alpha = 0.35
  ) +
  corr_geom_point(pt_size = 6, group_label = "DS") +
  geom_abline(
    intercept = intercept_overall,
    slope     = slope_overall,
    color = "black",
    linewidth = smooth_lw
  ) +
  coord_cartesian(xlim = xlim_shared, ylim = ylim_shared) +
  labs(title = "Down Syndrome (DS): Age vs PC1 (projected)",
       x = "PC1", y = "Age (years)") +
  corr_theme

# ============================================================
# B) BOXPLOT AESTHETICS (DiffAge panel)
# ============================================================

df_box <- bind_rows(
  df_ctrl %>% transmute(Group = "TC", DiffAge),
  df_ds   %>% transmute(Group = "DS", DiffAge)
) %>%
  mutate(Group = factor(Group, levels = c("TC","DS")))  # <-- TC first

pval  <- tryCatch(wilcox.test(DiffAge ~ Group, data = df_box)$p.value, error=function(e) NA_real_)
p_lab <- if (is.na(pval)) "p = NA" else paste0("p = ", formatC(pval, format = "g", digits = 2))

box_w   <- 0.50
inset   <- 0.04
jitter_w <- (box_w / 2) - inset   # <-- keeps dots within/near box width

set.seed(1)  # <-- optional, makes jitter stable across exports

p_box <- ggplot(df_box, aes(x = Group, y = DiffAge)) +
  geom_point(
    aes(color = Group),
    shape = 16,
    size  = 6,
    alpha = 1,
    position = position_jitter(width = jitter_w, height = 0)
  ) +
  geom_boxplot(
    aes(group = Group),
    color = "black",
    fill  = NA,
    outlier.shape = NA,
    width = box_w,
    linewidth = 0.55
  ) +
  scale_color_manual(values = pal_group) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.title = element_blank(),
    axis.line = element_line(linewidth = 0.125, color = "black"),
    panel.border = element_rect(linewidth = 0.125, color = "black", fill = NA),
    axis.ticks = element_line(linewidth = 0.125, color = "black"),
    plot.margin = margin(t = 14, r = 8, b = 8, l = 8)
  ) +
  labs(x = NULL, y = "DiffAge (years)", title = NULL)


# p-line + p-text (styled like your template)
yrng   <- range(df_box$DiffAge, na.rm = TRUE)
y_line <- yrng[2] + 0.10 * diff(yrng)
y_text <- y_line + 0.04 * diff(yrng)

# two groups at x=1 and x=2
x_min2 <- 1 + inset
x_max2 <- 2 - inset
x_mid  <- (x_min2 + x_max2) / 2

# ---- compute DS − TC label OUTSIDE the ggplot + chain ----
delta_years <- median(df_box$DiffAge[df_box$Group == "DS"], na.rm = TRUE) -
  median(df_box$DiffAge[df_box$Group == "TC"], na.rm = TRUE)

delta_lab <- sprintf("%+.1f years (DS \u2212 TC)", delta_years)

# ---- now add geoms ----
p_box <- p_box +
  geom_segment(
    aes(x = x_min2, xend = x_max2, y = y_line, yend = y_line),
    inherit.aes = FALSE,
    linewidth = 0.45,
    color = "black"
  ) +
  geom_text(
    aes(x = x_mid, y = y_text, label = p_lab),
    inherit.aes = FALSE,
    size = 4.2,
    color = "black"
  ) +
  geom_text(
    aes(x = x_mid, y = y_line - 0.06 * diff(yrng), label = delta_lab),
    inherit.aes = FALSE,
    size = 3,
    color = "black"
  ) +
  coord_cartesian(ylim = c(yrng[1], y_text + 0.03 * diff(yrng)))


# ----------------------------
# C) SAVE FIGURES (use your same dims)
# ----------------------------
ggsave(file.path(out_dir, "panel_TC_PC1_vs_Age.pdf"), p_tc,  width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, "panel_DS_PC1_vs_Age.pdf"), p_ds,  width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, "panel_DiffAge_boxplot.pdf"), p_box, width = 5.0, height = 4.8, device = cairo_pdf)

ggsave(file.path(out_dir, "panel_TC_PC1_vs_Age.png"), p_tc,  width = 5.5, height = 4.5, dpi = 300)
ggsave(file.path(out_dir, "panel_DS_PC1_vs_Age.png"), p_ds,  width = 5.5, height = 4.5, dpi = 300)
ggsave(file.path(out_dir, "panel_DiffAge_boxplot.png"), p_box, width = 5.0, height = 4.8, dpi = 300)

message("STEP 3 complete. Plots + tables written to: ", out_dir)

###---------- calculation of mean and median DiffAge in DS----------------------#####################
# Mean difference (DS − TC)
diff_mean <- mean(df_ds$DiffAge, na.rm = TRUE) - mean(df_ctrl$DiffAge, na.rm = TRUE)

# Median difference (DS − TC)
diff_median <- median(df_ds$DiffAge, na.rm = TRUE) - median(df_ctrl$DiffAge, na.rm = TRUE)

diff_mean
diff_median

# ===== SNIPPET 1: per-subset behavior (z-score vs Age), TC & DS with separate fits =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(ggplot2); library(ggrepel); library(patchwork); library(stringr)
})

base    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
out_dir <- file.path(base, "Clock_0.75_unfiltered")
dir.create(file.path(out_dir, "subset_plots"), showWarnings = FALSE)

# palette
pal <- c(TC = "#0533ff", DS = "#ff2600")

# load caches from Steps 1 & 2
cache1  <- readRDS(file.path(out_dir, "STEP1_cache.rds"))   # has tall31, src_cache
cache2  <- readRDS(file.path(out_dir, "STEP2_cache.rds"))   # has z_ctrl, z_ds
tall31  <- cache1$tall31
z_ctrl  <- cache2$z_ctrl
z_ds    <- cache2$z_ds
src_cache <- cache2$src_cache

# helper to assemble ages for a set of sample IDs
# get_age_tbl <- function(sf, pool) {
#   src_cache[[sf]]$design %>%
#     filter(sampleName %in% pool) %>%
#     transmute(sampleName, Age = suppressWarnings(as.numeric(ageAtDraw)))
# }
# age_ctrl <- bind_rows(lapply(names(src_cache), get_age_tbl, pool = colnames(z_ctrl))) %>%
#   distinct(sampleName, .keep_all = TRUE)
# age_ds   <- bind_rows(lapply(names(src_cache), get_age_tbl, pool = colnames(z_ds))) %>%
#   distinct(sampleName, .keep_all = TRUE)
# Ages + sex (align)
get_meta_tbl <- function(sf, pool) {
  src_cache[[sf]]$design %>%
    filter(sampleName %in% pool) %>%
    transmute(
      sampleName = as.character(sampleName),
      Age = suppressWarnings(as.numeric(ageAtDraw)),
      sex = tolower(as.character(sex))  # <-- your values are "female"/"male"
    )
}

meta_ctrl <- bind_rows(lapply(names(src_cache), get_meta_tbl, pool = colnames(z_ctrl))) %>%
  distinct(sampleName, .keep_all = TRUE) %>%
  filter(is.finite(Age), sex %in% c("female","male")) %>%
  mutate(sex = factor(sex, levels = c("female","male")))  # <-- choose reference (female)

meta_ds <- bind_rows(lapply(names(src_cache), get_meta_tbl, pool = colnames(z_ds))) %>%
  distinct(sampleName, .keep_all = TRUE) %>%
  filter(is.finite(Age), sex %in% c("female","male")) %>%
  mutate(sex = factor(sex, levels = levels(meta_ctrl$sex))) # <-- align levels to controls
# ---- add these right here (SNIPPET 1 needs age_ctrl/age_ds) ----
age_ctrl <- meta_ctrl %>% select(sampleName, Age)
age_ds   <- meta_ds   %>% select(sampleName, Age)

# df_ctrl <- tibble(sampleName = rownames(pc_ctrl), PC1 = pc_ctrl[, "PC1", drop = TRUE]) %>%
#   left_join(meta_ctrl, by = "sampleName")
# 
# df_ds <- tibble(sampleName = rownames(pc_ds), PC1 = pc_ds[, "PC1", drop = TRUE]) %>%
#   left_join(meta_ds, by = "sampleName")

# build a plotting function for one feature
plot_one_subset <- function(feat) {
  # TC data for this feature
  d_tc <- tibble(sampleName = colnames(z_ctrl),
                 z = as.numeric(z_ctrl[feat, ])) %>%
    left_join(age_ctrl, by = "sampleName") %>%
    mutate(Group = "TC") %>%
    filter(is.finite(z), is.finite(Age))
  # DS data
  d_ds <- tibble(sampleName = colnames(z_ds),
                 z = as.numeric(z_ds[feat, ])) %>%
    left_join(age_ds, by = "sampleName") %>%
    mutate(Group = "DS") %>%
    filter(is.finite(z), is.finite(Age))
  d <- bind_rows(d_tc, d_ds)
  
  # readable label root::terminal
  label <- {
    bits <- strsplit(feat, "/", fixed = TRUE)[[1]]
    if (length(bits) < 2) feat else paste0(paste(bits[-length(bits)], collapse="/"), "::", tail(bits,1))
  }
  
  ggplot(d, aes(x = Age, y = z, color = Group)) +
    geom_point(alpha = 0.9, size = 2.2) +
    geom_smooth(method = "lm", se = TRUE, size = 0.7) +             # separate fits by color
    scale_color_manual(values = pal) +
    labs(title = label, x = "Age (years)", y = "z-score (control-anchored)") +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          plot.title = element_text(size = 10, hjust = 0))
}

# generate and save each subset plot; also store for the master grid
plots <- vector("list", length = nrow(tall31))
names(plots) <- tall31$feature

i <- 0L
for (feat in tall31$feature) {
  i <- i + 1L
  p <- plot_one_subset(feat)
  plots[[i]] <- p
  # sanitize filename
  fn <- str_replace_all(feat, "[^A-Za-z0-9_\\-]+", "_")
  ggsave(file.path(out_dir, "subset_plots", paste0("subset_", fn, ".pdf")),
         p, width = 4.2, height = 3.2, device = cairo_pdf)
  ggsave(file.path(out_dir, "subset_plots", paste0("subset_", fn, ".png")),
         p, width = 4.2, height = 3.2, dpi = 300)
}

# master grid (small multiples). adjust ncol to taste
master <- wrap_plots(plots, ncol = 5) +
  plot_annotation(title = "Per-subset behavior: z-score vs Age (TC & DS, separate fits)")

ggsave(file.path(out_dir, "subset_plots", "ALL_subsets_small_multiples.pdf"),
       master, width = 22, height = 15, device = cairo_pdf)
ggsave(file.path(out_dir, "subset_plots", "ALL_subsets_small_multiples.png"),
       master, width = 22, height = 15, dpi = 250)

message("SNIPPET 1 complete: wrote individual subset plots and a master grid to: ",
        file.path(out_dir, "subset_plots"))


# ===== SNIPPET 2 (fixed to your lineage labels): PC1 loadings as rectangles =====


suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(stringr)
})

base        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
out_dir     <- file.path(base, "Clock_0.75_unfiltered")
loadings_fp <- file.path(out_dir, "pca_loadings_rotation.csv")        # from Step 3
mapping_fp  <- file.path(out_dir, "lineageMappingTable.csv")          # your file: subset,lineage

# 1) Load PC1 loadings
L <- read_csv(loadings_fp, show_col_types = FALSE)
# Standardize 'feature' column name if needed
if (!"feature" %in% names(L)) {
  rn <- intersect(names(L), c("X1","rowname","subset","Feature","feature"))
  if (length(rn) == 0) stop("Loadings file is missing a feature column. Has: ", paste(names(L), collapse=" | "))
  names(L)[names(L) == rn[1]] <- "feature"
}
stopifnot("PC1" %in% names(L))

# 2) Load lineage mapping (subset,lineage) and normalize minimal whitespace
M <- read_csv(mapping_fp, show_col_types = FALSE)
if (!all(c("subset","lineage") %in% names(M))) {
  stop("Mapping file must have columns: subset, lineage. Has: ", paste(names(M), collapse=" | "))
}
M <- M %>%
  mutate(subset  = str_squish(subset),
         lineage = str_squish(lineage))

# 3) Join EXACTLY on feature==subset (your strings are canonical)
DF <- L %>%
  mutate(feature = str_squish(feature)) %>%
  select(feature, loading = PC1) %>%
  left_join(M %>% rename(feature = subset), by = "feature")

# 3a) Report any unmapped features (should be zero)
unmapped <- DF %>% filter(is.na(lineage)) %>% pull(feature)
if (length(unmapped) > 0) {
  message("Lineage mapping missing for ", length(unmapped), " feature(s):\n  - ",
          paste(unmapped, collapse = "\n  - "))
  # If you want to stop hard instead of message:
  # stop("Unmapped features present. See console output.")
}

# 4) Fix lineage levels EXACTLY as in your file
DF <- DF %>%
  mutate(lineage = factor(lineage, levels = c("Bcells","Plasmablasts", "CD8Teff","CD4Teff","NKT")))



pal_lineage <- c(
  "Bcells"      = "#332288",  # deep indigo
  "Plasmablasts"      = "#117733",  # forest teal
  "CD8Teff"     = "#88CCEE",  # pale cyan
  "CD4Teff"  = "#DDCC77",  # sand
  "NKT"        = "#CC6677"   # dusty rose
)

# 5) Order by |loading| (descending), sign via x-direction
DF <- DF %>%
  mutate(abs_loading = abs(loading)) %>%
  arrange(desc(abs_loading)) %>%
  mutate(feature_f = factor(feature, levels = rev(feature)))

# 6) Plot as rectangles (horizontal bars)
p <- ggplot(DF, aes(x = loading, y = feature_f, fill = lineage)) +
  geom_col(width = 0.7, color = "grey30") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_fill_manual(values = pal_lineage, drop = FALSE, name = "Lineage") +
  labs(title = "PC1 loadings (Controls PCA) for 30 features",
       x = "PC1 loading (signed)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot",
        axis.text.y = element_text(size = 8),
        legend.position = "right")

ggsave(file.path(out_dir, "pc1_loadings_bars_exactLineage.pdf"), p,
       width = 8.5, height = 7.5, device = cairo_pdf)
ggsave(file.path(out_dir, "pc1_loadings_bars_exactLineage.png"), p,
       width = 8.5, height = 7.5, dpi = 300)

message("PC1 bar plot written to: ", out_dir)

# ===== SNIPPET 3: volcano of 26 features: slope_age vs -log10(FDR_file) =====


suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel); library(scales); library(stringr)
})

base        <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF"
tall_75_path<- file.path(base, "Cluster_0.75_results/MASTER_age_screen_significant_global_clusters_TALL.csv")
out_dir     <- file.path(base, "Clock_0.75_unfiltered")

V <- read_csv(tall_75_path, show_col_types = FALSE)
# ensure slope_age, FDR_file present
stopifnot(all(c("subset","slope_age","FDR_file") %in% names(V)))

suppressPackageStartupMessages({ library(ggplot2); library(ggrepel); library(scales); library(grid) })

# V is your 31-row table from SNIPPET 3
suppressPackageStartupMessages({ library(ggplot2); library(ggrepel); library(scales); library(dplyr) })

# Assume V is your 31-row table with columns: subset, slope_age, FDR_file
V <- V %>%
  mutate(
    neglogFDR = -log10(pmax(FDR_file, 1e-300)),
    Direction = if_else(slope_age >= 0, "↑ with age", "↓ with age"),
    side      = if_else(slope_age >= 0, "right", "left")
  )

pal_dir <- c("↑ with age" = "#1b9e77", "↓ with age" = "#d95f02")

# give labels room outside the plotting area
xr <- range(V$slope_age, na.rm = TRUE)
x_pad <- diff(xr) * 0.35           # bigger gutters than before
y_max <- max(V$neglogFDR, na.rm = TRUE)

# remove FDR-based point sizes & its legend, and pull labels closer to points

# points: fixed size, only color = Direction (no size legend)
p_vol <- ggplot(V, aes(x = slope_age, y = neglogFDR)) +
  geom_hline(yintercept = -log10(0.001), linetype = 3, color = "grey60") +
  geom_vline(xintercept = 0,            linetype = 2, color = "grey65") +
  geom_point(aes(color = Direction), size = 2.6, alpha = 0.95, show.legend = TRUE) +
  scale_color_manual(values = pal_dir, name = NULL) +
  scale_y_continuous(limits = c(0, max(V$neglogFDR, na.rm = TRUE) + 0.2),
                     expand = expansion(mult = c(0, 0.01))) +
  labs(title = "Volcano: age association per feature (26 subsets)",
       subtitle = "x = slope_age (↓ left, ↑ right); y = −log10(FDR_file); dashed line = 0.001",
       x = "slope_age (pp / year)", y = expression(-log[10]("FDR_file"))) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot",
        legend.position = "right",
        plot.margin = margin(t = 10, r = 140, b = 10, l = 140)) +
  guides(size = "none")   # ensure no size legend appears
# Force y-axis to start at 2 (with tiny headroom at top)
y_top <- max(V$neglogFDR, na.rm = TRUE) + 0.1
p_vol <- p_vol + scale_y_continuous(limits = c(2, y_top), expand = c(0, 0))


# Remove the old repel layers, then add this single, all-direction repel
p_vol <- p_vol +
  ggrepel::geom_text_repel(
    aes(label = subset, color = Direction),
    direction       = "both",   # <-- repel in x and y
    nudge_x         = 0,        # keep labels near points
    nudge_y         = 0,
    size            = 3.2,      # <-- bigger, readable font
    box.padding     = 0.18,     # tight boxes so labels can pack
    point.padding   = 0.20,
    min.segment.length = 0,
    segment.size    = 0.25,
    segment.color   = "grey55",
    segment.alpha   = 0.7,
    force           = 2,        # balanced push
    force_pull      = 1,
    max.overlaps    = Inf,      # keep all labels
    max.iter        = 200000,   # let it fully resolve
    max.time        = 10,
    show.legend     = FALSE
  ) +
  coord_cartesian(clip = "off")  # allow labels to extend past panel

# Save wider
ggsave(file.path(out_dir, "volcano_26_subsets_readable_wide.pdf"),
       p_vol, width = 13, height = 8.5, device = cairo_pdf)
ggsave(file.path(out_dir, "volcano_26_subsets_readable_wide.png"),
       p_vol, width = 13, height = 8.5, dpi = 300)

# ===== Mini-clock volcano (UNFILTERED): per-subset DiffAge_j DS vs TC =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(ggplot2); library(ggrepel); library(scales); library(stringr)
})

# --- paths (UNFILTERED model) ---
base_unf  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered"
z_ctrl_fp <- file.path(base_unf, "z_ctrl.csv")                                  # Controls z (features x samples)
z_ds_fp   <- file.path(base_unf, "z_ds.csv")                                    # DS z (features x samples)
cache2_fp <- file.path(base_unf, "STEP2_cache.rds")                             # has src_cache (designs)
out_csv   <- file.path(base_unf, "miniclock_DiffAge_by_subset_UNFILTERED.csv")

# --- load z (control-anchored) + cache (for Age/sex) ---
Zc <- read_csv(z_ctrl_fp, show_col_types = FALSE) %>% rename(subset = feature)
Zd <- read_csv(z_ds_fp,   show_col_types = FALSE) %>% rename(subset = feature)
cache2 <- readRDS(cache2_fp)
src_cache <- cache2$src_cache

# utility: design for a set of samples (add group label)
get_design_for <- function(samples, group) {
  bind_rows(lapply(names(src_cache), function(sf) {
    src_cache[[sf]]$design %>%
      filter(sampleName %in% samples, timePoint == "T1") %>%
      transmute(sampleName,
                Age = suppressWarnings(as.numeric(ageAtDraw)),
                sex = as.factor(sex),
                Group = group)
  })) %>% distinct(sampleName, .keep_all = TRUE)
}

# gather sample lists
ctrl_samples <- setdiff(names(Zc), "subset")
ds_samples   <- setdiff(names(Zd), "subset")

# long z tables
Zc_long <- Zc %>% pivot_longer(-subset, names_to = "sampleName", values_to = "z")
Zd_long <- Zd %>% pivot_longer(-subset, names_to = "sampleName", values_to = "z")

# designs (Age, sex, Group)
D_ctrl <- get_design_for(ctrl_samples, "TC") %>% filter(is.finite(Age), !is.na(sex))
D_ds   <- get_design_for(ds_samples,   "DS") %>% filter(is.finite(Age), !is.na(sex))

# align to design rows
Zc_long <- Zc_long %>% semi_join(D_ctrl, by = "sampleName")
Zd_long <- Zd_long %>% semi_join(D_ds,   by = "sampleName")

# per-subset mini-clock fit in CONTROLS: Age ~ z + sex
subs <- intersect(unique(Zc_long$subset), unique(Zd_long$subset))
fit_one <- function(sub) {
  dc <- Zc_long %>% filter(subset == sub) %>% left_join(D_ctrl, by = "sampleName") %>%
    filter(is.finite(z), is.finite(Age))
  if (nrow(dc) < 10 || n_distinct(dc$sex) < 1) return(NULL)
  fit <- tryCatch(lm(Age ~ z + sex, data = dc), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  
  # predict ControlAge_j for both groups; compute DiffAge_j
  dd_ctrl <- dc %>%
    mutate(ControlAge_j = predict(fit, newdata = dc),
           DiffAge_j    = ControlAge_j - Age) %>%
    transmute(subset = sub, sampleName, Group, DiffAge_j)
  
  dd_ds <- Zd_long %>% filter(subset == sub) %>% left_join(D_ds, by = "sampleName") %>%
    filter(is.finite(z), is.finite(Age)) %>%
    mutate(ControlAge_j = predict(fit, newdata = cur_data()),
           DiffAge_j    = ControlAge_j - Age) %>%
    transmute(subset = sub, sampleName, Group, DiffAge_j)
  
  bind_rows(dd_ctrl, dd_ds)
}

per_sample <- map(subs, fit_one) %>% bind_rows()
if (nrow(per_sample) == 0) stop("No mini-clocks could be fit with the available Controls.")

# DS vs TC per subset on DiffAge_j
summ <- per_sample %>%
  group_by(subset) %>%
  summarise(
    n_TC   = sum(Group == "TC"),
    n_DS   = sum(Group == "DS"),
    med_TC = median(DiffAge_j[Group == "TC"], na.rm = TRUE),
    med_DS = median(DiffAge_j[Group == "DS"], na.rm = TRUE),
    delta  = med_DS - med_TC,
    p_val  = tryCatch(wilcox.test(DiffAge_j ~ Group)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    FDR = p.adjust(p_val, method = "BH"),
    neglogP   = -log10(pmax(p_val, 1e-300)),
    neglogFDR = -log10(pmax(FDR,  1e-300)),
    Direction = if_else(delta >= 0, "DS older (Δ>0)", "DS younger (Δ<0)")
  )

write_csv(summ, out_csv)


# --- volcano plots (raw p and FDR) ---
pal_dir <- c("DS older (Δ>0)" = "#1b9e77", "DS younger (Δ<0)" = "#d95f02")

# ---- label/repel knobs (tune once, used twice) ----
label_size_pt   <- 4.5     # big + readable
repel_box_pad   <- 0.55
repel_point_pad <- 0.30
repel_force     <- 2.2
repel_pull      <- 0.6
seg_size        <- 0.25

# give labels room outside panel
volcano_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title.position = "plot",
    plot.margin = margin(t = 10, r = 35, b = 10, l = 10)  # extra right margin for labels
  )

p_raw <- ggplot(summ, aes(x = delta, y = neglogP, color = Direction)) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_point(size = 2.8, alpha = 0.95) +
  ggrepel::geom_text_repel(
    aes(label = subset),
    size = label_size_pt,
    max.overlaps = Inf,
    show.legend = FALSE,
    box.padding = repel_box_pad,
    point.padding = repel_point_pad,
    force = repel_force,
    force_pull = repel_pull,
    min.segment.length = 0,
    segment.size = seg_size,
    seed = 1
  ) +
  scale_color_manual(values = pal_dir, name = NULL) +
  labs(
    title = "Mini-clock volcano (UNFILTERED): Δ median DiffAge (DS − TC) vs −log10(p)",
    subtitle = "Controls fit Age ~ z_subset + sex; predict ControlAge_subset; DiffAge_subset = ControlAge_subset − Age",
    x = expression(Delta*" median DiffAge (DS − TC) [years]"),
    y = expression(-log[10]*"(p)")
  ) +
  volcano_theme +
  coord_cartesian(clip = "off")

p_fdr <- ggplot(summ, aes(x = delta, y = neglogFDR, color = Direction)) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_point(size = 2.8, alpha = 0.95) +
  ggrepel::geom_text_repel(
    aes(label = subset),
    size = label_size_pt,
    max.overlaps = Inf,
    show.legend = FALSE,
    box.padding = repel_box_pad,
    point.padding = repel_point_pad,
    force = repel_force,
    force_pull = repel_pull,
    min.segment.length = 0,
    segment.size = seg_size,
    seed = 1
  ) +
  scale_color_manual(values = pal_dir, name = NULL) +
  labs(
    title = "Mini-clock volcano (UNFILTERED): Δ median DiffAge (DS − TC) vs −log10(FDR)",
    subtitle = "Controls fit Age ~ z_subset + sex; predict ControlAge_subset; DiffAge_subset = ControlAge_subset − Age",
    x = expression(Delta*" median DiffAge (DS − TC) [years]"),
    y = expression(-log[10]*"(FDR)")
  ) +
  volcano_theme +
  coord_cartesian(clip = "off")

# Export a little larger so the big labels don’t fight the canvas
ggsave(file.path(base_unf, "volcano_miniclock_DSvsTC_rawP_UNFILTERED.pdf"), p_raw, width = 13, height = 8.5, device = cairo_pdf)
ggsave(file.path(base_unf, "volcano_miniclock_DSvsTC_rawP_UNFILTERED.png"), p_raw, width = 13, height = 8.5, dpi = 300)
ggsave(file.path(base_unf, "volcano_miniclock_DSvsTC_FDR_UNFILTERED.pdf"),  p_fdr, width = 13, height = 8.5, device = cairo_pdf)
ggsave(file.path(base_unf, "volcano_miniclock_DSvsTC_FDR_UNFILTERED.png"),  p_fdr, width = 13, height = 8.5, dpi = 300)

message("Wrote: ", out_csv, " and volcano plots (rawP & FDR) to ", base_unf)


# ==== Age vs Predicted Age for one subset ====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(stringr)
})

# --- inputs from your UNFILTERED mini-clock cache ---
base_unf  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered"
z_ctrl_fp <- file.path(base_unf, "z_ctrl.csv")        # Controls z (features x samples); col "feature"
z_ds_fp   <- file.path(base_unf, "z_ds.csv")          # DS z (features x samples); col "feature"
cache2_fp <- file.path(base_unf, "STEP2_cache.rds")   # contains $src_cache with per-file designs

# --- outputs ---
subset_str <- "CD8Teff/Tstem/CCR7+/ICOS low+/CCR4+"
out_tbl    <- file.path(base_unf, "per_subject_DiffAge_CD8Teff_Tstem_CCR7_ICOSlow_CCR4.csv")
out_pdf    <- file.path(base_unf, "Age_vs_PredAge_CD8Teff_Tstem_CCR7_ICOSlow_CCR4.pdf")
out_png    <- file.path(base_unf, "Age_vs_PredAge_CD8Teff_Tstem_CCR7_ICOSlow_CCR4.png")

# --- load data ---
Zc <- readr::read_csv(z_ctrl_fp, show_col_types = FALSE) %>% dplyr::rename(subset = feature)
Zd <- readr::read_csv(z_ds_fp,   show_col_types = FALSE) %>% dplyr::rename(subset = feature)
cache2 <- readRDS(cache2_fp)
src_cache <- cache2$src_cache

# helper: collect design rows for a set of samples at T1
get_design_for <- function(samples, group) {
  dplyr::bind_rows(lapply(names(src_cache), function(sf) {
    src_cache[[sf]]$design %>%
      dplyr::filter(sampleName %in% samples, timePoint == "T1") %>%
      dplyr::transmute(sampleName,
                       Age = suppressWarnings(as.numeric(ageAtDraw)),
                       sex = as.factor(sex),
                       Group = group)
  })) %>%
    dplyr::distinct(sampleName, .keep_all = TRUE) %>%
    dplyr::filter(is.finite(Age), !is.na(sex))
}

# --- gather sample ids and long z for the target subset only ---
# ctrl_samples <- setdiff(names(Zc), "subset")
# ds_samples   <- setdiff(names(Zd), "subset")
# 
# Zc_long <- Zc %>% dplyr::filter(subset == subset_str) %>%
#   tidyr::pivot_longer(-subset, names_to = "sampleName", values_to = "z")
# 
# Zd_long <- Zd %>% dplyr::filter(subset == subset_str) %>%
#   tidyr::pivot_longer(-subset, names_to = "sampleName", values_to = "z")
# 
# D_ctrl <- get_design_for(ctrl_samples, "TC")
# D_ds   <- get_design_for(ds_samples,   "DS")
# 
# Dc <- Zc_long %>% dplyr::semi_join(D_ctrl, by = "sampleName") %>%
#   dplyr::left_join(D_ctrl, by = "sampleName") %>%
#   dplyr::filter(is.finite(z), is.finite(Age))
# Dd <- Zd_long %>% dplyr::semi_join(D_ds, by = "sampleName") %>%
#   dplyr::left_join(D_ds, by = "sampleName") %>%
#   dplyr::filter(is.finite(z), is.finite(Age))
# 
# stopifnot(nrow(Dc) > 0)

# --- gather sample ids and long z for the target subset only ---
ctrl_samples <- setdiff(names(Zc), "subset")
ds_samples   <- setdiff(names(Zd), "subset")

# normalize labels to avoid invisible whitespace/case mismatches
subset_str_n <- trimws(subset_str)
Zc <- Zc %>% mutate(subset = trimws(as.character(subset)))
Zd <- Zd %>% mutate(subset = trimws(as.character(subset)))

# 1) hard check: does the subset exist in controls?
if (!subset_str_n %in% Zc$subset) {
  # show a few "near" candidates using fixed substring search (NOT regex)
  key <- "CD8Teff/Tstem"
  near <- Zc$subset[grepl(key, Zc$subset, fixed = TRUE)]
  stop(
    "subset_str not found in Zc$subset.\n",
    "subset_str = '", subset_str, "'\n",
    "After trimws = '", subset_str_n, "'\n",
    "Example available subsets (first 20):\n - ",
    paste(head(Zc$subset, 20), collapse = "\n - "),
    if (length(near) > 0) paste0("\n\nCandidates containing '", key, "':\n - ", paste(near, collapse = "\n - ")) else ""
  )
}

# pivot ONLY the target subset
Zc_long <- Zc %>% filter(subset == subset_str_n) %>%
  pivot_longer(-subset, names_to = "sampleName", values_to = "z") %>%
  mutate(sampleName = trimws(as.character(sampleName)))

Zd_long <- Zd %>% filter(subset == subset_str_n) %>%
  pivot_longer(-subset, names_to = "sampleName", values_to = "z") %>%
  mutate(sampleName = trimws(as.character(sampleName)))

D_ctrl <- get_design_for(ctrl_samples, "TC") %>%
  mutate(sampleName = trimws(as.character(sampleName)))
D_ds   <- get_design_for(ds_samples,   "DS") %>%
  mutate(sampleName = trimws(as.character(sampleName)))

# diagnostics: sample overlap and NA situation
ov_ctrl <- length(intersect(Zc_long$sampleName, D_ctrl$sampleName))
msg <- paste0(
  "Diagnostics for subset '", subset_str_n, "':\n",
  "  Zc_long rows = ", nrow(Zc_long), "\n",
  "  D_ctrl rows  = ", nrow(D_ctrl), "\n",
  "  sample overlap (controls) = ", ov_ctrl, "\n",
  "  non-NA z in controls = ", sum(is.finite(Zc_long$z)), "\n"
)
message(msg)

# build Dc / Dd WITHOUT semi_join first (more informative), then filter
Dc <- Zc_long %>%
  left_join(D_ctrl, by = "sampleName") %>%
  filter(is.finite(z), is.finite(Age))

Dd <- Zd_long %>%
  left_join(D_ds, by = "sampleName") %>%
  filter(is.finite(z), is.finite(Age))

# now the stop tells you it's truly empty after join + filters
if (nrow(Dc) == 0) {
  stop(
    "No usable control rows for subset after joining Age/sex and filtering finite z/Age.\n",
    "Likely causes:\n",
    "  (a) sampleName mismatch between Zc columns and design sampleName,\n",
    "  (b) Age missing/non-numeric for matched samples,\n",
    "  (c) all z are NA for this subset in controls.\n",
    "See diagnostics message above."
  )
}


# --- fit control-trained mini-clock: Age ~ z + sex (controls only) ---
fit <- lm(Age ~ z + sex, data = Dc)

# --- predict control-age for both groups; compute DiffAge_j ---
Dc2 <- Dc %>%
  dplyr::mutate(
    PredictedAge = as.numeric(predict(fit, newdata = Dc)),
    DiffAge_j    = PredictedAge - Age
  ) %>%
  dplyr::select(sampleName, Group, sex, Age, PredictedAge, DiffAge_j)

Dd2 <- Dd %>%
  dplyr::mutate(
    PredictedAge = as.numeric(predict(fit, newdata = Dd)),
    DiffAge_j    = PredictedAge - Age
  ) %>%
  dplyr::select(sampleName, Group, sex, Age, PredictedAge, DiffAge_j)

per_subject <- dplyr::bind_rows(Dc2, Dd2) %>%
  dplyr::arrange(Group, sampleName)

readr::write_csv(per_subject, out_tbl)
cat("Wrote table: ", out_tbl, " (rows: ", nrow(per_subject), ")\n", sep = "")

# --- metrics for subtitle (overall and by group) ---
rmse_fun <- function(a, p) sqrt(mean((p - a)^2, na.rm = TRUE))
summ_overall <- per_subject %>%
  dplyr::summarise(
    r    = suppressWarnings(cor(Age, PredictedAge, use = "complete.obs")),
    rmse = rmse_fun(Age, PredictedAge)
  )
summ_by <- per_subject %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    n = dplyr::n(),
    r = suppressWarnings(cor(Age, PredictedAge, use = "complete.obs")),
    rmse = rmse_fun(Age, PredictedAge),
    .groups = "drop"
  )

sub_txt <- sprintf("Subset: %s | overall r=%.2f, RMSE=%.2f yrs | TC r=%.2f RMSE=%.2f | DS r=%.2f RMSE=%.2f",
                   subset_str,
                   summ_overall$r, summ_overall$rmse,
                   summ_by$r[summ_by$Group=="TC"], summ_by$rmse[summ_by$Group=="TC"],
                   summ_by$r[summ_by$Group=="DS"], summ_by$rmse[summ_by$Group=="DS"])

# --- plot: chronological Age vs Predicted Age, DS=red, TC=blue ---


pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

p <- ggplot(per_subject, aes(x = Age, y = PredictedAge, color = Group)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  geom_point(size = 2.8, alpha = 0.9) +
  stat_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  scale_color_manual(values = pal_grp, name = "Group") +
  coord_equal() +
  labs(
    title = "Chronological age vs predicted age (control-trained mini-clock)",
    subtitle = sub_txt,
    x = "Chronological age (years)",
    y = "Predicted age (years)"
  ) +
  theme_classic(base_size = 10) +
  theme(plot.title.position = "plot")

ggsave(out_pdf, p, width = 7.5, height = 6.0, device = cairo_pdf)
ggsave(out_png, p, width = 7.5, height = 6.0, dpi = 300)
cat("Wrote plots:\n  - ", out_pdf, "\n  - ", out_png, "\n", sep = "")





# ===== Hand-check tables for mini-clock (UNFILTERED): coefficients and per-subject predictions =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
})

# --- inputs (your UNFILTERED run) ---
base_unf  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered"
z_ctrl_fp <- file.path(base_unf, "z_ctrl.csv")        # Controls z (features x samples); col "feature"
z_ds_fp   <- file.path(base_unf, "z_ds.csv")          # DS z (features x samples); col "feature"
cache2_fp <- file.path(base_unf, "STEP2_cache.rds")   # contains $src_cache with per-file designs

# --- outputs ---
coeffs_out <- file.path(base_unf, "model_coeffs_UNFILTERED.csv")
preds_out  <- file.path(base_unf, "per_subject_predictions_UNFILTERED.csv")

# --- load ---
Zc <- readr::read_csv(z_ctrl_fp, show_col_types = FALSE) %>% dplyr::rename(subset = feature)
Zd <- readr::read_csv(z_ds_fp,   show_col_types = FALSE) %>% dplyr::rename(subset = feature)
cache2 <- readRDS(cache2_fp)
src_cache <- cache2$src_cache

# --- helpers ---
collect_design <- function(samples, group_label) {
  d <- dplyr::bind_rows(lapply(names(src_cache), function(sf) {
    src_cache[[sf]]$design %>%
      dplyr::filter(sampleName %in% samples, timePoint == "T1") %>%
      dplyr::transmute(sampleName,
                       Age = suppressWarnings(as.numeric(ageAtDraw)),
                       sex = as.character(sex),
                       Group = group_label)
  }))
  d %>%
    dplyr::distinct(sampleName, .keep_all = TRUE) %>%
    dplyr::filter(is.finite(Age), !is.na(sex))
}

rmse_fun <- function(a, p) sqrt(mean((p - a)^2, na.rm = TRUE))

# lock sex reference if possible; otherwise record whatever is present
standardize_sex <- function(char_vec) {
  # try to normalize common spellings to "Male"/"Female" without regex
  v <- trimws(char_vec)
  v[v %in% c("M","m","male","Male","MALE")] <- "Male"
  v[v %in% c("F","f","female","Female","FEMALE")] <- "Female"
  v
}

# --- gather samples ---
ctrl_samples <- setdiff(names(Zc), "subset")
ds_samples   <- setdiff(names(Zd), "subset")

D_ctrl <- collect_design(ctrl_samples, "TC") %>%
  dplyr::mutate(sex = standardize_sex(sex))
D_ds   <- collect_design(ds_samples,   "DS") %>%
  dplyr::mutate(sex = standardize_sex(sex))

# --- long z (stacked) ---
Zc_long <- Zc %>% tidyr::pivot_longer(-subset, names_to = "sampleName", values_to = "z")
Zd_long <- Zd %>% tidyr::pivot_longer(-subset, names_to = "sampleName", values_to = "z")

# --- intersect subsets present in both groups ---
subs <- intersect(unique(Zc_long$subset), unique(Zd_long$subset))

# --- main loop over subsets: fit on controls, collect coeffs, predict for all ---
coeff_rows <- list()
pred_rows  <- list()

for (sub in subs) {
  # controls only for fitting
  Dc <- Zc_long %>% dplyr::filter(subset == sub) %>%
    dplyr::left_join(D_ctrl, by = "sampleName") %>%
    dplyr::filter(is.finite(z), is.finite(Age))
  if (nrow(Dc) < 10) next
  
  # lock factor levels if possible
  sex_levels <- unique(Dc$sex)
  if (all(c("Male","Female") %in% sex_levels)) {
    Dc$sex <- factor(Dc$sex, levels = c("Male","Female"))
  } else {
    # keep observed order; record reference for the table
    Dc$sex <- factor(Dc$sex)
  }
  sex_ref <- levels(Dc$sex)[1]
  
  # fit control model
  fit <- tryCatch(lm(Age ~ z + sex, data = Dc), error = function(e) NULL)
  if (is.null(fit)) next
  
  s <- summary(fit)
  co <- coef(fit)
  
  # named pulls with safety
  beta0   <- unname(if ("(Intercept)" %in% names(co)) co["(Intercept)"] else NA_real_)
  betaz   <- unname(if ("z" %in% names(co))            co["z"]           else NA_real_)
  
  # pick the one sex coefficient if it exists (two-level case); else NA
  beta_sex <- NA_real_
  if (any(grepl("^sex", names(co), fixed = FALSE))) {
    nm <- names(co)[startsWith(names(co), "sex")]
    # take the first non-intercept sex column
    beta_sex <- unname(co[nm[1]])
  }
  
  # controls diagnostics
  r2    <- unname(s$r.squared)
  r2adj <- unname(s$adj.r.squared)
  sigma <- unname(s$sigma)
  aicv  <- tryCatch(AIC(fit), error = function(e) NA_real_)
  Dc$PredictedAge <- as.numeric(predict(fit, newdata = Dc))
  rmse_c <- rmse_fun(Dc$Age, Dc$PredictedAge)
  
  coeff_rows[[sub]] <- tibble::tibble(
    subset = sub,
    n_controls_used = nrow(Dc),
    sex_ref = sex_ref,
    beta0 = beta0,
    beta_z = betaz,
    beta_sex = beta_sex,
    r_squared = r2,
    adj_r_squared = r2adj,
    sigma = sigma,
    rmse_controls = rmse_c,
    aic = aicv
  )
  
  # predictions for BOTH groups with same fit
  # controls
  Dc_out <- Dc %>%
    dplyr::transmute(subset = sub, sampleName, Group, sex = as.character(sex),
                     Age, PredictedAge = PredictedAge, DiffAge_j = PredictedAge - Age)
  # DS
  Dd <- Zd_long %>% dplyr::filter(subset == sub) %>%
    dplyr::left_join(D_ds, by = "sampleName") %>%
    dplyr::filter(is.finite(z), is.finite(Age))
  if (nrow(Dd) > 0) {
    # align sex factor levels to the fit
    if (all(c("Male","Female") %in% levels(Dc$sex))) {
      Dd$sex <- factor(standardize_sex(Dd$sex), levels = c("Male","Female"))
    } else {
      Dd$sex <- factor(Dd$sex, levels = levels(Dc$sex))
    }
    Dd$PredictedAge <- as.numeric(predict(fit, newdata = Dd))
    Dd_out <- Dd %>%
      dplyr::transmute(subset = sub, sampleName, Group, sex = as.character(sex),
                       Age, PredictedAge, DiffAge_j = PredictedAge - Age)
    pred_rows[[sub]] <- dplyr::bind_rows(Dc_out, Dd_out)
  } else {
    pred_rows[[sub]] <- Dc_out
  }
}

# --- bind and write ---
coeff_tab <- dplyr::bind_rows(coeff_rows)
pred_tab  <- dplyr::bind_rows(pred_rows)

readr::write_csv(coeff_tab, coeffs_out)
readr::write_csv(pred_tab,  preds_out)

cat("Wrote:\n - ", coeffs_out, " (rows: ", nrow(coeff_tab), ")\n",
    " - ", preds_out,  " (rows: ", nrow(pred_tab),  ")\n", sep = "")
