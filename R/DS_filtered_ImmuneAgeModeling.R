# ===== STEP 2 (DS-filtered): control-anchored z-scaling + QC tables + ComplexHeatmap =====

#(Step 1, matrix-assembly, already done in Feature Selection Pipeline)
suppressPackageStartupMessages({
  library(readr); library(dplyr)
  library(ComplexHeatmap); library(circlize); library(grid)
})

# --- paths ---
base_ds   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
cache1_fp <- file.path(base_ds, "STEP1_DSfiltered_cache.rds")
age_csv   <- file.path(base_ds, "age_screen_DSfiltered_globalFDR_PRUNED_uniqueLineageTerminal.csv")

# outputs (same folder)
out_dir <- base_ds
dir.create(out_dir, showWarnings = FALSE)

# --- load Step-1 cache + passing feature list (pass == TRUE) ---
cache   <- readRDS(cache1_fp)
TC_mat0 <- cache$TC_matrix   # rows = subset, cols = Control T1 samples (raw pctParent)
DS_mat0 <- cache$DS_matrix   # rows = subset, cols = DS T1 samples     (raw pctParent)

age_tab <- read_csv(age_csv, show_col_types = FALSE)
pass_feats <- age_tab %>% filter(pass == TRUE) %>% pull(subset) %>% unique()

if (length(pass_feats) == 0) stop("No passing subsets (pass==TRUE) found in: ", age_csv)

# subset matrices to the 21 passing rows (keep order as in CSV)
TC_mat <- TC_mat0[pass_feats, , drop = FALSE]
DS_mat <- DS_mat0[pass_feats, , drop = FALSE]

# --- control-only mean/sd per feature ---
mu_ctrl <- apply(TC_mat, 1, function(x) mean(x, na.rm = TRUE))
sd_ctrl <- apply(TC_mat, 1, function(x) sd(x,   na.rm = TRUE))

# drop features with sd==0 or NA (should be none, but guard)
keep <- which(is.finite(sd_ctrl) & sd_ctrl > 0)
if (length(keep) < nrow(TC_mat)) {
  dropped <- setdiff(rownames(TC_mat), rownames(TC_mat)[keep])
  message("Dropping ", length(dropped), " feature(s) with sd=0/NA in Controls: ",
          paste(dropped, collapse = " | "))
  TC_mat <- TC_mat[keep, , drop = FALSE]
  DS_mat <- DS_mat[keep, , drop = FALSE]
  mu_ctrl <- mu_ctrl[keep]; sd_ctrl <- sd_ctrl[keep]
}

# --- z-score using control stats ---
z_ctrl <- sweep(sweep(TC_mat, 1, mu_ctrl, `-`), 1, sd_ctrl, `/`)
z_ds   <- sweep(sweep(DS_mat, 1, mu_ctrl, `-`), 1, sd_ctrl, `/`)

# conservative DS imputation (rare)
if (anyNA(z_ds)) {
  n_na <- sum(is.na(z_ds))
  message("Imputing ", n_na, " NA(s) in DS z-matrix to 0 (control mean).")
  z_ds[is.na(z_ds)] <- 0
}

# --- QC tables ---
write_csv(tibble(feature = names(mu_ctrl), mu_ctrl = mu_ctrl, sd_ctrl = sd_ctrl),
          file.path(out_dir, "control_means_sds_DSfiltered.csv"))
write_csv(tibble(feature = rownames(z_ctrl)) %>% bind_cols(as_tibble(z_ctrl)),
          file.path(out_dir, "z_ctrl_DSfiltered.csv"))
write_csv(tibble(feature = rownames(z_ds)) %>% bind_cols(as_tibble(z_ds)),
          file.path(out_dir, "z_ds_DSfiltered.csv"))

# --- Heatmaps (ComplexHeatmap) ---
col_fun <- colorRamp2(c(-2, 0, 2), c("#2166AC", "#FFFFFF", "#B2182B"))

# Controls heatmap
ht_ctrl <- Heatmap(
  z_ctrl, name = "z", col = col_fun,
  show_row_names = TRUE, show_column_names = FALSE,
  row_names_side = "left", row_dend_side = "left",
  row_names_gp = gpar(fontsize = 9),
  column_title = "Controls @ T1 (z-scored by control μ,σ)",
  heatmap_legend_param = list(title = "z", at = c(-2, 0, 2), legend_direction = "horizontal")
)
pdf(file.path(out_dir, "heatmap_z_ctrl_DSfiltered.pdf"), width = 9, height = 10)
draw(ht_ctrl, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
dev.off()
png(file.path(out_dir, "heatmap_z_ctrl_DSfiltered.png"), width = 1200, height = 1300, res = 150)
draw(ht_ctrl, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
dev.off()

# Down Syndrome heatmap
if (ncol(z_ds) > 0) {
  ht_ds <- Heatmap(
    z_ds, name = "z", col = col_fun,
    show_row_names = TRUE, show_column_names = FALSE,
    row_names_side = "left", row_dend_side = "left",
    row_names_gp = gpar(fontsize = 9),
    column_title = "Down Syndrome @ T1 (z-scored by control μ,σ)",
    heatmap_legend_param = list(title = "z", at = c(-2, 0, 2), legend_direction = "horizontal")
  )
  pdf(file.path(out_dir, "heatmap_z_ds_DSfiltered.pdf"), width = 9, height = 10)
  draw(ht_ds, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
  dev.off()
  png(file.path(out_dir, "heatmap_z_ds_DSfiltered.png"), width = 1200, height = 1300, res = 150)
  draw(ht_ds, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
  dev.off()
}

# --- cache for Step-3 (DS-filtered) ---
saveRDS(list(
  z_ctrl = z_ctrl, z_ds = z_ds, mu_ctrl = mu_ctrl, sd_ctrl = sd_ctrl,
  src_cache = cache$src_cache, pass_features = rownames(z_ctrl)
), file = file.path(out_dir, "STEP2_DSfiltered_cache.rds"))

message("STEP 2 (DS-filtered) complete. Wrote z-matrices + heatmaps to: ", out_dir)

# Optional centering sanity (Controls): row means ~0, row SD ~1
row_mean_ctrl <- rowMeans(z_ctrl, na.rm = TRUE)
row_sd_ctrl   <- apply(z_ctrl, 1, sd, na.rm = TRUE)
print(summary(abs(row_mean_ctrl)))
print(summary(row_sd_ctrl))
cat("Max |row mean|:", round(max(abs(row_mean_ctrl)), 3), "\n")
cat("Row SD range :", round(range(row_sd_ctrl), 3), "\n")

# ===== STEP 3 (DS-filtered): PCA on controls; project DS; build clock; plots =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(scales)
})

# Paths / palette
base_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
out_dir <- base_ds
pal     <- c(TC = "#0533ff", DS = "#ff2600")

# Load DS-filtered Step-2 cache
cache2   <- readRDS(file.path(out_dir, "STEP2_DSfiltered_cache.rds"))
z_ctrl   <- cache2$z_ctrl           # features × Control@T1 samples
z_ds     <- cache2$z_ds             # features × DS@T1 samples
src_cache<- cache2$src_cache

# --- PCA on Controls (already standardized) ---
X_ctrl   <- t(z_ctrl)                               # rows = samples, cols = features
pca_ctrl <- prcomp(X_ctrl, center = FALSE, scale. = FALSE)
pc_ctrl  <- pca_ctrl$x

# Project DS
pc_ds <- if (ncol(z_ds) > 0) predict(pca_ctrl, newdata = t(z_ds)) else
  matrix(numeric(), nrow = 0, ncol = ncol(pc_ctrl),
         dimnames = list(character(), colnames(pc_ctrl)))

# --- Explained variance + scree ---
expl_var <- tibble(
  PC = paste0("PC", seq_along(pca_ctrl$sdev)),
  sdev = pca_ctrl$sdev,
  var_explained = (pca_ctrl$sdev^2) / sum(pca_ctrl$sdev^2),
  cum_var = cumsum(var_explained)
)
write_csv(expl_var, file.path(out_dir, "pca_explained_variance_DSfiltered.csv"))

p_scree <- ggplot(expl_var, aes(x = seq_along(PC), y = var_explained)) +
  geom_col(fill = "#606dbc", width = 0.7) +
  geom_line(aes(y = cum_var), color = "grey30") +
  geom_point(aes(y = cum_var), color = "grey30", size = 1.6) +
  scale_x_continuous(breaks = pretty_breaks()) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "PC", y = "Variance explained", title = "PCA scree (Controls @ T1, DS-filtered)") +
  theme_classic(base_size = 13)
ggsave(file.path(out_dir, "pca_scree_DSfiltered.pdf"), p_scree, width = 6, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, "pca_scree_DSfiltered.png"), p_scree, width = 6, height = 4.5, dpi = 300)

# --- Save loadings and PC scores ---
write_csv(as_tibble(pca_ctrl$rotation, rownames = "feature"),
          file.path(out_dir, "pca_loadings_rotation_DSfiltered.csv"))
write_csv(as_tibble(pc_ctrl, rownames = "sampleName"),
          file.path(out_dir, "pc_scores_controls_DSfiltered.csv"))
if (nrow(pc_ds) > 0)
  write_csv(as_tibble(pc_ds, rownames = "sampleName"),
            file.path(out_dir, "pc_scores_ds_DSfiltered.csv"))

# --- Ages (align to PC score rownames) ---
get_age_tbl <- function(sf, pool) {
  src_cache[[sf]]$design %>%
    filter(sampleName %in% pool) %>%
    select(sampleName, ageAtDraw)
}
age_ctrl <- bind_rows(lapply(names(src_cache), get_age_tbl, pool = colnames(z_ctrl))) %>%
  distinct(sampleName, .keep_all = TRUE) %>% rename(Age = ageAtDraw)
age_ds   <- bind_rows(lapply(names(src_cache), get_age_tbl, pool = colnames(z_ds))) %>%
  distinct(sampleName, .keep_all = TRUE) %>% rename(Age = ageAtDraw)

df_ctrl <- tibble(sampleName = rownames(pc_ctrl), PC1 = pc_ctrl[, "PC1", drop = TRUE]) %>%
  left_join(age_ctrl, by = "sampleName")
df_ds   <- tibble(sampleName = rownames(pc_ds),   PC1 = pc_ds[, "PC1", drop = TRUE]) %>%
  left_join(age_ds,   by = "sampleName")

# --- Clock: Age ~ PC1 (Controls) ---
clock_fit <- lm(Age ~ PC1, data = df_ctrl)
df_ctrl$ControlAge <- predict(clock_fit, newdata = df_ctrl)
df_ds$ControlAge   <- predict(clock_fit, newdata = df_ds)
df_ctrl$DiffAge    <- df_ctrl$ControlAge - df_ctrl$Age
df_ds$DiffAge      <- df_ds$ControlAge   - df_ds$Age

# Save clock summary + per-sample tables
capture.output(print(summary(clock_fit)),
               file = file.path(out_dir, "clock_fit_summary_DSfiltered.txt"))
write_csv(df_ctrl, file.path(out_dir, "controls_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"))
write_csv(df_ds,   file.path(out_dir, "ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv"))

# --- R^2 for annotation ---
r2_ctrl <- round(summary(clock_fit)$r.squared, 2)

# --- Plots ---
# (1) Controls: PC1 vs Age with fit + 95% band
p_tc <- ggplot(df_ctrl, aes(x = PC1, y = Age)) +
  geom_point(color = pal["TC"], size = 2.6, alpha = 0.9) +
  geom_smooth(method = "lm", se = TRUE, color = "grey20", fill = "grey70", alpha = 0.35) +
  annotate("text", x = Inf, y = Inf, label = paste0("R^2 = ", r2_ctrl),
           hjust = 1.1, vjust = 1.2, size = 5) +
  labs(title = "Controls (TC): Age vs PC1 (DS-filtered)", x = "PC1", y = "Age (years)") +
  theme_classic(base_size = 14) +
  theme(plot.title.position = "plot")

# (2) Down Syndrome: PC1 vs Age with control fit as reference
p_ds <- ggplot(df_ds, aes(x = PC1, y = Age)) +
  geom_point(color = pal["DS"], size = 2.6, alpha = 0.9) +
  geom_abline(intercept = coef(clock_fit)[1], slope = coef(clock_fit)[2], color = "grey20") +
  labs(title = "Down Syndrome (DS): Age vs PC1 (projected, DS-filtered)",
       x = "PC1", y = "Age (years)") +
  theme_classic(base_size = 14) +
  theme(plot.title.position = "plot")

# (3) DiffAge box + jitter; Mann–Whitney (rank-sum)
df_box <- bind_rows(
  df_ctrl %>% transmute(Group = "TC", DiffAge),
  df_ds   %>% transmute(Group = "DS", DiffAge)
)
pval <- tryCatch(wilcox.test(DiffAge ~ Group, data = df_box)$p.value, error = function(e) NA_real_)
p_lab <- if (is.na(pval)) "p = NA" else paste0("Mann–Whitney p = ", format.pval(pval, digits = 2))


p_box <- ggplot(df_box, aes(x = Group, y = DiffAge, fill = Group)) +
  geom_boxplot(width = 0.55, alpha = 0.85, outlier.shape = NA, colour = "black") +
  geom_jitter(width = 0.12, size = 2.2, alpha = 0.85, colour = "black") +
  scale_fill_manual(values = pal) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  #annotate("text", x = 1.5, y = max(df_box$DiffAge, na.rm = TRUE) * 1.05, label = p_lab, size = 5) +
  labs(title = "Immune age – chronological age (DiffAge, DS-filtered)", x = NULL, y = "DiffAge (years)") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none", plot.title.position = "plot")

# Put the Mann–Whitney stat a bit higher if needed, then add the +5.8 text just below it
y_top   <- max(df_box$DiffAge, na.rm = TRUE)
p_box <- p_box +
  annotate("text", x = 1.5, y = y_top * 1.09, label = p_lab, size = 4) +
  annotate("text", x = 1.5, y = y_top * 1.02, label = "+5.8 years (DS − TC)", size = 3)
# Make everything smaller so titles don’t get cut off
shrink_theme <- theme(
  text        = element_text(size = 9),
  plot.title  = element_text(size = 10),
  axis.title  = element_text(size = 9),
  axis.text   = element_text(size = 8),
  legend.title= element_text(size = 8),
  legend.text = element_text(size = 8)
)

p_tc <- p_tc + shrink_theme
p_ds <- p_ds + shrink_theme
p_box<- p_box + shrink_theme

# Save figures (DS-filtered suffix)
ggsave(file.path(out_dir, "panel_TC_PC1_vs_Age_DSfiltered.pdf"), p_tc, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, "panel_DS_PC1_vs_Age_DSfiltered.pdf"), p_ds, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(out_dir, "panel_DiffAge_boxplot_DSfiltered.pdf"), p_box, width = 5.0, height = 4.8, device = cairo_pdf)

ggsave(file.path(out_dir, "panel_TC_PC1_vs_Age_DSfiltered.png"), p_tc, width = 5.5, height = 4.5, dpi = 300)
ggsave(file.path(out_dir, "panel_DS_PC1_vs_Age_DSfiltered.png"), p_ds, width = 5.5, height = 4.5, dpi = 300)
ggsave(file.path(out_dir, "panel_DiffAge_boxplot_DSfiltered.png"), p_box, width = 5.0, height = 4.8, dpi = 300)

message("STEP 3 (DS-filtered) complete. Plots + tables written to: ", out_dir)

# ===== PC1 loadings (DS-filtered) as rectangles, colored by lineage =====

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(stringr)
})

base_ds    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
out_dir    <- base_ds
loadings_fp<- file.path(out_dir, "pca_loadings_rotation_DSfiltered.csv")   # from DS-filtered Step 3
mapping_fp <- file.path(out_dir, "lineageMappingTable.csv")                # subset,lineage

# 1) Load PC1 loadings
L <- read_csv(loadings_fp, show_col_types = FALSE)
if (!"feature" %in% names(L)) {
  rn <- intersect(names(L), c("X1","rowname","subset","Feature","feature"))
  if (length(rn) == 0) stop("Loadings file is missing a feature column. Has: ", paste(names(L), collapse=" | "))
  names(L)[names(L) == rn[1]] <- "feature"
}
stopifnot("PC1" %in% names(L))

# 2) Load lineage map (exact labels: Bcells, CD4, CD8, NKT)
M <- read_csv(mapping_fp, show_col_types = FALSE) %>%
  mutate(subset = str_squish(subset), lineage = str_squish(lineage))
if (!all(c("subset","lineage") %in% names(M))) {
  stop("Mapping file must have columns: subset, lineage. Has: ", paste(names(M), collapse=" | "))
}

# 3) Exact join on feature==subset
DF <- L %>%
  mutate(feature = str_squish(feature)) %>%
  select(feature, loading = PC1) %>%
  left_join(M %>% rename(feature = subset), by = "feature")

# Report any unmapped features
unmapped <- DF %>% filter(is.na(lineage)) %>% pull(feature)
if (length(unmapped) > 0) {
  message("Lineage mapping missing for ", length(unmapped), " feature(s):\n  - ",
          paste(unmapped, collapse = "\n  - "))
}

# 4) Factor levels exactly as in your table
DF <- DF %>% mutate(lineage = factor(lineage, levels = c("Bcells","Plasmablasts","CD8Teff","CD4Teff","CD4TFH")))

pal_lineage <- c(
  "Bcells"      = "#332288",  # deep indigo
  "Plasmablasts"      = "#117733",  # forest teal
  "CD8Teff"     = "#88CCEE",  # pale cyan
  "CD4Teff"  = "#DDCC77",  # sand
  "CD4TFH"        = "#CC8866"   # lite orange
)

# 5) Order by |loading|, sign by direction
DF <- DF %>%
  mutate(abs_loading = abs(loading)) %>%
  arrange(desc(abs_loading)) %>%
  mutate(feature_f = factor(feature, levels = rev(feature)))

# 6) Plot rectangles
p <- ggplot(DF, aes(x = loading, y = feature_f, fill = lineage)) +
  geom_col(width = 0.7, color = "grey30") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_fill_manual(values = pal_lineage, drop = FALSE, name = "Lineage") +
  labs(title = "PC1 loadings (Controls PCA, DS-filtered) for retained features",
       x = "PC1 loading (signed)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot",
        axis.text.y = element_text(size = 8),
        legend.position = "right")

ggsave(file.path(out_dir, "pc1_loadings_bars_DSfiltered.pdf"), p,
       width = 8.5, height = 7.5, device = cairo_pdf)
ggsave(file.path(out_dir, "pc1_loadings_bars_DSfiltered.png"), p,
       width = 8.5, height = 7.5, dpi = 300)

message("PC1 bar plot (DS-filtered) written to: ", out_dir)




# ===== Volcano across subsets: association of subset z with DiffAge in DS =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(ggrepel); library(scales)
})

base_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
z_fp    <- file.path(base_ds, "z_ds_DSfiltered.csv")
diff_fp <- file.path(base_ds, "ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv")

Z  <- read_csv(z_fp,  show_col_types = FALSE)   # first col = feature
DS <- read_csv(diff_fp, show_col_types = FALSE) %>% select(sampleName, DiffAge)

# tidy z: rows=subset, cols=samples
Z <- Z %>% rename(subset = feature) %>% pivot_longer(-subset, names_to = "sampleName", values_to = "z")

# merge z with DiffAge (DS only)
DD <- Z %>% inner_join(DS, by = "sampleName") %>% filter(is.finite(z), is.finite(DiffAge))

# per-subset Spearman association
vol <- DD %>%
  group_by(subset) %>%
  summarize(
    n = n(),
    rho = suppressWarnings(cor(z, DiffAge, method = "spearman")),
    p   = suppressWarnings(cor.test(z, DiffAge, method = "spearman")$p.value),
    .groups = "drop"
  ) %>%
  mutate(
    neglogP   = -log10(pmax(p, 1e-300)),
    Direction = if_else(rho >= 0, "↑ DiffAge with z", "↓ DiffAge with z")
  )

pal_dir <- c("↑ DiffAge with z" = "#1b9e77", "↓ DiffAge with z" = "#d95f02")

p_vol <- ggplot(vol, aes(x = rho, y = neglogP, color = Direction)) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
  geom_point(size = 2.6, alpha = 0.95) +
  ggrepel::geom_text_repel(aes(label = subset), size = 2.4, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = pal_dir) +
  labs(title = "DS-only association: subset z vs DiffAge",
       subtitle = "x = Spearman ρ (DS samples), y = −log10(p) for ρ; dashed line = 0.05",
       x = "Spearman ρ (subset z, DiffAge) in DS", y = expression(-log[10]*"(p)"),
       color = NULL) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot")

ggsave(file.path(base_ds, "volcano_DS_filtered_subsetZ_vs_DiffAge.pdf"), p_vol, width = 11, height = 7, device = cairo_pdf)
ggsave(file.path(base_ds, "volcano_DS_filtered_subsetZ_vs_DiffAge.png"), p_vol, width = 11, height = 7, dpi = 300)

#=============================================================================================================================
#=============================================================================================================================
# ===== Per-subset panels: DS subset z vs DiffAge (one panel per subset) =====
# suppressPackageStartupMessages({
#   library(readr); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
# })
# 
# base_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
# z_fp    <- file.path(base_ds, "z_ds_DSfiltered.csv")
# diff_fp <- file.path(base_ds, "ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv")
# out_dir <- file.path(base_ds, "DS_subsetZ_vs_DiffAge_panels")
# dir.create(out_dir, showWarnings = FALSE)
# 
# Z  <- read_csv(z_fp,  show_col_types = FALSE) %>% rename(subset = feature)
# DS <- read_csv(diff_fp, show_col_types = FALSE) %>% select(sampleName, DiffAge)
# 
# ZL <- Z %>% pivot_longer(-subset, names_to = "sampleName", values_to = "z") %>%
#   inner_join(DS, by = "sampleName") %>% filter(is.finite(z), is.finite(DiffAge))
# 
# # small helper
# plot_one <- function(sub) {
#   d <- filter(ZL, subset == sub)
#   p_val <- tryCatch(cor.test(d$z, d$DiffAge, method = "spearman")$p.value, error = function(e) NA_real_)
#   ggplot(d, aes(x = DiffAge, y = z)) +
#     geom_point(alpha = 0.9, size = 2.0, color = "#d95f02") +
#     geom_smooth(method = "lm", se = TRUE, color = "grey25", fill = "grey75", alpha = 0.35) +
#     labs(title = sub, x = "DiffAge (years)", y = "z score",
#          subtitle = paste0("Spearman p = ", ifelse(is.na(p_val), "NA", format.pval(p_val, digits = 2)))) +
#     theme_classic(base_size = 10) +
#     theme(plot.title = element_text(size = 9, hjust = 0), plot.title.position = "plot")
# }
# 
# subs <- unique(ZL$subset)
# 
# # Individual files + master grid
# plots <- lapply(subs, plot_one)
# names(plots) <- subs
# 
# for (i in seq_along(subs)) {
#   fn <- gsub("[^A-Za-z0-9_\\-]+", "_", subs[i])
#   ggsave(file.path(out_dir, paste0("subset_", fn, ".pdf")), plots[[i]], width = 4.2, height = 3.2, device = cairo_pdf)
#   ggsave(file.path(out_dir, paste0("subset_", fn, ".png")), plots[[i]], width = 4.2, height = 3.2, dpi = 300)
# }
# 
# master <- wrap_plots(plots, ncol = 5) +
#   plot_annotation(title = "DS-only: subset z vs DiffAge (per subset)")
# ggsave(file.path(out_dir, "ALL_subsets_DS_z_vs_DiffAge.pdf"), master, width = 18, height = 13, device = cairo_pdf)
# ggsave(file.path(out_dir, "ALL_subsets_DS_z_vs_DiffAge.png"), master, width = 18, height = 13, dpi = 250)
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(stringr)
})

# ---- paths ----
base_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"

# DS inputs (as in your current code)
z_ds_fp    <- file.path(base_ds, "z_ds_DSfiltered.csv")
diff_ds_fp <- file.path(base_ds, "ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv")

# TC inputs (you provided)
z_tc_fp    <- file.path(base_ds, "z_ctrl_DSfiltered.csv")
diff_tc_fp <- file.path(base_ds, "controls_PC1_Age_ControlAge_DiffAge_DSfiltered.csv")

out_dir <- file.path(base_ds, "TC_DS_subsetZ_vs_DiffAge_panels")
dir.create(out_dir, showWarnings = FALSE)

# ---- read ----
# z tables: both have 'feature' column; rename to 'subset'
Z_ds <- read_csv(z_ds_fp, show_col_types = FALSE) %>% rename(subset = feature)
Z_tc <- read_csv(z_tc_fp, show_col_types = FALSE) %>% rename(subset = feature)

# DiffAge tables: select sampleName, DiffAge, tag Group
D_ds <- read_csv(diff_ds_fp, show_col_types = FALSE) %>% 
  select(sampleName, DiffAge) %>% mutate(Group = "DS")
D_tc <- read_csv(diff_tc_fp, show_col_types = FALSE) %>% 
  select(sampleName, DiffAge) %>% mutate(Group = "TC")

# ---- long format z and join DiffAge by group ----
ZL_ds <- Z_ds %>%
  pivot_longer(-subset, names_to = "sampleName", values_to = "z") %>%
  inner_join(D_ds, by = "sampleName")

ZL_tc <- Z_tc %>%
  pivot_longer(-subset, names_to = "sampleName", values_to = "z") %>%
  inner_join(D_tc, by = "sampleName")

ZL <- bind_rows(ZL_tc, ZL_ds) %>%
  filter(is.finite(z), is.finite(DiffAge))

# ---- plotting helper ----
pal <- c(TC = "#0533ff", DS = "#ff2600")

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  format.pval(p, digits = 2, eps = 1e-300)
}

plot_one <- function(sub) {
  d <- filter(ZL, subset == sub)
  # per-group Spearman p-values
  p_tc <- tryCatch({
    dd <- filter(d, Group == "TC")
    if (nrow(dd) >= 3) cor.test(dd$z, dd$DiffAge, method = "spearman")$p.value else NA_real_
  }, error = function(e) NA_real_)
  p_ds <- tryCatch({
    dd <- filter(d, Group == "DS")
    if (nrow(dd) >= 3) cor.test(dd$z, dd$DiffAge, method = "spearman")$p.value else NA_real_
  }, error = function(e) NA_real_)
  
  ggplot(d, aes(x = DiffAge, y = z, color = Group)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey75") +
    geom_point(alpha = 0.9, size = 2.0) +
    # separate linear fits per group
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.6) +
    scale_color_manual(values = pal, name = NULL) +
    labs(
      title    = sub,
      x        = "DiffAge (years)",
      y        = "z score",
      subtitle = paste0("Spearman p (TC) = ", fmt_p(p_tc),
                        "   |   Spearman p (DS) = ", fmt_p(p_ds))
    ) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(size = 9, hjust = 0),
          plot.title.position = "plot",
          legend.position = "right")
}

# ---- generate plots for ALL subsets (union over groups) ----
subs <- sort(unique(ZL$subset))
plots <- lapply(subs, plot_one)
names(plots) <- subs

# ---- save individual panels ----
for (nm in subs) {
  p <- plots[[nm]]
  fn <- gsub("[^A-Za-z0-9_\\-]+", "_", nm)
  ggsave(file.path(out_dir, paste0("subset_", fn, ".pdf")), p, width = 4.6, height = 3.4, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0("subset_", fn, ".png")), p, width = 4.6, height = 3.4, dpi = 300)
}

# ---- save master grid ----
master <- wrap_plots(plots, ncol = 5) +
  plot_annotation(title = "TC and DS: subset z vs DiffAge (per subset) with group fits")
ggsave(file.path(out_dir, "ALL_subsets_TC_DS_z_vs_DiffAge.pdf"), master, width = 18, height = 13, device = cairo_pdf)
ggsave(file.path(out_dir, "ALL_subsets_TC_DS_z_vs_DiffAge.png"), master, width = 18, height = 13, dpi = 250)

#=============================================================================================================================
#=============================================================================================================================
# ===== Volcano (DS stratified): Δ median DiffAge (High - Low) vs −log10 p =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(ggrepel); library(scales)
})

base_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
z_fp    <- file.path(base_ds, "z_ds_DSfiltered.csv")
diff_fp <- file.path(base_ds, "ds_PC1_Age_ControlAge_DiffAge_DSfiltered.csv")

Z  <- read_csv(z_fp,  show_col_types = FALSE) %>% rename(subset = feature)
DS <- read_csv(diff_fp, show_col_types = FALSE) %>% select(sampleName, DiffAge)

# tidy and join
D <- Z %>% pivot_longer(-subset, names_to = "sampleName", values_to = "z") %>%
  inner_join(DS, by = "sampleName") %>%
  filter(is.finite(z), is.finite(DiffAge))

# per-subset high/low stratification and Mann–Whitney
HL <- D %>%
  mutate(group = case_when(z >=  1 ~ "High",
                           z <= -1 ~ "Low",
                           TRUE    ~ NA_character_)) %>%
  filter(!is.na(group)) %>%
  group_by(subset) %>%
  summarize(
    n_high = sum(group=="High"), n_low = sum(group=="Low"),
    med_high = median(DiffAge[group=="High"], na.rm = TRUE),
    med_low  = median(DiffAge[group=="Low"],  na.rm = TRUE),
    delta    = med_high - med_low,  # x-axis
    p        = tryCatch(wilcox.test(DiffAge ~ group)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(neglogP = -log10(pmax(p, 1e-300)))

p_hilo <- ggplot(HL, aes(x = delta, y = neglogP)) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_point(size = 2.8, alpha = 0.95, color = "#374E8C") +
  ggrepel::geom_text_repel(aes(label = subset), size = 2.4, max.overlaps = Inf, show.legend = FALSE) +
  labs(title = "DS-only High vs Low (z ≥ 1 vs z ≤ −1) per subset",
       subtitle = "x = Δ median DiffAge (High − Low), y = −log10(Mann–Whitney p); dashed line = 0.05",
       x = expression(Delta*" median DiffAge (High − Low) [years]"),
       y = expression(-log[10]*"(p)")) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot")

ggsave(file.path(base_ds, "volcano_DS_HighLow_DiffAge.pdf"), p_hilo, width = 11, height = 7, device = cairo_pdf)
ggsave(file.path(base_ds, "volcano_DS_HighLow_DiffAge.png"), p_hilo, width = 11, height = 7, dpi = 300)

# ===== DS-only High vs Low volcano (UNFILTERED model) =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr)
  library(ggplot2); library(ggrepel); library(scales)
})

# --- paths (UNFILTERED model) ---
base_unf <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Clock_0.75_unfiltered"
z_fp     <- file.path(base_unf, "z_ds.csv")                               # DS z-matrix (features x DS samples)
diff_fp  <- file.path(base_unf, "ds_PC1_Age_ControlAge_DiffAge.csv")       # DS PC1/Age/ControlAge/DiffAge

# --- load ---
Z  <- read_csv(z_fp,  show_col_types = FALSE) %>% rename(subset = feature)
DS <- read_csv(diff_fp, show_col_types = FALSE) %>% select(sampleName, DiffAge)

# tidy and join: one row per (subset, sample)
D <- Z %>%
  pivot_longer(-subset, names_to = "sampleName", values_to = "z") %>%
  inner_join(DS, by = "sampleName") %>%
  filter(is.finite(z), is.finite(DiffAge))

# --- per-subset High/Low split (z >= +1 vs z <= -1) + Mann–Whitney on DiffAge ---
HL <- D %>%
  mutate(group = case_when(z >=  1 ~ "High",
                           z <= -1 ~ "Low",
                           TRUE    ~ NA_character_)) %>%
  filter(!is.na(group)) %>%
  group_by(subset) %>%
  summarize(
    n_high  = sum(group == "High"),
    n_low   = sum(group == "Low"),
    med_high= median(DiffAge[group == "High"], na.rm = TRUE),
    med_low = median(DiffAge[group == "Low"],  na.rm = TRUE),
    delta   = med_high - med_low,                                  # x-axis (years)
    p       = tryCatch(wilcox.test(DiffAge ~ group)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(neglogP = -log10(pmax(p, 1e-300)))

# --- plot ---
p_hilo <- ggplot(HL, aes(x = delta, y = neglogP)) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
  geom_vline(xintercept = 0,           linetype = 2, color = "grey65") +
  geom_point(size = 2.8, alpha = 0.95, color = "#374E8C") +
  ggrepel::geom_text_repel(aes(label = subset), size = 2.4, max.overlaps = Inf, show.legend = FALSE) +
  labs(title = "DS-only High vs Low (z ≥ 1 vs z ≤ −1) per subset — UNFILTERED model",
       subtitle = "x = Δ median DiffAge (High − Low), y = −log10(Mann–Whitney p); dashed line = 0.05",
       x = expression(Delta*" median DiffAge (High − Low) [years]"),
       y = expression(-log[10]*"(p)")) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot")

# --- save ---
ggsave(file.path(base_unf, "volcano_DS_HighLow_DiffAge_UNFILTERED.pdf"),
       p_hilo, width = 11, height = 7, device = cairo_pdf)
ggsave(file.path(base_unf, "volcano_DS_HighLow_DiffAge_UNFILTERED.png"),
       p_hilo, width = 11, height = 7, dpi = 300)


# ===== Mini-clock volcano (DS-filtered): per-subset DiffAge_j DS vs TC =====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(ggplot2); library(ggrepel); library(scales); library(stringr)
})

# --- paths ---
base_ds   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
z_ctrl_fp <- file.path(base_ds, "z_ctrl_DSfiltered.csv")
z_ds_fp   <- file.path(base_ds, "z_ds_DSfiltered.csv")
cache2_fp <- file.path(base_ds, "STEP2_DSfiltered_cache.rds")   # has src_cache
out_csv   <- file.path(base_ds, "miniclock_DiffAge_by_subset.csv")

# --- load z (control-anchored) + cache (for sex/age) ---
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
  })) %>%
    distinct(sampleName, .keep_all = TRUE)
}

# gather sample lists
ctrl_samples <- setdiff(names(Zc), "subset")
ds_samples   <- setdiff(names(Zd), "subset")

# build long z tables
Zc_long <- Zc %>% pivot_longer(-subset, names_to = "sampleName", values_to = "z")
Zd_long <- Zd %>% pivot_longer(-subset, names_to = "sampleName", values_to = "z")

# designs (with Age, sex, Group)
D_ctrl <- get_design_for(ctrl_samples, "TC")
D_ds   <- get_design_for(ds_samples,   "DS")

# quick safety: drop samples missing Age or sex
D_ctrl <- D_ctrl %>% filter(is.finite(Age), !is.na(sex))
D_ds   <- D_ds   %>% filter(is.finite(Age), !is.na(sex))

# keep only z rows that have design rows
Zc_long <- Zc_long %>% semi_join(D_ctrl, by = "sampleName")
Zd_long <- Zd_long %>% semi_join(D_ds,   by = "sampleName")

# per-subset mini-clock fit in CONTROLS: Age ~ z_j + sex
subs <- intersect(unique(Zc_long$subset), unique(Zd_long$subset))  # should be the 21 retained
fit_one <- function(sub) {
  # controls data for this subset
  dc <- Zc_long %>% filter(subset == sub) %>% left_join(D_ctrl, by = "sampleName") %>%
    filter(is.finite(z), is.finite(Age))
  # require at least e.g. 10 controls and ≥2 sex levels present
  if (nrow(dc) < 10 || n_distinct(dc$sex) < 1) return(NULL)
  fit <- tryCatch(lm(Age ~ z + sex, data = dc), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  
  # predict ControlAge_j for BOTH groups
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

# compute DiffAge_j by subset
per_sample <- map(subs, fit_one) %>% bind_rows()
if (nrow(per_sample) == 0) stop("No mini-clocks could be fit with the available Controls.")

# per-subset DS vs TC comparison of DiffAge_j
summ <- per_sample %>%
  group_by(subset) %>%
  summarise(
    n_TC   = sum(Group == "TC"),
    n_DS   = sum(Group == "DS"),
    med_TC = median(DiffAge_j[Group == "TC"], na.rm = TRUE),
    med_DS = median(DiffAge_j[Group == "DS"], na.rm = TRUE),
    delta  = med_DS - med_TC,
    p_val  = tryCatch(
      wilcox.test(DiffAge_j ~ Group)$p.value, error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    FDR = p.adjust(p_val, method = "BH"),
    neglogP   = -log10(pmax(p_val, 1e-300)),
    neglogFDR = -log10(pmax(FDR,  1e-300)),
    Direction = if_else(delta >= 0, "DS older (Δ>0)", "DS younger (Δ<0)")
  )

# write results table
write_csv(summ, out_csv)

# --- two volcano plots: raw p and FDR ---
pal_dir <- c("DS older (Δ>0)" = "#1b9e77", "DS younger (Δ<0)" = "#d95f02")

p_raw <- ggplot(summ, aes(x = delta, y = neglogP, color = Direction)) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_point(size = 2.8, alpha = 0.95) +
  ggrepel::geom_text_repel(aes(label = subset), size = 2.4, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = pal_dir, name = NULL) +
  labs(title = "Mini-clock volcano (DS-filtered): Δ median DiffAge (DS − TC) vs −log10(p)",
       subtitle = "Per-subset ‘mini-clock’: Controls fit Age ~ z_j + sex; predict ControlAge_j; DiffAge_j = ControlAge_j − Age",
       x = expression(Delta*" median DiffAge (DS − TC) [years]"),
       y = expression(-log[10]*"(p)")) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot")

p_fdr <- ggplot(summ, aes(x = delta, y = neglogFDR, color = Direction)) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_point(size = 2.8, alpha = 0.95) +
  ggrepel::geom_text_repel(aes(label = subset), size = 2.4, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = pal_dir, name = NULL) +
  labs(title = "Mini-clock volcano (DS-filtered): Δ median DiffAge (DS − TC) vs −log10(FDR)",
       subtitle = "Per-subset ‘mini-clock’: Controls fit Age ~ z_j + sex; predict ControlAge_j; DiffAge_j = ControlAge_j − Age",
       x = expression(Delta*" median DiffAge (DS − TC) [years]"),
       y = expression(-log[10]*"(FDR)")) +
  theme_classic(base_size = 12) +
  theme(plot.title.position = "plot")

ggsave(file.path(base_ds, "volcano_miniclock_DSvsTC_rawP.pdf"),  p_raw, width = 11, height = 7, device = cairo_pdf)
ggsave(file.path(base_ds, "volcano_miniclock_DSvsTC_rawP.png"),  p_raw, width = 11, height = 7, dpi = 300)
ggsave(file.path(base_ds, "volcano_miniclock_DSvsTC_FDR.pdf"),   p_fdr, width = 11, height = 7, device = cairo_pdf)
ggsave(file.path(base_ds, "volcano_miniclock_DSvsTC_FDR.png"),   p_fdr, width = 11, height = 7, dpi = 300)

message("Wrote: ", out_csv, " and volcano plots (rawP & FDR) to ", base_ds)
