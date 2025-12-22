# ==== Build TC/DS pctParent matrices for selected features (T1 only, T2 titre features) ====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr); library(tibble)
})

# ---- Paths ----

# Rdata roots – we’ll try these in order until we find a matching file
rdata_roots <- c(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/data_RG_2025_05/roots"
)

# Selected T2-titre features (B + T, pruned)
sel_path <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/T2_titre_combined/T2_titre_antigen_specific_B_T_p_lt_005_master_PRUNED_terminal_mod1_mod2.csv"

if (!file.exists(sel_path)) stop("Selected-feature table not found at: ", sel_path)

# T2 titre CSV (assumed same structure as T3 version, but T2)
# with columns: sampleName, Group, log2_titre
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T2_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"

# Output folder (you can change to Flow-specific if you want; keeping original layout)
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/FeatureMatrices_T2_titre"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load selected features (need: file, subset) ----
sel <- readr::read_csv(sel_path, show_col_types = FALSE)

need_cols <- c("file","subset")
stopifnot(all(need_cols %in% names(sel)))

sel2 <- sel %>% distinct(file, subset)

# ---- Load T2 titre CSV and define TC/DS by sampleName (source of truth) ----
titre_df <- readr::read_csv(titre_csv, show_col_types = FALSE) %>%
  mutate(sampleName = as.character(sampleName),
         Group      = as.character(Group),
         log2_titre = as.numeric(log2_titre))

tc_samples_csv <- titre_df %>% filter(Group == "TC") %>% pull(sampleName) %>% unique()
ds_samples_csv <- titre_df %>% filter(Group == "DS") %>% pull(sampleName) %>% unique()

if (length(tc_samples_csv) == 0) stop("No TC samples found in T2 titre CSV.")
if (length(ds_samples_csv) == 0) message("Note: no DS samples found in T2 titre CSV.")

# ---- Loader for Rdata (pctParent + design) ----
find_rdata_path <- function(file_tag) {
  candidates <- file.path(rdata_roots, paste0(file_tag, ".Rdata"))
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) {
    stop("No Rdata found for file tag '", file_tag, "' in roots: ",
         paste(rdata_roots, collapse = " , "))
  }
  hit[1]
}

load_rdata_safe <- function(file_tag) {
  path <- find_rdata_path(file_tag)
  e <- new.env(parent = emptyenv())
  nm <- load(path, envir = e)
  get_obj <- function(nm_needed) {
    if (exists(nm_needed, envir = e)) return(get(nm_needed, envir = e))
    if (exists("matrices", envir = e) && !is.null(e$matrices[[nm_needed]])) return(e$matrices[[nm_needed]])
    stop("Required object '", nm_needed, "' not found in ", basename(path),
         ". Objects present: ", paste(nm, collapse = ", "))
  }
  list(
    pctParent = get_obj("pctParent"),
    design    = get_obj("design")
  )
}

# ---- Cache per-file matrices and T1 sample lists (intersect with CSV groups) ----
files_needed <- unique(sel2$file)
src_cache <- setNames(vector("list", length(files_needed)), files_needed)

for (sf in files_needed) {
  lst <- load_rdata_safe(sf)
  
  des <- lst$design %>%
    mutate(sampleName = as.character(sampleName),
           timePoint  = as.character(timePoint))
  
  # T1 filter from design, then intersect with CSV-defined groups
  t1_samples <- des %>%
    filter(timePoint == "T1") %>%
    pull(sampleName) %>%
    unique()
  
  tc_t1 <- intersect(t1_samples, tc_samples_csv)
  ds_t1 <- intersect(t1_samples, ds_samples_csv)
  
  src_cache[[sf]] <- list(
    mat = lst$pctParent,
    tc  = tc_t1,
    ds  = ds_t1
  )
}

# ---- Build union sample columns across all files ----
all_tc_cols <- unique(unlist(lapply(src_cache, `[[`, "tc")))
all_ds_cols <- unique(unlist(lapply(src_cache, `[[`, "ds")))
if (length(all_tc_cols) == 0) stop("No TC@T1 samples after intersection with design + T2 titre CSV.")
# DS may be empty; still build empty matrix if so.

# ---- Helper to extract a vector for one feature from one file ----
get_vec <- function(sf, feat, samples) {
  src <- src_cache[[sf]]
  if (!feat %in% rownames(src$mat)) {
    v <- rep(NA_real_, length(samples)); names(v) <- samples
    return(v)
  }
  keep <- intersect(samples, colnames(src$mat))
  v <- rep(NA_real_, length(samples)); names(v) <- samples
  if (length(keep)) v[keep] <- as.numeric(src$mat[feat, keep, drop = TRUE])
  v
}

# ---- Assemble matrices (rows = features, cols = union of samples) ----
features <- sel2 %>% transmute(feature = subset, file)

mat_tc <- matrix(NA_real_, nrow = nrow(features), ncol = length(all_tc_cols),
                 dimnames = list(features$feature, all_tc_cols))
mat_ds <- matrix(NA_real_, nrow = nrow(features), ncol = length(all_ds_cols),
                 dimnames = list(features$feature, all_ds_cols))

for (i in seq_len(nrow(features))) {
  sf   <- features$file[i]
  feat <- features$feature[i]
  
  if (length(all_tc_cols)) {
    v_tc <- get_vec(sf, feat, all_tc_cols)
    mat_tc[feat, names(v_tc)] <- v_tc
  }
  if (length(all_ds_cols)) {
    v_ds <- get_vec(sf, feat, all_ds_cols)
    mat_ds[feat, names(v_ds)] <- v_ds
  }
}

# sanity: ensure matrices only contain samples present in T2 titre CSV groups
stopifnot(all(colnames(mat_tc) %in% tc_samples_csv))
stopifnot(all(colnames(mat_ds) %in% c(tc_samples_csv, ds_samples_csv)))

# ---- Write outputs ----
write_csv(
  tibble(feature = rownames(mat_tc)) %>% bind_cols(as_tibble(mat_tc, rownames = NULL)),
  file.path(out_dir, "raw_tc_matrix_T2_titreFeatures.csv")
)

write_csv(
  tibble(feature = rownames(mat_ds)) %>% bind_cols(as_tibble(mat_ds, rownames = NULL)),
  file.path(out_dir, "raw_ds_matrix_T2_titreFeatures.csv")
)

write_csv(tibble(sampleName = all_tc_cols),
          file.path(out_dir, "samples_tc_T2_titreFeatures.csv"))
write_csv(tibble(sampleName = all_ds_cols),
          file.path(out_dir, "samples_ds_T2_titreFeatures.csv"))

message("Done. Wrote TC/DS pctParent matrices + manifests to: ", out_dir)


# =====================================================================
# T2 titre model: PCA on TC z, fit log2_titre ~ PC1 (TC only), project DS
# Using T2-titre-selected Flow B/T features
# =====================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(ggplot2); library(ggrepel); library(scales); library(stringr); library(patchwork)
})

# -------- Paths --------
root_out <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered"
mat_dir  <- file.path(root_out, "FeatureMatrices_T2_titre")
clock_dir<- file.path(root_out, "TitreClock_T2_titre")
dir.create(clock_dir, recursive = TRUE, showWarnings = FALSE)

tc_mat_fp <- file.path(mat_dir, "raw_tc_matrix_T2_titreFeatures.csv")
ds_mat_fp <- file.path(mat_dir, "raw_ds_matrix_T2_titreFeatures.csv")

# T2 titre CSV (sampleName, Group, log2_titre)
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T2_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"

# NEW: feature list with cell_type (Bcell/Tcell)
feature_list_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/T2_titre_combined/T2_titre_antigen_specific_B_T_p_lt_005_master_PRUNED_terminal_mod1_mod2.csv"

# palette for lineages (now just B vs T, via cell_type)
pal_lineage <- c(
  "Bcells"  = "#00008B",  # dark blue
  "CD4Teff" = "#B8860B"   # dark goldenrod
)

# small helper
`%||%` <- function(a,b) if (!is.null(a)) a else b

# -------- STEP 1 (rebuild cache from saved matrices) --------
tc_df <- read_csv(tc_mat_fp, show_col_types = FALSE)
ds_df <- read_csv(ds_mat_fp, show_col_types = FALSE)

stopifnot("feature" %in% names(tc_df))
features <- tc_df$feature
mat_tc <- as.matrix(tc_df[ , setdiff(names(tc_df), "feature"), drop = FALSE])
rownames(mat_tc) <- features

features_ds <- ds_df$feature
mat_ds <- as.matrix(ds_df[ , setdiff(names(ds_df), "feature"), drop = FALSE])
rownames(mat_ds) <- features_ds

# enforce same feature order/overlap
common_feats <- intersect(rownames(mat_tc), rownames(mat_ds))
if (length(common_feats) == 0) {
  warning("No overlapping features between TC and DS matrices; proceeding with TC only.")
}
mat_ds <- mat_ds[intersect(rownames(mat_tc), rownames(mat_ds)), , drop = FALSE]
mat_ds <- mat_ds[rownames(mat_tc), , drop = FALSE]

saveRDS(list(mat_tc = mat_tc, mat_ds = mat_ds),
        file = file.path(clock_dir, "STEP1_cache.rds"))
message("STEP 1: cached TC/DS raw matrices → STEP1_cache.rds")

# -------- STEP 2 (TC-anchored z-scoring) --------
mu_tc <- apply(mat_tc, 1, function(x) mean(x, na.rm = TRUE))
sd_tc <- apply(mat_tc, 1, function(x) sd(x,   na.rm = TRUE))

keep <- which(is.finite(sd_tc) & sd_tc > 0)
if (length(keep) < nrow(mat_tc)) {
  dropped <- setdiff(rownames(mat_tc), rownames(mat_tc)[keep])
  message("Dropping ", length(dropped), " feature(s) with sd=0/NA in TC: ",
          paste(dropped, collapse = " | "))
  mat_tc <- mat_tc[keep, , drop = FALSE]
  mat_ds <- mat_ds[rownames(mat_tc), , drop = FALSE]
  mu_tc  <- mu_tc[keep]; sd_tc <- sd_tc[keep]
}

z_tc <- sweep(sweep(mat_tc, 1, mu_tc, `-`), 1, sd_tc, `/`)
z_ds <- sweep(sweep(mat_ds, 1, mu_tc, `-`), 1, sd_tc, `/`)

# conservative DS imputation: set remaining NAs to 0 (control mean)
if (anyNA(z_ds)) {
  n_na <- sum(is.na(z_ds))
  message("Imputing ", n_na, " NA(s) in DS z-matrix to 0 (control mean).")
  z_ds[is.na(z_ds)] <- 0
}

# write QC tables
write_csv(tibble(feature = names(mu_tc), mu_ctrl = mu_tc, sd_ctrl = sd_tc),
          file.path(clock_dir, "control_means_sds_T2.csv"))
write_csv(tibble(feature = rownames(z_tc)) %>% bind_cols(as_tibble(z_tc)),
          file.path(clock_dir, "z_tc_T2.csv"))
write_csv(tibble(feature = rownames(z_ds)) %>% bind_cols(as_tibble(z_ds)),
          file.path(clock_dir, "z_ds_T2.csv"))

saveRDS(list(z_tc = z_tc, z_ds = z_ds, mu_ctrl = mu_tc, sd_ctrl = sd_tc),
        file = file.path(clock_dir, "STEP2_cache.rds"))
message("STEP 2: wrote z-matrices + QC → STEP2_cache.rds")

# -------- STEP 3 (PCA on TC only; project DS) --------
X_tc <- t(z_tc)                              # samples × features
pca_tc <- prcomp(X_tc, center = FALSE, scale. = FALSE)
pc_tc  <- pca_tc$x                           # samples × PCs

pc_ds <- if (ncol(z_ds) > 0) predict(pca_tc, newdata = t(z_ds)) else
  matrix(numeric(), nrow = 0, ncol = ncol(pc_tc),
         dimnames = list(character(), colnames(pc_tc)))

# explained variance
expl_var <- tibble(
  PC = paste0("PC", seq_along(pca_tc$sdev)),
  sdev = pca_tc$sdev,
  var_explained = (pca_tc$sdev^2) / sum(pca_tc$sdev^2),
  cum_var = cumsum(var_explained)
)
write_csv(expl_var, file.path(clock_dir, "pca_explained_variance_T2.csv"))

# loadings & scores
write_csv(as_tibble(pca_tc$rotation, rownames = "feature"),
          file.path(clock_dir, "pca_loadings_rotation_T2.csv"))
write_csv(as_tibble(pc_tc, rownames = "sampleName"),
          file.path(clock_dir, "pc_scores_tc_T2.csv"))
if (nrow(pc_ds) > 0)
  write_csv(as_tibble(pc_ds, rownames = "sampleName"),
            file.path(clock_dir, "pc_scores_ds_T2.csv"))

# -------- Fit log2_titre (T2) ~ PC1 (TC only); predict TC & DS; compute DiffT2 --------
titre_tbl <- read_csv(titre_csv, show_col_types = FALSE) %>%
  transmute(sampleName = as.character(sampleName),
            Group      = as.character(Group),
            log2_titre = as.numeric(log2_titre))

# TC data for fit (only those with both PC1 and titre)
df_tc <- tibble(sampleName = rownames(pc_tc),
                PC1 = pc_tc[, "PC1", drop = TRUE]) %>%
  left_join(titre_tbl %>% filter(Group == "TC"), by = "sampleName") %>%
  filter(is.finite(PC1), is.finite(log2_titre))
stopifnot(nrow(df_tc) > 2)

titre_fit <- lm(log2_titre ~ PC1, data = df_tc)

# predict for TC
df_tc$ControlTitre_T2 <- predict(titre_fit, newdata = df_tc)
df_tc$DiffT2_titre    <- df_tc$ControlTitre_T2 - df_tc$log2_titre

# predict for DS
df_ds <- tibble(sampleName = rownames(pc_ds),
                PC1 = if (nrow(pc_ds) > 0) pc_ds[, "PC1", drop = TRUE] else numeric(0)) %>%
  left_join(titre_tbl %>% filter(Group == "DS"), by = "sampleName") %>%
  filter(is.finite(PC1), is.finite(log2_titre))

if (nrow(df_ds) > 0) {
  df_ds$ControlTitre_T2 <- predict(titre_fit, newdata = df_ds)
  df_ds$DiffT2_titre    <- df_ds$ControlTitre_T2 - df_ds$log2_titre
}

# write summaries + per-sample tables
capture.output(print(summary(titre_fit)),
               file = file.path(clock_dir, "titre_clock_T2_fit_summary.txt"))
write_csv(df_tc, file.path(clock_dir, "tc_PC1_log2TitreT2_ControlTitreT2_DiffT2.csv"))
if (nrow(df_ds) > 0)
  write_csv(df_ds, file.path(clock_dir, "ds_PC1_log2TitreT2_ControlTitreT2_DiffT2.csv"))

# -------- Plotting settings --------
base_size <- 10
pt_size   <- 3
pt_stroke <- 0.3
pal_group <- c(TC = "#0533ff", DS = "#ff2600")

# Plot A (TC): PC1 vs log2_titre (T2)
p_tc <- ggplot(df_tc, aes(x = PC1, y = log2_titre)) +
  geom_point(shape = 21, size = pt_size, stroke = pt_stroke,
             color = "black", fill = pal_group["TC"]) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey75", alpha = 0.35) +
  labs(title = "Controls (TC): log2 T2 titre vs PC1", x = "PC1", y = "log2 T2 titre") +
  theme_classic(base_size = base_size)

ggsave(file.path(clock_dir, "panel_TC_PC1_vs_log2TitreT2.pdf"),
       p_tc, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(clock_dir, "panel_TC_PC1_vs_log2TitreT2.png"),
       p_tc, width = 5.5, height = 4.5, dpi = 300)

# Plot B (DS): PC1 vs log2_titre (T2) with TC fit line
if (nrow(df_ds) > 0) {
  p_ds <- ggplot(df_ds, aes(x = PC1, y = log2_titre)) +
    geom_point(shape = 21, size = pt_size, stroke = pt_stroke,
               color = "black", fill = pal_group["DS"]) +
    geom_abline(intercept = coef(titre_fit)[1], slope = coef(titre_fit)[2],
                color = "black") +
    labs(title = "Down Syndrome (DS): log2 T2 titre vs PC1 (TC line shown)",
         x = "PC1", y = "log2 T2 titre") +
    theme_classic(base_size = base_size)
  
  ggsave(file.path(clock_dir, "panel_DS_PC1_vs_log2TitreT2.pdf"),
         p_ds, width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(clock_dir, "panel_DS_PC1_vs_log2TitreT2.png"),
         p_ds, width = 5.5, height = 4.5, dpi = 300)
}

# Plot C: DiffT2 box + jitter
df_box <- bind_rows(
  df_tc %>% transmute(Group = "TC", DiffT2_titre),
  df_ds %>% transmute(Group = "DS", DiffT2_titre)
)
if (nrow(df_box) > 0) {
  pval <- tryCatch(wilcox.test(DiffT2_titre ~ Group, data = df_box)$p.value, error=function(e) NA_real_)
  p_lab <- if (is.na(pval)) "p = NA" else paste0("Mann–Whitney p = ", format.pval(pval, digits = 2))
  
  p_box <- ggplot(df_box, aes(x = Group, y = DiffT2_titre)) +
    geom_boxplot(width = 0.55, alpha = 0.9, colour = "black", fill = "white", outlier.shape = NA) +
    geom_jitter(aes(fill = Group), width = 0.12, size = pt_size, stroke = pt_stroke,
                shape = 21, color = "black") +
    scale_fill_manual(values = pal_group) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    labs(title = "ControlTitre_T2 − observed T2 titre (DiffT2)", x = NULL, y = "DiffT2 (log2 titre)") +
    annotate("text", x = 1.5, y = max(df_box$DiffT2_titre, na.rm = TRUE) * 1.02,
             label = p_lab, size = 3) +
    theme_classic(base_size = base_size) +
    theme(legend.position = "none")
  
  ggsave(file.path(clock_dir, "panel_DiffT2_boxplot.pdf"),
         p_box, width = 5.0, height = 4.8, device = cairo_pdf)
  ggsave(file.path(clock_dir, "panel_DiffT2_boxplot.png"),
         p_box, width = 5.0, height = 4.8, dpi = 300)
}

# ============================
# SNIPPET 1: per-subset behavior (z-score vs T2 log2 titre), TC & DS
# ============================
dir.create(file.path(clock_dir, "subset_plots_T2"), showWarnings = FALSE)

titre_tc <- titre_tbl %>% filter(Group == "TC", sampleName %in% colnames(z_tc)) %>%
  select(sampleName, log2_titre)
titre_ds <- titre_tbl %>% filter(Group == "DS", sampleName %in% colnames(z_ds)) %>%
  select(sampleName, log2_titre)

plot_one_subset <- function(feat) {
  d_tc <- tibble(sampleName = colnames(z_tc),
                 z = as.numeric(z_tc[feat, ])) %>%
    left_join(titre_tc, by = "sampleName") %>%
    mutate(Group = "TC") %>%
    filter(is.finite(z), is.finite(log2_titre))
  
  d_ds <- tibble(sampleName = colnames(z_ds),
                 z = as.numeric(z_ds[feat, ])) %>%
    left_join(titre_ds, by = "sampleName") %>%
    mutate(Group = "DS") %>%
    filter(is.finite(z), is.finite(log2_titre))
  
  d <- bind_rows(d_tc, d_ds)
  
  label <- {
    bits <- strsplit(feat, "/", fixed = TRUE)[[1]]
    if (length(bits) < 2) feat else paste0(paste(bits[-length(bits)], collapse="/"), "::", tail(bits,1))
  }
  
  ggplot(d, aes(x = log2_titre, y = z, fill = Group)) +
    geom_point(shape = 21, size = pt_size, stroke = pt_stroke, color = "black") +
    geom_smooth(method = "lm", se = TRUE, size = 0.6, color = "black", fill = "grey75", alpha = 0.3) +
    scale_fill_manual(values = pal_group) +
    labs(title = label, x = "log2 T2 titre", y = "z-score (TC-anchored)") +
    theme_classic(base_size = base_size) +
    theme(legend.position = "none")
}

features_vec <- rownames(z_tc)
plots <- vector("list", length = length(features_vec))
names(plots) <- features_vec

i <- 0L
for (feat in features_vec) {
  i <- i + 1L
  p <- plot_one_subset(feat)
  plots[[i]] <- p
  fn <- str_replace_all(feat, "[^A-Za-z0-9_\\-]+", "_")
  ggsave(file.path(clock_dir, "subset_plots_T2", paste0("subset_", fn, ".pdf")),
         p, width = 4.2, height = 3.2, device = cairo_pdf)
  ggsave(file.path(clock_dir, "subset_plots_T2", paste0("subset_", fn, ".png")),
         p, width = 4.2, height = 3.2, dpi = 300)
}

master <- wrap_plots(plots, ncol = 5) +
  plot_annotation(title = "Per-subset behavior: z-score vs log2 T2 titre (TC & DS)")
ggsave(file.path(clock_dir, "subset_plots_T2", "ALL_subsets_small_multiples_T2.pdf"),
       master, width = 22, height = 15, device = cairo_pdf)
ggsave(file.path(clock_dir, "subset_plots_T2", "ALL_subsets_small_multiples_T2.png"),
       master, width = 22, height = 15, dpi = 250)
message("SNIPPET 1: wrote T2 subset plots")

# ============================
# SNIPPET 2: PC1 loadings colored by cell_type (Bcell/Tcell → Bcells/CD4Teff)
# ============================
loadings_fp <- file.path(clock_dir, "pca_loadings_rotation_T2.csv")

L <- read_csv(loadings_fp, show_col_types = FALSE)
if (!"feature" %in% names(L)) {
  rn <- intersect(names(L), c("X1","rowname","subset","Feature","feature"))
  if (length(rn) == 0) stop("Loadings file missing 'feature' column.")
  names(L)[names(L) == rn[1]] <- "feature"
}
stopifnot("PC1" %in% names(L))

# Feature metadata with cell_type
Fmeta <- read_csv(feature_list_fp, show_col_types = FALSE)
if (!all(c("subset","cell_type") %in% names(Fmeta))) {
  stop("Feature list is missing required columns 'subset' and/or 'cell_type'.")
}

Fmeta <- Fmeta %>%
  mutate(
    subset    = str_squish(as.character(subset)),
    cell_type = str_squish(as.character(cell_type)),
    lineage   = dplyr::case_when(
      cell_type == "Bcell" ~ "Bcells",
      cell_type == "Tcell" ~ "CD4Teff",
      TRUE                 ~ NA_character_
    )
  )

DF <- L %>%
  mutate(feature = str_squish(as.character(feature))) %>%
  select(feature, loading = PC1) %>%
  left_join(Fmeta %>% select(feature = subset, lineage), by = "feature") %>%
  filter(!is.na(lineage)) %>%
  mutate(abs_loading = abs(loading)) %>%
  arrange(desc(abs_loading)) %>%
  mutate(feature_f = factor(feature, levels = rev(feature)))

p_load <- ggplot(DF, aes(x = loading, y = feature_f, fill = lineage)) +
  geom_col(width = 0.7, color = "black", size = 0.2) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_fill_manual(values = pal_lineage, drop = FALSE, name = "Lineage (by cell type)") +
  labs(title = "PC1 loadings (TC PCA, T2 titre features)",
       subtitle = "Bcell features in dark blue (Bcells), Tcell features in dark goldenrod (CD4Teff)",
       x = "PC1 loading (signed)", y = NULL) +
  theme_classic(base_size = base_size) +
  theme(plot.title.position = "plot",
        axis.text.y = element_text(size = 8))

ggsave(file.path(clock_dir, "pc1_loadings_bars_lineage_T2.pdf"),
       p_load, width = 8.5, height = 7.5, device = cairo_pdf)
ggsave(file.path(clock_dir, "pc1_loadings_bars_lineage_T2.png"),
       p_load, width = 8.5, height = 7.5, dpi = 300)
message("SNIPPET 2: wrote PC1 loading bars (Bcells vs CD4Teff via cell_type)")

# (SNIPPET 3, volcano for titre hits, is still tied to your OLD CyTOF global hit table.
# If you want a T2-specific volcano for these Flow features, we can rewrite that next.)

