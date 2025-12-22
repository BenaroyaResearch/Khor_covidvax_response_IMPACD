# ==== Build TC/DS pctParent matrices for selected features (T1 only) ====
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr); library(tibble)
})

# ---- Paths ----
counts_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts"

# Selected features table from current pipeline (pick the most specific that exists)
sel_candidates <- c(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED_uniqueLineageTerminal.csv",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global_PRUNED.csv",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/MASTER_titre_corr_significant_global.csv"
)
sel_path <- sel_candidates[which(file.exists(sel_candidates))[1]]
if (is.na(sel_path)) stop("No selected-feature table found in expected locations.")

# Titre CSV (source of truth for Group)
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"

# Output folder
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/FeatureMatrices"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load selected features (need: file, subset) ----
sel <- readr::read_csv(sel_path, show_col_types = FALSE)
need_cols <- c("file","subset")
stopifnot(all(need_cols %in% names(sel)))
sel2 <- sel %>% distinct(file, subset)

# ---- Load titre CSV and define TC/DS by sampleName (source of truth) ----
titre_df <- readr::read_csv(titre_csv, show_col_types = FALSE) %>%
  mutate(sampleName = as.character(sampleName),
         Group = as.character(Group))
tc_samples_csv <- titre_df %>% filter(Group == "TC") %>% pull(sampleName) %>% unique()
ds_samples_csv <- titre_df %>% filter(Group == "DS") %>% pull(sampleName) %>% unique()

if (length(tc_samples_csv) == 0) stop("No TC samples found in titre CSV.")
if (length(ds_samples_csv) == 0) message("Note: no DS samples found in titre CSV.")

# ---- Loader for Rdata (pctParent + design) ----
load_rdata_safe <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  get_obj <- function(nm) {
    if (exists(nm, envir = e)) return(get(nm, envir = e))
    if (exists("matrices", envir = e) && !is.null(e$matrices[[nm]])) return(e$matrices[[nm]])
    stop(paste0("Required object '", nm, "' not found in ", basename(path)))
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
  rdata_path <- file.path(counts_dir, paste0(sf, ".Rdata"))
  if (!file.exists(rdata_path)) stop("Missing Rdata: ", rdata_path)
  lst <- load_rdata_safe(rdata_path)
  
  des <- lst$design %>%
    mutate(sampleName = as.character(sampleName),
           timePoint  = as.character(timePoint))
  
  # T1 filter from design, then intersect with CSV-defined groups
  t1_samples <- des %>% filter(timePoint == "T1") %>% pull(sampleName) %>% unique()
  
  tc_t1 <- intersect(t1_samples, tc_samples_csv)
  ds_t1 <- intersect(t1_samples, ds_samples_csv)
  
  src_cache[[sf]] <- list(
    mat  = lst$pctParent,
    tc   = tc_t1,
    ds   = ds_t1
  )
}

# ---- Build union sample columns across all files ----
all_tc_cols <- unique(unlist(lapply(src_cache, `[[`, "tc")))
all_ds_cols <- unique(unlist(lapply(src_cache, `[[`, "ds")))
if (length(all_tc_cols) == 0) stop("No TC@T1 samples after intersection with design.")
# DS may be empty; we still build an empty matrix with correct rows if so.

# ---- Helper to extract a vector for one feature from one file ----
get_vec <- function(sf, feat, samples) {
  src <- src_cache[[sf]]
  if (!feat %in% rownames(src$mat)) {
    # Feature not present in this file → return all-NA for these samples
    v <- rep(NA_real_, length(samples)); names(v) <- samples
    return(v)
  }
  keep <- intersect(samples, colnames(src$mat))
  v <- rep(NA_real_, length(samples)); names(v) <- samples
  if (length(keep)) v[keep] <- as.numeric(src$mat[feat, keep, drop = TRUE])
  v
}

# ---- Assemble matrices (rows = features, cols = union of samples) ----
features <- sel2 %>% transmute(feature = subset, file)  # keep file mapping

# Initialize
mat_tc <- matrix(NA_real_, nrow = nrow(features), ncol = length(all_tc_cols),
                 dimnames = list(features$feature, all_tc_cols))
mat_ds <- matrix(NA_real_, nrow = nrow(features), ncol = length(all_ds_cols),
                 dimnames = list(features$feature, all_ds_cols))

# Fill row-by-row, pulling from the correct file for each feature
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
# gurantee no stray samples slipped into either pctPArent selected feature dataframe
stopifnot(all(colnames(mat_tc) %in% tc_samples_csv))
stopifnot(all(colnames(mat_ds) %in% ds_samples_csv))

# ---- Write outputs ----
# TC matrix
write_csv(
  tibble(feature = rownames(mat_tc)) %>% bind_cols(as_tibble(mat_tc, rownames = NULL)),
  file.path(out_dir, "raw_tc_matrix.csv")
)
# DS matrix (write even if zero columns, to make step boundaries explicit)
write_csv(
  tibble(feature = rownames(mat_ds)) %>% bind_cols(as_tibble(mat_ds, rownames = NULL)),
  file.path(out_dir, "raw_ds_matrix.csv")
)

# Sample manifests
write_csv(tibble(sampleName = all_tc_cols), file.path(out_dir, "samples_tc.csv"))
write_csv(tibble(sampleName = all_ds_cols), file.path(out_dir, "samples_ds.csv"))

message("Done. Wrote TC/DS pctParent matrices + manifests to: ", out_dir)

# ==================================================================================================================================================
# T3 titre model: PCA on TC z, fit log2_titre ~ PC1 (TC only), project DS
# Outputs include STEP1/STEP2 caches, per-sample tables, and Snippet 1/2/3 plots
# ===================================================================================================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(ggplot2); library(ggrepel); library(scales); library(stringr); library(patchwork)
})

# -------- Paths --------
root_out <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered"
mat_dir  <- file.path(root_out, "FeatureMatrices")
clock_dir<- file.path(root_out, "TitreClock")
dir.create(clock_dir, recursive = TRUE, showWarnings = FALSE)

tc_mat_fp <- file.path(mat_dir, "raw_tc_matrix.csv")
ds_mat_fp <- file.path(mat_dir, "raw_ds_matrix.csv")
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"

# lineage mapping for Snippet 2
lineage_map_fp <- file.path(root_out, "lineageMappingTable.csv")

# palette for lineages (provided)
pal_lineage <- c(
  "Bcells"      = "#7788DD",
  "Bcells_DN"   = "#883322",
  "Bcells_NSWM" = "#1F7C2F",
  "CD8Teff"     = "#88CCEE",
  "CD4Teff"     = "#DDCC77",
  "CD4Treg"     = "#332288",
  "NK"          = "#BF6A40",
  "NKT_CD16neg" = "#55BF40",
  "NKT_CD4SP"   = "#40BFAA"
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
# keep TC rows as-is; keep DS rows to TC features (missing rows dropped)
mat_ds <- mat_ds[intersect(rownames(mat_tc), rownames(mat_ds)), , drop = FALSE]
mat_ds <- mat_ds[rownames(mat_tc), , drop = FALSE]  # align rows; drops to available rows; may introduce NA if not present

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
          file.path(clock_dir, "control_means_sds.csv"))
write_csv(tibble(feature = rownames(z_tc)) %>% bind_cols(as_tibble(z_tc)),
          file.path(clock_dir, "z_tc.csv"))
write_csv(tibble(feature = rownames(z_ds)) %>% bind_cols(as_tibble(z_ds)),
          file.path(clock_dir, "z_ds.csv"))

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
write_csv(expl_var, file.path(clock_dir, "pca_explained_variance.csv"))

# loadings & scores
write_csv(as_tibble(pca_tc$rotation, rownames = "feature"),
          file.path(clock_dir, "pca_loadings_rotation.csv"))
write_csv(as_tibble(pc_tc, rownames = "sampleName"),
          file.path(clock_dir, "pc_scores_tc.csv"))
if (nrow(pc_ds) > 0)
  write_csv(as_tibble(pc_ds, rownames = "sampleName"),
            file.path(clock_dir, "pc_scores_ds.csv"))

# -------- Fit log2_titre ~ PC1 (TC only); predict TC & DS; compute DiffT3 --------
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
df_tc$ControlTitre <- predict(titre_fit, newdata = df_tc)
df_tc$DiffT3_titre <- df_tc$ControlTitre - df_tc$log2_titre

# predict for DS
df_ds <- tibble(sampleName = rownames(pc_ds),
                PC1 = if (nrow(pc_ds) > 0) pc_ds[, "PC1", drop = TRUE] else numeric(0)) %>%
  left_join(titre_tbl %>% filter(Group == "DS"), by = "sampleName") %>%
  filter(is.finite(PC1), is.finite(log2_titre))

if (nrow(df_ds) > 0) {
  df_ds$ControlTitre <- predict(titre_fit, newdata = df_ds)
  df_ds$DiffT3_titre <- df_ds$ControlTitre - df_ds$log2_titre
}

# write summaries + per-sample tables
capture.output(print(summary(titre_fit)),
               file = file.path(clock_dir, "titre_clock_fit_summary.txt"))
write_csv(df_tc, file.path(clock_dir, "tc_PC1_log2Titre_ControlTitre_DiffT3.csv"))
if (nrow(df_ds) > 0)
  write_csv(df_ds, file.path(clock_dir, "ds_PC1_log2Titre_ControlTitre_DiffT3.csv"))

# -------- Plotting settings --------
base_size <- 10
pt_size   <- 3
pt_stroke <- 0.3
pal_group <- c(TC = "#0533ff", DS = "#ff2600")

# -------- Plot A (TC): PC1 vs log2_titre with fit --------
p_tc <- ggplot(df_tc, aes(x = PC1, y = log2_titre)) +
  geom_point(shape = 21, size = pt_size, stroke = pt_stroke,
             color = "black", fill = pal_group["TC"]) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey75", alpha = 0.35) +
  labs(title = "Controls (TC): log2 titre vs PC1", x = "PC1", y = "log2 titre") +
  theme_classic(base_size = base_size)

ggsave(file.path(clock_dir, "panel_TC_PC1_vs_log2Titre.pdf"),
       p_tc, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(clock_dir, "panel_TC_PC1_vs_log2Titre.png"),
       p_tc, width = 5.5, height = 4.5, dpi = 300)

# -------- Plot B (DS): PC1 vs log2_titre with TC fit line --------
if (nrow(df_ds) > 0) {
  p_ds <- ggplot(df_ds, aes(x = PC1, y = log2_titre)) +
    geom_point(shape = 21, size = pt_size, stroke = pt_stroke,
               color = "black", fill = pal_group["DS"]) +
    geom_abline(intercept = coef(titre_fit)[1], slope = coef(titre_fit)[2],
                color = "black") +
    labs(title = "Down Syndrome (DS): log2 titre vs PC1 (TC line shown)",
         x = "PC1", y = "log2 titre") +
    theme_classic(base_size = base_size)
  
  ggsave(file.path(clock_dir, "panel_DS_PC1_vs_log2Titre.pdf"),
         p_ds, width = 5.5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(clock_dir, "panel_DS_PC1_vs_log2Titre.png"),
         p_ds, width = 5.5, height = 4.5, dpi = 300)
}

# -------- Plot C: DiffT3 box + jitter --------
df_box <- bind_rows(
  df_tc %>% transmute(Group = "TC", DiffT3_titre),
  df_ds %>% transmute(Group = "DS", DiffT3_titre)
)
if (nrow(df_box) > 0) {
  pval <- tryCatch(wilcox.test(DiffT3_titre ~ Group, data = df_box)$p.value, error=function(e) NA_real_)
  p_lab <- if (is.na(pval)) "p = NA" else paste0("Mann–Whitney p = ", format.pval(pval, digits = 2))
  
  p_box <- ggplot(df_box, aes(x = Group, y = DiffT3_titre)) +
    geom_boxplot(width = 0.55, alpha = 0.9, colour = "black", fill = "white", outlier.shape = NA) +
    geom_jitter(aes(fill = Group), width = 0.12, size = pt_size, stroke = pt_stroke,
                shape = 21, color = "black") +
    scale_fill_manual(values = pal_group) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    labs(title = "ControlTitre − observed titre (DiffT3)", x = NULL, y = "DiffT3 (log2 titre)") +
    annotate("text", x = 1.5, y = max(df_box$DiffT3_titre, na.rm = TRUE) * 1.02,
             label = p_lab, size = 3) +
    theme_classic(base_size = base_size) +
    theme(legend.position = "none")
  
  ggsave(file.path(clock_dir, "panel_DiffT3_boxplot.pdf"),
         p_box, width = 5.0, height = 4.8, device = cairo_pdf)
  ggsave(file.path(clock_dir, "panel_DiffT3_boxplot.png"),
         p_box, width = 5.0, height = 4.8, dpi = 300)
}

# ============================
# SNIPPET 1: per-subset behavior (z-score vs log2 titre), TC & DS with separate fits
# ============================
dir.create(file.path(clock_dir, "subset_plots"), showWarnings = FALSE)

# per-sample titres (TC/DS) limited to columns present in z-matrices
titre_tc <- titre_tbl %>% filter(Group == "TC", sampleName %in% colnames(z_tc)) %>%
  select(sampleName, log2_titre)
titre_ds <- titre_tbl %>% filter(Group == "DS", sampleName %in% colnames(z_ds)) %>%
  select(sampleName, log2_titre)

plot_one_subset <- function(feat) {
  # TC
  d_tc <- tibble(sampleName = colnames(z_tc),
                 z = as.numeric(z_tc[feat, ])) %>%
    left_join(titre_tc, by = "sampleName") %>%
    mutate(Group = "TC") %>%
    filter(is.finite(z), is.finite(log2_titre))
  
  # DS
  d_ds <- tibble(sampleName = colnames(z_ds),
                 z = as.numeric(z_ds[feat, ])) %>%
    left_join(titre_ds, by = "sampleName") %>%
    mutate(Group = "DS") %>%
    filter(is.finite(z), is.finite(log2_titre))
  
  d <- bind_rows(d_tc, d_ds)
  
  # readable label: root::terminal (best-effort)
  label <- {
    bits <- strsplit(feat, "/", fixed = TRUE)[[1]]
    if (length(bits) < 2) feat else paste0(paste(bits[-length(bits)], collapse="/"), "::", tail(bits,1))
  }
  
  ggplot(d, aes(x = log2_titre, y = z, fill = Group)) +
    geom_point(shape = 21, size = pt_size, stroke = pt_stroke, color = "black") +
    geom_smooth(method = "lm", se = TRUE, size = 0.6, color = "black", fill = "grey75", alpha = 0.3) +
    scale_fill_manual(values = pal_group) +
    labs(title = label, x = "log2 titre", y = "z-score (TC-anchored)") +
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
  ggsave(file.path(clock_dir, "subset_plots", paste0("subset_", fn, ".pdf")),
         p, width = 4.2, height = 3.2, device = cairo_pdf)
  ggsave(file.path(clock_dir, "subset_plots", paste0("subset_", fn, ".png")),
         p, width = 4.2, height = 3.2, dpi = 300)
}

master <- wrap_plots(plots, ncol = 5) +
  plot_annotation(title = "Per-subset behavior: z-score vs log2 titre (TC & DS)")
ggsave(file.path(clock_dir, "subset_plots", "ALL_subsets_small_multiples.pdf"),
       master, width = 22, height = 15, device = cairo_pdf)
ggsave(file.path(clock_dir, "subset_plots", "ALL_subsets_small_multiples.png"),
       master, width = 22, height = 15, dpi = 250)
message("SNIPPET 1: wrote subset plots")

# ============================
# SNIPPET 2: PC1 loadings as rectangles, colored by lineage mapping
# ============================
loadings_fp <- file.path(clock_dir, "pca_loadings_rotation.csv")
L <- read_csv(loadings_fp, show_col_types = FALSE)
if (!"feature" %in% names(L)) {
  rn <- intersect(names(L), c("X1","rowname","subset","Feature","feature"))
  if (length(rn) == 0) stop("Loadings file missing 'feature' column.")
  names(L)[names(L) == rn[1]] <- "feature"
}
stopifnot("PC1" %in% names(L))

M <- read_csv(lineage_map_fp, show_col_types = FALSE)
stopifnot(all(c("subset","lineage") %in% names(M)))
M <- M %>% mutate(subset = str_squish(subset), lineage = str_squish(lineage))

DF <- L %>%
  mutate(feature = str_squish(feature)) %>%
  select(feature, loading = PC1) %>%
  left_join(M %>% rename(feature = subset), by = "feature")

# order by |loading|
DF <- DF %>%
  mutate(abs_loading = abs(loading)) %>%
  arrange(desc(abs_loading)) %>%
  mutate(feature_f = factor(feature, levels = rev(feature)))

p_load <- ggplot(DF, aes(x = loading, y = feature_f, fill = lineage)) +
  geom_col(width = 0.7, color = "black", size = 0.2) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_fill_manual(values = pal_lineage, drop = FALSE, name = "Lineage") +
  labs(title = "PC1 loadings (TC PCA)", x = "PC1 loading (signed)", y = NULL) +
  theme_classic(base_size = base_size) +
  theme(plot.title.position = "plot",
        axis.text.y = element_text(size = 8))

ggsave(file.path(clock_dir, "pc1_loadings_bars_lineage.pdf"),
       p_load, width = 8.5, height = 7.5, device = cairo_pdf)
ggsave(file.path(clock_dir, "pc1_loadings_bars_lineage.png"),
       p_load, width = 8.5, height = 7.5, dpi = 300)
message("SNIPPET 2: wrote PC1 loading bars")

# ============================
# SNIPPET 3: Volcano for titre hits (slope_titre vs -log10(FDR_global))
# ============================
sig_candidates <- c(
  file.path(root_out, "MASTER_titre_corr_significant_global_PRUNED_uniqueLineageTerminal.csv"),
  file.path(root_out, "MASTER_titre_corr_significant_global_PRUNED.csv"),
  file.path(root_out, "MASTER_titre_corr_significant_global.csv")
)
sig_fp <- sig_candidates[which(file.exists(sig_candidates))[1]]
if (!is.na(sig_fp)) {
  V <- read_csv(sig_fp, show_col_types = FALSE)
  need_cols <- c("subset","slope_titre","FDR_global")
  if (all(need_cols %in% names(V))) {
    V <- V %>%
      mutate(
        neglogFDR = -log10(pmax(FDR_global, 1e-300)),
        Direction = if_else(slope_titre >= 0, "↑ with titre", "↓ with titre"),
        side      = if_else(slope_titre >= 0, "right", "left")
      )
    
    pal_dir <- c("↑ with titre" = "#1b9e77", "↓ with titre" = "#d95f02")
    
    xr <- range(V$slope_titre, na.rm = TRUE)
    y_top <- max(V$neglogFDR, na.rm = TRUE) + 0.1
    
    p_vol <- ggplot(V, aes(x = slope_titre, y = neglogFDR)) +
      geom_hline(yintercept = -log10(0.001), linetype = 3, color = "grey60") +
      geom_vline(xintercept = 0,            linetype = 2, color = "grey65") +
      geom_point(aes(color = Direction),
                 shape = 21, fill = NA, size = pt_size, stroke = pt_stroke, color = "black") +
      # color scale kept for legend title; points outlined black per your style
      scale_color_manual(values = pal_dir, name = NULL) +
      scale_y_continuous(limits = c(0, y_top), expand = expansion(mult = c(0, 0.01))) +
      labs(title = "Volcano: titre association per feature",
           subtitle = "x = slope_titre (↓ left, ↑ right); y = −log10(FDR_global); dashed line = 0.001",
           x = "slope_titre (pp / log2 titre unit)", y = expression(-log[10]("FDR_global"))) +
      theme_classic(base_size = base_size) +
      theme(plot.title.position = "plot",
            legend.position = "right")
    
    p_vol <- p_vol +
      ggrepel::geom_text_repel(
        aes(label = subset),
        size = 3,
        min.segment.length = 0,
        segment.size = 0.25,
        segment.color = "grey55",
        segment.alpha = 0.7,
        box.padding = 0.15,
        point.padding = 0.2,
        max.overlaps = Inf
      )
    
    ggsave(file.path(clock_dir, "volcano_titre_hits.pdf"),
           p_vol, width = 11, height = 7.5, device = cairo_pdf)
    ggsave(file.path(clock_dir, "volcano_titre_hits.png"),
           p_vol, width = 11, height = 7.5, dpi = 300)
    message("SNIPPET 3: wrote volcano plot for titre hits")
  } else {
    message("SNIPPET 3 skipped: ", sig_fp, " missing required columns: ",
            paste(setdiff(need_cols, names(V)), collapse = ", "))
  }
} else {
  message("SNIPPET 3 skipped: no significant-master file found.")
}

message("Titre model + Snippets complete → ", clock_dir)









