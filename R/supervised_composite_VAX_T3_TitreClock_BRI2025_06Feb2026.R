# =========================
# USER SETTINGS
# =========================
set_name_raw <- "FluVax"  # only used for labeling outputs; change if you want
tp_label <- "T3"

# Point this to the *T3* policy table that produced the 8 passing subsets
# (the one in: .../<set>/<T3>/QC/PI_policy_titre_spearman_TC_only.csv)
policy_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Supervised_Signatures/FluVax/T3/QC/PI_policy_titre_spearman_TC_only.csv"

# =========================
# OUTPUT ROOT (reroute ALL outputs here)
# =========================
out_root <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG"

# =========================
# HARD ROUTE ALL OUTPUTS -> SINGLE FOLDER
# =========================
out_root <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# force every possible output dir variable to the same root
out_dir       <- out_root
clock_dir     <- out_root
plots_root    <- out_root
tables_root   <- out_root
plots_qc      <- out_root
plots_clock   <- out_root
tables_qc     <- out_root
tables_clock  <- out_root
volc_dir      <- out_root
volc_plot_dir <- out_root
volc_tbl_dir  <- out_root
qc_dir        <- out_root

# safety: if later code redefines these, stomp it again at end of chunk if needed


# keep out_dir defined if other code expects it, but point it to the new root
out_dir <- out_root

# Choose how to combine
combine_mode <- "z_mean"  # "z_mean" (recommended) OR "pct_mean"

alpha_corr <- 0.05
min_n <- 8

# =========================
# 1) Load TWO policy tables and extract passing subsets (T3)
# =========================

policy_csvs <- c(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Supervised_Signatures/FluVax/T3/QC/PI_policy_titre_spearman_TC_only.csv",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Supervised_Signatures/Flu2/T3/QC/PI_policy_titre_spearman_TC_only.csv"
)

read_pass_subsets_from_policy <- function(path) {
  if (!file.exists(path)) stop("Missing policy CSV: ", path)
  
  pol <- readr::read_csv(path, show_col_types = FALSE)
  nm <- names(pol)
  
  if (!("subset" %in% nm)) {
    stop("Policy CSV missing 'subset': ", path, "\nColumns: ", paste(nm, collapse = " | "))
  }
  
  # Keep-flag column can be either 'keep_by_corr' or 'Correlate' (your file uses Correlate)
  keep_col <- NA_character_
  if ("keep_by_corr" %in% nm) {
    keep_col <- "keep_by_corr"
  } else if ("Correlate" %in% nm) {
    keep_col <- "Correlate"
  } else {
    stop("Policy CSV missing keep flag column (expected 'keep_by_corr' or 'Correlate'): ", path,
         "\nColumns: ", paste(nm, collapse = " | "))
  }
  
  # Convert keep flag safely (handles TRUE/FALSE, T/F, 1/0, and character forms)
  keep_vec_raw <- pol[[keep_col]]
  keep_vec_chr <- tolower(trimws(as.character(keep_vec_raw)))
  keep_vec <- keep_vec_chr %in% c("true","t","1","yes","y")
  
  pass <- pol %>%
    transmute(subset = as.character(subset), keep_by_corr = keep_vec) %>%
    filter(keep_by_corr == TRUE) %>%
    pull(subset) %>%
    unique()
  
  list(
    path = path,
    n_pass = length(pass),
    pass = pass
  )
}

# Read both
reads <- lapply(policy_csvs, read_pass_subsets_from_policy)

# Log provenance (which file contributed which subset)
prov <- bind_rows(lapply(reads, function(x) tibble(policy_csv = x$path, subset = x$pass)))
dir.create(file.path(out_dir, "QC"), showWarnings = FALSE)
write_csv(prov, file.path(out_dir, "QC", "COMBINED_signature_components_with_source.csv"))

# Union of unique subsets across both files
pass_subsets <- unique(unlist(lapply(reads, `[[`, "pass")))

# Hard stops / sanity checks
n_expected <- 8L
if (length(pass_subsets) != n_expected) {
  # Helpful debugging: counts per file + overlaps
  counts_tbl <- tibble(
    policy_csv = vapply(reads, `[[`, character(1), "path"),
    n_pass = vapply(reads, `[[`, integer(1), "n_pass")
  )
  
  # overlaps (if any duplicates between the two lists)
  overlap <- intersect(reads[[1]]$pass, reads[[2]]$pass)
  
  stop_with_report(
    paste0("Expected ", n_expected, " unique passing subsets total across BOTH policy CSVs, found ", length(pass_subsets), "."),
    bind_rows(
      tibble(section = "per_file_counts", detail = paste(counts_tbl$policy_csv, counts_tbl$n_pass, sep = " => ")),
      tibble(section = "overlap_between_files", detail = if (length(overlap) == 0) "(none)" else overlap),
      tibble(section = "combined_unique_subsets", detail = pass_subsets)
    )
  )
}

# Save the final definition (just the 8 IDs)
write_csv(tibble(component_subset = pass_subsets),
          file.path(out_dir, "QC", "COMBINED_signature_components.csv"))

# =========================
# 2) Build T1 pctParent matrices for those 8 subsets
# =========================
missing_rows <- setdiff(pass_subsets, rownames(pctParent_good))
if (length(missing_rows) > 0) {
  stop_with_report("Some passing subsets are missing from pctParent_good rownames", tibble(missing_subset = missing_rows))
}

pct_set <- as.matrix(pctParent_good[pass_subsets, , drop = FALSE])

# Join T3 titres to T1 immune sample columns (hard stop on missing mapping)
join_tbl <- titre_T3 %>% left_join(khor_to_col, by = "khorLabId")
missing_map <- join_tbl %>% filter(is.na(pct_col)) %>% select(Group, khorLabId)
if (nrow(missing_map) > 0) stop_with_report("T3 titre participants missing mapped T1 immune sample (khorLabId not in design T1 mapping)", missing_map)

# Ensure mapped columns exist in pct matrix
missing_cols <- setdiff(join_tbl$pct_col, colnames(pct_set))
if (length(missing_cols) > 0) stop_with_report("Mapped pct_col not found in pctParent_good columns", tibble(missing_pct_col = missing_cols))

tc_cols <- join_tbl %>% filter(Group == "TC") %>% pull(pct_col) %>% unique()
ds_cols <- join_tbl %>% filter(Group == "DS") %>% pull(pct_col) %>% unique()

if (length(tc_cols) == 0) stop("No TC samples after mapping (T3).")

mat_tc <- pct_set[, tc_cols, drop = FALSE]
mat_ds <- pct_set[, ds_cols, drop = FALSE]

titre_by_col <- join_tbl %>% transmute(pct_col, Group, khorLabId, log2_titre)

# =========================
# 3) TC missingness rule (same as before): drop TC samples missing in any retained subset
# =========================
miss_any_tc <- colnames(mat_tc)[apply(mat_tc, 2, function(v) any(!is.finite(v)))]
if (length(miss_any_tc) > 0) {
  write_csv(tibble(dropped_TC_sample_missing_any_component = miss_any_tc),
            file.path(out_dir, "QC", "dropped_TC_samples_missing_any_component.csv"))
  mat_tc <- mat_tc[, setdiff(colnames(mat_tc), miss_any_tc), drop = FALSE]
}

if (ncol(mat_tc) < 3) stop("Too few TC samples after dropping missingness for combined signature.")

# =========================
# 4) Build the composite signature per sample
# =========================
# TC-anchored z per subset
mu_tc <- apply(mat_tc, 1, mean, na.rm = TRUE)
sd_tc <- apply(mat_tc, 1, sd,   na.rm = TRUE)

keep_sd <- which(is.finite(sd_tc) & sd_tc > 0)
if (length(keep_sd) != nrow(mat_tc)) {
  dropped <- setdiff(rownames(mat_tc), rownames(mat_tc)[keep_sd])
  stop_with_report("At least one component subset has sd=0/NA in TC; cannot z-score it.", tibble(dropped_component = dropped))
}

z_tc <- sweep(sweep(mat_tc, 1, mu_tc, `-`), 1, sd_tc, `/`)
z_ds <- if (ncol(mat_ds) > 0) sweep(sweep(mat_ds, 1, mu_tc, `-`), 1, sd_tc, `/`) else
  matrix(numeric(), nrow = nrow(z_tc), ncol = 0, dimnames = list(rownames(z_tc), character()))

# DS impute: set any remaining NAs to 0 (TC mean)
if (anyNA(z_ds)) z_ds[is.na(z_ds)] <- 0

# Composite value per sample
if (combine_mode == "z_mean") {
  comp_tc <- colMeans(z_tc, na.rm = TRUE)
  comp_ds <- if (ncol(z_ds) > 0) colMeans(z_ds, na.rm = TRUE) else numeric(0)
  comp_label <- "CompositeZ_mean_8subsets"
} else if (combine_mode == "pct_mean") {
  comp_tc <- colMeans(mat_tc, na.rm = TRUE)
  comp_ds <- if (ncol(mat_ds) > 0) colMeans(mat_ds, na.rm = TRUE) else numeric(0)
  # if using pct mean, we still z it using TC mean/sd of the composite (below)
  comp_label <- "CompositePct_mean_8subsets"
} else {
  stop("combine_mode must be 'z_mean' or 'pct_mean'")
}

# Make a single-feature frame for downstream TitreClock
df_tc_feat <- tibble(pct_col = names(comp_tc), PC1 = as.numeric(comp_tc)) %>%
  left_join(titre_by_col %>% filter(Group == "TC"), by = "pct_col") %>%
  filter(is.finite(PC1), is.finite(log2_titre))

df_ds_feat <- tibble(pct_col = names(comp_ds), PC1 = as.numeric(comp_ds)) %>%
  left_join(titre_by_col %>% filter(Group == "DS"), by = "pct_col") %>%
  filter(is.finite(PC1), is.finite(log2_titre))

# If pct_mean: z-score the composite itself using TC mean/sd so PC1 is comparable to z_mean mode
if (combine_mode == "pct_mean") {
  mu_c <- mean(df_tc_feat$PC1, na.rm = TRUE)
  sd_c <- sd(df_tc_feat$PC1, na.rm = TRUE)
  if (!is.finite(sd_c) || sd_c <= 0) stop("Composite pct has sd=0/NA in TC; cannot standardize.")
  df_tc_feat$PC1 <- (df_tc_feat$PC1 - mu_c) / sd_c
  if (nrow(df_ds_feat) > 0) df_ds_feat$PC1 <- (df_ds_feat$PC1 - mu_c) / sd_c
  comp_label <- paste0(comp_label, "_TCanchoredZ")
}

# Save composite per-sample table
write_csv(df_tc_feat %>% mutate(Group="TC", composite_label=comp_label), file.path(out_dir, "QC", "composite_TC_PC1_and_titre.csv"))
write_csv(df_ds_feat %>% mutate(Group="DS", composite_label=comp_label), file.path(out_dir, "QC", "composite_DS_PC1_and_titre.csv"))

# =========================
# 5) TitreClock model on the composite (TC fit), and project DS
# NOTE: With 1 feature, PCA is unnecessary; PC1 is the composite score.
# =========================
if (nrow(df_tc_feat) < 3) stop("Not enough TC samples to fit log2_titre ~ composite PC1.")

fit <- lm(log2_titre ~ PC1, data = df_tc_feat)
df_tc_feat$ControlTitre <- predict(fit, newdata = df_tc_feat)
df_tc_feat$DiffTitre <- df_tc_feat$ControlTitre - df_tc_feat$log2_titre

if (nrow(df_ds_feat) > 0) {
  df_ds_feat$ControlTitre <- predict(fit, newdata = df_ds_feat)
  df_ds_feat$DiffTitre <- df_ds_feat$ControlTitre - df_ds_feat$log2_titre
}

# Per-sample outputs
clock_dir <- file.path(out_dir, "TitreClock")
write_csv(df_tc_feat, file.path(out_dir, "tc_compositePC1_log2Titre_ControlTitre_Diff.csv"))
if (nrow(df_ds_feat) > 0) write_csv(df_ds_feat, file.path(out_dir, "ds_compositePC1_log2Titre_ControlTitre_Diff.csv"))

# Model stats table
smry <- summary(fit)
coef_tab <- smry$coefficients
rmse <- sqrt(mean(residuals(fit)^2))

model_stats <- tibble(
  composite_label = comp_label,
  n_TC_fit = nrow(df_tc_feat),
  intercept = unname(coef(fit)[1]),
  slope_PC1 = unname(coef(fit)[2]),
  slope_SE = coef_tab["PC1","Std. Error"],
  slope_t  = coef_tab["PC1","t value"],
  slope_p  = coef_tab["PC1","Pr(>|t|)"],
  r_squared = smry$r.squared,
  adj_r_squared = smry$adj.r.squared,
  rmse = rmse,
  AIC = AIC(fit),
  BIC = BIC(fit)
)
write_csv(model_stats, file.path(out_dir, "titre_clock_model_stats_TC_COMPOSITE.csv"))

# DiffTitre group summary table
df_box <- bind_rows(
  df_tc_feat %>% transmute(Group="TC", DiffTitre),
  df_ds_feat %>% transmute(Group="DS", DiffTitre)
)
wil_p <- tryCatch(wilcox.test(DiffTitre ~ Group, data = df_box)$p.value, error = function(e) NA_real_)

diff_stats <- df_box %>%
  group_by(Group) %>%
  summarise(
    n = sum(is.finite(DiffTitre)),
    mean = mean(DiffTitre, na.rm = TRUE),
    sd = sd(DiffTitre, na.rm = TRUE),
    median = median(DiffTitre, na.rm = TRUE),
    IQR = IQR(DiffTitre, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(wilcox_p_TC_vs_DS = wil_p)
write_csv(diff_stats, file.path(out_dir, "DiffTitre_group_summary_stats_COMPOSITE.csv"))

# =========================
# 6) Plots (house style: shared axes; DS overlays TC fit + CI) + DiffTitre box/jitter
# =========================
pal_group <- c(TC = "#0533ff", DS = "#ff2600")

# ---- Correlation aesthetics (house) ----
base_size <- 8
axis_lw   <- 0.125
smooth_lw <- 0.25
pt_size   <- 6

corr_theme <- theme_classic(base_size = base_size) +
  theme(
    axis.line  = element_line(linewidth = axis_lw, color = "black"),
    axis.ticks = element_line(linewidth = axis_lw, color = "black")
  )

# ---- shared axis limits (TC + DS) ----
x_all <- c(df_tc_feat$PC1, if (nrow(df_ds_feat) > 0) df_ds_feat$PC1 else numeric())
y_all <- c(df_tc_feat$log2_titre, if (nrow(df_ds_feat) > 0) df_ds_feat$log2_titre else numeric())
x_rng <- range(x_all, na.rm = TRUE); y_rng <- range(y_all, na.rm = TRUE)

x_pad <- 0.02 * diff(x_rng); y_pad <- 0.02 * diff(y_rng)
if (!is.finite(x_pad) || x_pad == 0) x_pad <- 0.5
if (!is.finite(y_pad) || y_pad == 0) y_pad <- 0.5

x_lim <- x_rng + c(-x_pad, x_pad)
y_lim <- y_rng + c(-y_pad, y_pad)

# ---- R² annotation (TC fit) ----
r2 <- summary(fit)$r.squared
r2_lab <- paste0("R² = ", formatC(r2, digits = 3, format = "f"))
x_anno <- x_lim[1] + 0.02 * diff(x_lim)
y_anno <- y_lim[2] - 0.02 * diff(y_lim)

# ---- TC panel ----
p_tc <- ggplot(df_tc_feat, aes(x = PC1, y = log2_titre)) +
  geom_point(shape = 16, size = pt_size, color = pal_group["TC"]) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey75", alpha = 0.35, linewidth = smooth_lw) +
  annotate("text", x = x_anno, y = y_anno, hjust = 0, vjust = 1, label = r2_lab, size = 3) +
  coord_cartesian(xlim = x_lim, ylim = y_lim) +
  labs(title = paste0("TC: log2 titre vs composite PC1 — ", comp_label),
       x = "Composite PC1", y = "log2 titre") +
  corr_theme

safe_ggsave(file.path(plots_clock, "panel_TC_compositePC1_vs_log2Titre.pdf"), p_tc, 5.6, 4.6)
safe_ggsave(file.path(plots_clock, "panel_TC_compositePC1_vs_log2Titre.png"), p_tc, 5.6, 4.6, dpi = 300)

# ---- DS panel: points + TC fit + CI ribbon (overlay) ----
if (nrow(df_ds_feat) > 0) {
  p_ds <- ggplot(df_ds_feat, aes(x = PC1, y = log2_titre)) +
    geom_point(shape = 16, size = pt_size, color = pal_group["DS"]) +
    geom_smooth(
      data = df_tc_feat,
      mapping = aes(x = PC1, y = log2_titre),
      method = "lm", se = TRUE,
      color = "black", fill = "grey75", alpha = 0.35, linewidth = smooth_lw,
      inherit.aes = FALSE
    ) +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(title = paste0("DS: log2 titre vs composite PC1 (TC fit + CI) — ", comp_label),
         x = "Composite PC1", y = "log2 titre") +
    corr_theme
  
  safe_ggsave(file.path(plots_clock, "panel_DS_compositePC1_vs_log2Titre.pdf"), p_ds, 5.6, 4.6)
  safe_ggsave(file.path(plots_clock, "panel_DS_compositePC1_vs_log2Titre.png"), p_ds, 5.6, 4.6, dpi = 300)
}

# ---- DiffTitre box+jitter (house style) ----
df_box <- bind_rows(
  df_tc_feat %>% transmute(Group = "TC", DiffTitre),
  df_ds_feat %>% transmute(Group = "DS", DiffTitre)
)

if (nrow(df_box) > 0) {
  
  dfp <- df_box %>%
    dplyr::mutate(
      Group = factor(as.character(Group), levels = c("TC","DS")),
      y = suppressWarnings(as.numeric(DiffTitre))
    ) %>%
    dplyr::filter(is.finite(y), !is.na(Group))
  
  if (nrow(dfp) > 0) {
    
    pval <- tryCatch(stats::wilcox.test(y ~ Group, data = dfp)$p.value,
                     error = function(e) NA_real_)
    p_lab <- if (is.finite(pval)) paste0("p = ", formatC(pval, format = "g", digits = 2)) else "p = NA"
    
    yrng   <- range(dfp$y, na.rm = TRUE)
    if (!all(is.finite(yrng)) || diff(yrng) == 0) {
      yrng <- yrng + c(-1, 1)
    }
    y_line <- yrng[2] + 0.10 * diff(yrng)
    y_text <- y_line + 0.04 * diff(yrng)
    
    dodge_w  <- 0.70
    box_w    <- 0.50
    jitter_w <- box_w
    inset    <- 0.04
    
    anno_group <- tibble(
      x_min2 = 1 + inset,
      x_max2 = 2 - inset,
      x_mid  = (1 + inset + 2 - inset) / 2,
      y_line = y_line,
      y_text = y_text,
      p_lab  = p_lab
    )
    
    p_resid <- ggplot(dfp, aes(x = Group, y = y)) +
      geom_hline(yintercept = 0, linetype = 2, color = "grey60", linewidth = 0.35) +
      geom_point(
        aes(color = Group, group = interaction(Group, Group)),
        shape = 16, size = 6, alpha = 1,
        position = position_jitterdodge(
          jitter.width  = jitter_w,
          jitter.height = 0,
          dodge.width   = dodge_w
        )
      ) +
      geom_boxplot(
        aes(group = Group),
        color = "black", fill = NA, outlier.shape = NA,
        width = 0.55, linewidth = 0.55,
        position = position_dodge(width = dodge_w)
      ) +
      scale_color_manual(values = pal_group) +
      theme_bw(base_size = base_size) +
      theme(
        panel.grid = element_blank(),
        legend.position = "none",
        plot.title = element_blank(),
        axis.line = element_line(linewidth = axis_lw, color = "black"),
        panel.border = element_rect(linewidth = axis_lw, color = "black", fill = NA),
        axis.ticks = element_line(linewidth = axis_lw, color = "black"),
        plot.margin = margin(t = 14, r = 8, b = 8, l = 8)
      ) +
      labs(x = NULL, y = "DiffTitre (log2)", title = NULL) +
      geom_segment(
        data = anno_group,
        aes(x = x_min2, xend = x_max2, y = y_line, yend = y_line),
        inherit.aes = FALSE,
        linewidth = 0.45,
        color = "black"
      ) +
      geom_text(
        data = anno_group,
        aes(x = x_mid, y = y_text, label = p_lab),
        inherit.aes = FALSE,
        size = 4.2,
        color = "black"
      ) +
      coord_cartesian(ylim = c(yrng[1], y_text + 0.03 * diff(yrng)))
    
    safe_ggsave(file.path(plots_clock, "panel_DiffTitre_boxplot_COMPOSITE.pdf"), p_resid, 5.0, 4.8)
    safe_ggsave(file.path(plots_clock, "panel_DiffTitre_boxplot_COMPOSITE.png"), p_resid, 5.0, 4.8, dpi = 300)
  }
}

message("COMPOSITE TitreClock DONE -> ", out_root)




## T3_combined8_signature_and_titreclock — Volcano plots (BH-FDR on y-axis), **one per group**



suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tibble); library(ggplot2)
  library(ggrepel); library(stringr)
})

# ----------------------------
# INPUTS: the two policy CSVs
# ----------------------------
policy_csvs <- c(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Supervised_Signatures/FluVax/T3/QC/PI_policy_titre_spearman_TC_only.csv",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Supervised_Signatures/Flu2/T3/QC/PI_policy_titre_spearman_TC_only.csv"
)

# Output dir for these pooled volcanoes

out_root <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG"
out_root <-volc_dir
plots_root  <- file.path(out_root, "plots")
tables_root <- file.path(out_root, "tables")

volc_plot_dir <- file.path(plots_root,  "QC", "volcano_pooled_8subsets")
volc_tbl_dir  <- file.path(tables_root, "QC", "volcano_pooled_8subsets")

dir.create(volc_plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(volc_tbl_dir,  recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Helper: read one policy CSV and standardize columns
# Handles both "Correlate" and "keep_by_corr" keep flags.
# Handles either "TC_rho/TC_p/DS_rho/DS_p" OR the older "TC_spearman_*" names if present.
# ----------------------------
read_policy_std <- function(path) {
  if (!file.exists(path)) stop("Missing policy CSV: ", path)
  pol <- readr::read_csv(path, show_col_types = FALSE)
  nm <- names(pol)
  
  # subset
  if (!("subset" %in% nm)) {
    stop("Policy CSV missing 'subset': ", path, "\nColumns: ", paste(nm, collapse=" | "))
  }
  
  # keep flag
  keep_col <- if ("Correlate" %in% nm) "Correlate" else if ("keep_by_corr" %in% nm) "keep_by_corr" else NA_character_
  if (is.na(keep_col)) {
    stop("Policy CSV missing keep flag ('Correlate' or 'keep_by_corr'): ", path, "\nColumns: ", paste(nm, collapse=" | "))
  }
  
  # correlation columns (accept either naming scheme)
  tc_rho_col <- if ("TC_rho" %in% nm) "TC_rho" else if ("TC_spearman_rho" %in% nm) "TC_spearman_rho" else NA_character_
  tc_p_col   <- if ("TC_p"   %in% nm) "TC_p"   else if ("TC_spearman_p"   %in% nm) "TC_spearman_p"   else NA_character_
  ds_rho_col <- if ("DS_rho" %in% nm) "DS_rho" else if ("DS_spearman_rho" %in% nm) "DS_spearman_rho" else NA_character_
  ds_p_col   <- if ("DS_p"   %in% nm) "DS_p"   else if ("DS_spearman_p"   %in% nm) "DS_spearman_p"   else NA_character_
  
  need <- c(tc_rho_col, tc_p_col, ds_rho_col, ds_p_col)
  if (any(is.na(need))) {
    stop("Policy CSV missing one or more rho/p columns for TC/DS: ", path, "\nColumns: ", paste(nm, collapse=" | "))
  }
  
  # keep flag -> logical robustly (TRUE/T/F/1/yes)
  keep_chr <- tolower(trimws(as.character(pol[[keep_col]])))
  keep_lgl <- keep_chr %in% c("true","t","1","yes","y")
  
  pol %>%
    transmute(
      policy_csv = path,
      subset = as.character(subset),
      keep_by_corr = keep_lgl,
      TC_rho = suppressWarnings(as.numeric(.data[[tc_rho_col]])),
      TC_p   = suppressWarnings(as.numeric(.data[[tc_p_col]])),
      DS_rho = suppressWarnings(as.numeric(.data[[ds_rho_col]])),
      DS_p   = suppressWarnings(as.numeric(.data[[ds_p_col]]))
    )
}

# ----------------------------
# 1) Read + combine both policy tables
# ----------------------------
P <- bind_rows(lapply(policy_csvs, read_policy_std))

# provenance export (always useful)
write_csv(P, file.path(volc_dir, "pooled_policy_rows_with_source.csv"))

# ----------------------------
# 2) Define the pooled 8 passing subsets
# ----------------------------
pass_subsets <- P %>%
  filter(keep_by_corr == TRUE) %>%
  pull(subset) %>%
  unique()

if (length(pass_subsets) != 8) {
  # Show counts per file so it's instantly obvious what's off
  counts <- P %>% group_by(policy_csv) %>% summarise(n_pass = sum(keep_by_corr, na.rm = TRUE), .groups="drop")
  stop(
    "Expected 8 unique passing subsets across BOTH policy CSVs; found ", length(pass_subsets), ".\n",
    "Per-file pass counts:\n", paste(capture.output(print(counts)), collapse="\n"), "\n",
    "Passing subsets:\n", paste(pass_subsets, collapse=" | "), "\n"
  )
}

# ----------------------------
# 3) Collapse to one row per subset (guard against duplicates)
# If a subset appears in both files, require identical stats (else hard stop).
# ----------------------------
dups <- P %>% filter(subset %in% pass_subsets) %>% count(subset) %>% filter(n > 1)
if (nrow(dups) > 0) {
  chk <- P %>% filter(subset %in% dups$subset) %>%
    arrange(subset, policy_csv)
  
  # if any duplicated subset has conflicting values -> stop
  conflict <- chk %>%
    group_by(subset) %>%
    summarise(
      n_rows = n(),
      TC_rho_vals = n_distinct(TC_rho),
      TC_p_vals   = n_distinct(TC_p),
      DS_rho_vals = n_distinct(DS_rho),
      DS_p_vals   = n_distinct(DS_p),
      .groups="drop"
    ) %>%
    filter(TC_rho_vals > 1 | TC_p_vals > 1 | DS_rho_vals > 1 | DS_p_vals > 1)
  
  if (nrow(conflict) > 0) {
    write_csv(chk, file.path(volc_dir, "DUPLICATE_SUBSET_CONFLICT_full_rows.csv"))
    stop("Some passing subsets appear in both policy files with conflicting stats. See: DUPLICATE_SUBSET_CONFLICT_full_rows.csv")
  }
}

V_all <- P %>%
  filter(subset %in% pass_subsets) %>%
  group_by(subset) %>%
  summarise(
    TC_rho = TC_rho[which.max(!is.na(TC_rho))][1],
    TC_p   = TC_p[which.max(!is.na(TC_p))][1],
    DS_rho = DS_rho[which.max(!is.na(DS_rho))][1],
    DS_p   = DS_p[which.max(!is.na(DS_p))][1],
    .groups="drop"
  )

# export the pooled volcano stats table (raw p + BH-FDR)
volc_tbl <- V_all %>%
  mutate(
    TC_FDR_BH = p.adjust(ifelse(is.finite(TC_p), TC_p, NA_real_), method = "BH"),
    DS_FDR_BH = p.adjust(ifelse(is.finite(DS_p), DS_p, NA_real_), method = "BH"),
    TC_neglog10p = -log10(pmax(TC_p, 1e-300)),
    DS_neglog10p = -log10(pmax(DS_p, 1e-300))
  )
write_csv(volc_tbl, file.path(volc_dir, "volcano_table_pooled8_TC_DS_rawP_and_BH_FDR.csv"))

# ----------------------------
# 4) Volcano plots (one per group) — your exact aesthetics
# ----------------------------
pal_dir <- c("↑ with titre" = "#1b9e77", "↓ with titre" = "#d95f02")

make_volcano <- function(group_label) {
  stopifnot(group_label %in% c("TC","DS"))
  
  V <- volc_tbl %>%
    transmute(
      feature = subset,
      rho = if (group_label == "TC") TC_rho else DS_rho,
      p   = if (group_label == "TC") TC_p   else DS_p
    ) %>%
    mutate(
      FDR_BH  = p.adjust(ifelse(is.finite(p), p, NA_real_), method = "BH"),
      neglogFDR = -log10(pmax(FDR_BH, 1e-300)),
      Direction = if_else(rho >= 0, "↑ with titre", "↓ with titre")
    ) %>%
    filter(is.finite(rho), is.finite(neglogFDR), !is.na(Direction))
  
  label_tbl <- V %>% dplyr::filter(is.finite(FDR_BH) & FDR_BH < 0.05)
  
  ggplot(V, aes(x = rho, y = neglogFDR, color = Direction)) +
    geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey70") +
    geom_vline(xintercept = 0,            linetype = 2, color = "grey65") +
    geom_point(size = 2.8, alpha = 0.95) +
    ggrepel::geom_text_repel(
      data = label_tbl,
      aes(label = feature),
      size = 5.2, max.overlaps = Inf, show.legend = FALSE,
      box.padding = 0.70,
      point.padding = 0.35,
      force = 3.5,
      force_pull = 0.4,
      min.segment.length = 0,
      segment.size = 0.25,
      seed = 1
    ) +
    scale_color_manual(values = pal_dir, name = NULL, na.translate = FALSE, drop = TRUE) +
    labs(
      title = paste0("Volcano: ", group_label, " titre association (pctParent@T1) — pooled 8 subsets (T3)"),
      subtitle = "x = Spearman rho (pctParent vs log2 titre); y = −log10(BH-FDR); dashed line = FDR 0.05",
      x = "Spearman rho",
      y = expression(-log[10]*"(BH-FDR)")
    ) +
    theme_classic(base_size = 12) +
    theme(plot.title.position = "plot") +
    coord_cartesian(clip = "off")
}


p_tc <- make_volcano("TC")
ggsave(file.path(volc_dir, "volcano_TC_pooled8_rho_vs_neglog10p.pdf"),
       p_tc, width = 13, height = 8.5, device = cairo_pdf)
ggsave(file.path(volc_dir, "volcano_TC_pooled8_rho_vs_neglog10p.png"),
       p_tc, width = 13, height = 8.5, dpi = 300)

p_ds <- make_volcano("DS")
ggsave(file.path(volc_dir, "volcano_DS_pooled8_rho_vs_neglog10p.pdf"),
       p_ds, width = 13, height = 8.5, device = cairo_pdf)
ggsave(file.path(volc_dir, "volcano_DS_pooled8_rho_vs_neglog10p.png"),
       p_ds, width = 13, height = 8.5, dpi = 300)

message("Pooled-8 volcanoes + tables written to: ", volc_dir)

# =========================
# PC1 loadings barplot for the 8-component signature (TC-only PCA on z-scores)
# - Does NOT change the composite model you fit; this is just a descriptive plot.
# - Colors by policy source (FluVax vs Flu2) using the provenance table `prov`.
# =========================

# TC-only PCA on samples x components (z_tc is components x samples)
X_tc_comp <- t(z_tc)  # samples x 8 subsets
pca_comp  <- prcomp(X_tc_comp, center = FALSE, scale. = FALSE)

# PC1 loadings (one per component subset)
load_tbl <- tibble(
  subset  = rownames(pca_comp$rotation),
  loading = as.numeric(pca_comp$rotation[, "PC1", drop = TRUE])
)

# Attach provenance (FluVax vs Flu2)
# `prov` has policy_csv + subset; if a subset appears in both, keep first (they should be identical in your pipeline)
prov2 <- prov %>%
  dplyr::mutate(
    policy_name = dplyr::case_when(
      stringr::str_detect(policy_csv, "FluVax") ~ "FluVax",
      stringr::str_detect(policy_csv, "Flu2")   ~ "Flu2",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::distinct(subset, policy_name)

load_tbl <- load_tbl %>%
  left_join(prov2, by = "subset") %>%
  dplyr::mutate(policy_name = dplyr::coalesce(policy_name, "Other"))

# Order by |loading|, same style as reference
load_tbl <- load_tbl %>%
  dplyr::mutate(abs_loading = abs(loading)) %>%
  dplyr::arrange(dplyr::desc(abs_loading)) %>%
  dplyr::mutate(subset_f = factor(subset, levels = rev(subset)))

# Save table used for plotting
readr::write_csv(load_tbl, file.path(out_dir, "pc1_loadings_COMBINED8_TC_PCA_table.csv"))

# Palette for policy source (simple + readable)
pal_src <- c(FluVax = "#7788DD", Flu2 = "#BF6A40", Other = "grey70")

p_load <- ggplot(load_tbl, aes(x = loading, y = subset_f, fill = policy_name)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_fill_manual(values = pal_src, drop = FALSE, name = "Source") +
  labs(
    title = "PC1 loadings (TC PCA on 8-subset z-scores)",
    subtitle = "PCA run on TC samples using the 8 component subsets (z-scored per subset in TC)",
    x = "PC1 loading (signed)",
    y = NULL
  ) +
  theme_classic(base_size = 8) +
  theme(
    plot.title.position = "plot",
    axis.text.y = element_text(size = 7)
  )

ggsave(file.path(out_dir, "pc1_loadings_COMBINED8_TC_PCA.pdf"),
       p_load, width = 8.5, height = 7.5, device = cairo_pdf)
ggsave(file.path(out_dir, "pc1_loadings_COMBINED8_TC_PCA.png"),
       p_load, width = 8.5, height = 7.5, dpi = 300)

message("Wrote PC1 loadings table + barplot for combined-8 TC PCA -> ", out_dir)

# =========================
# PC1 loadings barplot (recolor by LINEAGE using edited table)
# =========================
pal_lineage <- c(
  "Bcells"  = "#7788DD",
  "CD8Teff" = "#88CCEE",
  "CD4Teff" = "#DDCC77"
)

load_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/Figure_2/VAX_supervised_sig_TitreClock_T3_IgG/pc1_loadings_COMBINED8_TC_PCA_table.csv"

load_tbl2 <- readr::read_csv(load_fp, show_col_types = FALSE)

# hard requirements
need_cols <- c("subset", "loading", "lineage")
stopifnot(all(need_cols %in% names(load_tbl2)))

# order by |loading| (same as before)
load_tbl2 <- load_tbl2 %>%
  dplyr::mutate(
    lineage = as.character(lineage),
    abs_loading = abs(as.numeric(loading))
  ) %>%
  dplyr::arrange(dplyr::desc(abs_loading)) %>%
  dplyr::mutate(subset_f = factor(subset, levels = rev(subset)))

# optional: make lineage legend order stable
load_tbl2 <- load_tbl2 %>%
  dplyr::mutate(lineage = factor(lineage, levels = names(pal_lineage)))

p_load_lineage <- ggplot(load_tbl2, aes(x = loading, y = subset_f, fill = lineage)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  scale_fill_manual(values = pal_lineage, drop = FALSE, name = "Lineage") +
  labs(
    title = "PC1 loadings (TC PCA on 8-subset z-scores)",
    subtitle = "Bars colored by lineage",
    x = "PC1 loading (signed)",
    y = NULL
  ) +
  theme_classic(base_size = 8) +
  theme(
    plot.title.position = "plot",
    axis.text.y = element_text(size = 7)
  )

ggsave(file.path(out_dir, "pc1_loadings_COMBINED8_TC_PCA_lineage.pdf"),
       p_load_lineage, width = 8.5, height = 7.5, device = cairo_pdf)
ggsave(file.path(out_dir, "pc1_loadings_COMBINED8_TC_PCA_lineage.png"),
       p_load_lineage, width = 8.5, height = 7.5, dpi = 300)

message("Rewrote PC1 loadings barplot colored by lineage -> ", out_dir)

