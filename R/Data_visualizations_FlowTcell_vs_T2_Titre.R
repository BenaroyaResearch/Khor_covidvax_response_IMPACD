# ============================================================
# Flow T2-titre combined: 9 visualization styles
# Uses master table of T2 titre-associated antigen-specific B/T subsets
# and pulls pctParent from source Rdata (pctParent + design) for scatter panels.
# ============================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(ggplot2); library(stringr); library(scales); library(patchwork)
  library(ComplexHeatmap); library(circlize); library(grid)
})

# ---------------------------
# 0) CONFIG
# ---------------------------

# Output location (requested)
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/T2_titre_combined/Data_Visualizations"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Feature table: master list (uploaded version in this environment is /mnt/data/...)
# Prefer your local path; fallback to uploaded path if needed.
feature_table_fp_local <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/T2_titre_combined/T2_titre_antigen_specific_B_T_p_lt_005_master.csv"
feature_table_fp_fallback <- "/mnt/data/T2_titre_antigen_specific_B_T_p_lt_005_master.csv"
feature_table_fp <- if (file.exists(feature_table_fp_local)) feature_table_fp_local else feature_table_fp_fallback
stopifnot(file.exists(feature_table_fp))

# T2 titre CSV (sampleName, Group, log2_titre)
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"
stopifnot(file.exists(titre_csv))

# Rdata roots used to find <file>.Rdata
rdata_roots <- c(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow",
  "/Users/rgomez/Khor_covidvax_response_IMPACD/data_RG_2025_05/roots"
)

# Aesthetics (calm + consistent)
base_size <- 10
pal_tp <- c(T1 = "#4D4D4D", T2 = "#1F78B4", T3 = "#33A02C")  # timepoint colors
pal_dir <- c(pos = "#B2182B", neg = "#2166AC")              # sign only
pal_cell <- c(Bcell = "#00008B", Tcell = "#B8860B")         # lineage

pt_size   <- 2.6
pt_stroke <- 0.25
axis_lw   <- 0.25

# Significance threshold for FDR_screen
fdr_cut <- 0.05

# Helper for safe filenames
safe_fn <- function(x) str_replace_all(x, "[^A-Za-z0-9_\\-]+", "_")

# ---------------------------
# 1) LOAD INPUTS
# ---------------------------

F <- read_csv(feature_table_fp, show_col_types = FALSE) %>%
  mutate(
    file      = as.character(file),
    subset    = as.character(subset),
    timePoint = as.character(timePoint),
    cell_type = as.character(cell_type),
    slope_titre = as.numeric(slope_titre),
    se_titre    = as.numeric(se_titre),
    t_titre     = as.numeric(t_titre),
    p_titre     = as.numeric(p_titre),
    FDR_screen  = suppressWarnings(as.numeric(FDR_screen)),
    n_controls  = as.integer(n_controls)
  )

need_cols <- c("file","subset","timePoint","cell_type","slope_titre","se_titre","p_titre","FDR_screen","n_controls")
stopifnot(all(need_cols %in% names(F)))

# Keep only T1/T2/T3 rows (guard against any stray labels)
F <- F %>% filter(timePoint %in% c("T1","T2","T3"))

titre_tbl <- read_csv(titre_csv, show_col_types = FALSE) %>%
  transmute(
    sampleName = as.character(sampleName),
    Group      = as.character(Group),
    log2_titre = as.numeric(log2_titre),
    ALId       = as.character(ALId)
  )


tc_samples <- titre_tbl %>% filter(Group == "TC") %>% pull(sampleName) %>% unique()
ds_samples <- titre_tbl %>% filter(Group == "DS") %>% pull(sampleName) %>% unique()

# ---------------------------
# 2) COMMON DERIVED TABLES FOR EFFECT-PLOTS
# ---------------------------

# Effect table (one row = subset x timePoint)
E <- F %>%
  transmute(
    subset,
    timePoint,
    cell_type,
    slope = slope_titre,
    se    = se_titre,
    lo    = slope_titre - 1.96 * se_titre,
    hi    = slope_titre + 1.96 * se_titre,
    p     = p_titre,
    fdr   = FDR_screen,
    n     = n_controls,
    dir   = if_else(slope_titre >= 0, "pos", "neg"),
    sig   = if_else(is.finite(FDR_screen) & FDR_screen < fdr_cut, TRUE, FALSE)
  )

# A stable subset order: decreasing max |slope| across timepoints
ord <- E %>%
  group_by(subset) %>%
  summarize(max_abs = max(abs(slope), na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(max_abs)) %>%
  pull(subset)

E <- E %>% mutate(subset_f = factor(subset, levels = rev(ord)))

# Pivoted matrices for heatmaps
M_slope <- E %>%
  select(subset, timePoint, slope) %>%
  pivot_wider(names_from = timePoint, values_from = slope) %>%
  mutate(subset = factor(subset, levels = ord)) %>%
  arrange(subset)

M_fdr <- E %>%
  select(subset, timePoint, fdr) %>%
  pivot_wider(names_from = timePoint, values_from = fdr) %>%
  mutate(subset = factor(subset, levels = ord)) %>%
  arrange(subset)

# ---------------------------
# 3) SOURCE DATA EXTRACTION FOR SCATTER PANELS
# ---------------------------

find_rdata_path <- function(file_tag) {
  candidates <- file.path(rdata_roots, paste0(file_tag, ".Rdata"))
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) stop("No Rdata found for file tag: ", file_tag)
  hit[1]
}

load_rdata_safe <- function(file_tag) {
  path <- find_rdata_path(file_tag)
  e <- new.env(parent = emptyenv())
  nm <- load(path, envir = e)
  
  # helper: try to fetch obj_name from a named list object in env
  get_from_list_obj <- function(list_obj_name, obj_name) {
    if (!exists(list_obj_name, envir = e)) return(NULL)
    x <- get(list_obj_name, envir = e)
    if (!is.list(x)) return(NULL)
    if (!is.null(x[[obj_name]])) return(x[[obj_name]])
    NULL
  }
  
  # helper: scan any list objects in the Rdata for obj_name
  scan_any_list <- function(obj_name) {
    for (n in nm) {
      x <- get(n, envir = e)
      if (is.list(x) && !is.null(x[[obj_name]])) return(x[[obj_name]])
    }
    NULL
  }
  
  get_obj <- function(obj_name) {
    # 1) top-level
    if (exists(obj_name, envir = e)) return(get(obj_name, envir = e))
    
    # 2) common container: matrices
    if (exists("matrices", envir = e)) {
      m <- get("matrices", envir = e)
      if (is.list(m) && !is.null(m[[obj_name]])) return(m[[obj_name]])
    }
    
    # 3) your B-cell container
    hit <- get_from_list_obj("New_matrices_Bcells", obj_name)
    if (!is.null(hit)) return(hit)
    
    # 4) (optional) if you also have a T-cell analog somewhere
    hit <- get_from_list_obj("New_matrices_Tcells", obj_name)
    if (!is.null(hit)) return(hit)
    
    # 5) last resort: scan any list object in the file
    hit <- scan_any_list(obj_name)
    if (!is.null(hit)) return(hit)
    
    stop(
      "Missing object '", obj_name, "' in ", basename(path),
      ". Objects present: ", paste(nm, collapse = ", ")
    )
  }
  
  list(
    pctParent = get_obj("pctParent"),
    design    = get_obj("design")
  )
}


# Cache per file_tag (loads only once)
file_tags <- unique(F$file)
src_cache <- setNames(vector("list", length(file_tags)), file_tags)
for (ft in file_tags) {
  lst <- load_rdata_safe(ft)
  # **************** Diagnostic *************************************************************************
  # cat("\n============================\n")
  # cat("FILE TAG:", ft, "\n")
  # cat("design class:", paste(class(lst$design), collapse = ", "), "\n")
  # 
  # if (!is.data.frame(lst$design)) {
  #   cat("design is NOT a data.frame. str(design):\n")
  #   str(lst$design)
  #   stop("STOP: design is not a data.frame for file tag: ", ft)
  # }
  # 
  # cat("design columns:\n")
  # print(names(lst$design))
  # 
  # if (!("sampleName" %in% names(lst$design))) {
  #   stop("STOP: sampleName column NOT FOUND for file tag: ", ft)
  # }
  # 
  # if (!("timePoint" %in% names(lst$design))) {
  #   stop("STOP: timePoint column NOT FOUND for file tag: ", ft)
  # }
  # **************** End Diagnostic 2026 enero 14*************************************************************************
  des <- lst$design %>%
    mutate(timePoint = as.character(timePoint))
  
  if (ft == "Full_object_Bcells") {
    # This design uses ALId (matches pctParent colnames)
    des <- des %>% mutate(ALId = as.character(ALId))
  } else {
    # leave everything else unchanged (assumes sampleName exists in non-Bcell files)
    des <- des %>% mutate(sampleName = as.character(sampleName))
  }
  
  
  src_cache[[ft]] <- list(
    pct = lst$pctParent,
    des = des
  )
}

# Build long scatter DF for a chosen set of features (TC + DS optional)
# feat_row must include: file, subset, timePoint
get_scatter_df_one <- function(file_tag, subset_id, tp) {
  src <- src_cache[[file_tag]]
  pct <- src$pct
  des <- src$des
  
  if (file_tag == "Full_object_Bcells") {
    
    # ---- normalize pctParent: subset names are stored in a 'subset' column ----
    if (is.data.frame(pct) && "subset" %in% names(pct)) {
      rn <- as.character(pct$subset)
      pct <- pct %>%
        select(-subset)
      
      pct <- as.matrix(pct)
      rownames(pct) <- rn
      mode(pct) <- "numeric"
    }
    
    # guard: subset must now be in rownames
    if (!subset_id %in% rownames(pct)) return(tibble())
    
    # samples at this timepoint are ALId for this file
    tp_samples <- des %>%
      filter(timePoint == tp) %>%
      pull(ALId) %>%
      unique()
    
    tp_keep <- intersect(tp_samples, colnames(pct))
    if (length(tp_keep) == 0) return(tibble())
    
    vals <- as.numeric(pct[subset_id, tp_keep, drop = TRUE])
    
    tibble(
      ALId = tp_keep,
      freq = vals
    ) %>%
      left_join(titre_tbl, by = "ALId") %>%
      filter(is.finite(freq), is.finite(log2_titre)) %>%
      transmute(
        sampleName = ALId,
        Group,
        log2_titre,
        freq,
        subset = subset_id,
        timePoint = tp,
        file = file_tag
      )
    
  } else {
    
    # ---- unchanged behavior for all other files ----
    if (!subset_id %in% rownames(pct)) return(tibble())
    
    tp_samples <- des %>%
      filter(timePoint == tp) %>%
      pull(sampleName) %>%
      unique()
    
    tp_keep <- intersect(tp_samples, colnames(pct))
    if (length(tp_keep) == 0) return(tibble())
    
    vals <- as.numeric(pct[subset_id, tp_keep, drop = TRUE])
    
    tibble(
      sampleName = tp_keep,
      freq = vals
    ) %>%
      left_join(titre_tbl, by = "sampleName") %>%
      filter(is.finite(freq), is.finite(log2_titre)) %>%
      transmute(
        sampleName,
        Group,
        log2_titre,
        freq,
        subset = subset_id,
        timePoint = tp,
        file = file_tag
      )
  }
  
  
  # intersect with pctParent cols
  tp_keep <- intersect(tp_samples, colnames(pct))
  if (length(tp_keep) == 0) return(tibble())
  
  vals <- as.numeric(pct[subset_id, tp_keep, drop = TRUE])
  
  # tibble(
  #   sampleName = tp_keep,
  #   freq = vals
  # ) %>%
  #   left_join(titre_tbl, by = "sampleName") %>%
  #   filter(is.finite(freq), is.finite(log2_titre)) %>%
  #   transmute(
  #     sampleName,
  #     Group,
  #     log2_titre,
  #     freq,
  #     subset = subset_id,
  #     timePoint = tp,
  #     file = file_tag
  #   )
  
  if (file_tag == "Full_object_Bcells") {
    
    tibble(
      ALId = tp_keep,     # pctParent colnames are ALId for this file
      freq = vals
    ) %>%
      left_join(titre_tbl, by = "ALId") %>%   # titre CSV has ALId
      filter(is.finite(freq), is.finite(log2_titre)) %>%
      transmute(
        # keep a unified downstream name if you want (optional):
        sampleName = ALId,
        Group,
        log2_titre,
        freq,
        subset = subset_id,
        timePoint = tp,
        file = file_tag
      )
    
  } else {
    
    tibble(
      sampleName = tp_keep,
      freq = vals
    ) %>%
      left_join(titre_tbl, by = "sampleName") %>%
      filter(is.finite(freq), is.finite(log2_titre)) %>%
      transmute(
        sampleName,
        Group,
        log2_titre,
        freq,
        subset = subset_id,
        timePoint = tp,
        file = file_tag
      )
  }
  
}

# ---------------------------
# 4) PLOT TYPE 1: Correlation "fingerprint" heatmap (tile + sig dot)
# (Here: effect = slope_titre)
# ---------------------------
p1 <- E %>%
  mutate(timePoint = factor(timePoint, levels = c("T1","T2","T3"))) %>%
  ggplot(aes(x = timePoint, y = subset_f, fill = slope)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_point(data = ~ dplyr::filter(.x, sig),
             aes(x = timePoint, y = subset_f),
             shape = 21, size = 1.3, stroke = 0.2,
             fill = "black", color = "black", inherit.aes = FALSE) +
  scale_fill_gradient2(low = pal_dir["neg"], mid = "white", high = pal_dir["pos"], midpoint = 0,
                       name = "Slope\n(T2 titre)") +
  labs(
    title = "T2 titre-associated antigen-specific features across timepoints",
    x = NULL, y = NULL
  ) +
  theme_classic(base_size = base_size) +
  theme(
    axis.line = element_line(linewidth = axis_lw),
    legend.position = "right",
    axis.text.y = element_text(size = 7)
  )

ggsave(file.path(out_dir, "1_fingerprint_heatmap_slope.pdf"), p1, width = 7.8, height = 9.5, device = cairo_pdf)
ggsave(file.path(out_dir, "1_fingerprint_heatmap_slope.png"), p1, width = 7.8, height = 9.5, dpi = 300)

# ---------------------------
# 5) PLOT TYPE 2: Dot-heatmap (color = slope, size = -log10(FDR))
# ---------------------------
E2 <- E %>%
  mutate(
    timePoint = factor(timePoint, levels = c("T1","T2","T3")),
    size_sig = pmax(0, -log10(pmax(fdr, 1e-300)))  # avoid Inf
  )

p2 <- ggplot(E2, aes(x = timePoint, y = subset_f)) +
  geom_point(aes(size = size_sig, fill = slope),
             shape = 21, color = "black", stroke = 0.15, alpha = 0.95) +
  scale_fill_gradient2(low = pal_dir["neg"], mid = "white", high = pal_dir["pos"], midpoint = 0,
                       name = "Slope") +
  scale_size_continuous(range = c(0.5, 4.5), name = "-log10(FDR)") +
  labs(
    title = "Dot-heatmap: effect size and significance by timepoint",
    x = NULL, y = NULL
  ) +
  theme_classic(base_size = base_size) +
  theme(
    axis.line = element_line(linewidth = axis_lw),
    axis.text.y = element_text(size = 7)
  )

ggsave(file.path(out_dir, "2_dot_heatmap_slope_fdr.pdf"), p2, width = 8.2, height = 9.5, device = cairo_pdf)
ggsave(file.path(out_dir, "2_dot_heatmap_slope_fdr.png"), p2, width = 8.2, height = 9.5, dpi = 300)

# ---------------------------
# 6) PLOT TYPE 3: Forest-plot triptych (facet per timepoint)
# ---------------------------
p3 <- E %>%
  mutate(timePoint = factor(timePoint, levels = c("T1","T2","T3"))) %>%
  ggplot(aes(x = slope, y = subset_f)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55", linewidth = 0.25) +
  geom_pointrange(aes(xmin = lo, xmax = hi, fill = dir),
                  shape = 21, color = "black", stroke = 0.15,
                  linewidth = 0.35) +
  scale_fill_manual(values = pal_dir, name = "Direction") +
  facet_grid(. ~ timePoint, scales = "free_x") +
  labs(
    title = "Forest plots: T2 titre association by timepoint",
    x = "Slope (± 1.96 × SE)", y = NULL
  ) +
  theme_classic(base_size = base_size) +
  theme(
    axis.line = element_line(linewidth = axis_lw),
    axis.text.y = element_text(size = 7),
    legend.position = "none"
  )

ggsave(file.path(out_dir, "3_forest_triptych_slope_ci.pdf"), p3, width = 12.5, height = 9.5, device = cairo_pdf)
ggsave(file.path(out_dir, "3_forest_triptych_slope_ci.png"), p3, width = 12.5, height = 9.5, dpi = 300)

# ---------------------------
# 7) PLOT TYPE 4: Small multiples scatter for top hits (raw pctParent vs log2 T2 titre)
# ---------------------------

# choose top N rows by absolute t-stat (or abs slope if t missing)
top_n <- 6
top_rows <- F %>%
  mutate(rank_metric = ifelse(is.finite(t_titre), abs(t_titre), abs(slope_titre))) %>%
  arrange(desc(rank_metric)) %>%
  slice_head(n = top_n) %>%
  select(file, subset, timePoint, cell_type)

scatter_top <- pmap_dfr(top_rows, \(file, subset, timePoint, cell_type) {
  get_scatter_df_one(file, subset, timePoint) %>%
    mutate(cell_type = cell_type)
})

# ---- DIAGNOSTIC: why is patchwork getting 0 plots? ----------------------------------------------
cat("\n[DIAG] scatter_top rows:", nrow(scatter_top), "\n")
if (nrow(scatter_top) == 0) {
  cat("[DIAG] top_rows used:\n")
  print(top_rows)
  
  # per-feature return sizes
  diag_counts <- pmap_dfr(top_rows, \(file, subset, timePoint, cell_type) {
    d <- get_scatter_df_one(file, subset, timePoint)
    tibble(file = file, subset = subset, timePoint = timePoint,
           cell_type = cell_type, n_rows = nrow(d))
  })
  cat("[DIAG] rows returned by get_scatter_df_one per top feature:\n")
  print(diag_counts)
}

# ---- End DIAGNOSTIC: why is patchwork getting 0 plots? ----------------------------------------------
plot_scatter_one <- function(d) {
  # label: last segment only, but keep timepoint visible
  lab <- paste0(d$timePoint[1], "  |  ", d$cell_type[1], "\n", d$subset[1])
  ggplot(d, aes(x = log2_titre, y = freq)) +
    geom_point(aes(fill = Group), shape = 21, size = pt_size, stroke = pt_stroke, color = "black") +
    geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey75", alpha = 0.30, linewidth = 0.35) +
    scale_fill_manual(values = c(TC = "#0533ff", DS = "#ff2600")) +
    labs(title = lab, x = "log2 T2 titre", y = "pctParent") +
    theme_classic(base_size = base_size) +
    theme(legend.position = "none",
          axis.line = element_line(linewidth = axis_lw),
          plot.title = element_text(size = 9))
}

p4_list <- split(scatter_top, interaction(scatter_top$subset, scatter_top$timePoint, drop = TRUE)) %>%
  purrr::map(plot_scatter_one)

p4 <- wrap_plots(p4_list, ncol = 3) +
  plot_annotation(title = paste0("Top ", top_n, " features: pctParent vs log2 T2 titre (timepoint-specific)"))

ggsave(file.path(out_dir, "4_small_multiples_top_hits_scatter.pdf"), p4, width = 12.8, height = 7.8, device = cairo_pdf)
ggsave(file.path(out_dir, "4_small_multiples_top_hits_scatter.png"), p4, width = 12.8, height = 7.8, dpi = 300)

# ---------------------------
# 8) PLOT TYPE 5: Lollipop per timepoint (slope)
# ---------------------------
# Keep labels minimal: label only top K per timepoint by |slope|
label_k <- 8
E_lolli <- E %>%
  group_by(timePoint) %>%
  mutate(rank = rank(-abs(slope), ties.method = "first"),
         label = if_else(rank <= label_k, as.character(subset), NA_character_)) %>%
  ungroup() %>%
  mutate(timePoint = factor(timePoint, levels = c("T1","T2","T3")))

p5 <- ggplot(E_lolli, aes(y = subset_f, x = slope)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55", linewidth = 0.25) +
  geom_segment(aes(x = 0, xend = slope, yend = subset_f), color = "grey40", linewidth = 0.35) +
  geom_point(aes(fill = dir), shape = 21, size = 2.2, stroke = 0.15, color = "black") +
  facet_grid(. ~ timePoint, scales = "free_x") +
  scale_fill_manual(values = pal_dir) +
  labs(title = "Lollipop plots: effect sizes by timepoint", x = "Slope (T2 titre)", y = NULL) +
  theme_classic(base_size = base_size) +
  theme(axis.line = element_line(linewidth = axis_lw),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none")

# Optional companion labeled view (top K only)
p5_labels <- ggplot(E_lolli %>% filter(!is.na(label)), aes(y = reorder(label, slope), x = slope)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55", linewidth = 0.25) +
  geom_segment(aes(x = 0, xend = slope, yend = reorder(label, slope)), color = "grey40", linewidth = 0.35) +
  geom_point(aes(fill = dir), shape = 21, size = 2.4, stroke = 0.15, color = "black") +
  facet_grid(. ~ timePoint, scales = "free_y") +
  scale_fill_manual(values = pal_dir) +
  labs(title = paste0("Top ", label_k, " per timepoint (labeled)"), x = "Slope (T2 titre)", y = NULL) +
  theme_classic(base_size = base_size) +
  theme(axis.line = element_line(linewidth = axis_lw),
        legend.position = "none",
        axis.text.y = element_text(size = 7))

ggsave(file.path(out_dir, "5_lollipop_all_features_unlabeled.pdf"), p5, width = 12.5, height = 9.2, device = cairo_pdf)
ggsave(file.path(out_dir, "5b_lollipop_topK_labeled.pdf"), p5_labels, width = 12.5, height = 6.2, device = cairo_pdf)

# ---------------------------
# 9) PLOT TYPE 6: All-timepoints-in-one scatter (facet by subset; color = timePoint)
# (Use a modest subset count: top M by max |slope|)
# ---------------------------
facet_m <- 12
top_subsets_m <- E %>%
  group_by(subset) %>%
  summarize(max_abs = max(abs(slope), na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(max_abs)) %>%
  slice_head(n = facet_m) %>%
  pull(subset)

rows_m <- F %>% filter(subset %in% top_subsets_m) %>% select(file, subset, timePoint, cell_type) %>% distinct()

scatter_m <- pmap_dfr(rows_m, \(file, subset, timePoint, cell_type) {
  get_scatter_df_one(file, subset, timePoint) %>% mutate(cell_type = cell_type)
})

p6 <- ggplot(scatter_m, aes(x = log2_titre, y = freq)) +
  geom_point(aes(color = timePoint, fill = Group),
             shape = 21, size = 1.9, stroke = 0.2, alpha = 0.95) +
  scale_color_manual(values = pal_tp) +
  scale_fill_manual(values = c(TC = "#0533ff", DS = "#ff2600")) +
  facet_wrap(~ subset, scales = "free_y", ncol = 4) +
  labs(title = paste0("All-timepoints overlay (top ", facet_m, " subsets)"),
       x = "log2 T2 titre", y = "pctParent") +
  theme_classic(base_size = base_size) +
  theme(axis.line = element_line(linewidth = axis_lw),
        legend.position = "bottom",
        strip.text = element_text(size = 6))

ggsave(file.path(out_dir, "6_all_timepoints_overlay_facets_topM.pdf"), p6, width = 12.8, height = 8.8, device = cairo_pdf)
ggsave(file.path(out_dir, "6_all_timepoints_overlay_facets_topM.png"), p6, width = 12.8, height = 8.8, dpi = 300)

# ---------------------------
# 10) PLOT TYPE 7: Consistency plot (T1 vs T3 slope; point = subset)
# ---------------------------
C13 <- E %>%
  select(subset, timePoint, slope, sig) %>%
  filter(timePoint %in% c("T1","T3")) %>%
  pivot_wider(names_from = timePoint, values_from = c(slope, sig))

C13 <- C13 %>%
  filter(is.finite(slope_T1), is.finite(slope_T3)) %>%
  mutate(sig_class = case_when(
    sig_T1 & sig_T3 ~ "Both",
    sig_T1 & !sig_T3 ~ "T1 only",
    !sig_T1 & sig_T3 ~ "T3 only",
    TRUE ~ "Neither"
  ))

sig_pal <- c("Both" = "black", "T1 only" = "#1F78B4", "T3 only" = "#33A02C", "Neither" = "grey70")

p7 <- ggplot(C13, aes(x = slope_T1, y = slope_T3)) +
  geom_hline(yintercept = 0, color = "grey60", linewidth = 0.25) +
  geom_vline(xintercept = 0, color = "grey60", linewidth = 0.25) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey50", linewidth = 0.3) +
  geom_point(aes(color = sig_class), size = 2.2, alpha = 0.95) +
  scale_color_manual(values = sig_pal) +
  labs(title = "Consistency of association: T1 slope vs T3 slope",
       x = "Slope at T1 (T2 titre)", y = "Slope at T3 (T2 titre)", color = NULL) +
  theme_classic(base_size = base_size) +
  theme(axis.line = element_line(linewidth = axis_lw),
        legend.position = "bottom")

ggsave(file.path(out_dir, "7_consistency_T1_vs_T3_slopes.pdf"), p7, width = 6.2, height = 5.6, device = cairo_pdf)
ggsave(file.path(out_dir, "7_consistency_T1_vs_T3_slopes.png"), p7, width = 6.2, height = 5.6, dpi = 300)

# ---------------------------
# 11) PLOT TYPE 8: Slopegraph (subset lines across T1->T3)
# Highlight top N by max |slope|; de-emphasize the rest
# ---------------------------
highlight_n <- 12
hi_subsets <- E %>%
  group_by(subset) %>%
  summarize(max_abs = max(abs(slope), na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(max_abs)) %>%
  slice_head(n = highlight_n) %>%
  pull(subset)

E_sg <- E %>%
  mutate(
    timePoint = factor(timePoint, levels = c("T1","T2","T3")),
    is_hi = subset %in% hi_subsets
  )

p8 <- ggplot() +
  geom_line(data = E_sg %>% filter(!is_hi),
            aes(x = timePoint, y = slope, group = subset),
            color = "grey80", linewidth = 0.35) +
  geom_point(data = E_sg %>% filter(!is_hi),
             aes(x = timePoint, y = slope),
             color = "grey80", size = 0.9) +
  geom_line(data = E_sg %>% filter(is_hi),
            aes(x = timePoint, y = slope, group = subset, color = cell_type),
            linewidth = 0.6, alpha = 0.95) +
  geom_point(data = E_sg %>% filter(is_hi),
             aes(x = timePoint, y = slope, color = cell_type),
             size = 1.6, alpha = 0.95) +
  scale_color_manual(values = pal_cell) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey55", linewidth = 0.25) +
  labs(title = paste0("Slopegraph: association across timepoints (highlight top ", highlight_n, ")"),
       x = NULL, y = "Slope (T2 titre)", color = "Cell type") +
  theme_classic(base_size = base_size) +
  theme(axis.line = element_line(linewidth = axis_lw),
        legend.position = "bottom")

ggsave(file.path(out_dir, "8_slopegraph_highlightTopN.pdf"), p8, width = 7.8, height = 5.6, device = cairo_pdf)
ggsave(file.path(out_dir, "8_slopegraph_highlightTopN.png"), p8, width = 7.8, height = 5.6, dpi = 300)

# ---------------------------
# 12) PLOT TYPE 9: Clustered heatmap with module labels (ComplexHeatmap)
# Rows: subsets, Cols: timePoint, Values: slope
# Row annotation: cell_type
# ---------------------------

# Build slope matrix with rows in ord and columns T1/T2/T3
mat <- E %>%
  select(subset, timePoint, slope) %>%
  pivot_wider(names_from = timePoint, values_from = slope) %>%
  filter(subset %in% ord) %>%
  mutate(subset = factor(subset, levels = ord)) %>%
  arrange(subset) %>%
  select(-subset) %>%
  as.matrix()

rownames(mat) <- ord
# enforce col order
mat <- mat[, c("T1","T2","T3"), drop = FALSE]

# cell_type per subset (take the first non-NA; should be stable)
row_meta <- F %>%
  select(subset, cell_type) %>%
  distinct() %>%
  filter(subset %in% ord) %>%
  group_by(subset) %>%
  summarize(cell_type = dplyr::first(na.omit(cell_type)), .groups = "drop") %>%
  right_join(tibble(subset = ord), by = "subset") %>%
  mutate(cell_type = if_else(is.na(cell_type), "Unknown", cell_type)) %>%
  mutate(cell_type = factor(cell_type, levels = c("Bcell","Tcell","Unknown")))

ra <- rowAnnotation(
  cell_type = row_meta$cell_type,
  col = list(cell_type = c(pal_cell, Unknown = "grey60")),
  show_annotation_name = TRUE,
  annotation_name_side = "top"
)
### *********************** HEATMAP DIAGNOSTIC**********************************************************************
cat("\n[DIAG] Heatmap matrix dims:", nrow(mat), "x", ncol(mat), "\n")
cat("[DIAG] Non-finite counts:", sum(!is.finite(mat)), "\n")

if (any(!is.finite(mat))) {
  bad_rows <- which(apply(mat, 1, function(x) any(!is.finite(x))))
  cat("[DIAG] Rows with any non-finite values:", length(bad_rows), "\n")
  cat("[DIAG] First 20 offending rownames:\n")
  print(head(rownames(mat)[bad_rows], 20))
  
  # show the actual row values for the first offender
  cat("[DIAG] First offending row values:\n")
  print(mat[bad_rows[1], , drop = TRUE])
}
### *********************** END DIAGNOSTIC**********************************************************************
# color function (centered at 0)
lim <- max(abs(mat), na.rm = TRUE)
col_fun <- circlize::colorRamp2(c(-lim, 0, lim), c(pal_dir["neg"], "white", pal_dir["pos"]))

pdf(file.path(out_dir, "9_clustered_heatmap_modules.pdf"), width = 6.4, height = 9.2)
ht <- Heatmap(
  mat,
  name = "Slope",
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  row_names_gp = gpar(fontsize = 6),
  column_names_gp = gpar(fontsize = 10),
  left_annotation = ra,
  row_title = NULL,
  column_title = "Timepoint of immune measurement (all predicting T2 titre)",
  heatmap_legend_param = list(title_gp = gpar(fontsize = 9), labels_gp = gpar(fontsize = 8))
)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

message("Done: wrote 9 visualization styles to: ", out_dir)
