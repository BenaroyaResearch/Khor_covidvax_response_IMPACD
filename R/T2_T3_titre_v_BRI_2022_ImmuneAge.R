# ============================================================
# Unfiltered_6_cluster_STM: ImmuneAge (ControlAge) vs Ab titre
# Timepoints: T2 and T3 (separate analyses + outputs)
# Join key: khorLabId
# Models (within Group): log2_titre ~ ControlAge
# Reports: R^2, slope p-value, RMSE (per group) + plots + tables
# ============================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(ggplot2); library(broom)
})

# -------------------- INPUTS --------------------
# Cluster-6 immune-age predictions (T1 clock outputs)
cl6_tc_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/supervised_signatures/Unfiltered_6_cluster_STM/Clock/PCA/controls_PC1_Age_ControlAge_DiffAge.csv"
cl6_ds_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/supervised_signatures/Unfiltered_6_cluster_STM/Clock/PCA/ds_PC1_Age_ControlAge_DiffAge.csv"

# Design mapping to get khorLabId + Group (authoritative sample annotation)
cleaned_rdata <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/supervised_signatures_MASTER_CLEANED.Rdata"

# T2 titres (DESIGN table chosen)
t2_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T2_titre_linearRegression/CHECK_T2_titre_mapping_Chronological_model.csv"

# T3 titres table (already log2 and has khorLabId)
t3_fp <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/T3_titre_linearRegression/log2titre_age_predAge_sampleName_korLabId.csv"

# Outputs
out_dir_t2 <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/supervised_signatures/Unfiltered_6_cluster_STM/ImmuneAgevT2"
out_dir_t3 <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/supervised_signatures/Unfiltered_6_cluster_STM/ImmuneAgevT3"
dir.create(out_dir_t2, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir_t3, recursive = TRUE, showWarnings = FALSE)

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# ============================================================
# HOUSE STYLE: Correlation + Box aesthetics (09 ENERO 2026)
# (Paste once, near your helpers; then used by plots below)
# ============================================================

# ---- Correlation house style ----
base_size <- 8
pal_group <- c(TC = "#0533ff", DS = "#ff2600")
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
    axis.ticks = element_line(linewidth = axis_lw, color = "black")
  )

corr_ggsave <- list(
  width  = 5.5,
  height = 4.5,
  device = cairo_pdf
)

# ---- Box house style knobs (from your template) ----
box_axis_lw <- 0.125
box_dodge_w <- 0.70
box_box_w   <- 0.50
box_jitter_w <- box_box_w
box_inset   <- 0.04

# -------------------- HELPERS --------------------
scalar_num <- function(x) suppressWarnings(as.numeric(x[1]))

fmt_num <- function(x, digits = 2) {
  v <- scalar_num(x)
  if (is.na(v)) return("NA")
  sprintf(paste0("%.", digits, "f"), v)
}

fmt_pval <- function(x) {
  v <- scalar_num(x)
  if (is.na(v)) return("NA")
  v <- max(0, min(1, v))
  if (v < 1e-4) return(formatC(v, format = "e", digits = 2))
  sprintf("%.3f", v)
}

# vector-safe p-value formatter (DO NOT scalarize)
fmt_p_vec <- function(p) {
  vapply(p, function(v) {
    v <- suppressWarnings(as.numeric(v))
    if (!is.finite(v)) return("NA")
    v <- max(0, min(1, v))
    if (v < 1e-4) return(formatC(v, format="e", digits=2))
    sprintf("%.3f", v)
  }, character(1))
}

rmse_fun <- function(resid) sqrt(mean(resid^2, na.rm = TRUE))

# Fit within each group: log2_titre ~ ControlAge
fit_lm_by_group <- function(df, xvar, model_label) {
  df %>%
    filter(Group %in% c("TC","DS")) %>%
    group_by(Group) %>%
    group_modify(~{
      d <- .x %>% filter(is.finite(.data[[xvar]]), is.finite(log2_titre))
      n <- nrow(d)
      if (n < 3) {
        return(tibble(
          n = n, model = model_label, xvar = xvar,
          r2 = NA_real_, adj_r2 = NA_real_, rmse = NA_real_,
          intercept = NA_real_, intercept_p = NA_real_,
          slope = NA_real_, slope_p = NA_real_
        ))
      }
      fit <- lm(reformulate(xvar, response = "log2_titre"), data = d)
      gl  <- broom::glance(fit)
      td  <- broom::tidy(fit)
      b0  <- td %>% filter(term == "(Intercept)")
      b1  <- td %>% filter(term == xvar)
      res <- residuals(fit)
      
      tibble(
        n = n, model = model_label, xvar = xvar,
        r2 = gl$r.squared, adj_r2 = gl$adj.r.squared,
        rmse = rmse_fun(res),
        intercept = b0$estimate, intercept_p = b0$p.value,
        slope     = b1$estimate, slope_p     = b1$p.value
      )
    }) %>%
    ungroup()
}

subtitle_from_stats <- function(stats_tab) {
  tc <- stats_tab %>% filter(Group == "TC")
  ds <- stats_tab %>% filter(Group == "DS")
  
  sprintf(
    "Within-group LM: log2_titre ~ ControlAge | TC: R^2=%s, RMSE=%s, p(slope)=%s    DS: R^2=%s, RMSE=%s, p(slope)=%s",
    fmt_num(tc$r2), fmt_num(tc$rmse), fmt_pval(tc$slope_p),
    fmt_num(ds$r2), fmt_num(ds$rmse), fmt_pval(ds$slope_p)
  )
}


plot_scatter <- function(df, stats_tab, title_txt, out_dir, stem) {
  
  # pooled axis limits across both groups (same limits for TC + DS plots)
  pool <- df %>% dplyr::filter(Group %in% c("TC","DS"),
                               is.finite(ControlAge), is.finite(log2_titre))
  if (nrow(pool) < 3) stop("plot_scatter: not enough finite rows to plot.")
  
  x_rng <- range(pool$ControlAge, na.rm = TRUE)
  y_rng <- range(pool$log2_titre, na.rm = TRUE)
  x_pad <- 0.04 * diff(x_rng)
  #y_pad <- 0.06 * diff(y_rng)
  y_pad <- 0.25 * diff(y_rng)
  
  x_lim <- c(x_rng[1] - x_pad, x_rng[2] + x_pad)
  y_lim <- c(y_rng[1] - y_pad, y_rng[2] + y_pad)
  
  # annotation helper: top-left inside the plotting window
  annot_xy <- function(x_lim, y_lim) {
    tibble(
      x_annot = x_lim[1] + 0.02 * diff(x_lim),
      y_annot = y_lim[2] - 0.02 * diff(y_lim)
    )
  }
  xy <- annot_xy(x_lim, y_lim)
  
  
  
  ann_tab <- stats_tab %>%
    dplyr::mutate(
      r2_lab   = dplyr::if_else(is.finite(r2),   sprintf("%.2f", r2),   "NA"),
      rmse_lab = dplyr::if_else(is.finite(rmse), sprintf("%.2f", rmse), "NA"),
      p_lab    = fmt_p_vec(slope_p),
      label = paste0(
        "n=", n,
        "\nLM R^2=", r2_lab, ", RMSE=", rmse_lab,
        "\np(slope)=", p_lab
      )
    ) %>%
    dplyr::select(Group, label)
  
  
  build_one <- function(group_label) {
    d_one <- df %>% dplyr::filter(Group == group_label,
                                  is.finite(ControlAge), is.finite(log2_titre))
    if (nrow(d_one) < 3) return(NULL)
    
    lab <- ann_tab %>% dplyr::filter(Group == group_label) %>% dplyr::pull(label)
    if (length(lab) == 0) lab <- "NA"
    
    ggplot(d_one, aes(x = ControlAge, y = log2_titre)) +
      corr_geom_point(pt_size = 6, group_label = group_label) +
      corr_geom_smooth +
      coord_cartesian(xlim = x_lim, ylim = y_lim) +
      labs(
        title = paste0(title_txt, " (", group_label, ")"),
        x = "Immune age (ControlAge; years)",
        y = "Ab titre (log2)"
      ) +
      corr_annotate_text(xy$x_annot, xy$y_annot, lab) +
      corr_theme
  }
  
  p_tc <- build_one("TC")
  p_ds <- build_one("DS")
  
  if (!is.null(p_tc)) {
    out_tc <- file.path(out_dir, paste0(stem, "_TC.pdf"))
    do.call(ggsave, c(list(filename = out_tc, plot = p_tc), corr_ggsave))
  }
  if (!is.null(p_ds)) {
    out_ds <- file.path(out_dir, paste0(stem, "_DS.pdf"))
    do.call(ggsave, c(list(filename = out_ds, plot = p_ds), corr_ggsave))
  }
}

# -------------------- LOAD DESIGN (khorLabId mapping) --------------------
e <- new.env(parent = emptyenv())
load(cleaned_rdata, envir = e)
if (!exists("design_good", envir = e, inherits = FALSE)) stop("design_good not found in CLEANED Rdata: ", cleaned_rdata)

design <- get("design_good", envir = e) %>%
  mutate(across(where(is.character), trimws)) %>%
  transmute(
    sampleName = as.character(sampleName),
    khorLabId  = as.character(khorLabId),
    patientType = as.character(patientType),
    Group = case_when(
      patientType == "Control" ~ "TC",
      patientType == "Down Syndrome" ~ "DS",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Group), !is.na(khorLabId), !is.na(sampleName)) %>%
  distinct()

# -------------------- LOAD CLUSTER-6 PREDICTED IMMUNE AGE --------------------
read_pred <- function(fp, group_label) {
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(across(where(is.character), trimws)) %>%
    select(sampleName, Age, ControlAge) %>%
    mutate(Group = group_label)
}

pred_tc <- read_pred(cl6_tc_fp, "TC")
pred_ds <- read_pred(cl6_ds_fp, "DS")
pred_all <- bind_rows(pred_tc, pred_ds) %>%
  left_join(design, by = c("sampleName","Group")) %>%
  filter(!is.na(khorLabId)) %>%
  distinct(sampleName, Group, Age, ControlAge, khorLabId)

# sanity: khorLabId should map to exactly one ControlAge per group
dup_pred <- pred_all %>% count(Group, khorLabId) %>% filter(n > 1)
if (nrow(dup_pred) > 0) {
  stop("Multiple predicted-immune-age rows for the same khorLabId within a group. First few:\n",
       paste0(apply(head(dup_pred, 10), 1, paste, collapse=" | "), collapse="\n"))
}

# participant-level immune age lookup (by khorLabId + Group)
pred_by_khor <- pred_all %>% select(khorLabId, Group, ControlAge)

# ============================================================
# ANALYSIS 1: Cluster-6 ImmuneAge predicts T2 log2 titre
# ============================================================
t2_raw <- read_csv(t2_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws))

# derive Group safely
if ("Group" %in% names(t2_raw)) {
  t2_raw <- t2_raw %>% mutate(Group = as.character(Group))
} else if ("group" %in% names(t2_raw)) {
  t2_raw <- t2_raw %>% mutate(Group = as.character(.data[["group"]]))
} else if ("patientType" %in% names(t2_raw)) {
  t2_raw <- t2_raw %>%
    mutate(
      Group = case_when(
        patientType == "Control" ~ "TC",
        patientType == "Down Syndrome" ~ "DS",
        TRUE ~ NA_character_
      )
    )
} else if ("patient_type" %in% names(t2_raw)) {
  t2_raw <- t2_raw %>%
    mutate(
      Group = case_when(
        .data[["patient_type"]] == "Control" ~ "TC",
        .data[["patient_type"]] == "Down Syndrome" ~ "DS",
        TRUE ~ NA_character_
      )
    )
} else {
  stop("T2 table has no Group/group/patientType column. Columns are: ",
       paste(names(t2_raw), collapse = ", "))
}

t2 <- t2_raw %>%
  transmute(
    Group = as.character(Group),
    sampleName = if ("sampleName" %in% names(t2_raw)) as.character(sampleName) else NA_character_,
    khorLabId = as.character(khorLabId),
    log2_titre = suppressWarnings(as.numeric(log2_titre))
  ) %>%
  filter(Group %in% c("TC","DS"), !is.na(khorLabId), is.finite(log2_titre)) %>%
  distinct()


# sanity: one T2 titre per khorLabId per group
dup_t2 <- t2 %>% count(Group, khorLabId) %>% filter(n > 1)
if (nrow(dup_t2) > 0) {
  stop("Multiple T2 titre rows for the same khorLabId within a group. First few:\n",
       paste0(apply(head(dup_t2, 10), 1, paste, collapse=" | "), collapse="\n"))
}

df_t2 <- pred_by_khor %>%
  left_join(t2, by = c("khorLabId","Group")) %>%
  filter(is.finite(ControlAge), is.finite(log2_titre))

# export joined analysis dataset
write_csv(df_t2, file.path(out_dir_t2, "DATA_cluster6_ControlAge_joined_to_T2_log2titre.csv"))

# fit + export stats
stats_t2 <- fit_lm_by_group(df_t2, xvar = "ControlAge", model_label = "T2: log2_titre ~ ControlAge (within Group)")
write_csv(stats_t2, file.path(out_dir_t2, "STATS_cluster6_ControlAge_vs_T2_log2titre_byGroup.csv"))

# plot
plot_scatter(
  df = df_t2,
  stats_tab = stats_t2,
  title_txt = "Unfiltered_6_cluster_STM: Immune age (ControlAge) vs T2 Ab titre (log2)",
  out_dir = out_dir_t2,
  stem = "PLOT_cluster6_ControlAge_vs_T2_log2titre"
)

message("T2 analysis complete -> ", out_dir_t2)

# ============================================================
# ANALYSIS 2: Cluster-6 ImmuneAge predicts T3 log2 titre
# ============================================================
t3_raw <- read_csv(t3_fp, show_col_types = FALSE) %>%
  mutate(across(where(is.character), trimws))

# derive Group safely
if ("Group" %in% names(t3_raw)) {
  t3_raw <- t3_raw %>% mutate(Group = as.character(Group))
} else if ("group" %in% names(t3_raw)) {
  t3_raw <- t3_raw %>% mutate(Group = as.character(.data[["group"]]))
} else if ("patientType" %in% names(t3_raw)) {
  t3_raw <- t3_raw %>%
    mutate(
      Group = case_when(
        patientType == "Control" ~ "TC",
        patientType == "Down Syndrome" ~ "DS",
        TRUE ~ NA_character_
      )
    )
} else if ("patient_type" %in% names(t3_raw)) {
  t3_raw <- t3_raw %>%
    mutate(
      Group = case_when(
        .data[["patient_type"]] == "Control" ~ "TC",
        .data[["patient_type"]] == "Down Syndrome" ~ "DS",
        TRUE ~ NA_character_
      )
    )
} else {
  stop("T3 table has no Group/group/patientType column. Columns are: ",
       paste(names(t3_raw), collapse = ", "))
}

t3 <- t3_raw %>%
  transmute(
    Group = as.character(Group),
    khorLabId = as.character(khorLabId),
    log2_titre = suppressWarnings(as.numeric(log2_titre))
  ) %>%
  filter(Group %in% c("TC","DS"), !is.na(khorLabId), is.finite(log2_titre)) %>%
  distinct()


# sanity: one T3 titre per khorLabId per group
dup_t3 <- t3 %>% count(Group, khorLabId) %>% filter(n > 1)
if (nrow(dup_t3) > 0) {
  stop("Multiple T3 titre rows for the same khorLabId within a group. First few:\n",
       paste0(apply(head(dup_t3, 10), 1, paste, collapse=" | "), collapse="\n"))
}

df_t3 <- pred_by_khor %>%
  left_join(t3, by = c("khorLabId","Group")) %>%
  filter(is.finite(ControlAge), is.finite(log2_titre))

# export joined analysis dataset
write_csv(df_t3, file.path(out_dir_t3, "DATA_cluster6_ControlAge_joined_to_T3_log2titre.csv"))

# fit + export stats
stats_t3 <- fit_lm_by_group(df_t3, xvar = "ControlAge", model_label = "T3: log2_titre ~ ControlAge (within Group)")
write_csv(stats_t3, file.path(out_dir_t3, "STATS_cluster6_ControlAge_vs_T3_log2titre_byGroup.csv"))

# plot
plot_scatter(
  df = df_t3,
  stats_tab = stats_t3,
  title_txt = "Unfiltered_6_cluster_STM: Immune age (ControlAge) vs T3 Ab titre (log2)",
  out_dir = out_dir_t3,
  stem = "PLOT_cluster6_ControlAge_vs_T3_log2titre"
)

message("T3 analysis complete -> ", out_dir_t3)

# -------------------- MODEL STATEMENT (printed to console) --------------------
cat("\nMODELS USED (per timepoint, per group):\n")
cat("  log2_titre ~ ControlAge\n")
cat("Metrics reported per group: R^2, slope p-value, RMSE (training RMSE).\n\n")


# ============================================================
# APPEND-ONLY: Residual boxplots (refit TC + DS separately)
# Model within each group: log2_titre ~ ControlAge
# Outputs: 1 residual boxplot for T2, 1 for T3 + tables
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(readr); library(broom)
})

# ---- hard checks so this snippet fails loudly (no silent assumptions) ----
need_objs <- c("df_t2","df_t3","out_dir_t2","out_dir_t3")
missing <- need_objs[!vapply(need_objs, exists, logical(1), inherits = TRUE)]
if (length(missing) > 0) stop("Missing required objects for residual snippet: ", paste(missing, collapse = ", "))

if (!exists("pal_grp", inherits = TRUE)) pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# ---- helper: fit within group and return residuals + stats ----
make_residual_boxplot <- function(df_in, out_dir, tp_label) {
  
  req <- c("Group","ControlAge","log2_titre")
  miss_cols <- setdiff(req, names(df_in))
  if (length(miss_cols) > 0) stop(tp_label, ": df is missing required columns: ", paste(miss_cols, collapse = ", "))
  
  df0 <- df_in %>%
    mutate(
      Group = as.character(Group),
      ControlAge = suppressWarnings(as.numeric(ControlAge)),
      log2_titre = suppressWarnings(as.numeric(log2_titre))
    ) %>%
    filter(Group %in% c("TC","DS"),
           is.finite(ControlAge),
           is.finite(log2_titre))
  
  if (nrow(df0) < 3) stop(tp_label, ": not enough rows after filtering to fit models.")
  
  fit_one_group <- function(d) {
    g <- unique(d$Group)
    if (length(g) != 1) stop("Internal error: fit_one_group got mixed groups.")
    if (nrow(d) < 3) {
      return(list(
        stats = tibble(Group = g, n = nrow(d), r2 = NA_real_, rmse = NA_real_,
                       slope = NA_real_, slope_p = NA_real_, intercept = NA_real_),
        resid = d %>% mutate(fitted = NA_real_, residual = NA_real_)
      ))
    }
    fit <- lm(log2_titre ~ ControlAge, data = d)
    gl  <- broom::glance(fit)
    td  <- broom::tidy(fit)
    
    slope_row <- td %>% filter(term == "ControlAge")
    int_row   <- td %>% filter(term == "(Intercept)")
    
    fitted <- as.numeric(predict(fit, newdata = d))
    resid  <- d$log2_titre - fitted
    rmse   <- sqrt(mean(resid^2, na.rm = TRUE))
    
    stats <- tibble(
      Group = g,
      n = nrow(d),
      r2 = gl$r.squared,
      rmse = rmse,
      slope = slope_row$estimate,
      slope_p = slope_row$p.value,
      intercept = int_row$estimate
    )
    
    list(
      stats = stats,
      resid = d %>% mutate(fitted = fitted, residual = resid)
    )
  }
  
  out_TC <- fit_one_group(df0 %>% filter(Group == "TC"))
  out_DS <- fit_one_group(df0 %>% filter(Group == "DS"))
  
  stats_tab <- bind_rows(out_TC$stats, out_DS$stats)
  resid_tab <- bind_rows(out_TC$resid, out_DS$resid)
  resid_tab <- resid_tab %>% dplyr::mutate(Group = factor(Group, levels = c("TC","DS")))
  
  # ---- write tables ----
  write_csv(stats_tab, file.path(out_dir, paste0("STATS_", tp_label, "_withinGroup_log2titre_vs_ControlAge.csv")))
  write_csv(resid_tab, file.path(out_dir, paste0("RESIDUALS_", tp_label, "_perSubject_withinGroup.csv")))
  
  # ---- plot subtitle (R2, RMSE, p for each group) ----
  fmt_num <- function(x, dig=2) ifelse(is.finite(x), sprintf(paste0("%.",dig,"f"), x), "NA")
  fmt_p   <- function(p) {
    if (!is.finite(p)) return("NA")
    if (p < 1e-4) return(formatC(p, format="e", digits=2))
    sprintf("%.3f", p)
  }
  
  tc <- stats_tab %>% filter(Group == "TC")
  ds <- stats_tab %>% filter(Group == "DS")
  
  subt <- paste0(
    "Within-group LM: log2_titre ~ ControlAge | ",
    "TC: R^2=", fmt_num(tc$r2), ", RMSE=", fmt_num(tc$rmse), ", p=", fmt_p(tc$slope_p),
    "    ",
    "DS: R^2=", fmt_num(ds$r2), ", RMSE=", fmt_num(ds$rmse), ", p=", fmt_p(ds$slope_p)
  )
  
  
  # ============================================================
  
  # ---- common palette ----
  pal <- pal_group  # TC/DS
  
  # ------------------------
  # A) GROUP-on-x version
  # ------------------------
  # Wilcoxon TC vs DS on residuals
  p_wilcox <- tryCatch(
    stats::wilcox.test(residual ~ Group, data = resid_tab)$p.value,
    error = function(e) NA_real_
  )
  # ---- export residual TC vs DS Wilcoxon p-value (per timepoint) ----
  resid_p_tab <- tibble(
    timePoint = tp_label,
    test = "wilcox_residual_TC_vs_DS",
    n_total = nrow(resid_tab),
    n_TC = sum(resid_tab$Group == "TC", na.rm = TRUE),
    n_DS = sum(resid_tab$Group == "DS", na.rm = TRUE),
    p_value = p_wilcox
  )
  
  write_csv(
    resid_p_tab,
    file.path(out_dir, paste0("STATS_", tp_label, "_residuals_TC_vs_DS_wilcox.csv"))
  )
  
  p_lab <- if (is.finite(p_wilcox)) {
    paste0("p = ", formatC(p_wilcox, format = "g", digits = 2))
  } else {
    "p = NA"
  }
  
  yrng   <- range(resid_tab$residual, na.rm = TRUE)
  y_line <- yrng[2] + 0.10 * diff(yrng)
  y_text <- y_line + 0.04 * diff(yrng)
  
  # positions for the bracket on x (Group has two categories -> 1 and 2)
  x_min2 <- 1 + box_inset
  x_max2 <- 2 - box_inset
  x_mid  <- (x_min2 + x_max2) / 2
  anno_group <- tibble(
    x_min2 = x_min2,
    x_max2 = x_max2,
    x_mid  = x_mid,
    y_line = y_line,
    y_text = y_text,
    p_lab  = p_lab
  )
  
  
  p_group_x <- ggplot(resid_tab, aes(x = Group, y = residual)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey60", linewidth = 0.35) +
    geom_point(
      aes(color = Group, group = interaction(Group, Group)),
      shape = 16,
      size  = 6,
      alpha = 1,
      position = position_jitterdodge(
        jitter.width  = box_jitter_w,
        jitter.height = 0,
        dodge.width   = box_dodge_w
      )
    ) +
    geom_boxplot(
      aes(group = Group),
      color = "black",
      fill  = NA,
      outlier.shape = NA,
      width = 0.55,
      linewidth = 0.55,
      position = position_dodge(width = box_dodge_w)
    ) +
    scale_color_manual(values = pal) +
    theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title = element_blank(),
      axis.line = element_line(linewidth = box_axis_lw, color = "black"),
      panel.border = element_rect(linewidth = box_axis_lw, color = "black", fill = NA),
      axis.ticks = element_line(linewidth = box_axis_lw, color = "black"),
      plot.margin = margin(t = 14, r = 8, b = 8, l = 8)
    ) +
    labs(
      x = NULL,
      y = "Residual (observed − fitted)",
      title = NULL
    ) +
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
  
  do.call(
    ggsave,
    c(
      list(
        filename = file.path(out_dir, paste0("PLOT_RESIDUALS_", tp_label, "_withinGroup_ControlAge_GROUPx.pdf")),
        plot = p_group_x
      ),
      corr_ggsave  # 5.5 x 4.5, cairo_pdf
    )
  )
  
  
  
    
}

# ---- run once for T2 and once for T3 ----
make_residual_boxplot(df_t2, out_dir_t2, "T2")
make_residual_boxplot(df_t3, out_dir_t3, "T3")

message("Residual plots + tables written to: ", out_dir_t2, " and ", out_dir_t3)


# ============================================================
# APPEND-ONLY: DS points overlaid on the TC line (T3)
# - DS points only
# - TC line + grey CI (matches corr_geom_smooth aesthetics)
# - NO refit of any model (uses stats_t3 coefficients)
# - NO stats printed
# - SAME pooled axes limits as plot_scatter()
# Output: out_dir_t3/PLOT_cluster6_ControlAge_vs_T3_log2titre_DS_overlayTCline.pdf
# ============================================================

# ---- hard checks ----
need_objs <- c("df_t3","stats_t3","out_dir_t3","corr_ggsave","corr_theme","corr_geom_point")
missing <- need_objs[!vapply(need_objs, exists, logical(1), inherits = TRUE)]
if (length(missing) > 0) stop("Missing required objects for DS-overlay snippet: ", paste(missing, collapse = ", "))

# ---- pooled axis limits (EXACTLY as plot_scatter) ----
pool <- df_t3 %>% dplyr::filter(Group %in% c("TC","DS"),
                                is.finite(ControlAge), is.finite(log2_titre))
if (nrow(pool) < 3) stop("DS-overlay: not enough finite rows to plot.")

x_rng <- range(pool$ControlAge, na.rm = TRUE)
y_rng <- range(pool$log2_titre, na.rm = TRUE)
x_pad <- 0.04 * diff(x_rng)
y_pad <- 0.25 * diff(y_rng)

x_lim <- c(x_rng[1] - x_pad, x_rng[2] + x_pad)
y_lim <- c(y_rng[1] - y_pad, y_rng[2] + y_pad)

# ---- pull TC coefficients from stats_t3 (NO REFIT) ----
tc_row <- stats_t3 %>% dplyr::filter(Group == "TC")
if (nrow(tc_row) != 1) stop("DS-overlay: expected exactly 1 TC row in stats_t3.")

b0 <- suppressWarnings(as.numeric(tc_row$intercept[1]))
b1 <- suppressWarnings(as.numeric(tc_row$slope[1]))
if (!is.finite(b0) || !is.finite(b1)) stop("DS-overlay: TC intercept/slope not finite in stats_t3.")

# ---- build TC CI ribbon without refitting a model ----
# Uses standard lm CI formula with TC residual sigma reconstructed from RMSE (stored)
# sigma^2 = RSS/(n-2); RMSE^2 = RSS/n  => sigma^2 = (n/(n-2))*RMSE^2
df_tc <- df_t3 %>% dplyr::filter(Group == "TC",
                                 is.finite(ControlAge), is.finite(log2_titre))
n_tc <- nrow(df_tc)
if (n_tc < 3) stop("DS-overlay: not enough TC rows to compute CI ribbon geometry.")

rmse_tc <- suppressWarnings(as.numeric(tc_row$rmse[1]))
if (!is.finite(rmse_tc)) stop("DS-overlay: TC RMSE not finite in stats_t3.")

xbar <- mean(df_tc$ControlAge, na.rm = TRUE)
Sxx  <- sum((df_tc$ControlAge - xbar)^2, na.rm = TRUE)
if (!is.finite(Sxx) || Sxx <= 0) stop("DS-overlay: TC Sxx invalid (all ControlAge identical?).")

sigma2_hat <- (n_tc / (n_tc - 2)) * (rmse_tc^2)   # unbiased residual variance estimate
sigma_hat  <- sqrt(sigma2_hat)

xgrid <- seq(x_lim[1], x_lim[2], length.out = 200)
yhat  <- b0 + b1 * xgrid

# 95% CI for mean prediction: yhat ± t * sigma * sqrt(1/n + (x-xbar)^2/Sxx)
tcrit <- stats::qt(0.975, df = n_tc - 2)
se_mu <- sigma_hat * sqrt((1 / n_tc) + ((xgrid - xbar)^2 / Sxx))

ci_df <- tibble::tibble(
  ControlAge = xgrid,
  y = yhat,
  ymin = yhat - tcrit * se_mu,
  ymax = yhat + tcrit * se_mu
)

# ---- DS-only points ----
df_ds <- df_t3 %>% dplyr::filter(Group == "DS",
                                 is.finite(ControlAge), is.finite(log2_titre))
if (nrow(df_ds) < 1) stop("DS-overlay: no DS points to plot.")

p_overlay <- ggplot(df_ds, aes(x = ControlAge, y = log2_titre)) +
  # grey CI ribbon (matches corr_geom_smooth fill/alpha vibe)
  geom_ribbon(
    data = ci_df,
    aes(x = ControlAge, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "grey75",
    alpha = 0.35
  ) +
  # black TC line (matches corr_geom_smooth line)
  geom_line(
    data = ci_df,
    aes(x = ControlAge, y = y),
    inherit.aes = FALSE,
    color = "black",
    linewidth = smooth_lw
  ) +
  # DS points only
  corr_geom_point(pt_size = 6, group_label = "DS") +
  coord_cartesian(xlim = x_lim, ylim = y_lim) +
  labs(
    title = "Unfiltered_6_cluster_STM: Immune age (ControlAge) vs T3 Ab titre (log2) (DS overlay on TC fit)",
    x = "Immune age (ControlAge; years)",
    y = "Ab titre (log2)"
  ) +
  corr_theme

do.call(
  ggsave,
  c(
    list(
      filename = file.path(out_dir_t3, "PLOT_cluster6_ControlAge_vs_T3_log2titre_DS_overlayTCline.pdf"),
      plot = p_overlay
    ),
    corr_ggsave
  )
)



