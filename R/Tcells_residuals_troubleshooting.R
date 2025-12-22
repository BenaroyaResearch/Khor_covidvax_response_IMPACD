#!/usr/bin/env Rscript
# ================================================================
#  Spearman‑scatter + residual diagnostics for CD4RO+ subsets
#  REQUIRES: matrices .Rdata, ab_titer.csv, the two “sig” CSVs
#  OUTPUT:  three plots per subset into /…/Residuals_troubleshooting/Tcells
# ================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})

# ---- 1. user paths ---------------------------------------------------------
base_dir   <- "/Users/rgomez/Khor_covidvax_response_IMPACD"
rdata_file <- file.path(base_dir, "data/counts/flow/CD4RO+.Rdata")
ab_file    <- file.path(base_dir, "tables/ab_titer.csv")

titre_csv  <- file.path(base_dir,
                        "results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22",
                        "CD4RO+_abTitre_only_UniVar_screen_sig.csv")
age_csv    <- file.path(base_dir,
                        "results_RG_2025_05/Age/Flow/Tcell/2025_07_22",
                        "CD4O+_ageSubsets_v_abTitre_UniVar_screen_sig_NOT_fdr_adj.csv")

out_root   <- file.path(base_dir,
                        "plots_RG_2025_05/custom_plots_RG_2025_06/flow/Residuals_troubleshooting/Tcells")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# category‑specific sub‑dirs
cat_dirs <- c(Titre  = file.path(out_root, "Titre"),
              Age    = file.path(out_root, "Age"),
              Overlap= file.path(out_root, "Overlap"))
walk(cat_dirs, dir.create, recursive = TRUE, showWarnings = FALSE)

# ----------  prep results collector ----------
library(broom)      # for glance/augment
library(lmtest)     # for Breusch‑Pagan (bptest)
#install.packages('writexl')
library(writexl)    # to spit out .xlsx


res_store <- list(
  Titre   = list(),   # each will become a data‑frame later
  Age     = list(),
  Overlap = list()
)


# ---- 2. colour map ---------------------------------------------------------
col_map <- c("Control"       = "#4DBBD5",
             "Down Syndrome" = "#E6847D")

# ---- 3. load matrices & metadata ------------------------------------------
load(rdata_file)   # matrices: pctParent, popCounts, design
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))

grp_col   <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"
donor_col <- "khorLabId"

# ---- 4. build T3 titre lookup ---------------------------------------------
ab_df <- read_csv(ab_file, show_col_types = FALSE)

ab_wide <- design %>%
  select(khorLabId, timePoint, testId) %>%
  left_join(ab_df, by = "testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  filter(!is.na(titre_log2)) %>%
  group_by(khorLabId, timePoint) %>%
  summarise(titre_log2 = mean(titre_log2), .groups = "drop") %>%
  pivot_wider(names_from = timePoint, values_from = titre_log2)

# ---- 5. read sig lists and define buckets ----------------------------------
read_sig <- function(p) read_csv(p, show_col_types = FALSE)

titre_sig <- read_sig(titre_csv)
age_sig   <- read_sig(age_csv)

titre_sets <- titre_sig$subset %>% unique()
age_sets   <- age_sig$subset   %>% unique()

buckets <- list(
  Titre   = titre_sig         %>% filter(!subset %in% age_sets),
  Age     = age_sig           %>% filter(!subset %in% titre_sets),
  Overlap = titre_sig         %>% filter(subset %in% age_sets)   # either csv works
)

# ---- 6. helper: safe filenames --------------------------------------------
safe_name <- function(x) make.names(gsub("[+ /]", "_", x, perl = TRUE))

# ---- 7. plotting helper ----------------------------------------------------
plot_one <- function(df_row, category_dir) {
  sid <- df_row$subset
  tp  <- df_row$tp_subset          # T1 / T2 / T3
  # ---------- build long table -----------------
  sub_df <- tibble(sampleName = colnames(pctParent),
                   pct_parent = as.numeric(pctParent[sid, ]),
                   pop_count  = as.numeric(popCounts[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    filter(conditionLong == "spike",
           timePoint      == tp,
           pop_count      > 10) %>%
    select(khorLabId, pct_parent, .data[[grp_col]]) %>%
    rename(group = .data[[grp_col]])
  
  dat <- left_join(ab_wide, sub_df, by = "khorLabId") %>%
    filter(!is.na(pct_parent), !is.na(T3))%>%
    filter(group == "Control")           # <‑‑‑ KEEP ONLY CONTROLS
  
  if (nrow(dat) < 3) return(invisible(NULL))
  
  # ---------- stats & model --------------
  ct   <- cor.test(dat$T3[dat$group == "Control"],
                   dat$pct_parent[dat$group == "Control"],
                   method = "spearman")
  label_txt <- glue("ρ = {round(ct$estimate, 2)},  p = {signif(ct$p.value, 3)}")
  
  fit  <- lm(pct_parent ~ T3, data = dat)
  dat  <- dat %>% mutate(resid   = resid(fit),
                         fitted  = fitted(fit))
  # -------- residual diagnostics ----------
  bp_p     <- tryCatch(bptest(fit)$p.value, error = \(e) NA_real_)   # heterosced.
  sh_p     <- tryCatch(shapiro.test(resid(fit))$p.value, error = \(e) NA_real_)
  
  res_row <- tibble(
    subset        = sid,
    tp_subset     = tp,
    n             = nrow(dat),
    spearman_rho  = unname(ct$estimate),
    spearman_pval = ct$p.value,
    sigma         = summary(fit)$sigma,            # residual SD
    mean_abs_res  = mean(abs(dat$resid)),
    max_abs_res   = max(abs(dat$resid)),
    shapiro_p     = sh_p,
    bpagan_p      = bp_p
  )
  
  # stash in the list that matches the category we're in
  res_store[[cat_name]] <<- append(res_store[[cat_name]], list(res_row))
  
  
  # ---------- scatter with lm line -------
  p_scatter <- ggplot(dat, aes(T3, pct_parent,
                               colour = group, fill = group)) +
    geom_smooth(method = "lm", se = FALSE) +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map) +
    scale_fill_manual(values   = col_map) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
             label = label_txt, size = 3.5) +
    labs(title = glue("{sid}\nSubset @ {tp} vs log₂ Spike‑IgG (T3)"),
         x = "log₂ Spike‑IgG (T3)",
         y = "% parent") +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title      = element_text(size = 6))
  
  # ---------- residuals vs T3 titre -------
  p_resid_x <- ggplot(dat, aes(T3, resid,
                               colour = group, fill = group)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map) +
    scale_fill_manual(values   = col_map) +
    labs(title = glue("Residuals vs T3 titre – {sid} @ {tp}"),
         x = "log₂ Spike‑IgG (T3)",
         y = "Residuals") +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title      = element_text(size = 6))
  
  # ---------- residuals vs fitted ---------
  p_resid_fit <- ggplot(dat, aes(fitted, resid,
                                 colour = group, fill = group)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(shape = 21, size = 3, colour = "black") +
    scale_colour_manual(values = col_map) +
    scale_fill_manual(values   = col_map) +
    labs(title = glue("Residuals vs fitted – {sid} @ {tp}"),
         x = "Fitted values",
         y = "Residuals") +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title      = element_text(size = 6))
  
  # ---------- save all three -------------
  base <- file.path(category_dir,
                    glue("{safe_name(sid)}_{tp}"))
  ggsave(glue("{base}_SCAT.png"),      p_scatter,   width = 6, height = 4, dpi = 300)
  ggsave(glue("{base}_RESIDx.png"),    p_resid_x,   width = 6, height = 4, dpi = 300)
  ggsave(glue("{base}_RESIDfit.png"),  p_resid_fit, width = 6, height = 4, dpi = 300)
}

# ---- 8. run the loop -------------------------------------------------------
for (cat_name in names(buckets)) {
  this_tbl  <- buckets[[cat_name]]
  this_dir  <- cat_dirs[[cat_name]]
  
  if (nrow(this_tbl) == 0) next
  
  walk(
    split(this_tbl, seq_len(nrow(this_tbl))),   # row‑wise
    plot_one,
    category_dir = this_dir
  )
  
  message("✓ ", cat_name, ": ", nrow(this_tbl),
          " subsets processed, plots in ", this_dir)
}

# ----------  write diagnostics workbook  ----------
diag_dfs <- map(res_store, ~bind_rows(.x))        # list -> 3 data‑frames
out_xlsx <- file.path(out_root, "Residuals_diagnostics.xlsx")
write_xlsx(diag_dfs, path = out_xlsx)
message("🎓 residual metrics logged to ", out_xlsx)
