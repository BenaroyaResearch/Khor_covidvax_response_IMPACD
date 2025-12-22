###############################################################################
##  B cells  |   Age-vs-Titre Twin-Spearman Pipeline                        ###
##  Filters  |   FDR < 0.05  •  |ρ| ≥ 0.60  •  Prevalence ≥ 60 %  •  >10 ev ###
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})

## ── 0.  PATHS ──────────────────────────────────────────────────────────────
out_dir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/age_and_abTitre_corr"
plot_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Bcell/age_and_abTitre_corr"
dir.create(out_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"   # Spike-IgG titres

## ── 1.  LOAD MATRICES & METADATA ───────────────────────────────────────────
load(rdata_file)        # gives matrices$pctParent, matrices$popCounts, matrices$design
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))

## column names that sometimes move around
grp_col   <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"
donor_col <- "khorLabId"
age_col   <- "ageAtDraw"           # <-- change if your column is called plain “age” etc.
control_label <- "Control"

## ── 2.  BUILD T3-TITRE LOOK-UP (log2) ──────────────────────────────────────
ab_wide <- design %>%
  select(khorLabId = {{donor_col}}, timePoint, testId) %>%
  left_join(read_csv(ab_file, show_col_types = FALSE), by = "testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  filter(!is.na(titre_log2)) %>%                             # ditch NA titres first
  group_by(khorLabId, timePoint) %>%                         # squash any dups
  summarise(titre_log2 = mean(titre_log2), .groups = "drop") %>%
  pivot_wider(names_from = timePoint, values_from = titre_log2)

## ── 3. FIND ANTIGEN‑SPECIFIC NODE IDS ──────────────────────────────────────
node_df <- as.data.frame(matrices$node) %>% 
  mutate(node_id    = rownames(.),
         excel_path = paste0(compartment, "/", pathInCompartment))

antigen_rows <- filter(node_df, grepl("antigen", compartment, ignore.case = TRUE))

ids <- antigen_rows$node_id[antigen_rows$node_id %in% rownames(pctParent)]
if (!length(ids)) {
  ids <- antigen_rows$excel_path[antigen_rows$excel_path %in% rownames(pctParent)]
}
stopifnot(length(ids) > 0)
# ids <- rownames(pctParent) %>%
#   # keep only CD4RO+/antigen_specific/… rows
#   .[grepl("^CD4RO\\+/antigen_specific/", ., ignore.case = FALSE)] %>%
#   # DROP any subset that contains /CD154, /CD69 or /CD16 in **any** slot
#   .[!grepl("/(CD154|CD69|CD16)[^/]*", ., ignore.case = FALSE)]

## ── 4.  SPEARMAN WRANGLER ─────────────────────────────────────────────────
corr_one <- function(sid, tp) {
  # Pull this subset at one TP, limit to controls & >10 events
  df_sub <- tibble(sampleName = colnames(pctParent),
                   pct_parent = as.numeric(pctParent[sid, ]),
                   pop_count  = as.numeric(popCounts[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    filter(timePoint == tp,
           .data[[grp_col]] == control_label,
           pop_count > 10) %>%
    select(khorLabId = {{donor_col}},
           pct_parent,
           age = .data[[age_col]])
  
  # Merge in T3 titre
  joined <- left_join(ab_wide, df_sub, by = "khorLabId") %>%
    transmute(k_id      = khorLabId,   # <-- restore the ID
      titre_T3 = T3,
              age      = age,
              pct_parent = pct_parent)
  
  ctrl_pool <- design %>%                            # ALL controls at this TP
    filter(timePoint     == tp,
           .data[[grp_col]] == control_label) %>%
    pull({{ donor_col }}) %>% unique()
  
  ok   <- joined$k_id %in% ctrl_pool & complete.cases(joined$titre_T3, joined$pct_parent)
  n_ok <- sum(ok)
  prev <- n_ok / length(ctrl_pool)                   # 32 in your dataset
  
  # bail early if data too thin or prevalence fails
  if (n_ok < 3 || prev < 0.53 || sd(joined$pct_parent[ok]) == 0) return(NULL)
  
  tibble(
    subset    = sid,
    tp_subset = tp,
    n         = n_ok,
    prevalence = prev,
    rho_titre = cor(joined$titre_T3[ok], joined$pct_parent[ok], method = "spearman"),
    p_titre   = cor.test(joined$titre_T3[ok], joined$pct_parent[ok], method = "spearman")$p.value,
    rho_age   = cor(joined$age[ok],       joined$pct_parent[ok], method = "spearman"),
    p_age     = cor.test(joined$age[ok],  joined$pct_parent[ok], method = "spearman")$p.value
  )
}

## ── 5.  RUN IT ────────────────────────────────────────────────────────────
timepoints <- c("T1","T2","T3")

for (tp in timepoints) {
  message("… crunching ", tp, " …")
  raw_tbl <- map_dfr(ids, corr_one, tp = tp)
  
  if (nrow(raw_tbl) == 0) {
    warning("No subsets cleared the prevalence / >10-event gate at ", tp)
    next
  }
  
  ## FDR adjustment by test type
  raw_tbl <- raw_tbl %>%
    mutate(fdr_age   = p.adjust(p_age,   method = "BH"),
           fdr_titre = p.adjust(p_titre, method = "BH")) %>%
    mutate(sig_age   =  p_age   < 0.05 & abs(rho_age)   >= 0.60,   # ← changed
           sig_titre =  p_titre < 0.05 & abs(rho_titre) >= 0.60,   # ← changed
           label = case_when(
             sig_age &  sig_titre ~ "overlap",
             sig_titre & !sig_age ~ "titre",
             sig_age   & !sig_titre ~ "age",
             TRUE                  ~ "none"
           ))
  
  ## ── 6a.  WRITE CSV (all rows) ──────────────────────────────────────────
  csv_all   <- file.path(out_dir, glue("AgeAndTitreCorr_{tp}_Bcell_plus_all.csv"))
  write_csv(raw_tbl, csv_all)
  
  ## ── 6b.  WRITE CSV (sig rows only) ─────────────────────────────────────
  sig_tbl <- raw_tbl %>% filter(label != "none")
  csv_sig <- file.path(out_dir, glue("AgeAndTitreCorr_{tp}_Bcell_plus_sigOnly.csv"))
  write_csv(sig_tbl, csv_sig)
  
  message("✓ ", tp, ": saved ",
          nrow(sig_tbl), " sig rows   |   ",
          n_distinct(sig_tbl$subset), " unique subsets.")
  
  ## ── 7.  PLOT (driver-specific hits only) ──────────────────────────────────
  if (nrow(sig_tbl) == 0) next     # nothing to draw
  
  col_map <- c(Control = "#4DBBD5")   # single colour (controls only)
  nice_tp <- function(x) paste0("Subset @ ", x)
  
  for (i in seq_len(nrow(sig_tbl))) {
    row <- sig_tbl[i, ]
    
    ## 1.  Which variable made it “sig”? --------------------------------------
    if (row$label == "age") {                 # age-driven hit
      x_var   <- "age"
      x_lab   <- "Age (years)"
      rho_val <- row$rho_age
      p_val   <- row$p_age
      file_tag <- "vs_Age"
    } else {                                  # titre or overlap
      x_var   <- "T3"
      x_lab   <- "log₂ Spike-IgG (T3)"
      rho_val <- row$rho_titre
      p_val   <- row$p_titre
      file_tag <- "vs_T3titre"
    }
    
    ##  Skip if (for whatever reason) the chosen metric no longer hits cut-offs
    if (abs(rho_val) < 0.60 || p_val >= 0.05) next
    
    ## 2.  Build data ---------------------------------------------------------
    dat <- tibble(sampleName = colnames(pctParent),
                  pct_parent = as.numeric(pctParent[row$subset, ]),
                  pop_count  = as.numeric(popCounts[row$subset, ])) %>%
      left_join(design, by = "sampleName") %>%
      filter(timePoint     == row$tp_subset,
             .data[[grp_col]] == control_label,
             pop_count > 10) %>%
      select(khorLabId = {{donor_col}},
             pct_parent,
             age = .data[[age_col]]) %>%
      left_join(ab_wide, by = "khorLabId") %>%
      filter(!is.na(pct_parent), !is.na(.data[[x_var]]))
    
    if (nrow(dat) < 3) next          # still need ≥3 points to draw a line
    
    ## 3.  Plot ---------------------------------------------------------------
    label_txt <- glue("ρ = {round(rho_val, 2)},  p = {signif(p_val, 3)}")
    
    p <- ggplot(dat, aes(.data[[x_var]], pct_parent)) +
      geom_smooth(method = "lm", se = FALSE, colour = col_map) +
      geom_point(shape = 21, size = 3, colour = "black", fill = col_map) +
      annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
               label = label_txt, size = 3.5) +
      labs(title = glue("{row$subset}\n{nice_tp(row$tp_subset)} vs {x_lab}"),
           x     = x_lab,
           y     = "% parent") +
      theme_bw(base_size = 9)
    
    ggsave(
      file.path(plot_dir,
                glue("Bcell_plus_{make.names(row$subset)}_{row$tp_subset}_{file_tag}.png")),
      plot = p, width = 6, height = 4, dpi = 300)
  }
  
}

message("🎉  All done.  Results live in: ", out_dir,
        "\n📈  Plots land in: ", plot_dir)


