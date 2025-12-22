suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr)
  library(openxlsx); library(ggplot2); library(ggrepel)
})

# ----------------- CONFIG -----------------
alpha <- 0.05         # FDR threshold
sheet_name <- "DS vs TC"

after_files <- c(
  "antigen-specific_T1" = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/antigen-specific_T1/level1/nonPB_Bcells_antigen-specific_T1_level1.xlsx",
  "antigen-specific_T2" = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/antigen-specific_T2/level1/nonPB_Bcells_antigen-specific_T2_level1.xlsx",
  "antigen-specific_T3" = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/antigen-specific_T3/level1/nonPB_Bcells_antigen-specific_T3_level1.xlsx",
  "global_T1"           = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/global_T1/level1/nonPB_Bcells_global_T1_level1.xlsx",
  "global_T2"           = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/global_T2/level1/nonPB_Bcells_global_T2_level1.xlsx",
  "global_T3"           = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/global_T3/level1/nonPB_Bcells_global_T3_level1.xlsx"
)

before_files <- c(
  "antigen-specific_T1" = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/ARCHIVE/antigen-specific_T1/level1/Bcells_non-PB_antigen-specific_T1_level1.xlsx",
  "antigen-specific_T2" = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/ARCHIVE/antigen-specific_T2/level1/Bcells_non-PB_antigen-specific_T2_level1.xlsx",
  "antigen-specific_T3" = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/ARCHIVE/antigen-specific_T3/level1/Bcells_non-PB_antigen-specific_T3_level1.xlsx",
  "global_T1"           = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/ARCHIVE/global_T1/level1/Bcells_non-PB_global_T1_level1.xlsx",
  "global_T2"           = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/ARCHIVE/global_T2/level1/Bcells_non-PB_global_T2_level1.xlsx",
  "global_T3"           = "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/ARCHIVE/global_T3/level1/Bcells_non-PB_global_T3_level1.xlsx"
)

outdir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/confirm_plots"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ----------------- HELPERS -----------------
safe_log2 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[!is.finite(x) | x <= 0] <- NA_real_
  log2(x)
}

read_l1 <- function(path) {
  # single-sheet named "DS vs TC"
  df <- openxlsx::read.xlsx(path, sheet = sheet_name)
  # essential columns must exist
  need <- c("subset", "fdr", "foldChange")
  stopifnot(all(need %in% names(df)))
  df %>%
    mutate(
      subset = as.character(subset),
      log2FC = safe_log2(foldChange)
    ) %>%
    dplyr::select(subset, fdr, log2FC)
}

read_pair <- function(key) {
  comp <- strsplit(key, "_")[[1]][1]
  tp   <- strsplit(key, "_")[[1]][2]
  
  A <- read_l1(after_files[[key]])
  B <- read_l1(before_files[[key]])
  
  full_join(
    B %>% rename(fdr_before = fdr, log2FC_before = log2FC),
    A %>% rename(fdr_after  = fdr, log2FC_after  = log2FC),
    by = "subset"
  ) %>%
    mutate(
      compartment = comp,
      timepoint   = tp,
      sig_before  = coalesce(is.finite(fdr_before) & fdr_before < alpha, FALSE),
      sig_after   = coalesce(is.finite(fdr_after)  & fdr_after  < alpha, FALSE),
      status = case_when(
        sig_before &  sig_after ~ "Stayed sig",
        sig_before & !sig_after ~ "Lost sig",
        !sig_before & sig_after ~ "Newly sig",
        TRUE                    ~ "Stayed NS"
      )
    )
}

# ----------------- MERGE ALL PANELS -----------------
merged <- bind_rows(lapply(names(after_files), read_pair))

# Optional: export just the changed ones (handy for PI)
tables_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/Flow/Bcells/CodeChangeComparison"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
changed_tbl <- merged %>%
  dplyr::filter(status %in% c("Newly sig","Lost sig")) %>%
  arrange(compartment, timepoint, status, subset)
openxlsx::write.xlsx(changed_tbl,
                     file = file.path(tables_dir, "level1_changed_subsets.xlsx"),
                     overwrite = TRUE
)

# ----------------- PLOT 1: BEFORE vs AFTER SCATTER -----------------
# Option: show one-sided-missing subsets pinned to axis edge (so FCRL5+ at T3 appears)
edgepad <- 0.25
placed <- merged %>%
  group_by(compartment, timepoint) %>%
  mutate(
    xmin = suppressWarnings(min(c(log2FC_before, log2FC_after), na.rm = TRUE)),
    xmax = suppressWarnings(max(c(log2FC_before, log2FC_after), na.rm = TRUE)),
    # map missing-before to left edge; missing-after to bottom edge
    log2FC_before = if_else(is.na(log2FC_before) & !is.na(log2FC_after),
                            xmin - edgepad, log2FC_before),
    log2FC_after  = if_else(!is.na(log2FC_before) & is.na(log2FC_after),
                            xmin - edgepad, log2FC_after)
  ) %>% ungroup()

scatter <- ggplot(placed, aes(x = log2FC_before, y = log2FC_after, color = status)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, alpha = 0.5) +
  geom_point(alpha = 0.9) +
  ggrepel::geom_text_repel(
    data = subset(placed, status %in% c("Newly sig","Lost sig")),
    aes(label = subset),
    size = 3, max.overlaps = 15, box.padding = 0.3, min.segment.length = 0
  ) +
  facet_grid(timepoint ~ compartment, scales = "free") +
  labs(
    title = "Level-1 DS vs TC: Before vs After (log2FC)",
    subtitle = paste0("Status at FDR < ", alpha, " (one-sided missing placed at axis edge)"),
    x = "Before (log2FC)", y = "After (log2FC)"
  ) +
  theme_bw(base_size = 11)
ggsave(file.path(outdir, "scatter_before_vs_after_log2FC.png"), scatter, width = 10, height = 8, dpi = 300)


# ---------- PATCH: enriched scatter with Δlog2FC, labels, and lost-sig ----------
library(dplyr); library(ggplot2); library(ggrepel)

alpha   <- 0.05
edgepad <- 0.25

# 1) Prep: keep raw values, pin one-sided missing to axis edge
enriched <- merged %>%
  mutate(raw_before = log2FC_before,
         raw_after  = log2FC_after) %>%
  group_by(compartment, timepoint) %>%
  mutate(
    xmin = suppressWarnings(min(c(raw_before, raw_after), na.rm = TRUE)),
    # pin missing-before to left edge; missing-after to bottom edge
    log2FC_before = if_else(is.na(raw_before) & !is.na(raw_after),
                            xmin - edgepad, raw_before),
    log2FC_after  = if_else(!is.na(raw_before) & is.na(raw_after),
                            xmin - edgepad, raw_after)
  ) %>%
  ungroup()

is_ag_T3 <- function(df) df$compartment == "antigen-specific" & df$timepoint == "T3"

# 2) Label tables — subset names only (no FDRs anywhere)
lab_new <- enriched %>%
  dplyr::filter(status == "Newly sig") %>%
  dplyr::mutate(lbl = subset)

lab_lost <- enriched %>%
  dplyr::filter(status == "Lost sig") %>%
  dplyr::mutate(lbl = subset)

lab_prev_missing_ns <- enriched %>%
  dplyr::filter(is.na(raw_before) & !is.na(raw_after) & status == "Stayed NS") %>%
  dplyr::mutate(lbl = subset)


# 3) Plot
scatter_clean <- ggplot(enriched,
                        aes(x = log2FC_before, y = log2FC_after, color = status)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, alpha = 0.5) +
  geom_point(alpha = 0.85, size = 2) +
  # Newly sig
  geom_text_repel(
    data = lab_new,
    aes(label = lbl),
    size = 2.4, max.overlaps = 60,
    box.padding = 0.25, point.padding = 0.15, min.segment.length = 0,
    segment.size = 0.2, segment.alpha = 0.6, force = 3, seed = 1
  ) +
  # Lost sig
  geom_text_repel(
    data = lab_lost,
    aes(label = lbl),
    size = 2.4, max.overlaps = 60,
    box.padding = 0.25, point.padding = 0.15, min.segment.length = 0,
    segment.size = 0.2, segment.alpha = 0.6, force = 3, seed = 2
  ) +
  # Stayed NS but previously missing
  geom_text_repel(
    data = lab_prev_missing_ns,
    aes(label = lbl),
    size = 2.2, color = "grey20", max.overlaps = 80,
    box.padding = 0.2, point.padding = 0.1, min.segment.length = 0,
    segment.size = 0.15, segment.alpha = 0.5, force = 2, seed = 3
  ) +
  facet_grid(timepoint ~ compartment, scales = "free") +
  labs(
    title = "Level-1 DS vs TC: Before vs After (log2FC)",
    subtitle = "Left-edge points = one-sided missing",
    x = "Before (log2FC)", y = "After (log2FC)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    strip.text = element_text(size = 10),
    legend.title = element_blank(),
    legend.position = "right"
  )

print(scatter_clean)

ggsave(file.path(outdir, "scatter_clean_before_vs_after_log2FC.png"), scatter_clean, width = 10, height = 8, dpi = 300)


library(dplyr)

diag_tbl <- merged %>%
  dplyr::filter(compartment == "antigen-specific", timepoint %in% c("T2","T3")) %>%
  mutate(
    prev_missing  = is.na(log2FC_before),
    after_missing = is.na(log2FC_after),
    delta_log2FC  = log2FC_after - log2FC_before,
    on_diagonal   = !prev_missing & !after_missing & is.finite(delta_log2FC) & abs(delta_log2FC) < 1e-6
  ) %>%
  dplyr::select(timepoint, subset, status, prev_missing, on_diagonal, log2FC_before, log2FC_after, delta_log2FC) %>%
  arrange(timepoint, desc(prev_missing), desc(!on_diagonal), subset)

diag_tbl

# Export diag_tbl to the requested location (as .xlsx)
suppressPackageStartupMessages(library(openxlsx))

outdir  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables_RG_2025_05/Flow/Bcells/CodeChangeComparison"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

outfile <- file.path(outdir, "level1_antigenSpecific_T2_T3_diag_tbl.xlsx")
openxlsx::write.xlsx(diag_tbl, outfile, overwrite = TRUE)


library(dplyr); library(openxlsx)

# Read the exact panel where you saw the flip (antigen-specific, T3)
before <- read.xlsx("/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB/ARCHIVE/antigen-specific_T3/level1/Bcells_non-PB_antigen-specific_T3_level1.xlsx",
                    sheet = "DS vs TC")
after  <- read.xlsx("/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells/antigen-specific_T3/level1/nonPB_Bcells_antigen-specific_T3_level1.xlsx",
                    sheet = "DS vs TC")

# 1) Compare raw p and log2FC for CD62L+
b_row <- before %>% dplyr::filter(subset == "antigen-specific/CD62L+") %>%
  transmute(p_before = p.value, log2FC_before = log2(foldChange))
a_row <- after  %>% dplyr::filter(subset == "antigen-specific/CD62L+") %>%
  transmute(p_after  = p.value, log2FC_after  = log2(foldChange))
list(b_row = b_row, a_row = a_row)

# 2) Show BH pools and recompute FDRs
m_before <- nrow(before); m_after <- nrow(after)
b_fdr_re <- p.adjust(before$p.value, method = "BH")
a_fdr_re <- p.adjust(after$p.value,  method = "BH")
data.frame(
  panel            = c("before","after"),
  n_tests          = c(m_before, m_after),
  fdr_cd62l_recomp = c(b_fdr_re[match("antigen-specific/CD62L+", before$subset)],
                       a_fdr_re[match("antigen-specific/CD62L+", after$subset)])
)

