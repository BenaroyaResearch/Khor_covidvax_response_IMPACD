library(tidyverse)

# ----- read only the T1‑vs‑T3 CSVs -------------------------------------------
summary_paths <- list.files(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response",
  pattern   = "correlation_summary_.*\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

t1vT3_paths <- summary_paths[grepl("T1vT3", summary_paths, ignore.case = TRUE)]
stopifnot(length(t1vT3_paths) > 0)

# ----- build master table -----------------------------------------------------
all_corr <- map_dfr(t1vT3_paths, \(fp) {
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(src = fp)
}) %>% 
  mutate(
    cell_type = case_when(
      str_detect(src, regex("/Bcell",  ignore_case = TRUE)) ~ "B‑cell",
      str_detect(src, regex("/Tcell",  ignore_case = TRUE)) ~ "CD4RO+ T‑cell",
      TRUE                                                  ~ "other"
    ),
    subset_clean = make.names(subset)   # keeps later pivots happy
  )


# sanity check
all_corr %>% count(cell_type)



# sanity check
all_corr %>% count(cell_type)
all_corr$src %>% head(10)
# or
unique(all_corr$src) %>% head(20)


### fdr - which i don't fully believe is necessary at this time
# all_corr <- all_corr %>%
#   group_by(cell_type) %>%                    # control FDR per broad panel
#   mutate(pval = p.adjust(pval, method = "BH")) %>%
#   ungroup()
view(all_corr)
shared_sig <- all_corr %>%
  filter(pval < 0.05) %>%                   # keep only significant rows
  select(cell_type, subset, patientType) %>%
  distinct() %>%
  add_count(cell_type, subset, name = "groups_hit") %>%
  filter(groups_hit == 2)                    # hit both groups

ds_only <- all_corr %>%
  filter(pval < 0.05, patientType == "Down Syndrome") %>%
  anti_join(shared_sig, by = c("cell_type", "subset"))

ctl_only <- all_corr %>%
  filter(pval < 0.05, patientType == "Control") %>%
  anti_join(shared_sig, by = c("cell_type", "subset"))

direction_flip <- all_corr %>%
  filter(pval < 0.05) %>%
  group_by(cell_type, subset, patientType) %>%      # collapse duplicates
  summarise(rho = mean(rho, na.rm = TRUE), .groups = "drop") %>% 
  pivot_wider(names_from  = patientType,
              values_from = rho,
              values_fill = NA_real_) %>%           # numeric, not list
  filter(!is.na(Control), !is.na(`Down Syndrome`)) %>%   # both present
  filter(sign(Control) != sign(`Down Syndrome`))


library(pheatmap)
##### BOTH DS AND CONTROL ARE SIG FOR A SUBSET -----------------------------------
#---------------------------------------------------------------------------------

## ── 1.  identify “both‑sig” subsets once -------------------------------------
both_sig <- all_corr %>%
  filter(pval < 0.05) %>%                       # sig rows
  distinct(cell_type, subset, patientType) %>%  # one row per group
  add_count(cell_type, subset, name = "groups_hit") %>% 
  filter(groups_hit == 2)                       # DS + Control present

## ── 2.  build the heat‑map matrix --------------------------------------------
rho_mat <- all_corr %>%
  semi_join(both_sig, by = c("cell_type", "subset")) %>%   # keep only both‑sig
  mutate(row_id = paste(subset, cell_type, sep = " | ")) %>% # disambiguate rows
  group_by(row_id, patientType) %>%              # collapse duplicates safely
  summarise(rho = mean(rho, na.rm = TRUE), .groups = "drop") %>% 
  pivot_wider(names_from  = patientType,
              values_from = rho,
              values_fill = 0) %>%               # stays numeric
  column_to_rownames("row_id") %>% 
  as.matrix()
# ── pick the “loudest” 100 rows (by absolute max ρ across groups) ------------
top_n <- 50
sel   <- order(apply(abs(rho_mat), 1, max), decreasing = TRUE)[1:top_n]

# ── draw the trimmed heat‑map -------------------------------------------------
pheatmap(
  rho_mat[sel, , drop = FALSE],              # <‑‑ only these rows
  clustering_method = "ward.D2",
  color  = colorRampPalette(c("#67001F", "white", "#053061"))(100),
  show_rownames = TRUE,      # keep names now that we have ≤100
  fontsize_row  = 10,         # tweak if labels still overlap
  main =                "Sig in both DS & Control: Top 50 by absval Spearman rho(T1 subset vs T3 titre)"
)
  
  ##### BOTH DS AND CONTROL ARE SIG FOR A SUBSET -----------------------------------END
#---------------------------------------------------------------------------------

rho_mat <- all_corr %>%
  filter(pval < 0.05) %>%
  mutate(row_id = paste(subset, basename(dirname(src)), sep = " | ")) %>% 
  select(row_id, patientType, rho) %>%
  pivot_wider(names_from  = patientType,
              values_from = rho,
              values_fill = 0) %>%
  column_to_rownames("row_id") %>%
  as.matrix()


# ── pick the “loudest” 100 rows (by absolute max ρ across groups) ------------
top_n <- 50
sel   <- order(apply(abs(rho_mat), 1, max), decreasing = TRUE)[1:top_n]

# ── draw the trimmed heat‑map -------------------------------------------------
pheatmap(
  rho_mat[sel, , drop = FALSE],              # <‑‑ only these rows
  clustering_method = "ward.D2",
  color  = colorRampPalette(c("#67001F", "white", "#053061"))(100),
  show_rownames = TRUE,      # keep names now that we have ≤100
  fontsize_row  = 10,         # tweak if labels still overlap
  main = "Top 50 by absval Spearman rho(T1 subset vs T3 titre)"
)

install.packages("ComplexUpset")
library(ComplexUpset)

sig_flags <- all_corr %>%
  mutate(sig = pval < 0.05) %>%
  select(subset, patientType, sig) %>%
  pivot_wider(names_from = patientType,
              values_from = sig,
              values_fill = FALSE)

upset(
  sig_flags,
  intersect = c("Control", "Down Syndrome"),   # sets to show
  name      = "Significant (p < 0.05)",
  sort_sets = FALSE
)

both_sig <- all_corr %>%
  filter(pval < 0.05) %>%                       # keep only significant rows
  distinct(src, subset, patientType) %>%        # <-- use src here
  add_count(src, subset, name = "groups_hit") %>%
  filter(groups_hit == 2)                       # present in both groups

nrow(both_sig)  # 231
