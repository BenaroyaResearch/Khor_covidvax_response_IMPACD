
#############################################################
#  Bullet-proof Venn (Titre vs Age) with overlap names
#  Uses eulerr + grid, no hidden columns
#############################################################
library(tidyverse)
library(eulerr)      #install.packages("eulerr") #if needed
library(grid)        # base grid graphics
library(ggplotify)   # for saving with ggsave
library(stringr)

# ── 1.  INPUT FILES  ───────────────────────────────────────
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/abTitre_correlated/SigSubsets_prev40_CV25_rho55.csv"
age_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/Flow/Bcell/fdr_adj/UniVar_screen_sig_fdr_adj.csv"

# ── 2.  Load subset IDs  ───────────────────────────────────
read_subs <- function(p) {
  read_csv(p, show_col_types = FALSE) |>
    pull(subset) |>                               # 1) grab names
    str_remove("^antigen-specific/") |>           # 2) strip prefix
    unique()
}

titre_sets <- read_subs(titre_csv)
age_sets   <- read_subs(age_csv)

venn_list <- list("Titre-associated" = titre_sets,
                  "Age-associated"   = age_sets)

# overlap string, wrapped
overlap  <- sort(intersect(titre_sets, age_sets))
ov_text  <- str_wrap(paste(overlap, collapse = ", "), width = 35)

# names for the other regions
titre_only <- sort(setdiff(titre_sets, age_sets))
age_only   <- sort(setdiff(age_sets, titre_sets))

txt_titre  <- str_wrap(paste(titre_only, collapse = ", "), width = 35)
txt_age    <- str_wrap(paste(age_only,   collapse = ", "), width = 35)

# ── 3.  Build Euler plot  ──────────────────────────────────
fit <- eulerr::euler(venn_list)

base <- plot(
  fit,
  fills      = list(fill = c("#9ecae1", "#74c476"), alpha = 0.7),
  edges      = list(col = "black", lwd = 1),
  quantities = FALSE,        # ← we’ll place counts manually
  labels     = FALSE         # ← hide default set labels
)

# ── 4. Draw + add custom text  ─────────────────────────────
grid.newpage()
grid.draw(base)

## 4a.  TOP-OF-FIGURE TITLES + COUNTS  (bigger) --------------
grid.text("Titre-associated", x = 0.25, y = 0.8,
          gp = gpar(fontface = "bold", fontsize = 16))   # ↑
grid.text(n_titre,            x = 0.25, y = 0.75,
          gp = gpar(fontface = "bold", fontsize = 13))   # ↑

grid.text("Overlap",          x = 0.50, y =.8,
          gp = gpar(fontface = "bold", fontsize = 16))
grid.text(n_ovl,              x = 0.50, y = 0.75,
          gp = gpar(fontface = "bold", fontsize = 13))

grid.text("Age-associated",   x = 0.75, y = 0.8,
          gp = gpar(fontface = "bold", fontsize = 16))
grid.text(n_age,              x = 0.75, y = 0.75,
          gp = gpar(fontface = "bold", fontsize = 13))

## 4b.  SUBSET NAMES  (larger, now **bold**) -----------------
grid.text(str_wrap(paste(titre_only, collapse = ", "), width = 35),
          x = 0.25, y = 0.55, hjust = 0.5,
          gp = gpar(fontface = "bold", fontsize = 11))    # ↑ bold + +size
grid.text(str_wrap(paste(age_only,   collapse = ", "), width = 35),
          x = 0.75, y = 0.55, hjust = 0.5,
          gp = gpar(fontface = "bold", fontsize = 11))
grid.text(str_wrap(paste(overlap,    collapse = ", "), width = 35),
          x = 0.50, y = 0.40, hjust = 0.5,
          gp = gpar(fontface = "bold", fontsize = 11))

# ── 5.  Save PNG (unchanged) ──────────────────────────────
# manual save, pdf, landscape, h= 7in w = 11 in




#######################################################################
#  Combined network (T1-T3)  +  Louvain modules  +  node parsing
#######################################################################
suppressPackageStartupMessages({
  library(tidyverse); library(igraph); library(ppcor)
})

# ── 0.  FILES ----------------------------------------------------------
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/abTitre_correlated/SigSubsets_prev40_CV25_rho55.csv"
age_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/Flow/Bcell/fdr_adj/UniVar_screen_sig_fdr_adj.csv"
rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
#out_dir    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/Louvain_analysis/20250729"
out_dir    <-"/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/Residuals_troubleshooting/Bcells"#Residuals troubleshooting
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1.  COLLECT subset@TP + Category -----------------------------------
sub_tbl <- bind_rows(
  read_csv(age_csv,   show_col_types = FALSE) %>% mutate(Category = "Age-only"),
  read_csv(titre_csv, show_col_types = FALSE) %>% mutate(Category = "Titre-only")
) %>% 
  mutate(Category = if_else(duplicated(subset) | duplicated(subset, fromLast = TRUE),
                            "Overlap", Category)) %>% 
  select(subset, tp = tp_subset, Category, rho, n) %>%      # keep rho & n
  distinct() %>%                                            # still has dups
  mutate(label = paste0(subset, "@", tp)) %>%
  
  ## ── NEW 3-liner: collapse duplicates on `label` ─────────────────────
  group_by(label) %>%                                       # ① per label
  arrange(                                                  # ② prioritise row
    factor(Category, c("Overlap", "Titre-only", "Age-only")), #   Overlap > …
    desc(abs(rho))                                          #   then strongest |ρ|
  ) %>% 
  slice(1) %>% ungroup()                                    # ③ keep winner



# ── 2.  LOAD matrices & helper ----------------------------------------
load(rdata_file)                       # pctParent, popCounts, design
pctParent <- matrices$pctParent
popCounts <- matrices$popCounts
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
grp_col   <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

get_vec <- function(sid, tp) {
  tibble(sampleName = colnames(pctParent),
         val  = as.numeric(pctParent[sid, ]),
         pop  = as.numeric(popCounts[sid, ])) %>%
    left_join(design, by = "sampleName") %>%
    filter(timePoint == tp, .data[[grp_col]] == "Control", pop > 10) %>%
    dplyr::select(khorLabId, val)
}
## put this right after you define get_vec(), BEFORE you build mat_list
# 
# titre_only_tbl <- sub_tbl %>%                       # 1) pick out Titre-only rows
#   filter(Category == "Titre-only")
# 
# titre_only_tbl$ctrl_n_above10 <- pmap_int(          # 2) count donors that pass pop>10
#   list(titre_only_tbl$subset, titre_only_tbl$tp),
#   \(sid, tp) nrow(get_vec(sid, tp))
# )
# 
# print(titre_only_tbl %>% dplyr::select(subset, tp, ctrl_n_above10) %>% arrange(ctrl_n_above10))

## What labels are NOT present as row-names in pctParent?
missing_rows <- setdiff(titre_only_tbl$subset, rownames(pctParent))
length(missing_rows)                       # how many mismatches?
print(missing_rows[1:20])                  # peek at some, if any


# build donor × subset matrix
mat_list <- pmap(list(sub_tbl$subset, sub_tbl$tp), get_vec)
mat_df   <- reduce(mat_list, full_join, by = "khorLabId") %>%
  column_to_rownames("khorLabId")
colnames(mat_df) <- sub_tbl$label
cat("Subsets before filtering:", ncol(mat_df), "\n")
print(setdiff(sub_tbl$label, colnames(mat_df)))
# how many donors survive *after* the Control + pop>10 gate?
# n_ctrl <- design %>% filter(.data[[grp_col]] == "Control") %>% nrow()
# 
# keepers <- map2_int(sub_tbl$subset, sub_tbl$tp,
#                     ~sum(!is.na(get_vec(.x, .y)$val)))
# sub_tbl$ctrl_present <- keepers
# 
# sub_tbl %>% 
#   filter(Category == "Titre-only") %>% 
#   select(subset, tp, ctrl_present) %>% 
#   arrange(ctrl_present) %>% 
#   print(n = Inf)


# keep columns with ≥3 donors
mat_df <- mat_df[ , colSums(!is.na(mat_df)) >= 3 ]
# keep donors with ≥20 % usable cols
mat_df <- mat_df[rowMeans(!is.na(mat_df)) >= 0.20, ]
stopifnot(nrow(mat_df) >= 3, ncol(mat_df) >= 3)
table(sub_tbl$Category[sub_tbl$label %in% colnames(mat_df)])
# Or a prettier breakdown:
sub_tbl %>% 
  mutate(in_matrix = label %in% colnames(mat_df)) %>% 
  count(Category, in_matrix)

# ── 3.  SUBSET-by-subset Spearman |ρ| ---------------------------------
mat_cor <- cor(mat_df, use = "pairwise.complete.obs", method = "spearman")
# keep the current column order and set those names on the vertices
adj_mat <- abs(cor(mat_df, use = "pairwise.complete.obs", method = "spearman")) > 0.60

g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", diag = FALSE)
V(g)$name <- colnames(mat_df)      # ← **add this line**

cl <- cluster_louvain(g)



# ── 3b.  Count edges per module ---------------------------------------
edges <- igraph::as_data_frame(g, what = "edges")

edge_count_tbl <- edges %>%
  mutate(
    Module_from = as.integer(membership(cl)[from]),  # base‑integer
    Module_to   = as.integer(membership(cl)[to])
  ) %>%
  filter(Module_from == Module_to) %>%               # intra‑module only
  count(Module_from, name = "n_edges") %>%           # tally
  rename(Module = Module_from) %>%
  arrange(Module)


print(edge_count_tbl)

# ── 4.  Merge edge counts into node‑level table & write ----------------
module_tbl <- tibble(
  label  = names(membership(cl)),
  Module = as.integer(membership(cl))              # drop the class here too
) %>%
  left_join(sub_tbl,       by = "label") %>%         # tp, Category, rho, n …
  left_join(edge_count_tbl, by = "Module")           # adds n_edges
## 1 – How many duplicate column names made it into the matrix?
sum(duplicated(colnames(mat_df)))        # should be > 0 right now

## 2 – Collapse duplicates if you want one node per subset@TP
sub_tbl_unique <- module_tbl %>% 
  arrange(label, desc(abs(rho))) %>%     # pick the strongest |rho|
  distinct(label, .keep_all = TRUE)


write_csv(module_tbl,
          file.path(out_dir,
                    "Bcell_age_and_AbTitre_Combined_Louvain_modules.csv"))


#################################################################
#  Pretty network plot   •   nodes = subset@TP   •   Louvain mods
#################################################################
suppressPackageStartupMessages({
  library(igraph);  library(tidygraph);  library(ggraph);  library(ggrepel)
  library(tidyverse)
})

# g  = graph object you already created
# module_tbl = tibble(label, Module, Category, tp) from previous step

## 1.  Attach Module and Category *after* the Louvain call
mod_lookup <- module_tbl$Module
names(mod_lookup) <- module_tbl$label        # name → module number

V(g)$Module   <- mod_lookup[ V(g)$name ]     # NA if a name is missing
V(g)$Category <- module_tbl$Category[ match(V(g)$name, module_tbl$label) ]

## 2.  Convert to tidygraph
tg <- as_tbl_graph(g) %>% 
  mutate(
    Degree   = centrality_degree(),
    Module   = factor(Module),                 # now real factors
    Category = factor(Category,
                      levels = c("Age-only","Overlap","Titre-only"))
  )

## 3.  Build palettes – protect against the all-NA case
mod_levels <- sort(unique(na.omit(tg$Module)))
pal_mod <- if (length(mod_levels) > 0) {
  setNames(scales::hue_pal()(length(mod_levels)), mod_levels)
} else {
  setNames("#444444", "NA")               # single grey fallback
}

## --- 4.  Plot ------------------------------------------------
p <- ggraph(tg, layout = "fr") +
  geom_edge_link(colour = "grey80", width = 0.3, alpha = 0.7) +
  
  # node circles: fill *and* border by Module colour
  geom_node_point(aes(size = Degree,
                      fill  = Module,
                      colour = Module),
                  shape = 21, stroke = 0.6) +
  
  # node labels: always black text
  geom_node_text(aes(label = name),
                 colour = "black",
                 repel  = TRUE, size = 3, fontface = "bold") +
  
  # legends / scales – let ggplot choose colours automatically
  scale_size(range = c(2, 8), guide = "none") +
  scale_fill_discrete(name = "Module") +   # auto colours, circle in legend
  scale_colour_discrete(guide = "none") +  # border uses same colours, no extra legend
  theme_void()

print(p)


## ── 5.  Save high-res ---------------------------------------------------
plot_dir<-"/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/custom_plots_RG_2025_06/flow/Residuals_troubleshooting/Bcells"
ggsave(filename = file.path(plot_dir, "CORRECTED_20250731_Louvain_analysis_Bcell_network_Louvain.png"),
       plot     = p,
       width    = 8, height = 6, dpi = 600)

miss <- setdiff(V(g)$name, sub_tbl$label)
if (length(miss) > 0) print(miss)   # should be character(0)


# ── 4.  PARSE terminal / modifiers ------------------------------------
## this is where term / mo analysis nodes starts
## 0.   Re-source the new parser  ---------------------------------
parse_parts <- function(s){
  parts <- str_split(str_remove(s, "^antigen-specific/"), "/", simplify = TRUE)
  parts <- na_if(parts, "")          # "" → NA
  tibble(
    terminal = parts[, 1],
    mod1     = parts[, 2],
    mod2     = parts[, 3]
  )
}

## 1.   Rebuild the table *after* the new parser is in memory ----
parts_tbl <- module_tbl %>%
  separate(label, into = c("subsetX","tpX"), sep = "@", remove = FALSE) %>%
  bind_cols(parse_parts(.$subset))          # now "" are already NA

parts_tbl %>% filter(mod1 == "" | mod2 == "")
# A tibble: 0 × …


# --- 5.  TOP-N summary per Category ----------------------------------
top_n_freq <- function(tbl, col, n = 3){
  tbl %>% filter(!is.na(.data[[col]])) %>%       # drops "" now converted to NA
    count(.data[[col]], sort = TRUE, name = "Freq") %>% 
    slice_head(n = n)
}


summary_list <- map(c("Age-only","Overlap","Titre-only"), \(cat){
  tib <- parts_tbl %>% filter(Category == cat)
  list(
    Terminal  = top_n_freq(tib, "terminal"),
    Modifier1 = top_n_freq(tib, "mod1"),
    Modifier2 = top_n_freq(tib, "mod2")
  )
}) %>% setNames(c("Age-only","Overlap","Titre-only"))

# print to console
for (cat in names(summary_list)) {
  cat("\n=== ", cat, " ===\n", sep = "")
  print(summary_list[[cat]]$Terminal)
  print(summary_list[[cat]]$Modifier1)
  print(summary_list[[cat]]$Modifier2)
}
# nodes per module
node_count <- table(membership(cl))

# expected max edges if the module were a complete graph
exp_max <- node_count * (node_count - 1) / 2         

# compare with what you recorded
edge_count_tbl %>% 
  mutate(nodes = node_count[as.character(Module)],
         max_complete = exp_max[as.character(Module)]) %>% 
  arrange(Module)

#optional: export each table if you like
walk2(summary_list, names(summary_list), \(lst, nm){
  walk2(lst, names(lst), \(df, label){
    write_csv(df, file.path(out_dir, paste0("Top_", label, "_", nm, ".csv")))
  })
})



###### table of markers per module ########
# 0. read Louvain output -------------------------------------------------
library(gt)
mod_tbl <- readr::read_csv(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/Residuals_troubleshooting/Bcells/Bcell_age_and_AbTitre_Combined_Louvain_modules.csv",
  show_col_types = FALSE
)

# 1. split subset names --------------------------------------------------
parse_parts <- function(v){
  parts <- stringr::str_split(stringr::str_remove(v, "^antigen-specific/"),
                              "/", simplify = TRUE)
  parts <- dplyr::na_if(parts, "")
  tibble::tibble(
    terminal = parts[,1],
    mod1     = parts[,2],
    mod2     = parts[,3]
  )
}

mod_long <- dplyr::bind_cols(mod_tbl, parse_parts(mod_tbl$subset))
# columns:  label | Module | Category | subset | terminal | mod1 | mod2

# 2. helper that ALWAYS returns one scalar -------------------------------
top3_vec <- function(x, n = 3){
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  paste(names(sort(table(x), decreasing = TRUE))[1:min(n, length(unique(x)))],
        collapse = ", ")
}

# 3. per-module summary --------------------------------------------------
summary_by_mod <- mod_long %>% 
  dplyr::group_by(Module) %>% 
  dplyr::summarise(
    n_subsets    = dplyr::n(),
    top_terminal = top3_vec(terminal),
    top_mod1     = top3_vec(mod1),
    top_mod2     = top3_vec(mod2),
    .groups = "drop"
  )

print(summary_by_mod)

# ── 4. pretty table: one block per Module ───────────────────
gt_out <- mod_long %>% 
  arrange(Module, subset) %>% 
  ## keep the columns the user asked for  ↓↓↓
  dplyr::select(Module, subset, tp, Category, rho, n) %>%          # NEW
  gt(groupname_col = "Module") %>% 
  tab_header(title = md("**Louvain Modules & Phenotypic Summaries**")) %>% 
  
  summary_rows(
    groups  = TRUE,
    columns = subset,
    fns = list(
      `  • Terminal (top-3)`  = \(x) 
      paste0("  • Terminal (top-3): ",
             top3_vec(parse_parts(x)$terminal)),
      `  • Modifier 1 (top-3)` = \(x) 
      paste0("  • Modifier 1 (top-3): ",
             top3_vec(parse_parts(x)$mod1)),
      `  • Modifier 2 (top-3)` = \(x) 
      paste0("  • Modifier 2 (top-3): ",
             top3_vec(parse_parts(x)$mod2))
    )
  ) %>% 
  cols_label(
    subset   = "Subset",
    tp       = "Time‑point",        # NEW
    Category = "Category",          # NEW
    rho      = "ρ",                 # NEW
    n        = "n"                  # NEW
  ) %>% 
  tab_options(table.width = pct(100),
              row_group.font.weight = "bold")

gt_out  
out_png <- file.path(out_dir, "complete_summary_of_subsets_by_Module.png")
gtsave(gt_out, out_png, expand = 5)      # requires {webshot2}

# ###### summary table of just terminal and modifiers most frequent for each module
# 
# library(gt)          # if not already loaded
# 
# # ----- 0. decide where to put it ----------------------------------------
# out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Bcell/2025_07_16l"  # or wherever
# if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
# 
# # ----- 1. build the summary-only table ----------------------------------
# tbl <- summary_by_mod %>% 
#   transmute(
#     Module,
#     `Terminal (top-3)`  = top_terminal,
#     `Modifier 1 (top-3)` = top_mod1,
#     `Modifier 2 (top-3)` = top_mod2
#   ) %>% 
#   gt() %>% 
#   tab_header(title = md("**Top Phenotypic Markers per Louvain Module**")) %>% 
#   tab_options(table.width = pct(60),
#               column_labels.font.weight = "bold")
# 
# # ----- 2. export ---------------------------------------------------------
# out_png <- file.path(out_dir, "module_marker_summary.png")
# gtsave(tbl, out_png, expand = 5)     # PNG via webshot2 + phantomJS
# 
# # optional: other formats — just swap the extension
# #gtsave(tbl, file.path(out_dir, "module_marker_summary.pdf"))
# 
# 
# cat("✓ Table saved →", out_png, "\n")
