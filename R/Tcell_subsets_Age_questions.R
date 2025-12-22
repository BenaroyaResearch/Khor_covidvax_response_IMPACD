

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
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_abTitre_only_UniVar_screen_sig.csv"
age_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/Flow/Tcell/2025_07_22/CD4O+_ageSubsets_v_abTitre_UniVar_screen_sig_NOT_fdr_adj.csv"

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
n_titre <- length(titre_sets)
n_age   <- length(age_sets)
n_ovl <- length(overlap)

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




#######################################################################
#  Combined network (T1-T3)  +  Louvain modules  +  node parsing
#######################################################################
library(tidyverse)   # loads dplyr, readr, stringr, ggplot2, magrittr, etc.
# or
library(dplyr)       # brings in %>% via dplyr’s re-export
# or
library(magrittr)    # just the pipe (and a few helpers)
suppressPackageStartupMessages({
  library(tidyverse); library(igraph); library(ppcor)
})

# ── 0.  FILES ----------------------------------------------------------
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_abTitre_only_UniVar_screen_sig.csv"
age_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/Flow/Tcell/2025_07_22/CD4O+_ageSubsets_v_abTitre_UniVar_screen_sig_NOT_fdr_adj.csv"


rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"
out_dir    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_29"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1.  COLLECT subset@TP + Category -----------------------------------
sub_tbl <- bind_rows(
  read_csv(age_csv,   show_col_types = FALSE) %>% mutate(Category = "Age-only"),
  read_csv(titre_csv, show_col_types = FALSE) %>% mutate(Category = "Titre-only")
) %>%
  mutate(Category = if_else(duplicated(subset) | duplicated(subset, fromLast = TRUE),
                            "Overlap", Category)) %>%
  dplyr::select(subset, tp = tp_subset, Category) %>%
  distinct() %>%
  mutate(label = paste0(subset, "@", tp))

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
    filter(conditionLong == "spike") %>%          # ← add this line
    filter(timePoint == tp, .data[[grp_col]] == "Control", pop > 10) %>%
    dplyr::select(khorLabId, val)%>%
    group_by(khorLabId) %>%                # ← ADD THIS BLOCK
    summarise(val = mean(val), .groups = "drop")
}

# build donor × subset matrix
mat_list <- pmap(list(sub_tbl$subset, sub_tbl$tp), get_vec)
mat_df <- reduce(
  mat_list[-1],
  ~ left_join(.x, .y, by = "khorLabId", keep = FALSE),
  .init = mat_list[[1]])
# ) %>%
#   column_to_rownames("khorLabId")
mat_df <- mat_df %>%
  filter(!is.na(khorLabId)) %>%              # strip any leftover NAs
  distinct(khorLabId, .keep_all = TRUE) %>%  # enforce uniqueness
  column_to_rownames("khorLabId")

stopifnot(!anyDuplicated(rownames(mat_df)))

colnames(mat_df) <- sub_tbl$label

# keep columns with ≥3 donors
mat_df <- mat_df[ , colSums(!is.na(mat_df)) >= 3 ]
# keep donors with ≥20 % usable cols
mat_df <- mat_df[rowMeans(!is.na(mat_df)) >= 0.20, ]
stopifnot(nrow(mat_df) >= 3, ncol(mat_df) >= 3)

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

write_csv(module_tbl, file.path(out_dir, "CD4RO+_age_and_abTitre_Combined_Louvain_modules.csv"))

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
ggsave(filename = file.path(out_dir, "Tcell_network_Louvain.png"),
       plot     = p,
       width    = 8, height = 6, dpi = 600)

miss <- setdiff(V(g)$name, sub_tbl$label)
if (length(miss) > 0) print(miss)   # should be character(0)


# ── 4.  PARSE terminal / modifiers ------------------------------------
## this is where term / mo analysis nodes starts
## 0.   Re-source the new parser  ---------------------------------
parse_parts <- function(s){
  parts <- stringr::str_split(
    stringr::str_remove(s, "^CD4RO\\+/antigen_specific/"), # ← CHANGED
    "/", simplify = TRUE)
  parts <- dplyr::na_if(parts, "")          # "" → NA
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

#optional: export each table if you like
walk2(summary_list, names(summary_list), \(lst, nm){
  walk2(lst, names(lst), \(df, label){
    write_csv(df, file.path(out_dir, paste0("Top_", label, "_", nm, ".csv")))
  })
})


# ------------------------------------------------------------------------
#  INPUT:  `summary_list` created in your script
#          (each element contains Terminal / Modifier1 / Modifier2 tibbles)
#  OUTPUT: nicely formatted gt table on-screen  +  optional PNG export
# ------------------------------------------------------------------------
library(tidyverse)
library(gt)
#install.packages("gt")
# 1. bind everything into one long data-frame ----------------------------
summary_tbl <- imap_dfr(
  summary_list,
  ~ .x %>% bind_rows(.id = "Type") %>%          # Type = Terminal / Modifier1 / Modifier2
    mutate(Category = .y),                    # Age-only / Overlap / Titre-only
  .id = NULL
) %>%                                           
  # remove any rows produced by empty (all-NA) groups
  filter(!is.na(Type))

summary_tbl <- parts_tbl %>%
  pivot_longer(c(terminal, mod1, mod2),
               names_to  = "Type",
               values_to = "Marker") %>%
  mutate(                                      # ────── NEW ──────
    Marker = na_if(trimws(Marker), ""),        # ""  → NA
    Type   = recode(Type,
                    terminal = "Terminal node",
                    mod1     = "Modifier 1",
                    mod2     = "Modifier 2")
  ) %>%
  filter(!is.na(Marker)) %>%                  # drops the former blanks
  count(Category, Type, Marker, name = "Freq", sort = TRUE) %>%
  group_by(Category, Type) %>%
  slice_max(Freq, n = 3, with_ties = FALSE) %>%   # exactly 3 per block
  ungroup() %>%
  mutate(
    Category = factor(Category,
                      levels = c("Age-only","Overlap","Titre-only")),
    Type     = factor(Type,
                      levels = c("Terminal node",
                                 "Modifier 1",
                                 "Modifier 2"))
  )

## 2 ── pretty GT table (unchanged) --------------------------------------
gt_out <- summary_tbl %>%
  arrange(Category, Type, desc(Freq)) %>%
  gt(groupname_col = "Category") %>%
  tab_header(
    title    = md("**Most Frequent Markers in Each Subset Group**"),
    subtitle = "Top-3 by raw count; empty modifiers excluded"
  ) %>%
  cols_label(Type = "", Marker = "Marker", Freq = "Count") %>%
  tab_style(
    style     = cell_fill(color = "#f2f2f2"),
    locations = cells_column_labels(columns = Type)
  ) %>%
  tab_options(
    table.width               = pct(80),
    column_labels.font.weight = "bold",
    row_group.font.weight     = "bold",
    data_row.padding          = px(2)
  )

## 3 ── export -----------------------------------------------------------
out_png <- file.path(out_dir, "top_markers_by_category.png")
gtsave(gt_out, out_png, expand = 5)      # requires {webshot2}

cat("✓ Table saved →", out_png, "\n")



###### table of markers per module ########
# 0. read Louvain output -------------------------------------------------
mod_tbl <- readr::read_csv(
  "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_age_and_abTitre_Combined_Louvain_modules.csv",
  show_col_types = FALSE
)
# --- NEW: bring in rho & n from the two correlation screens ----
titre_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_abTitre_only_UniVar_screen_sig.csv"
age_csv   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/Flow/Tcell/2025_07_22/CD4O+_ageSubsets_v_abTitre_UniVar_screen_sig_NOT_fdr_adj.csv"


rho_tbl <- bind_rows(
  read_csv(titre_csv, show_col_types = FALSE),
  read_csv(age_csv,   show_col_types = FALSE)
) %>%                       # combine the two screens
  dplyr::select(subset, tp_subset, rho, n) %>%          # keep only what we need
  distinct(subset, tp_subset, .keep_all = TRUE)  # ← NEW: keep 1 row/key

# 1. split subset names --------------------------------------------------
parse_parts <- function(v){
  # strip the first two segments: "CD4RO+" and "antigen_specific"
  core   <- stringr::str_remove(v, "^[^/]+/[^/]+/")     # zap up‑to the 2nd “/”
  parts  <- stringr::str_split(core, "/", simplify = TRUE)
  parts  <- dplyr::na_if(parts, "")
  tibble::tibble(
    terminal = parts[, 1],
    mod1     = parts[, 2],
    mod2     = parts[, 3]
  )
}

mod_long <- bind_cols(mod_tbl, parse_parts(mod_tbl$subset)) %>% 
  left_join(rho_tbl,
            by     = c("subset", "tp" = "tp_subset"),
            suffix = c("", ".new")) %>%      # ← keep Louvain cols bare
  mutate(                                     # ← merge the two sources
    rho = coalesce(rho.new, rho),
    n   = coalesce(n.new,  n)
  ) %>%
  select(-ends_with(".new"))                  # ← clean‑up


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
  select(Module, subset, tp, Category, rho, n) %>%   # ← add tp & Category
  gt(groupname_col = "Module") %>% 
  tab_header(title = md("**Louvain Modules & Phenotypic Summaries**")) %>% 
  
  summary_rows(
    groups  = TRUE,               # do every row-group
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
    subset = "Subset (time‑point suffix kept)",
    tp       = "TP",          # ← new column label
    Category = "Category",    # ← new column label
    rho    = "ρ",          # ← NEW: show Spearman rho
    n      = "N"           # ← NEW: subject count
  ) %>% 
  tab_options(table.width = pct(100),
              row_group.font.weight = "bold")


gt_out <- gt_out %>% 
  cols_label(subset = "Subset (time-point suffix kept)") %>% 
  tab_options(table.width = pct(100),
              row_group.font.weight = "bold")

gt_out  
out_png <- file.path(out_dir, "complete_summary_of_subsets_by_Module.png")
gtsave(gt_out, out_png, expand = 5)      # requires {webshot2}

###### summary table of just terminal and modifiers most frequent for each module

library(gt)          # if not already loaded

# ----- 0. decide where to put it ----------------------------------------
out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/Tcell"  # or wherever
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ----- 1. build the summary-only table ----------------------------------
tbl <- summary_by_mod %>% 
  transmute(
    Module,
    `Terminal (top-3)`  = top_terminal,
    `Modifier 1 (top-3)` = top_mod1,
    `Modifier 2 (top-3)` = top_mod2
  ) %>% 
  gt() %>% 
  tab_header(title = md("**Top Phenotypic Markers per Louvain Module**")) %>% 
  tab_options(table.width = pct(60),
              column_labels.font.weight = "bold")

# ----- 2. export ---------------------------------------------------------
out_png <- file.path(out_dir, "TCell_module_marker_summary.png")
gtsave(tbl, out_png, expand = 5)     # PNG via webshot2 + phantomJS

# optional: other formats — just swap the extension
#gtsave(tbl, file.path(out_dir, "module_marker_summary.pdf"))


cat("✓ Table saved →", out_png, "\n")
