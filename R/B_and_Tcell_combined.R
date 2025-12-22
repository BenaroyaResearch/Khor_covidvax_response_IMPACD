library(ggplot2)
library(ggraph)
library(igraph)
library(gt)
library(dplyr)
library(tidyverse)

##──────────────────────── 0. SET UP PATHS ────────────────────────────────
b_rdata   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
t_rdata   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata"

out_plot  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/vax_response/Flow/B_andTcell_combined/20250728"
out_res   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/B_and_Tcell_combined/20250728"
dir.create(out_plot,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_res,   recursive = TRUE, showWarnings = FALSE)

subset_tps   <- c("T1","T2","T3")      # analyse same‑TP pairs only
rho_cut      <- 0.60                   # |ρ| threshold
min_donors   <- 3                      # at least this many donors per pair
## ─────────────────────── NEW: read vetted subset lists ──────────────────────
b_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Bcell/Louvain_analysis/Bcell_age_and_AbTitre_Combined_Louvain_modules.csv"
t_csv <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/Flow/Tcell/2025_07_22/CD4RO+_age_and_abTitre_Combined_Louvain_modules.csv"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"  # Spike-IgG titres



b_tbl <- read_csv(b_csv, show_col_types = FALSE) %>%
  select(subset, tp, Category) %>% distinct()      # ← add Category

t_tbl <- read_csv(t_csv, show_col_types = FALSE) %>%
  select(subset, tp, Category) %>% distinct()      # ← add Category



##──────────────────────── 1. LOAD B‑CELL DATA ────────────────────────────
load(b_rdata)
b_pct  <- matrices$pctParent
b_cnt  <- matrices$popCounts
b_des  <- matrices$design %>% mutate(across(where(is.character), trimws))
b_grp  <- if ("patientType" %in% names(b_des)) "patientType" else "studyGroup"

## keep only antigen‑specific rows (as in your earlier code) --------------
## keep only the vetted B‑cell subsets
b_ids <- intersect(b_tbl$subset, rownames(b_pct))   # ← NEW single line

##──────────────────────── 2. LOAD T‑CELL DATA ────────────────────────────
load(t_rdata)
t_pct  <- matrices$pctParent
t_cnt  <- matrices$popCounts
t_des  <- matrices$design %>% mutate(across(where(is.character), trimws))
t_grp  <- if ("patientType" %in% names(t_des)) "patientType" else "studyGroup"

## keep only the vetted T‑cell subsets
t_ids <- intersect(t_tbl$subset, rownames(t_pct))   # ← NEW single line
##──────────────────────── 3. HELPER TO FETCH A VECTOR FOR ONE SUBSET ─────
pull_vec <- function(mat, cnt, des, grp, sid, tp){
  tibble(sampleName = colnames(mat),
         val        = as.numeric(mat[sid, ]),
         pop        = as.numeric(cnt[sid, ])) %>%
    left_join(des, by = "sampleName") %>%
    filter(timePoint == tp, .data[[grp]] == "Control", pop > 10) %>%
    transmute(khorLabId, val) %>%
    group_by(khorLabId) %>%                          # ← NEW
    summarise(val = mean(val), .groups = "drop")     # ← NEW
}

##──────────────────────── 4. BUILD ALL CROSS‑CELL‑TYPE CORRELATIONS ──────
# keep ONLY B subsets that belong to this tp
all_pairs <- list()

for (tp in subset_tps) {
  
  b_in_tp <- b_tbl$subset[b_tbl$tp == tp]   # ← now “tp” is defined
  t_in_tp <- t_tbl$subset[t_tbl$tp == tp]
  

if (length(b_in_tp) == 0 || length(t_in_tp) == 0) next  # nothing to correlate

  b_mat <- purrr::map(
    b_in_tp,
    ~pull_vec(b_pct,b_cnt,b_des,b_grp,.x,tp) %>%       # one column tibble
      dplyr::rename(!! .x := val)                      # name it by subset
  ) %>% 
    purrr::reduce(full_join, by = "khorLabId") %>% 
    tibble::column_to_rownames("khorLabId")              # colnames already right
  
  t_mat <- purrr::map(
    t_in_tp,
    ~pull_vec(t_pct,t_cnt,t_des,t_grp,.x,tp) %>%
      dplyr::rename(!! .x := val)
  ) %>% 
    purrr::reduce(full_join, by = "khorLabId") %>% 
    tibble::column_to_rownames("khorLabId")
  
  

  
  # restrict to donors present in BOTH
  common <- intersect(rownames(b_mat), rownames(t_mat))
  if (length(common) < min_donors) next
  b_mat <- b_mat[common, , drop = FALSE]
  t_mat <- t_mat[common, , drop = FALSE]
  
  ## ---------- NEW inner‑loop that only uses existing columns ----------
  b_cols <- colnames(b_mat)
  t_cols <- colnames(t_mat)
  
  for (i in seq_along(b_cols)) {
    for (j in seq_along(t_cols)) {
      x <- b_mat[, b_cols[i]]
      y <- t_mat[, t_cols[j]]
      keep <- complete.cases(x, y)
      if (sum(keep) < min_donors ||
          sd(x[keep]) == 0 || sd(y[keep]) == 0) next
      ct <- cor.test(x[keep], y[keep], method = "spearman")
      all_pairs[[length(all_pairs) + 1]] <- tibble(
        B_subset  = b_cols[i],
        T_subset  = t_cols[j],
        timePoint = tp,
        n         = sum(keep),
        rho       = unname(ct$estimate),
        pval      = ct$p.value
      )
    }
  }
}


## ---------- attach category info before writing CSV ----------
pair_tbl <- bind_rows(all_pairs) %>%
  mutate(fdr = p.adjust(pval, method = "BH")) %>%
  filter(abs(rho) >= rho_cut, pval < 0.05) %>%          # keep your relaxed gate
  left_join(b_tbl %>% select(B_subset = subset, B_category = Category),
            by = "B_subset") %>%                        # add B‑cell category
  left_join(t_tbl %>% select(T_subset = subset, T_category = Category),
            by = "T_subset")                            # add T‑cell category

write_csv(pair_tbl,
          file.path(out_res, "B_T_cross_compartment_sig_pairs.csv"))

##──────────────────────── 5. QUICK NETWORK PNG ───────────────────────────

## choose a looser rho gate *before* you build pair_tbl
# rho_cut <- 0.30    # ← set it here
# 
pair_tbl <- bind_rows(all_pairs) %>%
  filter(abs(rho) >= rho_cut, pval < 0.05)
# pair_tbl <- bind_rows(all_pairs) %>%
#   filter(pval < 0.05)             # ← removed abs(rho) >= rho_cut

if (nrow(pair_tbl)) {
  g <- graph_from_data_frame(pair_tbl %>% select(B_subset, T_subset, rho),
                             directed = FALSE)
  V(g)$type <- ifelse(V(g)$name %in% b_ids, "B‑cell", "T‑cell")
  
  net_plot <- ggraph(g, layout = "fr") +
    geom_edge_link(aes(width = abs(rho), colour = rho), show.legend = FALSE) +
    geom_node_point(aes(shape = type), size = 4) +
    geom_node_text(aes(label = name), repel = TRUE, size = 2) +
    scale_edge_width(range = c(0.2, 2)) +
    theme_void()
  
  ggsave(file.path(out_plot, "B_T_sig_network.png"),
         plot = net_plot, width = 9, height = 6, dpi = 300)   # ← single line
}



##──────────────────────── TABLE AND ANNOTATED NETWORK FIGURE──────────────────────


## 1. run Louvain instead of components ----------------------

## ── 0.   bring back the category columns  ─────────────────────────────
pair_tbl <- pair_tbl %>%                     # original 19‑row tibble
  left_join(b_tbl %>%                        # add B_category
              select(subset, B_category = Category),
            by = c("B_subset" = "subset")) %>%
  left_join(t_tbl %>%                        # add T_category
              select(subset, T_category = Category),
            by = c("T_subset" = "subset"))

## ── 1.   build graph with raw edges (still no clique yet) ─────────────
g <- graph_from_data_frame(
  pair_tbl %>% select(B_subset, T_subset, rho), 
  directed = FALSE)

V(g)$type <- ifelse(V(g)$name %in% b_ids, "B‑cell", "T‑cell")
V(g)$Category <- ifelse(V(g)$name %in% pair_tbl$B_subset,
                        pair_tbl$B_category[match(V(g)$name, pair_tbl$B_subset)],
                        pair_tbl$T_category[match(V(g)$name, pair_tbl$T_subset)])

## ── 2.   Louvain, add clique, rebuild edge_df … (unchanged) ───────────
comm_id <- cluster_louvain(g)$membership
names(comm_id) <- V(g)$name

pair_tbl <- pair_tbl %>% mutate(clique = comm_id[B_subset])

edge_df  <- pair_tbl %>% select(B_subset, T_subset, rho, clique)
g        <- graph_from_data_frame(edge_df, directed = FALSE)


summary_tbl <- pair_tbl %>% 
  group_by(clique) %>% 
  summarise(
    N_edges   = n(),
    n_donors  = max(n),                            # ← single “n” you asked for
    B_nodes   = paste(unique(B_subset),  collapse = "; "),
    T_nodes   = paste(unique(T_subset),  collapse = "; "),
    B_cats    = paste(unique(B_category), collapse = ", "),
    T_cats    = paste(unique(T_category), collapse = ", "),
    min_rho   = round(min(rho), 2),
    max_rho   = round(max(rho), 2),
    .groups   = "drop"
  ) %>% 
  arrange(desc(N_edges))





gt_tbl <- summary_tbl %>% 
  gt() %>% 
  tab_header(
    title    = md("**Cross‑compartment cliques (B ↔ T)**"),
    subtitle = "Edges with p < 0.05"
  ) %>% 
  cols_label(
    clique   = "Clique ID",
    N_edges  = "# Edges",
    n_donors = "n donors",        # ← shows that one number
    B_nodes  = "B‑cell nodes",
    T_nodes  = "T‑cell nodes",
    B_cats   = "B category",
    T_cats   = "T category",
    min_rho  = "min ρ",
    max_rho  = "max ρ"
  ) %>% 
  tab_options(table.width = pct(100))

gtsave(
  gt_tbl,
  filename = file.path(out_plot, "B_T_clique_summary.png"),
  expand   = 5,
  vwidth   = 1800,
  vheight  = 650
)

gtsave(
  gt_tbl,
  filename = file.path(out_plot, "B_T_clique_summary.png"),
  expand   = 5,
  vwidth   = 1600,   # ← NEW: widen the virtual browser window
  vheight  = 600
)



## 5. annotated network plot (clique colour) -----------------


## importance = degree  (pick another centrality if you prefer)
V(g)$importance <- degree(g)

net_plot <- ggraph(g, layout = "fr") +
  geom_edge_link(aes(colour = factor(clique)),   # ← wrap in factor()
                 width = .8) +                  # keep legend ON
  geom_node_point(aes(size = importance,
                      fill = Category),
                  shape = 21, colour = "black") +
  geom_node_text(aes(label = name), repel = TRUE, size = 2) +
  scale_size(range = c(3, 9), guide = "none") +
  scale_fill_manual(values = c("Overlap"   = "#66c2a5",
                               "Titre-only"= "#fc8d62",
                               "Age-only"  = "#8da0cb"),
                    name = "Category") +        # keep Category legend
  scale_colour_brewer(palette = "Set2",
                      name = "Clique") +        # now discrete
  theme_void()


ggsave(file.path(out_plot, "B_T_sig_network_annotated.png"),
       plot = net_plot, width = 9, height = 6, dpi = 300)

##──────────────────────── HOW DOES CLIQUE / MODULE INFLUENCE T3 AB TITRE?──────────────────────
## helper: yank trailing AL### once for everything ------------------------
get_al <- function(x) sub(".*_(AL\\d{3})$", "\\1", x)   # returns AL001, AL002…

## ──────────────── 1. LOAD B‑CELL DATA  (unchanged paths) ───────────────
load(b_rdata)
b_pct  <- matrices$pctParent
b_cnt  <- matrices$popCounts
b_des  <- matrices$design %>%
  mutate(across(where(is.character), trimws),
         sampleName = get_al(sampleName))     # <- NEW
colnames(b_pct) <- get_al(colnames(b_pct))              # <- NEW
colnames(b_cnt) <- get_al(colnames(b_cnt))              # <- NEW
b_grp <- if ("patientType" %in% names(b_des)) "patientType" else "studyGroup"

## ──────────────── 2. LOAD T‑CELL DATA  (unchanged paths) ───────────────
load(t_rdata)
t_pct  <- matrices$pctParent
t_cnt  <- matrices$popCounts
t_des  <- matrices$design %>%
  mutate(across(where(is.character), trimws),
         sampleName = get_al(sampleName))     # <- NEW
colnames(t_pct) <- get_al(colnames(t_pct))              # <- NEW
colnames(t_cnt) <- get_al(colnames(t_cnt))              # <- NEW
t_grp <- if ("patientType" %in% names(t_des)) "patientType" else "studyGroup"
## ── 0.  build a lookup:   full T name  →  AL###  --------------------------
# t_des already created when you loaded the T‑cell .Rdata
t_des_spike <- t_des %>% 
  filter(conditionLong == "spike")               # keep only spike rows

# key = original sampleName  (matches t_pct column)
# val = ALId (matches b_pct column)
name_map <- setNames(t_des_spike$ALId, t_des_spike$sampleName)

## ── NOW grab the spike columns & keep going as before ──────────────────
keep_cols <- intersect(colnames(t_pct), t_des_spike$ALId)

t_pct <- t_pct[, keep_cols, drop = FALSE]
t_cnt <- t_cnt[, keep_cols, drop = FALSE]
# no renaming needed – they’re AL### already


## ── 2.  harmonise both modalities -----------------------------------------
# helper: add missing columns (filled with NA) and reorder to target list# 
pad_cols <- function(mat, target_cols) {
  miss <- setdiff(target_cols, colnames(mat))          # which columns absent?
  if (length(miss)) {
    mat <- cbind(
      mat,
      matrix(NA_real_, nrow(mat), length(miss),
             dimnames = list(NULL, miss))
    )
  }
  mat[ , target_cols, drop = FALSE]                    # reorder & return
}

all_cols <- union(colnames(b_pct), colnames(t_pct))    # final column set

# apply helper to *all four* matrices
b_aligned <- pad_cols(b_pct,  all_cols)
t_aligned <- pad_cols(t_pct,  all_cols)

b_cnt_aln <- pad_cols(b_cnt,  all_cols)
t_cnt_aln <- pad_cols(t_cnt,  all_cols)

## ── 3.  final master matrices used by pull_vec() ---------------------------
pctParent <- rbind(b_aligned, t_aligned)
popCounts <- rbind(b_cnt_aln, t_cnt_aln)

stopifnot(identical(colnames(pctParent), colnames(popCounts)))  # TRUE ⇒ safe


# quick sanity check
identical(colnames(pctParent), colnames(popCounts))  # should be TRUE

## ── build unified design & group column ────────────────────────────────

## A. simplest – keep all rows, no distinct at all
design <- bind_rows(b_des, t_des)
# design  <- bind_rows(b_des, t_des) %>%             # stack the two meta tables
#   distinct(khorLabId, .keep_all = TRUE)            # de‑duplicate by donor ID

grp_col <- if ("patientType" %in% names(design))   # used inside pull_vec()
  "patientType" else "studyGroup"


## now build titre_long ---------------------------------------
ab_df <- readr::read_csv(ab_file, show_col_types = FALSE)

titre_long <- design %>%
  select(khorLabId, timePoint, testId) %>%
  left_join(ab_df, by = "testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  select(khorLabId, timePoint, titre_log2)


## now this line works
titre_T3 <- titre_long %>% 
  filter(timePoint == "T3") %>% 
  select(khorLabId, titre_log2)


## ── combine B‑ and T‑cell matrices into one ------------------------------


clique_stats <- purrr::map_dfr(unique(pair_tbl$clique), function(cl) {
  
  # ------- all unique subsets (B + T) that belong to this clique ------------
  sids <- unique(c(pair_tbl$B_subset[pair_tbl$clique == cl],
                   pair_tbl$T_subset[pair_tbl$clique == cl]))
  
  
  # donor × subset matrix --------------------------------------------------
  mat <- purrr::map(
    sids,
    ~pull_vec(pctParent, popCounts, design, grp_col, .x, "T2") %>%
      dplyr::rename(!!.x := val)
  ) %>%
    purrr::reduce(full_join, by = "khorLabId") %>%
    tibble::column_to_rownames("khorLabId")
  
  # keep donors that also have a T3 titre ----------------------------------
  common <- intersect(rownames(mat), titre_T3$khorLabId)
  if (length(common) < 3)
    return(tibble(clique = cl, n = length(common), rho = NA_real_, pval = NA_real_))
  
  mat  <- mat[common, , drop = FALSE]
  
  # composite & correlation ------------------------------------------------
  comp <- rowMeans(scale(mat), na.rm = TRUE)
  ct   <- cor.test(
    comp,
    titre_T3$titre_log2[match(common, titre_T3$khorLabId)],
    method = "spearman")
  
  tibble(clique = cl,
         n      = length(common),   # ← will be 27 / 24 / 18 / 22
         rho    = unname(ct$estimate),
         pval   = ct$p.value)
  
  
  
})

print(clique_stats)



## ----- pre‑compute the per‑donor composite for every clique ---------------
comp_list <- purrr::map(unique(pair_tbl$clique), function(cl) {
  sids <- unique(c(pair_tbl$B_subset[pair_tbl$clique == cl],
                   pair_tbl$T_subset[pair_tbl$clique == cl]))
  
  mat <- purrr::map(
    sids,
    ~pull_vec(pctParent, popCounts, design, grp_col, .x, "T2") %>%
      dplyr::rename(!! .x := val)
  ) %>% 
    purrr::reduce(full_join, by = "khorLabId") %>%
    tibble::column_to_rownames("khorLabId")
  
  tibble(
    khorLabId   = rownames(mat),
    comp_score  = rowMeans(scale(mat), na.rm = TRUE),
    clique      = cl
  )
}) %>% dplyr::bind_rows()

## ----- merge with T3 titres ----------------------------------------------
plot_df <- comp_list %>%
  left_join(titre_T3, by = "khorLabId") %>%          # add titre_log2
  drop_na(comp_score, titre_log2)

## ----- loop over cliques, plot, save --------------------------------------
purrr::walk(unique(plot_df$clique), function(cl) {
  
  dat <- plot_df %>% dplyr::filter(clique == cl)
  
  if (nrow(dat) < 3) return(NULL)  # skip if <3 donors
  
  ct  <- cor.test(dat$comp_score, dat$titre_log2, method = "spearman")
  
  p <- ggplot(dat, aes(comp_score, titre_log2)) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", se = FALSE) +
    labs(title    = paste("Clique", cl, "composite vs T3 Spike‑IgG titre"),
         x        = "Composite z‑score (T2)",
         y        = "log2 Spike‑IgG titre (T3)",
         subtitle = sprintf("ρ = %.2f   p = %.3g   n = %d",
                            ct$estimate, ct$p.value, nrow(dat))) +
    theme_bw()
  
  ggsave(file.path(out_plot,
                   sprintf("clique_%s_vs_T3titre_scatter.png", cl)),
         plot = p, width = 5, height = 4, dpi = 300)
})

##──────────────────────── 6. PER‑PAIR SCATTER PLOTS ───────────────────────
for (k in seq_len(nrow(pair_tbl))){
  row <- pair_tbl[k, ]
  tp  <- row$timePoint
  # rebuild aligned donor frame for this specific pair
  x <- pull_vec(b_pct,b_cnt,b_des,b_grp,row$B_subset,tp)
  y <- pull_vec(t_pct,t_cnt,t_des,t_grp,row$T_subset,tp)
  dat <- full_join(x, y, by = "khorLabId", suffix = c("_B","_T")) %>%
    drop_na()
  
  p <- ggplot(dat, aes(val_B, val_T)) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", se = FALSE) +
    labs(title = sprintf("%s vs %s  (%s)", 
                         row$B_subset, row$T_subset, tp),
         x = "% parent (B‑cell subset)",
         y = "% parent (T‑cell subset)",
         subtitle = sprintf("ρ = %.2f,  p = %.3g,  n = %d", 
                            row$rho, row$pval, row$n)) +
    theme_bw()+theme(                            # NEW
      plot.title    = element_text(size = 8),  # shrink title
      plot.subtitle = element_text(size = 7)   # shrink subtitle
    )
  
  ggsave(file.path(out_plot,
                   sprintf("scatter_%s__vs__%s_%s.png",
                           make.names(row$B_subset),
                           make.names(row$T_subset),
                           tp)),
         plot = p, width = 5, height = 4, dpi = 300)
}
