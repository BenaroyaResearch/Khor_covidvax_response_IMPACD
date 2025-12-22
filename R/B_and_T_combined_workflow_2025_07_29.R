################################  0.  SET‑UP  ################################
library(ggplot2);   library(ggraph);  library(igraph)
library(gt);        library(dplyr);   library(tidyverse)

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
b_tbl <- read_csv(b_csv, show_col_types = FALSE) %>% distinct(subset, tp, Category)
t_tbl <- read_csv(t_csv, show_col_types = FALSE) %>% distinct(subset, tp, Category)

################################  1.  LOAD MATRICES  #########################
load(b_rdata)
b_pct <- matrices$pctParent; b_cnt <- matrices$popCounts
b_des <- matrices$design %>% mutate(across(where(is.character), trimws))
b_grp <- if ("patientType" %in% names(b_des)) "patientType" else "studyGroup"
b_ids <- intersect(b_tbl$subset, rownames(b_pct))

load(t_rdata)
t_pct <- matrices$pctParent; t_cnt <- matrices$popCounts
t_des <- matrices$design %>% mutate(across(where(is.character), trimws))
t_grp <- if ("patientType" %in% names(t_des)) "patientType" else "studyGroup"
t_ids <- intersect(t_tbl$subset, rownames(t_pct))

################################  2.  HELPER  ################################
pull_vec <- function(mat, cnt, des, grp, sid, tp){
  tibble(sampleName = colnames(mat),
         val  = as.numeric(mat[sid, ]),
         pop  = as.numeric(cnt[sid, ])) %>%
    left_join(des, by = "sampleName") %>%
    filter(timePoint == tp, .data[[grp]] == "Control", pop > 10) %>%
    transmute(khorLabId, val) %>%
    group_by(khorLabId) %>% summarise(val = mean(val), .groups = "drop")
}

################################  3.  BUILD ALL EDGES  #######################
all_pairs <- list()

for (tp in subset_tps){
  b_in_tp <- b_tbl$subset[b_tbl$tp == tp]
  t_in_tp <- t_tbl$subset[t_tbl$tp == tp]
  if (length(b_in_tp) == 0 || length(t_in_tp) == 0) next
  
  b_mat <- map(b_in_tp,  ~pull_vec(b_pct,b_cnt,b_des,b_grp,.x,tp) %>% rename(!!.x:=val)) %>%
    reduce(full_join, by="khorLabId") %>% column_to_rownames("khorLabId")
  t_mat <- map(t_in_tp,  ~pull_vec(t_pct,t_cnt,t_des,t_grp,.x,tp) %>% rename(!!.x:=val)) %>%
    reduce(full_join, by="khorLabId") %>% column_to_rownames("khorLabId")
  
  common <- intersect(rownames(b_mat), rownames(t_mat))
  if (length(common) < min_donors) next
  b_mat <- b_mat[common, ];  t_mat <- t_mat[common, ]
  
  for (B in colnames(b_mat)) for (T in colnames(t_mat)){
    keep <- complete.cases(b_mat[,B], t_mat[,T])
    if (sum(keep) < min_donors) next
    ct <- cor.test(b_mat[keep,B], t_mat[keep,T], method="spearman")
    all_pairs[[length(all_pairs)+1]] <-
      tibble(B_subset=B, T_subset=T, timePoint=tp, n=sum(keep),
             rho=unname(ct$estimate), pval=ct$p.value)
  }
}

pair_tbl_all <- bind_rows(all_pairs)   # keep everything

################################  4.  SIGNIFICANT EDGES + CSV  ###############
pair_tbl_sig <- pair_tbl_all %>%
  filter(abs(rho) >= rho_cut, pval < 0.05) %>%
  left_join(b_tbl %>% rename(B_subset=subset, B_category=Category), by="B_subset") %>%
  left_join(t_tbl %>% rename(T_subset=subset, T_category=Category), by="T_subset")

write_csv(pair_tbl_sig, file.path(out_res, "Correct_B_T_cross_compartment_sig_pairs.csv"))

################################  5.  LOUVAIN & TABLE/PLOTS  ##################
g_louv <- graph_from_data_frame(pair_tbl_sig %>% select(B_subset, T_subset, rho),
                                directed=FALSE)
V(g_louv)$type <- ifelse(V(g_louv)$name %in% b_ids, "B‑cell", "T‑cell")
comm_id <- cluster_louvain(g_louv)$membership; names(comm_id) <- V(g_louv)$name
pair_tbl_sig <- pair_tbl_sig %>% mutate(clique = comm_id[B_subset])

summary_tbl <- pair_tbl_sig %>%
  group_by(clique) %>%
  summarise(N_edges=n(),
            min_rho=round(min(rho),2), max_rho=round(max(rho),2),
            B_nodes=paste(unique(B_subset),collapse="; "),
            T_nodes=paste(unique(T_subset),collapse="; "),
            B_cats=paste(unique(B_category),collapse=", "),
            T_cats=paste(unique(T_category),collapse=", "),
            .groups="drop")

## quick (un‑annotated) network PNG
g <- graph_from_data_frame(edge_df, directed = FALSE)

## put the vertex attributes back --------------------------
V(g)$type <- ifelse(V(g)$name %in% b_ids, "B‑cell", "T‑cell")
V(g)$Category <- ifelse(
  V(g)$name %in% pair_tbl_sig$B_subset,
  pair_tbl_sig$B_category[match(V(g)$name, pair_tbl_sig$B_subset)],
  pair_tbl_sig$T_category[match(V(g)$name, pair_tbl_sig$T_subset)]
)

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
                      name = "Module") +        # now discrete
  theme_void()
##──────────────────────── 6. PER‑PAIR SCATTER PLOTS ───────────────────────

## ----- pre‑compute the per‑donor composite for every clique ---------------
comp_list <- purrr::map(unique(pair_tbl_sig$clique), function(cl) {  # <<<<<<
  sids <- unique(c(pair_tbl_sig$B_subset[pair_tbl_sig$clique == cl],  # <<<<<<
                   pair_tbl_sig$T_subset[pair_tbl_sig$clique == cl]))
  
  mat <- purrr::map(
    sids,
    ~pull_vec(pctParent, popCounts, design, grp_col, .x, "T2") %>%
      dplyr::rename(!!.x := val)
  ) %>%
    purrr::reduce(full_join, by = "khorLabId") %>%
    tibble::column_to_rownames("khorLabId")
  
  tibble(khorLabId = rownames(mat),
         comp_score = rowMeans(scale(mat), na.rm = TRUE),
         clique     = cl)
}) %>% dplyr::bind_rows()


## ─── 6.  PER‑PAIR SCATTER PLOTS  ──────────────────────────────────────────
for (k in seq_len(nrow(pair_tbl_sig))) {
  
  row <- pair_tbl_sig[k, ]
  tp  <- row$timePoint
  
  ## pull the two vectors exactly as when edges were computed
  x <- pull_vec(b_pct, b_cnt, b_des, b_grp, row$B_subset, tp)
  y <- pull_vec(t_pct, t_cnt, t_des, t_grp, row$T_subset, tp)
  
  dat <- inner_join(x, y, by = "khorLabId", suffix = c("_B", "_T")) |>
    drop_na(val_B, val_T)                 # <-- NOW we really have numbers
  
  if (nrow(dat) < 3) next                      # skip if <3 usable donors
  
  p <- ggplot(dat, aes(val_B, val_T)) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", se = FALSE) +
    labs(title = sprintf("%s vs %s  (%s)",
                         row$B_subset, row$T_subset, tp),
         x = "% parent (B‑cell subset)",
         y = "% parent (T‑cell subset)",
         subtitle = sprintf("ρ = %.2f   p = %.3g   n = %d",
                            row$rho, row$pval, nrow(dat))) +
    theme_bw() +
    theme(plot.title    = element_text(size = 7),
          plot.subtitle = element_text(size = 6))
  
  ggsave(file.path(out_plot,
                   sprintf("scatter_%s__vs__%s_%s.png",
                           make.names(row$B_subset),
                           make.names(row$T_subset),
                           tp)),
         plot = p, width = 5, height = 4, dpi = 300)
}

cat(row$B_subset, "vs", row$T_subset, "(", tp, "):",
    nrow(x), "B‑vals |", nrow(y), "T‑vals ->",
    nrow(inner_join(x,y,by="khorLabId")), "after join\n")

# ggsave(file.path(out_plot, "Correct_B_T_sig_network_annotated.png"),
#        plot = net_plot, width = 9, height = 6, dpi = 300)
# ggraph(g_louv, layout="fr") +
#   geom_edge_link(aes(width=abs(rho), colour=rho), show.legend=FALSE) +
#   geom_node_point(aes(shape=type), size=4) +
#   theme_void() +
#   ggsave(file.path(out_plot,"Correct_B_T_sig_network.png"), width=9, height=6, dpi=300)

################################  6.  COMPOSITE vs T3 TITRE  #################
# ----- harmonise matrices first (reuse earlier helper) -----------------
get_al <- function(x) sub(".*_(AL\\d{3})$","\\1",x)
t_des$sampleName <- get_al(t_des$sampleName);  colnames(t_pct) <- get_al(colnames(t_pct))
b_des$sampleName <- get_al(b_des$sampleName);  colnames(b_pct) <- get_al(colnames(b_pct))

t_des_spike <- t_des %>% filter(conditionLong=="spike")
keep_cols   <- intersect(colnames(t_pct), t_des_spike$ALId)
keep_cols <- intersect(keep_cols, colnames(t_cnt))   # <- avoids “undefined columns”

t_pct <- t_pct[, keep_cols];  t_cnt <- t_cnt[, keep_cols]

pad_cols <- function(mat,target){
  miss <- setdiff(target,colnames(mat))
  if(length(miss)) mat <- cbind(mat,
                                matrix(NA_real_, nrow(mat), length(miss),
                                       dimnames=list(NULL,miss)))
  mat[,target,drop=FALSE]
}
all_cols <- union(colnames(b_pct), colnames(t_pct))
pctParent <- rbind(pad_cols(b_pct, all_cols), pad_cols(t_pct, all_cols))
popCounts <- rbind(pad_cols(b_cnt, all_cols), pad_cols(t_cnt, all_cols))

design <- bind_rows(b_des, t_des)
grp_col <- if("patientType" %in% names(design)) "patientType" else "studyGroup"

ab_df <- read_csv(ab_file, show_col_types=FALSE)
titre_T3 <- design %>%
  select(khorLabId,timePoint,testId) %>%
  left_join(ab_df, by="testId") %>%
  mutate(titre_log2 = log2(Covid_ab_in_plasma)) %>%
  filter(timePoint=="T3") %>% select(khorLabId, titre_log2)

## ---- composite stats per clique ---------------------------------------
clique_stats <- map_dfr(unique(pair_tbl_sig$clique), function(cl){
  sids <- unique(c(pair_tbl_sig$B_subset[pair_tbl_sig$clique==cl],
                   pair_tbl_sig$T_subset[pair_tbl_sig$clique==cl]))
  mat <- map(sids, ~pull_vec(pctParent,popCounts,design,grp_col,.x,"T2") %>%
               rename(!!.x:=val)) %>%
    reduce(full_join, by="khorLabId") %>%
    column_to_rownames("khorLabId")
  common <- intersect(rownames(mat), titre_T3$khorLabId)
  if(length(common) < 3)
    return(tibble(clique=cl, n=length(common), rho=NA_real_, pval=NA_real_))
  comp <- rowMeans(scale(mat[common,]), na.rm=TRUE)
  ct <- cor.test(comp, titre_T3$titre_log2[match(common, titre_T3$khorLabId)],
                 method="spearman")
  tibble(clique=cl, n=length(common), rho=unname(ct$estimate), pval=ct$p.value)
})

print(clique_stats)
## ---------- add composite stats to Louvain summary ------------------------
summary_tbl <- summary_tbl %>%                      # min/max ρ etc. already there
  left_join(clique_stats, by = "clique") %>%        # adds n, rho, pval
  rename(n_donors = n, composite_rho = rho, composite_p = pval)

## ---------- write the CSV and rebuild GT table ---------------------------
write_csv(summary_tbl,
          file.path(out_res, "17_11_B_T_clique_summary_with_composite.csv"))


## ---------- (re‑generate the GT table / PNG if you want) -------------
gt_tbl <- summary_tbl %>%
  gt() %>%
  cols_label(
    clique        = "Clique ID",
    N_edges       = "# Edges",
    n_donors      = "n donors",
    composite_rho = "composite ρ",
    composite_p   = "p‑value",
    min_rho       = "min ρ (edge)",
    max_rho       = "max ρ (edge)",
    B_nodes       = "B‑cell nodes",
    T_nodes       = "T‑cell nodes",
    B_cats        = "B category",
    T_cats        = "T category"
  )

gtsave(gt_tbl,
       file.path(out_plot, "Correct_B_T_clique_summary.png"),
       expand = 5, vwidth = 1800, vheight = 650)

## ─── 6b.  SCATTERS FOR THE FOUR COMPOSITE ρ VALUES ─────────────────────────

## ─── PREP: one row per donor in titre table ─────────────────────────────
titre_T3 <- titre_T3 |>                     # the tibble you already built
  distinct(khorLabId, .keep_all = TRUE)

## ─── COMPOSITE (T2) vs Spike‑IgG (T3)  ────────────────────────────────
purrr::walk(unique(pair_tbl_sig$clique), function(cl) {
  
  # -------- subset list exactly as clique_stats used -------------------
  sids <- unique(c(pair_tbl_sig$B_subset[pair_tbl_sig$clique == cl],
                   pair_tbl_sig$T_subset[pair_tbl_sig$clique == cl]))
  
  mat  <- purrr::map(sids, \(sid)
                     pull_vec(pctParent, popCounts, design, grp_col, sid, "T2") |>
                       dplyr::rename(!!sid := val)) |>
    purrr::reduce(full_join, by = "khorLabId") |>
    tibble::column_to_rownames("khorLabId")
  
  ## --- identical donor filter to clique_stats  ------------------------
  donors <- intersect(rownames(mat), titre_T3$khorLabId)
  if (length(donors) < 3) return(NULL)
  
  comp   <- rowMeans(scale(mat[donors, ]), na.rm = TRUE)
  
  dat    <- tibble(khorLabId  = donors,
                   comp_score = comp) |>
    left_join(titre_T3 |> distinct(khorLabId, .keep_all = TRUE),
              by = "khorLabId")
  
  ct     <- cor.test(dat$comp_score, dat$titre_log2, method = "spearman")
  
  p <- ggplot(dat, aes(comp_score, titre_log2)) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", se = FALSE) +
    labs(title    = sprintf("Clique %s composite (T2) vs Spike‑IgG (T3)", cl),
         subtitle = sprintf("ρ = %.2f   p = %.3g   n = %d",
                            ct$estimate, ct$p.value, nrow(dat)),
         x = "Composite z‑score",
         y = "log2 Spike‑IgG titre") +
    theme_bw()
  
  ## --- save ------------------------------------------------------------
  ggsave(file.path(out_plot,
                   sprintf("clique_%s_composite_vs_T3titre.png", cl)),
         plot   = p,        # <- hand the *plot*, not a theme, to ggsave
         width  = 5, height = 4, dpi = 300)
})
