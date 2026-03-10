
# ============================================================
# NETWORK_NODES (TB_combined): Cytoscape-style network plots
# - Baseline network in TC (edges: abs(rho_TC) > 0.3 AND p_TC < 0.05)
# - Node color encodes DS up/down using foldChange (>1 up, <1 down)
# - Edge linetype encodes sign(rho_TC) for TC; width scales with abs(rho_TC)
# - REPORTABLE overlay (E1): overlay ONLY the 2 overlapping edges in black
#     * DS overlay linetype = sign(rho_DS)  (pos solid, neg dashed)
#     * DS overlay width    = abs(rho_DS)   (NOT delta_rho)
# - CXCR3_dim+ node removed full-stop from plotting
# - Make 3 PDFs:
#     1) TC baseline network
#     2) TC baseline + DS overlay (E1)
#     3) REPORTABLE-only network (E2) with same layout (width ~ abs(rho_DS))
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(readxl)
  library(igraph)
  library(ggraph)
  library(scales)
  library(ggrepel)
})

# ---------------------------
# Output folder
# ---------------------------
net_out_root <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/Differential_Corr_Matrix/T3/Network_nodes"
dir.create(net_out_root, recursive = TRUE, showWarnings = FALSE)

# ---------------------------
# Sanity checks: matrices exist and look right
# ---------------------------
stopifnot(exists("M_TB_TC", inherits = TRUE))
stopifnot(exists("M_TB_DS", inherits = TRUE))
stopifnot(is.matrix(M_TB_TC), is.matrix(M_TB_DS))
stopifnot(identical(rownames(M_TB_TC), rownames(M_TB_DS)))

# ---------------------------
# Helper: pick FDR column (cold)
# ---------------------------
pick_fdr_col2 <- function(df) {
  f <- intersect(c("fdr", "FDR"), names(df))
  if (length(f) == 0) stop("No FDR column found. Expected one of: fdr, FDR. Have: ", paste(names(df), collapse=" | "))
  f[1]
}

# ---------------------------
# Load node foldChange annotations from hit tables (T and B)
# ---------------------------
mod_tab <- "DS vs TC hits"

load_hits_fc <- function(mod_fp, lvl1_fp, prefix_tag) {
  mod0 <- readxl::read_xlsx(mod_fp, sheet = mod_tab)
  stopifnot("subset" %in% names(mod0), "foldChange" %in% names(mod0))
  fdr_col_mod <- pick_fdr_col2(mod0)
  mod <- mod0 %>%
    transmute(
      subset = as.character(.data$subset),
      foldChange = suppressWarnings(as.numeric(.data$foldChange)),
      fdr = suppressWarnings(as.numeric(.data[[fdr_col_mod]])),
      source = "modifier"
    )
  
  lvl0 <- readxl::read_xlsx(lvl1_fp)
  stopifnot("subset" %in% names(lvl0), "foldChange" %in% names(lvl0))
  fdr_col_lvl <- pick_fdr_col2(lvl0)
  lvl <- lvl0 %>%
    transmute(
      subset = as.character(.data$subset),
      foldChange = suppressWarnings(as.numeric(.data$foldChange)),
      fdr = suppressWarnings(as.numeric(.data[[fdr_col_lvl]])),
      source = "level1"
    )
  
  bind_rows(mod, lvl) %>%
    dplyr::filter(!is.na(subset), subset != "") %>%
    arrange(factor(source, levels = c("modifier","level1"))) %>%
    distinct(subset, .keep_all = TRUE) %>%
    mutate(node_id = paste0(prefix_tag, "::", subset))
}

hits_fc_T <- load_hits_fc(mod_T_fp, lvl1_T_fp, "T")
hits_fc_B <- load_hits_fc(mod_B_fp, lvl1_B_fp, "B")
hits_fc_all <- bind_rows(hits_fc_T, hits_fc_B) %>% select(node_id, foldChange, fdr, source)

# ---------------------------
# Define node universe (shared feature set)
# ---------------------------
get_shared_feats <- function() {
  if (exists("hitsT_shared", inherits = TRUE) && exists("hitsB_shared", inherits = TRUE)) {
    return(list(featT = as.character(hitsT_shared$subset),
                featB = as.character(hitsB_shared$subset)))
  }
  fT <- file.path(out_sets$T_only$tables, "T_features_used_SHARED_DS_TC_medianGe8.csv")
  fB <- file.path(out_sets$B_only$tables, "B_features_used_SHARED_DS_TC_medianGe8.csv")
  if (!file.exists(fT)) stop("Missing T shared feature CSV: ", fT)
  if (!file.exists(fB)) stop("Missing B shared feature CSV: ", fB)
  TT <- readr::read_csv(fT, show_col_types = FALSE)
  BB <- readr::read_csv(fB, show_col_types = FALSE)
  stopifnot("subset" %in% names(TT), "subset" %in% names(BB))
  list(featT = as.character(TT$subset), featB = as.character(BB$subset))
}

shared <- get_shared_feats()
nodes_universe <- unique(c(paste0("T::", shared$featT), paste0("B::", shared$featB)))
nodes_universe <- intersect(nodes_universe, rownames(M_TB_TC))
if (length(nodes_universe) < 2) stop("Node universe <2 after intersecting with M_TB_TC rownames.")

# ---------------------------
# EXCLUDE redundant AIM++ nodes
# ---------------------------
is_redundant_aimpp <- function(node_id) {
  x <- as.character(node_id)
  if (!startsWith(x, "T::CD4RO+/")) return(FALSE)
  grepl("CD69+",  x, fixed = TRUE) || grepl("CD154+", x, fixed = TRUE)
}
drop_nodes <- nodes_universe[vapply(nodes_universe, is_redundant_aimpp, logical(1))]
if (length(drop_nodes) > 0) cat("Dropping redundant AIM++ nodes:", length(drop_nodes), "\n")
nodes_universe <- setdiff(nodes_universe, drop_nodes)
if (length(nodes_universe) < 2) stop("Node universe <2 after dropping redundant AIM++ nodes.")

M_TC_net <- M_TB_TC[nodes_universe, , drop = FALSE]
M_DS_net <- M_TB_DS[nodes_universe, , drop = FALSE]

# ---------------------------
# Read TC edges + REPORTABLE edges
# ---------------------------
tb_tbl <- out_sets$TB_combined$tables
tc_edges_fp <- file.path(tb_tbl, "TB_combined_TC_Edges_spearman_raw_upperTriangle.csv")
rep_fp     <- file.path(tb_tbl, "TB_combined_DiffCorr_TCminusDS_spearman_raw_pairs_REPORTABLE_thr0.3.csv")
if (!file.exists(tc_edges_fp)) stop("Missing TC edges file: ", tc_edges_fp)
if (!file.exists(rep_fp)) stop("Missing REPORTABLE file: ", rep_fp)

E_TC_all <- readr::read_csv(tc_edges_fp, show_col_types = FALSE)
stopifnot(all(c("subset_1","subset_2","r") %in% names(E_TC_all)))

E_rep <- readr::read_csv(rep_fp, show_col_types = FALSE)
stopifnot(all(c("subset_1","subset_2","rho_TC","rho_DS","delta_rho","reportable") %in% names(E_rep)))

# keep within node universe
E_TC_all <- E_TC_all %>%
  dplyr::filter(.data$subset_1 %in% nodes_universe, .data$subset_2 %in% nodes_universe)

# IMPORTANT: reportable filter must be vectorized (NOT isTRUE)
E_rep_use <- E_rep %>%
  dplyr::filter(.data$reportable) %>%
  dplyr::filter(.data$subset_1 %in% nodes_universe, .data$subset_2 %in% nodes_universe)

cat("REPORTABLE edges inside node universe: ", nrow(E_rep_use), "\n")

# ---------------------------
# Hard drop CXCR3_dim+ node everywhere
# ---------------------------
DROP_NODE <- "T::CD4RO+/antigen_specific/CXCR3_dim+"

# ---------------------------
# Compute TC p-values + BH FDR using donor vectors from M_TC_net
# ---------------------------
spearman_p <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 8) return(NA_real_)
  out <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  as.numeric(out$p.value)
}

E_TC_all <- E_TC_all %>%
  mutate(
    rho_TC = suppressWarnings(as.numeric(.data$r)),
    abs_rho_TC = abs(.data$rho_TC),
    sign_TC = dplyr::if_else(.data$rho_TC >= 0, "pos", "neg")
  )

E_TC_stats_all <- E_TC_all %>%
  transmute(
    subset_1 = as.character(.data$subset_1),
    subset_2 = as.character(.data$subset_2),
    rho_TC   = as.numeric(.data$rho_TC),
    abs_rho_TC = as.numeric(.data$abs_rho_TC),
    sign_TC  = as.character(.data$sign_TC),
    p_TC = purrr::map2_dbl(.data$subset_1, .data$subset_2,
                           ~ spearman_p(as.numeric(M_TC_net[.x, ]), as.numeric(M_TC_net[.y, ])))
  ) %>%
  mutate(
    fdr_TC = p.adjust(.data$p_TC, method = "BH"),
    nominal_p_TC = is.finite(.data$p_TC) & .data$p_TC < 0.05
  )

write_csv(E_TC_stats_all, file.path(net_out_root, "TB_combined_TC_edges_ALL_with_p_FDR.csv"))

# ---------------------------
# Baseline TC edge set for plotting
# ---------------------------
rho_thr <- 0.3
E_TC_plot2 <- E_TC_stats_all %>%
  dplyr::filter(is.finite(abs_rho_TC) & abs_rho_TC > rho_thr) %>%
  dplyr::filter(is.finite(p_TC) & p_TC < 0.05) %>%
  dplyr::filter(subset_1 != DROP_NODE, subset_2 != DROP_NODE)

if (nrow(E_TC_plot2) == 0) stop("No TC edges pass abs(rho_TC)>0.3 AND p_TC<0.05 after AIM++ removal + DROP_NODE.")
stopifnot(all(E_TC_plot2$p_TC < 0.05, na.rm = TRUE))

# also drop from reportable pool before baseline intersection
E_rep_use <- E_rep_use %>%
  dplyr::filter(subset_1 != DROP_NODE, subset_2 != DROP_NODE)

# ---------------------------
# Undirected edge key helper (fixed-string normalization; no regex)
# ---------------------------
edge_key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep="||")
norm_id <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub(" , ", ",", x, fixed = TRUE)
  x <- gsub(" ,",  ",", x, fixed = TRUE)
  x <- gsub(", ",  ",", x, fixed = TRUE)
  while (any(grepl("  ", x, fixed = TRUE))) x <- gsub("  ", " ", x, fixed = TRUE)
  x
}
edge_key <- function(a, b) {
  a <- norm_id(a); b <- norm_id(b)
  paste(pmin(a, b), pmax(a, b), sep="||")
}

baseline_keys <- edge_key(E_TC_plot2$subset_1, E_TC_plot2$subset_2)

# keep ONLY reportable edges that exist in baseline TC (=> your 2 overlaps)
E_rep_use <- E_rep_use %>%
  mutate(key = edge_key(subset_1, subset_2)) %>%
  filter(key %in% baseline_keys) %>%
  select(-key)

cat("REPORTABLE edges retained for overlay after baseline match:", nrow(E_rep_use), "\n")
print(E_rep_use %>% transmute(subset_1, subset_2, rho_TC, rho_DS, class))

# ---------------------------
# Node table with foldChange direction (for plotted nodes only)
# ---------------------------
short_node_label <- function(node_id) {
  x <- as.character(node_id)
  if (startsWith(x, "T::") || startsWith(x, "B::")) x <- substr(x, 4, nchar(x))
  x <- gsub("antigen_specific/", "", x, fixed = TRUE)
  x <- gsub("/antigen_specific", "", x, fixed = TRUE)
  x <- gsub("antigen_specific",  "", x, fixed = TRUE)
  while (grepl("//", x, fixed = TRUE)) x <- gsub("//", "/", x, fixed = TRUE)
  parts <- strsplit(x, "/", fixed = TRUE)[[1]]
  lab <- trimws(parts[length(parts)])
  if (identical(lab, "Q3: IgD_BUV615+ , CD27_APCR700-")) lab <- "IgD+CD27-"
  if (lab == "") lab <- x
  lab
}

nodes_df <- tibble(node_id = nodes_universe) %>%
  left_join(hits_fc_all, by = "node_id") %>%
  mutate(
    fc_dir = dplyr::case_when(
      is.finite(foldChange) & foldChange > 1 ~ "DS_up",
      is.finite(foldChange) & foldChange < 1 ~ "DS_down",
      TRUE ~ "NA"
    ),
    nodeType = dplyr::case_when(
      startsWith(node_id, "T::") ~ "T",
      startsWith(node_id, "B::") ~ "B",
      TRUE ~ NA_character_
    ),
    label_short = vapply(node_id, short_node_label, character(1))
  )

# keep only nodes that appear in baseline or overlay edges (no isolates)
nodes_keep <- unique(c(E_TC_plot2$subset_1, E_TC_plot2$subset_2,
                       E_rep_use$subset_1,  E_rep_use$subset_2))
nodes_df2 <- nodes_df %>% dplyr::filter(node_id %in% nodes_keep)

write_csv(nodes_df2, file.path(net_out_root, "TB_combined_nodes_with_foldChange_direction.csv"))

# ---------------------------
# Build igraph + fixed layout (NO jitter; isolates removed)
# ---------------------------
set.seed(20260302)
g_TC <- igraph::graph_from_data_frame(
  d = E_TC_plot2 %>% transmute(from=subset_1, to=subset_2,
                               rho_TC=rho_TC, abs_rho_TC=abs_rho_TC,
                               sign_TC=sign_TC, p_TC=p_TC, fdr_TC=fdr_TC,
                               nominal_p_TC=nominal_p_TC),
  directed = FALSE,
  vertices = nodes_df2 %>% rename(name = node_id)
)

set.seed(20260302)
lay <- igraph::layout_with_fr(g_TC, niter = 5000)
colnames(lay) <- c("x","y")
coords_all <- as.data.frame(lay) %>% mutate(name = igraph::V(g_TC)$name)

node_xy <- coords_all %>%
  dplyr::rename(node_id = name) %>%
  dplyr::left_join(nodes_df2, by = "node_id") %>%
  dplyr::transmute(node_id, x, y, fc_dir, nodeType, label_short)

# plot window
pad <- 0.10
xlim <- range(coords_all$x, na.rm = TRUE) + c(-pad, pad)
ylim <- range(coords_all$y, na.rm = TRUE) + c(-pad, pad)

# ---------------------------
# Styling maps
# ---------------------------
node_color_map <- c(DS_up = "#B40426", DS_down = "#3B4CC0", "NA" = "grey70")
edge_linetype_map <- c(pos = "solid", neg = "dashed")

# ---------------------------
# 1) TC baseline network
# ---------------------------
p1 <- ggraph(g_TC, layout = "manual", x = coords_all$x, y = coords_all$y) +
  geom_edge_link(
    aes(width = abs_rho_TC, linetype = sign_TC),
    color = "black",
    alpha = 0.90,
    lineend = "round"
  ) +
  scale_edge_width(range = c(0.5, 3.5), guide = "none") +
  scale_edge_linetype_manual(values = edge_linetype_map, name = "sign(rho_TC)") +
  geom_node_point(aes(color = fc_dir, shape = nodeType), size = 4.0, stroke = 0.3) +
  geom_label_repel(
    data = node_xy,
    aes(x = x, y = y, label = label_short),
    inherit.aes = FALSE,
    fill = "white",
    color = "black",
    label.size = 0,
    size = 3.2,
    box.padding = 0.30,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.color = NA,
    force = 1.2,
    max.overlaps = Inf
  ) +
  scale_color_manual(values = node_color_map, name = "DS vs TC (foldChange)") +
  scale_shape_manual(values = c(T = 16, B = 17), name = "Node type") +
  coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE, clip = "on") +
  theme_void() +
  theme(
    plot.title = element_text(size = 11, face = "bold"),
    plot.subtitle = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    plot.margin = margin(10, 8, 8, 8)
  ) +
  labs(title = "TB_combined | TC baseline network (T3)")

ggsave(
  filename = file.path(net_out_root, "TB_combined_TC_network_absRhoGT0.3_pLT0.05.pdf"),
  plot = p1, width = 6, height = 7, device = cairo_pdf, limitsize = FALSE
)

write_csv(
  E_TC_plot2 %>% mutate(edge_in_plot = TRUE) %>% arrange(desc(abs_rho_TC)),
  file.path(net_out_root, "TB_combined_TC_edges_PLOTTED_absRhoGT0.3_with_p_FDR.csv")
)

# ---------------------------
# 2) TC baseline + DS overlay (E1)
#    DS overlay width ~ abs(rho_DS), linetype ~ sign(rho_DS), color = black
# ---------------------------
# E_rep_overlay <- E_rep_use %>%
#   transmute(
#     subset_1 = as.character(subset_1),
#     subset_2 = as.character(subset_2),
#     rho_DS   = as.numeric(rho_DS),
#     abs_rho_DS = abs(rho_DS),
#     sign_DS  = if_else(is.finite(rho_DS) & rho_DS >= 0, "pos", "neg")
#   )


E_rep_overlay <- E_rep_use %>%
  transmute(
    subset_1 = as.character(subset_1),
    subset_2 = as.character(subset_2),
    rho_DS   = as.numeric(rho_DS),
    abs_rho_DS = abs(rho_DS),
    sign_DS  = if_else(is.finite(rho_DS) & rho_DS >= 0, "pos", "neg")
  ) %>%
  # attach the TC abs(rho) for the SAME edge so DS thickness can be relative
  mutate(key = edge_key(subset_1, subset_2)) %>%
  left_join(
    E_TC_plot2 %>%
      transmute(k = edge_key(subset_1, subset_2), abs_rho_TC = abs_rho_TC),
    by = c("key" = "k")
  ) %>%
  select(-key)

stopifnot(all(is.finite(E_rep_overlay$abs_rho_TC)))

edge_coords_overlay <- E_rep_overlay %>%
  left_join(coords_all %>% rename(subset_1 = name, x1 = x, y1 = y), by = "subset_1") %>%
  left_join(coords_all %>% rename(subset_2 = name, x2 = x, y2 = y), by = "subset_2")
# compute the TC linewidth used in p1/p2 for each edge, then make DS overlay thinner
TC_MIN <- 0.5
TC_MAX <- 3.5

edge_coords_overlay <- edge_coords_overlay %>%
  mutate(
    # TC line width (same mapping as p1)
    tc_w = TC_MIN + (abs_rho_TC - rho_thr) / (max(E_TC_plot2$abs_rho_TC) - rho_thr) * (TC_MAX - TC_MIN),
    # DS overlay width is proportional to abs(rho_DS)/abs(rho_TC), and forced thinner than TC
    ds_w = pmax(0.12, pmin(0.85 * tc_w, 0.85 * tc_w * (abs_rho_DS / abs_rho_TC)))
  )
bad <- edge_coords_overlay %>%
  dplyr::filter(!is.finite(x1) | !is.finite(y1) | !is.finite(x2) | !is.finite(y2))
if (nrow(bad) > 0) {
  print(bad %>% dplyr::select(subset_1, subset_2, x1, y1, x2, y2, abs_rho_DS, sign_DS))
  stop("Overlay edges missing coords -> cannot draw.")
}

ds_breaks <- sort(unique(edge_coords_overlay$sign_DS))

p2 <- ggraph(g_TC, layout = "manual", x = coords_all$x, y = coords_all$y) +
  # background TC network
  geom_edge_link(
    aes(width = abs_rho_TC, linetype = sign_TC),
    color = "grey70", alpha = 0.75, lineend = "round"
  ) +
  scale_edge_width(range = c(0.4, 2.2), guide = "none") +
  scale_edge_linetype_manual(values = c(pos = "solid", neg = "dashed"), guide = "none") +
  
  # DS overlay (black)
  geom_segment(
    data = edge_coords_overlay,
    aes(x = x1, y = y1, xend = x2, yend = y2, linetype = sign_DS),
    inherit.aes = FALSE,
    color = "black",
    linewidth = edge_coords_overlay$ds_w,
    alpha = 1.0,
    lineend = "butt"
  ) +
  scale_linetype_manual(values = c(pos = "solid", neg = "dashed"),
                        breaks = sort(unique(edge_coords_overlay$sign_DS)),
                        drop = TRUE,
                        name = "DS sign (overlay)") +
  
  # nodes + labels
  geom_node_point(aes(color = fc_dir, shape = nodeType), size = 4.0, stroke = 0.3) +
  geom_label_repel(
    data = node_xy,
    aes(x = x, y = y, label = label_short),
    inherit.aes = FALSE,
    fill = "white", color = "black",
    label.size = 0,
    size = 3.2,
    box.padding = 0.30,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.color = NA,
    force = 1.2,
    max.overlaps = Inf
  ) +
  scale_color_manual(values = node_color_map, name = "DS vs TC (foldChange)") +
  scale_shape_manual(values = c(T = 16, B = 17), name = "Node type") +
  coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE, clip = "on") +
  theme_void() +
  theme(
    plot.title = element_text(size = 11, face = "bold"),
    plot.subtitle = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    plot.margin = margin(10, 8, 8, 8)
  ) +
  labs(title = "TB_combined | TC baseline + DS overlay (T3)")

ggsave(
  filename = file.path(net_out_root, "TB_combined_TC_network_with_REPORTABLE_overlay_E1.pdf"),
  plot = p2, width = 5.2, height = 5.2, device = cairo_pdf, limitsize = FALSE
)

# ---------------------------
# 3) REPORTABLE-only network (E2) with same layout
#    width ~ abs(rho_DS), linetype ~ sign(rho_DS), color = black
# ---------------------------
g_rep_only <- igraph::graph_from_data_frame(
  d = E_rep_overlay %>% transmute(from = subset_1, to = subset_2,
                                  abs_rho_DS = abs_rho_DS, sign_DS = sign_DS),
  directed = FALSE,
  vertices = nodes_df2 %>% rename(name = node_id)
)

p3 <- ggraph(g_rep_only, layout = "manual",
             x = coords_all$x[match(igraph::V(g_rep_only)$name, coords_all$name)],
             y = coords_all$y[match(igraph::V(g_rep_only)$name, coords_all$name)]) +
  geom_edge_link(aes(width = abs_rho_DS, linetype = sign_DS), color = "black", alpha = 0.95, lineend = "butt") +
  scale_edge_width(range = c(0.6, 3.5), guide = "none") +
  scale_edge_linetype_manual(values = c(pos = "solid", neg = "dashed"), guide = "none") +
  geom_node_point(aes(color = fc_dir, shape = nodeType), size = 4.0, stroke = 0.3) +
  geom_label_repel(
    data = node_xy,
    aes(x = x, y = y, label = label_short),
    inherit.aes = FALSE,
    fill = "white",
    color = "black",
    label.size = 0,
    size = 3.2,
    box.padding = 0.30,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.color = NA,
    force = 1.2,
    max.overlaps = Inf
  ) +
  scale_color_manual(values = node_color_map, name = "DS vs TC (foldChange)") +
  scale_shape_manual(values = c(T = 16, B = 17), name = "Node type") +
  coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE, clip = "on") +
  theme_void() +
  theme(
    plot.title = element_text(size = 11, face = "bold"),
    plot.subtitle = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    plot.margin = margin(2, 2, 2, 2)
  ) +
  labs(title = "TB_combined | REPORTABLE-only network (T3)")

ggsave(
  filename = file.path(net_out_root, "TB_combined_REPORTABLE_only_network_E2.pdf"),
  plot = p3, width = 5.2, height = 5.2, device = cairo_pdf, limitsize = FALSE
)