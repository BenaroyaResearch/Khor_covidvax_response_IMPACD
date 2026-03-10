# ============================================================
# SELECTIVE COMPLEXITY COLLAPSE (FIXED):
#   1) Work on the SAME baseline edges you plot:
#        abs_rho_TC > rho_thr AND fdr_TC < fdr_thr
#   2) Define groups using label_short (or another col you choose)
#   3) For multi-member groups: drop nodes that only connect within-time & within-group
#   4) Write outputs with ORIGINAL column names:
#        node_id_time, timepoint   (so Idea 1 reads them)
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

# ---- paths ----
nodes_universe_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/T2_to_T3_nodes_timeTagged_universe.csv"
edges_all_fp      <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/TB_combined_T2_to_T3_TC_edges_ALL_with_p_FDR.csv"
out_dir           <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- thresholds: MUST match what you plot ----
rho_thr <- 0.3
fdr_thr <- 0.05

# ---- load ----
N0 <- readr::read_csv(nodes_universe_fp, show_col_types = FALSE)
E0 <- readr::read_csv(edges_all_fp, show_col_types = FALSE)

stopifnot(all(c("node_id_time","timepoint") %in% names(N0)))
stopifnot(all(c("subset_1","subset_2","abs_rho_TC","fdr_TC") %in% names(E0)))

# ---- choose group definition ----
# You said "CD127, CD25 etc" — that's label_short in your pipeline when present.
# If label_short isn't in the universe file (it might not be), we'll derive group
# from node id by pulling the terminal token after the last "/" (no regex).
group_col <- if ("label_short" %in% names(N0)) "label_short" else NULL

terminal_token <- function(x) {
  # no regex; fixed splitting
  parts <- strsplit(as.character(x), "/", fixed = TRUE)[[1]]
  tail(parts, 1)
}

nodes <- N0 %>%
  transmute(
    node_id = as.character(node_id_time),
    tp = as.character(timepoint),
    group = if (!is.null(group_col)) as.character(.data[[group_col]]) else vapply(node_id_time, terminal_token, character(1))
  ) %>%
  mutate(group = if_else(is.na(group) | group == "", node_id, group)) %>%
  distinct(node_id, .keep_all = TRUE)

# ---- FILTER EDGES to the baseline you actually plot ----
edges_base <- E0 %>%
  filter(is.finite(abs_rho_TC), is.finite(fdr_TC)) %>%
  filter(abs_rho_TC > rho_thr, fdr_TC < fdr_thr) %>%
  transmute(from = as.character(subset_1),
            to   = as.character(subset_2)) %>%
  filter(from %in% nodes$node_id, to %in% nodes$node_id)

if (nrow(edges_base) == 0) stop("No edges pass abs_rho_TC>", rho_thr, " and fdr_TC<", fdr_thr, " — nothing to collapse.")

# ---- induced node set (only nodes that actually appear in baseline edges) ----
nodes_induced <- nodes %>%
  filter(node_id %in% unique(c(edges_base$from, edges_base$to)))

# ---- annotate edges ----
E <- edges_base %>%
  left_join(nodes_induced %>% rename(from=node_id, tp1=tp, g1=group), by="from") %>%
  left_join(nodes_induced %>% rename(to  =node_id, tp2=tp, g2=group), by="to")

# ---- multi-member groups (within induced node set) ----
group_sizes <- nodes_induced %>% count(group, name="n_nodes")
multi_groups <- group_sizes %>% filter(n_nodes >= 2) %>% pull(group)

# ---- node keep logic (your rule) ----
# informative if cross-time OR cross-group
E <- E %>% mutate(informative = (tp1 != tp2) | (g1 != g2))

keep_from <- E %>% group_by(from) %>% summarise(any_inf = any(informative), .groups="drop") %>% rename(node_id=from)
keep_to   <- E %>% group_by(to)   %>% summarise(any_inf = any(informative), .groups="drop") %>% rename(node_id=to)

keep_tbl <- bind_rows(keep_from, keep_to) %>%
  group_by(node_id) %>%
  summarise(any_inf = any(any_inf), .groups="drop") %>%
  left_join(nodes_induced %>% select(node_id, group, tp), by="node_id") %>%
  mutate(
    is_multi = group %in% multi_groups,
    keep_node = if_else(is_multi, any_inf, TRUE)
  )

nodes_keep <- keep_tbl %>% filter(keep_node) %>% pull(node_id)

nodes_f <- nodes_induced %>% filter(node_id %in% nodes_keep)
edges_f <- edges_base %>% filter(from %in% nodes_keep, to %in% nodes_keep)

# ---- write in a format Idea 1 expects ----
nodes_out <- nodes_f %>%
  transmute(
    node_id_time = node_id,
    timepoint = tp
  )

edges_out <- edges_f %>%
  transmute(
    subset_1 = from,
    subset_2 = to
  )

nodes_out_fp <- file.path(out_dir, "T2_to_T3_nodes_timeTagged_universe_BASELINE_selectiveCollapse.csv")
edges_out_fp <- file.path(out_dir, "TB_combined_T2_to_T3_TC_edges_BASELINE_selectiveCollapse.csv")

write_csv(nodes_out, nodes_out_fp)
write_csv(edges_out, edges_out_fp)

cat("Baseline edges in:", nrow(edges_base), "\n")
cat("Induced nodes in baseline:", nrow(nodes_induced), "\n")
cat("Filtered nodes:", nrow(nodes_out), "\n")
cat("Filtered edges:", nrow(edges_out), "\n")
cat("Wrote:\n", nodes_out_fp, "\n", edges_out_fp, "\n")



# =========================
# IDEA 1: 3D two-plane multiplex (T2 z=0, T3 z=1)
# Output: HTML (interactive)
# =========================

# ---- paths you must set ----
nodes_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes/T2_to_T3_nodes_timeTagged_universe_BASELINE_selectiveCollapse.csv"
edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes/TB_combined_T2_to_T3_TC_edges_BASELINE_selectiveCollapse.csv"
out_dir  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- packages (cold runnable) ----
pkgs <- c("readr","dplyr","igraph","plotly","htmlwidgets")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos="https://cloud.r-project.org")
lapply(pkgs, library, character.only = TRUE)

# ---- helpers ----
edge_time_class <- function(a, b) {
  a_tp <- ifelse(startsWith(a, "T2::"), "T2", ifelse(startsWith(a, "T3::"), "T3", NA))
  b_tp <- ifelse(startsWith(b, "T2::"), "T2", ifelse(startsWith(b, "T3::"), "T3", NA))
  ifelse(a_tp=="T2" & b_tp=="T2","T2–T2",
         ifelse(a_tp=="T3" & b_tp=="T3","T3–T3",
                ifelse(!is.na(a_tp) & !is.na(b_tp),"T2–T3", NA)))
}

# ---- load nodes ----
N <- readr::read_csv(nodes_fp, show_col_types = FALSE)
stopifnot(all(c("node_id_time","timepoint") %in% names(N)))
nodes <- N %>%
  dplyr::transmute(
    id = as.character(node_id_time),
    tp = as.character(timepoint)
  ) %>%
  dplyr::distinct(id, .keep_all = TRUE)

# ---- load edges ----
# Replace the "load edges" section in Idea 1 with this:

E0 <- readr::read_csv(edges_fp, show_col_types = FALSE)
stopifnot(all(c("subset_1","subset_2") %in% names(E0)))

E <- E0 %>%
  dplyr::transmute(
    from = as.character(subset_1),
    to   = as.character(subset_2),
    w    = 1,
    sign = "pos"
  ) %>%
  dplyr::filter(from %in% nodes$id, to %in% nodes$id) %>%
  dplyr::mutate(edge_time = edge_time_class(from, to))

# ---- layout in 2D (then lift to 3D planes) ----
g <- igraph::graph_from_data_frame(E %>% dplyr::select(from, to), directed = FALSE, vertices = nodes %>% dplyr::rename(name=id))
set.seed(1)
xy <- igraph::layout_with_fr(g, niter = 2000)
coords <- data.frame(name = igraph::V(g)$name, x = xy[,1], y = xy[,2], stringsAsFactors = FALSE) %>%
  dplyr::left_join(nodes, by = c("name"="id")) %>%
  dplyr::mutate(z = ifelse(tp=="T2", 0, 1))

# ---- build edge segments ----
# ---- edge coords ----
EC <- E %>%
  left_join(coords %>% select(name,x,y,z) %>% rename(from=name, x1=x,y1=y,z1=z), by="from") %>%
  left_join(coords %>% select(name,x,y,z) %>% rename(to=name,   x2=x,y2=y,z2=z), by="to")

stopifnot("abs_rho" %in% names(EC))

# ---- pick edges to animate (cross-time first, then strongest) ----
EC_anim <- EC %>% filter(edge_time=="T2–T3")
if (nrow(EC_anim) == 0) EC_anim <- EC
if (has_stats) EC_anim <- EC_anim %>% arrange(desc(abs_rho))

# ---- plotly figure ----
edge_col <- c("T2–T2"="#00A087FF","T3–T3"="#3C5488FF","T2–T3"="#E64B35FF")

p <- plotly::plot_ly() %>%
  plotly::add_markers(
    data = coords,
    x = ~x, y = ~y, z = ~z,
    marker = list(size=5),
    color = ~tp,
    colors = c("T2"="grey30","T3"="grey70"),
    text = ~name,
    hoverinfo = "text",
    name = "nodes"
  )

# add edges as separate traces by edge_time (simple + readable)
for (et in names(edge_col)) {
  d <- EC %>% dplyr::filter(edge_time == et)
  if (nrow(d) == 0) next
  
  # interleave NA to break segments
  xs <- as.vector(rbind(d$x1, d$x2, NA))
  ys <- as.vector(rbind(d$y1, d$y2, NA))
  zs <- as.vector(rbind(d$z1, d$z2, NA))
  
  p <- p %>%
    plotly::add_trace(
      x = xs, y = ys, z = zs,
      type = "scatter3d", mode = "lines",
      line = list(width = 2, color = edge_col[[et]]),
      name = et,
      hoverinfo = "none",
      showlegend = TRUE
    )
}

p <- p %>% layout(
  title = "Idea 1: 3D multiplex (T2 plane vs T3 plane)",
  scene = list(
    xaxis = list(title=""),
    yaxis = list(title=""),
    zaxis = list(title="time", tickvals=c(0,1), ticktext=c("T2","T3"))
  )
)

out_html <- file.path(out_dir, "idea1_3D_multiplex.html")
htmlwidgets::saveWidget(p, out_html, selfcontained = TRUE)
cat("Wrote:", out_html, "\n")






suppressPackageStartupMessages({
  library(readr); library(dplyr); library(igraph)
  library(plotly); library(htmlwidgets); library(tibble)
})

# ---- PATHS (EDIT) ----
nodes_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes/T2_to_T3_nodes_timeTagged_universe_BASELINE_selectiveCollapse.csv"
edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/TB_combined_T2_to_T3_TC_edges_ALL_with_p_FDR.csv"
#edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes/TB_combined_T2_to_T3_TC_edges_BASELINE_selectiveCollapse.csv"
out_dir  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

# ---- animation controls ----
max_edges_anim <- 60
frame_ms <- 250
active_line_width <- 12
context_line_width <- 4

edge_time_class <- function(a, b) {
  a_tp <- ifelse(startsWith(a, "T2::"), "T2", ifelse(startsWith(a, "T3::"), "T3", NA))
  b_tp <- ifelse(startsWith(b, "T2::"), "T2", ifelse(startsWith(b, "T3::"), "T3", NA))
  ifelse(a_tp=="T2" & b_tp=="T2","T2–T2",
         ifelse(a_tp=="T3" & b_tp=="T3","T3–T3",
                ifelse(!is.na(a_tp) & !is.na(b_tp),"T2–T3", NA)))
}

node_modality <- function(id_time) {
  y <- as.character(id_time)
  y <- ifelse(startsWith(y,"T2::") | startsWith(y,"T3::"), substring(y,5), y)
  ifelse(startsWith(y,"T::"), "T",
         ifelse(startsWith(y,"B::"), "B", NA_character_))
}

nice_label <- function(id_time) {
  y <- as.character(id_time)
  y <- ifelse(startsWith(y,"T2::") | startsWith(y,"T3::"), substring(y,5), y)
  y <- ifelse(startsWith(y,"T::") | startsWith(y,"B::"), substring(y,4), y)
  parts <- strsplit(y, "/", fixed = TRUE)[[1]]
  tail(parts, 1)
}

# ---- load nodes ----
N0 <- read_csv(nodes_fp, show_col_types=FALSE)
stopifnot(all(c("node_id_time","timepoint") %in% names(N0)))

nodes <- N0 %>%
  transmute(
    id_time = as.character(node_id_time),
    tp = as.character(timepoint),
    mod = node_modality(id_time),
    label = vapply(id_time, nice_label, character(1))
  ) %>%
  distinct(id_time, .keep_all=TRUE)

# ---- load edges + baseline filter (if stats exist) ----
E0 <- read_csv(edges_fp, show_col_types=FALSE)
stopifnot(all(c("subset_1","subset_2") %in% names(E0)))
has_stats <- all(c("abs_rho_TC","fdr_TC") %in% names(E0))

E <- E0 %>%
  transmute(
    from = as.character(subset_1),
    to   = as.character(subset_2),
    abs_rho = if (has_stats) as.numeric(abs_rho_TC) else 1,
    fdr = if (has_stats) as.numeric(fdr_TC) else 0
  ) %>%
  filter(from %in% nodes$id_time, to %in% nodes$id_time)

if (has_stats) {
  E <- E %>% filter(is.finite(abs_rho), is.finite(fdr), abs_rho > 0.3, fdr < 0.05)
}
if (nrow(E) == 0) stop("No baseline edges left after filtering.")

E <- E %>% mutate(edge_time=edge_time_class(from,to))

# ---- layout ----
g <- graph_from_data_frame(E %>% select(from,to), directed=FALSE,
                           vertices = nodes %>% transmute(name=id_time))
set.seed(9)
xy <- layout_with_fr(g, niter=6000)

coords <- tibble(name=V(g)$name, x=xy[,1], y=xy[,2]) %>%
  left_join(nodes, by=c("name"="id_time")) %>%
  mutate(z = ifelse(tp=="T2", 0, 1))

EC <- E %>%
  left_join(coords %>% select(name,x,y,z) %>% rename(from=name, x1=x,y1=y,z1=z), by="from") %>%
  left_join(coords %>% select(name,x,y,z) %>% rename(to=name,   x2=x,y2=y,z2=z), by="to") %>%
  left_join(E %>% select(from,to,abs_rho), by=c("from","to"))

# ---- pick edges to animate (cross-time first, then strongest) ----
EC_anim <- EC %>% filter(edge_time=="T2–T3")
if (nrow(EC_anim) == 0) EC_anim <- EC
if (has_stats) EC_anim <- EC_anim %>% arrange(desc(abs_rho))
EC_anim <- EC_anim %>% slice_head(n = min(max_edges_anim, nrow(EC_anim))) %>%
  mutate(frame = row_number())

# ---- context edge trace coords ----
ctx_x <- as.vector(rbind(EC$x1, EC$x2, NA))
ctx_y <- as.vector(rbind(EC$y1, EC$y2, NA))
ctx_z <- as.vector(rbind(EC$z1, EC$z2, NA))

# ---- Build base plot with GUARANTEED traces ----
col_T <- "#2E86FF"
col_B <- "#FF8C2E"

dT <- coords %>% filter(mod=="T")
dB <- coords %>% filter(mod=="B")

p <- plot_ly()

# Trace 0: context edges (always exists)
p <- p %>% add_trace(
  x=ctx_x, y=ctx_y, z=ctx_z,
  type="scatter3d", mode="lines",
  line=list(width=context_line_width, color="rgba(80,80,80,0.15)"),
  hoverinfo="none",
  name="baseline"
)

# Trace 1: T nodes (always add trace, even if empty)
p <- p %>% add_markers(
  data=dT,
  x=~x,y=~y,z=~z,
  marker=list(size=9, color=col_T, line=list(width=2,color="rgba(0,0,0,0.8)")),
  symbol=I("circle"),
  text=~label,
  hoverinfo="text",
  name="T"
)

# Trace 2: B nodes
p <- p %>% add_markers(
  data=dB,
  x=~x,y=~y,z=~z,
  marker=list(size=10, color=col_B, line=list(width=2,color="rgba(0,0,0,0.8)")),
  symbol=I("triangle-up"),
  text=~label,
  hoverinfo="text",
  name="B"
)

# Trace 3: active edge placeholder
p <- p %>% add_trace(
  x=numeric(0), y=numeric(0), z=numeric(0),
  type="scatter3d", mode="lines",
  line=list(width=active_line_width, color="rgba(0,0,0,0.92)"),
  hoverinfo="none",
  name="active edge"
)

# Trace 4: active labels placeholder
p <- p %>% add_trace(
  x=numeric(0), y=numeric(0), z=numeric(0),
  type="scatter3d", mode="text",
  text=character(0),
  textfont=list(size=26, color="rgba(255,230,80,0.98)"),
  hoverinfo="none",
  name="active labels",
  showlegend=FALSE
)

# ---- sanity: traces now must exist ----
stopifnot(length(p$x$data) >= 5)

# Active trace indices (0-based): 3 and 4
idx_active_edge  <- 3
idx_active_label <- 4

# ---- frames targeting traces 3 & 4 ----
p$x$frames <- lapply(seq_len(nrow(EC_anim)), function(i) {
  d <- EC_anim[i, , drop=FALSE]
  
  ax <- c(d$x1, d$x2, NA)
  ay <- c(d$y1, d$y2, NA)
  az <- c(d$z1, d$z2, NA)
  
  lab1 <- coords %>% filter(name == d$from) %>% slice(1)
  lab2 <- coords %>% filter(name == d$to)   %>% slice(1)
  
  list(
    name = as.character(i),
    traces = c(idx_active_edge, idx_active_label),
    data = list(
      list(x=ax,y=ay,z=az),
      list(
        x=c(lab1$x,lab2$x),
        y=c(lab1$y,lab2$y),
        z=c(lab1$z,lab2$z),
        text=c(lab1$label, lab2$label)
      )
    )
  )
})

# Slider to scrub frames
p <- p %>% layout(
  title="Animated edge tracing (now actually animates)",
  scene=list(zaxis=list(title="time", tickvals=c(0,1), ticktext=c("T2","T3"))),
  updatemenus=list(
    list(
      type="buttons",
      direction="left",
      x=0,y=1.08,
      buttons=list(
        list(label="Play", method="animate",
             args=list(NULL, list(frame=list(duration=frame_ms, redraw=TRUE),
                                  transition=list(duration=0),
                                  fromcurrent=TRUE,
                                  mode="immediate"))),
        list(label="Pause", method="animate",
             args=list(NULL, list(mode="immediate",
                                  frame=list(duration=0, redraw=FALSE),
                                  transition=list(duration=0))))
      )
    )
  ),
  sliders=list(list(
    active=0,
    currentvalue=list(prefix="Edge "),
    steps=lapply(seq_len(nrow(EC_anim)), function(i) {
      list(method="animate",
           args=list(list(as.character(i)),
                     list(mode="immediate",
                          frame=list(duration=0, redraw=TRUE),
                          transition=list(duration=0))),
           label=as.character(i))
    })
  ))
)

out_html <- file.path(out_dir, "idea1_ANIMATED_trace_edges_labels_FIXED.html")
saveWidget(p, out_html, selfcontained=TRUE)
cat("Wrote:", out_html, "\n")

# quick debug prints
cat("Traces:", length(p$x$data), " | Frames:", length(p$x$frames), "\n")
cat("Frame[1] targets traces:", paste(p$x$frames[[1]]$traces, collapse=", "), "\n")


length(p$x$data)
length(p$x$frames)
p$x$frames[[1]]$traces