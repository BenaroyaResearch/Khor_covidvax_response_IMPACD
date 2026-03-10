# =========================
# IDEA 1: 3D two-plane multiplex (T2 z=0, T3 z=1)
# Output: HTML (interactive)
# =========================

# ---- paths you must set ----
nodes_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/T2_to_T3_nodes_timeTagged_universe.csv"
edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/TB_combined_T2_to_T3_TC_edges_ALL_with_p_FDR.csv"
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
E0 <- readr::read_csv(edges_fp, show_col_types = FALSE)
stopifnot(all(c("subset_1","subset_2","rho_TC","fdr_TC","abs_rho_TC","sign_TC") %in% names(E0)))

E <- E0 %>%
  dplyr::filter(is.finite(abs_rho_TC), is.finite(fdr_TC)) %>%
  dplyr::filter(abs_rho_TC > 0.3, fdr_TC < 0.05) %>%
  dplyr::transmute(from = as.character(subset_1),
                   to   = as.character(subset_2),
                   w    = as.numeric(abs_rho_TC),
                   sign = as.character(sign_TC)) %>%
  dplyr::filter(from %in% nodes$id, to %in% nodes$id) %>%
  dplyr::mutate(edge_time = edge_time_class(from, to))

stopifnot(nrow(E) > 0)

# ---- layout in 2D (then lift to 3D planes) ----
g <- igraph::graph_from_data_frame(E %>% dplyr::select(from, to), directed = FALSE, vertices = nodes %>% dplyr::rename(name=id))
set.seed(1)
xy <- igraph::layout_with_fr(g, niter = 2000)
coords <- data.frame(name = igraph::V(g)$name, x = xy[,1], y = xy[,2], stringsAsFactors = FALSE) %>%
  dplyr::left_join(nodes, by = c("name"="id")) %>%
  dplyr::mutate(z = ifelse(tp=="T2", 0, 1))

# ---- build edge segments ----
EC <- E %>%
  dplyr::left_join(coords %>% dplyr::select(name,x,y,z) %>% dplyr::rename(from=name, x1=x,y1=y,z1=z), by="from") %>%
  dplyr::left_join(coords %>% dplyr::select(name,x,y,z) %>% dplyr::rename(to=name,   x2=x,y2=y,z2=z), by="to")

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



# =========================
# IDEA 2: 3D "bundled bridges" via community hubs
# Output: HTML (interactive)
# =========================

nodes_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/T2_to_T3_nodes_timeTagged_universe.csv"
edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/TB_combined_T2_to_T3_TC_edges_ALL_with_p_FDR.csv"
out_dir  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pkgs <- c("readr","dplyr","igraph","plotly","htmlwidgets")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos="https://cloud.r-project.org")
lapply(pkgs, library, character.only = TRUE)

edge_time_class <- function(a, b) {
  a_tp <- ifelse(startsWith(a, "T2::"), "T2", ifelse(startsWith(a, "T3::"), "T3", NA))
  b_tp <- ifelse(startsWith(b, "T2::"), "T2", ifelse(startsWith(b, "T3::"), "T3", NA))
  ifelse(a_tp=="T2" & b_tp=="T2","T2–T2",
         ifelse(a_tp=="T3" & b_tp=="T3","T3–T3",
                ifelse(!is.na(a_tp) & !is.na(b_tp),"T2–T3", NA)))
}

N <- readr::read_csv(nodes_fp, show_col_types = FALSE) %>%
  dplyr::transmute(id = as.character(node_id_time), tp = as.character(timepoint)) %>%
  dplyr::distinct(id, .keep_all = TRUE)

E0 <- readr::read_csv(edges_fp, show_col_types = FALSE)
E <- E0 %>%
  dplyr::filter(is.finite(abs_rho_TC), is.finite(fdr_TC)) %>%
  dplyr::filter(abs_rho_TC > 0.3, fdr_TC < 0.05) %>%
  dplyr::transmute(from = as.character(subset_1),
                   to   = as.character(subset_2),
                   w    = as.numeric(abs_rho_TC),
                   sign = as.character(sign_TC)) %>%
  dplyr::filter(from %in% N$id, to %in% N$id) %>%
  dplyr::mutate(edge_time = edge_time_class(from, to))

g <- igraph::graph_from_data_frame(E %>% dplyr::select(from,to), directed = FALSE, vertices = N %>% dplyr::rename(name=id))
set.seed(2)
xy <- igraph::layout_with_fr(g, niter = 2500)

coords <- data.frame(name=igraph::V(g)$name, x=xy[,1], y=xy[,2], stringsAsFactors = FALSE) %>%
  dplyr::left_join(N, by=c("name"="id")) %>%
  dplyr::mutate(z = ifelse(tp=="T2",0,1))

# communities (bundling units)
set.seed(2)
comm <- igraph::cluster_louvain(g)
coords$comm <- as.integer(membership(comm)[coords$name])

# hub points at z=0.5 (midplane) for each community
hubs <- coords %>%
  dplyr::group_by(comm) %>%
  dplyr::summarise(hx=mean(x), hy=mean(y), .groups="drop") %>%
  dplyr::mutate(hz=0.5, hub_id=paste0("HUB_", comm))

# for each edge, route as: node1 -> hub(comm1) -> hub(comm2) -> node2
# (this is the "cheap bundling" that still looks dramatically cleaner)
route_polyline <- function(x1,y1,z1, x2,y2,z2, h1, h2) {
  data.frame(
    x = c(x1, h1$hx, h2$hx, x2, NA),
    y = c(y1, h1$hy, h2$hy, y2, NA),
    z = c(z1, h1$hz, h2$hz, z2, NA)
  )
}

EC <- E %>%
  dplyr::left_join(coords %>% dplyr::select(name,x,y,z,comm) %>% dplyr::rename(from=name, x1=x,y1=y,z1=z,c1=comm), by="from") %>%
  dplyr::left_join(coords %>% dplyr::select(name,x,y,z,comm) %>% dplyr::rename(to=name,   x2=x,y2=y,z2=z,c2=comm), by="to")

edge_col <- c("T2–T2"="#00A087FF","T3–T3"="#3C5488FF","T2–T3"="#E64B35FF")

p <- plotly::plot_ly() %>%
  plotly::add_markers(
    data = coords,
    x=~x, y=~y, z=~z,
    marker=list(size=5),
    color=~tp,
    colors=c("T2"="grey30","T3"="grey70"),
    text=~name, hoverinfo="text",
    name="nodes"
  ) %>%
  plotly::add_markers(
    data = hubs,
    x=~hx, y=~hy, z=~hz,
    marker=list(size=2),
    name="bundle hubs",
    hoverinfo="none",
    showlegend=FALSE
  )

# add bundled polylines by edge_time
for (et in names(edge_col)) {
  d <- EC %>% dplyr::filter(edge_time==et)
  if (nrow(d)==0) next
  
  all_lines <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    h1 <- hubs[hubs$comm == d$c1[i], , drop=FALSE]
    h2 <- hubs[hubs$comm == d$c2[i], , drop=FALSE]
    route_polyline(d$x1[i],d$y1[i],d$z1[i], d$x2[i],d$y2[i],d$z2[i], h1, h2)
  }))
  
  p <- p %>%
    plotly::add_trace(
      data = all_lines,
      x=~x, y=~y, z=~z,
      type="scatter3d", mode="lines",
      line=list(width=2, color=edge_col[[et]]),
      name=paste0(et," (bundled)"),
      hoverinfo="none"
    )
}

p <- p %>% layout(
  title = "Idea 2: 3D bundled bridges (community hub routing)",
  scene=list(zaxis=list(title="time", tickvals=c(0,1), ticktext=c("T2","T3")))
)

out_html <- file.path(out_dir, "idea2_3D_bundled_bridges.html")
htmlwidgets::saveWidget(p, out_html, selfcontained=TRUE)
cat("Wrote:", out_html, "\n")



# =========================
# IDEA 3 (FIXED): 3D arc diagram (two rings)
# Output: HTML (interactive)
# =========================

# ---- paths you must set ----
nodes_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/T2_to_T3_nodes_timeTagged_universe.csv"
edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/TB_combined_T2_to_T3_TC_edges_ALL_with_p_FDR.csv"
out_dir  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

# ---- packages (cold runnable) ----
pkgs <- c("readr","dplyr","igraph","plotly","htmlwidgets")
for (p in pkgs) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")
lapply(pkgs, library, character.only=TRUE)

# ---- helpers ----
edge_time_class <- function(a, b) {
  a_tp <- ifelse(startsWith(a, "T2::"), "T2", ifelse(startsWith(a, "T3::"), "T3", NA))
  b_tp <- ifelse(startsWith(b, "T2::"), "T2", ifelse(startsWith(b, "T3::"), "T3", NA))
  ifelse(a_tp=="T2" & b_tp=="T2","T2–T2",
         ifelse(a_tp=="T3" & b_tp=="T3","T3–T3",
                ifelse(!is.na(a_tp) & !is.na(b_tp),"T2–T3", NA)))
}

arc3d <- function(x1,y1,z1, x2,y2,z2, lift=0.35, n=40) {
  t <- seq(0, 1, length.out=n)
  mx <- (x1+x2)/2
  my <- (y1+y2)/2
  mz <- (z1+z2)/2 + lift
  x <- (1-t)^2*x1 + 2*(1-t)*t*mx + t^2*x2
  y <- (1-t)^2*y1 + 2*(1-t)*t*my + t^2*y2
  z <- (1-t)^2*z1 + 2*(1-t)*t*mz + t^2*z2
  data.frame(x=c(x,NA), y=c(y,NA), z=c(z,NA))
}

# ---- load nodes ----
N <- readr::read_csv(nodes_fp, show_col_types=FALSE) %>%
  dplyr::transmute(
    id = as.character(node_id_time),
    tp = as.character(timepoint)
  ) %>%
  dplyr::distinct(id, .keep_all=TRUE)

# ---- load + filter edges ----
E0 <- readr::read_csv(edges_fp, show_col_types=FALSE)
stopifnot(all(c("subset_1","subset_2","abs_rho_TC","fdr_TC","sign_TC") %in% names(E0)))

E <- E0 %>%
  dplyr::filter(is.finite(abs_rho_TC), is.finite(fdr_TC)) %>%
  dplyr::filter(abs_rho_TC > 0.3, fdr_TC < 0.05) %>%
  dplyr::transmute(
    from = as.character(subset_1),
    to   = as.character(subset_2),
    w    = as.numeric(abs_rho_TC),
    sign = as.character(sign_TC)
  ) %>%
  dplyr::filter(from %in% N$id, to %in% N$id) %>%
  dplyr::mutate(edge_time = edge_time_class(from, to))

if (nrow(E) == 0) stop("No edges left after filtering abs_rho_TC>0.3 & fdr_TC<0.05 (or nodes mismatch).")

# ---- graph ----
g <- igraph::graph_from_data_frame(
  E %>% dplyr::select(from, to),
  directed = FALSE,
  vertices = N %>% dplyr::rename(name = id)
)

# ---- order nodes by community (stable data.frame all the way) ----
comm <- igraph::cluster_louvain(g)
vnames <- igraph::V(g)$name
mem <- membership(comm)[vnames]

Vn <- tibble::tibble(name = vnames, mem = as.integer(mem)) %>%
  dplyr::arrange(mem, name) %>%
  dplyr::left_join(N, by=c("name"="id"))

# ---- ring coordinates ----
R <- 1
theta <- seq(0, 2*pi, length.out = nrow(Vn) + 1)[-(nrow(Vn) + 1)]

Vn <- Vn %>%
  dplyr::mutate(
    x = R*cos(theta),
    y = R*sin(theta),
    z = ifelse(tp=="T2", 0, 1)
  )

# ---- edges with coordinates ----
EC <- E %>%
  dplyr::left_join(Vn %>% dplyr::select(name,x,y,z) %>% dplyr::rename(from=name, x1=x,y1=y,z1=z), by="from") %>%
  dplyr::left_join(Vn %>% dplyr::select(name,x,y,z) %>% dplyr::rename(to=name,   x2=x,y2=y,z2=z), by="to") %>%
  dplyr::mutate(edge_time = edge_time_class(from, to))

edge_col <- c("T2–T2"="#00A087FF","T3–T3"="#3C5488FF","T2–T3"="#E64B35FF")

# ---- plotly ----
p <- plotly::plot_ly() %>%
  plotly::add_markers(
    data = Vn,
    x=~x, y=~y, z=~z,
    marker=list(size=5),
    color=~tp,
    colors=c("T2"="grey30","T3"="grey70"),
    text=~name, hoverinfo="text",
    name="nodes"
  )

for (et in names(edge_col)) {
  d <- EC %>% dplyr::filter(edge_time == et)
  if (nrow(d) == 0) next
  
  lines <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    arc3d(d$x1[i], d$y1[i], d$z1[i], d$x2[i], d$y2[i], d$z2[i], lift=0.35)
  }))
  
  p <- p %>%
    plotly::add_trace(
      data = lines,
      x=~x, y=~y, z=~z,
      type="scatter3d", mode="lines",
      line=list(width=2, color=edge_col[[et]]),
      name=paste0(et, " arcs"),
      hoverinfo="none"
    )
}

p <- p %>% layout(
  title = "Idea 3: 3D arc diagram (two rings) — fixed",
  scene = list(zaxis = list(title="time", tickvals=c(0,1), ticktext=c("T2","T3")))
)

out_html <- file.path(out_dir, "idea3_3D_arc_diagram_two_rings_FIXED.html")
htmlwidgets::saveWidget(p, out_html, selfcontained = TRUE)
cat("Wrote:", out_html, "\n")

# =========================
# IDEA 4: pseudo-3D parallax (static PDF-friendly)
# Output: PDF
# =========================

nodes_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/T2_to_T3_nodes_timeTagged_universe.csv"
edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/TB_combined_T2_to_T3_TC_edges_ALL_with_p_FDR.csv"
out_dir  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

pkgs <- c("readr","dplyr","igraph","ggplot2")
for (p in pkgs) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")
lapply(pkgs, library, character.only=TRUE)

edge_time_class <- function(a, b) {
  a_tp <- ifelse(startsWith(a, "T2::"), "T2", ifelse(startsWith(a, "T3::"), "T3", NA))
  b_tp <- ifelse(startsWith(b, "T2::"), "T2", ifelse(startsWith(b, "T3::"), "T3", NA))
  ifelse(a_tp=="T2" & b_tp=="T2","T2–T2",
         ifelse(a_tp=="T3" & b_tp=="T3","T3–T3",
                ifelse(!is.na(a_tp) & !is.na(b_tp),"T2–T3", NA)))
}

N <- readr::read_csv(nodes_fp, show_col_types=FALSE) %>%
  dplyr::transmute(id = as.character(node_id_time), tp=as.character(timepoint)) %>%
  dplyr::distinct(id, .keep_all=TRUE)

E0 <- readr::read_csv(edges_fp, show_col_types=FALSE)
E <- E0 %>%
  dplyr::filter(is.finite(abs_rho_TC), is.finite(fdr_TC)) %>%
  dplyr::filter(abs_rho_TC > 0.3, fdr_TC < 0.05) %>%
  dplyr::transmute(from=as.character(subset_1),
                   to  =as.character(subset_2),
                   w   =as.numeric(abs_rho_TC),
                   sign=as.character(sign_TC)) %>%
  dplyr::filter(from %in% N$id, to %in% N$id) %>%
  dplyr::mutate(edge_time=edge_time_class(from,to))

g <- igraph::graph_from_data_frame(E %>% dplyr::select(from,to), directed=FALSE, vertices=N %>% dplyr::rename(name=id))
set.seed(4)
xy <- igraph::layout_with_fr(g, niter=2500)
coords <- data.frame(name=igraph::V(g)$name, x=xy[,1], y=xy[,2], stringsAsFactors=FALSE) %>%
  dplyr::left_join(N, by=c("name"="id"))

# parallax shift
span <- max(diff(range(coords$x)), diff(range(coords$y)))
coords <- coords %>%
  dplyr::mutate(
    x2 = x + ifelse(tp=="T2", -0.55*span, +0.55*span),
    y2 = y + ifelse(tp=="T2", -0.25*span, +0.25*span)
  )

EC <- E %>%
  dplyr::left_join(coords %>% dplyr::select(name,x2,y2) %>% dplyr::rename(from=name, x1=x2,y1=y2), by="from") %>%
  dplyr::left_join(coords %>% dplyr::select(name,x2,y2) %>% dplyr::rename(to=name,   x2=x2,y2=y2), by="to")

edge_col <- c("T2–T2"="#00A087FF","T3–T3"="#3C5488FF","T2–T3"="#E64B35FF")

p <- ggplot() +
  geom_segment(
    data=EC,
    aes(x=x1,y=y1,xend=x2,yend=y2, color=edge_time),
    linewidth=0.6,
    alpha=0.8
  ) +
  geom_point(
    data=coords,
    aes(x=x2,y=y2, shape=tp),
    size=2.2
  ) +
  scale_color_manual(values=edge_col) +
  theme_void() +
  ggtitle("Idea 4: pseudo-3D parallax (static)")

out_pdf <- file.path(out_dir, "idea4_pseudo3D_parallax.pdf")
ggplot2::ggsave(out_pdf, p, width=8, height=6, device=cairo_pdf, limitsize=FALSE)
cat("Wrote:", out_pdf, "\n")



# =========================
# IDEA 5: hyperbolic-ish radial compression (prototype)
# Output: PDF
# =========================

nodes_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/T2_to_T3_nodes_timeTagged_universe.csv"
edges_fp <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/Network_nodes/TB_combined_T2_to_T3_TC_edges_ALL_with_p_FDR.csv"
out_dir  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Feb_2026/network_analysis/T2_to_T3/3D_prototypes"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

pkgs <- c("readr","dplyr","igraph","ggplot2")
for (p in pkgs) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")
lapply(pkgs, library, character.only=TRUE)

edge_time_class <- function(a, b) {
  a_tp <- ifelse(startsWith(a, "T2::"), "T2", ifelse(startsWith(a, "T3::"), "T3", NA))
  b_tp <- ifelse(startsWith(b, "T2::"), "T2", ifelse(startsWith(b, "T3::"), "T3", NA))
  ifelse(a_tp=="T2" & b_tp=="T2","T2–T2",
         ifelse(a_tp=="T3" & b_tp=="T3","T3–T3",
                ifelse(!is.na(a_tp) & !is.na(b_tp),"T2–T3", NA)))
}

N <- readr::read_csv(nodes_fp, show_col_types=FALSE) %>%
  dplyr::transmute(id=as.character(node_id_time), tp=as.character(timepoint)) %>%
  dplyr::distinct(id, .keep_all=TRUE)

E0 <- readr::read_csv(edges_fp, show_col_types=FALSE)
E <- E0 %>%
  dplyr::filter(is.finite(abs_rho_TC), is.finite(fdr_TC)) %>%
  dplyr::filter(abs_rho_TC > 0.3, fdr_TC < 0.05) %>%
  dplyr::transmute(from=as.character(subset_1),
                   to  =as.character(subset_2),
                   w   =as.numeric(abs_rho_TC),
                   sign=as.character(sign_TC)) %>%
  dplyr::filter(from %in% N$id, to %in% N$id) %>%
  dplyr::mutate(edge_time=edge_time_class(from,to))

g <- igraph::graph_from_data_frame(E %>% dplyr::select(from,to), directed=FALSE, vertices=N %>% dplyr::rename(name=id))
set.seed(5)
xy <- igraph::layout_with_fr(g, niter=3000)
coords <- data.frame(name=igraph::V(g)$name, x=xy[,1], y=xy[,2], stringsAsFactors=FALSE) %>%
  dplyr::left_join(N, by=c("name"="id"))

# ---- radial compression toward unit disk boundary ----
# map to centered coordinates
cx <- mean(coords$x); cy <- mean(coords$y)
x <- coords$x - cx
y <- coords$y - cy

r <- sqrt(x^2 + y^2)
rmax <- max(r)
r01 <- r / ifelse(rmax>0, rmax, 1)

# "hyperbolic-ish" push: tanh squeezes center, spreads boundary
k <- 2.5  # increase to push more nodes toward boundary
r_new <- tanh(k * r01) / tanh(k)

coords$xH <- ifelse(r>0, x * (r_new / r01), 0)  # scale x,y by new radial factor
coords$yH <- ifelse(r>0, y * (r_new / r01), 0)

EC <- E %>%
  dplyr::left_join(coords %>% dplyr::select(name,xH,yH) %>% dplyr::rename(from=name, x1=xH,y1=yH), by="from") %>%
  dplyr::left_join(coords %>% dplyr::select(name,xH,yH) %>% dplyr::rename(to=name,   x2=xH,y2=yH), by="to")

edge_col <- c("T2–T2"="#00A087FF","T3–T3"="#3C5488FF","T2–T3"="#E64B35FF")

p <- ggplot() +
  geom_segment(data=EC, aes(x=x1,y=y1,xend=x2,yend=y2,color=edge_time), linewidth=0.5, alpha=0.75) +
  geom_point(data=coords, aes(x=xH,y=yH, shape=tp), size=2.1) +
  scale_color_manual(values=edge_col) +
  coord_equal() +
  theme_void() +
  ggtitle("Idea 5: hyperbolic-ish radial compression (prototype)")

out_pdf <- file.path(out_dir, "idea5_hyperbolicish_radial_compression.pdf")
ggplot2::ggsave(out_pdf, p, width=7, height=7, device=cairo_pdf, limitsize=FALSE)
cat("Wrote:", out_pdf, "\n")