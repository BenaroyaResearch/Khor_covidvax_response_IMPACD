library(treemap)
library(data.tree)
library(tidyverse)
library(igraph)

# Convert the nodes dataframe into a hierarchical structure for igraph

nodes$pathString <- paste("CD4 RO+", nodes$pathInCompartment, sep = "/")


nodes_ <- nodes[1:50, ]

edges <- data.frame(from = character(0), to = character(0), stringsAsFactors = FALSE)

for (iRow in 1:nrow(nodes_)) {
  if (nodes_$depth[iRow] == 1) {
    edge = data.frame(from = "CD4 RO+", to = nodes_$pathString[iRow], stringsAsFactors = FALSE)
  } else if (nodes_$depth[iRow] == 2) {
    edge = data.frame(from = paste("CD4 RO+", nodes_$terminal_node[iRow], sep = "/"), to = nodes_$pathString[iRow], stringsAsFactors = FALSE)
  } else {
    edge = data.frame(from = paste("CD4 RO+", nodes_$modifier_2[iRow], nodes_$terminal_node[iRow], sep = "/"), to = nodes_$pathString[iRow], stringsAsFactors = FALSE)
  }
  edges <- rbind(edges, edge)
  
}

# Create igraph object from the edges
graph <- graph_from_data_frame(edges, directed = FALSE)

# Assign colors to nodes based on terminal_node
V(graph)$terminal_node <- nodes_$terminal_node[match(V(graph)$name, nodes_$pathString)]
colors <- scales::hue_pal()(length(unique(V(graph)$terminal_node)))
V(graph)$color <- colors[match(V(graph)$terminal_node, unique(V(graph)$terminal_node))]

# Plot the graph
plot(graph,
     vertex.color = V(graph)$color,
     vertex.size = 10,
     vertex.label.cex = 0.7,
     vertex.label.color = "black",
     vertex.frame.color = "white",
     edge.arrow.size = 0.5)



get.edge.ids(graph, c("CD4 RO+", "CD4 RO+/CD16+/CRTH2+") )

