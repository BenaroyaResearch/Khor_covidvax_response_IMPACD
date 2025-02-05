# Example: Define phenotypes with binary presence/absence of markers
phenotypes <- data.frame(
  Marker1 = c(1, 1, 0, 0),
  Marker2 = c(1, 0, 1, 1),
  Marker3 = c(0, 1, 0, 1)
)
rownames(phenotypes) <- c("Phenotype1", "Phenotype2", "Phenotype3", "Phenotype4")


install.packages("igraph")
library(igraph)

# Function to check if two phenotypes differ by exactly one marker
differ_by_one_marker <- function(phenotype1, phenotype2) {
  sum(phenotype1 != phenotype2) == 1  # Check if exactly one marker is different
}


# Initialize an empty graph
g <- graph.empty(n = nrow(phenotypes), directed = FALSE)

# Set phenotype names as node labels
V(g)$name <- rownames(phenotypes)

# Add edges between phenotypes that differ by exactly one marker
for (i in 1:(nrow(phenotypes) - 1)) {
  for (j in (i + 1):nrow(phenotypes)) {
    if (differ_by_one_marker(phenotypes[i, ], phenotypes[j, ])) {
      g <- add_edges(g, c(rownames(phenotypes)[i], rownames(phenotypes)[j]))
    }
  }
}

# Plot the network of phenotypes
plot(g, vertex.label = V(g)$name, vertex.size = 30, vertex.color = "skyblue", edge.color = "gray")
