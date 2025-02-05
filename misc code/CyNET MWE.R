# Load necessary packages
library(igraph)
library(visNetwork)
library(ggplot2)

# Step 1: Generate synthetic immune cell subset frequency data
set.seed(123)
n_samples <- 10
n_subsets <- 6

# Creating a synthetic dataset with 6 cell subsets and 10 samples
cell_subsets <- matrix(runif(n_samples * n_subsets, min = 0, max = 100), 
                       nrow = n_samples, 
                       ncol = n_subsets)
colnames(cell_subsets) <- c("CD4+ T cells", "CD8+ T cells", "B cells", 
                            "NK cells", "Monocytes", "Dendritic cells")
rownames(cell_subsets) <- paste0("Sample_", 1:n_samples)

# Step 2: Calculate correlation matrix
cor_matrix <- cor(cell_subsets, method = "pearson")

# Step 3: Construct the network based on correlation threshold
# Define a correlation threshold for significant edges
cor_threshold <- 0.5
edges <- which(abs(cor_matrix) > cor_threshold & cor_matrix != 1, arr.ind = TRUE)
edge_list <- data.frame(
  from = rownames(cor_matrix)[edges[, 1]],
  to = colnames(cor_matrix)[edges[, 2]],
  weight = cor_matrix[edges]
)

# Step 4: Create the graph object using igraph
g <- graph_from_data_frame(d = edge_list, directed = FALSE)

# Calculate degree centrality for each node
V(g)$degree_centrality <- degree(g)

# Step 5: Visualize the network
# Convert igraph to visNetwork format
nodes <- data.frame(id = V(g)$name, 
                    label = V(g)$name, 
                    value = V(g)$degree_centrality,
                    title = paste0("Degree Centrality: ", V(g)$degree_centrality))

edges <- data.frame(from = edge_list$from, 
                    to = edge_list$to, 
                    value = abs(edge_list$weight), 
                    title = paste0("Correlation: ", round(edge_list$weight, 2)))

# Visualize with visNetwork
visNetwork(nodes, edges) %>% 
  visOptions(highlightNearest = TRUE, 
             nodesIdSelection = TRUE) %>%
  visEdges(smooth = FALSE) %>%
  visPhysics(stabilization = TRUE) %>%
  visLayout(randomSeed = 123)

# Step 6: Analyze and visualize centrality using ggplot2
centrality_df <- data.frame(Subset = V(g)$name, 
                            DegreeCentrality = V(g)$degree_centrality)

ggplot(centrality_df, aes(x = Subset, y = DegreeCentrality, fill = Subset)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "Degree Centrality of Immune Cell Subsets",
       x = "Immune Cell Subset",
       y = "Degree Centrality") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
