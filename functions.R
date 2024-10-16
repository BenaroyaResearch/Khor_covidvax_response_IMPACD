level2GatingStephan = function(gs, leafs, gate_metadata, gates, starting_node = "root", max_depth = 3, level1_nodes = NULL, cellcountCutoff = 30) {
  
  if (starting_node == "") {starting_node = "root"}
  if (starting_node != "root" && str_detect(starting_node, "root")) {
    starting_node_ = str_remove(starting_node, "root")
  } else {
    starting_node_ = starting_node
  }
  
  # check if starting_node exists in gs
  if ( !(starting_node_ %in% gs_get_pop_paths(gs, path = "full")) ) {stop("Starting node not detected in gs, you need to use root_level_gating first if you don't start at 'root'.")}
  
  if (is.null(max_depth)) {max_depth = length(unique(str_remove(leafs, "\\+|\\-"))) } # check for number unique nodes
  
  keep_going = TRUE
  
  depth_ = 1
  paths = c()
  
  for (depth_ in 1: max_depth) {
    
    message( paste("Gating depth:", depth_) )
    
    if (depth_ == 1) {
      parent_nodes = starting_node
      
    } else {
      parent_nodes = dplyr::filter(paths, depth == depth_-1)
      parent_nodes = filter_duplicate_paths(parent_nodes)
      if (nrow(parent_nodes) == 0) {message("Exhausted leaf paths"); break}
    }
    
    if ((depth_ == 1) & !(is.null(level1_nodes))) {
      paths_ = new_paths(level1_nodes, parent_nodes)
    } else {
      paths_ = new_paths(leafs, parent_nodes)
    }
    
    paths_$depth = depth_
    
    message( paste("Gating", nrow(paths_), "nodes") )
    
    paths = rbind(paths, paths_)
    
    for (iRow in 1:nrow(paths_)) { # turn into apply?
      gs = apply_gate(gs, paths_$node[iRow], gates, gate_metadata, paths_$parent[iRow])
    }
    
    recompute(gs)
    
    message("Pruning low yield paths")
    counts_ = gs_pop_get_count_fast(gs, subpopulations = paths_$gs_path)
    
    paths_before_pruning = nrow(paths)
    
    paths = filter_low_count_paths(counts_, paths, cellcountCutoff = cellcountCutoff)
    rownames(paths) = NULL
    message( paste("Eliminated", paths_before_pruning-nrow(paths), "paths with <", cellcountCutoff, "cells" ))
    message( paste(nrow(paths), "total populations \n" ))
  }
  
  message("Recalculating population counts")
  recompute(gs)
  
  return(paths)
}

filter_low_count_paths = function(counts, gating_paths, cellcountCutoff = 30) {
  summary = counts %>%
    group_by(Population) %>%
    summarise(nCells = sum(Count))
  
  summary$pathsToClear = summary$nCells < cellcountCutoff
  # skip, if there aren't any paths that need to be filtered out
  if (!any(summary$pathsToClear)) {return(gating_paths)}
  
  summary$Population_regexp = str_replace_all(summary$Population, "\\+", "\\\\\\+")
  summary$Population_regexp = str_replace_all(summary$Population_regexp, "\\-", "\\\\\\-")
  
  pathsToRemove = paste0(summary$Population_regexp[summary$pathsToClear], collapse = "|")
  
  gating_paths = gating_paths[!str_detect(gating_paths$gs_path, pathsToRemove), ] # remove paths that we do not want
  
  return(gating_paths)
}

new_paths = function(leafs, parent_nodes) {
  paths = c()
  
  if (is.character(parent_nodes)) {
    paths = data.frame(node = leafs, parent = parent_nodes)
    paths$population = paste(paths$parent, paths$node, sep = "/")
    paths$gs_path = str_remove(paths$population, "root")
    
  } else {
    for (iParent in 1:nrow(parent_nodes)) {
      paths_ = data.frame(node = leafs, parent = parent_nodes$population[iParent])
      paths_$population = paste(paths_$parent, paths_$node, sep = "/")
      paths_$gs_path = str_remove(paths_$population, "root")
      
      paths = rbind(paths, paths_)
    }
  }
  
  paths = filter_double_paths(paths)
  
  return(paths)
}

filter_low_count_paths = function(counts, gating_paths, cellcountCutoff = 30) {
  summary = counts %>%
    group_by(Population) %>%
    summarise(nCells = sum(Count))
  
  summary$pathsToClear = summary$nCells < cellcountCutoff
  # skip, if there aren't any paths that need to be filtered out
  if (!any(summary$pathsToClear)) {return(gating_paths)}
  
  summary$Population_regexp = str_replace_all(summary$Population, "\\+", "\\\\\\+")
  summary$Population_regexp = str_replace_all(summary$Population_regexp, "\\-", "\\\\\\-")
  
  pathsToRemove = paste0(summary$Population_regexp[summary$pathsToClear], collapse = "|")
  
  gating_paths = gating_paths[!str_detect(gating_paths$gs_path, pathsToRemove), ] # remove paths that we do not want
  
  return(gating_paths)
}



filter_double_paths = function(df) {
  nodes = unique(str_remove(df$node, "\\+|\\-"))
  
  df$filter = FALSE
  
  # step through all nodes and make sure that each node is only represented
  # once in each path, e.g. TIGIT+/LAG3+/LAG3- needs to be removed since
  # LAG3 is represented as pos and negative gate
  # Also remove TIGIT+/LAG3+/LAG3+
  for (i in 1:length(nodes)) {
    df$filter = ifelse(str_detect(df$gs_path, paste0(nodes[i], "\\+")) & str_detect(df$gs_path, paste0(nodes[i], "\\-")), TRUE, df$filter)
    df$filter = ifelse( ( str_count(df$gs_path, paste0(nodes[i], "\\+")) > 1 ) | ( str_count(df$gs_path, paste0(nodes[i], "\\-")) > 1), TRUE, df$filter)
  }
  # remove all rows where filter is TRUE
  df = df[!df$filter,]
  
  # remove the filter column
  df = df %>% select(-filter)
  rownames(df) = NULL
  
  return(df)
}


filter_duplicate_paths = function(df) {
  nodes = unique(str_remove(df$node, "\\+|\\-"))
  
  nodes = c(paste0(nodes, "\\+"), paste0(nodes, "\\-"))
  
  masks = lapply(df$population, function(x) { ifelse(str_detect(x, nodes), "1", "0") })
  
  for (i in 1:length(masks)) {
    df$mask[i] = unlist(paste0(masks[[i]], collapse = ""))
  }
  
  df = df[!duplicated(df$mask),]
  df = df %>% select(-mask)
  
  rownames(df) = NULL
  return(df)
}

apply_gate = function(gs, gateName, gates, gate_metadata, node) {
  
  if (gate_metadata$logical_gate[gate_metadata$name == gateName] == "NOT") {
    # if it is a NOT gate, add the gate that the boolean not gate is based upon
    complimentaryGateName = flipGateName(gateName)
    
    gs = add_new_node(gs, complimentaryGateName, gates, node)
    
  } else if (gate_metadata$logical_gate[gate_metadata$name == gateName] == "OR") {
    
    # remove +/- and then add "_", to identify related subgates
    subgates = names(gates)[str_detect(names(gates), paste0(str_remove(gateName, c("\\+|-")), "_"))]
    
    for (subgate_ in subgates) {
      gs = add_new_node(gs, subgate_, gates, node)
    }
    
  } else if (str_detect(gateName, "\\-$")) {
    posGateName = flipGateName(gateName)
    gs = add_new_node(gs, posGateName, gates, node)
  }
  
  gs = add_new_node(gs, gateName, gates, node)
  
  return(gs)
}

add_new_node = function(gs, gateName, gates, parent_node) {
  existingNodes = gs_get_pop_paths(gs, path = "full")
  nodeToAdd = paste(parent_node, gateName, sep = "/")
  
  if (str_remove(nodeToAdd, "root") %in% existingNodes) {return (gs)}
  
  gs_pop_add(gs, gates[[gateName]], parent = parent_node)
  
  return(gs)
  
}