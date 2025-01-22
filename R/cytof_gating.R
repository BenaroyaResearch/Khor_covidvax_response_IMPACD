getGatingSet = function(design) {
  gs = list()
  
  print("Setting up gating sets for each batch...")
  
  for (batch_ in unique(design$batch)) {
    samples_ = dplyr::filter(design, batch == batch_)
    
    print(paste0("batch: ", batch_, " samples: ", nrow(samples_)))
    flowSet = read.flowSet(samples_$transformedFcs,
                           truncate_max_range = FALSE)
    
    gs[[batch_]] = GatingSet(flowSet)
  }
  
  return(gs)
}

add_new_node_workspace = function(gs, node, gate, parent) {
  if (parent == "root") {
    nodeToAdd = paste0("/", node)
  } else {
    nodeToAdd = paste0(parent, "/", node)
  }
  
  existingNodes = gs_get_pop_paths(gs, path = "full")
  
  if (nodeToAdd %in% existingNodes) {return (nodeToAdd)}
  
  gs_pop_add(gs, gate, parent = parent)
  
  return(nodeToAdd)
}



# gate for the rootpath - rootPathGates must be in the same order that you want the rootpath to be in
getRootPathTcells = function(pathToGate, gateList, gates, gs = NULL) {
  
  pathToGate = str_split(pathToGate, "/")[[1]]
  
  parent = "root"
  
  for (i in 1:length(pathToGate) ) {
    nodeToAdd = pathToGate[i]
    if (is.null(gs)) { message(nodeToAdd) }
    
    cellType_ = ifelse(str_detect(parent, "CD4"), "CD4", 
                       ifelse(str_detect(parent, "CD8"), "CD8", NA))
    
    RA_ = ifelse(str_detect(parent, "RA\\+-"), "RA+-", 
                 ifelse(str_detect(parent, "RA\\+(?!-)"), "RA+", NA))
    
    iGate =  which(gateList$node == nodeToAdd)
    if (length(iGate) > 1 & !is.na(cellType_)) { # & nodeToAdd != "NOT Q2: 155Gd_CD62L+ , 167Er_CD27+"
      iGate = iGate[gateList$cellType[iGate] == cellType_]
    } else if (length(iGate) > 1 & str_detect(nodeToAdd, " and ")) { # catch the CD62+ gate for the non-PBs used in the supervised signatures "Q2: 155Gd_CD62L+ , 167Er_CD27+ and Q3: 155Gd_CD62L+ , 167Er_CD27-" - we are going to use the CD4 RA+ gate
      iGate = iGate[gateList$cellType[iGate] == "CD4"]
    }
    
    if (length(iGate) > 1 & !is.na(RA_) ) { # & nodeToAdd != "NOT Q2: 155Gd_CD62L+ , 167Er_CD27+") {
      iGate = iGate[gateList$RA[iGate] == RA_]
    } else if (nodeToAdd %in% c("Tscm", "Q2: 155Gd_CD62L+ , 167Er_CD27+") ) { # catch the CD8Teff/Tstem or CD8Teff/TPEX where we don't have an RA gate
      iGate = iGate[gateList$RA[iGate] == "RA+"]
    } else if (length(iGate) > 1 & str_detect(nodeToAdd, " and ")) { # catch the CD62+ gate used in the supervised signatures "Q2: 155Gd_CD62L+ , 167Er_CD27+ and Q3: 155Gd_CD62L+ , 167Er_CD27-" where we not necessarily have an RA gate
      iGate = iGate[gateList$RA[iGate] == "RA+"]
    }
    
    # if iGate > 1, error, and print
    if (length(iGate) > 1) {
      print(paste0("Error: ", nodeToAdd, " has multiple gates:", paste0(iGate, collapse = ", ")))
    }
    
    
    # add the gates we depend on
    additionalGates = unlist(gateList$dependsOn[iGate])
    if (length(additionalGates) > 1 | !(any(is.na(additionalGates))) ) {
      
      for (iGate_ in 1:length(additionalGates)) {
        
        if (is.character(additionalGates[iGate_])) {
          idx = which(gateList$node == additionalGates[iGate_])
          if (!is.na(cellType_)) {
            idx = idx[gateList$cellType[idx] == cellType_]
          }
          if (!is.na(RA_)) {
            idx = idx[gateList$RA[idx] == RA_]
          }
        } else {
          idx = gateList$idx[additionalGates[iGate_] ]
        }
        
        if (is.null(gs)) { 
          print(paste0("Extra node: ", gateList$node[idx])  )
        } else {
          additionalNode_ = add_new_node_workspace(gs, gateList$node[idx], gates[[idx]], parent)
        }
      }
    }
    
    idx = gateList$idx[iGate]
    
    if (is.null(gs)) { 
      if (parent == "root") {
        parent = paste0("/", nodeToAdd)
      } else {
        parent = paste0(parent, "/", nodeToAdd)
      }
      print(parent)
    } else {
      
      parent = add_new_node_workspace(gs, nodeToAdd, gates[[idx]], parent)
    }
  }
  return(parent)
}

getRawCounts = function(gs, design) {
  population_counts = list()
  for (batch_ in unique(design$batch)) {
    pop_counts_ = gs_pop_get_count_fast(gs[[batch_]], format = "long")
    population_counts[[batch_]] = pop_counts_
  }
  
  counts = bind_rows(population_counts)
  
  counts$PercentParent = counts$Count/counts$ParentCount*100
  counts$PercentParent[is.na(counts$PercentParent)] = NA
  
  return(counts)
}

processGatingPaths = function(summary, max_depth = 1) {
  
  columns = colnames(summary)
  
  if (!"path" %in% columns) {
    summary$path = summary$Population
  }
  
  # determine gating depth for each population
  summary$depth = str_count(summary$path, "/")
  
  # determine gating depth of the root path
  root_path_length = max(summary$depth)-max_depth
  
  # split all gating paths into a matrix so that gating results can be more
  # easily extracted later
  pathing = str_split(str_remove(summary$path, '^/'), "/", simplify = TRUE)
  
  # determine the root path
  # root_path = paste(pathing[nrow(summary), 1:root_path_length], collapse = "/")
  # summary$root_node = root_path
  
  # determine terminal node
  summary$terminal_node = pathing[cbind(1:nrow(pathing), summary$depth)]
  
  # determine gating depth after root path
  summary$depth = summary$depth - root_path_length
  
  # No need to extract modifiers if max_depth is 1
  if (max_depth == 1) {return(summary)}
  
  # determine what the maximum number of modifiers must have been
  max_modifiers = max_depth -1
  
  # determine all modifiers and add columns for them, will generate columns of
  # the type modifier_1, modifier_2, ... up to the maximum number of modifiers
  for (i_modifier in 1:max_modifiers ){
    column_name = paste0("modifier", "_", i_modifier)
    
    summary[[column_name]] = ""
    
    idx = which(summary$depth>i_modifier)
    
    summary[idx, column_name] = pathing[cbind(idx, root_path_length+i_modifier)]
  }
  
  return(summary)
}

assignRoot = function(nodes, rootPaths) {
  # Escape both + and - signs in rootPaths
  escaped_rootPaths <- sapply(rootPaths, function(path) {
    path <- str_replace_all(path, "\\+", "\\\\+")  # Escape +
    path <- str_replace_all(path, "\\-", "\\\\-")  # Escape -
    return(path)
  })
  
  # Create a new column in counts
  nodes <- nodes %>%
    rowwise() %>%  # rowwise to evaluate for each row
    mutate(
      rootPath = {
        match <- sapply(names(escaped_rootPaths), function(x) {
          # Match complete paths (followed by a '/' or end of string '$')
          str_detect(path, paste0(escaped_rootPaths[[x]], "(/|$)"))
        })
        if(any(match)) {
          names(escaped_rootPaths)[which(match)[1]]  # Return the first match's name from rootPaths
        } else {
          NA  # No match found
        }
      },
      # Remove the rootPath portion from Population to get pathInCompartment
      pathInCompartment = ifelse(!is.na(rootPath), 
                                 str_remove(path, paste0(escaped_rootPaths[rootPath], "(/|$)")), 
                                 NA)
    ) %>%
    ungroup()  # undo rowwise
  
  return (nodes)
  
} 


convertToMatrix = function(counts, depths = c(1, 2, 3)) {
  counts = dplyr::filter(counts, depth %in% depths)
  
  pctParent =     spread(dplyr::select(counts, sampleName, PercentParent, subset), key = sampleName, value = PercentParent)
  parentCounts =  spread(dplyr::select(counts, sampleName, ParentCount,   subset), key = sampleName, value = ParentCount)
  popCounts =     spread(dplyr::select(counts, sampleName, Count,         subset), key = sampleName, value = Count)
  
  rownames(pctParent) = pctParent$subset
  rownames(parentCounts) = parentCounts$subset
  rownames(popCounts) = popCounts$subset
  
  pctParent = dplyr::select(pctParent, -subset)
  parentCounts = dplyr::select(parentCounts, -subset)
  popCounts = dplyr::select(popCounts, -subset)
  
  return(list(pctParent = pctParent, parentCounts = parentCounts, popCounts = popCounts))
}


gateAndSave = function(path_) {
  print(paste0("IMPACD gating all batches for: ", rootPaths$name[path_]) )
  
  gs = getGatingSet(design)
  
  for (batch_ in unique(design$batch) ) {
    
    print(paste0("Batch ", batch_,": root") )
    x_ = getRootPathTcells(rootPaths$path[path_], gateListAll, gatesAll[[batch_]], gs[[batch_]])
    
    print(paste0("Batch ", batch_,": IMPACD") )
    rootPath = str_split(rootPaths$path[path_], "/")[[1]]
    
    modifierNodes = dplyr::filter(gateListAll, type == "modifier") 
    modifierNodes = dplyr::filter(modifierNodes, !(node %in% rootPath))
    if (any(str_detect(rootPaths$path[path_], "CD27"))) {
      modifierNodes = dplyr::filter(modifierNodes, node != "CD27+")
    }
    
    # make a list modifierGates, which uses the entries in gatesAll[[batch_]][idx] where idx is the index of the modifierNodes
    modifierGates = gatesAll[[batch_]][modifierNodes$idx]
    names(modifierGates) = modifierNodes$node
    
    
    gatemetadata = data.frame(name = modifierNodes$node,
                              gate_type = "2D", 
                              marker1 = NA, 
                              marker2 = NA, 
                              original_gate_position = NA, 
                              logical_gate = FALSE, 
                              transformed_gate_position = NA)
    
    
    
    
    
    level2_paths = level2Gating(gs[[batch_]] , 
                                modifierNodes$node, gatemetadata, modifierGates, 
                                paste0("/", rootPaths$path[path_]),
                                max_depth = 3,
                                level1_nodes = modifierNodes$node,
                                cellcountCutoff = 0) 
    
    
  }
  
  counts = getRawCounts(gs, design)
  
  # write counts to an Rdata file
  fname = str_replace_all(rootPaths$name[path_], "/", "_")
  dataFileName = paste0(fname, ".Rdata")
  save(counts, file = file.path(rawCountsDir, dataFileName) )
  
  # combine with design
  counts = merge(counts, design, by.x = "name", by.y = "fcsName")
  # rename column name to fcsName
  colnames(counts)[colnames(counts) == "name"] = "fcsName"
  counts = dplyr::filter(counts, control == FALSE)
  
  # extract the populations
  nodes = data.frame(path = unique(counts$Population))
  
  nodes = processGatingPaths(nodes, max_depth = 3)
  
  nodes = assignRoot(nodes, rootPaths$path[path_])
  nodes$pathInCompartment = str_remove(nodes$pathInCompartment, "^/")
  
  nodes$subset = paste(rootPaths$name[path_], nodes$pathInCompartment, sep = "/")
  # remove trailing / from subset
  nodes$subset = str_remove(nodes$subset, "/$")
  
  nodes$subset[is.na(nodes$rootPath)] = NA
  
  
  counts = merge(counts, nodes, by.x = "Population", by.y = "path")
  
  matrices = convertToMatrix(dplyr::filter(counts, !is.na(subset)), depths = c(0, 1, 2, 3))
  
  # matrices = convertToMatrix(counts, depths = c(0, 1, 2, 3))
  
  matrices[["nodes"]] = nodes
  matrices[["design"]] = design
  
  # save matrices
  save(matrices, file = file.path(processedCountsDir, dataFileName))
  
  return("Done")
}



gateSupervisedSignatures = function(gs, design, signatures, gateListAll, gatesAll) {
  uniqueSignatures =  unique(signatures$path)
  
  print (paste0("Gating ", length(uniqueSignatures), " unique signatures across all batches.") )
  
  i = 1
  for (signature_ in uniqueSignatures) {
    print(paste0(signature_) )
    
    for (batch_ in unique(design$batch) ) {
    x_ = getRootPathTcells(signature_, gateListAll, gatesAll[[batch_]], gs[[batch_]])

    }
    i = i + 1
  }
  
  for (batch_ in unique(design$batch) ) {
    recompute(gs[[batch_]])
  }
  
  counts = getRawCounts(gs, design)
  
  return(counts)
}
