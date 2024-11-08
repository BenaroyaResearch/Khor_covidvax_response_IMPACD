runModel = function(pctParent, popCounts, weights, design, family = "gaussian", cutOff = 10) {
  #'@title runModel
  #'@description This function runs a linear model on the CyTOF data. It uses the pctParent, popCounts, weights and design data to fit a linear model using age, sex, and studyGroup as covariates. The function returns a list of models. Fits are only returned for subsets where the median count of at least on study group is greater than the cutOff.
  #'@param pctParent Matrix of percent parent data, with rows corresponding to subsets and columns corresponding to samples.
  #'@param popCounts Matrix of population counts, with rows corresponding to subsets and columns corresponding to samples.
  #'@param weights Matrix of weights (parent counts), with rows corresponding to subsets and columns corresponding to samples.
  #'@param design Table with meta data
  #'@param family Modeling family
  #'@param cutOff Optional (default = 10), minimum median count for a subset to be included in the analysis
  #'@return A list of fits.
  
  models = list()
  
  message("Running linear model using ", family, " response for ", nrow(pctParent), " subsets")
  
  pb <- txtProgressBar(min = 0, max = nrow(pctParent), style = 3)
  i = 0
  
  zeroCounts = c()
  
  for (subset_ in row.names(pctParent)) {
    # update the progress bar
    i = i + 1
    setTxtProgressBar(pb, i)
    
    data = data.frame(sampleName = colnames(pctParent),
                      pctParent = as.numeric(pctParent[subset_,]),
                      count = as.numeric(popCounts[subset_,]),
                      weights = as.numeric(weights[subset_,])
    )
    
    data = merge(data, design, by.x = "sampleName", by.y = "sampleName")
    # summarize data, get median for count by studygroup
    medianCount = data %>%
      group_by(studyGroup) %>%
      summarize(medianCount = median(count))
    
    if (!any(medianCount$medianCount >= cutOff)) {
      zeroCounts = c(zeroCounts, subset_)
      next
    }
    
    if (sum(data$pctParent, na.rm = T) == 0) {
      zeroCounts = c(zeroCounts, subset_)
      next
    }
    
    
    
    if (family == "gaussian") {
      data$weights[data$weights == 0] = 1e-10
      fit = glm(pctParent ~ studyGroup*sex*ageAtDraw, data = data, weights = data$weights)
    } else if (family == "binomial") {
      
      # have to think about the weights - with a binomial model, they have to be integers (correspond to the "number of trials")
      data$weights = round(data$weights)
      data$weights = as.integer(data$weights)
      
      data$pctParent = data$pctParent/100
      fit = glm(pctParent ~ studyGroup*sex*ageAtDraw, data = data, weights = data$weights, family = binomial(link = "logit"))
    } else if (family == "beta") {
      # need to implement beta
      # this might help with including that + random effect even maybe?
      # https://www.reddit.com/r/rstats/comments/16azcem/family_choice_for_glm_with_01_dependent_variable/
    }
    
    models[[subset_]] = fit
    
  }
  # close the progress bar
  close(pb)
  
  return(models)
}

contrastDSvsTC = function(models, subsets, design, pctParent, popCounts, weights) {
  
  # Message
  message("Calculating contrasts for DS vs TC for ", length(models), " subsets")
  
  stats = c()
  pb <- txtProgressBar(min = 0, max = length(models), style = 3)
  i = 0
  emm_options("msg.interaction" = FALSE)
  
  for (subset_ in names(models)) {
    i = i + 1
    setTxtProgressBar(pb, i)
    
    emm <- emmeans(models[[subset_]], ~ studyGroup, cov.reduce = mean)
    coefs = as.data.frame(emmeans(models[[subset_]], ~ studyGroup, cov.reduce = mean))
    
    contrasts_ <- contrast(emm, method = "pairwise")
    contrasts_ = as.data.frame(contrasts_)
    
    contrasts_$foldChange = NA
    for (j in 1:nrow(contrasts_)) {
      contrasts_$foldChange[j] = dplyr::filter(coefs, studyGroup == "DS")$emmean / dplyr::filter(coefs, studyGroup == "TC")$emmean
    }
    
    contrasts_$subset = subset_
    
    stats = rbind(stats, contrasts_)
  }
  # close the progress bar
  close(pb)
  
  emm_options("msg.interaction" = TRUE)
  
  stats = merge(stats, subsets, by = "subset")
  
  stats$comparison = "DS vs TC"
  comparisons = unique(stats$comparison)
  
  
  message("Calculating summary statistics")
  summaryStats = c()
  
  pb <- txtProgressBar(min = 0, max = length(comparisons), style = 3)
  i = 0
  
  for (comparison_ in comparisons) {
    setTxtProgressBar(pb, i)
    control_group_ = "TC"
    study_group_ = "DS"
    
    stats_ = stats %>% 
      dplyr::filter(comparison == comparison_) %>%
      dplyr::select(comparison, subset)
    
    
    control_samples = dplyr::filter(design, studyGroup == control_group_)$sampleName
    study_samples = dplyr::filter(design, studyGroup == study_group_)$sampleName
    
    counts_control = popCounts[stats_$subset, control_samples]
    counts_study = popCounts[stats_$subset , study_samples]
    pctParent_control = pctParent[stats_$subset, control_samples]
    pctParent_study = pctParent[stats_$subset, study_samples]
    
    weights_control = weights[stats_$subset, control_samples]
    weights_study = weights[stats_$subset, study_samples]
    
    # calculate the median and sd of the counts
    # we have to make sure that we do this based on only the samples that had a 
    # nonzero count in the parent population (which is what we use the weights for)
    for (iSubset in 1:nrow(stats_) ) {
      controls_idx = weights_control[iSubset, ] > 0
      study_idx = weights_study[iSubset, ] > 0
      
      counts_control_subset = as.numeric(counts_control[iSubset, controls_idx])
      counts_study_subset = as.numeric(counts_study[iSubset, study_idx])
      
      pctParent_control_subset = as.numeric(pctParent_control[iSubset, controls_idx])
      pctParent_study_subset = as.numeric(pctParent_study[iSubset, study_idx])
      
      stats_$medianCountsControl[iSubset] = median(counts_control_subset)
      stats_$meanCountsControl[iSubset] =   mean(counts_control_subset)
      stats_$sdCountsControl[iSubset] =     sd(counts_control_subset)
      stats_$medianCountsStudy[iSubset] =   median(counts_study_subset)
      stats_$meanCountsStudy[iSubset] =     mean(counts_study_subset)
      stats_$sdCountsStudy[iSubset] =       sd(counts_study_subset)
      
      stats_$medianPctParentControl[iSubset] = median(pctParent_control_subset)
      stats_$meanPctParentControl[iSubset] =   mean(pctParent_control_subset)
      stats_$sdPctParentControl[iSubset] =     sd(pctParent_control_subset)
      stats_$medianPctParentStudy[iSubset] =   median(pctParent_study_subset)
      stats_$meanPctParentStudy[iSubset] =     mean(pctParent_study_subset)
      stats_$sdPctParentStudy[iSubset] =       sd(pctParent_study_subset)
      
    }
    
    #merge into stats
    summaryStats = rbind(summaryStats, stats_)
    
    i = i + 1
  }
  # close the progress bar
  setTxtProgressBar(pb, i)
  close(pb)
  
  stats = merge(stats, summaryStats, by = c("comparison", "subset"))
  
  stats = multipleTestCorrection(stats)
  
  return(stats)
}

multipleTestCorrection = function(stats) {
  # for each unique group run multiple test correction on the p-values
  for (comparison_ in unique(stats$comparison)) {
    stats$fdr[stats$comparison == comparison_] = p.adjust(stats$p.value[stats$comparison == comparison_], method = "BH")
  }
  stats = dplyr::relocate(stats, fdr, .after = p.value)
}

getLevel1 = function(stats) {
  level1 = c()
  
  for (comparison_ in unique(stats$comparison)) {
    level1_ = dplyr::filter(stats, comparison == comparison_, depth == 1)
    level1_$fdr = p.adjust(level1_$p.value, method = "BH")
    level1 = rbind(level1, level1_)
  }
  
  level1 = dplyr::select(level1, -modifier_1, -modifier_2)
  
  return(level1)
}

modifierAnalysisDSvsTC = function(stats, design, pctParent, weights, fdrCutoff = 0.05, pCutoff = 0.05) {
  
  # fdrCutoff = 0.05 # cut off for whats significant in stats
  # pCutoff = 0.05 # cut off when comparing child vs parent distribution
  
  
  fullReport = c()
  removed_from_report = c()
  fullModifierComparisons = c()
  
  comparisons = dplyr::select(stats, comparison) %>% distinct()
  
  verbose = T
  
  control_group_ = "TC"
  study_group_ = "DS"
  
  for (comparison_ in comparisons$comparison) {
    
    
    stats_ = dplyr::filter(stats, 
                           comparison == comparison_, 
                           (medianCountsControl >= 10 |  medianCountsStudy >= 10),
                           fdr < fdrCutoff)
    
    if (nrow(stats_) == 0) {
      message(paste0("No significant differences in ", comparison_, ". Skipping."))
      next
    }
    
    message(paste0("Starting modifier analysis of ", control_group_, " vs ", study_group_, "."))
    
    # background correct counts
    control_samples = dplyr::filter(design, studyGroup == control_group_)$sampleName
    study_samples = dplyr::filter(design, studyGroup == study_group_)$sampleName
    
    pctParent_control = pctParent[stats_$subset, control_samples]
    pctParent_study = pctParent[stats_$subset , study_samples]
    
    # subtract the median count from stats_$medianCountsControl from the counts
    # pctParent_control_corrected = pctParent_control - stats_$medianPctParentControl # don't need the control group since we are correcting by the median of the controls
    pctParent_study_corrected = pctParent_study - stats_$medianPctParentControl
    
    weights_control = weights[stats_$subset, control_samples]
    weights_study = weights[stats_$subset, study_samples]
    
    max_depth = max(stats_$depth)
    
    subpopulations = list()
    for (depth_ in 1:max_depth) {
      subpopulations[[depth_]] = dplyr::filter(stats_, depth == depth_)
    }
    
    initialized = F
    modifierComparisons = c()
    
    for (depth_ in 1:(max_depth-1) ) {
      nPops = nrow(subpopulations[[depth_]])
      
      if (nPops == 0) {next}
      
      if (!initialized) {
        report = subpopulations[[depth_]]
        report$modifierAnalysisAgainst = NA
        report$modifierAnalysisPvalue = NA
        initialized = T
      }
      
      if (verbose) message(paste0("Modifier analysis of ", nrow(subpopulations[[depth_ + 1]]), " subpopulations with fdr corrected p-value < ", fdrCutoff, " at gating depth ", (depth_+1), ".") )
      iPop = 0
      
      if (verbose) pb = txtProgressBar(min = iPop, max = nPops, style = 3)
      
      for (iPop in 1:nPops) {
        if (verbose) setTxtProgressBar(pb, iPop)
        
        population_ = subpopulations[[depth_]][iPop, ]
        
        background_corrected_x = as.numeric(pctParent_study_corrected[population_$subset, weights_study[population_$subset, ] > 0] )
        
        
        # find children
        children = dplyr::filter(stats_, terminal_node == population_$terminal_node, depth == population_$depth + 1)
        if (nrow(children) == 0) {next}
        
        children$modifierAnalysisAgainst = NA
        children$modifierAnalysisPvalue = NA
        
        # parents = c()
        for (iChild_ in 1:nrow(children)) {
          
          
          subset_ = children[iChild_, "subset"]
          background_corrected_y = as.numeric(pctParent_study_corrected[subset_, weights_study[subset_, ] > 0] )
          
          # if (F) {
          # # diagnostics plots
          # data = data.frame(pctParent = background_corrected_x, node = "leaf", subset = population_$subset, type = "corrected", studyGroup = "exp") %>%
          #   rbind(data.frame(pctParent = background_corrected_y, node = "parent", subset = parent_$subset, type = "corrected", studyGroup = "exp")) %>%
          #   rbind(data.frame(pctParent = as.numeric(pctParent_study[parent_$subset, ]), node = "parent", subset = parent_$subset, type = "raw", studyGroup = "exp")) %>%
          #   rbind(data.frame(pctParent = as.numeric(pctParent_study[population_$subset, ]), node = "leaf", subset = population_$subset, type = "raw", studyGroup = "exp")) %>%  
          #   rbind(data.frame(pctParent = as.numeric(pctParent_control[parent_$subset, ]), node = "parent", subset = parent_$subset, type = "raw", studyGroup = "ref")) %>%
          #   rbind(data.frame(pctParent = as.numeric(pctParent_control[population_$subset, ]), node = "leaf", subset = population_$subset, type = "raw", studyGroup = "ref"))
          # 
          # diagnosticplot = ggplot(data, aes(x = node, y = pctParent, color = studyGroup)) +
          #   geom_boxplot() +
          #   facet_wrap(~type) +
          #   geom_jitter(position=position_jitterdodge(dodge.width = 0.75)) +
          #   labs(title = paste0("Node: ", population_$subset, " vs Parent: ", parent_$subset, "\nEach distribution is centered correct by median of ref group (0)"))
          # 
          # ggsave(diagnosticplot, file = paste0("plots/Tcells/DS_vs_TC/modifierAnalysis/", contrast_,  "/", str_replace_all(population_$subset, "/", "-"), "_vs_", str_replace_all(parent_$subset, "/", "-"), ".png"), width = 8, height = 6, units = "in", dpi = 300)
          # }
          
          p_value_child_vs_parent = wilcox.test(background_corrected_x, background_corrected_y, exact = FALSE)$p.value
          
          children$modifierAnalysisAgainst[iChild_] = population_$subset
          children$modifierAnalysisPvalue[iChild_] = p_value_child_vs_parent
          
          
          if (p_value_child_vs_parent <= fdrCutoff) {
            report = rbind(report, children[iChild_, ])
          }
        }
        
        modifierComparisons_ = children %>% 
          dplyr::select(child = subset, comparison, 
                        parent = modifierAnalysisAgainst, pValueModifierAnalysis = modifierAnalysisPvalue, 
                        logFCChild = foldChange, fdrChild = fdr) %>% 
          dplyr::mutate(
            logFCChild = log2(logFCChild),
            logFCParent = log2(population_$foldChange),
            fdrParent = population_$fdr)
        
        modifierComparisons = rbind(modifierComparisons, modifierComparisons_)
        
      }
      
      # next, we need to add all the depth+1 populations that were significant, but not tested during the modifier analysis (since the leaf node was not present in this depth)
      report_ = dplyr::filter(subpopulations[[depth_+1]], !(subset %in% modifierComparisons$child) )
      if (nrow(report_) > 0) {
        report_$modifierAnalysisAgainst = NA
        report_$modifierAnalysisPvalue = NA
        report = rbind(report, report_)
      }
      
      if (verbose) close(pb)
    }
    
    
    report = distinct(report)
    
    fullReport = rbind(fullReport, report)
    
    fullModifierComparisons = rbind(fullModifierComparisons, modifierComparisons)
    
    
    if (!is.null(removed_from_report)) {
      removed_from_report = distinct(removed_from_report)
    }
    
  }
  
  condensedReport = fullReport %>% 
    dplyr::select(comparison = comparison, subset, terminal_node, modifier_1, modifier_2, foldChange, fdr, path, 
                  medianCountsControl,	meanCountsControl,	sdCountsControl,	medianCountsStudy,	meanCountsStudy,	sdCountsStudy,
                  medianPctParentControl,	meanPctParentControl,	sdPctParentControl,	medianPctParentStudy,	meanPctParentStudy,	sdPctParentStudy) %>% 
    dplyr::distinct() %>%
    dplyr::arrange(fdr)
  
  modifierHits = condensedReport
  modifierResults = fullReport
  modifierComparisons = fullModifierComparisons
  
  # return(list(modifierResults = modifierResults, modifierComparisons = modifierComparisons, removedFromReport = removed_from_report))
  return(list(modifierHits = modifierHits, modifierResults = modifierResults, modifierComparisons = modifierComparisons))
}

saveToSpreadsheet = function(stats, filename) {
  wb <- createWorkbook()
  
  for (comparison_ in unique(stats$comparison)) {
    stats_ = dplyr::filter(stats, comparison == comparison_) %>%
      dplyr::arrange(fdr)
    
    # Write results to Excel file
    addWorksheet(wb, sheetName = comparison_)
    writeData(wb, sheet = comparison_, x = stats_)
    
  }
  saveWorkbook(wb, file = filename, overwrite = TRUE)
}

saveModifierResultsToSpreadsheet = function(modifierHits, modifierResults, modifierComparisons, filename) {
  wb <- createWorkbook()

  # Write results to Excel file
  addWorksheet(wb, sheetName = "DS vsTC hits")
  writeData(wb, sheet = "DS vsTC hits", x = modifierHits)
  
  addWorksheet(wb, sheetName = "Hits with modifier comparisons")
  writeData(wb, sheet = "Hits with modifier comparisons", x = modifierResults)
  
  addWorksheet(wb, sheetName = "All modifier comparisons")
  writeData(wb, sheet = "All modifier comparisons", x = modifierComparisons)
    
  saveWorkbook(wb, file = filename, overwrite = TRUE)
}

run_DS_vs_TC = function(cellSubset) {
  message("Starting analysis of ", str_replace_all(cellSubset, "_", "/"))
  
  problem = NULL
  
  filePath = paste0("data/counts/", cellSubset, ".Rdata")
  
  load(filePath)
  
  pctParent = matrices[["pctParent"]]
  popCounts = matrices[["popCounts"]]
  parentCounts = matrices[["parentCounts"]]
  
  nodes = matrices[["nodes"]]
  design = matrices[["design"]]
  
  
  design$studyGroup = "DS"
  design$studyGroup[design$patientType == "Control"] = "TC"
  design$studyGroup = factor(design$studyGroup, levels = c("TC", "DS"))
  design$sex = factor(design$sex, levels = sort(unique(design$sex)))
  
  design = dplyr::filter(design, !control)
  
  # matrices already had IC removed, but now I am just going to make sure they are in the same order
  pctParent = pctParent[, design$sampleName]
  popCounts = popCounts[, design$sampleName]
  parentCounts = parentCounts[, design$sampleName]
  
  weights = parentCounts
  
  table(design$timePoint, design$patientType)
  
  # remove all the T2 and T3
  design = dplyr::filter(design, timePoint == "T1")
  
  table(design$ageAtDraw)
  
  pctParent = pctParent[, design$sampleName]
  popCounts = popCounts[, design$sampleName]
  parentCounts = parentCounts[, design$sampleName]
  
  weights = parentCounts
  
  models = runModel(pctParent, popCounts, weights, design, family = "gaussian", cutOff = 10)
  
  length(models)
  
  subsets = nodes
  
  stats = contrastDSvsTC(models, subsets, design, pctParent, popCounts, weights)
  
  if (any(stats$modifier_1 == "Cd Removal")) {
    stats = dplyr::filter(stats, modifier_1 != "Cd Removal")
    stats = dplyr::filter(stats, modifier_2 != "Cd Removal")
    stats = dplyr::filter(stats, terminal_node != "Cd Removal")
    
    problem = cellSubset
  }
  
  level1Results = getLevel1(stats)
  
  saveToSpreadsheet(stats, file.path(resultsDir, "CyTOF", "DS_vs_TC", "stats", paste0(cellSubset, "_stats.xlsx")))
  saveToSpreadsheet(level1Results, file.path(resultsDir, "CyTOF", "DS_vs_TC", "level1", paste0(cellSubset, "_level1.xlsx")))
  
  if (nrow(dplyr::filter(stats, fdr < 0.05)) == 0) {
    message("No significant results for ", cellSubset)
    return(NULL)
  }
  
  modifierAnalysis = modifierAnalysisDSvsTC(stats, design, pctParent, weights, fdrCutoff = 0.05, pCutoff = 0.05)
  
  modifierHits = modifierAnalysis$modifierHits
  modifierResults = modifierAnalysis$modifierResults
  modifierComparisons = modifierAnalysis$modifierComparisons
  
  saveToSpreadsheet(stats, file.path(resultsDir, "CyTOF", "DS_vs_TC", "stats", paste0(cellSubset, "_stats.xlsx")))
  saveModifierResultsToSpreadsheet(modifierHits, modifierResults, modifierComparisons, file.path(resultsDir, "CyTOF", "DS_vs_TC", "modifierAnalysis", paste0(cellSubset, "_modifierAnalysis.xlsx")))
  
  results = list(stats = stats, modifierHits = modifierHits, modifierResults = modifierResults, modifierComparisons = modifierComparisons)

  save(results, file = file.path("analysis_results", paste0(cellSubset, ".Rdata")))
  
  heightPerSubset = 0.2
  
  plotDir_ = "plots/CyTOF/DS_vs_TC/level1"
  
  dir.create(plotDir_, showWarnings = FALSE, recursive = TRUE)
  
  level1Results$comparison = level1Results$comparison
  
  for (comparison_ in unique(level1Results$comparison)) {
    comparison_
    study_group = "DS"
    ref_group = "TC"
    
    top.table = dplyr::filter(level1Results, comparison == comparison_, fdr <= 0.05)
    
    if (nrow(top.table) == 0) {
      next
    }
    
    
    design_ = dplyr::filter(design, studyGroup %in% c(study_group, ref_group))
    
    reorder = order(design_$studyGroup, design_$ageAtDraw, design_$sex)
    design_ = design_[reorder, ]
    
    
    pctParent_ = pctParent[match(top.table$subset, rownames(pctParent)), 
                           match(design_$sampleName, colnames(pctParent))]
    
    
    labels = row.names(pctParent_)
    
    tp = t(scale(t(pctParent_)))
    
    ha <- HeatmapAnnotation(df = list(patientType = design_$patientType,
                                      sex = design_$sex,
                                      age = design_$ageAtDraw), 
                            col = list(patientType = colors$studyGroup,
                                       sex = colors$sex,
                                       age = colors$ageAtDraw)
    )
    
    showRowNames = length(labels) < 20
    
    hm = Heatmap(tp, 
                 show_column_names = FALSE, 
                 show_row_names = TRUE, 
                 cluster_columns = FALSE, 
                 name = "z scaled pct parent", # legend 
                 top_annotation = ha, 
                 col = colors$heatmap, 
                 cluster_rows = TRUE, 
                 column_title = paste0("Sig. level 1 of ", str_replace_all(cellSubset, "_", "/")), # title
                 show_row_dend = FALSE,
                 na_col = "grey")
    
    # plot(hm)
    
    height_ = 2 + heightPerSubset * nrow(top.table)
    
    png(file.path(plotDir_, paste0("hm_", cellSubset, ".png")), height= height_, width = 9, units = "in", res = 300)
    print(hm)
    invisible(dev.off())
    
  }
  
  data = pctParent[match(unique(level1Results$subset), rownames(pctParent)), ]
  
  # convert data to long format, use column names as sample names, and row names as subset names
  data = as.data.frame(data)
  data$subset = rownames(data)
  data = tidyr::gather(data, key = "sampleName", value = "pctParent", -subset)
  
  
  data = merge(data, design, by = "sampleName")
  
  data$weights = NA
  
  # get the weights for each row from the weights matrix (rows are subset and columns are sampleName)
  for (subset_ in unique(data$subset)) {
    data$weights[data$subset == subset_] = unlist(weights[subset_, match(data$sampleName[data$subset == subset_], colnames(weights))])
  }
  
  # hist(data$weights)
  
  data = dplyr::filter(data, weights > 0)
  
  
  # Define the dodge position
  dodge <- position_dodge(width = 0.75)
  
  ggboxplot = ggplot(data) + 
    # most bottom layer is boxplot
    geom_boxplot(aes(fill = studyGroup, x = studyGroup, y = pctParent), color = "black", outlier.shape = NA, alpha = 0.5, position = dodge) + 
    # add data points
    geom_jitter(aes(fill = studyGroup, x = studyGroup, y = pctParent), shape = 21, color = "black", size = 2, position=position_jitterdodge(dodge.width = 0.75), alpha = 0.8) + 
    # add the prediction data
    # geom_errorbar(data = prediction_data,
    #               aes(x = as.factor(timePoint), ymin = lower.CL, ymax = upper.CL, color = studyGroup),
    #               width = 0.1, linewidth = 1, position = dodge, alpha = 1) +
    # geom_point(data = prediction_data,
    #            aes(x = as.factor(timePoint), y = emmean, color = studyGroup),
    #            shape = 23, size = 1, position = dodge, alpha = 1, fill = "white") +
    # add the significance bars
    # geom_text(data = stats, aes(x = timePoint, y = signif_symbol, label = label), size = 6, vjust = 0.5) +
    # geom_segment(data = stats, aes(x = timePoint - bar_width,
    #                                 xend = timePoint + bar_width, y = signif_position, yend = signif_position), size = 0.8) +
    # additional settings
    facet_wrap(subset~. , scales = "free") +
    theme_bw() +
    scale_fill_manual(values = c(colors$studyGroupShort, colors$studyGroupFit))  +
    # trick R to color the predictions in a different color than the data points so that we can see it
    # scale_color_manual(values = c(colors$studyGroupShort, colors$studyGroupFit)) +
    labs(x = "studyGroup", y = "percent parent", fill = "study group", color = "fit", title = paste0("Level 1 of ", str_replace_all(cellSubset, "_", "/"))) +
    theme(strip.text.x = element_text(size = 7)) 
  
  ggsave(file.path(plotDir_, paste0("box_", cellSubset, ".png")), plot = ggboxplot, width = 14, height = 11, units = "in", dpi = 300)
  
  dataSummary = data %>%
    dplyr::filter(weights > 0) %>%
    dplyr::group_by(subset) %>%
    dplyr::summarize(group_median_pct_parent = median(pctParent), 
                     group_sd_pct_parent = sd(pctParent))
  
  bar_width <- 0.5
  
  
  dataSummary = merge(level1Results, dataSummary, by = c("subset"))
  
  dataSummary$signif_position = dataSummary$group_median_pct_parent + 2*dataSummary$group_sd_pct_parent
  
  # stats$signif_position = if_else(stats$signif_position > 100, 100, stats$signif_position)
  dataSummary$signif_symbol = dataSummary$signif_position + dataSummary$group_sd_pct_parent/2
  dataSummary$label = if_else(dataSummary$fdr < 0.005, "**", if_else(dataSummary$fdr < 0.05, "*", ""))
  
  dataSummary = dplyr::filter(dataSummary, label != "")
  
  
  # convert time points to numeric
  # data$studyGroup = as.numeric(data$studyGroup)
  dataSummary$studyGroup = 1.5
  
  studyGroup_labels = c("TC", "DS")
  
  
  ggboxplot = ggplot(data) + 
    # most bottom layer is boxplot
    geom_boxplot(aes(fill = studyGroup, x = studyGroup, y = pctParent), color = "black", outlier.shape = NA, alpha = 0.5, position = dodge) + 
    # add data points
    geom_jitter(aes(fill = studyGroup, x = studyGroup, y = pctParent), shape = 21, color = "black", size = 2, position=position_jitterdodge(dodge.width = 0.75), alpha = 0.8) + 
    # add the prediction data
    # geom_errorbar(data = prediction_data,
    #               aes(x = as.factor(timePoint), ymin = lower.CL, ymax = upper.CL, color = studyGroup),
    #               width = 0.1, linewidth = 1, position = dodge, alpha = 1) +
    # geom_point(data = prediction_data,
    #            aes(x = as.factor(timePoint), y = emmean, color = studyGroup),
    #            shape = 23, size = 1, position = dodge, alpha = 1, fill = "white") +
    # add the significance bars
    geom_text(data = dataSummary, aes(x = studyGroup, y = signif_symbol, label = label), size = 6, vjust = 0.5) +
    geom_segment(data = dataSummary, aes(x = studyGroup - bar_width,
                                         xend = studyGroup + bar_width, y = signif_position, yend = signif_position), size = 0.8) +
    # additional settings
    facet_wrap(subset~. , scales = "free") +
    theme_bw() +
    scale_fill_manual(values = c(colors$studyGroupShort, colors$studyGroupFit))  +
    # trick R to color the predictions in a different color than the data points so that we can see it
    # scale_color_manual(values = c(colors$studyGroupShort, colors$studyGroupFit)) +
    labs(x = "studyGroup", y = "percent parent", fill = "study group", color = "fit", title = paste0("Level 1 of ", str_replace_all(cellSubset, "_", "/"), " with significance indicator")) +
    theme(strip.text.x = element_text(size = 7)) +
    scale_y_continuous(expand = expansion(mult = c(0.1, .2)))
  
  ggsave(file.path(plotDir_, paste0("box_", cellSubset, "_with_stars.png")), plot = ggboxplot, width = 14, height = 11, units = "in", dpi = 300)
  
  
  
  
  plotDir_ = "plots/CyTOF/DS_vs_TC/modifier"
  
  for (comparison_ in unique(level1Results$comparison)) {
    top.table = dplyr::filter(modifierResults, comparison == comparison_, fdr <= 0.05)
    
    if (nrow(top.table) == 0) {
      next
    }
    
    study_group = "DS"
    control_group =  "TC"
    
    top.table = dplyr::select(top.table, subset, foldChange, p.value, fdr) %>%
      distinct()
    
    top.table$logFC = log2(top.table$foldChange)
    
    design_ = dplyr::filter(design, studyGroup %in% c(study_group, control_group))
    
    reorder = order(design_$studyGroup, design_$ageAtDraw, design_$sex)
    design_ = design_[reorder, ]
    
    
    pctParent_ = pctParent[match(top.table$subset, rownames(pctParent)), 
                           match(design_$sampleName, colnames(pctParent))]
    
    
    labels = row.names(pctParent_)
    
    tp = t(scale(t(pctParent_)))
    
    ha <- HeatmapAnnotation(df = list(patientType = design_$patientType,
                                      sex = design_$sex,
                                      age = design_$ageAtDraw), 
                            col = list(patientType = colors$studyGroup,
                                       sex = colors$sex,
                                       age = colors$ageAtDraw)
    )
    
    showRowNames = length(labels) < 20
    
    if (nrow(top.table) < 100) {
      heightPerSubset = 0.2
    } else {
      heightPerSubset = 0.02
    }
    
    
    
    hm = Heatmap(tp, 
                 show_column_names = FALSE, 
                 show_row_names = showRowNames, 
                 cluster_columns = FALSE, 
                 name = "z scaled pct parent", # legend 
                 top_annotation = ha, 
                 col = colors$heatmap, 
                 cluster_rows = TRUE, 
                 column_title = paste0("Modifier analysis results of ", str_replace_all(cellSubset, "_", "/")), # title
                 show_row_dend = FALSE,
                 na_col = "grey")
    
    # plot(hm)
    
    height_ = 2 + heightPerSubset * nrow(top.table)
    
    png(file.path(plotDir_, paste0("hm_", cellSubset, ".png")), height= height_, width = 9, units = "in", res = 600)
    print(hm)
    invisible(dev.off())
    
  }
  
  
  
  return(problem)
  
}