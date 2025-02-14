source("R/common.R")













modifierAnalysisAbTiter = function(stats, design, pctParent, weights, fdrCutoff = 0.05, pCutoff = 0.05, medianCountCutoff = 10) {
  
  # Setup
  fullReport = c()
  removed_from_report = c()
  fullModifierComparisons = c()
  
  verbose = T
  
  comparisons = dplyr::select(stats, comparison, studyGroup) %>% distinct()
  
  # Modifier analysis for each comparison --------------------------------
  for (comparison_ in comparisons$comparison) {
    
    studyGroup_ = comparisons$studyGroup[comparisons$comparison == comparison_]
    
    stats_ = dplyr::filter(stats, 
                           comparison == comparison_, 
                           (medianCounts >= medianCountCutoff),
                           !is.na(fdr))
    
    stats_ = dplyr::filter(stats, fdr < fdrCutoff)
    
    if (nrow(stats_) == 0) {
      message(paste0("No significant differences in ", comparison_, ". Skipping."))
      next
    }
    
    message(paste0("Starting modifier analysis of Ab Titer effects in ", studyGroup_, "."))
    
    design_ = dplyr::filter(design, 
                            studyGroup == studyGroup_)
    
    max_depth = max(stats_$depth)
    
    subpopulations = list()
    for (depth_ in 1:max_depth) {
      subpopulations[[depth_]] = dplyr::filter(stats_, depth == depth_)
    }
    
    initialized = F
    modifierComparisons = c()
    
    ## Step through different depths -------------------------------------------
    for (depth_ in 1:(max_depth-1) ) {
      nPops = nrow(subpopulations[[depth_]])
      
      if (nPops == 0) {next}
      
      if (!initialized) {
        # print(depth_)
        report = subpopulations[[depth_]]
        
        report$modifierAnalysisAgainst = NA
        report$modifierAnalysisDeltaEstimate = NA
        report$modifierAnalysisPvalue = NA
        report$modifierAnalysisSE = NA
        report$modifierAnalysisDf = NA
        report$modifierAnalysisT.ratio = NA
        
        initialized = T
      }
      
      if (verbose) message(paste0("Modifier analysis of ", nrow(subpopulations[[depth_ + 1]]), " subpopulations with fdr corrected p-value < ", fdrCutoff, " at gating depth ", (depth_+1), ".") )
      iPop = 0
      
      if (verbose) pb = txtProgressBar(min = iPop, max = nPops, style = 3)
      
      # Step through all pops at this level ------------------------------------
      for (iPop in 1:nPops) {
        if (verbose) setTxtProgressBar(pb, iPop)
        
        population_ = subpopulations[[depth_]][iPop, ]
        
        
        data_x = data.frame(ALId = colnames(pctParent),
                            pctParent = as.numeric(pctParent[population_$subset,]),
                            weights = as.numeric(weights[population_$subset,])
        )
        data_x = dplyr::filter(data_x, ALId %in% design_$ALId)
        # data_x$weights[data_x$weights == 0] = 1e-10
        data_x = dplyr::filter(data_x, weights > 0)
        data_x$subset = "parent"
        
        # find children
        children = dplyr::filter(stats_, terminal_node == population_$terminal_node, depth == depth_ + 1)
        if (depth_ == 2) {
          children = dplyr::filter(children, (modifier_1 == population_$modifier_1 | modifier_2 == population_$modifier_1) ) 
        }
        if (nrow(children) == 0) {
          next
        }
        children$modifierAnalysisAgainst = NA
        children$modifierAnalysisDeltaEstimate = NA
        children$modifierAnalysisPvalue = NA
        children$modifierAnalysisSE = NA
        children$modifierAnalysisDf = NA
        children$modifierAnalysisT.ratio = NA
        
        
        if (sum(data_x$pctParent) == 0) {
          next
        }
        
        # Compare parent to children pops ------------------------------------
        for (iChild_ in 1:nrow(children)) {
          subset_ = children[iChild_, "subset"]
          
          data_y = data.frame(ALId = colnames(pctParent),
                              pctParent = as.numeric(pctParent[subset_,]),
                              weights = as.numeric(weights[subset_,])
          )
          data_y = dplyr::filter(data_y, ALId %in% design_$ALId)
          data_y$weights[data_y$weights == 0] = 1e-10
          data_y$subset = "child"
          
          data_ = rbind(data_x, data_y)
          
          data_ = merge(data_, design_, by.x = "ALId", by.y = "ALId")
          
          fit = glm(abTiter_T3 ~ pctParent * subset, data = data_,  weights = weights)
          
          trends = emtrends(fit, ~ subset, var = "pctParent")
          
          contrast_results = contrast(trends, method = "pairwise")
          contrast_results = as.data.frame(contrast_results)
          
          p_value_child_vs_parent = contrast_results$p.value[1]
          
          children$modifierAnalysisAgainst[iChild_] = population_$subset
          children$modifierAnalysisDeltaEstimate[iChild_] = contrast_results$estimate[1]
          children$modifierAnalysisPvalue[iChild_] = p_value_child_vs_parent
          children$modifierAnalysisSE[iChild_] = contrast_results$SE[1]
          children$modifierAnalysisDf[iChild_] = contrast_results$df[1]
          children$modifierAnalysisT.ratio[iChild_] = contrast_results$t.ratio[1]
          
          if (p_value_child_vs_parent <= fdrCutoff) {
            report = rbind(report, children[iChild_, ])
          }
          
        }
        
        modifierComparisons_ = children %>% 
          dplyr::select(child = subset, comparison = comparison, parent = modifierAnalysisAgainst, 
                        pValueModifierAnalysis = modifierAnalysisPvalue, modifierAnalysisDeltaEstimate, 
                        modifierAnalysisSE, modifierAnalysisDf, modifierAnalysisT.ratio,
                        pctParent.trend.child = pctParent.trend, fdrChild = fdr)%>% 
          dplyr::mutate(
            pctParent.trend.parent = population_$pctParent.trend,
            fdrParent = population_$fdr
          )
        
        
        modifierComparisons = rbind(modifierComparisons, modifierComparisons_)
        
      }
      
      # Save to report  --------------------------------------------------------
      # next, we need to add all those populations that were significant, but not tested during the modifier analysis, since the leaf node was not present in this depth
      report_ = dplyr::filter(subpopulations[[depth_+1]], !(subset %in% modifierComparisons$child) )
      if (nrow(report_) > 0) {
        report_$modifierAnalysisAgainst = NA
        report_$modifierAnalysisDeltaEstimate = NA
        report_$modifierAnalysisPvalue = NA
        report_$modifierAnalysisSE = NA
        report_$modifierAnalysisDf = NA
        report_$modifierAnalysisT.ratio = NA
        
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
  {
  # Cleanup reports and return -------------------------------------------------
  }
  condensedReport = fullReport %>% 
    dplyr::select(comparison = comparison, subset, studyGroup,
                  terminal_node, modifier_1, modifier_2, 
                  pctParent.trend, p.value, fdr, path, 
                  medianCounts,	meanCounts,	sdCounts,
                  medianPctParent,	meanPctParent,	sdPctParent
    ) %>% 
    dplyr::distinct() %>%
    dplyr::arrange(fdr)
  
  modifierHits = condensedReport
  modifierResults = fullReport
  modifierComparisons = fullModifierComparisons
  
  # return(list(modifierResults = modifierResults, modifierComparisons = modifierComparisons, removedFromReport = removed_from_report))
  return(list(modifierHits = modifierHits, modifierResults = modifierResults, modifierComparisons = modifierComparisons))
}



makeAbBoxplots = function(stats, pctParent, weights, design, models, colors, filePath = NULL, title = "Box plot", significant_only = T, add_stats = F) {
  bar_width <- 0.5
  
  # subset to only significant if requested 
  if (significant_only) {
    stats = dplyr::filter(stats, fdr < 0.05)
  }
  
  # subset the data
  data = pctParent[match(unique(stats$subset), rownames(pctParent)), ]
  
  # convert data to long format, use column names as sample names, and row names as subset names
  data = as.data.frame(data)
  data$subset = rownames(data)
  data = tidyr::gather(data, key = "ALId", value = "pctParent", -subset)
  
  # merge the data with the design matrix
  data = merge(data, design, by = "ALId")
  
  
  # get the weights for each row from the weights matrix (rows are subset and columns are ALId)
  data$weights = NA
  for (subset_ in unique(data$subset)) {
    data$weights[data$subset == subset_] = unlist(weights[subset_, match(data$ALId[data$subset == subset_], colnames(weights))])
  }
  
  # hist(data$weights)
  # keep only data with weights > 0
  data = dplyr::filter(data, weights > 0)
  
  predictions = c()
  for (iRow in 1:nrow(stats)) {
    if (stats$fdr[iRow] > 0.05) {
      next
    }
    subset_ = stats$subset[iRow]
    studyGroup_ = stats$studyGroup[iRow]
    # generate data for trend and error bars
    pctParent_range = dplyr::filter(data, subset == subset_, studyGroup == studyGroup_)$pctParent
    pctParent_range = seq(min(pctParent_range), max(pctParent_range), length.out = 50)
    
    predictions_ <- emmeans(models[[subset_]], ~ pctParent * studyGroup,
                            at = list(pctParent = pctParent_range,
                                      studyGroup = studyGroup_)
    )
    
    predictions_ = as.data.frame(predictions_)
    predictions_ <- predictions_ %>%
      rename(abTiter_T3 = emmean) %>%
      mutate(lower.CL = abTiter_T3 - 1.96 * SE,
             upper.CL = abTiter_T3 + 1.96 * SE) %>%
      mutate(abTiter_T3 = abTiter_T3,
             lower.CL = lower.CL,
             upper.CL = upper.CL)
    predictions_$subset = subset_
    predictions = rbind(predictions, predictions_)
  }
  
  nCols = ceiling(sqrt(length(unique(data$subset))))
  
  height_ = 2*nCols + 0.5
  
  width_ = 3*nCols
  
  # targetFolder = file.path(plotDir, "immuneAge")
  plotTitle = paste0(cellSubset, " ab titer response trends and scatter")
  
  ggscatterplot = ggplot(data) +
    # add the prediction data
    geom_ribbon(data = predictions, aes(x = pctParent, ymin = lower.CL, ymax = upper.CL, fill = studyGroup), alpha = 0.2) +
    geom_line(data = predictions, aes(x = pctParent, y = abTiter_T3, color = studyGroup), linewidth = 1, linetype = 4) +
    geom_point(aes(fill = studyGroup, x = pctParent, y = abTiter_T3), color = "black", shape = 21, alpha = 0.5) + 
    # additional settings
    facet_wrap(~ subset, scales = "free", ncol = nCols) +
    theme_bw() +
    scale_fill_manual(values = colors$studyGroup) + 
    scale_color_manual(values = colors$studyGroup) +
    labs(x = "percent parent", y = "AbTiter at T3", fill = "study group",
         title = plotTitle ) +
    guides(color = "none") +
    ylim(0, 151)
  theme(strip.text.x = element_text(size = 7))
  
  ggscatterplot
  # if (is.null(filePath)) {
  #   print(ggboxplot)
  # } else {
  #   ggsave(filePath, plot = ggboxplot, width = 14, height = 11, units = "in", dpi = 300)
  # }
  
  return(ggscatterplot)
}