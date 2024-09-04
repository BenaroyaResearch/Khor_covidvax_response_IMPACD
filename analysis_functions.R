runModel = function(pctParent, weights, design, family = "gaussian") {
  models = list()
  
  # Message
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
                      weights = as.numeric(weights[subset_,])
    )
    
    
    
    if (sum(data$pctParent) == 0) {
      zeroCounts = c(zeroCounts, subset_)
      next
    }
    
    data = merge(data, design, by.x = "sampleName", by.y = "sampleNameRoot")
    
    if (family == "gaussian") {
      data$weights[data$weights == 0] = 1e-10
      fit = glm(pctParent ~ compartment*timePoint*studyGroup*sex*ageAtDraw, data = data, weights = data$weights)
    } else if (family == "binomial") {
      
      # have to think about the weights - with a binomial model, they have to be integers (correspond to the "number of trials")
      data$weights = round(data$weights)
      data$weights = as.integer(data$weights)
      
      data$pctParent = data$pctParent/100
      fit = glm(pctParent ~ compartment*timePoint*studyGroup*sex*ageAtDraw, data = data, weights = data$weights, family = binomial(link = "logit"))
    } else if (family == "beta") {
# need to implement beta
      # this might help with including that + random effect even mayube?
      # https://www.reddit.com/r/rstats/comments/16azcem/family_choice_for_glm_with_01_dependent_variable/
    }
    
    models[[subset_]] = fit

  }
  # close the progress bar
  close(pb)
  
  return(models)
}

multipleTestCorrection = function(stats) {
  # for each unique group run multiple test correction on the p-values
  for (grouping_ in unique(stats$grouping)) {
    stats$fdr[stats$grouping == grouping_] = p.adjust(stats$p.value[stats$grouping == grouping_], method = "BH")
  }
  stats = dplyr::relocate(stats, fdr, .after = p.value)
}

getLevel1 = function(stats) {
  level1 = c()
  
  for (grouping_ in unique(stats$grouping)) {
    level1_ = dplyr::filter(stats, comparison == comparison_, depth == 1)
    level1_$fdr = p.adjust(level1_$p.value, method = "BH")
    level1 = rbind(level1, level1_)
  }
  
  level1 = dplyr::select(level1, -modifier1, -modifier2)
  
  return(level1)
}

saveToSpreadsheet = function(stats, filename) {
  wb <- createWorkbook()
  
  for (grouping_ in unique(stats$grouping)) {
    stats_ = dplyr::filter(stats, grouping == grouping_) %>%
      dplyr::arrange(fdr)
    
    # Write results to Excel file
    addWorksheet(wb, sheetName = grouping_)
    writeData(wb, sheet = grouping_, x = stats_)
    
  }
  saveWorkbook(wb, file = filename, overwrite = TRUE)
}


# DS vs TC functions -----------------------------------------------------------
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
    
    emm <- emmeans(models[[subset_]], ~ timePoint * studyGroup * compartment, cov.reduce = mean)
    coefs = as.data.frame(emmeans(models[[subset_]], ~ studyGroup | timePoint * compartment, cov.reduce = mean))
    
    contrasts_ <- contrast(emm, method = "pairwise", by = c("timePoint", "compartment"))
    contrasts_ = as.data.frame(contrasts_)
    
    contrasts_$foldChange = NA
    for (j in 1:nrow(contrasts_)) {
      timePoint_ = contrasts_$timePoint[j]
      compartment_ = contrasts_$compartment[j]
      contrasts_$foldChange[j] = dplyr::filter(coefs, timePoint == timePoint_, compartment == compartment_, studyGroup == "DS")$emmean / dplyr::filter(coefs, timePoint == timePoint_, compartment == compartment_, studyGroup == "TC")$emmean
    }
    
    contrasts_$subset = subset_
    
    stats = rbind(stats, contrasts_)
  }
  # close the progress bar
  close(pb)
  
  emm_options("msg.interaction" = TRUE)
  
  stats = merge(stats, subsets, by = "subset")
  
  stats$grouping = paste(stats$timePoint, stats$compartment, sep = "_")
  groupings = unique(stats$grouping)
  
  
  message("Calculating summary statistics")
  summaryStats = c()
  
  pb <- txtProgressBar(min = 0, max = length(groupings), style = 3)
  i = 0
  
  for (grouping_ in groupings) {
    setTxtProgressBar(pb, i)
    control_group_ = "TC"
    study_group_ = "DS"
    
    stats_ = stats %>% 
      dplyr::filter(grouping == grouping_) %>%
      dplyr::select(grouping, subset, timePoint, compartment)
    
    compartment_ = unique(stats_$compartment)
    timePoint_ = unique(stats_$timePoint)
    
    control_samples = dplyr::filter(design, studyGroup == control_group_, timePoint == timePoint_, compartment == compartment_)$sampleNameRoot
    study_samples = dplyr::filter(design, studyGroup == study_group_, timePoint == timePoint_, compartment == compartment_)$sampleNameRoot
    
    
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
  
  summaryStats = dplyr::select(summaryStats, -timePoint, -compartment)
  
  stats = merge(stats, summaryStats, by = c("grouping", "subset"))

  stats = multipleTestCorrection(stats)
  
  return(stats)
}


