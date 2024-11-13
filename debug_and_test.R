```{r debug}

cellSubset = name

file = files[iFile]
# extract the name of the file, without the path and extension
name = gsub("data/counts/", "", file)
name = gsub(".Rdata", "", name)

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

level1Results$comparison = level1Results$grouping

for (comparison_ in unique(level1Results$comparison)) {
  comparison_
  study_group = "DS"
  ref_group = "TC"
  
  top.table = dplyr::filter(level1Results, grouping == comparison_, fdr <= 0.05)
  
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
  top.table = dplyr::filter(modifierResults, grouping == comparison_, fdr <= 0.05)
  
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

# Test modifier heatmap
plotDir_ = "plots/CyTOF/DS_vs_TC/modifier"
hmtitle = paste0("Modifier analysis results of ", str_replace_all(cellSubset, "_", "/"))
filePath = file.path(plotDir_, paste0("hm_", cellSubset, ".png"))

hm = makeHeatmap(modifierResults, pctParent, design, colors, hmtitle, filePath = NULL)

# Test level 1 heatmap
plotDir_ = "plots/CyTOF/DS_vs_TC/level1"
hmtitle = paste0("Sig. level 1 of ", str_replace_all(cellSubset, "_", "/"))
filePath = file.path(plotDir_, paste0("hm_", cellSubset, ".png"))

hm = makeHeatmap(level1Results, design, colors, hmtitle)


# test boxplot
title = paste0("Level 1 of ", str_replace_all(cellSubset, "_", "/"))
filePath = file.path(plotDir_, paste0("box_", cellSubset, ".png"))

makeBoxplots(level1Results, pctParent, weights, filePath = NULL, title = title, significant_only = F, add_stats = T)