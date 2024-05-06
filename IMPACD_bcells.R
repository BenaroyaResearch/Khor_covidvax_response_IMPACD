library(flowWorkspace)
library(CytoML)
library(tidyverse)
library(IMPACD)
library(UpSetR)

fcs_directory = "fcs_files"

# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# Explore the hierarchical gating results first
# ---------------------------------------------------------------------------
wsfile = file.path(fcs_directory, "B cell panel/B cell_all parameter gating/2024-03-20 D2/2024-03-26_B cell_hierarchical_ALLparameter_Gates_D2.wsp")
ws = open_flowjo_xml(wsfile)

summary(ws)

gs_flowJo = flowjo_to_gatingset(ws, 
                                  skip_faulty_gate = TRUE, 
                                  name = 1,
                                  path = file.path(fcs_directory, "all_bcell_fcs"))

plot(gs_flowJo)


nodelist = gs_get_pop_paths(gs_flowJo, path = 1)
print(nodelist)


# ---------------------------------------------------------------------------
# Create design matrix
# ---------------------------------------------------------------------------
fcs_files = list.files(file.path(fcs_directory, "all_bcell_fcs"), pattern = ".fcs$", full.names = TRUE)
design = data.frame(fcs_file = fcs_files)

design$sample = basename(design$fcs_file)
design$sample_name = gsub(".fcs", "", design$sample)

design$control = str_detect(design$sample_name, "IC")

# add batch ID to design matrix:
batch_ids1 = as.numeric(gsub(".*Batch([0-9]+).*", "\\1", design$sample))
batch_ids2 = as.numeric(gsub(".*B([0-9]+).*", "\\1", design$sample))
design$batch = batch_ids1
design$batch[!is.na(batch_ids2)] = batch_ids2[!is.na(batch_ids2)]

# identify study groups
design$group = ifelse(grepl("PRE|Pre", design$sample), "pre", "enriched")

# ---------------------------------------------------------------------------
# Get gates and transformations
# ---------------------------------------------------------------------------
# get the controls
samples = data.frame(samplename = sampleNames(gs_flowJo))
samples$batch = as.numeric(gsub(".*Batch([0-9]+).*", "\\1", samples$samplename))
samples$group = ifelse(grepl("PRE", samples$samplename), "pre", "enriched")

samples = dplyr::filter(samples, str_detect(samples$samplename, "IC"))


# start building out gates
gates = list()
trans = list()
for (group_ in c("pre", "enriched")) {
  gates[[group_]] = list()
  trans[[group_]] = list()
}

for (iControl in 1:nrow(samples)) {
  group_ = samples$group[iControl]
  batch_ = samples$batch[iControl]
  
  gates_ = list()
  for (i in 2:length(nodelist)) {
    gates_[[i]] = gs_pop_get_gate(gs_flowJo, nodelist[i])[[iControl]]
  }
  
  gates[[group_]][[batch_]] = gates_
  
  trans_ = gh_get_transformations(gs_flowJo[[iControl]])
  trans[[group_]][[batch_]] <- transformList(from = names(trans_), trans_)
}

# ---------------------------------------------------------------------------
# Transform fcs again
# ---------------------------------------------------------------------------
fcs_transformed_directory = file.path(fcs_directory, "transformed_flow_data")

design$transformed_fcs = file.path(fcs_transformed_directory, design$sample)

# The first time I analyze this data set, I am actually loading and transforming the data

paths_ = unique(dirname(design$transformed_fcs))
for (path_ in paths_) {
  dir.create(path_, showWarnings = F, recursive = T)
}

# Everytime we get a new gating set/workspace, we need to transform the fcs files again.
for (iRow in 1:nrow(design)) {
  print(iRow)
  if (file.exists(design$transformed_fcs[iRow])) {
  next
  }
  ff = read.FCS(design$fcs_file[iRow], truncate_max_range = TRUE)
  # ff = read.FCS(design$fcs_file[iRow], truncate_max_range = FALSE)
  ff_t = flowCore::transform(ff, trans[[design$group[iRow]]][[design$batch[iRow]]])
  
  write.FCS(ff_t, file = design$transformed_fcs[iRow])
}

# ---------------------------------------------------------------------------
# Setup gating sets
# ---------------------------------------------------------------------------
# After organizing the gates, we need to organize the fcs files into gating sets
# instead of making folders and using symboling links (cyto_setup needs a folder to read files in)
# let's see if we can build the gs objects with flowCore (flowSet() and GatingSet() )

gs = list()
for (sample in c("pre", "enriched")) {
  gs[[sample]] = list()
}

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    samples_ = dplyr::filter(design, group == group_, batch == batch_)
    
    print(paste0("group: ", group_, " batch: ", batch_, " samples: ", nrow(samples_)))
    flowSet = read.flowSet(dplyr::filter(design, group == group_,
                                         batch == batch_)$transformed_fcs,
                           truncate_max_range = FALSE)
    
    gs[[group_]][[batch_]] = GatingSet(flowSet)
  }
}

# ---------------------------------------------------------------------------
# Root path
# ---------------------------------------------------------------------------
# [live stringent > LYM > Barcode > CD19+dump- > B cells > non-PBs] 

print(nodelist)
# barcode appears to be the fourth node, let's check:
gate_ids = which(nodelist %in% c("Live_Stringent", "LYM", "Barcode", "CD19+ dump-", "B cells", "PB"))
names(gate_ids) = c("Live_Stringent", "LYM", "Barcode", "CD19+ dump-", "B cells", "PB")

# solve the PB gate
for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    gates[[group_]][[batch_]][[gate_ids["PB"]]]@filterId = "PB-"
  }
}

names(gate_ids)[names(gate_ids) == "PB"] = "PB-"

PBgate = booleanFilter(`!PB-`, filterId = 'PB')

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    parent_node = "root"
    
    # root path everything but the PB- gate (since we don't want that as part of the path)
    for (i in gate_ids[1:(length(gate_ids) - 1)] ) {
      gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[i]], parent = parent_node)
      parent_node = paste(parent_node, gates[[group_]][[batch_]][[i]]@filterId, sep = "/")
    }
    
    # add PB- and PB gates
    gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[gate_ids["PB-"]]], parent = parent_node)
    gs_pop_add(gs[[group_]][[batch_]], PBgate, parent = parent_node)
    
    parent_node = paste(parent_node, PBgate@filterId, sep = "/")
    }
}

root_path = parent_node

level1_nodes = nodelist[c(5,6,15:length(nodelist))]
level1_nodes

gate_ids = which(nodelist %in% level1_nodes)
names(gate_ids) = level1_nodes

level1_gates = list()
for (group_ in unique(design$group)) {
  level1_gates[[group_]] = list()
  
  for (batch_ in unique(design$batch)) {
    level1_gates[[group_]][[batch_]] = gates[[group_]][[batch_]][gate_ids]
    names(level1_gates[[group_]][[batch_]]) = names(gate_ids)
  }
}

# > head(gate_data)
# name gate_type marker1 marker2 original_gate_position logical_gate transformed_gate_position
# 1 CD49b+        1D Dy161Di             76.400000000000006        FALSE              c(138.34....
# 2 CD49b-        1D Dy161Di             76.400000000000006        FALSE              c(138.34....
gatemetadata = data.frame(name = level1_nodes, 
                          gate_type = "2D", 
                          marker1 = NA, 
                          marker2 = NA, 
                          original_gate_position = NA, 
                          logical_gate = FALSE, 
                          transformed_gate_position = NA)



population_counts = list()
for (group_ in unique(design$group)) {
  population_counts[[group_]] = list()
  
  for (batch_ in unique(design$batch)) {
    message(paste0("Stage 1 gating for batch ", batch_, " in group ", group_))
    level1_paths = level1Gating(gs[[group_]][[batch_]], level1_nodes, gatemetadata, level1_gates[[group_]][[batch_]], root_path) 
    
    pop_counts_ = gs_pop_get_count_fast(gs[[group_]][[batch_]], format = "long")
    population_counts[[group_]][[batch_]] = pop_counts_
  }
}
population_counts_stage1 = population_counts

gs_get_pop_paths(gs[[1]][[1]])


population_counts = list()
for (group_ in unique(design$group)) {
  population_counts[[group_]] = list()
  
  for (batch_ in unique(design$batch)) {
    message(paste0("Stage 2 gating for batch ", batch_, " in group ", group_))
    level2_paths = level2Gating(gs[[group_]][[batch_]], 
                                level1_nodes, gatemetadata, level1_gates[[group_]][[batch_]], 
                                root_path,
                                max_depth = 3,
                                level1_nodes = level1_nodes,
                                cellcountCutoff = 0) 
    
    pop_counts_ = gs_pop_get_count_fast(gs[[group_]][[batch_]], format = "long")
    population_counts[[group_]][[batch_]] = pop_counts_
  }
}

gs_get_pop_paths(gs[[1]][[1]])

counts = c()
for (group_ in unique(design$group)) {
  counts_ = bind_rows(population_counts[[group_]])
  counts_$group = group_
  counts = rbind(counts, counts_)
}
counts$PercentParent = counts$Count/counts$ParentCount*100
counts$PercentParent[is.na(counts$PercentParent)] = NA

counts$rootPath = root_path

# save to file
dir.create("data", showWarnings = F, recursive = T)
# write coutns to an Rdata file
save(counts, file = "data/counts_Bcells.Rdata")

# ---------------------------------------------------------------------------
# second root path
# ---------------------------------------------------------------------------

parent_node = root_path

print(nodelist)
# barcode appears to be the fourth node, let's check:
gate_ids = which(nodelist %in% c("RBD+"))
names(gate_ids) = c("RBD+")


for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    # add RBD+ gate
    gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[gate_ids["RBD+"]]], parent = parent_node)
    
  }
}

gs_get_pop_paths(gs[[1]][[1]])

root_path = paste(parent_node, gates[[group_]][[batch_]][[gate_ids["RBD+"]]]@filterId, sep = "/")


population_counts = list()
for (group_ in unique(design$group)) {
  population_counts[[group_]] = list()
  
  for (batch_ in unique(design$batch)) {
    message(paste0("Stage 2 gating for batch ", batch_, " in group ", group_))
    level2_paths = level2Gating(gs[[group_]][[batch_]], 
                                level1_nodes, gatemetadata, level1_gates[[group_]][[batch_]], 
                                root_path,
                                max_depth = 3,
                                level1_nodes = level1_nodes,
                                cellcountCutoff = 0) 
    
    pop_counts_ = gs_pop_get_count_fast(gs[[group_]][[batch_]], format = "long")
    population_counts[[group_]][[batch_]] = pop_counts_
  }
}

counts2 = c()
for (group_ in unique(design$group)) {
  counts_ = bind_rows(population_counts[[group_]])
  counts_$group = group_
  counts2 = rbind(counts2, counts_)
}
counts2$PercentParent = counts2$Count/counts2$ParentCount*100
counts2$PercentParent[is.na(counts2$PercentParent)] = NA

counts2$rootPath = root_path

counts = counts2

counts$rootPath = "all Bcells"
counts$rootPath[str_detect(counts$Population, "RBD\\+")] = "antigen specific"

unique(counts$rootPath)

dir.create("data", showWarnings = F, recursive = T)
# write coutns to an Rdata file
save(counts, file = "data/counts_Bcells.Rdata")

# ---------------------------------------------------------------------------
# post processing
# ---------------------------------------------------------------------------

designBackup = design

annotations_ = read_excel("tables/annotation_cleaned.xlsx", sheet = 1)

# add a column ALid that is "AL" + the number, make sure the number is three digits, with leading zeros if needed
annotations_$ALId = paste0("AL", formatC(as.numeric(annotations_$Alnumber), width = 3, format = "d", flag = "0"))
annotations_ = dplyr::select(annotations_, -Alnumber)

annotations_2 = read_excel("tables/annotation_cleaned.xlsx", sheet = 2)

annotations = merge(annotations_, annotations_2, by = "testId") 

# extract ALnumber from design$sample_name
design$ALId = gsub(".*AL([0-9]+).*", "AL\\1", design$sample)
design$ALId[design$control] = NA


# merge annotations with design
design = merge(annotations, design, by = "ALId", all.y = T)
design$patientType[design$control] = "IC"

# save design to Rdata
save(design, file = "data/design_Bcells.Rdata")

# ---------------------------------------------------------------------------
# Modifier analysis
design = dplyr::filter(design, patientType != "IC")
design$studyGroup = design$patientType         

allCounts = counts
allCounts$PercentParent = allCounts$Count/allCounts$ParentCount*100

countsList = list()
summaries = list()
stats = list()
fullstats = list()

results = list()

for (group_ in unique(design$group)) {
  for (rootPath_ in unique(allCounts$rootPath)) {
    print(paste("Group: ", group_, " Root Path: ", rootPath_))
    idx = paste0(group_, ", ", rootPath_)
    
    design_ = dplyr::filter(design, group == group_)
    counts_ = dplyr::filter(allCounts, name %in% design_$sample, rootPath == rootPath_)
    
    counts_ = processGatingPaths(counts_, max_depth = 3)
    counts_ = merge(counts_, 
                    dplyr::select(design_, ALId, condition = patientType, sample),
                    by.x = "name", by.y = "sample")
    
    countsList[[idx]] = counts_
    
    summaries[[idx]] = summarizePopulations(counts_)
    
    stats_ = generateStatistics(counts_, summaries[[idx]], "Control", c("Down Syndrome"))
    
    stats_ = processGatingPaths(stats_, max_depth = 3)
    
    fullstats[[idx]] = stats_
    
    stats_ = dplyr::filter(stats_, (group_1_median_count > 10 | group_2_median_count > 10))
    # stats_stage2_cleaned$log2Fold[stats_stage2_cleaned$log2Fold == Inf] = 10
    
    if (nrow(stats_) == 0) {
      next
    }
    
    stats_$fdr = p.adjust(stats_$pvalue, method = "BH")
    
    stats[[idx]] = stats_
    
  }
}

for (group_ in unique(design$group)) {
  for (rootPath_ in unique(allCounts$rootPath)) {
    print(paste("Group: ", group_, " Root Path: ", rootPath_))
    idx = paste0(group_, ", ", rootPath_)
    
    if (is.null(stats[[idx]])) {
      next
    }
    results[[idx]] = modifierAnalysis(stats[[idx]], countsList[[idx]], p_cutoff = 0.05)
  }
}

# save to Rdata
save(stats, fullstats, results, file = "data/analysis_Bcells.Rdata")
# ---------------------------------------------------------------------------
# Make an uspet plot (instead of a venn diagram)
# ---------------------------------------------------------------------------    
library(UpSetR)

names(stats)

combinedStats = bind_rows(stats, .id = "group")
combinedStats = dplyr::filter(combinedStats, depth > 0)

combinedStats$cellSubset = sapply(combinedStats$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))
combinedStats$cellSubset = sapply(combinedStats$cellSubset, function(x) str_remove(x, "RBD\\+/"))

uniqueSubsets = unique(dplyr::filter(combinedStats, fdr < 0.05)$cellSubset)

upsetPlotData = data.frame(cellSubset = uniqueSubsets)


for (group_ in unique(combinedStats$group)){
  upsetPlotData[group_] = ifelse(upsetPlotData$cellSubset %in% 
                                   dplyr::filter(combinedStats, 
                                                 group == group_,
                                                 fdr < 0.05)$cellSubset,
                                 1, 0)
}

unique(combinedStats$group)
names(fullstats)
# "pre, antigen specific"  had no significant hits - have to add an empty column
upsetPlotData[names(fullstats)[2]] = 0

ggUpset = upset(upsetPlotData,
                          nsets = length(names(fullstats)),
                          nintersects = 40,
                          # main.bar.color = colors$cellType[cellType_], sets.bar.color = colors$cellType[cellType_],
                          order.by = "freq",
)

ggUpset
 
pdf(paste0("figures/upsetPlot_Bcell_subsets.pdf"), height = 3, width = 5)

print(ggUpset)
dev.off()


dir.create("results", showWarnings = F, recursive = T)
# write stats to a csv file
for (group_ in names(stats)){
  
  data_ = stats[[group_]] %>% 
    dplyr::filter(depth > 0) %>%
    dplyr::select(cellSubset, log2Fold, pvalue, fdr, 
                  terminal_node, modifier_1, modifier_2, 
                  root_node, depth,
                  group_1_name, group_2_name, 
                  group_1_median_pct_parent,group_2_median_pct_parent,
                  group_1_sd_pct_parent, group_2_sd_pct_parent,
                  group_1_median_count, group_2_median_count,
                  group_1_sd_count,group_2_sd_count)
  
  write.csv(data_, file = paste0("results/stats_", group_, ".csv"), row.names = F)
}


combinedModifierResults = bind_rows(results, .id = "group")
combinedModifierResults = dplyr::filter(combinedModifierResults, depth > 0)

combinedModifierResults$cellSubset = sapply(combinedModifierResults$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))
combinedModifierResults$cellSubset = sapply(combinedModifierResults$cellSubset, function(x) str_remove(x, "RBD\\+/"))

for (group_ in unique(combinedModifierResults$group)){
  
  data_ = combinedModifierResults %>% 
    dplyr::filter(depth > 0, group == group_) %>%
    dplyr::select(cellSubset, log2Fold, pvalue, fdr, 
                  terminal_node, modifier_1, modifier_2, 
                  root_node, depth,
                  group_1_name, group_2_name, 
                  group_1_median_pct_parent,group_2_median_pct_parent,
                  group_1_sd_pct_parent, group_2_sd_pct_parent,
                  group_1_median_count, group_2_median_count,
                  group_1_sd_count,group_2_sd_count)
  
  write.csv(data_, file = paste0("results/modifierAnalysis_", group_, ".csv"), row.names = F, quote = F)
}


uniqueSubsets = unique(combinedModifierResults$cellSubset)

upsetPlotData = data.frame(cellSubset = uniqueSubsets)


for (group_ in unique(combinedModifierResults$group)){
  upsetPlotData[group_] = ifelse(upsetPlotData$cellSubset %in% combinedModifierResults$cellSubset[combinedModifierResults$group == group_], 1, 0)
}

unique(combinedModifierResults$group)
names(fullstats)
# "pre, antigen specific"  had no significant hits - have to add an empty column
# upsetPlotData[names(fullstats)[2]] = 0

ggUpset = upset(upsetPlotData,
                nsets = length(names(fullstats)),
                nintersects = 40,
                # main.bar.color = colors$cellType[cellType_], sets.bar.color = colors$cellType[cellType_],
                order.by = "freq",
)

ggUpset

pdf(paste0("figures/upsetPlot_Bcell_subsets_modifier_results.pdf"), height = 3, width = 5)

print(ggUpset)
dev.off()

# ---------------------------------------------------------------------------
# assign time points
# ---------------------------------------------------------------------------
# read csv for time points
timePoints = read.csv("tables/timePoints.csv", stringsAsFactors = F)


# plot a histogram of the time points
ggplot(timePoints, aes(x = timePoint)) +
  geom_bar() +
  theme_minimal() +
  labs(title = "Time points", x = "Time point", y = "Count")

ggsave("figures/timePoints_histogram.pdf")

# merge time points with design
design = merge(design, timePoints, by = "testId")

# ---------------------------------------------------------------------------
# Calculate RBD+ cells per 1 million Bcells
# (Enriched-RBD+ * 1 million) / (Pre-B cells * 50)
# ---------------------------------------------------------------------------

RBD = data.frame(ALId = unique(design$ALId))

for (ALId_ in RBD$ALId) {
  
  pre_name = design$sample[design$ALId == ALId_ & design$group == "pre"]
  enriched_name = design$sample[design$ALId == ALId_ & design$group == "enriched"]
  
  RBD_count = dplyr::filter(allCounts, 
                            name == enriched_name, 
                            Population == "/Live_Stringent/LYM/Barcode/CD19+ dump-/B cells/PB/RBD+")$Count
  PreBcells = dplyr::filter(allCounts, 
                            name == pre_name, 
                            Population == "/Live_Stringent/LYM/Barcode/CD19+ dump-/B cells")$Count
  
  RBD$RBD_count[RBD$ALId == ALId_] = RBD_count
  RBD$PreBcells[RBD$ALId == ALId_] = PreBcells
  
  RBD$RBDperMil = (RBD$RBD_count * 1e6) / (RBD$PreBcells * 50) 
}

design = merge(design, RBD, by = "ALId")

design %>% 
  dplyr::select(patientType, RBDperMil, timePoint) %>%
  distinct() %>%
  ggplot(aes(x = timePoint, y = RBDperMil)) +
  geom_boxplot(aes(fill = patientType), color = "black", outlier.shape = NA) + 
  # geom_jitter(aes(color = patientType), size = 2, position=position_jitterdodge(dodge.width = 0.75)) +
  geom_jitter(aes(fill = patientType), shape = 21, color = "#777777", size = 2, position=position_jitterdodge(dodge.width = 0.9)) + 
  theme_bw() +
  labs(x = "Time point", y = "RBD+ cells per 1 million B cells", fill = element_blank()) +
  # log scale
  scale_y_log10(limits = c(1,10000))+
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00"))

ggsave("figures/RBDperMil_boxplot.pdf", height = 4, width = 6)

# ---------------------------------------------------------------------------
# Make Bernard count plots
# ---------------------------------------------------------------------------

# First, make the allcounts object a bit more usable
allCounts_1 = processGatingPaths(allCounts[allCounts$rootPath == unique(allCounts$rootPath)[1]], max_depth = 3)
allCounts_2 = processGatingPaths(allCounts[allCounts$rootPath == unique(allCounts$rootPath)[2]], max_depth = 3)
allCounts = rbind(allCounts_1, allCounts_2)

# collect counts
countsData = c()
for (marker in c("FCRL5+", "CD11c+", "CXCR5+", "IgG+")) {
  
  counts_ = dplyr::filter(allCounts, 
                          terminal_node == marker, 
                          depth == 1, 
                          name %in% design$sample)
  
  counts_ = merge(counts_, 
                  dplyr::select(design, -group),
                  by.x = "name", by.y = "sample")
  
  countsData = rbind(countsData, counts_)
}

countsData$compartment = paste0(countsData$group, ", ", countsData$rootPath)
unique(countsData$compartment)


for (marker in c("FCRL5+", "CD11c+", "CXCR5+", "IgG+")) {
  countsData %>% 
    dplyr::filter(compartment %in% c("pre, all Bcells", "enriched, antigen specific"),
                  terminal_node == marker) %>%
    ggplot(aes(x = patientType, y = PercentParent)) +
    geom_boxplot(aes(fill = patientType), color = "black", outlier.shape = NA) + 
    # geom_jitter(aes(color = patientType), size = 2, position=position_jitterdodge(dodge.width = 0.75)) +
    geom_jitter(aes(fill = patientType), shape = 21, color = "#777777", size = 2, position=position_jitterdodge(dodge.width = 0.9)) + 
    theme_bw() +
    labs(x = "Study group", y = "Percent parent", fill = element_blank(), title = marker) +
    # log scale
    facet_grid(~compartment, scales = "free_y") +
    scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
    scale_color_manual(values = c("#56B4E9", "#E69F00")) +
    theme(legend.position = "none")

    fname = paste0("figures/", marker, "_boxplot.pdf")
    ggsave(fname, height = 4, width = 6)
}

for (marker in c("FCRL5+", "CD11c+", "CXCR5+", "IgG+")) {
  countsData %>% 
    dplyr::filter(compartment %in% c("pre, all Bcells", "enriched, antigen specific"),
                  terminal_node == marker) %>%
    ggplot(aes(x = timePoint, y = PercentParent)) +
    geom_boxplot(aes(fill = patientType), color = "black", outlier.shape = NA) + 
    # geom_jitter(aes(color = patientType), size = 2, position=position_jitterdodge(dodge.width = 0.75)) +
    geom_jitter(aes(fill = patientType), shape = 21, color = "#777777", size = 2, position=position_jitterdodge(dodge.width = 0.9)) + 
    theme_bw() +
    labs(x = "Time point", y = "Percent parent", fill = element_blank(), title = marker) +
    # log scale
    facet_grid(~compartment, scales = "free_y") +
    scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
    scale_color_manual(values = c("#56B4E9", "#E69F00")) +
    theme(legend.position = "none")
  
  fname = paste0("figures/", marker, "_byTimePoint_boxplot.pdf")
  ggsave(fname, height = 4, width = 6)
}


# ---------------------------------------------------------------------------
# Analysis by TimePoint
# --------------------------------------------------------------------------- 

summaries_timepoint = list()
stats_timepoint = list()

results_timepoint = list()
counts_list_timepoint = list()

for (group_ in unique(design$group)) {
  for (timePoint_ in unique(design$timePoint)) {
    for (rootPath_ in unique(allCounts$rootPath)) {
      print(paste("Group: ", group_, " Timepoint: ", timePoint_, " Root Path: ", rootPath_))
      idx = paste0(timePoint_, ", ", group_, ", ", rootPath_)
      
      design_ = dplyr::filter(design, group == group_, timePoint == timePoint_)
      counts_ = dplyr::filter(allCounts, name %in% design_$sample, rootPath == rootPath_)
      
      counts_ = processGatingPaths(counts_, max_depth = 3)
      counts_ = merge(counts_, 
                      dplyr::select(design_, ALId, condition = patientType, sample),
                      by.x = "name", by.y = "sample")
      
      counts_list_timepoint[[idx]] = counts_
      
      summaries_timepoint[[idx]] = summarizePopulations(counts_)
      
      stats_ = generateStatistics(counts_, summaries_timepoint[[idx]], "Control", c("Down Syndrome"))
      
      stats_ = processGatingPaths(stats_, max_depth = 3)
      
      stats_ = dplyr::filter(stats_, (group_1_median_count > 10 | group_2_median_count > 10))
      # stats_stage2_cleaned$log2Fold[stats_stage2_cleaned$log2Fold == Inf] = 10
      
      if (nrow(stats_) == 0) {
        next
      }
      
      stats_$fdr = p.adjust(stats_$pvalue, method = "BH")
      
      stats_timepoint[[idx]] = stats_
      
    }
  }
}

for (group_ in unique(design$group)) {
  for (timePoint_ in unique(design$timePoint)) {
    for (rootPath_ in unique(allCounts$rootPath)) {
      print(paste("Group: ", group_, " Timepoint: ", timePoint_, " Root Path: ", rootPath_))
      idx = paste0(timePoint_, ", ", group_, ", ", rootPath_)
      
      if (is.null(stats_timepoint[[idx]])) {
        print("nothing to do here...")
        next
      }
      results_timepoint[[idx]] = modifierAnalysis(stats_timepoint[[idx]], counts_list_timepoint[[idx]], p_cutoff = 0.05)
    }
  }
}

# save to Rdata
save(stats_timepoint, counts_list_timepoint, summaries_timepoint, results_timepoint, file = "data/analysis_by_timepoint_Bcells.Rdata")

combinedStats = bind_rows(stats_timepoint, .id = "group")
combinedStats = dplyr::filter(combinedStats, depth > 0)

combinedStats$cellSubset = sapply(combinedStats$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))
combinedStats$cellSubset = sapply(combinedStats$cellSubset, function(x) str_remove(x, "RBD\\+/"))

uniqueSubsets = unique(dplyr::filter(combinedStats, fdr < 0.05)$cellSubset)

dir.create("results/byTimePoint", showWarnings = F, recursive = T)
# write stats to a csv file
for (group_ in names(stats_timepoint)){
  
  data_ = combinedStats %>% 
    dplyr::filter(depth > 0, group == group_) %>%
    dplyr::select(cellSubset, log2Fold, pvalue, fdr, 
                  terminal_node, modifier_1, modifier_2, 
                  root_node, depth,
                  group_1_name, group_2_name, 
                  group_1_median_pct_parent,group_2_median_pct_parent,
                  group_1_sd_pct_parent, group_2_sd_pct_parent,
                  group_1_median_count, group_2_median_count,
                  group_1_sd_count,group_2_sd_count)
  
  write.csv(data_, file = paste0("results/byTimePoint/stats_", group_, ".csv"), row.names = F)
}

combinedModifierResults = bind_rows(results_timepoint, .id = "group")
combinedModifierResults = dplyr::filter(combinedModifierResults, depth > 0)

combinedModifierResults$cellSubset = sapply(combinedModifierResults$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))
combinedModifierResults$cellSubset = sapply(combinedModifierResults$cellSubset, function(x) str_remove(x, "RBD\\+/"))

for (group_ in unique(combinedModifierResults$group)){
  
  data_ = combinedModifierResults %>% 
    dplyr::filter(depth > 0, group == group_) %>%
    dplyr::select(cellSubset, log2Fold, pvalue, fdr, 
                  terminal_node, modifier_1, modifier_2, 
                  root_node, depth,
                  group_1_name, group_2_name, 
                  group_1_median_pct_parent,group_2_median_pct_parent,
                  group_1_sd_pct_parent, group_2_sd_pct_parent,
                  group_1_median_count, group_2_median_count,
                  group_1_sd_count,group_2_sd_count)
  
  write.csv(data_, file = paste0("results/byTimePoint/modifierAnalysis_", group_, ".csv"), row.names = F, quote = F)
}

# ---------------------------------------------------------------------------
# upset plots
# ---------------------------------------------------------------------------

uniqueSubsets = unique(dplyr::filter(combinedStats, fdr < 0.05)$cellSubset)

upsetPlotData = data.frame(cellSubset = uniqueSubsets)


for (group_ in unique(combinedStats$group)){
  upsetPlotData[group_] = ifelse(upsetPlotData$cellSubset %in% 
                                   dplyr::filter(combinedStats, 
                                                 group == group_,
                                                 fdr < 0.05)$cellSubset,
                                 1, 0)
}

unique(combinedStats$group)

ggUpset = upset(upsetPlotData,
                nsets = length(unique(combinedStats$group)),
                nintersects = 80,
                # main.bar.color = colors$cellType[cellType_], sets.bar.color = colors$cellType[cellType_],
                order.by = "freq",
)

ggUpset

pdf(paste0("figures/upsetPlot_Bcell_subsets_byTimePoint.pdf"), 
    height = 8, width = 12)

print(ggUpset)
dev.off()

uniqueSubsets = unique(combinedModifierResults$cellSubset)

upsetPlotData = data.frame(cellSubset = uniqueSubsets)


for (group_ in unique(combinedModifierResults$group)){
  upsetPlotData[group_] = ifelse(upsetPlotData$cellSubset %in% combinedModifierResults$cellSubset[combinedModifierResults$group == group_], 1, 0)
}

unique(combinedModifierResults$group)

ggUpset = upset(upsetPlotData,
                nsets = length(unique(combinedModifierResults$group)),
                nintersects = 80,
                # main.bar.color = colors$cellType[cellType_], sets.bar.color = colors$cellType[cellType_],
                order.by = "freq",
)

ggUpset

pdf(paste0("figures/upsetPlot_Bcell_subsets_modifier_results_byTimePoint.pdf"), 
    height = 7, width = 12)

print(ggUpset)
dev.off()
# -----------------------------------------------------------------------------
# better upset plots
# -----------------------------------------------------------------------------
combinedStats$timePoint = sapply(combinedStats$group, function(x) str_extract(x, "T[0-9]+"))
combinedStats$enrichment = ifelse(str_detect(combinedStats$group, "enriched"), "enriched", "pre")
combinedStats$specifity = ifelse(str_detect(combinedStats$group, "all Bcells"), "non", "antigen")

groups = unique(dplyr::filter(combinedStats, 
                              (enrichment == "enriched" & specifity == "antigen") | (enrichment == "pre" & specifity == "non"))$group)

uniqueSubsets = unique(dplyr::filter(combinedStats, fdr < 0.05, group %in% groups)$cellSubset)

upsetPlotData = data.frame(cellSubset = uniqueSubsets)


for (group_ in groups){
  upsetPlotData[group_] = ifelse(upsetPlotData$cellSubset %in% 
                                   dplyr::filter(combinedStats, 
                                                 group == group_,
                                                 fdr < 0.05)$cellSubset,
                                 1, 0)
}

unique(combinedStats$group)

ggUpset = upset(upsetPlotData,
                nsets = length(unique(combinedStats$group)),
                nintersects = 80,
                # main.bar.color = colors$cellType[cellType_], sets.bar.color = colors$cellType[cellType_],
                order.by = "freq",
)

ggUpset

pdf(paste0("figures/upsetPlot_Bcell_subsets_byTimePoint.pdf"), 
    height = 8, width = 12)

print(ggUpset)
dev.off()

# ---------------------------------------------------------------------------
# Convert to a counts like object
# ---------------------------------------------------------------------------

allCounts_ = dplyr::filter(allCounts, depth > 0, !str_detect(allCounts$name, "IC"))
# allCounts_$cellSubset = sapply(allCounts_$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))
# # remove all rows that still start with "live_stringent"...those are paths that are part of the root path and not get remove by the abpve call
# allCounts_$cellSubset = sapply(allCounts_$cellSubset, function(x) str_remove(x, "RBD\\+/"))

pctParent_wide <- spread(dplyr::select(allCounts_, name, PercentParent, path), key = name, value = PercentParent)

pctParent_wide$cellSubset = sapply(pctParent_wide$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))

# drop path and move cellSubset to first column
pctParent_wide = dplyr::select(pctParent_wide, -path)
pctParent_wide = dplyr::select(pctParent_wide, cellSubset, everything())

# remove ".fcs" from columnames
colnames(pctParent_wide) = gsub("\\.fcs", "", colnames(pctParent_wide))

# repeat the same for the actual counts - keep only subsets that satisy the median cutoff criterias
# should be fine to use the cutoffs from "all_samples"?, or even better, use the filter criterias from our RNAseq approach!
counts_wide <- spread(dplyr::select(allCounts_, name, Count, path), key = name, value = Count)

counts_wide$cellSubset = sapply(counts_wide$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))
counts_wide = dplyr::select(counts_wide, -path)
counts_wide = dplyr::select(counts_wide, cellSubset, everything())

colnames(counts_wide) = gsub("\\.fcs", "", colnames(counts_wide))
# counts_wide$medianCount = apply(dplyr::select(counts_wide, -cellSubset), 1, median, na.rm = T)


significantSubsets = unique(combinedStats$cellSubset)


# extract all rows that start with /RBD+
RBDplus_counts = dplyr::filter(counts_wide, str_detect(cellSubset, "RBD\\+"))
counts_wide = dplyr::filter(counts_wide, !str_detect(cellSubset, "RBD\\+"))

RBDplus_counts$cellSubset = sapply(RBDplus_counts$cellSubset, function(x) str_remove(x, "RBD\\+/"))

# add _agspeficic to all column names that are not cellSubset
colnames(RBDplus_counts)[!colnames(RBDplus_counts) %in% "cellSubset"] = paste0(colnames(RBDplus_counts)[!colnames(RBDplus_counts) %in% "cellSubset"], "_agspecific")

counts_wide = merge(counts_wide, RBDplus_counts, by = "cellSubset", all.x = T, all.y = T)
counts_wide = dplyr::filter(counts_wide, cellSubset %in% significantSubsets)


# repeat for pct_parent
RBDplus_pctParent = dplyr::filter(pctParent_wide, str_detect(cellSubset, "RBD\\+"))
pctParent_wide = dplyr::filter(pctParent_wide, !str_detect(cellSubset, "RBD\\+"))

RBDplus_pctParent$cellSubset = sapply(RBDplus_pctParent$cellSubset, function(x) str_remove(x, "RBD\\+/"))

# add _agspeficic to all column names that are not cellSubset
colnames(RBDplus_pctParent)[!colnames(RBDplus_pctParent) %in% "cellSubset"] = paste0(colnames(RBDplus_pctParent)[!colnames(RBDplus_pctParent) %in% "cellSubset"], "_agspecific")

pctParent_wide = merge(pctParent_wide, RBDplus_pctParent, by = "cellSubset", all.x = T, all.y = T)
pctParent_wide = dplyr::filter(pctParent_wide, cellSubset %in% significantSubsets)


parentCount_wide <- spread(dplyr::select(allCounts_, name, ParentCount, path), key = name, value = ParentCount)

parentCount_wide$cellSubset = sapply(parentCount_wide$path, function(x) str_remove(x, "/Live_Stringent/LYM/Barcode/CD19\\+ dump\\-/B cells/PB/"))

# drop path and move cellSubset to first column
parentCount_wide = dplyr::select(parentCount_wide, -path)
parentCount_wide = dplyr::select(parentCount_wide, cellSubset, everything())
# remove ".fcs" from columnames
colnames(parentCount_wide) = gsub("\\.fcs", "", colnames(parentCount_wide))


RBDplus_Parent = dplyr::filter(parentCount_wide, str_detect(cellSubset, "RBD\\+"))
parentCount_wide = dplyr::filter(parentCount_wide, !str_detect(cellSubset, "RBD\\+"))

RBDplus_Parent$cellSubset = sapply(RBDplus_Parent$cellSubset, function(x) str_remove(x, "RBD\\+/"))

# add _agspeficic to all column names that are not cellSubset
colnames(RBDplus_Parent)[!colnames(RBDplus_Parent) %in% "cellSubset"] = paste0(colnames(RBDplus_Parent)[!colnames(RBDplus_Parent) %in% "cellSubset"], "_agspecific")

parentCount_wide = merge(parentCount_wide, RBDplus_Parent, by = "cellSubset", all.x = T, all.y = T)
parentCount_wide = dplyr::filter(parentCount_wide, cellSubset %in% significantSubsets)


design_ag = design
design_ag$sample_name = paste0(design_ag$sample_name, "_agspecific")
design_ag$compartment = "ag specific"

design$compartment = "all Bcells"
design_model = rbind(design, design_ag)


cellSubsets = data.frame(cellSubset = pctParent_wide$cellSubset, id = 1:nrow(pctParent_wide))

cellSubsets$path = paste0("/", cellSubsets$cellSubset)

cellSubsets = processGatingPaths(cellSubsets, max_depth = 3)
cellSubsets = dplyr::select(cellSubsets, -path, -root_node)

pctParent_wide = dplyr::select(pctParent_wide, -cellSubset)


gg_density <- merged_survival_data_long %>%
  dplyr::filter(type != "aabStatus", !is.na(measurement)) %>%
  ggplot(aes(x=as.numeric(measurement), color = type)) + 
  geom_density(adjust = c(1.4)) +
  facet_wrap(~type, scales = "free", ncol= 5) +
  theme_bw() +
  labs(x = "Measured values in their respective units", y = "Frequency", title = "Distributions of each of the parameters in the training data") +
  theme(legend.position = "none")

# make a histogram plot of design$RBDperMil
ggplot(design_model, aes(x = antigenSpecificCells, color = enrichment)) +
  geom_density(adjust = c(1.4)) +
  theme_minimal() +
  facet_wrap(~enrichment, scales = "free") +
  labs(title = "RBD+ cells per 1 million B cells", x = "RBD+ cells per 1 million B cells", y = "Count")


# -----------------------------------------------------------------------------
# better scatter/box plots
# -----------------------------------------------------------------------------
design_model$timePoint = sapply(design_model$group, function(x) str_extract(x, "T[0-9]+"))
design_model$enrichment = design_model$group
design_model$specifity = ifelse(str_detect(design_model$compartment, "all Bcells"), "none", "antigen")

# collect counts for level 1
pctParentDataToPlot = c()

design_ = dplyr::filter(design_model, 
                        (enrichment == "enriched" & specifity == "antigen") | (enrichment == "pre" & specifity == "none"))

  
subsets_ = dplyr::filter(cellSubsets, depth == 1)

counts_ = pctParent_wide[subsets_$cellSubset, design_$sample_name]
counts_$cellSubset = rownames(counts_)
# convert to long format using pivot_longer
counts_ = pivot_longer(counts_, cols = -cellSubset, names_to = "sample", values_to = "PercentParent")
  
counts_ = merge(counts_, design_, by.x = "sample", by.y = "sample_name")

counts_$compartment[counts_$compartment == "ag specific"] = "antigen specific"
counts_$compartment = factor(counts_$compartment, levels = c("all Bcells", "antigen specific") )

stats_ = dplyr::filter(combinedStats,
                       cellSubset %in% subsets_$cellSubset,
                       (enrichment == "enriched" & specifity == "antigen") | (enrichment == "pre" & specifity == "non")
                       ) %>%
         dplyr::select(cellSubset, timePoint, enrichment, specifity,
                       pvalue, fdr, group_1_median_pct_parent, group_2_median_pct_parent)

stats_$compartment = if_else(stats_$specifity == "antigen", "antigen specific", "all Bcells")

stats_$signif_position = stats_$group_1_median_pct_parent + stats_$group_1_median_pct_parent / 2 + 20
stats_$signif_position = if_else(stats_$signif_position > 100, 100, stats_$signif_position)
stats_ = stats_[stats_$cellSubset %in% c("CCR6+", "IgG+", "CD11c+", "FCRL5", "PD1" ),]

stats_$label = if_else(stats_$fdr < 0.005, "**", if_else(stats_$fdr < 0.05, "*", ""))

stats_ = dplyr::filter(stats_, label != "")

bar_width <- 0.2

# convert timePoint to numeric
counts_$timePoint = as.numeric(gsub("T", "", counts_$timePoint))
stats_$timePoint = as.numeric(gsub("T", "", stats_$timePoint))

counts_ %>% 
  dplyr::filter(cellSubset %in% c("CCR6+", "IgG+", "CD11c+", "FCRL5+", "PD1+" )) %>%
  ggplot(aes(x = as.factor(timePoint), y = PercentParent)) +
  geom_boxplot(aes(fill = patientType), color = "black", outlier.shape = NA) +
  # geom_jitter(aes(color = patientType), size = 2, position=position_jitterdodge(dodge.width = 0.75)) +
  geom_jitter(aes(fill = patientType), shape = 21, color = "black", size = 1.5, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  theme_bw() +
  labs(x = "Time point", y = "Percent parent", fill = element_blank(), title = "Level 1 populations by time point and antigen specificity") +
  # log scale
  # facet_grid(cellSubset~compartment, scales = "free_y") +
  facet_grid(compartment~cellSubset, scales = "free_y") +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) +
  theme(legend.position = "right") +
  geom_text(data = stats_, aes(x = timePoint, y = signif_position, label = label), size = 7, vjust = 0.5) +
  geom_segment(data = stats_, aes(x = timePoint - bar_width,
                                  xend = timePoint + bar_width, y = signif_position, yend = signif_position), size = 1) +
  scale_y_continuous(expand = c(0.05, 0.2))
  

fname = paste0("figures/level1_boxplot_wide.pdf")
ggsave(fname, height = 6, width = 10)

# collect counts for IgG+
pctParentDataToPlot = c()

design_ = dplyr::filter(design_model, 
                        (enrichment == "enriched" & specifity == "antigen") | (enrichment == "pre" & specifity == "none"))


subsets_ = dplyr::filter(cellSubsets, depth == 2, modifier_1 == "IgG+")

counts_ = pctParent_wide[subsets_$cellSubset, design_$sample_name]
counts_$cellSubset = rownames(counts_)
# convert to long format using pivot_longer
counts_ = pivot_longer(counts_, cols = -cellSubset, names_to = "sample", values_to = "PercentParent")

counts_ = merge(counts_, design_, by.x = "sample", by.y = "sample_name")

counts_$compartment[counts_$compartment == "ag specific"] = "antigen specific"
counts_$compartment = factor(counts_$compartment, levels = c("all Bcells", "antigen specific") )

stats_ = dplyr::filter(combinedStats,
                       cellSubset %in% subsets_$cellSubset,
                       (enrichment == "enriched" & specifity == "antigen") | (enrichment == "pre" & specifity == "non")
) %>%
  dplyr::select(cellSubset, timePoint, enrichment, specifity,
                pvalue, fdr, group_1_median_pct_parent, group_2_median_pct_parent)

stats_$compartment = if_else(stats_$specifity == "antigen", "antigen specific", "all Bcells")

stats_$signif_position = stats_$group_1_median_pct_parent + stats_$group_1_median_pct_parent / 2 + 20
stats_$signif_position = if_else(stats_$signif_position > 100, 100, stats_$signif_position)
stats_ = stats_[stats_$cellSubset %in% c("IgG+/CCR6+", "IgG+/CD11c+", "IgG+/FCRL5+", "IgG+/PD1+"),]

stats_$label = if_else(stats_$fdr < 0.005, "**", if_else(stats_$fdr < 0.05, "*", ""))

stats_ = dplyr::filter(stats_, label != "")

bar_width <- 0.2

# convert timePoint to numeric
counts_$timePoint = as.numeric(gsub("T", "", counts_$timePoint))
stats_$timePoint = as.numeric(gsub("T", "", stats_$timePoint))

counts_ %>% 
  dplyr::filter(cellSubset %in% c("IgG+/CCR6+", "IgG+/CD11c+", "IgG+/FCRL5+", "IgG+/PD1+")) %>%
  ggplot(aes(x = as.factor(timePoint), y = PercentParent)) +
  geom_boxplot(aes(fill = patientType), color = "black", outlier.shape = NA) +
  # geom_jitter(aes(color = patientType), size = 2, position=position_jitterdodge(dodge.width = 0.75)) +
  geom_jitter(aes(fill = patientType), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  theme_bw() +
  labs(x = "Time point", y = "Percent parent", fill = element_blank(), title = "Level 1 populations by time point and antigen specificity") +
  # log scale
  # facet_grid(cellSubset~compartment, scales = "free_y") +
  facet_grid(compartment~cellSubset, scales = "free_y") +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) +
  theme(legend.position = "right") +
  geom_text(data = stats_, aes(x = timePoint, y = signif_position, label = label), size = 7, vjust = 0.5) +
  geom_segment(data = stats_, aes(x = timePoint - bar_width,
                                  xend = timePoint + bar_width, y = signif_position, yend = signif_position), size = 1) +
  scale_y_continuous(expand = c(0.05, 0.2))

fname = paste0("figures/IgG+_all_subsets_boxplot_wide.pdf")
# ggsave(fname, height = 29, width = 6)
ggsave(fname, height = 6, width = 9)

# collect counts for IgD+
pctParentDataToPlot = c()

design_ = dplyr::filter(design_model, 
                        (enrichment == "enriched" & specifity == "antigen") | (enrichment == "pre" & specifity == "none"))


subsets_ = dplyr::filter(cellSubsets, depth == 2, modifier_1 == "IgD+")

counts_ = pctParent_wide[subsets_$cellSubset, design_$sample_name]
counts_$cellSubset = rownames(counts_)
# convert to long format using pivot_longer
counts_ = pivot_longer(counts_, cols = -cellSubset, names_to = "sample", values_to = "PercentParent")

counts_ = merge(counts_, design_, by.x = "sample", by.y = "sample_name")

counts_$compartment[counts_$compartment == "ag specific"] = "antigen specific"
counts_$compartment = factor(counts_$compartment, levels = c("all Bcells", "antigen specific") )

stats_ = dplyr::filter(combinedStats,
                       cellSubset %in% subsets_$cellSubset,
                       (enrichment == "enriched" & specifity == "antigen") | (enrichment == "pre" & specifity == "non")
) %>%
  dplyr::select(cellSubset, timePoint, enrichment, specifity,
                pvalue, fdr, group_1_median_pct_parent, group_2_median_pct_parent)

stats_$compartment = if_else(stats_$specifity == "antigen", "antigen specific", "all Bcells")

stats_$signif_position = stats_$group_1_median_pct_parent + stats_$group_1_median_pct_parent / 2 + 20
stats_$signif_position = if_else(stats_$signif_position > 100, 100, stats_$signif_position)
# stats_ = stats_[stats_$cellSubset %in% c("CCR6+", "IgG+"),]

stats_$label = if_else(stats_$fdr < 0.005, "**", if_else(stats_$fdr < 0.05, "*", ""))

stats_ = dplyr::filter(stats_, label != "")

bar_width <- 0.2

# convert timePoint to numeric
counts_$timePoint = as.numeric(gsub("T", "", counts_$timePoint))
stats_$timePoint = as.numeric(gsub("T", "", stats_$timePoint))

counts_ %>% 
  # dplyr::filter(cellSubset %in% c("CCR6+", "IgG+")) %>%
  ggplot(aes(x = as.factor(timePoint), y = PercentParent)) +
  geom_boxplot(aes(fill = patientType), color = "black", outlier.shape = NA) +
  # geom_jitter(aes(color = patientType), size = 2, position=position_jitterdodge(dodge.width = 0.75)) +
  geom_jitter(aes(fill = patientType), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  theme_bw() +
  labs(x = "Time point", y = "Percent parent", fill = element_blank(), title = "Level 1 populations by time point and antigen specificity") +
  # log scale
  facet_grid(cellSubset~compartment, scales = "free_y") +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) +
  theme(legend.position = "right") +
  geom_text(data = stats_, aes(x = timePoint, y = signif_position, label = label), size = 7, vjust = 0.5) +
  geom_segment(data = stats_, aes(x = timePoint - bar_width,
                                  xend = timePoint + bar_width, y = signif_position, yend = signif_position), size = 1) +
  scale_y_continuous(expand = c(0.05, 0.2))

fname = paste0("figures/IgD+_all_subsets_boxplot.pdf")
ggsave(fname, height = 29, width = 6)

# -----------------------------------------------------------------------------
# limma analysis
# -----------------------------------------------------------------------------

# ensure pctParent and design are in the same order
x = colnames(pctParent_wide)
x = x[!(x %in%  design_model$sample_name)]
# this samples are missing from the annotation - will have to track down why!

# y = dplyr::filter(design, sample_name %in% x)

pctParent_wide = pctParent_wide[ , design_model$sample_name]
counts_wide = counts_wide[ , design_model$sample_name]
parentCount_wide = parentCount_wide[ , design_model$sample_name]

# pctParent_wide, counts_wide, parentCount_wide, 

pctParent_wide_ = pctParent_wide
pctParent_wide_$cellSubset = rownames(pctParent_wide)
pctParent_wide_ = dplyr::select(pctParent_wide_, cellSubset, everything())
rownames(pctParent_wide_) = NULL


saveRDS(design_model, file = "transfer/design_for_analysis.rds")
write.csv(pctParent_wide_, file = "transfer/pctParent_wide.csv", row.names = F)
write.csv(counts_wide, file = "transfer/counts_wide.csv", row.names = F)
write.csv(parentCount_wide, file = "transfer/parentCount_wide.csv", row.names = F)
write.csv(cellSubsets, file = "transfer/cellSubsets.csv", row.names = F)

pctParent_wide = pctParent_wide_
# save rdata
save(design_model, pctParent_wide, counts_wide, parentCount_wide, cellSubsets, file = "transfer/for_analysis.RData")

pctParent_wide = pctParent_wide_bkup

y = pctParent_wide
rownames(pctParent_wide) = cellSubsets$cellSubset

logfc_cutoff = 0
p_cutoff = 0.05

designModel = list()
designMat = list()
vwts = list()
contrasts = list()
contrastCoefs = list()
vfit = list()
corfit = list()
vfitEB = list()
topTables = list()

library(limma)

modelName = "fullModel"
folderName = "full_dataset"

resultsDir = "modelling"
dir.create(file.path(resultsDir, folderName), showWarnings = FALSE)
dir.create(file.path(resultsDir, folderName, "subset_lists"), showWarnings = FALSE)
dir.create(file.path(resultsDir, folderName, "plots"), showWarnings = FALSE)
dir.create(file.path(resultsDir, folderName, "enrichment"), showWarnings = FALSE)


# Normally we would run voom weigths, but this does not seem like the appropriate first step. I am instead going 
# to do my own normalization. For this, I will use the counts data and normalize by all Bcells or the antigen specific compartments.

Bcell_counts = dplyr::filter(allCounts, 
                            name %in% design_model$sample, 
                            Population == "/Live_Stringent/LYM/Barcode/CD19+ dump-/B cells/PB") %>%
              dplyr::select(name, totalBcells = Count)

Bcell_counts = dplyr::filter(allCounts, 
                             name %in% design_model$sample, 
                             Population == "/Live_Stringent/LYM/Barcode/CD19+ dump-/B cells/PB/RBD+") %>%
                             dplyr::select(name, antigenSpecificCells = Count) %>%
                merge(Bcell_counts, by = "name")

design_model = merge(design_model, Bcell_counts, by.x = "sample", by.y = "name")



counts_wide_CPM = counts_wide[, dplyr::filter(design_model, compartment == "all Bcells")$sample_name]
# counts_wide_CPM_ = counts_wide_CPM / dplyr::filter(design_model, compartment == "all Bcells")$totalBcells * 1e6

counts_wide_CPM = counts_wide[, dplyr::filter(design_model, compartment == "all Bcells")$sample_name]
counts_wide_CPM_ = t(t(counts_wide_CPM*10^6) / dplyr::filter(design_model, compartment == "all Bcells")$totalBcells)

counts_wide_CPM_2 = counts_wide[, dplyr::filter(design_model, compartment == "ag specific")$sample_name]
counts_wide_CPM_2 = t(t(counts_wide_CPM_2*10^6) / dplyr::filter(design_model, compartment == "ag specific")$antigenSpecificCells)

# remove all columns that have NA
counts_wide_CPM_2 = counts_wide_CPM_2[, colSums(is.na(counts_wide_CPM_2)) == 0]


# combine both matrices
counts_wide_CPM = cbind(counts_wide_CPM_, counts_wide_CPM_2)


designModel[[modelName]] = dplyr::filter(design_model, sample_name %in% colnames(counts_wide_CPM))

# ensure correct order 
counts_wide_CPM = counts_wide_CPM[, designModel[[modelName]]$sample_name]


# save counts_wide_CPM, allCounts and design_model to Rds file
saveRDS(pctParent_wide, allCounts, design_model, file = "for_analysis.rds")



table(designModel[[modelName]]$patientType)
table(designModel[[modelName]]$timePoint)
table(designModel[[modelName]]$group)
table(designModel[[modelName]]$compartment)


designModel[[modelName]]$levels = paste0(designModel[[modelName]]$patientType, "-",
                                         designModel[[modelName]]$group, "-",
                                         designModel[[modelName]]$compartment
)
unique(designModel[[modelName]]$levels)

designMat[[modelName]] = model.matrix(~ 0 + levels, 
                                      data = designModel[[modelName]])

print(colnames(designMat[[modelName]]))

colnames(designMat[[modelName]]) = colnames(designMat[[modelName]]) %>%
  str_remove_all("levels") %>%
  str_remove_all("\\$|\\(|\\)") %>%
  str_remove_all("___") %>%
  str_remove_all("__") %>%
  str_replace_all("\\:", "_") %>%
  str_replace_all("-", "_") %>%
  str_replace_all(" ", "_")

print(colnames(designMat[[modelName]]))

contrasts[[modelName]] = makeContrasts(
  pre_all_bcells = Down_Syndrome_pre_all_Bcells - Control_pre_all_Bcells,
  # pre_ag_specific = ,
  # enriched_all_bcells = ,
  # enriched_ag_specific = ,
  levels = designMat[[modelName]])

rownames(counts_wide_CPM) = cellSubsets$cellSubset

# 2. linear fit
vfit[[modelName]] = lmFit(log2(counts_wide_CPM+1), design = designMat[[modelName]], normalize = F)

# 3. Calculate contrast coefficients
contrastCoefs[[modelName]] = contrasts.fit(vfit[[modelName]], contrasts[[modelName]])

# 4. Correct for multiple testing
vfitEB[[modelName]] = eBayes(contrastCoefs[[modelName]])

# Take a look at the results (guess we could also plot them)
top.table = topTable(vfitEB[[modelName]], coef = 1, sort.by = "P", n = Inf)
head(top.table, 20)
# Looking at the top table of the first contrast, p values are not looking that good
# So let's run the donor effect first before writing this to file

topTables[[modelName]] = list()

for (iContrast in 1:ncol(contrastCoefs[[modelName]])) {
  contrastName = colnames(contrastCoefs[[modelName]])[iContrast]
  
  top.table = topTable(vfitEB[[modelName]], coef = iContrast, sort.by = "P", n = Inf)
  setDT(top.table, keep.rownames = "gene")
  
  top.table = categorize(top.table, enrichmentCategories, logFC_cutoff = logfc_cutoff, p_cutoff = p_cutoff)
  
  top.table = top.table %>% 
    arrange(adj.P.Val, desc(abs(logFC)))
  
  top.table_ = dplyr::filter(top.table, regulation != "unaffected")
  # top.table_ = dplyr::filter(top.table)
  
  top.table_ = dplyr::select(top.table_, gene, logFC, adj.P.Val, regulation)
  
  out_file = paste0(contrastName, ".csv")
  out_file = file.path(resultsDir, folderName, "gene_lists", out_file)
  
  write.csv(top.table_,
            out_file,
            row.names = F,
            quote=F)
  
  top.table$contrast = contrastName
  
  
  topTables[[modelName]][[contrastName]] = top.table
}