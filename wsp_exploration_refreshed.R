library(flowWorkspace)
library(CytoML)
library(tidyverse)
library(IMPACD)

fcs_directory = "fcs_files"

# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# Explore the hierarchical gating results first
# ---------------------------------------------------------------------------
wsfile = file.path(fcs_directory, "B cell panel/B cell_all parameter gating/2024-03-20 D2/2024-03-26_B cell_hierarchical_ALLparameter_Gates_D2.wsp")
ws = open_flowjo_xml(wsfile)

summary(ws)

gs_flowJo_2 = flowjo_to_gatingset(ws, 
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
  # if (file.exists(design$transformed_fcs[iRow])) {
    # next
  # }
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
# Gating
# ---------------------------------------------------------------------------

# Using plot(gs_flowJo), I reproduced the gating strategy Amber used. First,
# we are going to go down to Barcode (just like she did before)


print(nodelist)
# barcode appears to be the fourth node, let's check:
gates[[1]][[1]][[4]]

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    parent_node = "root"
    
    for (i in 2:4) {
      gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[i]], parent = parent_node)
      parent_node = paste(parent_node, gates[[group_]][[batch_]][[i]]@filterId, sep = "/")
    }
  }
}

# add the "all parameter" nodes
gs_get_pop_paths(gs[[1]][[1]])

parent = "/Live_Stringent/LYM/Barcode"

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    for (i in c(5,6,7,15:length(nodelist))) {
      gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[i]], parent = parent)
    }
  }
}

gs_get_pop_paths(gs[[1]][[1]])

# perfect, now add all the Bcell nodes
parent = "/Live_Stringent/LYM/Barcode/CD19+ dump-"

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    gates[[group_]][[batch_]][[9]]@filterId = "PB-"
  }
}

PBgate = booleanFilter(`!PB-`, filterId = 'PB')

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    
    parent_ = parent
    # Add B cells
    gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[8]], parent = parent_)
    parent_ = paste(parent_, gates[[group_]][[batch_]][[8]]@filterId, sep = "/")
      
    # Add PB-
    gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[9]], parent = parent_)
    
    # Add PB
    gs_pop_add(gs[[group_]][[batch_]], PBgate, parent = parent_)
    parent_ = paste(parent_, PBgate@filterId, sep = "/")
      
    for (i in c(10, 11, 12, 13, 14)) {
      gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[i]], parent = parent_)
    }
  }
}

# ---------------------------------------------------------------------------
# Summarize event counts
# ---------------------------------------------------------------------------
pop_counts = c()

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    recompute(gs[[group_]][[batch_]])
    
    pop_counts = rbind(pop_counts, 
                       gs_pop_get_count_fast(gs[[group_]][[batch_]], format = "long")
                       )
  }
}

save(pop_counts, file = "data/pop_counts_root_and_all_pars_gating.Rdata")

# ---------------------------------------------------------------------------
# Compare the results to Ambers counts
# ---------------------------------------------------------------------------
merged_pop_counts_ = dplyr::select(pop_counts, sample = name, population = Population, count_R = Count)

# Load the counts from the spreadsheets
counts_amber = read_csv("tables/root_and_all_pars_counts.csv")

# convert counts_amber to long format, keep the column sample, all other column names should be in column population,
# the values should go into column count_amber
counts_amber_long = counts_amber %>% 
  pivot_longer(-sample, names_to = "population", values_to = "count_amber")

unique(counts_amber_long$population)
unique(merged_pop_counts_$population)
unique(pop_counts$Population)

#add / to the population column
counts_amber_long$population = paste0("/", counts_amber_long$population)

# merge the two data frames
merged_pop_counts = left_join(merged_pop_counts_, counts_amber_long, by = c("sample", "population"))

unique(merged_pop_counts$population)
merged_pop_counts = dplyr::filter(merged_pop_counts, !is.na(count_amber))

merged_pop_counts = merge(merged_pop_counts, dplyr::select(design, sample, batch, sample))

# make a scatter plot of the counts from the two sources
ggplot(merged_pop_counts, aes(x = count_R, y = count_amber, color = sample)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
  facet_wrap(~population, scales = "free") +
  theme_bw() +
  # reduce fontsize
  theme(text = element_text(size = 6)) +
  labs(x = "counts stephan", y = "counts") + 
  # dont show legend
  theme(legend.position = "none")

ggsave("figures/hierarchical_and_all_pars.pdf", width = 12, height = 12, units = "in")


# ---------------------------------------------------------------------------
# Tracing down CXC3+
# ---------------------------------------------------------------------------

subset = dplyr::filter(merged_pop_counts, str_detect(population, "CXCR3"))

ggplot(subset, aes(x = count_R, y = count_amber, color = sample)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
  # facet_wrap(~population, scales = "free") +
  theme_bw() +
  # reduce fontsize
  # theme(text = element_text(size = 6)) +
  labs(x = "counts stephan", y = "counts") + 
  # dont show legend
  theme(legend.position = "none")

ggplot(subset, aes(x = count_R, y = count_amber, color = factor(batch))) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
  # facet_wrap(~population, scales = "free") +
  theme_bw() +
  # reduce fontsize
  # theme(text = element_text(size = 6)) +
  labs(x = "counts stephan", y = "counts")

subset_problems = dplyr::filter(subset, abs(count_R - count_amber) > 1000)

# All the problematic samples come from batch preenriched16/enriched17!
# But even more interestingly, the IC is not part of it!
subset_IC = dplyr::filter(subset, str_detect(sample, "IC"), batch %in% c(16,17))
# If I pull out the IC, the data looks perfect.

# Are those samples being transformed differently?
CXCR3_gate_idx = which(str_detect(nodelist, "CXCR3"))

names(gates)
CXCR3_gate_batch16 = gates[["pre"]][[16]][[CXCR3_gate_idx]]
trans[["pre"]][[16]]

# I don't think there is much I can do... I do no have access to any flowJo transformations
# for those samples. They must be stored within a flowJo workspace that is different
# from what I got. I will just exclude CXCR3 from the plot for now
# make a scatter plot of the counts from the two sources
ggplot(dplyr::filter(merged_pop_counts, !str_detect(population, "CXCR3")), 
       aes(x = count_R, y = count_amber, color = sample)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
  facet_wrap(~population, scales = "free") +
  theme_bw() +
  # reduce fontsize
  theme(text = element_text(size = 6)) +
  labs(x = "counts stephan", y = "counts") + 
  # dont show legend
  theme(legend.position = "none")

ggsave("figures/hierarchical_and_all_pars.pdf", width = 12, height = 12, units = "in")
