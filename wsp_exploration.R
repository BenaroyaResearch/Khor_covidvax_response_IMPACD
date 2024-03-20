library(flowWorkspace)
library(CytoML)
library(tidyverse)
library(IMPACD)

fcs_directory = "fcs_files"

# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# Explore the hierarchical gating results first
# ---------------------------------------------------------------------------
wsfile = file.path(fcs_directory, "B cell panel/B cell_hierarchical gating/2024-03-07_HierarchicalGating_B cells_IC01-19_D1.wsp")
ws = open_flowjo_xml(wsfile)

summary(ws)

gs_flowJo = flowjo_to_gatingset(ws, 
                                skip_faulty_gate = TRUE, 
                                name = 1,
                                path = file.path(fcs_directory, "all_bcell_fcs"))

plot(gs_flowJo)


nodelist = gs_get_pop_paths(gs_flowJo, path = 1)
print(nodelist)

# load transformations
trans <- gh_get_transformations(gs_flowJo[[1]])
transList_wsp <- transformList(from = names(trans), trans)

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

fcs_transformed_directory = file.path(fcs_directory, "transformed_flow_data")

design$transformed_fcs = file.path(fcs_transformed_directory, design$sample)

# The first time I analyze this data set, I am actually loading and transforming the data

paths_ = unique(dirname(design$transformed_fcs))
for (path_ in paths_) {
  dir.create(path_, showWarnings = F, recursive = T)
}

for (iRow in 1:nrow(design)) {
  print(iRow)
  # if (file.exists(design$transformed_fcs[iRow])) {
  #   next
  # }
  ff = read.FCS(design$fcs_file[iRow], truncate_max_range = TRUE)
  # ff = read.FCS(design$fcs_file[iRow], truncate_max_range = FALSE)
  ff_t = flowCore::transform(ff, transList_wsp)
  
  write.FCS(ff_t, file = design$transformed_fcs[iRow])
}


# ---------------------------------------------------------------------------
# Extract gates
# ---------------------------------------------------------------------------
samples = data.frame(samplename = sampleNames(gs_flowJo))
samples$batch = as.numeric(gsub(".*Batch([0-9]+).*", "\\1", samples$samplename))
samples$group = ifelse(grepl("PRE", samples$samplename), "pre", "enriched")

# start building out gates
gates = list()
for (sample in c("pre", "enriched")) {
  gates[[sample]] = list()
}

for (iControl in 1:nrow(samples)) {
  group_ = samples$group[iControl]
  
  gates_ = list()
  for (i in 2:length(nodelist)) {
    gates_[[i]] = gs_pop_get_gate(gs_flowJo, nodelist[i])[[iControl]]
  }
  
  gates[[group_]] = gates_
}

# ---------------------------------------------------------------------------
# Setup gating sets
# ---------------------------------------------------------------------------

gs = list()
for (sample in c("pre", "enriched")) {
  # dir.create(file.path("gating_sets", sample), showWarnings = FALSE, recursive = TRUE)
  gs[[sample]] = list()
}

# wd = getwd()

for (group_ in unique(design$group)) {
    samples_ = dplyr::filter(design, group == group_)
    
    print(paste0("group: ", group_, " samples: ", nrow(samples_)))
    flowSet = read.flowSet(samples_$transformed_fcs,
                           truncate_max_range = FALSE)

    gs[[group_]] = GatingSet(flowSet)
    
    # for (i in 1:nrow(samples_)) {
    #   file.symlink(file.path(wd, samples_$transformed_fcs[i]), 
    #                file.path(wd, "gating_sets", group_, basename(samples_$transformed_fcs[i])))
    # }
    
    # gs[[group_]] = cyto_setup(file.path(wd, "gating_sets", group_), details = FALSE, markers = FALSE)
}


# ---------------------------------------------------------------------------
# Do gating
# ---------------------------------------------------------------------------
parent_node = "root"

for (group_ in unique(design$group)) {
  gates[[group_]][[7]]@filterId = "PB-"
}
PBgate = booleanFilter(`!PB-`, filterId = 'PB')

for (group_ in unique(design$group)) {
    parent_node = "root"
    
    for (i in 2:7) {
      gs_pop_add(gs[[group_]], gates[[group_]][[i]], parent = parent_node)
      parent_node = paste(parent_node, gates[[group_]][[i]]@filterId, sep = "/")
    }
}

gs_get_pop_paths(gs[[1]])

for (group_ in unique(design$group)) {
  gs_pop_add(gs[[group_]], PBgate, parent = "/Live_Stringent/Barcode_Stringent/LYM/CD19+ dump-/B cells")
}

gs_get_pop_paths(gs[[1]])

parent = "/Live_Stringent/Barcode_Stringent/LYM/CD19+ dump-/B cells/PB"

for (group_ in unique(design$group)) {
  for (i in 8:length(nodelist)) {
    gs_pop_add(gs[[group_]], gates[[group_]][[i]], parent = parent)
  }
}

# ---------------------------------------------------------------------------
# Summarize events
# ---------------------------------------------------------------------------
pop_counts = c()

for (group_ in unique(design$group)) {
  recompute(gs[[group_]])
  
  pop_counts = rbind(pop_counts, 
                     gs_pop_get_count_fast(gs[[group_]], format = "long")
  )
}

save(pop_counts, file = "data/pop_counts_hierarchical_gating.Rdata")

# ---------------------------------------------------------------------------
# Compare the results to Ambers counts
# ---------------------------------------------------------------------------
merged_pop_counts_ = dplyr::select(pop_counts, sample = name, population = Population, count_R = Count)

# Load the counts from the spreadsheets
counts_amber = read_csv("tables/hierarchical_counts.csv")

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

# make a scatter plot of the counts from the two sources
ggplot(merged_pop_counts, aes(x = count_R, y = count_amber, color = sample)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
  facet_wrap(~population, scales = "free") +
  theme_minimal() +
  labs(x = "counts stephan", y = "counts") +
  # reduce fontsize for facet labels
  theme(strip.text = element_text(size = 4)) +
  # use scientific notation for axis ticks
  # scale_x_continuous(labels = scales::scientific) +
  # scale_y_continuous(labels = scales::scientific) +
  # reduce fontsize for axis labels
  theme(axis.text.x = element_text(size = 4),
        axis.text.y = element_text(size = 4),
        axis.title = element_text(size = 6)) +
 theme(legend.position = "none")

ggsave("figures/hierarchical_gating_counts_comparison.pdf", width = 10, height = 5, units = "in")


# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# Repeat for all parameters gating
# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
wsfile = "/nfs/spribitzer/projects/Khor_covidvax_response/fcs_files/B cell panel/B cell_all parameter gating/2024-03-12 D1/2024-03-12_B cell_ALL parameters_D1.wsp"
ws = open_flowjo_xml(wsfile)

summary(ws)

gs_flowJo = flowjo_to_gatingset(ws, 
                                skip_faulty_gate = TRUE, 
                                name = 1,
                                path = "/nfs/spribitzer/projects/Khor_covidvax_response/fcs_files/all_bcell_fcs/")

plot(gs_flowJo)

nodelist = gs_get_pop_paths(gs_flowJo, path = 1)
print(nodelist)

gs_get_pop_paths(gs_flowJo) # show nodes with their gating hierarchy

# load transformations
trans <- gh_get_transformations(gs_flowJo[[1]])
transList_wsp <- transformList(from = names(trans), trans)

# ---------------------------------------------------------------------------
# Explore some of the workspace
# ---------------------------------------------------------------------------
gates = list()

# ---------------------------------------------------------------------------
# Setup data (batches, enriched/preEnriched)
samples = "preEnriched"

idxs = 1 # ids of the preEnriched sample in the flowJo workspace
# can check for ID with gs_flowJo[[1]], gs_flowJo[[2]], gs_flowJo[[3]], ...
# for the all parameter gatings, we need to go by "batch id"


gates_ = list()
for (i in 2:length(nodelist)) {
  gates_[[i]] = gs_pop_get_gate(gs_flowJo, nodelist[i])[[idxs]]
}

gates[[samples]] = gates_ 


# take a look at the "by CD19" gates
thisGate = gates_[[4]]
print(names(thisGate@parameters))
p <- ggcyto(gs_flowJo[[1]], aes(x = "FJComp-V660-A", y = "FJComp-R780-A"), subset = "root")
p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red")
# I assume that Amber used CD19 to help her with gating
# For IMPACD we can probably reduce this gate to use only the non CD19 component

# ---------------------------------------------------------------------------
# Setup gates
# ---------------------------------------------------------------------------
# we are going to have batch specific entries - it seems that every other sample is pre enriched/enriched
# But I should be careful with this, and actually extract the file names (and batch id) from 
# every entry in the gs

samples = data.frame(samplename = sampleNames(gs_flowJo))
samples$batch = as.numeric(gsub(".*Batch([0-9]+).*", "\\1", samples$samplename))
samples$group = ifelse(grepl("PRE", samples$samplename), "pre", "enriched")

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
for (iRow in 1:nrow(design)) {
  print(iRow)
  # if (file.exists(design$transformed_fcs[iRow])) {
  #   next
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
# Some data exploration
# ---------------------------------------------------------------------------
# At some point I wasn't sure if transformations are done correctly, so I wanted
# to look up the keywords in the fcs headers
fcs_data <- read.FCS(design$fcs_file[1])

# Extract header information
header_info <- fcs_data@description
header_info$transformation

fcs_data <- read.FCS(design$transformed_fcs[1])

# Extract header information
header_info <- fcs_data@description
header_info$transformation


# ---------------------------------------------------------------------------
# Gating
# ---------------------------------------------------------------------------
for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    parent_node = "root"
    
    for (i in 2:3) {
      gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[i]], parent = parent_node)
      parent_node = paste(parent_node, gates[[group_]][[batch_]][[i]]@filterId, sep = "/")
    }
  }
}

# look at the nodes, and pick where we want to continue from
gs_get_pop_paths(gs[[1]][[1]])

parent = "/Live_Stringent/Barcode"

for (group_ in unique(design$group)) {
  for (batch_ in unique(design$batch)) {
    for (i in 4:length(nodelist)) {
      gs_pop_add(gs[[group_]][[batch_]], gates[[group_]][[batch_]][[i]], parent = parent)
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

save(pop_counts, file = "data/pop_counts_all_parameter_gating.Rdata")

# ---------------------------------------------------------------------------
# Checking transformation
# ---------------------------------------------------------------------------
# First time I ran this, I got a lot of 0 events - reason was that the data I loaded into the gs was not transformed
# I figured this out since the gs data had a range from 0-4000, while gs_flowJo ranged from 0 to 50
# both plots here should look more or less identical (will probably be different fcs files, but the scale should be comparable)
p <- ggcyto(gs[[1]][[1]][1], aes(x = "FJComp-V660-A", y = "FJComp-R780-A"), subset = "root")
p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red")

p <- ggcyto(gs_flowJo[[1]], aes(x = "FJComp-V660-A", y = "FJComp-R780-A"), subset = "root")
p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red")

# ---------------------------------------------------------------------------
# Compare the results to Ambers counts
# ---------------------------------------------------------------------------
merged_pop_counts_ = dplyr::select(pop_counts, sample = name, population = Population, count_R = Count)

# Load the counts from the spreadsheets
counts_amber = read_csv("tables/all_parameter_counts.csv")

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

merged_pop_counts$shortPopulation = str_replace(merged_pop_counts$population, "/Live_Stringent/Barcode", "...")

# merged_pop_counts = merge(merged_pop_counts, dplyr::select(design, sample, batch, group))

# # make a scatter plot of the counts from the two sources
# ggplot(merged_pop_counts, aes(x = count_R, y = count_amber, color = group)) +
#   geom_point() +
#   geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
#   facet_wrap(~population, scales = "free") +
#   theme_minimal() +
#   labs(x = "counts stephan", y = "counts")
#   # dont show legend
#   # theme(legend.position = "none")
# 
# ggplot(merged_pop_counts, aes(x = count_R, y = count_amber, color = batch)) +
#   geom_point() +
#   geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
#   facet_wrap(~population, scales = "free") +
#   theme_minimal() +
#   labs(x = "counts stephan", y = "counts")

ggplot(merged_pop_counts, aes(x = count_R, y = count_amber, color = sample)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey") +
  facet_wrap(~shortPopulation, scales = "free") +
  theme_minimal() +
  labs(x = "counts stephan", y = "counts amber") +
# dont show legend
  theme(legend.position = "none") + 
  # reduce font size of axis text
  theme(axis.text.x = element_text(size = 4),
        axis.text.y = element_text(size = 4),
        axis.title = element_text(size = 6)) +
  theme(strip.text = element_text(size = 8))

ggsave("figures/all_parameters_counts_comparison.pdf", width = 12, height = 5, units = "in")

# ---------------------------------------------------------------------------
# Track down discrepancies
# ---------------------------------------------------------------------------
# There were quite a lot of data points that came pretty far off the diagonal
# My first suspicion was that the transformation was wrong, but the ggcyto plots
# below showed that the data was transformed (note data ranges)
# But I noticed that the plots using the flowJo data and the fcs files looked different.
# In particular, my data had more data "outliers" (negative, positive) values.
# So I assumed that this was either a problem of the transformation or the fact that I used 
# flowSet - gateSet functions to create the gating set objects. I checked transformations
# and these were consistent across files/batches. I also tested by rerunning with
# cyto_setup and still got weird outliers.
# In the end, I realized that the problem was the step where I transformed the 
# raw fcs files! Initially (for the hierarchical gating) I was reading the fcs files
# with default parameters. This gave a lot of warnings about outliers. The console 
# print mentioned "truncate_max_range" can be set to False. Which I did. Apparently, 
# this must have messed with the projection during transformation! I regenerated
# all the transformed fcs files using truncate_max_range = True and got perfect 
# results for the heirarchical gating.
# However, the all parameter gating was still off! Turns out, I needed to import
# transformations specifically for each batch!
merged_pop_counts$problems = abs((merged_pop_counts$count_amber - merged_pop_counts$count_R)) > 1000

problems = dplyr::filter(merged_pop_counts, problems, population == "/Live_Stringent/Barcode/IgG by CD19")
unique(problems$sample)
unique(problems$population)


print(problems[1, ])

batch_ = 12
group_ = "enriched"
# group_ = "pre"

gate = "IgG by CD19"
subset = "/Live_Stringent/Barcode"

thisGate = gates[[group_]][[batch_]][[23]]
print(thisGate)

p <- ggcyto(gs[[group_]][[batch_]], aes(x = "FJComp-R730-A", y = "FJComp-R780-A"), subset = subset)
p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red")


batch_ = 19
group_ = "enriched"
# group_ = "pre"

gate = "IgG by CD19"
subset = "/Live_Stringent/Barcode"

thisGate = gates[[group_]][[batch_]][[23]]
print(thisGate)

p <- ggcyto(gs[[group_]][[batch_]][[1]], aes(x = `FJComp-R730-A`, y = `FJComp-R780-A`), subset = subset)
p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red") + ggcyto_par_set(limits = list(x = c(-750,300)))


p <- ggcyto(gs_flowJo[[14]], aes(x = `FJComp-R730-A`, y = `FJComp-R780-A`), subset = subset)
p = p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red") +  ggcyto_par_set(limits = list(x = c(-750,300)))
print(p)

# looking at this, it seems at least as if the transformations are good?

fcs_data <- read.FCS(design$fcs_file[14])
p <- ggcyto(fcs_data, aes(x = "FJComp-R730-A", y = "FJComp-R780-A"), subset = subset)
p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red") + xlim(c(-750, 300))

design$transformed_fcs[14]
fcs_data <- read.FCS(design$transformed_fcs[14])
p <- ggcyto(fcs_data, aes(x = "FJComp-R730-A", y = "FJComp-R780-A"), subset = subset)
p + geom_hex(bins = 64) + scale_fill_viridis_c() + geom_gate(thisGate, col = "red")

trans19 <- gh_get_transformations(gs_flowJo[[1]])
transList_wsp19 <- transformList(from = names(trans19), trans19)


