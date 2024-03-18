library(flowWorkspace)
library(CytoML)
library(tidyverse)
library(IMPACD)

fcs_directory = "fcs_files"

# Explore the hierarchical gating results first
wsfile = file.path(fcs_directory, "B cell panel/B cell_hierarchical gating/2024-03-07_HierarchicalGating_B cells_IC01-19_D1.wsp")
ws = open_flowjo_xml(wsfile)

wsfile = "/nfs/spribitzer/projects/Khor_covidvax_response/data/B cell panel/B cell_all parameter gating/2024-03-12 D1/2024-03-12_B cell_ALL parameters_D1.wsp"


summary(ws)

gs_flowJo = flowjo_to_gatingset(ws, 
                                skip_faulty_gate = TRUE, 
                                path = file.path(fcs_directory, "all_bcell_fcs"))

plot(gs_flowJo)


nodelist = gs_get_pop_paths(gs_flowJo, path = 1)
print(nodelist)

# load transformations
trans <- gh_get_transformations(gs_flowJo[[1]])
transList_wsp <- transformList(from = names(trans), trans)




# create design matrix
fcs_files = list.files(file.path(fcs_directory, "all_bcell_fcs"), pattern = ".fcs$", full.names = TRUE)
design = data.frame(fcs_file = fcs_files)

design$sample = basename(design$fcs_file)
design$sample_name = gsub(".fcs", "", design$sample)

design$enriched = str_detect(design$sample_name, "ENRICHED")
design$control = str_detect(design$sample_name, "IC")

fcs_transformed_directory = file.path(fcs_directory, "transformed_flow_data")

design$transformed_fcs = "preEnriched"
design$transformed_fcs[design$enriched] = "enriched"

design$transformed_fcs = file.path(fcs_transformed_directory, design$transformed_fcs, design$sample)

# The first time I analyze this data set, I am actually loading and transforming the data

paths_ = unique(dirname(design$transformed_fcs))
for (path_ in paths_) {
  dir.create(path_, showWarnings = F, recursive = T)
}

for (iRow in 1:nrow(design)) {
  ff = read.FCS(design$fcs_file[iRow], truncate_max_range = FALSE)
  ff_t = flowCore::transform(ff, transList_wsp)
  
  write.FCS(ff_t, file = design$transformed_fcs[iRow])
}


fcs_paths = paths_
names(fcs_paths)[str_detect(fcs_paths, "enriched")] = "enriched"
names(fcs_paths)[str_detect(fcs_paths, "pre")] = "preEnriched"


gates = list()
gs = list()

# Gate for the preEnriched samples
samples = "preEnriched"

idx = 1 # id of the preEnriched sample in the flowJo workspace

gates_ = list()
for (i in 2:length(nodelist)) {
  gates_[[i]] = gs_pop_get_gate(gs_flowJo, nodelist[i])[[idx]]
}

gates[[samples]] = gates_ 


gs[[samples]] = cyto_setup(file.path(fcs_paths[samples]), details = FALSE, markers = FALSE)

parent_node = "root"
for (i in 2:6) {
  gs_pop_add(gs[[samples]], gates[[samples]][[i]], parent = parent_node)
  parent_node = paste(parent_node, gates[[samples]][[i]]@filterId, sep = "/")
}

gs_get_pop_paths(gs[[samples]])

for (i in 7:length(nodelist)) {
  gs_pop_add(gs[[samples]], gates[[samples]][[i]], parent = "/Live_Stringent/Barcode_Stringent/LYM/CD19+ dump-/B cells")
}

recompute(gs[[samples]])

pop_counts = gs_pop_get_count_fast(gs[[samples]], format = "long")

# Gate for the enriches samples
samples = "enriched"

idx = 2 # id of the preEnriched sample in the flowJo workspace

gates_ = list()
for (i in 2:length(nodelist)) {
  gates_[[i]] = gs_pop_get_gate(gs_flowJo, nodelist[i])[[idx]]
}

gates[[samples]] = gates_ 


gs[[samples]] = cyto_setup(file.path(fcs_paths[samples]), details = FALSE, markers = FALSE)

parent_node = "root"
for (i in 2:6) {
  gs_pop_add(gs[[samples]], gates[[samples]][[i]], parent = parent_node)
  parent_node = paste(parent_node, gates[[samples]][[i]]@filterId, sep = "/")
}

gs_get_pop_paths(gs[[samples]])

for (i in 7:length(nodelist)) {
  gs_pop_add(gs[[samples]], gates[[samples]][[i]], parent = "/Live_Stringent/Barcode_Stringent/LYM/CD19+ dump-/B cells")
}

recompute(gs[[samples]])

pop_counts = rbind(pop_counts, gs_pop_get_count_fast(gs[[samples]], format = "long"))

save(pop_counts, file = "data/pop_counts_hierarchical_gating.Rdata")

