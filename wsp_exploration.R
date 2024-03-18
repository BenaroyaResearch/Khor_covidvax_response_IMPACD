library(flowWorkspace)
library(cytoML)
library(tidyverse)
library(IMPACD)



wsfile = "/nfs/spribitzer/projects/Khor_covidvax_response/data/B cell panel/B cell_hierarchical gating/2024-03-07_HierarchicalGating_B cells_IC01-19_D1.wsp"

ws = open_flowjo_xml(wsfile)

summary(ws)
gs_flowJo = flowjo_to_gatingset(ws, 
                                skip_faulty_gate = TRUE, 
                                path = c("/nfs/spribitzer/projects/Khor_covidvax_response/data/all_bcell_fcs/"))

plot(gs_flowJo)

wsfile = "/nfs/spribitzer/projects/Khor_covidvax_response/data/B cell panel/B cell_all parameter gating/2024-03-12 D1/2024-03-12_B cell_ALL parameters_D1.wsp"
# 
ws = open_flowjo_xml(wsfile)

# summary(ws)
gs_flowJo = flowjo_to_gatingset(ws,
                                skip_faulty_gate = TRUE,
                                # path = "/nfs/spribitzer/projects/Khor_covidvax_response/data/B cell panel/B panel_IC01-19_FCS files_exported de-barcoded/Enriched Sample"
                                path = "/nfs/spribitzer/projects/Khor_covidvax_response/data/B cell panel/B panel_IC01-19_FCS files_exported de-barcoded/Pre Enrichment Sample"
                                )
# 
plot(gs_flowJo)

save(ws, file = "workspace.RData")

trans <- gh_get_transformations(gs_flowJo[[1]])
transList_wsp <- transformList(from = names(trans), trans)

nodelist = gs_get_pop_paths(gs_flowJo, path = 1)


for (node_ in nodelist) {
  
}

gate_ = gs_pop_get_gate(gs_flowJo, nodelist[9])[[1]]

gates = list()


for (i in 2:length(nodelist)) {
  gates[[i]] = gs_pop_get_gate(gs_flowJo, nodelist[i])[[1]]
}


fcs_files = list.files("data/all_bcell_fcs/", pattern = ".fcs$", full.names = TRUE)
design = data.frame(fcs_file = fcs_files)

design$sample_name = basename(design$fcs_file)

design$enriched = str_detect(design$sample_name, "ENRICHED")
design$control = str_detect(design$sample_name, "IC")


designPre = dplyr::filter(design, !enriched, control)

design

gs = cyto_setup(file.path("data/all_bcell_fcs/"), details = FALSE, markers = FALSE)

parent_node = "root"
for (i in 2:5) {
  gs_pop_add(gs, gates[[i]], parent = parent_node)
  parent_node = paste(parent_node, gates[[i]]@filterId, sep = "/")
}

pop_counts = gs_pop_get_count_fast(gs, format = "long")


