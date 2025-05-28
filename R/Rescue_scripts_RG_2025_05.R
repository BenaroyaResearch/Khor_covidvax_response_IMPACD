file.edit("~/Khor_covidvax_response_IMPACD/R/cytof_analysis_RG_2025_05.R")
list.dirs("results_RG_2025_05/CyTOF", recursive = TRUE)

completed_files <- list.files("results_RG_2025_05/CyTOF/DS vs TC/level1", pattern = "_level1.xlsx$", full.names = FALSE)
completed <- gsub("_level1.xlsx$", "", completed_files)
completed

all_files <- list.files("data/counts", pattern = ".Rdata", full.names = FALSE)
all_bases <- tools::file_path_sans_ext(all_files)

to_do <- setdiff(all_bases, completed)
to_do
to_do <- setdiff(to_do, "supervised_signatures")
to_do
