file.edit("~/Khor_covidvax_response_IMPACD/R/cytof_analysis_RG_2025_05.R")
list.dirs("results_RG_2025_05/CyTOF", recursive = TRUE)

completed_files <- list.files("results_RG_2025_05/Flow/DS vs TC/level1", pattern = "_level1.xlsx$", full.names = FALSE)
completed <- gsub("_level1.xlsx$", "", completed_files)
completed

all_files <- list.files("data/counts/flow", pattern = ".Rdata", full.names = FALSE)
all_bases <- tools::file_path_sans_ext(all_files)

to_do <- setdiff(all_bases, completed)
to_do
to_do <- setdiff(to_do, "supervised_signatures")
to_do

###resume analysis where it left off for flow data 2025 06 02 ####
# Check what's already completed:
completed_files <- list.files("results_RG_2025_05/Flow/DS vs TC", 
                              pattern = "_level1.xlsx$", recursive = TRUE, full.names = FALSE)

# Extract the unique subsets from completed files:
completed_subsets <- unique(gsub("_.*$", "", basename(completed_files)))
completed_subsets

# All available data files, explicitly excluding Bcells_non-PB.Rdata:
all_files <- list.files("data/counts/flow", pattern = "\\.Rdata$", full.names = FALSE)
all_bases <- tools::file_path_sans_ext(all_files)
all_bases <- setdiff(all_bases, "Bcells_non-PB") # explicitly exclude this subset

# Identify subsets that still need to run:
to_do <- setdiff(all_bases, completed_subsets)
to_do<-c("non-TFH_Th2", "non-TFH", "TFH_Th1_17","TFH_Th1", "TFH_Th17",     
"TFH_Th2","TFH") 
# check the subsets explicitly:
to_do

###### 06 June 2025 ####

antigen_T1_DS_CD39 <- plot_data %>%
  filter(
    compartment == "antigen_specific",
    timePoint == "T1",
    studyGroup == "DS",
    terminalNode == "CD39+"
  )

# View results
view(antigen_T1_DS_CD39)

# Count the number of unique sample names
n_unique_samples <- antigen_T1_DS_CD39 %>%
  distinct(sampleName) %>%
  nrow()

cat("Number of unique samples for antigen_specific, T1, DS, CD39:", n_unique_samples, "\n")

# Verify for duplicated sample names
dup_samples <- antigen_T1_DS_CD39 %>%
  count(sampleName) %>%
  filter(n > 1)

view(dup_samples)

#### troubleshooting mismatch in labeling or identifiers ####
# Check terminalNode spellings and compartment types
# unique(plot_data$terminalNode)
# unique(plot_data$compartment)
# unique(plot_data$timePoint)

#### problem: 103 unique samples being plotted for antigen_specific, T1, DS, CD39+; should be only ~33
# Check duplication caused by design merge
plot_check <- as.data.frame(pctParent) %>%
  mutate(subset = rownames(pctParent)) %>%
  pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
  left_join(design %>% select(sampleName, studyGroup, timePoint), by = "sampleName")

# Check if design join creates duplicates
duplicated_design <- plot_check %>%
  group_by(subset, sampleName) %>%
  filter(n() > 1)

cat("Duplicated rows due to design merge:", nrow(duplicated_design), "\n")

#### matrices$nodes duplication?

nodes_duplication <- matrices$nodes %>% count(subset) %>% filter(n > 1)
view(nodes_duplication) #subset NA = 13

#### remove NA subsets before joining

nodes_fixed <- matrices$nodes %>%
  filter(!is.na(subset)) %>% 
  distinct(subset, terminalNode = terminal_node, compartment)

# Corrected merge without NA duplication:
plot_data <- as.data.frame(pctParent) %>%
  mutate(subset = rownames(pctParent)) %>%
  pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
  left_join(design %>% distinct(sampleName, studyGroup, timePoint), by = "sampleName") %>%
  left_join(nodes_fixed, by = "subset") %>%
  filter(subset %in% level1_combined$subset)

# Verify unique counts again:
antigen_T1_DS_CD39 <- plot_data %>%
  filter(compartment == "antigen_specific",
         timePoint == "T1",
         studyGroup == "DS",
         terminalNode == "CD39+")

cat("Corrected unique samples:", antigen_T1_DS_CD39 %>% distinct(sampleName) %>% nrow())

### smoking out other hidden duplication issue
duplicates_check <- plot_data %>%
  filter(compartment == "antigen_specific", terminalNode == "CD39+", studyGroup == "DS") %>%
  count(sampleName, timePoint) %>%
  group_by(sampleName) %>%
  summarize(n_timePoints = n()) %>%
  filter(n_timePoints > 1)

view(duplicates_check)
cat("Samples with multiple timePoint entries:", nrow(duplicates_check), "\n")

plot_data %>%
  filter(terminalNode == "CD39+", compartment == "antigen_specific") %>%
  distinct(subset) %>%
  view()

cd39_subsets <- plot_data %>%
  filter(terminalNode == "CD39+", compartment == "antigen_specific") %>%
  distinct(subset) %>% pull(subset)

length(cd39_subsets)  # How many subsets correspond to CD39+?

# Confirm in pctParent directly
pctParent_cd39 <- pctParent[rownames(pctParent) %in% cd39_subsets, ]

dim(pctParent_cd39)  # Rows (subsets) x columns (samples)

design %>%
  filter(sampleName %in% colnames(pctParent_cd39), studyGroup == "DS", timePoint == "T1") %>%
  nrow()

matrices$nodes %>%
  filter(subset %in% cd39_subsets) %>%
  view()

colnames(pctParent) %>% view()

length(unique(colnames(pctParent))) # should be ~66 if properly structured
design %>% distinct(sampleName) %>% nrow() # should match the above

head(colnames(pctParent))
head(design$sampleName)

# Samples present in both datasets
intersect_samples <- intersect(colnames(pctParent), design$sampleName)
length(intersect_samples)

# Samples present in pctParent but not in design
setdiff_p2d <- setdiff(colnames(pctParent), design$sampleName)
length(setdiff_p2d)

# Samples present in design but not in pctParent
setdiff_d2p <- setdiff(design$sampleName, colnames(pctParent))
length(setdiff_d2p)

plot_data <- as.data.frame(pctParent) %>%
  mutate(subset = rownames(pctParent)) %>%
  pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
  mutate(conditionCode = str_extract(sampleName, "_[A-Z]{2}_"),
         conditionCode = str_replace_all(conditionCode, "_", ""),
         conditionLong = case_when(
           conditionCode == "DM" ~ "DMSO",
           conditionCode == "SP" ~ "spike",
           conditionCode == "MN" ~ "MN",
           conditionCode == "CE" ~ "CEFX",
           TRUE ~ NA_character_
         )) %>%
  filter(!is.na(conditionLong))

# Join clearly to avoid duplicates
plot_data <- plot_data %>%
  left_join(design %>% distinct(sampleName, conditionLong, timePoint, studyGroup),
            by = c("sampleName", "conditionLong")) %>%
  filter(!is.na(studyGroup)) %>%  # Removes unmatched rows 
  left_join(matrices$nodes %>% distinct(subset, terminalNode = terminal_node, compartment), by = "subset") %>%
  filter(subset %in% level1_combined$subset)

antigen_T1_DS_CD39 <- plot_data %>%
  filter(compartment == "antigen_specific",
         timePoint == "T1",
         conditionLong == "spike",
         studyGroup == "DS",
         terminalNode == "CD39+")

cat("Corrected number of unique samples:", antigen_T1_DS_CD39 %>% distinct(sampleName) %>% nrow())

matrices$nodes %>%
  filter(terminal_node %in% c("CRTH2+", "CXCR3+", "HLAdr+")) %>%
  distinct(subset, terminal_node, compartment) %>%
  view()

level1_combined %>%
  filter(grepl("CRTH2\\+|CXCR3\\+|HLAdr\\+", subset)) %>%
  distinct(subset, compartment, timePoint) %>%
  view()

pctParent %>%
  as.data.frame() %>%
  mutate(subset = rownames(.)) %>%
  filter(grepl("CRTH2\\+|CXCR3\\+|HLAdr\\+", subset)) %>%
  left_join(matrices$nodes, by = "subset") %>%
  distinct(subset, compartment, terminal_node) %>%
  view()

# Extra subsets  handled separately
extra_subsets <- matrices$nodes %>%
  filter(compartment == "antigen_specific",
         terminal_node %in% c("CRTH2+", "CXCR3+", "HLAdr+")) %>%
  pull(subset)

# Data for level1_combined subsets filtered
main_plot_data <- as.data.frame(pctParent) %>%
  mutate(subset = rownames(pctParent)) %>%
  pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
  mutate(conditionCode = str_extract(sampleName, "_[A-Z]{2}_"),
         conditionCode = str_replace_all(conditionCode, "_", ""),
         conditionLong = case_when(
           conditionCode == "DM" ~ "DMSO",
           conditionCode == "SP" ~ "spike",
           conditionCode == "MN" ~ "MN",
           conditionCode == "CE" ~ "CEFX",
           TRUE ~ NA_character_
         )) %>%
  filter(conditionLong == "spike") %>%
  left_join(design %>% distinct(sampleName, conditionLong, timePoint, studyGroup),
            by = c("sampleName", "conditionLong")) %>%
  filter(!is.na(studyGroup)) %>%
  left_join(matrices$nodes %>% distinct(subset, terminalNode = terminal_node, compartment), by = "subset") %>%
  filter(subset %in% level1_combined$subset)

#filter extra subsets to match spike condition
extra_plot_data <- as.data.frame(pctParent) %>%
  mutate(subset = rownames(pctParent)) %>%
  filter(subset %in% extra_subsets) %>%
  pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
  mutate(conditionCode = str_extract(sampleName, "_[A-Z]{2}_"),
         conditionCode = str_replace_all(conditionCode, "_", ""),
         conditionLong = case_when(
           conditionCode == "DM" ~ "DMSO",
           conditionCode == "SP" ~ "spike",
           conditionCode == "MN" ~ "MN",
           conditionCode == "CE" ~ "CEFX",
           TRUE ~ NA_character_
         )) %>%
  filter(conditionLong == "spike") %>%
  left_join(design %>% distinct(sampleName, conditionLong, timePoint, studyGroup),
            by = c("sampleName", "conditionLong")) %>%
  filter(!is.na(studyGroup)) %>%
  left_join(matrices$nodes %>% distinct(subset, terminalNode = terminal_node, compartment), by = "subset")

# Combine carefully
plot_data <- bind_rows(main_plot_data, extra_plot_data) %>%
  distinct()

### sanity check
plot_data %>%
  filter(compartment == "antigen_specific",
         terminalNode %in% c("CRTH2+", "CXCR3+", "HLAdr+")) %>%
  group_by(terminalNode, studyGroup, timePoint) %>%
  summarize(n = n_distinct(sampleName), .groups = "drop") %>%
  view()


library(dplyr)

# Create a summary linking testIds to timePoints
testid_timepoint_report <- matrices$design %>%
  distinct(testId, timePoint) %>%
  arrange(testId, timePoint)

# Export this report as CSV
write.csv(testid_timepoint_report, 
          file = "/Users/rgomez/Library/CloudStorage/Box-Box/2025/Khor/IMPACD/Test_data/Timepoints/testId_timePoint_report.csv", 
          row.names = FALSE)

message("Report successfully exported: testId_timePoint_report.csv")

library(dplyr)
library(readr)

# Read your downloaded CSV file
downloaded_timepoints <- read_csv("/Users/rgomez/Downloads/timePoints.csv")

# Load previously created report
existing_timepoints <- read_csv("/Users/rgomez/Library/CloudStorage/Box-Box/2025/Khor/IMPACD/Test_data/Timepoints/testId_timePoint_report.csv")

# Compare both files
comparison_report <- full_join(existing_timepoints, downloaded_timepoints, 
                               by = "testId", 
                               suffix = c("_existing", "_downloaded")) %>%
  mutate(match_status = case_when(
    timePoint_existing == timePoint_downloaded ~ "Match",
    TRUE ~ "Mismatch"
  )) %>%
  arrange(testId)

# Export comparison results
write_csv(comparison_report, "/Users/rgomez/Library/CloudStorage/Box-Box/2025/Khor/IMPACD/Test_data/Timepoints/testId_timePoint_comparison_report.csv")

message("Comparison report exported: testId_timePoint_comparison_report.csv")

library(dplyr)

# Define testIds to filter
target_testIds <- c("xpb022389493", "xpb032557600", "xpb157100207", 
                    "xpb345494606", "xpb455943418", "xpb901695955")

# Filter data for the specified testIds
report_data <- matrices$design %>%
  filter(testId %in% target_testIds)

# Export the filtered data
write.csv(report_data, "/Users/rgomez/Library/CloudStorage/Box-Box/2025/Khor/IMPACD/Test_data/Timepoints/testId_specific_report.csv", row.names = FALSE)

target_khorLabId <- c("KhorLab472875")

report_data <- matrices$design %>%
  filter(khorLabId %in% target_khorLabId)
view(report_data)
KhorLab472875

target_ALId<- c("AL044", "AL065", "AL069", "AL149", "AL158")

report_data <- matrices$design %>%
  filter(ALId %in% target_AlId)


target_testIds<- c("xpb178799408",	"xpb157100207","xpb702213497",	"xpb490970240",	"xpb901695955","xpb112514826",	"xpb335205219",	"xpb032557600",
                   "xpb051569516",	"xpb380763256",	"xpb345494606",
                   "xpb159469829",	"xpb220799152",	"xpb022389493")
report_data <- matrices$design %>%
  filter(testId %in% target_testIds)
view(report_data)

# Export the filtered data
write.csv(report_data, "/Users/rgomez/Library/CloudStorage/Box-Box/2025/Khor/IMPACD/Test_data/Timepoints/testId_specific_report_for_5_stragglers.csv", row.names = FALSE)


target_sampleNames<-c("exp_C_CE_B09_AL073",
"exp_A_DM_B09_AL073",
"exp_B_SP_B09_AL073")

report_data <- matrices$design %>%
  filter(sampleName %in% target_sampleNames)
view(report_data)


########### filter for samples within matrices ##### 09 Jun 2025

filtered_data <- matrices$design %>% 
  filter(sampleName == "AL073")
view(filtered_data)

filtered_data <- Bells$design %>% 
  filter(khorLabId == "KhorLab472875")

# Export the filtered data
write.csv(filtered_data, "/Users/rgomez/Khor_covidvax_response_IMPACD/flow_annotation/Bcell_Timepoint_annotation.csv", row.names = FALSE)

view(matrices$design)
library(dplyr)

# the testIds you care about
ids <- c(
  "xpb901695955",
  "xpb032557600",
  "xpb345494606",
  "xpb022389493"
)

# subset the design table
subset_timepoints <- matrices$design %>%
  filter(testId %in% ids) %>%
  select(testId, timePoint)

# view the result
print(subset_timepoints)


# ensure ALId is integer (it already *is*, but this just guarantees it)
idx <- as.integer(design_$ALId)

# drop any indexes outside the matrix bounds
keep_idx <- idx[idx >= 1 & idx <= ncol(pctParent)]
if (length(keep_idx) < length(idx)) {
  warning(
    "Dropped ", length(idx) - length(keep_idx),
    " ALId positions outside 1:", ncol(pctParent)
  )
}

pctParent_    <- pctParent[nodes_$subset,   keep_idx, drop = FALSE]
popCounts_    <- popCounts[nodes_$subset,   keep_idx, drop = FALSE]
parentCounts_ <- parentCounts[nodes_$subset, keep_idx, drop = FALSE]
# nodes_$subset are the subset names you’re trying to model
node_subsets <- nodes_$subset

# calculate per‐subset metrics
med_df <- data.frame(
  subset       = node_subsets,
  median_count = apply(popCounts_[node_subsets, , drop=FALSE], 1, median),
  uniq_pct     = sapply(node_subsets, function(s) length(unique(pctParent_[s, ])))
)

# Show how many meet your criteria
table(med_df$median_count >= medianCellCutoff)
table(med_df$uniq_pct > 1)

design_$ALId
# What ALIds does your design think you have?
print(head(design_$ALId))  
# What columns does your pctParent matrix really have?
print(head(colnames(pctParent)))
