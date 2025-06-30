library(dplyr)
### within the flow Rdata objects, metadata is missing for 4 DS donors
### here i am filtering for those donors so that i can add down syndrome and T3 
### annotation manually for these samples to be pulled into the modifier analysis

# Define file path and directory
output_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/flow_annotation"
output_file <- file.path(output_dir, "filtered_design.csv")

# Create directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Filter data
filtered_data <- CD45RO_flow$design %>%
  filter(is.na(longitudinalDrawDescription))

# Export CSV
write.csv(filtered_data, output_file, row.names = FALSE)


# Define output directory and file
output_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/flow_annotation"
output_file <- file.path(output_dir, "filtered_testId_xpb178799408.csv")

# Ensure the output directory exists
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Filter data where testId matches "xpb178799408"
filtered_data <- CD45RO_flow$design %>%
  filter(testId == "xpb178799408")

# Export CSV
write.csv(filtered_data, output_file, row.names = FALSE)

# Define output directory and file
output_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/flow_annotation"
output_file <- file.path(output_dir, "longitudinalDrawDescription_levels.csv")

# Ensure output directory exists
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Extract and export level names of 'longitudinalDrawDescription'
level_names <- CD45RO_flow$design %>%
  filter(!is.na(longitudinalDrawDescription)) %>%
  pull(longitudinalDrawDescription) %>%
  unique()

# Export as CSV
write.csv(data.frame(level_names), output_file, row.names = FALSE)

# Load data
load("/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata")

# Check object names in workspace
ls()

####flow data annotation code fix checks #### RG May 2025 30
library(dplyr)

# Load your data
load("/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/CD4RO+.Rdata")

# First Annotation Fix: Add missing metadata (now including patientType)
metadata_fix <- read.csv("/Users/rgomez/Khor_covidvax_response_IMPACD/flow_annotation/DS_with_annotation_flow.csv", 
                         stringsAsFactors = FALSE)

# Filter metadata_fix for required testIds
required_testIds <- c("xpb022389493", "xpb345494606", "xpb157100207", "xpb032557600", "xpb901695955")

# Update missing metadata (ageAtDraw, sex, longitudinalDrawDescription, patientType)
CD45RO_flow$design <- CD45RO_flow$design %>%
  left_join(metadata_fix %>% 
              filter(testId %in% required_testIds) %>% 
              select(testId, ageAtDraw, sex, longitudinalDrawDescription, patientType),
            by = "testId") %>%
  mutate(ageAtDraw = coalesce(ageAtDraw.x, ageAtDraw.y),
         sex = coalesce(sex.x, sex.y),
         longitudinalDrawDescription = coalesce(longitudinalDrawDescription.x, longitudinalDrawDescription.y),
         patientType = coalesce(patientType.x, patientType.y)) %>%
  select(-ends_with(".x"), -ends_with(".y"))

# Validate first annotation fix (now includes patientType)
cat("\nFirst Annotation Validation - updated metadata:\n")
CD45RO_flow$design %>% 
  filter(testId %in% required_testIds) %>% 
  select(testId, ageAtDraw, sex, longitudinalDrawDescription, patientType) %>% 
  print()

# Second Annotation Fix: Convert longitudinalDrawDescription to Timepoint
timepoint_key <- read.csv("/Users/rgomez/Khor_covidvax_response_IMPACD/flow_annotation/longitudinalDrawDescription_Timepoint_key.csv", 
                          stringsAsFactors = FALSE)

CD45RO_flow$design <- CD45RO_flow$design %>%
  left_join(timepoint_key, by = "longitudinalDrawDescription") %>%
  mutate(longitudinalDrawDescription = Timepoint) %>%
  select(-Timepoint)

# Validate second annotation fix
cat("\nSecond Annotation Validation - longitudinalDrawDescription updated to Timepoint:\n")
CD45RO_flow$design %>% 
  select(testId, longitudinalDrawDescription) %>% 
  distinct() %>% 
  print()

####### 2025 may 30; 13:56, metadata annoation for 5x testIds and timepoint annoation fix for all samples
####### validated. next: add the directories and filters

design <- matrices$design %>%
  filter(sampleName %in% colnames(pctParent))

# Identify duplicates
duplicate_samples <- matrices$design %>%
  group_by(sampleName) %>%
  filter(n() > 1) %>%
  arrange(sampleName)

# Export as CSV
write.csv(duplicate_samples, file = "duplicated_sample_names.csv", row.names = FALSE)

# Quick printout
head(duplicate_samples)

matrices$design <- matrices$design[!duplicated(matrices$design$sampleName), ]
any(duplicated(matrices$design$sampleName))

print(dim(matrices$pctParent))
print(dim(matrices$popCounts))
print(dim(weights))
print(subset_)


load("data/counts/flow/Bcells_non-PB.Rdata")
colnames(matrices$design)

# Subset rows that start with "antigen_specific/"
antigen_specific_rows <- matrices$pctParent[grepl("^antigen_specific/", rownames(matrices$pctParent)), ]

# View the subsetted data
View(antigen_specific_rows)

# Subset rows that start with "antigen_specific/"
antigen_specific_rows <- matrices$pctParent[grepl("^global/", rownames(matrices$pctParent)), ]

# View the subsetted data
View(antigen_specific_rows)

# Subset rows NOT starting with "global/" or "antigen_specific/"
other_rows <- matrices$pctParent[!grepl("^(global/|antigen_specific/)", rownames(matrices$pctParent)), ]

# View the subsetted data
View(other_rows)
