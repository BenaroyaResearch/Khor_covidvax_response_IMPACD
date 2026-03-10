# 
# 
# ##### 2nd try of level 1 box plots Rebecca to compare w Stephan's data 06 Jun 2025 ######
# 
# #####                     ######
# 
# library(openxlsx)
# library(dplyr)
# library(tidyr)
# library(ggplot2)
# # load spike data for both compartments and all time points ####
# global_T1 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/global_T1_spike/level1/CD4RO+_global_T1_spike_level1.xlsx")
# global_T2 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/global_T2_spike/level1/CD4RO+_global_T2_spike_level1.xlsx")
# global_T3 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/global_T3_spike/level1/CD4RO+_global_T3_spike_level1.xlsx")
# 
# antigen_T1 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/antigen_specific_T1_spike/level1/CD4RO+_antigen_specific_T1_spike_level1.xlsx")
# antigen_T2 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/antigen_specific_T2_spike/level1/CD4RO+_antigen_specific_T2_spike_level1.xlsx")
# antigen_T3 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/antigen_specific_T3_spike/level1/CD4RO+_antigen_specific_T3_spike_level1.xlsx")
# load("data/counts/flow/CD4RO+.Rdata")
# pctParent <- matrices$pctParent
# design <- matrices$design
# # Combine level1 data into one dataframe with clear identifiers
# level1_global <- bind_rows(
#   mutate(global_T1, compartment = "global", timePoint = "T1"),
#   mutate(global_T2, compartment = "global", timePoint = "T2"),
#   mutate(global_T3, compartment = "global", timePoint = "T3")
# )
# 
# level1_antigen <- bind_rows(
#   mutate(antigen_T1, compartment = "antigen_specific", timePoint = "T1"),
#   mutate(antigen_T2, compartment = "antigen_specific", timePoint = "T2"),
#   mutate(antigen_T3, compartment = "antigen_specific", timePoint = "T3")
# )
# 
# # level1_combined <- bind_rows(level1_global, level1_antigen) %>%
# #   select(subset, compartment, timePoint, p.value, fdr)
# # Ensure studyGroup is properly defined based on patientType
# design <- design %>%
#   mutate(studyGroup = ifelse(patientType == "Control", "TC", "DS"))
# 
# plot_data <- as.data.frame(pctParent) %>%
#   mutate(subset = rownames(pctParent)) %>%
#   pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
#   mutate(conditionCode = str_extract(sampleName, "_[A-Z]{2}_"),
#          conditionCode = str_replace_all(conditionCode, "_", ""),
#          conditionLong = case_when(
#            conditionCode == "DM" ~ "DMSO",
#            conditionCode == "SP" ~ "spike",
#            conditionCode == "MN" ~ "MN",
#            conditionCode == "CE" ~ "CEFX",
#            TRUE ~ NA_character_
#          )) %>%
#   filter(!is.na(conditionLong))
# 
# # Join clearly to avoid duplicates
# plot_data <- plot_data %>%
#   left_join(design %>% distinct(sampleName, conditionLong, timePoint, studyGroup),
#             by = c("sampleName", "conditionLong")) %>%
#   filter(!is.na(studyGroup)) %>%  # Removes unmatched rows 
#   left_join(matrices$nodes %>% distinct(subset, terminalNode = terminal_node, compartment), by = "subset") %>%
#   filter(subset %in% level1_combined$subset)
# #### sanity-check ###
# plot_data %>%
#   filter(compartment == "antigen_specific",
#          timePoint == "T1",
#          conditionLong == "spike",
#          studyGroup == "DS",
#          terminalNode == "CD39+") %>%
#   distinct(sampleName) %>%
#   nrow()
# 
# view(plot_data)
# 
# plot_data <- plot_data %>%
#   filter(conditionLong == "spike",
#          subset %in% level1_combined$subset) %>%
#   left_join(level1_combined, by = c("subset", "compartment", "timePoint")) %>%
#   mutate(significance = case_when(
#     fdr < 0.005 ~ "**",
#     fdr < 0.05  ~ "*",
#     TRUE ~ ""
#   ))
# 
# # Verify and summarize correctly
# label_data <- plot_data %>%
#   group_by(compartment, terminalNode, timePoint) %>%
#   summarize(significance = first(significance), y_max = max(pctParent, na.rm = TRUE), .groups = "drop") %>%
#   mutate(y_position = y_max + 5)
# 
# view(plot_data)
# 
# # Factor order for compartments and study groups
# plot_data$compartment <- factor(plot_data$compartment, levels = c("global", "antigen_specific"))
# plot_data$studyGroup <- factor(plot_data$studyGroup, levels = c("TC", "DS"))
# 
# 
# # Plot with corrected data
# final_plot <- ggplot(plot_data, aes(x = timePoint, y = pctParent, fill = studyGroup)) +
#   geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.6, outlier.shape = NA) +
#   geom_jitter(position = position_jitterdodge(jitter.width = 0.2), 
#               size = 1.5, alpha = 0.7, stroke = 0.2, shape = 21, color = "black") +
#   facet_grid(terminalNode ~ compartment, scales = "free_y") +
#   scale_fill_manual(values = c("TC" = "black", "DS" = "#E6847D")) +
#   theme_bw() +
#   labs(
#     y = "Percent parent", x = "Time Point",
#     fill = "Study Group"
#   ) +
#   geom_text(
#     data = label_data,
#     aes(x = timePoint, y = y_position, label = significance),
#     inherit.aes = FALSE, size = 5, vjust = 0.5, show.legend = FALSE
#   )
# 
# 
# final_plot
# # Save corrected plot
# ggsave(filename = file.path(plotsDir, "custom_plots_RG_2025_06/flow/spike_level1_summary_plot_corrected.png"),
#        plot = final_plot,
#        width = 7, height = 30, dpi = 300)
# 
# # Export
# ggsave(plot_data, 
#           file.path(output_dir, "stats/Frequencies_merged_with_studyGroup.csv"), 
#           row.names = FALSE)
# # Verify number of events
# events_n <- plot_data %>%
#   group_by(compartment, terminalNode, timePoint) %>%
#   summarize(n = n(), .groups = "drop")
# 
# print(events_n)
# 
# #---------------------------------------------------------------------------------------
# #---------------------------------------------------------------------------------------
# 
# ############### attempt 3 ######## same day ############# adding crth2, cxcr3, hladr back in
# library(openxlsx)
# library(dplyr)
# library(tidyr)
# library(ggplot2)
# library(stringr)
# 
# # Load spike data for both compartments and all time points
# global_T1 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/global_T1_spike/level1/CD4RO+_global_T1_spike_level1.xlsx")
# global_T2 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/global_T2_spike/level1/CD4RO+_global_T2_spike_level1.xlsx")
# global_T3 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/global_T3_spike/level1/CD4RO+_global_T3_spike_level1.xlsx")
# 
# antigen_T1 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/antigen_specific_T1_spike/level1/CD4RO+_antigen_specific_T1_spike_level1.xlsx")
# antigen_T2 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/antigen_specific_T2_spike/level1/CD4RO+_antigen_specific_T2_spike_level1.xlsx")
# antigen_T3 <- read.xlsx("results_RG_2025_05/Flow/DS vs TC/CD4RO+/antigen_specific_T3_spike/level1/CD4RO+_antigen_specific_T3_spike_level1.xlsx")
# 
# load("data/counts/flow/CD4RO+.Rdata")
# pctParent <- matrices$pctParent
# design <- matrices$design %>%
#   mutate(studyGroup = ifelse(patientType == "Control", "TC", "DS"))
# 
# level1_global <- bind_rows(
#   mutate(global_T1, compartment = "global", timePoint = "T1"),
#   mutate(global_T2, compartment = "global", timePoint = "T2"),
#   mutate(global_T3, compartment = "global", timePoint = "T3")
# )
# 
# level1_antigen <- bind_rows(
#   mutate(antigen_T1, compartment = "antigen_specific", timePoint = "T1"),
#   mutate(antigen_T2, compartment = "antigen_specific", timePoint = "T2"),
#   mutate(antigen_T3, compartment = "antigen_specific", timePoint = "T3")
# )
# 
# level1_combined <- bind_rows(level1_global, level1_antigen) %>%
#   select(subset, compartment, timePoint, p.value, fdr)
# 
# # Extra subsets  handled separately
# extra_subsets <- matrices$nodes %>%
#   filter(subset %in% c("CD4RO+/antigen_specific/CRTH2+", 
#                        "CD4RO+/antigen_specific/CXCR3+", 
#                        "CD4RO+/antigen_specific/HLAdr+")) %>%
#   pull(subset)
# 
# # Data for level1_combined subsets filtered
# main_plot_data <- as.data.frame(pctParent) %>%
#   mutate(subset = rownames(pctParent)) %>%
#   pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
#   mutate(conditionCode = str_extract(sampleName, "_[A-Z]{2}_"),
#          conditionCode = str_replace_all(conditionCode, "_", ""),
#          conditionLong = case_when(
#            conditionCode == "DM" ~ "DMSO",
#            conditionCode == "SP" ~ "spike",
#            conditionCode == "MN" ~ "MN",
#            conditionCode == "CE" ~ "CEFX",
#            TRUE ~ NA_character_
#          )) %>%
#   filter(conditionLong == "spike") %>%
#   left_join(design %>% distinct(sampleName, conditionLong, timePoint, studyGroup),
#             by = c("sampleName", "conditionLong")) %>%
#   filter(!is.na(studyGroup)) %>%
#   left_join(matrices$nodes %>% distinct(subset, terminalNode = terminal_node, compartment), by = "subset") %>%
#   filter(subset %in% level1_combined$subset)
# 
# #filter extra subsets to match spike condition
# extra_plot_data <- as.data.frame(pctParent) %>%
#   mutate(subset = rownames(pctParent)) %>%
#   filter(subset %in% extra_subsets) %>%
#   pivot_longer(cols = -subset, names_to = "sampleName", values_to = "pctParent") %>%
#   mutate(conditionCode = str_extract(sampleName, "_[A-Z]{2}_"),
#          conditionCode = str_replace_all(conditionCode, "_", ""),
#          conditionLong = case_when(
#            conditionCode == "DM" ~ "DMSO",
#            conditionCode == "SP" ~ "spike",
#            conditionCode == "MN" ~ "MN",
#            conditionCode == "CE" ~ "CEFX",
#            TRUE ~ NA_character_
#          )) %>%
#   filter(conditionLong == "spike") %>%
#   left_join(design %>% distinct(sampleName, conditionLong, timePoint, studyGroup),
#             by = c("sampleName", "conditionLong")) %>%
#   filter(!is.na(studyGroup)) %>%
#   left_join(matrices$nodes %>% distinct(subset, terminalNode = terminal_node, compartment), by = "subset")
# 
# # Combine carefully
# plot_data <- bind_rows(main_plot_data, extra_plot_data) %>%
#   distinct()
# 
# plot_data <- plot_data %>%
#   left_join(level1_combined, by = c("subset", "compartment", "timePoint")) %>%
#   mutate(significance = case_when(
#     fdr < 0.005 ~ "**",
#     fdr < 0.05  ~ "*",
#     TRUE ~ ""
#   )) %>%
#   distinct(subset, compartment, timePoint, sampleName, studyGroup, pctParent, .keep_all = TRUE)
# 
# missing_from_level1 <- extra_subsets
# missing_from_level1
# 
# ### san ity check
# 
# plot_data %>%
#   filter(compartment == "antigen_specific",
#          terminalNode %in% c("CRTH2+", "CXCR3+", "HLAdr+")) %>%
#   group_by(terminalNode, studyGroup, timePoint) %>%
#   summarize(n = n_distinct(sampleName), .groups = "drop") %>%
#   view()
# label_data <- plot_data %>%
#   group_by(compartment, terminalNode, timePoint) %>%
#   summarize(
#     significance = first(significance), 
#     y_max = max(pctParent, na.rm = TRUE), 
#     .groups = "drop"
#   ) %>%
#   mutate(y_position = y_max + (0.1 * (y_max)))  # proportional padding
# 
# 
# ### san ity check
# 
# plot_data %>%
#   filter(compartment == "antigen_specific",
#          terminalNode %in% c("CRTH2+", "CXCR3+", "HLAdr+")) %>%
#   group_by(terminalNode, studyGroup, timePoint) %>%
#   summarize(n = n_distinct(sampleName), .groups = "drop") %>%
#   view()
# 
# #levels(plot_data$compartment)
# 
# plot_data$compartment <- factor(plot_data$compartment, levels = c("global", "antigen_specific"))
# plot_data$studyGroup <- factor(plot_data$studyGroup, levels = c("TC", "DS"))
# 
# final_plot <- ggplot(plot_data, aes(x = timePoint, y = pctParent, fill = studyGroup)) +
#   geom_boxplot(position = position_dodge(width = 0.8), alpha = 0.6, outlier.shape = NA) +
#   geom_jitter(position = position_jitterdodge(jitter.width = 0.2), 
#               size = 1.5, alpha = 0.7, stroke = 0.2, shape = 21, color = "black") +
#   facet_grid(terminalNode ~ factor(compartment, levels = c("global", "antigen_specific")), scales = "free_y") +
#   scale_fill_manual(values = c("TC" = "black", "DS" = "#E6847D")) +
#   theme_bw() +
#   labs(y = "Percent parent", x = "Time Point", fill = "Study Group") +
#   geom_text(
#     data = label_data,
#     aes(x = timePoint, y = y_position, label = significance),
#     inherit.aes = FALSE, size = 5, vjust = 0.5, show.legend = FALSE
#   )
# 
# final_plot
# 
# ggsave(filename = file.path(plotsDir, "custom_plots_RG_2025_06/flow/spike_level1_summary_plot_missing_subsets_added.png"),
#        plot = final_plot,
#        width = 7, height = 30, dpi = 300)
# view(matrices$design)
# 
# 
# #---------------------------------------------------------------------------------------
# #---------------------------------------------------------------------------------------
# 
# ##### log2 fc heatmaps #### 09 Jun 2025
# library(tidyverse)
# library(ComplexHeatmap)
# library(circlize)
# library(readxl)
# 
# # Define base directory
# base_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/Bcells_non-PB"
# 
# timepoints <- c("T1", "T2", "T3")
# subsets <- c("IgG+", "FCRL5+", "TIGIT+", "PD1+", "CD71+", "IgD+", "CXCR5+", "CD38hi+", 
#              "CD73+", "CD95+", "CD86+", "IFNgR+", "CD38+", "CXCR3+", "CCR6+", 
#              "CD11c+", "CD21+", "CD25+", "CD62L+", "CD39+")
# 
# plot_data <- data.frame()
# 
# # Loop through timepoints to load data
# for (tp in timepoints) {
#   path <- file.path(base_dir,
#                     #paste0("antigen-specific_", tp), #Ag-specific
#                     paste0("global_", tp), #global
#                     "level1",
#                    #paste0("Bcells_non-PB_antigen-specific_", tp, "_level1.xlsx")) #Ag-specific
#                     paste0("Bcells_non-PB_global_", tp, "_level1.xlsx")) #global
#   
#   df <- read_excel(path) %>%
#     filter(terminal_node %in% subsets) %>%
#     mutate(TimePoint = tp)
#   
#   plot_data <- bind_rows(plot_data, df)
# }
# 
# # Log2 transform foldChange values
# plot_data <- plot_data %>%
#   mutate(log2FoldChange = log2(foldChange))
# 
# # Pivot data to wide format for heatmap
# heatmap_matrix <- plot_data %>%
#   select(terminal_node, TimePoint, log2FoldChange) %>%
#   pivot_wider(names_from = TimePoint, values_from = log2FoldChange) %>%
#   column_to_rownames("terminal_node") %>%
#   .[subsets, ] %>%
#   as.matrix()
# 
# # Create significance labels
# plot_data <- plot_data %>%
#   mutate(label = case_when(
#     fdr < 0.005 ~ "**",
#     fdr < 0.05 ~ "*",
#     p.value < 0.05 & fdr >= 0.05 ~ "n",
#     TRUE ~ ""
#   ))
# 
# # Prepare significance labels matrix
# label_matrix <- plot_data %>%
#   select(terminal_node, TimePoint, label) %>%
#   pivot_wider(names_from = TimePoint, values_from = label) %>%
#   column_to_rownames("terminal_node") %>%
#   .[subsets, ] %>%
#   as.matrix()
# 
# # Set up color scale centered at 0 (log2 fold-change of 1)
# max_abs_log2fc <- max(abs(heatmap_matrix), na.rm = TRUE)
# col_fun <- colorRamp2(c(-max_abs_log2fc, 0, max_abs_log2fc), c("blue", "white", "red"))
# 
# # Plot & export the heatmap
# pdf("/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/custom_plots_RG_2025_06/flow/Global_Bcells_non-PB_heatmap_log2fc.pdf", width = 5, height = 7)
# draw(
#   Heatmap(
#     heatmap_matrix,
#     name = "Log2 Fold Change",
#     col = col_fun,
#     cluster_rows = FALSE,
#     cluster_columns = FALSE,
#     row_names_side = "left",
#     column_title = "Global B cells non-PB Log2 fc",
#     cell_fun = function(j, i, x, y, width, height, fill) {
#       grid.text(label_matrix[i, j], x, y, gp = gpar(fontsize = 10, fontface = "bold"))
#     }
#   )
# )
# dev.off()
# 
# #---------------------------------------------------------------------------------------
# #---------------------------------------------------------------------------------------
# 
# # Spike-specific and global CD4RO+ log2 FC heatmap  Friday the 13th!!!! June 2025
# 
# library(tidyverse)
# library(ComplexHeatmap)
# library(circlize)
# library(readxl)
# library(dplyr)
# 
# # Base directory for CD4RO+ datasets
# dir_cd4ro <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/CD4RO+"
# 
# timepoints <- c("T1", "T2", "T3")
# subsets <- c(
#   "CXCR3_dim+", "CD39+", "CD127+", "CD16+", "CD69+", "HLAdr+", "OX40+", "CXCR3+",
#   "CD154+", "CD73+", "ICOS+", "CD25+", "CRTH2+", "CD161+", "TIGIT+", "CD38+", "CXCR5+"
# )
# 
# # Read and combine spike-specific data
# plot_data <- map_dfr(timepoints, function(tp) {
#   path <- file.path(
#     dir_cd4ro,
#     paste0("global_", tp, "_spike"),
#     "level1",
#     paste0("CD4RO+_global_", tp, "_spike_level1.xlsx")
#   )
#   read_excel(path) %>%
#     dplyr::filter(terminal_node %in% subsets) %>%
#     mutate(TimePoint = tp)
# })
# 
# #view(plot_data)
# # Log2 transform and label significance
# plot_data <- plot_data %>%
#   mutate(
#     log2FC = log2(foldChange),
#     label = case_when(
#       fdr < 0.005 ~ "**",
#       fdr < 0.05  ~ "*",
#       p.value < 0.05 & fdr >= 0.05 ~ "n",
#       TRUE ~ ""
#     ),
#     terminal_node = factor(terminal_node, levels = subsets)
#   )
# 
# # Build matrices
# heatmap_matrix <- plot_data %>%
#   select(terminal_node, TimePoint, log2FC) %>%
#   pivot_wider(names_from = TimePoint, values_from = log2FC) %>%
#   column_to_rownames("terminal_node") %>%
#   .[subsets, ] %>%
#   as.matrix()
# 
# label_matrix <- plot_data %>%
#   select(terminal_node, TimePoint, label) %>%
#   pivot_wider(names_from = TimePoint, values_from = label) %>%
#   column_to_rownames("terminal_node") %>%
#   .[subsets, ] %>%
#   as.matrix()
# 
# # remove rows named NA, NA.1, NA.2
# to_drop <- grep("^NA", rownames(heatmap_matrix), value = TRUE)
# heatmap_matrix <- heatmap_matrix[!rownames(heatmap_matrix) %in% to_drop, , drop = FALSE]
# label_matrix   <- label_matrix[  !rownames(label_matrix)   %in% to_drop, , drop = FALSE]
# 
# # Color function centered at 0
# max_val <- max(abs(heatmap_matrix), na.rm = TRUE)
# col_fun <- colorRamp2(c(-max_val, 0, max_val), c("blue", "white", "red"))
# 
# library(grid)        # for grid.grabExpr
# library(ggplot2)     # for ggsave
# 
# # 1) build your heatmap object as before, e.g.
# ht <- Heatmap(
#   heatmap_matrix,
#   name             = "Log2 Fold Change",
#   col              = col_fun,
#   cluster_rows     = FALSE,
#   cluster_columns  = FALSE,
#   row_names_side   = "left",
#   column_title     = "CD4RO+ Global Log2 FC",
#   cell_fun         = function(j, i, x, y, width, height, fill) {
#     grid.text(label_matrix[i, j], x, y, gp = gpar(fontsize = 10, fontface = "bold"))
#   }
# )
# ht
# 
# # ht is your Heatmap object (e.g. ht <- Heatmap(...))
# library(grid)
# 
# # 1) Draw once interactively (just to sanity‑check)
# draw(ht, newpage = TRUE)
# 
# # 2) Grab the drawn heatmap as a grob
# ht_grob <- grid.grabExpr(draw(ht, newpage = TRUE))
# 
# # 3) Open a PDF device
# out_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/custom_plots_RG_2025_06/flow/CD4RO_global_heatmap_log2FC.pdf"
# pdf(out_file, width = 5, height = 7)
# 
# # 4) Make sure the page is fresh
# grid.newpage()
# 
# # 5) Draw the grob on the PDF device
# grid.draw(ht_grob)
# 
# # 6) Close the device
# dev.off()
# 
# 
# #---------------------------------------------------------------------------------------
# #---------------------------------------------------------------------------------------
# 
# # Spike-specific and global TFH log2 FC heatmap  Friday the 13th!!!! June 2025
# 
# library(tidyverse)
# library(ComplexHeatmap)
# library(circlize)
# library(readxl)
# 
# # Base directory for TFH datasets
# dir_cd4ro <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/TFH"
# 
# timepoints <- c("T1", "T2", "T3")
# subsets <- c(
#   "CXCR3_dim+", "CD39+", "CD127+", "CD16+", "CD69+", "HLAdr+", "OX40+", "CXCR3+",
#   "CD154+", "CD73+", "ICOS+", "CD25+", "CRTH2+", "CD161+", "TIGIT+", "CD38+", "CXCR5+"
# )
# 
# # Read and combine spike-specific data
# plot_data <- map_dfr(timepoints, function(tp) {
#   path <- file.path(
#     dir_cd4ro,
#     paste0("global_", tp, "_spike"),
#     "level1",
#     paste0("TFH_global_", tp, "_spike_level1.xlsx")
#   )
#   read_excel(path) %>%
#     filter(terminal_node %in% subsets) %>%
#     mutate(TimePoint = tp)
# })
# 
# #view(plot_data)
# # Log2 transform and label significance
# plot_data <- plot_data %>%
#   mutate(
#     log2FC = log2(foldChange),
#     label = case_when(
#       fdr < 0.005 ~ "**",
#       fdr < 0.05  ~ "*",
#       p.value < 0.05 & fdr >= 0.05 ~ "n",
#       TRUE ~ ""
#     ),
#     terminal_node = factor(terminal_node, levels = subsets)
#   )
# 
# # Build matrices
# heatmap_matrix <- plot_data %>%
#   select(terminal_node, TimePoint, log2FC) %>%
#   pivot_wider(names_from = TimePoint, values_from = log2FC) %>%
#   column_to_rownames("terminal_node") %>%
#   .[subsets, ] %>%
#   as.matrix()
# 
# label_matrix <- plot_data %>%
#   select(terminal_node, TimePoint, label) %>%
#   pivot_wider(names_from = TimePoint, values_from = label) %>%
#   column_to_rownames("terminal_node") %>%
#   .[subsets, ] %>%
#   as.matrix()
# 
# # remove rows named NA, NA.1, NA.2
# to_drop <- grep("^NA", rownames(heatmap_matrix), value = TRUE)
# heatmap_matrix <- heatmap_matrix[!rownames(heatmap_matrix) %in% to_drop, , drop = FALSE]
# label_matrix   <- label_matrix[  !rownames(label_matrix)   %in% to_drop, , drop = FALSE]
# 
# # Color function centered at 0
# max_val <- max(abs(heatmap_matrix), na.rm = TRUE)
# col_fun <- colorRamp2(c(-max_val, 0, max_val), c("blue", "white", "red"))
# 
# library(grid)        # for grid.grabExpr
# library(ggplot2)     # for ggsave
# 
# # 1) build your heatmap object as before, e.g.
# ht <- Heatmap(
#   heatmap_matrix,
#   name             = "Log2 Fold Change",
#   col              = col_fun,
#   cluster_rows     = FALSE,
#   cluster_columns  = FALSE,
#   row_names_side   = "left",
#   column_title     = "TFH Global Log2 FC",
#   cell_fun         = function(j, i, x, y, width, height, fill) {
#     grid.text(label_matrix[i, j], x, y, gp = gpar(fontsize = 10, fontface = "bold"))
#   }
# )
# ht
# 
# # ht is your Heatmap object (e.g. ht <- Heatmap(...))
# pdf(
#   file   = "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/custom_plots_RG_2025_06/flow/TFH_global_heatmap_log2FC.pdf",
#   width  = 5,
#   height = 7
# )
# draw(ht)    # actually renders the heatmap into the PDF
# dev.off()   # close the device

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

# ============================================================
# 0) CONFIG
# ============================================================

timepoints <- c("T1", "T2", "T3")

# ---------- B cells: nonPB_Bcells ----------
base_dir_bcell <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/nonPB_Bcells"
out_dir_bcell  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Jan_2026/Figure_4/Global_and_Ag_specific_flow_Bcell_heatmaps"
dir.create(out_dir_bcell, showWarnings = FALSE, recursive = TRUE)

subsets_bcell <- c(
  "CD11c+","IgG+","TIGIT+","IgD+","CXCR5+","CD27+","CD62L+","IFNgR+","CCR6+","PD1+",
  "CD38hi+","CD95+","CD25+","CD39+","CD71+","CD86+","FCRL5+","CD21+","CD38+","CD73+","CXCR3+"
)

# antigen-specific naming ambiguity: try both dash and underscore variants.
bcell_ag_folder_candidates <- function(tp) c(paste0("antigen-specific_", tp), paste0("antigen_specific_", tp))
bcell_ag_file_candidates   <- function(tp) c(
  paste0("nonPB_Bcells_antigen-specific_", tp, "_level1.xlsx"),
  paste0("nonPB_Bcells_antigen_specific_", tp, "_level1.xlsx")
)

# Global is stable
bcell_global_folder <- function(tp) paste0("global_", tp)
bcell_global_file   <- function(tp) paste0("nonPB_Bcells_global_", tp, "_level1.xlsx")


# ---------- CD4RO+ ----------
base_dir_cd4ro <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Flow/DS vs TC/CD4RO+"
out_dir_cd4ro  <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Jan_2026/Figure_3/Global_and_Ag_specific_flow_Tcell_heatmaps"
dir.create(out_dir_cd4ro, showWarnings = FALSE, recursive = TRUE)

subsets_cd4ro <- c(
  "CXCR3_dim+", "CD39+", "CD127+", "CD16+", "CD69+", "HLAdr+", "OX40+", "CXCR3+",
  "CD154+", "CD73+", "ICOS+", "CD25+", "CRTH2+", "CD161+", "TIGIT+", "CD38+", "CXCR5+"
)

# Hard-coded CD4RO+ input tables (the intended sources)
cd4ro_global_files <- c(
  T1 = file.path(base_dir_cd4ro, "global_T1_DMSO", "level1", "CD4RO+_global_T1_DMSO_level1.xlsx"),
  T2 = file.path(base_dir_cd4ro, "global_T2_DMSO", "level1", "CD4RO+_global_T2_DMSO_level1.xlsx"),
  T3 = file.path(base_dir_cd4ro, "global_T3_DMSO", "level1", "CD4RO+_global_T3_DMSO_level1.xlsx")
)

cd4ro_ag_files <- c(
  T1 = file.path(base_dir_cd4ro, "antigen_specific_T1_spike", "level1", "CD4RO+_antigen_specific_T1_spike_level1.xlsx"),
  T2 = file.path(base_dir_cd4ro, "antigen_specific_T2_spike", "level1", "CD4RO+_antigen_specific_T2_spike_level1.xlsx"),
  T3 = file.path(base_dir_cd4ro, "antigen_specific_T3_spike", "level1", "CD4RO+_antigen_specific_T3_spike_level1.xlsx")
)

# ============================================================
# 1) Helpers
# ============================================================

pick_existing_path <- function(base_dir, folder_candidates, file_candidates) {
  tried <- c()
  for (fld in folder_candidates) {
    for (fn in file_candidates) {
      p <- file.path(base_dir, fld, "level1", fn)
      tried <- c(tried, p)
      if (file.exists(p)) return(list(path = p, tried = tried))
    }
  }
  stop(
    paste0("No matching file found. I tried:\n", paste0("  - ", tried, collapse = "\n")),
    call. = FALSE
  )
}

make_heatmap_pdf <- function(plot_data, subsets, out_file, column_title,
                             log2_mode = c("foldChange", "meanPctParent"),
                             cap_abs = 6) {
  log2_mode <- match.arg(log2_mode)
  
  # log2FC for plotting
  if (log2_mode == "meanPctParent") {
    need_cols <- c("meanPctParentControl", "meanPctParentStudy")
    miss <- setdiff(need_cols, colnames(plot_data))
    if (length(miss) > 0) {
      stop("Missing columns needed for meanPctParent log2FC: ", paste(miss, collapse = ", "), call. = FALSE)
    }
    
    vals <- c(plot_data$meanPctParentControl, plot_data$meanPctParentStudy)
    min_pos <- suppressWarnings(min(vals[is.finite(vals) & vals > 0], na.rm = TRUE))
    if (!is.finite(min_pos)) min_pos <- 0.1
    pc <- 0.5 * min_pos
    
    log2FC_vec <- log2((plot_data$meanPctParentStudy + pc) / (plot_data$meanPctParentControl + pc))
  } else {
    log2FC_vec <- ifelse(is.finite(plot_data$foldChange) & plot_data$foldChange > 0,
                         log2(plot_data$foldChange),
                         NA_real_)
  }
  
  # cap to keep a single outlier from flattening everything
  if (is.finite(cap_abs) && cap_abs > 0) {
    log2FC_vec <- pmax(pmin(log2FC_vec, cap_abs), -cap_abs)
  }
  
  plot_data2 <- plot_data %>%
    mutate(
      log2FC = log2FC_vec,
      label = case_when(
        fdr < 0.005 ~ "**",
        fdr < 0.05  ~ "*",
        p.value < 0.05 & fdr >= 0.05 ~ "n",
        TRUE ~ ""
      ),
      terminal_node = as.character(terminal_node)
    ) %>%
    dplyr::filter(terminal_node %in% subsets) %>%
    mutate(terminal_node = factor(terminal_node, levels = subsets))
  
  heatmap_matrix <- plot_data2 %>%
    select(terminal_node, TimePoint, log2FC) %>%
    pivot_wider(names_from = TimePoint, values_from = log2FC) %>%
    column_to_rownames("terminal_node") %>%
    .[subsets, , drop = FALSE] %>%
    as.matrix()
  
  label_matrix <- plot_data2 %>%
    select(terminal_node, TimePoint, label) %>%
    pivot_wider(names_from = TimePoint, values_from = label) %>%
    column_to_rownames("terminal_node") %>%
    .[subsets, , drop = FALSE] %>%
    as.matrix()
  
  max_val <- max(abs(heatmap_matrix), na.rm = TRUE)
  if (!is.finite(max_val) || max_val == 0) max_val <- 1
  col_fun <- colorRamp2(c(-max_val, 0, max_val), c("blue", "white", "red"))
  
  ht <- Heatmap(
    heatmap_matrix,
    name            = "Log2 Fold Change",
    col             = col_fun,
    cluster_rows    = FALSE,
    cluster_columns = FALSE,
    row_names_side  = "left",
    column_title    = column_title,
    cell_fun        = function(j, i, x, y, width, height, fill) {
      grid.text(label_matrix[i, j], x, y, gp = gpar(fontsize = 10, fontface = "bold"))
    }
  )
  
  pdf(out_file, width = 5, height = 7)
  draw(ht)
  dev.off()
  
  message("Wrote: ", out_file)
}

# ============================================================
# 2) B CELLS: GLOBAL + ANTIGEN-SPECIFIC
# ============================================================

# ---- GLOBAL ----
bcell_global <- purrr::map_dfr(timepoints, function(tp) {
  res <- pick_existing_path(
    base_dir = base_dir_bcell,
    folder_candidates = bcell_global_folder(tp),
    file_candidates   = bcell_global_file(tp)
  )
  read_excel(res$path) %>% mutate(TimePoint = tp)
})

out_bcell_global <- file.path(out_dir_bcell, "nonPB_Bcells_global_heatmap_log2FC_figure_4.pdf")
make_heatmap_pdf(
  plot_data    = bcell_global,
  subsets      = subsets_bcell,
  out_file     = out_bcell_global,
  column_title = "nonPB B cells (Global) Log2 FC",
  log2_mode    = "foldChange",
  cap_abs      = 6
)

# ---- ANTIGEN-SPECIFIC ----
bcell_ag <- purrr::map_dfr(timepoints, function(tp) {
  res <- pick_existing_path(
    base_dir = base_dir_bcell,
    folder_candidates = bcell_ag_folder_candidates(tp),
    file_candidates   = bcell_ag_file_candidates(tp)
  )
  read_excel(res$path) %>% mutate(TimePoint = tp)
})

out_bcell_ag <- file.path(out_dir_bcell, "nonPB_Bcells_antigen_specific_heatmap_log2FC_figure_4.pdf")
make_heatmap_pdf(
  plot_data    = bcell_ag,
  subsets      = subsets_bcell,
  out_file     = out_bcell_ag,
  column_title = "nonPB B cells (Antigen-specific) Log2 FC",
  log2_mode    = "foldChange",
  cap_abs      = 6
)

# ============================================================
# 3) CD4RO+: GLOBAL (DMSO) + ANTIGEN-SPECIFIC (Spike)
#   - Hard-coded input tables
#   - Lab rule: HLAdr+ at Ag-specific T1 forced to FC=1 and no significance label
# ============================================================

# ---- GLOBAL (DMSO) ----
cd4ro_global <- purrr::map_dfr(timepoints, function(tp) {
  f <- unname(cd4ro_global_files[tp])
  if (!file.exists(f)) stop("Missing CD4RO global file: ", f, call. = FALSE)
  read_excel(f) %>% mutate(TimePoint = tp)
})

out_cd4ro_global <- file.path(out_dir_cd4ro, "CD4RO_global_heatmap_log2FC_figure_3.pdf")
make_heatmap_pdf(
  plot_data    = cd4ro_global,
  subsets      = subsets_cd4ro,
  out_file     = out_cd4ro_global,
  column_title = "CD4RO+ (Global; DMSO) Log2 FC",
  log2_mode    = "foldChange",
  cap_abs      = 6
)

# ---- ANTIGEN-SPECIFIC (Spike) ----
cd4ro_ag <- purrr::map_dfr(timepoints, function(tp) {
  f <- unname(cd4ro_ag_files[tp])
  if (!file.exists(f)) stop("Missing CD4RO antigen_specific file: ", f, call. = FALSE)
  read_excel(f) %>% mutate(TimePoint = tp)
})

# Lab override for antigen-specific (Spike) HLAdr+
# - T1: FC forced to 1 AND no significance
# - T3: FC forced to 1 BUT keep nominal p.value / fdr from table
cd4ro_ag <- cd4ro_ag %>%
  mutate(
    foldChange = ifelse(TimePoint %in% c("T1","T3") & terminal_node == "HLAdr+", 1, foldChange),
    p.value    = ifelse(TimePoint == "T1" & terminal_node == "HLAdr+", 1, p.value),
    fdr        = ifelse(TimePoint == "T1" & terminal_node == "HLAdr+", 1, fdr)
  )



out_cd4ro_spike <- file.path(out_dir_cd4ro, "CD4RO_spike_antigen_specific_heatmap_log2FC_figure_3.pdf")
make_heatmap_pdf(
  plot_data    = cd4ro_ag,
  subsets      = subsets_cd4ro,
  out_file     = out_cd4ro_spike,
  column_title = "CD4RO+ (Spike; Antigen-specific) Log2 FC",
  log2_mode    = "foldChange",
  cap_abs      = 6
)
