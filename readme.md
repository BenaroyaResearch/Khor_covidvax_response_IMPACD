# Covid vax response in DS
This is the code repository for the Khor groups "Covid vax response" project.

The project supports `renv` for package management. To install the packages used in the project, run the following command in the R console:

```R
renv::restore()
```

If this project gets downloaded from Github, it might be necessary to restore some of the folders that are too large to be synced to github. These folders are mentioned below in the section "Folders that are not synced to GitHub". They can be found at `nfs/spribitzer/projects/Khor_covid_vax_response/` on the pure storage.

## Organization
The repository is roughly structured as follows:

- `data/`: Contains `Rdata` objects that are used in the analysis.
- `meetings and slides/`: Contains the slides and notes from our meetings.
- `R/`: Contains the shared R functions that are used in the analysis.
- `misc code/`: Contains miscellaneous, outdated code that was used at some point in the project. A good place to look up various flowworkspace functions that could come in handy.
- `results/`: Contains the results of the analysis such as plots and tables, organized by the type of analysis (e.g. Abtiter response, aging effects)
- `plots/` and `results_old/`: Was the old folder structure where we stored plots and results (tables) in separate folders. This turned out to be not optimal for sharing, so we are in the process of moving everything to the new structure `results/`. Until all the analysis have been rerun, it is probably wise to keep these folders around so that we can recover plots and tables if needed.
- `renv/`: Contains the `renv.lock` file that specifies the packages used in the project.
- `tables/`: This folder contains various tables and spreadsheets that were shared by collaborators, such as meta data, counts from FlowJo counting, etc.

The main `RMD` analysis files are kept in the root directory of the repository. The are somewhat split by what they do:
- Files starting with `gating` were used to IMPACD gate the data. The gated data was then saved as `Rdata` objects in the `data/counts` folder. These objects should contain all the data (meta data, gating path, subsets, counts,...) necessary to run down stream analysis.
- Files starting with `'analysis` are used to run the analysis on the gated data. They load the `Rdata` objects from the `data/counts` folder and (batch) run the analysis. The results are saved in the `results/` folder.

### Folders that are not synced to GitHub
There are a few folders that are not synced to the github repository due to them being too large. These are:
- `analysis_results/`: This folder should contain `Rdata` files that contain the worksspace of the "analysis" of each root path. These are being created as part of the functions that get run in the analysis files. The idea behind this is that it will be easier to regenerate specifc graphs or check for specific values if we have the workspace saved and don't need to rerun the whole analysis.
- `data/raw_counts/`: The rawcounts as they are returned after gating. These get processed and turned into the `Rdata` objects in the `data/counts` folder. The raw counts are not synced to github as they are too large.
- `fcs_files/`: The fcs files that were used as the basis for gating. They originally came from the box folder that was shared by Bernard/Amber. They can be accessed there or on the pure storage folder under: `nfs/spribitzer/projects/Khor_covid_vax_response/fcs_files`

# Workflow
The general workflow for the project is as follows:
1. Gating - generate the events data for the analysis and save it. This should all be done at this point
2. Analysis - run the different types of analysis on the gated data. This is currently still in process. More details on how to run the analysis can be found below in [Analysis](#Analysis)
   - **DS vs TC**: Looks for differences between the DS and TC groups
   - **Aging and Immune age**: Explore populations that change with age. The ones from TC are used to build an immune age model, and that is then evaluated against the DS data.
   - **Abtiter response**: Looks at the response to the vaccine in terms of the antibody titers - this is our vaccine response.
   - **Supervised signatures**: Bernard provided a set of supervised signatures. We compared these to our data to see if they also show effects on the immune response and aging in our data.
## Gating
At this point (2025-03-06) the gating steps should be more or less done. The files starting with `gating_` provide a good starting point for future work. 
> Note: The Tcell and Bcell flow data was a very early version of the gating and might not be "the most efficient way" to gate the data anymore. The most mature gating script is probably the `gating_CyTOF.Rmd` file.

In general there are two major steps to the gating work;
1. Validate the flowJo worspace data and verify that we can load the gates and batches correctly in R.
   - The collaborators will provide a flowJo workspace and a spreadsheet with event counts for a selected set of populations and samples (at least one per batch)
   - Extract gates and transformations from the flowJo workspace
   - Find the fcs files and apply the transformationts to them
   - Then gate the populations that are in the spreadsheet and compare the counts to the spreadsheet
   - If the counts match (perfect diagonal), we can be confident that we are gating correctly
   - Possible issues:
     - Logical gates: sometimes we need to create additional logical gates in R that are not present in the flowJo workspace, e.g. the CD45RO- gate needs to be created from the CD45RO+ gate
     - Transformation: sometimes the transformation is not correctly applied in R. This can be due to the transformation not being correctly extracted from the flowJo workspace or the transformation not being correctly applied in R. Also, batch specific transformations are a thing!
2. Gating the data
   - Once we are confident that we can gate the data correctly, we can gate all the data using IMPACD
   - Identify the rootpaths that we are looking for, gate and save the files.

## Analysis
### Data sets
We have access to multiple data sets that we can use for the analysis, the biggest difference between flow and CyTOF data are the available time points and that flow has an additional antigen specifc compartment (which can somewhat be treated like its own "rootpath").

Here is an overview of the time points we have
| Time Point | Description                           |
|------------|---------------------------------------|
| T1         | Baseline                              |
| T2         | 2 weeks after vaccination             |
| T3         | Approximately 2 months after vaccination |


#### Flow data
The flow data was generated for B cells and T cells, and is stored in the `data/counts/flow` folder. For the B cell data we only have one subset, while we have several for the T cells (TFH, non TFH, Th1....).

The biggest differences between the flow and the CyTOF data are 
- Flow data has an antigen specific and global compartment. This means that we need to address this in the analysis functions, either by writing separate functions for the flow and CyTOF data or else by adding an argument to the functions that specifies the compartment.
- The flow data has samples for a lot more time points (T1, T2, T3)

#### CyTOF data
The CyTOF data was generated almost exclusitely only for T1 samples. However, there are some additional samples that were generated for the T2 and T3 time points. Make sure to subset appropriately when running the analysis. The files are stored in the `data/counts` folder. There are a lot more markers in the CyTOF data, so the data is a lot more complex than the flow data.

### Modifier analysis
The modifier analysis is a necessary step to reduce our "false discovery" rate. The idea is to identify the main sources of variation in the data and then adjust for them in the analysis. For example, if there is a subset `A` that shows a strong difference between DS and TC, we would also expect to see that or a similar difference in any of the subsets that have modifiers added to `A`, like `B/A`, `C/A`, `B/D/A`. The goal of the modifier analysis is to identify where the drivers for differences are actually originating from and to remove any "false" differences that are driven by the modifiers from the results. For example in the above case, if the effects between DS and TC are the same in all `A`, `B/A`, `C/A`, `B/D/A`, we would only report the difference in `A` and not in the other subsets.

However, there a few things to keep in mind when running the modifier analysis:
- If the difference in `A` and `B/A` is the same, but the difference in `C/A` is different, we would still report the difference in `A` and `C/A`. This is because the difference in `C/A` is not driven by the same effect as in `A` and `B/A`.
- The modifier analysis is somewhat finicky and still not "fully fledged out"
- Depending on what is being modeled (DS vs TC, aging), the way the modifier analysis works is completely different. More details can be found in the discussion of the individual analysis types below.

### DS vs TC
The DS vs TC analysis is the most straight forward analysis. We are looking for differences between the DS and TC groups. The analysis is run on the gated data and the results should be stored in the `results/DS_vs_TC` folder. This analysis has been run for the flow data and CyTOF data. For the CyTOF data look at the file `analyis_CyTOF.Rmd`. This file contains the DS vs TC comparisons as well as the aging and immune age analysis. For the flow data, this was run a long time ago and should probably be rerun using shared functionality (models, etc.) like the CyTOF data.

#### Analysis steps
1. Load the data
2. Build the model
3. Test for differences
4. Run the modifier analysis
5. Generate plots and tables

#### Tables that are generated
- All stats, p-values, etc. for the DS vs TC comparison before the modifier analysis
- Level 1 stats, basically the data from above subset to level 1 depth and fdr corrected for this sample size
- Modifier results: The modifier analysis should generate several tables, one that shows what survived after correction, one that shows all the comparisons that have been made and what the outcomes were.

#### Plots that are generated
- Boxplot of all subsets at level 1 depth
- Heatmap of the significant subsets at level 1 depth
- Boxplots for the subsets that survived the modifier analysis (not yet implemented)
- Heatmap for the significant subsets that survived the modifier analysis
- Volcano plot of the modifier analysis results (not yet implemented)
- Radial plots that show what terminal nodes are the most important for the differences between DS and TC (not yet implemented)
  
#### Model
For now we are using a linear response model for the DS vs TC comparison. This is a simple model that is easy to interpret and can be used to generate the p-values for the differences between DS and TC. The model is defined as follows:
```R
fit = glm(pctParent ~ studyGroup*ageAtDraw, data = data, weights = data$weights)
```
For the reimplemenation of the flow data, we should probably use this same model, but loop over compartment and time points. Other models to consider would be a beta regression model or other ways to restrain the model to the 0-1 range.

#### Modifier analysis
For the comparison between DS and TC, the modifier analysis is relatively simple. We do the following:
- start at the significant hits from level 1
- pick a terminal node, e.g. `A`
- find all the level 2 subsets that contain `A` as their terminal node, e.g. `A`, `B/A`, `C/A`
- center the DS data around the mean of the TC data for each terminal node, this step is necessary so that we can compare "distributions" and not "absolute values". absolute values of pctParent are not comparable between different terminal nodes.
- test if the recentered data of `A` is different from the recentered data of `B/A`, `C/A`, right now we are doing a wilcox test `wilcox.test(background_corrected_x, background_corrected_y, exact = FALSE)$p.value`, but it might be worth looking into other tests or doing a model and then comparing the coefficients.
- report the level 2 results only if the test above is showing a significant difference
- repeat for level 2
  
**Problems:** I have noticed that the current implementation is not careful enough at handling situations where `A`, `B/A`,`C/B/A` are all significant and show the same effect. In this case we would only want to report `A` and not the other two, but instead of what we are currently getting is `A` and `C/B/A`. The problem is that we are losing track of of the level 2 population.

One approach to this could be to compare level 1 to level 2 AND level 3. Then go to level 2 and compare against level 3