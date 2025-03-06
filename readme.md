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