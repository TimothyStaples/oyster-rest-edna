# eDNA.analysis

Code used to generate results, figures and tables for manuscript titled *"From deployment to functioning ecosystems: assessing taxonomic richness and community composition on modular shellfish reefs using eDNA metabarcoding"*.

Two R scripts are provided in this repository. These scripts makes extensive use of the code folding functionality in RStudio. Alt + O is the default shortcut on Windows and Linux versions of RStudio to collapse all folds.

## Repository Structure

### datasets/

Data files. 

Excel filetypes beginning "WLM" are Wilderlab sequence data for restored oyster baskets (ROBs). 

**filteredData.csv**: Output of *dataFiltering.R*, which inputs Wilderlab sequence datasets to filter data for analyses.

**marineSpeciesTraits.RData**: File from [Global Marine Species Trait Database](https://doi.org/10.6084/m9.figshare.27620676), used to identify trait data that accompanied distance-based redundancy analyses.

**taxid_to_alphaid_v1.csv**: Aggregated taxonomic harmonization from the World Register of Marine Species (WoRMS). Deleting this file will cause *dataFiltering.R* to recreate it with the latest WoRMS records. This takes quite a while.

### scripts/

**scripts/dataFiltering.R** Initial script to ingest and process raw eDNA sequence data, including the taxonomic harmonisation.

**script/analyses.R** Inputs data from *dataFiltering.R* to estiamte diversity, run models and produce all figures and tables.

### outputs/

Folder containing tables and small datasets used to filter contaminants, associate ROB names with their ages.

### Figures/

FIgures used in main and supplementary text, as well as several others produced during the analysis pipeline. Figures in this folder are generally publication-ready, but some labels were moved using image editing software prior to publication.

### Tools/

Sundry R functions. Actually, just one, but it's a good one.
