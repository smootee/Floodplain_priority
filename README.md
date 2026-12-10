Municpal floodplain reconnection prioritization for Oregon and Washington data management and analysis scripts 

Description: 
The analysis this repository supports was completed within the scope of the Wildfire and Water Security project, investigating the potential for restored floodplains to act as nature-based solutions and improve water quality following wildfire by capturing post-wildfire sediment impacts, which can increase turbidity and impact the ability of a municipality to treat drinking water.  Funding for this analysis was provided through the United States Forest Service (USFS; JVA number: 23-JV 11261954
Two scripts are included in the repository. The first script, 10202026_RPI_dataframe_generation_Smootetal.R is used to build the dataframe necessary to complete the analysis. This includes querying the gNASTGO soil data and preparing the floodplain delineations, computing the metrics used to quantify floodplain condition. The second script, 10202026_RPI_analysis_Smootetal.R completes the analysis, which is described and reported on in the forthcoming companion manuscript. These analyses include the computation of the indices, a clustering analysis, the rank sensitivity analysis for the indices, and final plotting of the cluster results. A dataset of the resulting products from this analysis is available through the OSU Scholars Archive. 

Citation for related dataset:
Smoot, E. 2026. Floodplain reconnection prioritization indices and select environmental characteristics for Oregon and Washington (Version 1) [Dataset]. Oregon State University. https://doi.org/10.7267/6W924N30J      

CODE-SPECIFIC INFORMATION: 
Installation 
R is an open-source programming language for statistical analyses and can be installed at https://www.r-project.org/ (accessed 11/03/2026).
RStudio is a free integrated development environment for R and can be downloaded at https://docs.posit.co/ide/user/download.html (accessed 11/03/2026).

Software Requirements
The data processing and analysis scripts shared with this dataset run in R (time of generation version: 4.5.3) and were written in RStudio (time of generation version: 2026.07.1+147).
The libraries that are required to run the scripts are:
cluster, dplyr, e1071, factoextra, geodata, ggnewscale, ggplot2, gpkg, purr, reshape2, sf, stringr, terra, tidyverse 
The runtime to complete the data processing and analysis to generate the products in this dataset is roughly 8 hours.

Support
Contributions are welcome from those interested. The author is willing to support others who may be interested in running the scripts or using the associated dataset. 

Contact: 
E. Smoot
Oregon State University
smoote@oregonstate.edu
Version 1 creation date:
2026-09-18
