# ELS-GWC-project
Vertex-wise associations between early-life stress (ELS) exposure during gestation and during childhood, and gray-white matter boundary contrast (GWC) in early adolescence.

## Analytical pipeline 
 - **`1.els_brain_merge.R`**: reads the imputed ELS data mids object [ imputation procedure described in Defina et al. (2023)] and merges it with the necessary neuroimaging metadata
 - **`2.clean_and_filter.R`**: recode or rename variables, and perform sample selection
 - **`3.verywise_analyses.R`**: main analyses = vertex-wise associations between each ELS exposure of interest and GWC.
 - **`4.descriptives.R`**,  **`4.plots.R`**: descriptives and figures 
 - **`5.mediation_analysis.R`** the mediation analysis of ELS --> brain --> internalizing symptoms. 

## 3D brain surface maps
Interactive 3D brain surface maps representing the associations examined in this project can be visualized using this [web application](https://datinmanzoni-els-gwc-10y.share.connect.posit.cloud).
 
### Running the application locally 
Please follow instructions on the app/README