# DoE-integrated metabolomics of *Streptomyces cacaoi*

Code and processed data for the manuscript

> **A metabolomics strategy integrating design of experiments to guide microbial metabolite production: a proof of concept with antiproliferative compounds in *Streptomyces cacaoi***
> (citation and DOI will be added on publication)

The study combines Box-Behnken designs (BBD) on culture conditions with untargeted LC-MS/MS, feature-based molecular networking (GNPS) and compound class prediction (SIRIUS/CANOPUS). The abundance of each LC-MS feature is modelled as a response of the design, and the significant factor effects are mapped onto the molecular network. Extract activity against RPMI 8226 multiple myeloma cells is compared between the most and least active extracts.

This repository holds the R scripts for the statistical analyses and figures, the input tables they read, and the Cytoscape sessions of the network figures. Running the scripts recreates all result tables and figures. **Raw LC-MS/MS data** are deposited in MassIVE (accession [MSV000100741](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000100741)).

## Repository structure

```
data/
  quant_tables/   MZmine feature tables (peak areas), positive and negative mode
  design/         design matrices of the two Box-Behnken designs
  node_tables/    molecular-network node table exported from GNPS/Cytoscape (annotations, classes, families)
  activity/       growth inhibition of RPMI 8226 cells per optimization extract
  isolated_compounds/  retention times of the isolated compounds in their pure-compound LC-MS runs
  processed/      created by script 00
scripts/          R scripts, numbered in run order
networks/         Cytoscape sessions of Fig. 5 and Fig. 7, with their node lists
results/          created by the scripts (result tables)
figures/          created by the figure scripts
```

## How to run

1. Install R (≥ 4.3) and the packages listed under *Software*.
2. Open R with the **repository root as the working directory** (all paths in the scripts are relative to it), e.g. `setwd("path/to/repo")` or open the folder as an RStudio project.
3. Run the scripts in numerical order, starting with `source("scripts/00_prepare_feature_tables.R")`, which builds the analysis tables in `data/processed/` from the MZmine feature tables. The other scripts read the outputs of the earlier ones, so run them in order (00 → 09); `results/` and `figures/` are created automatically.

## Scripts

| Script | What it does | Output | Used in |
|---|---|---|---|
| `00_prepare_feature_tables.R` | Merges the positive and negative feature tables, joins them to the design matrices (features never detected in a design are dropped), and joins the network node table to the peak areas of the optimization extracts | `data/processed/` | Input of 01, 07, 09 |
| `01_RSM_features_linear_square_FDR.R` | Main analysis. For both BBDs: half-minimum imputation of non-detects, log transformation, detection filter, linear + pure quadratic model per feature, Benjamini–Hochberg FDR per factor (q < 0.05) | `results/RSM_optimization/`, `results/RSM_induction/` | Methods; Tables S18–S19 (`*_all_results_*`) |
| `02_update_node_tables.R` | Writes the significant factor effects into the molecular-network node table; builds the supplementary RSM tables | `results/Node_tables/` | Fig. 4, Fig. 5, Tables S18–S19 |
| `03_network_labels_for_cytoscape.R` | Factor-effect labels for every modelled feature, for import into Cytoscape | `results/Network/` | Fig. 5 |
| `04_Fig4A_sunburst_classes_families.R` | Sunburst chart of predicted compound classes (molecular families) | `figures/` | Fig. 4A |
| `05_Fig4B_bar_pathways_molecular_families.R` | Molecular families induced or suppressed by each factor, per biosynthetic pathway | `figures/` | Fig. 4B |
| `06_Fig4C_pies_superclasses_molecular_families.R` | Pie chart matrix: share of tested molecular families affected per superclass and factor | `figures/` | Fig. 4C |
| `07_volcano_active_vs_inactive_analysis.R` | One value per compound; limma comparison of the 8 most active vs the 8 least active extracts | `results/Volcano/` | Fig. 6 (statistics) |
| `08_Fig6_volcano_figure.R` | Volcano plot | `figures/`, `results/Volcano/` | Fig. 6 |
| `09_TableS17_isolated_compounds_factor_effects.R` | Factor effects for the isolated compounds (main peak matched by m/z and retention time of the pure compounds) | `results/Isolated_compounds/` | Table S17 |

## Data

| File | Content |
|---|---|
| `data/quant_tables/230420_S_cacaoi_{POS,NEG}_GNPS_quant.csv` | MZmine feature tables (m/z, retention time, peak area per LC-MS run), input to GNPS feature-based molecular networking |
| `data/design/BB_optimization_design.csv` | Optimization BBD: 7 factors (temperature, seawater, glycerol, peptone, CaCO3, FeCl3, MgCl2), 62 runs, with extract activity, yield, biomass and a manual desferrioxamine E quantification |
| `data/design/BB_induction_design.csv` | Chemical-induction BBD: KNO3, Li2CO3, DMSO, 15 runs |
| `data/node_tables/251025_node_table.csv` | Node table of the molecular network (GNPS library matches, SIRIUS/CANOPUS classes, NPClassifier pathways, molecular families) |
| `data/isolated_compounds/261212_pure_compound_runs_RT.csv` | Retention times of the isolated compounds in LC-MS runs of the pure compounds (same method); used to pick the main peak in scripts 07 and 09 |
| `data/activity/261211_activity_and_factors_from_dxpx.csv` | Growth inhibition of RPMI 8226 cells (%) per optimization run (`opt` = run number; `A`–`G` = factor levels in the order above; `r1` = inhibition; empty = no valid activity measurement) |

Feature IDs (`positive-123`, `negative-456`) are the MZmine row IDs with the ionization mode, and match the `shared name` of the network nodes.

## Results (created by the scripts)

| Folder | Content | Manuscript |
|---|---|---|
| `results/RSM_optimization/`, `results/RSM_induction/` | Coefficients, p and q values and R² for every modelled feature (`*_all_results_*`), significant linear effects, curvature labels and effect counts | Tables S18–S19 |
| `results/Node_tables/` | Node table with the revised factor effects; supplementary RSM tables | Fig. 4, Fig. 5 |
| `results/Network/` | Factor labels for import into Cytoscape | Fig. 5 |
| `results/Volcano/` | Volcano results for all compounds (8 vs 8) and the labelled compounds | Fig. 6 |
| `results/Isolated_compounds/` | Factor effects of the isolated compounds (long and compact form) | Table S17 |
| `figures/` | Fig. 4A–C panels with the values behind them, Fig. 6 | Fig. 4, Fig. 6 |

## Cytoscape sessions

`networks/Fig5_network_culture_factors.cys` and `networks/Fig7_network_activity_pies.cys` open in Cytoscape (≥ 3.10). They are the sessions used to draw the figures. The `networks/` folder also lists the 51 nodes found only in QC mixes or blanks, which were removed from both networks (`261208_network_nodes_QC_blank_only.csv`), the members of 19 collapsed node groups removed from the Fig. 5 drawing (`261210_MN_group_members_removed_from_figure.csv`), and the pie-chart values per node of Fig. 7 (`261211_MN2_pie_values_per_node_8v8.csv`). For counts, use the node table created by script 02, not a table exported from a session.

## Software

Upstream processing (not in this repository): MZmine (feature detection), GNPS feature-based molecular networking, SIRIUS/CSI:FingerID/CANOPUS (class prediction), Cytoscape (network drawing), Design-Expert (activity models).

Analyses were run in R 4.3.3 (Windows 11 x64). R packages: ggplot2, dplyr, tidyr, stringr, scales, ggrepel, tidyverse, limma (Bioconductor), plotly, htmlwidgets, webshot2 (needs Chrome/Chromium to save the sunburst PNG), ragg (optional); base packages stats, grid, grDevices.

## Citation

Please cite the article (reference to be added) and the archived version of this repository (Zenodo DOI to be added).
