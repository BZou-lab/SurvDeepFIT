# METABRIC application

Scripts for preparing the METABRIC breast cancer cohort, selecting features,
evaluating survival prediction, and producing application figures and tables.

## Data preparation and presentation

| File | Purpose |
|---|---|
| `METABRIC_preprocessing.R` | Study cohort selection and data preprocessing |
| `METABRIC_summary.R` | Summarizes the training/validation cohorts and validation risk groups |
| `METABRIC_heatmap.R` | Plots feature-selection frequencies for all methods |
| `METABRIC_prediction.R` | Plots prepared C-index and IBS results from `METABRIC_CIndex.rds` and `METABRIC_IBS.rds`; saves two PDFs under `results/figures/` |
| `METABRIC_KM_analysis.R` | Uses saved full/selected-model risk predictions and split 19 to produce Kaplan-Meier risk-group and NPI analyses; saves `METABRIC_KM_plots.pdf` |
| `METABRIC_forest_plot.R` | Uses the validation cohort and saved selected-model risk predictions to compare biomarkers across risk groups in a forest plot |
| `realdata4` scripts | Perform feature selection and survival prediction for all methods |