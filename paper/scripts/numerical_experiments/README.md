# Numerical experiments

Simulation study comparing SurvDeepFIT, Cox proportional hazards, Weibull AFT,
and random survival forests (RSF) for feature selection and survival prediction.
The default design has 1,000 repetitions per setting and 12,000 datasets in total.

## File structure

```text
configs/scenario{1,2}.yaml              Study design and model settings
R/generate_data.R                      Predictor and survival-time generation
R/fit_models.R                         Model fitting and feature selection
R/evaluate_features.R                  Power, type I error, and ranking
R/evaluate_prediction.R                C-index and integrated Brier score
R/workflow.R                           Random seeds, checkpoints, and provenance
run_simulation.R                       Simulation entry point
check_environment.R                    Dependency and interface checks
validate.R                             Small validation checks and Cox/AFT fits
summarize_results.R                    Aggregate repetition-level results
make_feature_selection_tables.R        Feature-selection CSV/Markdown tables
make_feature_selection_tex*.R          LaTeX table layouts
plot_prediction_figures.R              Selected-feature prediction figures
slurm/run_full1000.slurm              Full-study cluster launcher
slurm/run_dataset.slurm               Full-study array-task dispatcher
slurm/summarize_full1000.slurm         Cluster summary wrapper
results/                              Generated outputs (ignored by Git)
```

## Simulation scenarios

Each scenario uses training sizes of 1,000 and 3,000, within-block correlations
`rho = 0, 0.3, 0.5`, and independent test samples of 200 and 600 subjects,
respectively. The 50 predictors comprise four independent Gaussian blocks
(`X1:X10`, `X11:X20`, `X21:X30`, `X31:X40`) with zero means, unit variances,
and common within-block correlation `rho`, plus ten independent Bernoulli(0.4)
variables (`Z1:Z10`) independent of the Gaussian predictors.

The log-risk functions are:

- **Scenario 1 (linear):** `eta = 0.16*X1 + 0.32*X11 + 0.48*X21 + 0.64*X31 + 0.8*Z1`.
- **Scenario 2 (nonlinear):** `eta = 0.8*Z1 + 1.6*X1*Z2 + 0.4*X11^2 + 0.8*X21*X31`.

These coefficients are built into the generator and are fixed across sample sizes.
All methods receive the 50 original predictors; interaction and squared terms
are not supplied as additional inputs.

Event times follow a Gompertz proportional-hazards model with
`h(t | X,Z) = 0.00002 * exp(3*t) * exp(eta)`.
Independent censoring times follow a Weibull distribution with shape 1.5 and
scale 3.5. Observed outcomes are `time = min(T,C)` and `status = 1(T <= C)`.

Feature selection uses p-values below 0.05: SurvDeepFIT's `importance_pval_x`,
native coefficient tests for Cox/AFT, and RSF permutation importance with
nonparametric subsampling (`var.sel`). The configurations specify five folds,
100 permutations, and ensembles of 100 networks for SurvDeepFIT, and 500 trees
with 100 subsamples for RSF. Prediction is evaluated on full and selected feature
sets using Harrell's C-index and IPCW integrated Brier score (IBS). IBS uses
100 points between the training event-time 10th and 90th percentiles and a
test-set Kaplan-Meier censoring estimate. No selected features means selected-model
prediction is unavailable.

## Requirements

Use R with `yaml`, `MASS`, `survival`, `randomForestSRC`, `deepTL`, `magrittr`,
`Hmisc`, and `timeROC`, including their dependencies. Figures additionally require
`ggplot2`. Scripts do not install packages. Record the R and package versions,
including the exact `deepTL` build, when reproducing the study.

Keep this directory within the repository: SurvDeepFIT inference also sources
`R/source_permfit_survival_20230610.r` from the repository root.

## Run the experiments

Run commands from `paper/scripts/numerical_experiments/`. Check dependencies
before fitting models:

```sh
Rscript --vanilla check_environment.R --config configs/scenario1.yaml
Rscript --vanilla run_simulation.R --config configs/scenario1.yaml --validate-only
```

`Rscript --vanilla validate.R` runs small validation fixtures and Cox/AFT fits,
writing check outputs under `results/validation/`.

Run both complete scenarios into a new study directory:

```sh
Rscript --vanilla run_simulation.R --config configs/scenario1.yaml --threads 1 --output results/study/runs
Rscript --vanilla run_simulation.R --config configs/scenario2.yaml --threads 1 --output results/study/runs
```

Each command runs all 1,000 repetitions across its six settings; the full study
is computationally intensive. To run a single dataset, add
`--rep 1 --n 1000 --rho 0`. Use `--methods Cox,AFT` to select a subset.

The default base seed is `20261102`, with separate streams for scenarios, settings,
repetitions, methods, and stages. Rerunning the same command reuses successful
checkpoints and retries failed stages. Use a new output directory after changing
code, configuration, dependencies, or thread counts. Do not run overlapping tasks
for the same dataset. Outputs record configuration, RNG state, source hashes,
and software versions.

## Summarize and export

After both scenarios finish:

```sh
Rscript --vanilla summarize_results.R --input results/study/runs --output results/study/runs/summary
Rscript --vanilla make_feature_selection_tables.R --input results/study/runs/summary --output results/study/runs/summary
Rscript --vanilla make_feature_selection_tex.R --study results/study
Rscript --vanilla make_feature_selection_tex_side_by_side.R --study results/study
Rscript --vanilla plot_prediction_figures.R --study results/study
```

The LaTeX and figure exporters expect the complete default 1,000-repetition design.

## Stored results

Repetition outputs are stored under
`results/study/runs/scenario{1,2}/n{1000,3000}/rho{0,0.3,0.5}/repNNNN/`,
with shared data/provenance and per-method selection, prediction, and result RDS
files. `runs/summary/` contains aggregated RDS/CSV summaries, coverage and failure
reports, and feature-selection tables. Exported LaTeX tables and prediction figures
are placed in `tables/` and `figures/` within the study directory.
Review missing and failed counts before interpreting summaries; unavailable metrics
remain `NA`. Generated results are excluded from Git.
