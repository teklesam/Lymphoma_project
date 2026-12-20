# Lymphoma in Eritrea, 2010–2025

Code and aggregate results for:

> Tekle S, Kahsay MT, et al. *Lymphoma diagnosed at Eritrea's national pathology laboratory, 2010–2025: a Bayesian analysis of incidence, presentation on the body and the effect of diagnostic capacity.* Manuscript in preparation.

We analyse all 433 lymphomas confirmed at the National Health Laboratory (NHL), Asmara, the only pathology service in Eritrea. The models are Bayesian (brms/Stan) and follow one workflow throughout: priors set on a clinical scale and checked by prior predictive simulation, convergence checks, posterior predictive checks, PSIS-LOO model comparison and prior sensitivity.

## Contents

```
analysis/R/          Pipeline, run from the repository root in numbered order
  00_setup.R           shared settings, MCMC settings, helpers
  01_harmonise.R       builds the analysis file from the NHL records (needs the raw data)
  02_population.R      UN WPP 2024 populations
  03-07                first model set (v0.2): incidence, workload/yield, presentation, sensitivity, figures
  08-11                penalised B-spline models (v0.3)
  12_prior_calibration.R   calibrated priors, prior predictive checks, final models (v0.4, used in the paper)
  13_figures_v04.R     main figures (body maps drawn with gganatogram)
  14_model_evaluation.R    model-evaluation figure, rank plots, Pareto k, Table 1
data/external/       Public inputs: UN WPP 2024 population, WHO World Standard, GLOBOCAN Eritrea fact sheet
outputs/tables/      Posterior summaries (every number in the paper is read from here)
outputs/diagnostics/ Convergence, PSIS-LOO, posterior and prior predictive checks, prior sensitivity
outputs/figures/     Figures
manuscript/          LaTeX source of the manuscript and supplement
```

## Data

Patient-level data are not included. They are held by the NHL, Asmara, and are available on reasonable request subject to NHL and Ministry of Health approval. The scripts need `data/raw/` and `data/derived/` to run from the start; with those in place, run

```
for s in 01_harmonise 02_population 03_model_incidence 04_model_yield 05_models_presentation \
         06_prior_sensitivity 07_figures 08_splines_incidence 09_splines_bodymap 10_era_percentages \
         12_prior_calibration 13_figures_v04 14_model_evaluation; do Rscript analysis/R/$s.R; done
```

Requirements: R ≥ 4.4, brms, cmdstanr (CmdStan), posterior, loo, bayesplot, tidyverse, patchwork, ragg, and gganatogram (`remotes::install_github("jespermaag/gganatogram")`).
