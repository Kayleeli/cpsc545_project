# Evaluating PWM-Centered Bayesian Shrinkage for CTCF Binding-Site Prediction Under Limited Training Data

- **Authors:** Myla Shakarriz and Kaylee Li  
- **Affiliation:** University of British Columbia, Vancouver, BC, Canada  
- **Course:** CPSC 545

## Overview

This repository contains the source code, analysis workflows, results, and instructions for reproducing the analyses. The final project report has been submitted separately via Canvas.

- [Final figures and tables](results/final_results)
- [Reproduction guide](doc/reproducible_result.md)
- [Workflow diagram](doc/workflow_dag.md)
- [Analysis scripts](scripts)

```text
R/                          model, analysis and plotting functions
  frozen_source/            code snapshots for archived results
config/                     analysis settings and input paths
data/                       prepared-data archive
  raw/                      downloaded study inputs
  reference/                genome and motif files
  processed/                prepared sequence windows
  splits/                   training and test partitions
doc/                        reproduction guide and workflow diagram
renv/                       R dependency setup
scripts/                    numbered analysis stages and run commands
tests/                      automated checks
results/
  final_results/
    figures/
      main/                 combined low-data and full-data figure
      training_cv/          validation performance and tuning
      low_data/             learning curves and per-draw results
      chromosome_checks/    exploratory chromosome comparisons
    tables/                 combined and experiment-specific results
  runs/reference/           saved analysis used to rebuild results
    cv/                     low-data and full-data tuning records
    low_data/               held-out scores across training draws
    full_data/              full-training models and held-out scores
    comparisons/            fixed-motif and retuning comparisons
    preprocessing/          sequence and split checks
    provenance/             seed, input hashes and software versions
  comparison/               original cross-validation tables
  final_evaluation/          original low-data outputs and checks
  history/                   original full-training figure and scores
```
