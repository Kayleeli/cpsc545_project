# Run the CTCF analysis

## Clone and set up

- Install Git and R 4.5.0. Make sure `Rscript` is on the terminal PATH
- Use PowerShell or Git Bash. Run all commands from the repository root
- The original results used R 4.5.0

```sh
git clone https://github.com/Kayleeli/cpsc545_project.git
cd cpsc545_project
Rscript --version
Rscript -e 'renv::restore(prompt = FALSE)'
```

- Package versions are pinned in `renv.lock`
- The project hides the known package-built-under-R-4.5.3 notice when running R 4.5.0. Other warnings and errors remain visible
- Wait for each command to finish successfully before running the next

## Running with the saved results

- To skip training and test scoring, open `results/final_evaluation/`:
  - `training_cv/` and `selected_parameters.csv`: CV results and selected settings
  - `test_evaluation/`: final test metrics and summaries
  - `report/`: comparison tables and figures
  - `report_figures/`: current Arial figures at 183 mm wide, in PDF, SVG, 600 dpi PNG and LZW-compressed TIFF
  - `paper_figures/`: earlier figure layouts, kept for comparison
  - `validation_checks/`: QC and exploratory checks
- Viewing these files does not require R, the genome or model training

To rebuild the tables and figures, set the results folder. Choose one command:

**PowerShell**

```powershell
$env:CTCF_FINAL_DIR = 'results/final_evaluation'
```

**Git Bash**

```bash
export CTCF_FINAL_DIR='results/final_evaluation'
```

Then run:

```sh
Rscript scripts/12_report_results.R
Rscript scripts/13_paper_figures.R
```

- These commands use saved metrics without retraining or rescoring
- Prepared inputs are bundled in `data/prepared_data.zip`. The genome, fitted models and prediction caches are not bundled; script 14 needs locally generated models and caches

## Run the full analysis

### Check the environment

```sh
Rscript tests/testthat.R
```

- Continue once the checks pass
- Allow at least 8 GB of free disk space and internet access for the downloads

### Use the bundled inputs or prepare them from scratch

- To skip download and sequence preparation, extract `data/prepared_data.zip` from the repository root using one of the commands below
- The ZIP includes prepared windows, train/test splits, split membership, ENCODE peak data/metadata, the JASPAR motif and input provenance. File checksums are in `data/prepared_data_manifest.json`
- Extract into a fresh clone so existing inputs are not overwritten. Then continue with scripts 04-09
- The genome is excluded. Download it only when regenerating the sequences with scripts 01-03

**PowerShell**

```powershell
Expand-Archive -LiteralPath data/prepared_data.zip -DestinationPath .
```

**Git Bash**

```bash
unzip -n data/prepared_data.zip -d .
```

### Prepare the data from scratch: scripts 01-03

```sh
Rscript scripts/01_download_data.R --download-genome
Rscript scripts/02_prepare_sequences.R
Rscript scripts/03_create_splits.R
```

- Inputs: ENCODE K562 CTCF peaks (`ENCFF843VHC`), JASPAR motif (`MA0139.1`) and GRCh38/hg38
- The uncompressed genome is about 3.27 GB. Download and sequence preparation can take time
- Expected output: 44,704 positive and 44,704 GC-matched negative 101-bp windows
- The chromosome split contains 71,526 training windows and 17,882 test windows, balanced by class
- A warning about nine invalid summit offsets is expected; those windows use peak midpoints
- Keep the pinned data sources and checksums if a download fails. Resolve access errors before continuing

### Train models and run CV: scripts 04-09

- Scripts 04-05 fit the PWM and dinucleotide models on the full training set
- Scripts 06-08 run training-data CV for the empirical models, mixture and Bayesian models
- Script 09 selects standalone Bayesian strengths from CV and fits the full-training Bayesian models
- The commands for 06-07 use the original text-sorting setting so training samples match the reference run. If `English_Canada.utf8` is unavailable, resolve that before continuing

```sh
Rscript scripts/04_train_pwm.R
Rscript scripts/05_train_dinucleotide_markov.R
Rscript -e 'Sys.setlocale("LC_COLLATE", "English_Canada.utf8"); source("scripts/06_compare_pwm_dinucmarkov.R")'
Rscript -e 'Sys.setlocale("LC_COLLATE", "English_Canada.utf8"); source("scripts/07_combined_evaluation.R")'
Rscript scripts/08_compare_bayesian_models_cv.R
Rscript scripts/09_train_bayesian_models.R
```

- Models go into `results/models/`; CV results go into `results/comparison/`
- These scripts write to those folders. For another baseline run, use a separate config with fresh `paths.models` and `paths.comparison` values, selected through `CTCF_CONFIG`

### Select settings and freeze models: script 10

- The saved analysis is in `results/final_evaluation/`
- For a fresh full run, use a new folder so the saved analysis stays intact. The commands below use `results/new_run/`; script 10 creates it
- Choose one command and keep the setting for scripts 10-14

**PowerShell**

```powershell
$env:CTCF_FINAL_DIR = 'results/new_run'
```

**Git Bash**

```bash
export CTCF_FINAL_DIR='results/new_run'
```

```sh
Rscript scripts/10_select_refit_freeze.R
```

- Script 10 checks the outputs from 04-09 and selects settings from saved CV results. It does not repeat CV
- It then trains the final models using all examples in each training sample and freezes them before test access
- Scripts 04, 05 and 09 fit models using the full training set. Script 10 fits new models using each smaller sample size for the final comparison.

### Evaluate the test set: script 11

```sh
Rscript scripts/11_evaluate_frozen_models.R
```

- This scores the reserved test windows using the frozen models
- The test set is never used to train models or choose settings

### Generate tables, figures and checks: scripts 12-14

```sh
Rscript scripts/12_report_results.R
Rscript scripts/13_paper_figures.R
Rscript scripts/14_validate_results.R
```

- Fresh-run outputs go into `results/new_run/` when using the commands above. The existing saved outputs remain in `results/final_evaluation/`
- Repetition and chromosome-effect figures are generated for every configured training size, not only 1,000. Current report figures are exported as PDF, SVG, 600 dpi PNG and LZW-compressed TIFF
- Repetition plots show individual training runs and their means. Chromosome plots show exploratory effects relative to PWM; their intervals are conditional on the fixed fits and are not multiplicity adjusted
- Script 14 checks cached predictions and adds the fixed-motif reference and exploratory chromosome analysis
- Script 13 writes the main report figures; script 14 adds the report chromosome figures. Both use the shared theme in `R/figure_theme.R`
- Training-run error bars are 95% t intervals conditional on the fixed data. Chromosome figures retain the paired-bootstrap intervals. CV-choice panels show individual settings without mean intervals
- Learning curves include a dashed fixed-JASPAR PWM baseline on the same test windows. Script 14 creates its scores and finalizes these curves; script 13 can rebuild them once those scores exist
- Regression lines are descriptive trends against log10 training size, not new predictive models or significance tests. The fixed reference has no training-run interval

### Check the outputs

The table shows the existing saved outputs. A fresh full run writes the same structure under `results/new_run/` instead of `results/final_evaluation/`.

| Location | Expected files |
| --- | --- |
| `data/processed/` and `data/splits/` | Prepared windows, train/test RDS files and split membership |
| `results/models/` | PWM, dinucleotide and Bayesian full-training fits |
| `results/comparison/` | CV tables, Bayesian CV manifest and `cv_inputs.json` |
| `results/final_evaluation/` | Selected parameters, protocol, frozen manifests, model bundles and hash catalog |
| `results/final_evaluation/training_cv/` | Verified CV snapshots and upstream training record |
| `results/final_evaluation/test_evaluation/` | Test metrics, summary, partition audit, manifest and prediction caches |
| `results/final_evaluation/report/` | Comparison tables, learning curves, paired differences and CV selection figures |
| `results/final_evaluation/report_figures/` | Repetitions, paired differences, descriptive learning trends, CV choices and chromosome effects |
| `results/final_evaluation/validation_checks/` | Chromosome metrics/intervals, QC, reference scores, effect figures and audit manifest |

- For a fresh run, check the folder set in `CTCF_FINAL_DIR`
- The revised 04-14 sequence has been checked with a small synthetic dataset under R 4.5.0. A fresh-clone full-data replay of this revised sequence has not been verified

### Runtime notes

- Genome download and preparation can be slow, especially when splitting the genome into chromosome files on Windows
- The earlier combined CV/refitting run took about 7 minutes. CV now runs in 06-08; the revised split workflow has not been timed end to end
- Script 11 took about 14 minutes and was the longest model-analysis stage in that replay
- Full-training fits in 04-05 and 09 add time beyond that earlier timing
- Script 12 is quick. Script 13 can take a few minutes when exporting every figure at 600 dpi. Script 14 takes longer because it checks predictions and scores the reference motif

### Keep the comparison fixed

- Keep uncompressed raw inputs and binary model files local. The bundled prepared-input ZIP is the shared copy
- Do not use the inspected test results to change the motif, split or parameter grids
- Current report figures use 95% t intervals across training samples. Earlier layouts may show SD bars. Chromosome bootstrap intervals are exploratory, not biological-replicate uncertainty
