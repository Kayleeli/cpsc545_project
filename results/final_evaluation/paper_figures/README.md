# Paper figure options

Use `main_comparison.pdf` for the main paper. PDF keeps text and lines sharp when resized; matching SVGs and 300 dpi PNGs are also provided. All model colors use Triglav, with distinct symbols and line styles.

| Figure | Suggested use |
| --- | --- |
| [Main comparison](main_comparison.pdf) | Compact two-panel AUPRC and AUROC figure across all training sizes |
| [Model panels](model_panels.pdf) | Supplement or presentation: each model highlighted against gray comparison curves |
| [Individual repetitions](repetitions_1000.pdf) | Show training-sample variability at 1,000 positives without relying on error bars alone |

## Suggested captions

**Main comparison.** Reserved-test AUPRC (A) and AUROC (B) for five models across training sizes. Points show means and error bars show one sample SD across 20 training repetitions. Training size uses a logarithmic axis; metric axes are zoomed. All repetitions reuse the same balanced test cohort of 17,882 windows. SD describes training-sample variability, not independent-test uncertainty or a confidence interval.

**Model panels.** Reserved-test AUPRC across training sizes, highlighting one model in each panel. Gray curves show the remaining models. All panels use identical axes. Points show means and bars show one sample SD across 20 training repetitions; training size is logarithmic. The same test cohort is reused throughout.

**Individual repetitions.** Reserved-test performance for models fitted using 1,000 training positives. Each point represents one of 20 prespecified training repetitions; black horizontal marks show means. Horizontal offsets separate points and encode no additional quantity. Repetitions share the same test cohort and are not independent test experiments. Metric axes are zoomed.

## Reproduction

From the repository root, run `Rscript scripts/13_paper_figures.R`.
The script verifies saved input hashes and only reads existing summary and metric tables. It does not fit models, scan sequences, select settings or change the original report. Figure choice is a presentation decision, not model selection. Model-control explanations remain in `doc/final_results.md`.

The code uses short functions, a comment block above each function, and one blank line between functions. No extra plotting packages are required.
