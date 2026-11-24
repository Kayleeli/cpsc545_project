# bayesian models

The two models use posterior means with the fixed JASPAR base probabilities as external prior information. They keep the existing symmetric smoothing, so `kappa = 0` recovers each current baseline. The strengths for the two models can differ.

For the PWM, the posterior probability at position i is `(count_i(b) + a + kappa_pwm * q_i(b)) / (N + 4*a + kappa_pwm)`, where `a` is `pwm_pseudocount` and `q` is the normalized external motif.

For the dinucleotide model, each conditional row uses `(count_i(previous, b) + d + kappa_dinucleotide * q_(i+1)(b)) / (row_total + 4*d + kappa_dinucleotide)`, where `d` is `dinucleotide_pseudocount`. The first-base distribution uses the same formula with the first-position counts and `q_1`. The prior is independent of the previous base; dependence comes from the training transition counts.

Use raw training counts in these formulas. The JASPAR matrix is normalized before use; its original count totals are not the shrinkage strength. Positive symmetric smoothing keeps unseen transition rows defined, including at zero shrinkage. Large strengths approach the external motif probabilities. These are posterior-mean models, not sampled posterior ensembles.

From aligned training instances, call `fit_bayesian_pwm()` or `fit_bayesian_dinucleotide()`. Pass the fitted object and equal-length sequence windows to `score_bayesian_model()` to scan all offsets on both strands. Scoring uses the same background likelihood ratio as the existing models.

For a full training-partition fit, supply both strengths explicitly:

```sh
Rscript scripts/08_fit_bayesian_models.R 10 10
```

The numbers above are an execution example, not selected parameters. Choose each strength using training CV before using the saved models for final evaluation. The script supports `CTCF_CONFIG`, checks the motif checksum and training membership, and reads only `train.rds`. It saves the PWM and dinucleotide objects under `paths.models/bayesian`, including the prior, strength, background, raw counts and training provenance.

This implements the two model estimators and their scoring. Automatic CV selection and final-test evaluation are separate workflow stages. The existing comparison scripts and their result tables are unchanged.
