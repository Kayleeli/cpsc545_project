# Configuration

Scripts read `config/config.yaml` from the repository root. Set the environment variable `CTCF_CONFIG` to point to a separate YAML file with the same structure. Paths are relative to the current working directory. Keep input and output paths together in each analysis configuration.

| Keys | Types and roles |
| --- | --- |
| `encode.experiment`, `peak_file`, `md5`, `bytes` | Strings and integer pin the release and expected contents |
| `genome.assembly`, `fasta`, `url`, `archive_md5`, `md5` | GRCh38 identifier, local FASTA, download URL, upstream archive hash and optional local FASTA hash |
| `jaspar.motif_id`, `url`, `md5` | Versioned PFM ID, download URL and pinned MD5 |
| `seed` | Nonnegative integer for reproducible sampling and chromosome partitioning |
| `positive.method`, `window_length` | Summit and midpoint method and positive odd window length |
| `negative.strategy`, `gc_tolerance`, `candidates_per_positive` | Grid strategy, absolute GC fraction tolerance in [0, 1], positive integer sampling budget multiplier |
| `motif_length`, `pwm_pseudocount`, `dinucleotide_pseudocount`, `background`, `mixture_weights` | Integer motif length, positive additive count per base, positive named A/C/G/T frequencies summing to one, and a nonempty list of distinct weights in [0, 1] |
| `split.train`, `split.test` | Fractions in (0, 1) summing to one |
| `paths` | Directories for inputs and outputs |

The peak file, assembly and motif ID are provenance choices. Window length, negative matching tolerance and budget, seed, partition target, uniform background, smoothing and mixture weights are prespecified provisional analysis choices.

```r
source("R/data_processing.R")
cfg <- read_config("config/config.yaml")
```

`shrinkage_kappa` is a list of finite nonnegative Dirichlet prior concentrations. The default grid includes the exact zero-concentration limit and positive concentrations from 0.1 to 1000.

| Evaluation keys | Purpose |
| --- | --- |
| `evaluation.sizes`, `repetitions`, `folds` | Distinct positive integer training sizes, repetition count and grouped fold count |
| `evaluation.lambda`, `shrinkage_kappa` | Distinct numeric tuning candidates for mixture and Bayesian shrinkage |
| `evaluation.batch` | Positive integer windows scored in one shared encoding batch |
| `paths.evaluation`, `paths.figures`, `paths.tables` | Output roots for analysis checkpoints and reporting |

The full design uses 20 deterministic seeds following the base seed and fixed 50, 100, 250, 500 and 1000 positive/negative pair counts. The synthetic smoke mode overrides size, folds, repetitions and grids, uses no ENCODE inputs, and writes in a separate output directory.
