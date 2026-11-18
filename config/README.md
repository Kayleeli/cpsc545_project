# Configuration

The `config/config.yaml` file defines the input references, sequence preparation settings, model parameters, evaluation settings, and file paths used in the analysis.

## 1. Input Data and References

| Parameter            | Default                            | Purpose                              | Rationale                                                    |
| -------------------- | ---------------------------------- | ------------------------------------ | ------------------------------------------------------------ |
| `encode.experiment`  | `ENCSR000DWE`                      | ENCODE experiment identifier         | Identifies the selected K562 CTCF experiment                 |
| `encode.peak_file`   | `ENCFF843VHC`                      | ENCODE peak file identifier          | Specifies the peak dataset used to identify positive regions |
| `encode.md5`         | `58222b6f11836bebf802919942dd9933` | Expected peak file checksum          | Supports verification of downloaded file integrity           |
| `encode.bytes`       | `702428`                           | Expected peak file size in bytes     | Provides an additional check of file completeness            |
| `genome.assembly`    | `GRCh38`                           | Reference genome assembly            | Specifies the genome used for sequence extraction            |
| `genome.fasta`       | `data/reference/hg38.fa`           | Local reference FASTA path           | Identifies the reference sequence file                       |
| `genome.url`         | UCSC hg38 FASTA URL                | Reference genome download source     | Specifies the source of the GRCh38 FASTA                     |
| `genome.archive_md5` | `1c9dcaddfa41027f17cd8f7a82c7293b` | Expected compressed archive checksum | Supports verification of the downloaded genome archive       |
| `genome.md5`         | `null`                             | Optional local FASTA checksum        | No checksum is specified for the decompressed FASTA          |
| `jaspar.motif_id`    | `MA0139.1`                         | JASPAR CTCF motif identifier         | Specifies the external reference motif                       |
| `jaspar.md5`         | `6a3646a4117f2e86bac009175bf8ed55` | Expected motif file checksum         | Supports verification of the downloaded motif                |
| `jaspar.url`         | JASPAR API URL                     | Motif download source                | Specifies where to retrieve MA0139.1                         |

## 2. Sequence Preparation

| Parameter                          | Default                    | Purpose                                         | Rationale                                                                                                               |
| ---------------------------------- | -------------------------- | ----------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------- |
| `seed`                             | `2026`                     | Random seed                                     | Supports reproducible random operations                                                                                 |
| `positive.method`                  | `summit_midpoint_fallback` | Positive sequence centering strategy            | Uses peak summits when available and peak midpoints as a fallback                                                       |
| `positive.window_length`           | `101`                      | Positive sequence length in base pairs          | Provides 50 bp on either side of the center, allowing the 19-bp motif to occur at different positions within the window |
| `negative.strategy`                | `same_chromosome_gc_grid`  | Negative sequence sampling strategy             | Aims to reduce chromosome and GC-content differences between positive and negative sequences                            |
| `negative.gc_tolerance`            | `0.05`                     | Maximum absolute GC-content difference          | Allows a difference of up to 5 percentage points, balancing matching stringency and candidate availability              |
| `negative.candidates_per_positive` | `40`                       | Negative candidate sampling budget per positive | Provides multiple candidates for identifying suitable GC-matched negative sequences                                     |

## 3. Motif Model Parameters

| Parameter                  | Default                                              | Purpose                                | Rationale                                                                                              |
| -------------------------- | ---------------------------------------------------- | -------------------------------------- | ------------------------------------------------------------------------------------------------------ |
| `motif_length`             | `19`                                                 | Motif length in base pairs             | Matches the 19 positions of JASPAR MA0139.1                                                            |
| `pwm_pseudocount`          | `1`                                                  | PWM additive smoothing                 | Prevents zero nucleotide probabilities when observations are sparse                                    |
| `dinucleotide_pseudocount` | `0.5`                                                | Dinucleotide additive smoothing        | Reduces zero probabilities for unobserved adjacent-nucleotide combinations                             |
| `background`               | `{A: 0.25, C: 0.25, G: 0.25, T: 0.25}`               | Background nucleotide frequencies      | Uses a uniform background distribution as a consistent scoring reference                               |
| `mixture_weights`          | `[0.5]`                                              | PWM–dinucleotide mixture weight        | Specifies equal contributions from the two probability models                                          |
| `shrinkage_kappa`          | `[0, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 500, 1000]` | Candidate Bayesian shrinkage strengths | Covers no shrinkage through strong prior influence to examine the effect of external motif information |

## 4. Data Split

| Parameter     | Default | Purpose             | Rationale                                             |
| ------------- | ------- | ------------------- | ----------------------------------------------------- |
| `split.train` | `0.8`   | Training proportion | Allocates a target of 80% of observations to training |
| `split.test`  | `0.2`   | Test proportion     | Reserves a target of 20% for independent evaluation   |

## 5. Evaluation Parameters

| Parameter                | Default                     | Purpose                        | Rationale                                                                                               |
| ------------------------ | --------------------------- | ------------------------------ | ------------------------------------------------------------------------------------------------------- |
| `evaluation.sizes`       | `[50, 100, 250, 500, 1000]` | Training sample sizes          | Evaluates model performance across increasing data availability, with emphasis on limited training data |
| `evaluation.repetitions` | `20`                        | Number of repeated evaluations | Supports assessment of performance variability across repeated runs                                     |
| `evaluation.folds`       | `5`                         | Cross-validation fold count    | Balances validation efficiency and computational cost                                                   |
| `evaluation.lambda`      | `[0, 0.25, 0.5, 0.75, 1]`   | Candidate mixture weights      | Covers PWM-only, dinucleotide-only, and intermediate combinations                                       |
| `evaluation.batch`       | `128`                       | Evaluation batch size          | Controls the number of sequences processed per batch to manage computational resources                  |

## 6. Input and Output Paths

| Parameter          | Default           | Purpose                 |
| ------------------ | ----------------- | ----------------------- |
| `paths.raw`        | `data/raw`        | Raw input data          |
| `paths.reference`  | `data/reference`  | Reference files         |
| `paths.processed`  | `data/processed`  | Processed sequence data |
| `paths.splits`     | `data/splits`     | Data partitions         |
| `paths.models`     | `results/models`  | Model outputs           |
| `paths.evaluation` | `results/metrics` | Evaluation results      |
| `paths.figures`    | `results/figures` | Generated figures       |
| `paths.tables`     | `results/tables`  | Generated tables        |
