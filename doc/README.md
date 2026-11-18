# Draft documentation: Finished Input data and sequence prep

Run all commands from the repository root.

## 1. Requirements

Install the following before starting:

- Git
- R
- Internet connection for downloading reference data
- At least 8 GB of available disk space (more recommended)

R package dependencies are managed using `renv.lock`.

## 2. Clone the Repository (S00)

```bash
git clone https://github.com/Kayleeli/cpsc545_project.git
cd cpsc545_project
```

Restore the R environment:

```bash
Rscript -e 'renv::restore(prompt = FALSE)'
```
A `project is out-of-sync` warning may also appear. This does not prevent the environment from being restored successfully.

## 3. Run Initial Tests (S01)

```bash
Rscript tests/testthat.R
```

Expected: Tests complete without failures.

## 4. Download Reference Data (S02)

```bash
Rscript scripts/01_download_data.R --download-genome
```

This downloads:

- ENCODE K562 CTCF peaks (`ENCFF843VHC`)
- JASPAR CTCF motif (`MA0139.1`)
- GRCh38/hg38 reference genome

The reference genome is approximately 3.27 GB uncompressed.

Check that the files exist:

```bash
ls -lh data/raw/
ls -lh data/reference/
```
Only save it locally (don't commit it, it's too big)

## 5. Prepare DNA Sequences (S03)

```bash
Rscript scripts/02_prepare_sequences.R
```

This generates 101-bp DNA windows containing:

- Positive sequences centered on CTCF peaks
- GC-matched negative sequences sampled outside ENCODE peaks

Expected output from the reference run:

```text
negative positive
   44704    44704
```

Generated file:

```text
data/processed/windows.rds
```

On Windows, processing may take additional time because the genome is temporarily divided into chromosome files.

## 6. Create Train/Test Split (S04)

```bash
Rscript scripts/03_create_splits.R
```

Expected output from the reference run:

```text
        negative positive
  test      8941     8941
  train    35763    35763

Achieved training fraction 0.8000
```

Generated files:

```text
data/splits/
├── train.rds
├── test.rds
└── membership.tsv
```

The dataset is divided into approximately 80% training and 20% testing, with equal positive and negative counts.

## 7. Verify Chromosome Separation

Run the following command to confirm that no chromosome appears in both training and testing sets:

```bash
python - <<'PY'
import csv

chromosomes = {"train": set(), "test": set()}

with open("data/splits/membership.tsv", newline="") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        chromosomes[row["split"]].add(row["chromosome"])

overlap = chromosomes["train"] & chromosomes["test"]

print("Training chromosomes:", sorted(chromosomes["train"]))
print("Testing chromosomes:", sorted(chromosomes["test"]))
print("Shared chromosomes:", len(overlap))

assert not overlap, f"Chromosome overlap detected: {overlap}"
PY
```

Expected:

```text
Shared chromosomes: 0
```

## Notes

- Run scripts in order: `01_download_data.R` → `02_prepare_sequences.R` → `03_create_splits.R`
- Do not commit downloaded FASTA files or generated RDS files (it's too big + also in gitignore)
- A warning about nine invalid peak summit offsets is expected in the reference run; those summits are replaced with peak midpoints
