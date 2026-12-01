```mermaid
flowchart TB
  subgraph A["1. Inputs and sequence preparation · scripts 01–03"]
    inputs["ENCODE K562 CTCF peaks · GRCh38 · JASPAR MA0139.1"]
    split["101 bp peak windows and GC-matched controls<br/>Quality checks · chromosome-based split"]
    inputs --> split
  end

  subgraph B["2. Training chromosomes only · scripts 04–12"]
    models["Fixed JASPAR alignment · five models<br/>PWM · dinucleotide · probability mixture<br/>Bayesian PWM · Bayesian dinucleotide"]
    low["Low data · scripts 06–10<br/>50, 100, 250, 500 and 1,000 positives<br/>20 draws per size · grouped five-fold CV per draw"]
    full["Full data · scripts 11–12<br/>35,763 positives · one training set<br/>Duplicate-aware grouped five-fold CV"]
    freeze["Select settings by validation AUPRC<br/>Refit on each training draw or the full training set<br/>Freeze all models before test scoring"]
    models --> low --> freeze
    models --> full --> freeze
  end

  hold["Separate held-out test set<br/>17,882 windows across six reserved chromosomes"]

  subgraph C["3. Held-out evaluation · scripts 13–14"]
    score["Score both DNA strands with frozen models<br/>Calculate AUPRC and AUROC"]
    check["Audit partitions and predictions<br/>Score the fixed JASPAR reference"]
    score --> check
  end

  report["4. Final results · scripts 15–16<br/>Combined performance figure · CV figures<br/>Low-data and full-data tables"]

  split --> models
  split -.-> hold
  freeze --> score
  hold -.-> score
  check --> report

  style hold fill:#e6f4ec,stroke:#4f9a72,color:#1d4630
```
