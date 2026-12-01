```mermaid
flowchart TB
  subgraph prep["1–3 · Shared inputs and sequence preparation"]
    data["K562 peaks · GRCh38 · fixed JASPAR CTCF motif"] --> split["Matched windows · QC · chromosome split"]
  end
  subgraph train["4–12 · Training chromosomes only"]
    low["Low data: 50–1,000 positives<br/>20 draws per size"] --> lf["Grouped CV within each draw<br/>Select, refit and freeze five models"]
    full["Full data: 35,763 positives<br/>One training set"] --> ff["Duplicate-aware grouped CV<br/>Select, refit and freeze five models"]
  end
  split --> low
  split --> full
  split -.-> hold["Reserved test chromosomes"]
  subgraph score["13–14 · Evaluation"]
    test["Score frozen models on both strands<br/>Check predictions · AUPRC and AUROC"]
  end
  lf --> test
  ff --> test
  hold -.-> test
  test --> report["15–16 · Main results<br/>Low-data curves and full-data estimates"]
```
