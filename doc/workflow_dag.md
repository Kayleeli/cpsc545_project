# Scientific workflow

Steps 1 through 4 are complete: all five models have training CV, selected settings,
frozen refits and reserved-test evaluations. Step 5 figures and the final report remain.

See [the run record](../results/final_evaluation/README.md) for results and
[the evaluation protocol](final_evaluation.md) for reproduction commands.

```mermaid
flowchart TB
    subgraph A["1. Input data"]
        inputs["ENCODE K562 peaks<br/>GRCh38 reference<br/>Fixed JASPAR CTCF motif"]
    end

    subgraph B["2. Sequence preparation"]
        prep["Positive windows and GC-matched negatives<br/>QC, overlap groups and duplicate checks"]
        split["Chromosome-based train/test split"]
        prep --> split
    end

    subgraph C["3. Training and CV - training data only (complete)"]
        train["Shared training subsamples<br/>Same groups and folds for all models"]

        subgraph CV["Grouped 5-fold CV"]
            align["Align fold-training positives<br/>using the fixed JASPAR motif"]

            subgraph M["Fit five models on fold-training data"]
                pwm["PWM<br/>Independent bases"]
                dinuc["Dinucleotide<br/>Adjacent-base dependencies"]
                mix["Probability mixture<br/>PWM + dinucleotide"]
                bpwm["Bayesian PWM<br/>Bases shrunk toward JASPAR"]
                bdinuc["Bayesian dinucleotide<br/>Initial base and transitions<br/>shrunk toward JASPAR"]
            end

            score["Score validation folds<br/>AUROC and AUPRC"]
            align --> M --> score
        end

        freeze["Select settings using CV<br/>Refit on the training subsample<br/>Freeze models<br/>(complete)"]
        train --> CV --> freeze
    end

    subgraph T["Separate test set"]
        test["Reserved test chromosomes<br/>No shared regions or duplicate windows<br/>Never used for fitting<br/>Never used for motif or parameter selection"]
    end

    subgraph D["4. Final evaluation - complete"]
        evaluate["Frozen models and reserved test windows<br/>Scan both DNA strands<br/>Calculate AUROC and AUPRC"]
    end

    subgraph E["5. Results - remaining"]
        results["Compare models across training sizes<br/>Final figures and report"]
    end

    inputs --> prep
    split --> train
    split --> test
    freeze --> evaluate
    test --> evaluate
    evaluate --> results

    classDef input fill:#f7f1e5,stroke:#a3844d,color:#231b18
    classDef prep fill:#f1ede9,stroke:#675243,color:#231b18
    classDef model fill:#faeee5,stroke:#a85017,color:#231b18
    classDef evaluation fill:#eff0f6,stroke:#838baa,color:#231b18
    classDef holdout fill:#eaf3ed,stroke:#47765a,color:#231b18
    classDef output fill:#f6ebe7,stroke:#722710,color:#231b18

    class inputs input
    class prep,split,train,align prep
    class pwm,dinuc,mix,bpwm,bdinuc model
    class score,freeze,evaluate evaluation
    class test holdout
    class results output
```
