# Scientific workflow

The five models and their training CV are implemented. Selecting settings, final
refitting and evaluation on the reserved test set are planned.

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

    subgraph C["3. Training and CV - training data only"]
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

        freeze["Select settings using CV<br/>Refit on the training subsample<br/>Freeze models<br/>(planned)"]
        train --> CV --> freeze
    end

    subgraph T["Separate test set"]
        test["Reserved test chromosomes<br/>No shared regions or duplicate windows<br/>Never used for fitting<br/>Never used for motif or parameter selection"]
    end

    subgraph D["4. Final evaluation - planned"]
        evaluate["Frozen models and reserved test windows<br/>Scan both DNA strands<br/>Calculate AUROC and AUPRC"]
    end

    subgraph E["5. Results"]
        results["Compare models across training sizes<br/>Figures and tables"]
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
