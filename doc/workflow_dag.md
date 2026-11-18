# Scientific workflow

```mermaid
flowchart TB
    subgraph A["1. Input data"]
        peaks["ENCODE K562 peaks"]
        genome["GRCh38 reference"]
        motif["JASPAR CTCF motif"]
    end

    subgraph B["2. Sequence prep"]
        windows["Positive windows + GC-negatives"]
        qc["QC & overlap grouping"]
        split["Chromosome-based split"]
    end

    subgraph C["3. Training & CV"]
        sample["Training subsamples"]
        cv["Grouped 5-fold CV"]
        align["Motif alignment"]
        
        subgraph models["Model Architecture"]
            direction TB
            pwm["PWM"]
            dinuc["Dinucleotide"]
            mix["Probability mixture"]
            bayes["Bayesian shrinkage"]
        end
        
        score["5-fold CV scoring"]
        refit["Select hyperparameters & refit"]
    end

    subgraph D["4. Evaluation"]
        held["Frozen test set"]
        scan["Score both DNA strands"]
        metrics["AUROC & AUPRC"]
    end

    subgraph E["5. Results"]
        summary["Compare models"]
        report["Figures & tables"]
    end

    %% Pipeline connections
    peaks --> windows
    genome --> windows
    windows --> qc --> split
    
    split --> sample --> cv
    split --> held --> scan
    
    cv --> align
    motif --> align
    
    %% Model fitting and dependencies
    align --> pwm
    align --> dinuc
    align --> bayes
    pwm --> mix
    dinuc --> mix
    
    %% All models connect to CV scoring
    pwm --> score
    dinuc --> score
    mix --> score
    bayes --> score
    
    score --> refit --> scan
    scan --> metrics --> summary --> report

    %% Design System and Typography Styling
    classDef input fill:#f7f1e5,stroke:#A3844D,color:#231b18
    classDef prep fill:#f1ede9,stroke:#675243,color:#231b18
    classDef model fill:#faeee5,stroke:#A85017,color:#231b18
    classDef eval fill:#eff0f6,stroke:#838BAA,color:#231b18
    classDef output fill:#f6ebe7,stroke:#722710,color:#231b18

    class peaks,genome,motif input
    class windows,qc,split,sample,align prep
    class pwm,dinuc,mix,bayes model
    class cv,refit,held,scan,metrics,score eval
    class summary,report output

    %% Font optimization for clean editor rendering
    style A font-family:system-ui,-apple-system,sans-serif;
    style B font-family:system-ui,-apple-system,sans-serif;
    style C font-family:system-ui,-apple-system,sans-serif;
    style D font-family:system-ui,-apple-system,sans-serif;
    style E font-family:system-ui,-apple-system,sans-serif;
```
