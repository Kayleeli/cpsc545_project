# Scientific workflow

This diagram shows the intended workflow. Both Bayesian model estimators are implemented. Automatic parameter selection and refitting after CV, and final evaluation are still planned stages.

![Scientific workflow with five models and a separate test partition](workflow_dag.png)

The PNG is rendered directly from the Mermaid source below using neutral group
backgrounds, a white canvas and double resolution. The renderer does not rearrange
the diagram by hand.

Install the diagram renderer once (Node.js and npm required):

```sh
npm install --global @mermaid-js/mermaid-cli@11.4.2
```

Regenerate the PNG from the repository root:

```sh
Rscript --vanilla scripts/render_workflow.R
```

To use an existing Chrome or Edge installation, set `MERMAID_BROWSER` to its
executable path before running the script. A local CLI installation can also be
used by setting `MERMAID_CLI_JS` to its `src/cli.js` path. These settings stay on
your computer and are not saved in the diagram.

<details>
<summary>Editable Mermaid source</summary>

```mermaid
flowchart TB
    subgraph A["1. Input data"]
        inputs["ENCODE K562 peaks<br/>GRCh38 reference<br/>Fixed JASPAR CTCF motif"]
    end

    subgraph B["2. Sequence preparation"]
        prep["Positive windows<br/>GC-matched negatives"]
        qc["Quality control<br/>Overlap grouping<br/>Duplicate checks"]
        split["Chromosome-based train/test split"]
        prep --> qc --> split
    end

    subgraph C["3. Training and CV — training data only"]
        train["Training chromosomes<br/>Shared subsamples for all models"]
        align["Align positives using fixed JASPAR motif"]

        subgraph M["Five-model comparison"]
            pwm["PWM<br/>Independent base probabilities"]
            dinuc["Dinucleotide<br/>Adjacent-base dependencies"]
            mix["Probability mixture<br/>Combines PWM and dinucleotide"]
            bpwm["Bayesian PWM<br/>Base probabilities shrunk toward JASPAR"]
            bdinuc["Bayesian dinucleotide<br/>Transitions shrunk toward JASPAR"]
        end

        cv["Grouped 5-fold CV<br/>Fit on fold-training data<br/>Score on validation data"]
        freeze["Select settings using CV<br/>Refit on the training subsample<br/>Freeze models"]

        train --> align --> M --> cv --> freeze
    end

    subgraph T["Separate test set"]
        test["Reserved test chromosomes<br/>No shared regions<br/>No duplicate windows across train and test<br/>Not used for fitting<br/>Not used for parameter selection"]
    end

    subgraph D["4. Final evaluation"]
        evaluate["Frozen models<br/>Reserved test windows<br/>Scan both DNA strands<br/>Calculate AUROC and AUPRC"]
    end

    subgraph E["5. Results"]
        compare["Compare models across training sizes"]
        report["Figures<br/>Tables"]
        compare --> report
    end

    inputs --> prep
    split --> train
    split --> test
    freeze --> evaluate
    test --> evaluate
    evaluate --> compare

    classDef input fill:#f7f1e5,stroke:#A3844D,color:#231b18
    classDef prep fill:#f1ede9,stroke:#675243,color:#231b18
    classDef model fill:#faeee5,stroke:#A85017,color:#231b18
    classDef evaluation fill:#eff0f6,stroke:#838BAA,color:#231b18
    classDef holdout fill:#eaf3ed,stroke:#47765A,color:#231b18
    classDef output fill:#f6ebe7,stroke:#722710,color:#231b18

    class inputs input
    class prep,qc,split,train,align prep
    class pwm,dinuc,mix,bpwm,bdinuc model
    class cv,freeze,evaluate evaluation
    class test holdout
    class compare,report output

```

</details>
