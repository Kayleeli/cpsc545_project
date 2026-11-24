# Scientific workflow

This diagram shows the intended workflow. Both Bayesian model estimators are implemented. Automatic parameter selection and refitting after CV, and final evaluation are still planned stages.

![Scientific workflow with five models and a separate test partition](workflow_dag.png)

The PNG is rendered directly from the Mermaid source below using neutral group
backgrounds, a white canvas and triple resolution. The renderer does not rearrange
the diagram by hand.

The compact layout fits a portrait report page at about 16 cm wide and 21 cm
high, leaving room for a caption. Keep the image aspect ratio when resizing.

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
    inputs["<b>1. Input data</b><br/>ENCODE K562 peaks<br/>GRCh38 reference<br/>Fixed JASPAR CTCF motif"]
    prep["<b>2. Sequence preparation</b><br/>Positive windows and GC-matched negatives<br/>QC, overlap groups and duplicate checks<br/>Chromosome-based train/test split"]
    train["<b>3. Training and CV</b><br/>Training chromosomes only<br/>Shared subsamples and fixed JASPAR alignment<br/><br/><b>Five models</b><br/>PWM: independent base probabilities<br/>Dinucleotide: adjacent-base dependencies<br/>Mixture: combines PWM and dinucleotide<br/>Bayesian PWM: bases shrunk toward JASPAR<br/>Bayesian dinucleotide: initial base and transitions<br/>shrunk toward JASPAR<br/><br/>Grouped 5-fold CV<br/>Fit fold-training rows and score validation rows<br/>Select settings with CV, refit and freeze"]
    test["<b>Separate test set</b><br/>Reserved chromosomes<br/>No shared regions or duplicate windows<br/>Never used for fitting<br/>Never used for motif or parameter selection"]
    evaluate["<b>4. Final evaluation</b><br/>Frozen models + reserved test windows<br/>Scan both DNA strands<br/>AUROC and AUPRC"]
    results["<b>5. Results</b><br/>Compare models across training sizes<br/>Figures and tables"]
    inputs --> prep
    prep --> train
    prep --> test
    train --> evaluate
    test --> evaluate
    evaluate --> results
    classDef input fill:#f7f1e5,stroke:#A3844D,color:#231b18
    classDef prep fill:#f1ede9,stroke:#675243,color:#231b18
    classDef training fill:#faeee5,stroke:#A85017,color:#231b18
    classDef evaluation fill:#eff0f6,stroke:#838BAA,color:#231b18
    classDef holdout fill:#eaf3ed,stroke:#47765A,color:#231b18
    classDef output fill:#f6ebe7,stroke:#722710,color:#231b18
    class inputs input
    class prep prep
    class train training
    class evaluate evaluation
    class test holdout
    class results output

```

</details>
