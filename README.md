# LROT

**Ligand–Receptor-Guided Optimal Transport for Spatial Transcriptomics Serial-Section Alignment**

[中文说明](README_zh.md) · [Quick start](#quick-start) · [Align your sections](#align-your-sections) · [Reproduce the analyses](#reproduce-the-analyses) · [Citation](#citation)

## Graphical abstract

![LROT combines non-LR expression, within-section geometry and directed ligand–receptor compatibility. Iterative transport updates produce a soft plan for coordinate projection and sequential stacking.](docs/graphical-abstract.png)

## Overview

LROT aligns two tissue sections by assigning each source spot a distribution of weights over target spots. It combines expression similarity, directed ligand–receptor (LR) compatibility and within-section geometry in an entropy-regularized fused Gromov–Wasserstein (FGW) model. The solver runs on a CPU without neural network training.

**What does the prior change?** Compare the same sections with and without LR guidance. Setting `gamma=0` gives the matched soft FGW baseline. Both fits use the same expression mask, geometry and solver. This comparison is useful when several orientations fit the geometry equally well. Row entropy measures how concentrated a match is. Assess anatomical accuracy separately using annotations.

[Method and scoring](docs/method.md) · [Numerical implementation](paper_protocol/binding.py) · [LR evidence](docs/lr_resources.md)

## Quick start

From the repository root, use Python 3.10.11 to check the files and inspect a result. These two commands use only the Python standard library and the bundled records.

```bash
python -B tools/verify_repository_package.py
python -B revision_analyses/paired_accuracy.py
```

The first command checks the file inventory, data and source hashes, and local documentation links. The second compares the 30 pairs in [File S2](supplementary_files/Supplementary_File_S2_synthetic_seed_pairs.csv) with the stored Figure 3 scores. It reads existing scores without fitting a model.

| Expected result in the controlled four-region simulation | Value |
|---|---:|
| Pairs with higher / lower accuracy under LROT | 24 / 6 |
| Mean accuracy difference, LROT minus soft FGW | +0.140 |
| Median difference | +0.056 |

These historical fits used the full prior. Only the designated LR genes carried regional enrichment in the four-region simulation. In the [six-region simulation](figures/supplement/inputs/S8.json), LROT and soft FGW had similar mean accuracy. On the [four cortical pairs](figures/supplement/inputs/S18_table_values.json), LROT at `gamma=0.1` reduced row entropy in all four comparisons with soft FGW. Layer accuracy rose in one pair and fell in three.

## Align your sections

Use a separate Python 3.10.11 environment. The [alignment dependencies](docs/environments/alignment.txt) include `openpyxl` to read the prior workbook. The [environment guide](docs/clean_environment.md) lists separate profiles for plotting and comparator training.

```bash
python -m pip install -r docs/environments/alignment.txt
python -B revision_analyses/prior/priors.py --smoke-output ../lrot-example
```

The example fits four spots per section for each species and checks both marginal sums. Choose a new output directory outside the repository for each run.

For your own data, prepare two dense spot-by-gene arrays with identical, unique gene symbols in the same order. Supply a two-column coordinate array in spot order for each section. This example uses the recommended human prior.

```python
from paper_protocol.binding import bind
from revision_analyses.prior.priors import fit_recommended

source = {"expr": expr_a, "coords": xy_a, "gene_names": genes}
target = {"expr": expr_b, "coords": xy_b, "gene_names": genes}
solver = bind("../lrot-human")
plan, loss = fit_recommended(solver, source, target, species="human", gamma=0.1)

weights = plan / plan.sum(axis=1, keepdims=True)
mapped_xy = weights @ xy_b
```

Each row of `mapped_xy` gives the projected location of one source spot. Fitting requires no labels. For layer voting, supply target labels. To measure layer accuracy, also supply source labels. See the [input conventions and worked examples](revision_analyses/prior/README.md#inspect-or-use-the-recommended-prior).

### Choose the prior

For new analyses, `fit_recommended` reads `Reduced_priors` from [File S1](supplementary_files/LROT_Supplementary_Tables_S11_S12.xlsx). It omits *NTNG1*–*NTRK2* in humans and *Ntng1*–*Ntrk2* in mice because direct binding remains unverified. To reproduce a reported fit, use the prior specified for that analysis.

| Species | Full worksheet | Full pairs | Recommended pairs | Genes excluded from the expression cost in both fits |
|---|---|---:|---:|---:|
| Human | `S12_human` | 68 | 67 | 115 |
| Mouse | `S11_mouse` | 61 | 60 | 109 |

Keep at least one gene outside the full exclusion list. The [weight-selection guide](revision_analyses/gamma/README.md) explains how to choose `gamma` from expression agreement when labels are unavailable.

## Reproduce the analyses

| Task | Start here | Data or output |
|---|---|---|
| Check orientation and regional accuracy | [Four-region simulations](revision_analyses/orientation/README.md) | [File S2](supplementary_files/Supplementary_File_S2_synthetic_seed_pairs.csv) and the orientation sheets in File S5 |
| Compare full and reduced priors | [Mouse and human fits](revision_analyses/prior/README.md) · [Full-scale cortex](revision_analyses/prior/README.md#full-scale-comparison) | [File S1](supplementary_files/LROT_Supplementary_Tables_S11_S12.xlsx) and [File S5](supplementary_files/Supplementary_File_S5_revision_analyses.xlsx) |
| Inspect parameters, timing and memory | [Benchmark procedures](revision_analyses/benchmarks/README.md) | [File S3](supplementary_files/Supplementary_File_S3_parameter_index.csv) · [File S4](supplementary_files/Supplementary_File_S4_parameter_records.csv) · File S5 |
| Trace a figure to its inputs | [Figure sources](revision_analyses/figure_index.md) · [Rendering commands](docs/figure_entrypoints.md) | Archived images and plot inputs in [figures/](figures/) |

The [running guide](RUN_REPRO.md) separates numerical fits, scoring saved outputs and exporting archived figures. The figure index explains where the revised artwork differs from those exports. See [verification scope](docs/release_readiness.md) for the checks available for each case.

**Data.** The repository includes [Files S1–S5](supplementary_files/), [fixed GO/MGI resources](data/go/README.md) and selected [saved results](lrot_output/). Obtain raw tissue inputs and CellChatDB binaries separately using the [data guide](data/README.md) and [external resource instructions](docs/external_resources.md).

## Citation

Linyu Zhang, Jingwen Zhang, Haixiong Li and Haohua Wang. *LROT: Ligand–Receptor-Guided Optimal Transport for Spatial Transcriptomics Serial-Section Alignment* [software].

- **Original release** · [v1.0.1](https://github.com/huazi8112/LROT/tree/v1.0.1) is archived on Zenodo under [10.5281/zenodo.23529394](https://doi.org/10.5281/zenodo.23529394).
- **Updated analyses** · Cite the software using [CITATION.cff](CITATION.cff) and report the Git commit you used. The original archive predates the [additional analyses](revision_analyses/README.md).

## License

The LROT code is available under the [MIT License](LICENSE). Third-party data and software retain their [original terms and attribution](docs/external_resources.md).
