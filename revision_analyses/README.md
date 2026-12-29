# Analyses for the revised LROT study

Run the commands from the repository root. The original study scripts, frozen figure exports and solver fingerprint retain their historical configurations. This directory provides the additional analyses reported in the revised manuscript.

For the 19 figures revised in the manuscript and online Supporting Material, see the [figure source index](figure_index.md). It identifies the archived plots, the inputs for checking the results and the changes to the final artwork.

| Analysis | Entry point | Result to compare |
|---|---|---|
| Paired regional accuracy on 30 controlled pairs | `python -B revision_analyses/paired_accuracy.py` | File S2 and Table S16, including the median paired difference and two-sided Wilcoxon test |
| Global orientation of the four-region maps | [Reconstruction and scoring](orientation/README.md) | File S5, sheets `Orientation`, `Orientation votes` and `Orientation distances` |
| Matched full and reduced prior fits | [Mouse and human cortical refits](prior/README.md) | File S1 (`Reduced_priors`) and File S5 (`Mouse prior`, `Cortex prior`, `Cortex prior effects`, `Prior contributors`) |
| Full-scale DLPFC refits | [Fixed expression mask and paired prior omission](prior/README.md#full-scale-comparison) | File S5, sheet `Full_scale` |
| Selection of the guidance weight from non-LR expression | [Guidance-weight analysis](gamma/README.md) | File S5, sheets `Gamma candidates`, `Gamma selections` and `Br5292 gamma` |
| Retrospective configuration selection, parameter records and resource measurements | [Configurations and timing procedures](benchmarks/README.md) | Files S3–S4 and the configuration and timing sheets of File S5 |

The paired-accuracy command uses the Python standard library. It checks the seed order and the two accuracy values against the archived Figure 3 data, works in integer counts of correct spots, and uses average ranks for tied absolute differences. It should return 24 positive and six negative differences, a median difference of 0.056, and Wilcoxon W = 82 with two-sided P = 0.0013119653. The orientation analysis uses the fitted transport plans and the known simulation geometry.

## Files and inputs

The [five supplementary files](../supplementary_files/) are the copies accompanying the revised study. File S1 gives the full and reduced mouse and human LR lists. File S2 contains the registered pairs and their accuracies. File S3 indexes experimental settings. File S4 lists configuration records. File S5 contains the results used to check the revision analyses.

The original numerical environment is documented in [requirements.txt](../requirements.txt). Commands that read Excel workbooks also require `openpyxl`. The individual guides specify external inputs and additional dependencies for each method. Computation on recorded scores, fresh solver calls and timed training calls answer different questions. The reported memory values and wall times refer to the measurement windows and hardware specified in File S5.
