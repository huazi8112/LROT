# Selecting a guidance weight from non-LR expression agreement

The candidate grid is 0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3 and 0.5. Selection uses the largest weight whose non-LR expression correlation is at least the baseline correlation minus 0.01. It is undefined if the baseline correlation is undefined. Regional labels enter the subsequent evaluation of accuracy and ARI.

From the release root, replay the rule using the stored candidate correlations for the five realistic simulations and two Br5292 comparisons:

```bash
python -B revision_analyses/gamma/validate_gamma.py select --output ../analysis-output/gamma-selection
```

This command reads **Gamma candidates** and **Br5292 gamma** in the included File S5 workbook. Use `--file-s5 PATH` to specify its location. The tissue replay uses the archived pair-specific correlations at their supplied three-decimal precision. It needs no external expression matrices. The two Br5292 pairs share the middle section.

To regenerate the five simulated pairs (seeds 73001–73005), fit both sections with the published solver for each weight, and apply the same rule:

```bash
python -B revision_analyses/gamma/validate_gamma.py fit --output ../analysis-output/gamma-fits
```

For a one-seed run, add `--seed 73001` and use a fresh output path. The simulated sections have 1,000 spots each and 150 genes, with a 5° rotation and a batch effect of 0.15. The control panel comprises 20 genes sampled with seed 123 from the shared non-LR genes. Expression agreement is the Pearson correlation across source spots between the mean control-gene expression and the target control expression transported back through the row-normalized coupling. The full simulation run performs 40 numerical fits. The archived solver checkpoints, its input identities and each control gene list are retained. Reconstructing the tissue inputs or refitting tissue couplings is outside this simulation command.

Both modes write `candidate_values.csv`, `selected_values.csv` and `protocol.json` to a new directory outside the release. Compare the five selected weights and paired evaluation scores with File S5, **Gamma selections**. Compare the tissue selections with the **Selected** column in **Br5292 gamma**. The rule constrains loss of expression agreement and makes no guarantee about anatomical accuracy.

