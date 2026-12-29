# Four-region orientation of the 30 controlled pairs

Run the commands from the release root, using a new output location outside the release. The simulator, the frozen feature and region design, the archived 42/123 reference arrays, the seed registry, the solver binding and File S2 are included. No tissue data are needed.

To check the eight symmetries, ties and mixed-sector fixtures, then verify the solver binding, File S2 seed registry and reference input arrays without fitting:

```bash
python -B revision_analyses/orientation/score_orientation.py --self-test
python -B revision_analyses/orientation/reconstruct.py --check-inputs --output ../analysis-output/orientation-input-check
```

To regenerate all 60 couplings and classify the 30 seed pairs:

```bash
python -B revision_analyses/orientation/reconstruct.py --output ../analysis-output/controlled-plans
python -B revision_analyses/orientation/score_orientation.py --plans ../analysis-output/controlled-plans --output ../analysis-output/orientation
```

For a single pair, pass `--start 2 --stop 2` to the reconstruction command and `--replicate 2` to the scorer, using new output paths. The optional `--file-s2` specifies another location for the same published reference CSV. Reruns use the bound solver and the original controlled-simulation prior at γ = 0 and 0.1. The initial outer cap is 120 and the binding retains the original restart and numerical acceptance rules. Each pair manifest links to its dense plans, input identities and convergence diagnostics in the specified plan directory. Keep this directory together if moving it.

The scorer reconstructs the jittered coordinates, verifies both coordinate and region-label hashes, reverses the known target rotation and translation, and scores all eight square symmetries about (10, 10) using the full transport plan. For the winning symmetry, a strict majority in each source quadrant must vote for the corresponding target quadrant. Ties and mixed quadrants are reported as unresolved. Each accepted plan must reproduce its File S2 accuracy. For pair 2 the scorer additionally checks the retained numerical reference for both methods. The 42/123 reference pair verifies the generator and is excluded from the 30-pair comparison.

`orientation_fits.json` contains distances, vote matrices and quadrant-level support. `orientation_by_plan.csv` lists the classification and score for each arm. `orientation_summary.json` records class counts, transitions and the replicate numbers included. A complete run can be compared with File S5 worksheets **Orientation**, **Orientation votes** and **Orientation distances**. An intentional subset is identified by `complete_registered_series: false`.

