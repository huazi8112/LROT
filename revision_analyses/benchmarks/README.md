# Configuration selection, parameter records and computational resources

Run the commands below from the package root, using a local Python environment. The score and parameter analyses use files included in the package. The fitting commands require the numerical environment or method source specified below.

## Leave-one-seed-out selection

```sh
python -B revision_analyses/benchmarks/heldout_folds.py --verify-s5
```

For each of 20 realistic simulations, the program withholds one seed, chooses a configuration using mean accuracy across the other 19 seeds, and scores the chosen configuration on the held-out seed. It compares FGW with LROT at γ = 0.1, and PASTE2 KL with PASTE2 Euclidean. Each seed contributes 1,000 source spots. Integer correct-spot counts resolve exact ties deterministically in favor of the first configuration. The program reads the seed-level Figure S8 data and checks the original shared-solver records and comparator score archive. It then compares all 20 rows, including training differences and test accuracies, with the *Configuration folds* sheet in File S5. Add `--output folds.csv` to save the 11 columns. The expected mean held-out accuracies are 0.74045 (LROT selected in all 20 folds) and 0.70060 (PASTE2 KL selected in all 20 folds).

## Experiment settings

```sh
python -B revision_analyses/benchmarks/parameter_records.py
```

The program rebuilds the 45-row curated experiment-family index in File S3 from its driver declarations and the available source paths. It reconstructs the 388 per-record entries in File S4 from solver diagnostics and comparator JSON files, then compares every data field with the supplied CSVs. The records cover 282 shared-solver, 19 PASTE and 87 PASTE2 configurations. A package default cannot establish the parameters used in an individual historical call. The 106 external records retain `NR` for an unrecorded numerical stopping tolerance, and 87 PASTE2 records retain `NR` for an unrecorded iteration cap. Use `--family-output s3.csv --output s4.csv` to write new copies.

## Resource observations in File S5

```sh
python -B revision_analyses/benchmarks/resource_table.py
```

This command reads three worksheets in File S5 and tabulates the recorded simulation (realistic seed 42) and cortical (Br5292 151507–151508) observations. RSS is the sampled peak process resident set during the timed call, rounded to whole MiB (2²⁰ bytes). Runtime is shown to two decimals. The two STAligner entries cover model training. The other entries cover a bound solver call or a native package alignment call. `--output resources.csv` writes the five-method comparison to a new file. Workbook comparison and extraction require `openpyxl`.

## Fresh timing runs

The commands below each invoke one method in a fresh process, except the linked four-pair cortical refit. Use a new output directory outside the package for each run. Runtime depends on hardware, operating system and software versions. Each time and memory figure in File S5 is a single observation for its stated method, input and timing scope. The monitored process is polled every 10 ms during the measured call. Data loading and final scoring occur outside this interval. The scripts record the operating system’s process-lifetime peak when available.

### Transport methods

```sh
python -B revision_analyses/benchmarks/measure_alignment.py simulation
python -B revision_analyses/benchmarks/measure_alignment.py simulation --method LROT --check-protocol --out ../benchmark-check-lrot
python -B revision_analyses/benchmarks/measure_alignment.py simulation --method LROT --measure --out ../benchmark-sim-lrot
```

Without a measurement flag the first command verifies the SHA-256 identity of the included simulation arrays. The protocol check rebuilds the LR strength, checks the arrays, gene order, numerical parameters and solver fingerprint against the recorded seed-42 identity, and stops before optimization. With `--measure`, FGW and LROT call the same bound numerical solver with two numerical threads. The LROT timer excludes LR strength preparation, which is recorded separately. The program checks the fitted plan's marginal errors, region accuracy and outer iteration count, and writes `measurement.json` alongside solver evidence. Use `--method FGW` for the matched comparison. Numerical dependencies are listed in the root environment records. Timing also requires `psutil` and `threadpoolctl`.

For PASTE and PASTE2, supply the parent of the local, hash-matched `PASTE/` and/or `PASTE2/` source directories. The archived source versions and dependencies are described in `provenance/comparator_audit/environment.json`. The program checks the implementation and helper hashes before importing them. Simulation runs use their package-specific KL configurations and observe the native loss history to count completed conditional-gradient steps.

```sh
python -B revision_analyses/benchmarks/measure_alignment.py simulation --method PASTE2 --source-dir /path/to/comparator-sources --measure --out ../benchmark-sim-paste2
python -B revision_analyses/benchmarks/measure_alignment.py 151507-151508 --inputs /path/to/prepared/151507-151508
python -B revision_analyses/benchmarks/measure_alignment.py 151507-151508 --inputs /path/to/prepared/151507-151508 --method PASTE --source-dir /path/to/comparator-sources --measure --out ../benchmark-cortex-paste
```

For the two Br5292 cortical pairs, the [DLPFC refit](../prior/README.md) prepares `A.npz` and `B.npz` from the registered raw study files and measures the FGW, full-prior and reduced-prior fits. The comparator command checks the ordered expression arrays, gene names, spot barcodes, layer labels and transformed fit coordinates against their reference hashes. The historical cortical comparator timer did not capture iteration counts. File S5 attributes those counts to separate matched runs.

### STAligner

```sh
python -B revision_analyses/benchmarks/measure_staligner.py simulation --check-inputs
python -B revision_analyses/benchmarks/measure_staligner.py tissue --check-inputs
```

These checks verify the prepared graph/PCA input and score the archived embeddings against the ordered labels (simulation accuracy 0.930, cortical accuracy 0.586). They use NumPy, SciPy and scikit-learn. For a new training measurement, use the pinned package versions and local STAligner source identified in `provenance/f3_staligner/environment.json`. Set `PYTHONHASHSEED=0` before launching Python. In PowerShell, use:

```powershell
$env:PYTHONHASHSEED = '0'
python -B revision_analyses/benchmarks/measure_staligner.py simulation --source-dir /path/to/staligner-parent --out ../benchmark-sim-staligner --measure
```

The source directory must contain `STAligner/`. Run the same command with `tissue` and a new output directory for Br5292 151507–151508. Omit `--measure` for the full environment/source preflight. The fit uses one CPU thread and the registered 500 pretraining and 500 joint optimization steps. It times the training-function call on the prepared graph and PCA, saves the new embedding, counts completed optimizer steps, and compares the resulting nearest-neighbor labels and accuracy with the archived run.

