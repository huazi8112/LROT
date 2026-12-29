# Prior ablation and recommended prior

These entry points reproduce the four sampled DLPFC comparisons and the mouse perturbation used to assess removal of the unsupported NTNG1–NTRK2 entry. For new analyses, `fit_recommended` reads the reduced prior directly from [Supporting File S1](../../supplementary_files/LROT_Supplementary_Tables_S11_S12.xlsx). The historical scripts retain their study settings.

| Species | Full worksheet | Full pairs | Pairs in `Reduced_priors` | Exclusion mask in both arms |
|---|---|---:|---:|---:|
| Human | `S12_human` | 68 | 67 | 115 human symbols |
| Mouse | `S11_mouse` | 61 | 60 | 109 mouse symbols |

The reader checks each retained entry's coefficient, position in the original worksheet and mask size. Both fits exclude the gene symbols in the **full** worksheet from the expression-only cost. Removing an entry changes the directed compatibility score and its normalization. Genes belonging only to the omitted entry continue to be excluded from the expression channel.

`fit_recommended` requires at least one input gene outside this full exclusion mask to compute the expression cost. Supply finite, real-valued matrices with at least one spot per section. Before computing LR products, the helper converts integer counts to float64 and float16 expression values to float32. It preserves float32 and float64 inputs. With a nonzero LR weight, a warning distinguishes missing ligand–receptor pairs from a constant LR score. In either case the LR term provides no positional information.

The human scoring function used by both the tissue scripts and `fit_recommended` returns zero normalized strength when every source–target pair has the same score (Eq. 2). A constant matrix therefore contributes zero LR cost. Scores with positive range use the original min–max calculation. The frozen F7 reference records the earlier source-file hash; its input check also accepts the constant-score fix and still requires an exact match to the recorded LR matrix.

Run the commands below from the package root. Both refit drivers require Python assertions. Use the default interpreter settings without `-O`, `-OO` or `PYTHONOPTIMIZE`. They use the existing Python numerical environment and `openpyxl` to read S1. The bound numerical solver also uses NumPy, SciPy, Matplotlib and threadpoolctl. The cortical fits use Scanpy and its HDF5 reader, scikit-learn for ARI and psutil for memory observations. Use an appropriate new output directory outside the package for each command that takes an output path.

## Inspect or use the recommended prior

```text
python -B revision_analyses/prior/priors.py
python -B revision_analyses/prior/priors.py --smoke-output ../prior-four-spot-check
```

The first command checks S1 and prints the study counts. The second also fits one four-spot unlabelled example per species. It checks the accepted balanced plan, marginal errors and absence of annotation-derived scores. The examples exercise the interface only.

For your own aligned feature matrices, pass dense expression arrays with spots in rows and identical, unique gene symbols in the same column order. Use human or mouse gene-symbol casing as applicable. Each section needs a two-column coordinate array in matching spot order. The following code uses prepared arrays `source_expression`, `source_xy`, `target_expression`, `target_xy` and `genes` from your dataset.

```python
from paper_protocol.binding import bind
from revision_analyses.prior.priors import fit_recommended, load_priors

full_human, recommended_human, expression_mask = load_priors("human")
source = {"expr": source_expression, "coords": source_xy, "gene_names": genes}
target = {"expr": target_expression, "coords": target_xy, "gene_names": genes}
wrapper = bind("../my-human-section-fit")
plan, loss = fit_recommended(wrapper, source, target, species="human", gamma=0.1)
```

Choose `gamma` for the analysis before fitting. The optional `region_labels` vector in each dictionary uses the same nonnegative integer class codes across sections and affects retrospective scoring. Leave the vector absent or set it to `None` for an unlabelled section. When either section lacks labels, the helper passes two all-zero placeholder vectors in copies of the inputs because the archived wrapper hashes these fields. Its scoring function then returns row entropy and `annotation_metrics_available: false`. It produces no regional accuracy, ARI or same-layer mass. The caller's dictionaries are preserved.

## Reproduce the mouse comparison

The packaged expression and generated-coordinate arrays are in `lrot_output/arrays/lrot_data_real_visium.npz`. To check the six input array identities, full-prior strength matrix, solver fingerprint and S1 masks without fitting, run

```text
python -B revision_analyses/prior/refit_mouse.py --check-inputs --out ../mouse-input-check
```

For both fits, run

```text
python -B revision_analyses/prior/refit_mouse.py --out ../mouse-prior-fits
```

Read `study.json` after its status reaches `both_accepted`. The `fits` entries `full` and `omit_Ntng1_Ntrk2` contain metrics, ranked contributors, plan and strength hashes, and convergence checks. The direct comparison of these two newly fitted plans is in `direct_recomputed_plan_comparison`. The plan bundled with the source archive has its own comparison fields. Compare the new fits to the **Mouse prior** and **Prior contributors** worksheets of [Supporting File S5](../../supplementary_files/Supplementary_File_S5_revision_analyses.xlsx). In the study, mean row entropy changed from 0.3174 to 0.3149 nats and expression transport cost from 0.00694 to 0.00689. All 1,000 source spots retained their highest-weight target.

## Reproduce the four cortical comparisons

Supply the parent of a `dlpfc_data/` directory containing the 13 external files named in [the input manifest](../../data/input_files.json). For each of the six sections, stage the spatialLIBD filtered 10x HDF5 count matrix as `{sample}_filtered_feature_bc_matrix.h5` and the HumanPilot coordinate file as `{sample}_tissue_positions_list.txt`. The coordinate file has six comma-separated fields without a header. The shared `barcode_level_layer_map.tsv` has three tab-separated columns in barcode, sample ID and layer order. Preserve the downloaded bytes and use the sample-prefixed local names. The [data guide](../../data/README.md) gives the upstream paths. The driver verifies byte sizes and SHA-256 hashes before reading the sections and makes no network requests. Replace the example data root with the actual parent on your machine.

```text
python -B revision_analyses/prior/refit_dlpfc.py --data-root ../external-inputs --check-inputs
python -B revision_analyses/prior/refit_dlpfc.py --data-root ../external-inputs --out ../cortex-prior-fits
```

The driver samples 1,000 labelled spots per section for the four pairs 151507–151508, 151508–151509, 151669–151670 and 151670–151671. Three arms are fitted for each pair in fresh processes: full prior, reduced prior and matched zero-guidance FGW. The input-order and array checks, normalizations, original 115-symbol expression mask and numerical acceptance tests follow the study protocol. Each pair directory includes the inputs and intermediate results. Allow disk space for expression matrices, transport plans and numerical evidence. A failed run leaves its directory for inspection; a new invocation takes a fresh output path.

The final `dlpfc_refits.json` contains `comparisons` and `observations`. Compare the results with the **Cortex prior**, **Cortex prior effects** and **Prior contributors** worksheets of File S5. At the precision shown there, the full/reduced layer accuracies were 0.555/0.555, 0.455/0.452, 0.690/0.689 and 0.756/0.758, respectively. Timing and memory depend on the machine, package versions and sampling interval. Absolute process RSS is sampled every 10 ms during each numerical solve; the OS lifetime peak is also recorded when available.


## Full-scale comparison

The [five fits](fullscale_results.json) use all 4,221 labelled source spots in section 151507 and all 4,381 labelled target spots in section 151508 (Br5292). This pair contains the spots used in the sampled comparison. It is not an additional donor or independent replicate. Figure S9 and the projection in Figure S19 retain the original plans. The `Full_scale` worksheet of File S5 reports the paired sensitivity analysis.

Use the same numerical environment as for the sampled cortical fits. Run these commands in order from the repository root. Supply the directory containing both sections' count matrices and position files and the common layer map. The preparation step requires a new output path outside the repository. Keep that path for all five subsequent commands. Run sequentially to limit memory use. The outputs include input arrays and transport plans. Keep those files local.

```sh
python -B revision_analyses/prior/refit_fullscale.py --raw ../external-inputs/dlpfc_data --out ../fullscale prepare
python -B revision_analyses/prior/refit_fullscale.py --out ../fullscale full10
python -B revision_analyses/prior/refit_fullscale.py --out ../fullscale omit10
python -B revision_analyses/prior/refit_fullscale.py --out ../fullscale fgw
python -B revision_analyses/prior/refit_fullscale.py --out ../fullscale full05
python -B revision_analyses/prior/refit_fullscale.py --out ../fullscale omit05
```

The driver checks the five raw file hashes, applies the original ordering (seeds 42 and 99) and target transformation, and checks the arrays against the archived Figure S9 identities. The original driver label Br8325 is a historical alias for this pair, as documented in [the sample mapping](../../data/dlpfc_sample_aliases.json). The verified solver, 115-gene exclusion mask, spot order and parameters stay fixed within each comparison. The reduced fits remove NTNG1–NTRK2, then rebuild and rescale the compatibility matrix. At zero weight there is a single shared soft FGW reference.

Compare each arm's `validated.json` with `results` in [fullscale_results.json](fullscale_results.json). The reference arms check the archived input keys and all four scores (absolute tolerance 1e-7). Only the three original configurations are Figure S9 references. For each omission, `changed` counts source spots whose predicted layer differs from the corresponding full fit. The counts `gained` and `lost` omit switches between two incorrect layers. Ranks in `prepared` use the coefficient times the two marginal expression sums before normalization or fitting. They do not estimate the effect of removing an entry. The historical parameter records in Files S3–S4 remain unchanged.
