# Running the analyses

[中文](RUN_REPRO_zh.md) · [Quick start](README.md#quick-start) · [Method and scoring](docs/method.md)

For the additional analyses, follow the [analysis index](revision_analyses/README.md) and use [Files S1–S5](supplementary_files/). For a figure, check its [source and revision notes](revision_analyses/figure_index.md) before using the [archived rendering commands](docs/figure_entrypoints.md).

Use Python 3.10.11 and run commands from the repository root. The [alignment example](README.md#align-your-sections), [plotting and training profiles](docs/clean_environment.md) and [research dependency inventory](requirements.txt) serve different purposes. Full STAligner training also needs the sources and versions specified in [its environment record](provenance/f3_staligner/environment.json).

## 1. Prepare and check inputs

[data/README.md](data/README.md) lists dataset identifiers, access pointers, paths and checksum scope. Keep raw tissue inputs and CellChatDB binaries outside the public package. Fixed GO/MGI files are included in `data/go/`. For external tissue inputs, use a data root containing `cancer_data/` and `dlpfc_data/`:

```text
python tools/verify_repository_package.py
python tools/verify_inputs.py --dataset go --data-root .
python tools/verify_inputs.py --list
python tools/verify_inputs.py --dataset breast --dataset dlpfc --data-root "<data-root>"
python tools/verify_inputs.py --dataset cellchat --resource-dir "<authorized-resource-directory>"
python tools/verify_manifest.py
```

Choose only the datasets needed for a run. Missing or changed files fail the input check. Newly inventoried hashes identify available local bytes; they do not recover missing historical acquisition records. CellChatDB resources remain separately supplied; follow the recorded upstream GPL-3 notice and fixed preparation recipe.

## 2. Export or redraw figures

Output directories must be new and outside the repository. Replace placeholders with actual paths.

```text
python figures/render_current.py --list
python figures/render_supplement.py --list
python figures/render_current.py --mode asset --output-dir "<new-main-assets-directory>"
python figures/render_supplement.py --mode asset --output-dir "<new-supplement-assets-directory>"
python figures/render_current.py --figure F3 --mode records --output-dir "<new-F3-drawing-directory>"
python figures/render_supplement.py --figure S4 --mode records --output-dir "<new-S4-drawing-directory>"
```

Asset mode exports all eight main or 23 supplementary archived images without solving. Records mode draws supported figures from pinned saved inputs; it is not a new numerical experiment. Main figures default to records mode. Figure/input hashes are checked before use. See [supplementary modes](figures/supplement/README.md) and the [figure index](lrot_output/FIGURE_INDEX.md).

S4A uses retained four-decimal summaries and preserves B/C pixels. S19B uses a saved transport plan and ordered coordinates/labels; the archived image supplies protected pixels outside the redrawn B interior. Font/runtime differences can affect drawing bytes. Compare the output against the archived image for that case.

## 3. Reproduce numerical cases

Use `paper_protocol/` for revised numerical execution; explicit legacy modes remain historical. Keep inputs, precision, seeds and solver binding fixed.

```text
python experiments/supp/synthetic_seed_robustness.py --verify-only
python experiments/supp/synthetic_seed_robustness.py --run --solver revalidated --output-dir "<new-30-pair-directory>"
python experiments/reproduce_f3_staligner.py --mode verify --output-dir "<new-F3-score-directory>"
python experiments/reproduce_f3_staligner.py --mode train --output-dir "<new-F3-training-directory>"
python experiments/run_real_visium.py --solver revalidated --input-h5 "<mouse-H5>" --output-dir "<new-mouse-directory>"
python experiments/validate_f5_protocol.py --repo-root . --data-dir "<DLPFC-directory>" --output-dir "<new-F5-directory>"
```

The 30-pair `--run` performs 60 fresh solves without checkpoint reuse. F3 `verify` scores saved embeddings; `train` performs complete deterministic training and rejects changed external source/dependency bindings. F5 performs four accepted solves for the Br5292 case. Mouse uses measured expression, generated grid coordinates and imposed perturbations; region accuracy is not applicable. Its revised float16-to-float32 input protocol is unchanged.

F2 curves: `python figures/reconstruct_f2_curves_current.py --output-dir "<new-F2-directory>"`. Four 80-update diagnostic histories are calculated; the separate 123-value trace is retained, not claimed freshly reproduced. F7 preparation/execution and scoring bindings are documented in [the case guide](provenance/f7_prospective/README.md).

## 4. Interpret results

The [case-by-case checks](docs/release_readiness.md) distinguish fresh fits, rescoring and figure export. The [original comparison records](docs/comparator_verification.md) cover the comparator runs and GO analysis. The [sample alias table](data/dlpfc_sample_aliases.json) links older run names to cortical section IDs. Use the [package checks](docs/repository_upload.md) to inspect the repository inventory.

## External resources

See [fixed resource preparation](docs/external_resources.md) for the CellChatDB source and the recipe for the six STAligner training files. These files have separate terms and source identifiers. Record the exact dependency environment used for a comparison.
