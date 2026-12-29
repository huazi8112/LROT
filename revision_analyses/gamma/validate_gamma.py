"""Refit the five realistic seed pairs or replay label-free selection from File S5."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
FILE_S5 = ROOT / "supplementary_files/Supplementary_File_S5_revision_analyses.xlsx"
SEEDS = tuple(range(73001, 73006))
GRID = (0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5)
DELTA = 0.01


def select(correlations):
    """Return the largest eligible weight. An undefined baseline gives no selection."""
    if set(correlations) != set(GRID):
        raise ValueError("Each case must contain exactly the eight registered guidance weights")
    baseline = correlations[0.0]
    if not math.isfinite(baseline):
        return None
    return max(g for g, r in correlations.items() if math.isfinite(r) and r >= baseline - DELTA)


def record_selection(case, rows):
    if len(rows) != len(GRID):
        raise ValueError(f"Missing or duplicate candidate rows for {case}")
    by_gamma = {row["gamma"]: row for row in rows}
    chosen = select({g: row["non_lr_correlation"] for g, row in by_gamma.items()})
    baseline = by_gamma[0.0]
    selected = by_gamma.get(chosen)
    return {"case": case, "selected_gamma": chosen, "baseline_r": baseline["non_lr_correlation"],
            "selected_r": selected["non_lr_correlation"] if selected else None,
            "baseline_accuracy": baseline["region_accuracy"],
            "selected_accuracy": selected["region_accuracy"] if selected else None,
            "baseline_ARI": baseline["ARI"], "selected_ARI": selected["ARI"] if selected else None}


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def workbook_rows(workbook, sheet, first_column):
    rows = workbook[sheet].values
    header = next((row for row in rows if first_column in row), None)
    if header is None:
        raise ValueError(f"Missing header in {sheet}")
    for row in rows:
        values = {key: value for key, value in zip(header, row) if key is not None}
        if values.get(first_column) is not None:
            yield values


def replay(file_s5):
    from openpyxl import load_workbook

    workbook = load_workbook(file_s5, data_only=True, read_only=True)
    groups = {}
    try:
        for row in workbook_rows(workbook, "Gamma candidates", "Seed"):
            case = str(row["Seed"])
            groups.setdefault(case, []).append({"case": case, "gamma": row["Candidate γ"],
                "non_lr_correlation": row["Control Pearson r"], "region_accuracy": row["Region accuracy"],
                "ARI": row["Adjusted Rand index"]})
        for row in workbook_rows(workbook, "Br5292 gamma", "Source section"):
            case = f"{row['Source section']}-{row['Target section']}"
            groups.setdefault(case, []).append({"case": case, "gamma": row["Candidate γ"],
                "non_lr_correlation": row["Pair control r"], "region_accuracy": row["Pair accuracy"],
                "ARI": row["Pair ARI"]})
    finally:
        workbook.close()
    expected = set(map(str, SEEDS)) | {"151507-151508", "151508-151509"}
    if set(groups) != expected:
        raise ValueError("Expected five simulation seeds and both registered Br5292 pairs in File S5")
    return groups


def fit_seed(seed, out):
    sys.path.insert(0, str(ROOT))
    from paper_protocol.binding import bind
    wrapper = bind(out / f"fit_{seed}")
    from real_st_loader import RealisticSTGenerator
    import numpy as np
    from scipy.stats import pearsonr
    from sklearn.metrics import adjusted_rand_score

    pair = RealisticSTGenerator(n_spots_A=1000, n_spots_B=1000, n_genes=150, seed=seed).generate_paired_slices(
        rotation=5.0, batch_effect=0.15)
    x, y = pair.slice_A.to_dict(), pair.slice_B.to_dict()
    prior, _ = wrapper.core.compute_lr_strength_matrix(x, y, wrapper.core.LR_DB)
    shared = (set(x["gene_names"]) & set(y["gene_names"])) - set(wrapper.core.ALL_LR_GENES)
    controls = list(np.random.RandomState(123).choice(sorted(shared), 20, replace=False))
    za = x["expr"][:, [list(x["gene_names"]).index(g) for g in controls]].mean(axis=1)
    zb = y["expr"][:, [list(y["gene_names"]).index(g) for g in controls]].mean(axis=1)
    rows, votes = [], {}
    target_labels = np.asarray(y["region_labels"], dtype=int)
    target_votes = np.eye(target_labels.max() + 1)[target_labels]
    for gamma in GRID:
        plan, _ = wrapper.solver(x, y, prior, gamma=gamma, beta=0.3, alpha=0.5, max_iter=200, verbose=False)
        normalized = plan / plan.sum(axis=1, keepdims=True)
        correlation = float(pearsonr(za, normalized @ zb).statistic)
        rows.append({"case": str(seed), "gamma": gamma, "non_lr_correlation": correlation})
        votes[gamma] = (normalized @ target_votes).argmax(axis=1)
    # Selection consumes only expression correlations. Regional labels score the fitted plans afterwards.
    chosen = select({r["gamma"]: r["non_lr_correlation"] for r in rows})
    for row in rows:
        pred = votes[row["gamma"]]
        row["region_accuracy"] = float(np.mean(pred == x["region_labels"]))
        row["ARI"] = float(adjusted_rand_score(x["region_labels"], pred))
    (out / f"controls_{seed}.json").write_text(
        json.dumps({"seed": seed, "control_genes": controls, "selected_gamma": chosen}, indent=2) + "\n",
        encoding="utf-8")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    replay_cmd = commands.add_parser("select", help="Select from the candidate correlations stored in File S5")
    replay_cmd.add_argument("--file-s5", type=Path, default=FILE_S5)
    fit_cmd = commands.add_parser("fit", help="Generate realistic inputs and fit all eight weights for each seed")
    fit_cmd.add_argument("--seed", action="append", type=int, choices=SEEDS, help="Default: the five registered seeds")
    for cmd in (replay_cmd, fit_cmd):
        cmd.add_argument("--output", required=True, type=Path, help="New directory outside the release")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.exists() or out == ROOT or ROOT in out.parents:
        parser.error("--output must name a new directory outside the release")
    out.mkdir(parents=True)
    protocol = dict(mode=args.mode, candidate_grid=GRID, absolute_tolerance=DELTA, control_seed=123,
                    control_count=20, seed_panel=SEEDS, spots_per_section=1000, genes=150,
                    rotation_degrees=5.0, batch_effect=0.15, alpha=0.5, beta=0.3, initial_outer_cap=200)
    if args.mode == "select":
        groups = replay(args.file_s5)
        protocol["file_s5_sha256"] = hashlib.sha256(args.file_s5.read_bytes()).hexdigest()
    else:
        os.environ.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(out / "mpl"), OPENBLAS_NUM_THREADS="2",
                          MKL_NUM_THREADS="2", OMP_NUM_THREADS="2")
        seeds = list(dict.fromkeys(args.seed or SEEDS))
        protocol["requested_seeds"] = seeds
        groups = {str(seed): fit_seed(seed, out) for seed in seeds}
    selections = [record_selection(case, rows) for case, rows in groups.items()]
    write_csv(out / "candidate_values.csv", [row for rows in groups.values() for row in rows])
    write_csv(out / "selected_values.csv", selections)
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(selections)} case selections to {out}")


if __name__ == "__main__":
    main()

