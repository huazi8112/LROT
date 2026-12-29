"""Regenerate controlled couplings and retain accepted plans for orientation scoring."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
FILE_S2 = ROOT / "supplementary_files/Supplementary_File_S2_synthetic_seed_pairs.csv"
DRIVER = ROOT / "experiments/supp/synthetic_seed_robustness.py"


def write_json(path, data):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New directory outside the release")
    parser.add_argument("--file-s2", type=Path, default=FILE_S2)
    parser.add_argument("--check-inputs", action="store_true", help="Check the seed registry, solver binding, and frozen 42/123 generator archive without fitting")
    parser.add_argument("--start", type=int, default=1, help="First registered replicate (inclusive)")
    parser.add_argument("--stop", type=int, default=30, help="Last registered replicate (inclusive)")
    args = parser.parse_args()
    if not 1 <= args.start <= args.stop <= 30:
        parser.error("start and stop must satisfy 1 <= start <= stop <= 30")
    work = args.output.resolve()
    if work == ROOT or ROOT in work.parents or work.exists():
        parser.error("--output must name a new directory outside the release")
    with args.file_s2.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    work.mkdir(parents=True)
    os.environ.update(MPLCONFIGDIR=str(work / "mpl"), MPLBACKEND="Agg", OMP_NUM_THREADS="2",
                      OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
    sys.path.insert(0, str(ROOT))
    sys.path.insert(0, str(DRIVER.parent))
    from paper_protocol.binding import bind
    import synthetic_seed_robustness as sim

    registry_path = ROOT / "lrot_output/s23_support/synthetic_seed_registry.json"
    registry = json.loads(registry_path.read_text(encoding="utf-8"))
    registered = [(int(row["seed_A"]), int(row["seed_B"])) for row in rows]
    if registered != sim.SEED_PAIRS or registry["seed_pairs_A_B"] != list(map(list, registered)):
        raise ValueError("File S2 and the frozen seed registry disagree")
    if [int(row["replicate"]) for row in rows] != list(range(1, 31)):
        raise ValueError("File S2 is missing registered replicate numbers")
    wrapper = bind(work / "binding")
    sim.core = wrapper.core
    db, order, groups, weights, archive_check = sim.load_design()
    inputs = {"generator": DRIVER, "design": sim.MANIFEST, "generator_archive": sim.ARCHIVE,
              "seed_registry": registry_path, "file_s2": args.file_s2}
    write_json(work / "run_identity.json", {
        "archive_check": archive_check, "replicates": list(range(args.start, args.stop + 1)),
        "input_sha256": {k: hashlib.sha256(v.read_bytes()).hexdigest() for k, v in inputs.items()},
        "solver_fingerprint": wrapper.fingerprint, "python": sys.version,
        "numpy": sim.np.__version__, "scipy": sim.scipy.__version__, "parameters": sim.PARAMETERS,
    })
    if args.check_inputs:
        print("Validated the solver binding, File S2 seed registry and the 42/123 generator archive.")
        return
    settings = {k: sim.PARAMETERS[k] for k in ("beta", "alpha", "reg_gw", "reg_ot", "max_iter", "tol")}
    for rep in range(args.start, args.stop + 1):
        row = rows[rep - 1]
        seeds = registered[rep - 1]
        A, B = sim.make_pair(order, groups, weights, *seeds)
        strength, _ = sim.core.compute_lr_strength_matrix(A, B, db, scale=10.0)
        result = {}
        for method, gamma in (("fgw", 0.0), ("lrot", 0.1)):
            plan, _ = wrapper.solver(A, B, strength, gamma=gamma, verbose=False, **settings)
            key = wrapper.calls[-1]["key"]
            metadata = json.loads((wrapper.E / (key + ".json")).read_text(encoding="utf-8"))
            accuracy = float(sim.core.compute_mapping_consistency(plan, A["region_labels"], B["region_labels"]))
            expected = float(row[method + "_accuracy"])
            matched = abs(accuracy - expected) < 1e-12
            result[method] = {
                "key": key, "accepted": metadata["accepted"], "accuracy": accuracy,
                "reference_accuracy": expected, "matches_reference": matched,
                "runtime_seconds": metadata["runtime_seconds"],
                "accepted_plan": (wrapper.E / (key + ".npz")).relative_to(work).as_posix(),
            }
            if not metadata["accepted"] or not matched:
                write_json(work / f"failed_pair_{rep:02d}.json", {"replicate": rep, "seeds": seeds, "results": result})
                raise ValueError(f"Replicate {rep}, {method}: the fit failed acceptance or File S2 agreement")
        write_json(work / f"pair_{rep:02d}.json", {"replicate": rep, "seeds": seeds, "results": result})
        print(f"Replicate {rep}: accepted both plans and matched File S2.", flush=True)


if __name__ == "__main__":
    main()

