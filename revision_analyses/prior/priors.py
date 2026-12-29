"""Load the study priors and their matched expression masks from Supporting File S1."""
import argparse
import ast
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[2]
WORKBOOK = ROOT / "supplementary_files" / "LROT_Supplementary_Tables_S11_S12.xlsx"
SPECIES = {
    "human": ("S12_human", 68, 115, ("NTNG1", "NTRK2")),
    "mouse": ("S11_mouse", 61, 109, ("Ntng1", "Ntrk2")),
}


def load_priors(species, workbook=WORKBOOK):
    """Return ordered full/reduced coefficient dictionaries and the full-symbol mask."""
    sheet, n_pairs, n_genes, omitted = SPECIES[species]
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        full = {}
        row_numbers = {}
        rows = book[sheet].iter_rows(min_row=2, max_col=4, values_only=True)
        for row_number, (index, ligand, receptor, weight) in enumerate(rows, start=2):
            if index is None:
                continue
            pair = (ligand, receptor)
            if pair in full or not all(isinstance(symbol, str) and symbol for symbol in pair):
                raise ValueError(f"Invalid or duplicate entry in {sheet} row {row_number}")
            if not math.isfinite(weight) or weight <= 0:
                raise ValueError(f"Invalid coefficient in {sheet} row {row_number}")
            full[pair] = float(weight)
            row_numbers[pair] = row_number
        mask = sorted({gene for pair in full for gene in pair})
        reduced = {}
        for row in book["Reduced_priors"].iter_rows(min_row=2, max_col=6, values_only=True):
            row_species, ligand, receptor, weight, source_row, mask_size = row
            if row_species != species:
                continue
            pair = (ligand, receptor)
            if (pair in reduced or pair not in full or full[pair] != weight
                    or source_row != row_numbers[pair] or mask_size != len(mask)):
                raise ValueError(f"Inconsistent Reduced_priors entry for {pair}")
            reduced[pair] = float(weight)
    finally:
        book.close()
    expected = [(pair, weight) for pair, weight in full.items() if pair != omitted]
    if (len(full) != n_pairs or len(mask) != n_genes or full.get(omitted) != 0.95
            or list(reduced.items()) != expected):
        raise ValueError(f"The {species} workbook does not match the study's ordered ablation")
    return full, reduced, mask


def human_functions():
    """Extract the archived definitions without executing the tissue driver at import."""
    src = ROOT / "experiments" / "run_cancer_visium.py"
    code = ast.parse(src.read_text(encoding="utf-8"))
    needed = {"compute_lr_strength_human", "apply_misalignment"}
    selected = [n for n in code.body if isinstance(n, ast.FunctionDef) and n.name in needed]
    if {fn.name for fn in selected} != needed:
        raise RuntimeError("The archived human prior functions are unavailable")
    env = {"np": np}
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(src), "exec"), env)
    return env["compute_lr_strength_human"], env["apply_misalignment"]


def fit_recommended(wrapper, source, target, species, gamma=0.1, workbook=WORKBOOK):
    """Fit a section pair with the recommended prior and the study's original mask.

    Supply two dictionaries with expr, coords and the same ordered gene_names.
    Optional region_labels are nonnegative zero-based integers used in scoring.
    Pass a wrapper returned by paper_protocol.binding.bind.
    """
    _, reduced, mask = load_priors(species, workbook)
    genes = list(source["gene_names"])
    if genes != list(target["gene_names"]) or len(genes) != len(set(genes)):
        raise ValueError("The two inputs must share unique gene symbols in the same order")
    expected_case = {gene.casefold(): gene for gene in mask}
    for gene in genes:
        if gene.casefold() in expected_case and gene != expected_case[gene.casefold()]:
            raise ValueError(f"Use the {species} gene spelling {expected_case[gene.casefold()]!r}")
    available = set(genes)
    if not available.difference(mask):
        raise ValueError("The expression cost requires at least one non-LR gene outside the full prior mask.")
    annotated = all(section.get("region_labels") is not None for section in (source, target))
    sections = []
    for original in (source, target):
        section = dict(original, gene_names=genes)
        expr = np.asarray(section["expr"])
        coords = np.asarray(section["coords"])
        if expr.ndim != 2 or expr.shape[1] != len(genes) or coords.shape != (expr.shape[0], 2):
            raise ValueError("Expected one expression column per gene and two coordinates per spot")
        if not len(expr) or expr.dtype.kind not in "iuf" or coords.dtype.kind not in "iuf":
            raise ValueError("Expected nonempty, real-valued expression and coordinate arrays")
        if not np.isfinite(expr).all() or not np.isfinite(coords).all():
            raise ValueError("Expression and coordinates must be finite")
        # The product in the archived scorer is formed before the weight is applied.
        if expr.dtype.kind in "iu":
            expr = expr.astype(np.float64)
        elif expr.dtype.itemsize < 4:
            expr = expr.astype(np.float32)
        section.update(expr=expr, coords=coords, n_spots=len(expr))
        if annotated:
            labels = np.asarray(original["region_labels"])
            if labels.shape != (len(expr),) or labels.dtype.kind not in "iu" or np.any(labels < 0):
                raise ValueError("region_labels must be nonnegative integer codes, one per spot")
            section["region_labels"] = labels
        else:
            # The archived wrapper hashes a label vector even for unannotated input.
            # Its evaluation function skips label metrics when both vectors are zero.
            section["region_labels"] = np.zeros(len(expr), dtype=np.int64)
        sections.append(section)
    score = human_functions()[0] if species == "human" else wrapper.core.compute_lr_strength_matrix
    strength, _ = score(*sections, reduced)
    if gamma != 0:
        matched = sum(lig in available and rec in available for lig, rec in reduced)
        if not matched:
            warnings.warn(
                f"Matched 0 of {len(reduced)} recommended {species} LR pairs. "
                "LR guidance is inactive. Check the species and gene symbols.",
                UserWarning, stacklevel=2,
            )
        elif not np.any(strength):
            warnings.warn(
                f"Matched {matched} of {len(reduced)} recommended {species} LR pairs, "
                "but the LR score is constant. LR guidance is inactive.",
                UserWarning, stacklevel=2,
            )
    return wrapper.solver(*sections, strength, alpha=0.5, beta=0.3, gamma=gamma,
                          reg_ot=0.01, reg_gw=0.01, max_iter=200,
                          lr_gene_list=mask, verbose=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=WORKBOOK)
    parser.add_argument("--smoke-output", type=Path, help="Run a four-spot example per species in a new external directory")
    args = parser.parse_args()
    for species_name in SPECIES:
        full_prior, reduced_prior, original_mask = load_priors(species_name, args.workbook)
        print(f"{species_name}: {len(full_prior)} full pairs, {len(reduced_prior)} recommended pairs, "
              f"{len(original_mask)} genes excluded from expression cost")
    if args.smoke_output:
        output = args.smoke_output.resolve()
        if output == ROOT or ROOT in output.parents:
            parser.error("--smoke-output must be outside the package")
        output.mkdir(parents=True, exist_ok=False)
        sys.path.insert(0, str(ROOT))
        from paper_protocol.binding import bind
        for species_name in SPECIES:
            ligand, receptor = ("BDNF", "NTRK2") if species_name == "human" else ("Bdnf", "Ntrk2")
            data = dict(gene_names=[ligand, receptor, "ControlA", "ControlB"],
                        coords=np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]]),
                        expr=np.array([[2., 1., 2., 1.], [1., 1., 1., 2.],
                                       [1., 2., 1., 2.], [2., 2., 2., 1.]]))
            wrapper = bind(output / species_name)
            plan, _ = fit_recommended(wrapper, data, data, species_name, workbook=args.workbook)
            if not (plan.shape == (4, 4) and np.allclose(plan.sum(axis=0), 0.25, atol=1e-8, rtol=0)
                    and np.allclose(plan.sum(axis=1), 0.25, atol=1e-8, rtol=0)):
                raise RuntimeError(f"Four-spot {species_name} example failed the marginal checks")
            key = wrapper.calls[-1]["key"]
            record = json.loads((wrapper.E / (key + ".json")).read_text(encoding="utf-8"))
            if not record["accepted"] or record["metrics"].get("annotation_metrics_available") is not False:
                raise RuntimeError(f"The unlabelled {species_name} example did not use the unannotated scoring path")
            if set(record["metrics"]) != {"entropy", "annotation_metrics_available"}:
                raise RuntimeError("Unexpected annotation-based score for unlabelled input")
            print(f"{species_name}: accepted four-spot example")

