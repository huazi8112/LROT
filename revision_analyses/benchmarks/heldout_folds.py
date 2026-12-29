"""Recompute all twenty held-out choices from the four archived seed-score series."""
import argparse
import csv
from collections import Counter
from decimal import Decimal
import json
import math
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parents[2]
METHODS = ('FGW', 'LROT', 'PASTE2_KL', 'PASTE2_Euclidean')
HEADER = (
    'Test seed', 'FGW accuracy', 'LROT accuracy', 'PASTE2 KL accuracy',
    'PASTE2 Euclidean accuracy', 'Shared solver selected', 'Shared solver test accuracy',
    'Training Δ FGW − LROT', 'PASTE2 selected', 'PASTE2 test accuracy', 'Training Δ KL − Euclidean',
)

def spot_count(score):
    n = 1000 * Decimal(str(score))
    if not n.is_finite() or n != n.to_integral_value() or not 0 <= n <= 1000:
        raise ValueError(f'Not an accuracy from 1,000 source spots: {score}')
    return int(n)

def folds():
    inputs = json.loads((ROOT/'figures/supplement/inputs/S8.json').read_text(encoding='utf-8'))
    seeds = inputs['seed_order']
    if seeds != list(range(1, 21)):
        raise ValueError('Expected the 20 realistic simulations in ascending seed order')
    scores = {m: [spot_count(v) for v in inputs['methods'][m]['values']] for m in METHODS}
    if any(len(series) != len(seeds) for series in scores.values()):
        raise ValueError('Seed and score counts differ')
    audit = json.loads((ROOT/'provenance/comparator_audit/multiseed_statistics.json').read_text('utf-8'))
    for m, key in zip(METHODS[2:], ('run_paste2_multiseed', 'run_paste2_multiseed_euclid')):
        if scores[m] != [spot_count(v) for v in audit[key]['accuracy']]:
            raise ValueError(f'{m} scores disagree with the comparator records')
    verified = set()
    for rec in inputs['provenance']:
        seed = rec['context']['run_paste2_multiseed.py:main']['seed']
        m = {0: 'FGW', 0.1: 'LROT'}[rec['final_parameters']['gamma']]
        if (seed, m) in verified or not rec['accepted'] or scores[m][seeds.index(seed)] != spot_count(rec['metrics']['soft_acc']):
            raise ValueError(f'Inconsistent shared-solver provenance for seed {seed}, {m}')
        verified.add((seed, m))
    if len(verified) != 2 * len(seeds):
        raise ValueError('Missing shared-solver provenance')
    result = []
    for i, seed in enumerate(seeds):
        row = [seed, *(scores[m][i]/1000 for m in METHODS)]
        for first, second in (METHODS[:2], METHODS[2:]):
            diff = sum(scores[first]) - scores[first][i] - sum(scores[second]) + scores[second][i]
            selected = first if diff >= 0 else second
            row.extend((selected.replace('_', ' '), scores[selected][i]/1000, diff/((len(seeds)-1)*1000)))
        result.append(row)
    return result

def verify_workbook(rows, workbook):
    from openpyxl import load_workbook
    wb = load_workbook(workbook, read_only=True, data_only=True)
    try:
        values = iter(wb['Configuration folds'].values)
        if not any(tuple(row[1:]) == HEADER for row in values):
            raise ValueError('Missing Configuration folds header')
        reference = [list(row[1:]) for row in values if isinstance(row[1], int)]
        if len(reference) != len(rows):
            raise ValueError('Worksheet fold count differs')
        for i, (observed, recorded) in enumerate(zip(rows, reference), start=1):
            for name, new, old in zip(HEADER, observed, recorded):
                equal = new == old if isinstance(new, str) else math.isclose(new, old, rel_tol=0, abs_tol=1e-12)
                if not equal:
                    raise ValueError(f'Fold {i}, {name}: recomputed {new!r}, worksheet {old!r}')
    finally:
        wb.close()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Optional new fold-level CSV')
    parser.add_argument('--verify-s5', action='store_true', help='Compare every fold to the supplied workbook')
    args=parser.parse_args()
    rows=folds()
    if args.verify_s5:
        verify_workbook(rows, ROOT/'supplementary_files/Supplementary_File_S5_revision_analyses.xlsx')
    if args.output:
        with args.output.open('x', encoding='utf-8', newline='') as handle:
            writer=csv.writer(handle);writer.writerow(HEADER);writer.writerows(rows)
    summary={}
    for label, column in [('shared_solver', 5), ('PASTE2', 8)]:
        values=[r[column+1] for r in rows]
        summary[label]={'choices':dict(Counter(r[column] for r in rows)), 'mean_test_accuracy':mean(values),
                        'sample_sd_across_test_seeds':stdev(values)}
    print(json.dumps({'folds':len(rows), 'compared_to_S5':args.verify_s5, 'families':summary},indent=2))

if __name__=='__main__':
    main()

