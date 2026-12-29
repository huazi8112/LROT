"""Recompute the paired accuracy statistics for the 30 controlled pairs in File S2."""
import csv
import json
from collections import Counter
from decimal import Decimal
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parents[1]


def correct_spots(accuracy):
    count = Decimal(accuracy) * 1000
    if count != count.to_integral_value() or not 0 <= count <= 1000:
        raise ValueError(f"Expected an accuracy from 1,000 spots, got {accuracy}")
    return int(count)


def signed_rank(differences):
    """Use integer doubled midranks for ties and the exact two-sided sign distribution."""
    ordered = sorted(abs(value) for value in differences if value)
    if not ordered:
        raise ValueError("The signed-rank test requires at least one nonzero difference.")
    doubled_rank = {}
    start = 0
    for value, count in sorted(Counter(ordered).items()):
        doubled_rank[value] = 2 * start + count + 1
        start += count

    ways = Counter({0: 1})
    for value in ordered:
        rank = doubled_rank[value]
        ways.update({total + rank: n for total, n in ways.items()})
    positive = sum(doubled_rank[value] for value in differences if value > 0)
    negative = sum(doubled_rank[-value] for value in differences if value < 0)
    statistic = min(positive, negative)
    tail = sum(n for total, n in ways.items() if total <= statistic)
    return statistic / 2, min(1.0, 2 * tail / 2**len(ordered))


def main():
    csv_path = ROOT / "supplementary_files/Supplementary_File_S2_synthetic_seed_pairs.csv"
    figure_path = ROOT / "figures/current_release/inputs/F3.json"
    cases = json.loads(figure_path.read_text(encoding="utf-8"))["pairs"]
    with csv_path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 30 or len(cases) != 30:
        raise ValueError("Expected 30 pairs in both File S2 and the Figure 3 data.")
    fgw, lrot = [], []
    for row, case in zip(rows, cases):
        seeds = int(row["seed_A"]), int(row["seed_B"])
        if seeds != (case["seed_A"], case["seed_B"]):
            raise ValueError(f"Seed order differs for {seeds}")
        f, l = correct_spots(row["fgw_accuracy"]), correct_spots(row["lrot_accuracy"])
        if (f, l) != (correct_spots(str(case["FGW"])), correct_spots(str(case["LROT"]))):
            raise ValueError(f"File S2 and Figure 3 scores differ for {seeds}")
        fgw.append(f)
        lrot.append(l)
    differences = [l - f for f, l in zip(fgw, lrot)]
    w, p = signed_rank(differences)
    print(json.dumps({
        "pairs": len(rows),
        "positive_differences": sum(d > 0 for d in differences),
        "negative_differences": sum(d < 0 for d in differences),
        "mean_accuracy_difference": mean(differences) / 1000,
        "median_accuracy_difference": median(differences) / 1000,
        "wilcoxon_W": w,
        "two_sided_exact_P": p,
        "below_chance_FGW": sum(value < 250 for value in fgw),
        "below_chance_LROT": sum(value < 250 for value in lrot)
    }, indent=2))


if __name__ == "__main__":
    main()
