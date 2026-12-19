"""Robustness checks on the signed conjecture 242 case table (150 arrays, 6,241 genomes).

Run after the signed verdict, on the frozen counts only. Reads frozen/case-counts/counts-f1ff86b90d01.csv,
writes frozen/robustness.json. Standard library only.

    python code/robustness.py frozen/case-counts/counts-f1ff86b90d01.csv frozen/robustness.json
"""
import csv
import json
import random
import sys
from math import comb


def load(path):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for rec in csv.DictReader(line for line in fh if not line.startswith("#")):
            rows += [(float(rec["baseline"]), float(rec["followup"]))] * int(rec["arrays"])
    return rows


def binom_two_sided(k, n, p=0.5):
    probs = [comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(n + 1)]
    return min(1.0, sum(q for q in probs if q <= probs[k] * (1 + 1e-9)))


def binom_upper(k, n, p):
    return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def main(src, out):
    rows = load(src)
    n = len(rows)
    real = sum(1 for _, f in rows if f == 1.0)
    base = sum(b for b, _ in rows) / n
    diffs = [f - b for b, f in rows]
    mean = sum(diffs) / n

    above = sum(1 for d in diffs if d > 0)
    below = sum(1 for d in diffs if d < 0)

    rng = random.Random(242)
    flips = 10000
    biggest = 0.0
    reached = 0
    for _ in range(flips):
        m = sum(d if rng.random() < 0.5 else -d for d in diffs) / n
        biggest = max(biggest, abs(m))
        reached += abs(m) >= mean
    informative = [(b, f) for b, f in rows if b > 0]
    inf_real = sum(1 for _, f in informative if f == 1.0)
    inf_base = sum(b for b, _ in informative) / len(informative)

    res = {
        "source": src.replace("\\", "/"),
        "arrays": n,
        "arrays_after_trna": real,
        "share_after_trna": round(real / n, 4),
        "random_placement_share": round(base, 4),
        "fold_over_random": round(real / n / base, 2),
        "mean_difference": round(mean, 4),
        "binomial_vs_random_rate_one_sided_p": binom_upper(real, n, base),
        "sign_test": {"array_above_its_own_random": above, "below": below, "equal": n - above - below,
                      "two_sided_p": binom_two_sided(above, above + below)},
        "sign_flip": {"draws": flips, "seed": 242, "reached_observed": reached, "largest_abs_mean": round(biggest, 4)},
        "contigs_where_random_can_hit": {"arrays": len(informative), "after_trna": inf_real,
                                         "share": round(inf_real / len(informative), 4),
                                         "random_share": round(inf_base, 4)},
    }
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)
        fh.write("\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
