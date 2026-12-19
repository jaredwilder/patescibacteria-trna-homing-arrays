"""Recompute the signed estimates in this vault from the frozen count tables, with no server and no network.

Each frozen/case-counts/counts-<protocol>.csv is the server's per-array case table collapsed to counts: one row per
distinct (baseline, followup) pair and how many arrays have it. baseline = the fraction of 20 random placements on the
same contig and strand with a same-strand tRNA ending 0-3,500 nt before them; followup = 1 if the real array has one.
Its first line names the per-array table's sha256, which the signed protocol pins as data_sha256.

Run from the vault root:  python code/replay_estimates.py
"""
from __future__ import annotations

import csv
import json
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RUNS = {  # signed run receipt -> count table (protocol sha prefix)
    "loop_5acfd16b2b0323e3": "aba3fb1e01e3",   # 1,000 genomes, hyp_c270c397c6d6 (24 arrays, below floor)
    "loop_cda1d720c3027346": "f1ff86b90d01",   # 6,241 genomes, hyp_8d1daed71bba (150 arrays)
}


def main() -> int:
    ok = True
    for run, proto in RUNS.items():
        signed = json.loads((ROOT / "frozen" / "signed" / (run + ".json")).read_text(encoding="utf-8"))
        lines = (ROOT / "frozen" / "case-counts" / ("counts-%s.csv" % proto)).read_text(encoding="utf-8").splitlines()
        diffs = []
        for r in csv.DictReader(lines[1:]):
            diffs += [float(r["followup"]) - float(r["baseline"])] * int(r["arrays"])
        mean = sum(diffs) / len(diffs)
        est = signed.get("estimate")
        match = est is None or abs(mean - float(est)) < 1e-9
        ok &= match
        print("%s  n=%d  mean=%.12f  signed=%s  %s  verdict=%s  interval=%s"
              % (run, len(diffs), mean, est, "MATCH" if match else "DIFFERS", signed["verdict"],
                 signed.get("interval_95")))
        rng = random.Random(0)
        boots = sorted(sum(rng.choice(diffs) for _ in diffs) / len(diffs) for _ in range(2000))
        print("    independent check (2,000 draws, seed 0, not the server's): 95%% %.4f to %.4f"
              % (boots[49], boots[1949]))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
