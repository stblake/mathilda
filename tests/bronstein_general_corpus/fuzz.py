#!/usr/bin/env python3
"""fuzz.py -- drive fuzz.m: seeds SEED0..SEED0+N-1, --count cases each, in
capped processes; prints everything that is not OK and the totals.
    python3 fuzz.py --engine DIR --seeds 1 20 [--count 25] [--cap 20] [--kind rde] [--jobs 2] --out fuzz.tsv
A batch that dies is resumed after the case it died in (class DIED).
F of a case: SEED=s FROM=i COUNT=1 CAP=20 ./Mathilda -file fuzz.m"""
import argparse, os, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from run import capped, HERE

def batch(a, seed):
    rows, i = [], 1
    while i <= a.count:
        env = dict(os.environ, SEED=str(seed), FROM=str(i), COUNT=str(a.count - i + 1), CAP=str(a.cap))
        if a.kind: env["KIND"] = a.kind
        out, st, _, _ = capped(["./Mathilda", "-file", str(HERE / "fuzz.m")], a.engine, env, 60 + a.count * (a.cap + 5), a.rss)
        got = [l[2:].split("\t") for l in out.splitlines() if l.startswith("@@")]
        rows += got; i += len(got)
        if i <= a.count: rows.append([f"{seed}-{i}", "DIED", "0", st + " " + out[-200:].replace("\n", " ").replace("\t", " "), ""]); i += 1
    return rows

ap = argparse.ArgumentParser()
ap.add_argument("--engine", required=True); ap.add_argument("--seeds", type=int, nargs=2, default=[1, 10]); ap.add_argument("--count", type=int, default=25)
ap.add_argument("--cap", type=int, default=20); ap.add_argument("--rss", type=int, default=3000); ap.add_argument("--kind"); ap.add_argument("--jobs", type=int, default=2)
ap.add_argument("--out")
a = ap.parse_args()
n, allr = {}, []
with ThreadPoolExecutor(a.jobs) as ex:
    for rows in ex.map(lambda s: batch(a, s), range(a.seeds[0], a.seeds[1] + 1)):
        for r in rows:
            n[r[1]] = n.get(r[1], 0) + 1; allr.append("\t".join(r))
            if r[1] not in ("OK", "SKIP"): print("  ".join(r)[:400], flush=True)
        if a.out: Path(a.out).write_text("\n".join(allr) + "\n")
print("TOTAL", sum(n.values()), n)
sys.exit(1 if n.get("WRONG") or n.get("FALSE-CERT") else 0)
