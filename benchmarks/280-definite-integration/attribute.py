#!/usr/bin/env python3.11
"""attribute.py -- benchmark 280: pin each definite-integration Method on the
WRONG (and WRONG-DIVERGENCE) cases of a results file, to find the stage that
produces the faulty value.

    PY=/usr/local/bin/python3.11; B=benchmarks/280-definite-integration
    $PY $B/attribute.py results/run.jsonl --out results/attribution.jsonl [--ids a,b]

For every case and method: one process (run.py's run_case with Method -> m).
A method "reproduces" the fault when its answer is the same wrong value (same
InputForm, or WRONG with a numerically equal value), "correct" when it scores
CORRECT/CORRECT-COND, otherwise it declined (UNEVAL) or failed differently.
"""
import argparse
import concurrent.futures as cf
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run  # noqa: E402

METHODS = ["NewtonLeibniz", "Residue", "Symmetry", "Glasser", "Beta", "King", "FeynmanParameter",
           "RamanujanMasterTheorem", "DiffUnderInt", "OscillatoryPower", "RationalLog", "TrigPower",
           "SinPowerMonomial", "IntegralRepresentation", "MeijerConvolution", "Piecewise", "SeriesExpansion",
           "GRTable", "PolyLogLadder", "Holonomic", "BesselHypergeometric", "LineIntegral"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--out", required=True)
    ap.add_argument("--ids")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--binary", default=os.path.join(run.ROOT, "Mathilda"))
    a = ap.parse_args()
    res = {}
    for line in open(a.results if os.path.isabs(a.results) else os.path.join(HERE, a.results)):
        r = json.loads(line)
        res[r["id"]] = r
    recs = {json.loads(line)["id"]: json.loads(line) for line in open(os.path.join(HERE, "corpus.jsonl"))}
    ids = a.ids.split(",") if a.ids else [k for k, r in res.items() if r["verdict"] in ("WRONG", "WRONG-DIVERGENCE")]
    jobs = [(i, m) for i in ids for m in METHODS]
    out = {}
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(run.run_case, recs[i], os.path.abspath(a.binary), m): (i, m) for i, m in jobs}
        for fu in cf.as_completed(futs):
            i, m = futs[fu]
            row = fu.result()
            base = res[i]
            if row["verdict"] in ("CORRECT", "CORRECT-COND"):
                tag = "correct"
            elif row.get("raw") and row.get("raw") == base.get("raw"):
                tag = "reproduces"
            elif row["verdict"] == base["verdict"]:
                tag = "reproduces?"   # same verdict, different form
            elif row["verdict"] in ("UNEVAL",):
                tag = "declines"
            else:
                tag = row["verdict"].lower()
            out.setdefault(i, {})[m] = {"tag": tag, "raw": (row.get("raw") or "")[:200], "verdict": row["verdict"]}
            print(f"{i} {m:24s} {tag}", flush=True)
    with open(a.out if os.path.isabs(a.out) else os.path.join(HERE, a.out), "w") as fh:
        for i in ids:
            fh.write(json.dumps({"id": i, "methods": out.get(i, {})}) + "\n")


if __name__ == "__main__":
    main()
