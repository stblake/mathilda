#!/usr/bin/env python3
"""Experiment 272, the unproven column: GroebnerBasis over Q with
Method -> {Automatic, "Certify" -> False} against the certified default.

    python3 unproven.py [--only REGEX] [--timeout 300] [--skip-certified REGEX]
                        [--out results/unproven.jsonl]
    python3 unproven.py --table results/unproven.jsonl     # the README tables

Mathilda only (no grobx / SymPy needed): every Q row of run.py (grevlex and
lex), each mode a fresh process at one thread (MATHILDA_MP_THREADS=1), best of
three runs (one past 5 s).  The two bases are normalised as in run.py and must
be EQUAL -- the reduced basis is unique, so the unproven basis is checked
against the proven one, not merely timed.  grobx's default (probabilistic)
time is read from results/raw_t1*.jsonl (the best over the files), so the
ratio column compares the two probabilistic modes.

--skip-certified REGEX: cases whose certified run is not repeated (those
that time out at 300 s in results/tables.md); the row then has no equality
check, only the time.
"""
import argparse
import glob
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run  # noqa: E402  (system, run_mathilda, best, GREVLEX, LEX)

UNPROVEN = '{Automatic, "Certify" -> False}'


def grobx_default():
    """{(case, order): best grobx default time over Q} from results/raw_t1*."""
    out = {}
    for f in glob.glob(os.path.join(HERE, "results", "raw_t1*.jsonl")):
        for line in open(f):
            r = json.loads(line)
            if r.get("p") != 0 or not isinstance(r.get("grobx"), (int, float)):
                continue
            k = (r["case"], r["order"])
            out[k] = min(out.get(k, 1e99), r["grobx"])
    return out


def geomean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else float("nan")


def fmt(v):
    if not isinstance(v, (int, float)):
        return str(v)
    return "%.3g" % v if v < 10 else "%.1f" % v


def table(path):
    """results/unproven.jsonl -> the markdown tables of the README."""
    rows = [json.loads(l) for l in open(path)]
    num = lambda v: isinstance(v, (int, float))
    for order in ("grevlex", "lex"):
        print("\n### Q, %s\n" % order)
        print("| case | basis | certified | unproven | certified/unproven | grobx default "
              "| unproven/grobx | equal |")
        print("|---|---|---|---|---|---|---|---|")
        for r in rows:
            if r["order"] != order:
                continue
            c, u, g = r.get("certified"), r.get("unproven"), r.get("grobx")
            print("| %s | %s | %s | %s | %s | %s | %s | %s |" % (
                r["case"], r.get("basis_len", "—"), fmt(c), fmt(u),
                "%.1f" % (c / u) if num(c) and num(u) else "—", fmt(g) if g else "—",
                "%.1f" % (u / g) if num(u) and num(g) else "—",
                {True: "yes", False: "**NO**"}.get(r.get("equal"), "—")))
        both = [r for r in rows if r["order"] == order and num(r["unproven"]) and num(r["certified"])]
        vsg = [r for r in rows if r["order"] == order and num(r["unproven"]) and num(r.get("grobx"))]
        cvg = [r for r in rows if r["order"] == order and num(r["certified"]) and num(r.get("grobx"))]
        print("\nGeometric means: certified/unproven %.1f (%d cases); unproven/grobx %.2f "
              "(%d cases); certified/grobx %.1f (%d cases)." % (
                  geomean([r["certified"] / r["unproven"] for r in both]), len(both),
                  geomean([r["unproven"] / r["grobx"] for r in vsg]), len(vsg),
                  geomean([r["certified"] / r["grobx"] for r in cvg]), len(cvg)))


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--table":
        table(sys.argv[2])
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=300)
    ap.add_argument("--skip-certified", default=None)
    ap.add_argument("--out", default=os.path.join(HERE, "results", "unproven.jsonl"))
    a = ap.parse_args()
    gx = grobx_default()
    jobs = [(t, "grevlex") for t in run.GREVLEX] + [(t, "lex") for t in run.LEX]
    rows = []
    with open(a.out, "a") as fh:
        for tag, order in jobs:
            key = "%s %s" % (tag, order)
            if a.only and not re.search(a.only, key):
                continue
            row = {"case": tag, "order": order, "p": 0, "threads": 1}
            ut, ub, un = run.best(lambda: run.run_mathilda(tag, order, 0, 1, a.timeout,
                                                           method=UNPROVEN), a.reps)
            row["unproven"] = ut if ut is not None else un
            if a.skip_certified and re.search(a.skip_certified, key):
                row["certified"] = "SKIPPED"
            else:
                ct, cb, cn = run.best(lambda: run.run_mathilda(tag, order, 0, 1, a.timeout),
                                      a.reps)
                row["certified"] = ct if ct is not None else cn
                row["equal"] = (ub == cb) if ub is not None and cb is not None else None
            if ub is not None:
                row["basis_len"] = len(ub)
            row["grobx"] = gx.get((tag, order))
            print(json.dumps(row), flush=True)
            fh.write(json.dumps(row) + "\n")
            fh.flush()
            rows.append(row)
    for order in ("grevlex", "lex"):
        num = lambda v: isinstance(v, (int, float))
        both = [r for r in rows if r["order"] == order and num(r["unproven"]) and num(r["certified"])]
        vsg = [r for r in rows if r["order"] == order and num(r["unproven"]) and num(r.get("grobx"))]
        if both:
            print("%s: certified/unproven geo-mean %.1f over %d cases"
                  % (order, geomean([r["certified"] / r["unproven"] for r in both]), len(both)))
        if vsg:
            print("%s: unproven/grobx geo-mean %.2f over %d cases"
                  % (order, geomean([r["unproven"] / r["grobx"] for r in vsg]), len(vsg)))
        bad = [r["case"] for r in rows if r["order"] == order and r.get("equal") is False]
        if bad:
            print("%s: UNPROVEN BASIS DIFFERS: %s" % (order, ", ".join(bad)))


if __name__ == "__main__":
    main()
