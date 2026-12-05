#!/usr/bin/env python3
"""Print results/*.jsonl as markdown tables.

    python3 table.py results/raw_t1.jsonl results/raw_t1_rerun.jsonl
"""
import json
import sys


def f(v):
    if v is None:
        return "—"
    if isinstance(v, str):
        return v
    return "%.4f" % v if v < 0.1 else "%.3f" % v if v < 10 else "%.1f" % v


def ok(r, k):
    v = r.get(k + "_ok")
    return "" if v is None or v else " **WRONG**"


def ratio(a, b):
    if isinstance(a, float) and isinstance(b, float) and b > 0:
        return "%.1f" % (a / b)
    return "—"


# several files: a time is the best over all of them (the machine is shared,
# so a re-run of some rows only adds samples); other fields: the last wins
merged = {}
for fn in sys.argv[1:]:
    for l in open(fn):
        if l.strip():
            r = json.loads(l)
            m = merged.setdefault((r["case"], r["order"], r["p"]), {})
            for k, v in r.items():
                if isinstance(v, float) and isinstance(m.get(k), float):
                    m[k] = min(m[k], v)
                elif not (isinstance(m.get(k), float) and isinstance(v, str)):
                    m[k] = v
rows = list(merged.values())
for p, name in ((0, "Q"), (65521, "GF(65521)"), (2, "GF(2)")):
    for order in ("grevlex", "lex"):
        sel = [r for r in rows if r["p"] == p and r["order"] == order]
        if not sel:
            continue
        print("\n### %s, %s\n" % (name, order))
        cols = ["case", "basis", "grobx", "Mathilda", "Mathilda/grobx"]
        if p == 0:
            cols += ["grobx checker=0"]
        if p and order == "grevlex":
            cols += ["msolve"]
        cols += ["SymPy f5b", "SymPy buchberger"]
        print("| " + " | ".join(cols) + " |")
        print("|" + "---|" * len(cols))
        for r in sel:
            c = [r["case"], str(r.get("basis_len", "—")), f(r.get("grobx")),
                 f(r.get("mathilda")) + ok(r, "mathilda"), ratio(r.get("mathilda"), r.get("grobx"))]
            if p == 0:
                c.append(f(r.get("grobx_exact")) + ok(r, "grobx_exact"))
            if p and order == "grevlex":
                c.append(f(r.get("msolve")) + ok(r, "msolve"))
            c += [f(r.get("sympy_f5b")) + ok(r, "sympy_f5b"),
                  f(r.get("sympy_buchberger")) + ok(r, "sympy_buchberger")]
            print("| " + " | ".join(c) + " |")
