#!/usr/bin/env python3
"""summarize.py -- the tables of possiblezeroq_design.tex from results_{C,R,K3}.jsonl.

    python3 -I docs/notes/possiblezeroq_data/summarize.py docs/notes/possiblezeroq_data
"""
import collections
import json
import os
import sys


def load(d, mode):
    p = os.path.join(d, f"results_{mode}.jsonl")
    if not os.path.exists(p):
        return {}
    out = {}
    for ln in open(p):
        r = json.loads(ln)
        out[r["key"]] = r
    return out


def pct(xs, q):
    xs = sorted(xs)
    if not xs:
        return float("nan")
    i = min(len(xs) - 1, max(0, int(round(q * (len(xs) - 1)))))
    return xs[i]


def times(rs, label):
    ts = [r["cpu"] for r in rs if r["verdict"] in ("T", "F")]
    if not ts:
        return f"{label}: none"
    return (f"{label}: n={len(ts)} total={sum(ts):.1f}s p50={1000*pct(ts,.5):.2f}ms "
            f"p90={1000*pct(ts,.9):.1f}ms p95={1000*pct(ts,.95):.1f}ms p99={pct(ts,.99):.3f}s "
            f"max={max(ts):.2f}s  <10ms={sum(t<0.01 for t in ts)} <100ms={sum(t<0.1 for t in ts)} "
            f"<1s={sum(t<1 for t in ts)} >=10s={sum(t>=10 for t in ts)}")


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    C, R, K = load(d, "C"), load(d, "R"), load(d, "K3")
    out = []
    P = out.append

    P("== mode C: PossibleZeroQ[r] over C ==")
    P(f"cases {len(C)}")
    tab = collections.Counter((r["set"], r["verdict"]) for r in C.values())
    for s in ("NZ", "UZ", "CZ"):
        row = {v: n for (ss, v), n in tab.items() if ss == s}
        P(f"  {s}: {dict(sorted(row.items()))}")
    iv = collections.Counter((r["verdict"], r.get("iv", "-")) for r in C.values())
    P(f"  verdict x internal verdict: {dict(sorted(iv.items()))}")
    st = collections.Counter((r.get("stage", "-"), r["verdict"]) for r in C.values()
                             if r["verdict"] in ("T", "F"))
    P("  deciding stage (T/F):")
    stages = sorted({k[0] for k in st})
    for g in stages:
        P(f"    {g:16s} T={st.get((g,'T'),0):6d} F={st.get((g,'F'),0):6d}")
    P("  " + times(list(C.values()), "all decided"))
    for s in ("NZ", "UZ", "CZ"):
        P("  " + times([r for r in C.values() if r["set"] == s], s))
    P("  " + times([r for r in C.values() if r["verdict"] == "T"], "verdict T"))
    P("  " + times([r for r in C.values() if r["verdict"] == "F"], "verdict F"))
    lv = [r["leaves"] for r in C.values() if r["verdict"] in ("T", "F")]
    P(f"  leaves: p50={pct(lv,.5)} p95={pct(lv,.95)} max={max(lv) if lv else 0}")
    big = [r for r in C.values() if r["verdict"] in ("T", "F") and r["leaves"] >= 10000]
    P("  " + times(big, "leaves>=10000"))
    for st_name in stages:
        P("  " + times([r for r in C.values() if r.get("stage") == st_name], "stage " + st_name))
    fam = collections.Counter(r["family"] for r in C.values()
                              if r["set"] == "UZ" and r["verdict"] == "F")
    P(f"  UZ flipped to F, by family (top 12): {fam.most_common(12)}")
    cz_f = [r["key"] for r in C.values() if r["set"] == "CZ" and r["verdict"] != "T"]
    P(f"  CZ not T ({len(cz_f)}): {cz_f}")
    nz_t = [r["key"] for r in C.values() if r["set"] == "NZ" and r["verdict"] != "F"]
    P(f"  NZ not F ({len(nz_t)}): {nz_t}")

    if R:
        P("")
        P("== mode R: PossibleZeroQ[r, Element[x, Reals]] ==")
        P(f"cases {len(R)}")
        tab = collections.Counter((r["set"], r["verdict"]) for r in R.values())
        for s in ("NZ", "UZ", "CZ"):
            row = {v: n for (ss, v), n in tab.items() if ss == s}
            P(f"  {s}: {dict(sorted(row.items()))}")
        both = [(C[k], R[k]) for k in R if k in C]
        x = collections.Counter((c["set"], c["verdict"], r["verdict"]) for c, r in both)
        P("  (set, C verdict, R verdict):")
        for k, n in sorted(x.items()):
            P(f"    {k}: {n}")
        ratios = [c["cpu"] / r["cpu"] for c, r in both
                  if c["verdict"] == r["verdict"] == "T" and r["cpu"] > 0.0005 and c["cpu"] > 0]
        if ratios:
            P(f"  CPU ratio C/R on cases T in both (cpu_R > 0.5 ms): n={len(ratios)} "
              f"p50={pct(ratios,.5):.2f} p90={pct(ratios,.9):.2f}")
        tc = sum(c["cpu"] for c, r in both if c["verdict"] in "TF" and r["verdict"] in "TF")
        tr = sum(r["cpu"] for c, r in both if c["verdict"] in "TF" and r["verdict"] in "TF")
        P(f"  total CPU on cases decided in both: C={tc:.1f}s R={tr:.1f}s")
        P("  " + times(list(R.values()), "R all decided"))

    if K:
        P("")
        P("== mode K3: PossibleZeroQ[3 r] (another draw stream) ==")
        P(f"cases {len(K)}")
        both = [(C[k], K[k]) for k in K if k in C]
        x = collections.Counter((c["set"], c["verdict"], k["verdict"]) for c, k in both)
        for k, n in sorted(x.items()):
            P(f"    {k}: {n}")
        dis = [(c["key"], c["set"], c["verdict"], k["verdict"]) for c, k in both
               if c["verdict"] in ("T", "F") and k["verdict"] in ("T", "F")
               and c["verdict"] != k["verdict"]]
        P(f"  decided in both and different ({len(dis)}): {dis}")

    text = "\n".join(out)
    print(text)
    with open(os.path.join(d, "summary.txt"), "w") as fh:
        fh.write(text + "\n")


if __name__ == "__main__":
    main()
