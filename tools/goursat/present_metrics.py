#!/usr/bin/env python3
"""present_metrics.py -- answer form of Integrate`GeneralisedGoursat on benchmark 265,
with and without the presentation pass (src/internal/goursat/Present.m).

For every case of benchmarks/265-goursat-stress/corpus.tsv (or a subset), runs
Integrate`GeneralisedGoursat[f, x] twice in the same process -- once with
GeneralisedGoursat`Private`presentQ[] := False (the reduction's own form), once
with the pass -- and records the status, LeafCount, the number of RootSums,
whether a complex constant is left, and the CPU time of each.  Not a timed
benchmark: run it with at most -j4 on any machine; the times are comparative.

    python3 tools/goursat/present_metrics.py                 # all cases, 4 jobs
    python3 tools/goursat/present_metrics.py --only-rootsum  # cases whose 12-08 answer had a RootSum
    python3 tools/goursat/present_metrics.py --no-rootsum    # the others
    python3 tools/goursat/present_metrics.py --limit 100 --out /tmp/pm.json
"""
import argparse
import concurrent.futures as cf
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
BENCH = os.path.join(REPO, "benchmarks", "265-goursat-stress")
MATHILDA = os.path.join(REPO, "Mathilda")

HEAD = r"""
pmWarm = Quiet[Integrate`GeneralisedGoursat[x/Sqrt[x^3 + 1], x]];
pmOne[f_, flag_, tmo_] := Module[{t0, r},
  GeneralisedGoursat`Private`presentQ[] := flag;
  t0 = TimeUsed[];
  r = TimeConstrained[Quiet[Integrate`GeneralisedGoursat[f, x]], tmo, $Aborted];
  {Which[r === $Aborted, "TIMEOUT", MatchQ[r, {"not elementary", _, _}], "CERT",
         AtomQ[r] || !FreeQ[r, Integrate`GeneralisedGoursat | $Failed], "FAIL", True, "ANSWER"],
   If[MatchQ[r, {"not elementary", _, _}], r[[2]], r], TimeUsed[] - t0}];
pmRun[id_String, f_, tmo_] := Module[{a, b, m},
  m[{st_, r_, t_}] := {st, If[st === "ANSWER" || st === "CERT", LeafCount[r], 0],
    Count[r, _RootSum, {0, Infinity}], !FreeQ[r, Complex], t};
  a = pmOne[f, False, tmo]; b = pmOne[f, True, tmo];
  Print["@@P\t", id, "\t", StringRiffle[ToString /@ Join[m[a], m[b]], "\t"], "\t",
    ToString[a[[2]] === b[[2]]], "\t",
    StringReplace[ToString[b[[2]], InputForm], {"\t" -> " ", "\n" -> " "}]]];
"""


def load_cases():
    out = []
    for ln in open(os.path.join(BENCH, "corpus.tsv")):
        p = ln.rstrip("\n").split("\t")
        if p and p[0] == "CASE":
            out.append({"id": p[1], "f": p[5]})
    return out


def run_batch(cases, tmo):
    body = "".join(f'pmRun["{c["id"]}", {c["f"]}, {tmo}];\n' for c in cases)
    fd, path = tempfile.mkstemp(suffix=".m")
    with os.fdopen(fd, "w") as fh:
        fh.write(HEAD + body)
    try:
        pr = subprocess.run([MATHILDA, "-file", path], capture_output=True, text=True,
                            timeout=60 + len(cases) * (2 * tmo + 30))
        out = pr.stdout
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
    finally:
        os.unlink(path)
    recs = {}
    for ln in out.splitlines():
        if ln.startswith("@@P\t"):
            p = ln.split("\t")
            k = ["st", "leaf", "rs", "cx", "t"]
            recs[p[1]] = {"before": dict(zip(k, p[2:7])), "after": dict(zip(k, p[7:12])),
                          "same": p[12] == "True", "text": p[13] if len(p) > 13 else ""}
    for c in cases:
        recs.setdefault(c["id"], {"before": {"st": "CRASH"}, "after": {"st": "CRASH"}, "same": True, "text": ""})
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=60)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--only-rootsum", action="store_true")
    ap.add_argument("--no-rootsum", action="store_true", help="the complement of --only-rootsum")
    ap.add_argument("--batch", type=int, default=10)
    ap.add_argument("--out", default=os.path.join(tempfile.gettempdir(), "goursat_present_metrics.json"))
    a = ap.parse_args()
    cases = load_cases()
    if a.only_rootsum or a.no_rootsum:
        d = json.load(open(os.path.join(BENCH, "results", "2026-12-08.json")))
        keep = {r["id"] for r in d["rows"]
                if "RootSum" in r["raw"].get("Mathilda:GeneralisedGoursat", {}).get("text", "")}
        cases = [c for c in cases if (c["id"] in keep) == a.only_rootsum]
    if a.limit:
        cases = cases[:a.limit]
    batches = [cases[i:i + a.batch] for i in range(0, len(cases), a.batch)]
    recs = {}
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        for i, r in enumerate(ex.map(lambda b: run_batch(b, a.timeout), batches)):
            recs.update(r)
            print(f"\r{min((i + 1) * a.batch, len(cases))}/{len(cases)}", end="", file=sys.stderr)
    print(file=sys.stderr)
    json.dump(recs, open(a.out, "w"), indent=1)
    summarize(recs)


def num(x, f=float):
    try:
        return f(x)
    except (TypeError, ValueError):
        return None


def summarize(recs):
    both = [r for r in recs.values() if r["before"].get("st") == "ANSWER" and r["after"].get("st") == "ANSWER"]
    cnt = lambda side, key: sum(1 for r in both if num(r[side].get(key), int) or r[side].get(key) == "True")
    lb = sum(num(r["before"]["leaf"], int) for r in both)
    la = sum(num(r["after"]["leaf"], int) for r in both)
    tb = sum(num(r["before"]["t"]) or 0 for r in both)
    ta = sum(num(r["after"]["t"]) or 0 for r in both)
    changed = [r for r in both if not r["same"]]
    print(f"answers (both runs): {len(both)}; changed by the pass: {len(changed)}")
    print(f"answers with a RootSum: {sum(1 for r in both if int(r['before']['rs']) > 0)} -> "
          f"{sum(1 for r in both if int(r['after']['rs']) > 0)}")
    print(f"RootSums in total:      {sum(int(r['before']['rs']) for r in both)} -> "
          f"{sum(int(r['after']['rs']) for r in both)}")
    print(f"answers with I:         {sum(1 for r in both if r['before']['cx'] == 'True')} -> "
          f"{sum(1 for r in both if r['after']['cx'] == 'True')}")
    print(f"total LeafCount:        {lb} -> {la}")
    print(f"total CPU time (s):     {tb:.1f} -> {ta:.1f}")
    lost = [k for k, r in recs.items() if r["before"].get("st") == "ANSWER" and r["after"].get("st") != "ANSWER"]
    print(f"answers lost: {len(lost)} {lost[:10]}")
    grew = sorted(((int(r["after"]["leaf"]) - int(r["before"]["leaf"]), k) for k, r in recs.items()
                   if r in both and int(r["after"]["leaf"]) > int(r["before"]["leaf"])), reverse=True)
    print(f"answers that grew: {len(grew)} {grew[:10]}")
    slow = sorted(((num(r["after"]["t"]) - num(r["before"]["t"]), k) for k, r in recs.items()
                   if r in both and num(r["after"]["t"]) - num(r["before"]["t"]) > 1), reverse=True)
    print(f"answers > 1 s slower: {len(slow)} {[(round(d, 1), k) for d, k in slow[:10]]}")


if __name__ == "__main__":
    main()
