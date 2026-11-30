#!/usr/bin/env python3
"""collect.py -- build the Simplify testbed's case set from the integration benchmarks.

    python3 tools/simplify_testbed/collect.py [--out benchmarks/267-simplify-residuals/cases.jsonl]

Every answer F to Integrate[f, x] recorded by benchmarks 256-266, in any system, with a
PossibleZeroQ[D[F, x] - f] verdict, becomes one Simplify problem r = D[F, x] - f:

    verdict "zero"     Simplify[r] SHOULD return 0       (a completeness case)
    verdict "nonzero"  Simplify[r] must NEVER return 0   (a soundness case)

Sources (read only, nothing is re-integrated):
  256-265  every results/<date>.json: raw[label].pzq is the verdict pzq_verify.py wrote in place;
           the full answer text comes from results/cache.jsonl (latex_report.full_texts).
  266      results/<every label>/{mathilda,wolfram,sympy}.tsv.  Mathilda's PASS is its own
           PossibleZeroQ check (run.py); the other systems' OK answers carry no verdict, so
           those are judged here by crosscheck.run_batch and cached in pzq266.jsonl.

Answers of FriCAS / Axiom / Maxima / sympy / Reduce are translated by crosscheck.to_wl, as
pzq_verify does.  Cases are deduplicated on sha1(f | answer): identical answer texts are
common across methods and systems; each case keeps the list of (bench, id, run) it stands
for.  Output: one JSON object per line, {key, f, F, verdict, family, srcs: [[bench,id,run]..]}.
"""
import argparse
import hashlib
import json
import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
SH_DIR = os.path.join(REPO, "tools", "integration_shootout")
sys.path.insert(0, SH_DIR)
import crosscheck as X  # noqa: E402
import latex_report as L  # noqa: E402

BENCH = os.path.join(REPO, "benchmarks")
OUT = os.path.join(BENCH, "267-simplify-residuals", "cases.jsonl")
SYSTEM = {"FriCAS": "fricas", "Axiom": "axiom", "Maxima": "maxima", "sympy": "sympy",
          "Wolfram": "wolfram", "Reduce": "reduce", "goursat.py": "sympy", "sympy:integrate": "sympy"}


def system_of(lab):
    if lab.startswith("Mathilda:"):
        return "mathilda"
    return SYSTEM.get(lab, SYSTEM.get(lab.split(":")[0], lab.lower()))


def to_wl(system, text):
    """Answer text -> Mathilda InputForm, or None when it cannot be judged as it stands."""
    try:
        wl = text if system in ("mathilda", "wolfram") else X.to_wl(system, text)
    except Exception:  # noqa: BLE001 -- the same rule as pzq_verify: untranslatable is not judged
        return None
    if not wl or "\n" in wl or '"' in wl:
        return None
    return wl


def json_benches():
    """256..265: the latest results/<date>[-tag].json carrying pzq verdicts in place."""
    for d in sorted(os.listdir(BENCH)):
        if not re.match(r"2(5[6-9]|6[0-5])-", d):
            continue
        rdir = os.path.join(BENCH, d, "results")
        if not os.path.isdir(rdir):
            continue
        js = sorted(f for f in os.listdir(rdir) if re.match(r"\d{4}-\d\d-\d\d.*\.json$", f))
        for j in reversed(js):          # every dated run: older answers are problems too
            yield d, os.path.join(BENCH, d), os.path.join(rdir, j)


def collect_json(cases, add):
    for name, bench, path in json_benches():
        saved = json.load(open(path))
        rows = [{"id": r["id"], "f": r["f"], "family": r.get("family", ""),
                 "raw": {k: dict(v) for k, v in r["raw"].items()}} for r in saved["rows"]]
        L.full_texts(bench, rows)
        n0 = len(cases)
        for r in rows:
            for lab, raw in r["raw"].items():
                v = raw.get("pzq")
                if raw.get("status") != "ANSWER" or v not in ("zero", "nonzero") or raw.get("cut"):
                    continue
                wl = to_wl(system_of(lab), raw.get("text") or "")
                if wl:
                    add(r["f"], wl, v, r["family"], [name, r["id"], lab])
        print(f"  {name}: {os.path.basename(path)}, {len(cases) - n0} new cases", flush=True)


def collect_266(cases, add, jobs):
    name = "266-rational-integration"
    bench = os.path.join(BENCH, name)
    rdir = os.path.join(bench, "results")
    corpus = {}
    for ln in open(os.path.join(bench, "corpus.tsv")):
        if ln.startswith("#"):
            continue
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 3:
            corpus[p[0]] = (p[1], p[2])
    # every label holding per-system tables (before, after, after2, ...)
    labels = sorted(d for d in os.listdir(rdir) if os.path.exists(os.path.join(rdir, d, "mathilda.tsv")))
    pending = []
    for label, sysname in [(lb, s) for lb in labels for s in ("mathilda", "wolfram", "sympy")]:
        path = os.path.join(rdir, label, sysname + ".tsv")
        if not os.path.exists(path):
            continue
        for ln in open(path):
            p = ln.rstrip("\n").split("\t")
            if len(p) < 6 or p[0] not in corpus:
                continue
            fam, f = corpus[p[0]]
            text = p[-1]
            if sysname == "mathilda":
                if p[2] == "PASS":
                    add(f, text, "zero", fam, [name, p[0], "Mathilda:" + p[1]])
                elif p[2] == "FAIL":
                    pending.append((f, text, fam, [name, p[0], "Mathilda:" + p[1]]))
            elif p[2] == "OK":
                wl = to_wl(sysname, text)
                if wl:
                    pending.append((f, wl, fam, [name, p[0], {"wolfram": "Wolfram", "sympy": "sympy"}[sysname]]))
    # judge the unverified ones by the benchmarks' one test, cached across runs
    cache_path = os.path.join(os.path.dirname(OUT), "pzq266.jsonl")
    known = {}
    if os.path.exists(cache_path):
        for ln in open(cache_path):
            try:
                rec = json.loads(ln)
                known[rec["key"]] = rec["verdict"]
            except (ValueError, KeyError):
                pass
    todo = []
    for f, wl, fam, src in pending:
        k = hashlib.sha1(f"{f}|{wl}".encode()).hexdigest()
        if k not in known:
            todo.append((k, f, wl))
    if todo:
        print(f"  {name}: judging {len(todo)} answers by PossibleZeroQ", flush=True)
        from concurrent.futures import ThreadPoolExecutor
        tmp = tempfile.mkdtemp(prefix="st266-")
        chunks = [todo[i:i + 10] for i in range(0, len(todo), 10)]
        with open(cache_path, "a") as out, ThreadPoolExecutor(jobs) as ex:
            for chunk, got in zip(chunks, ex.map(lambda c: X.run_batch(
                    [(f"p{j}", t[1], t[2]) for j, t in enumerate(c)], tmp), chunks)):
                for j, (k, _f, _w) in enumerate(chunk):
                    known[k] = got.get(f"p{j}", "undecided")
                    out.write(json.dumps({"key": k, "verdict": known[k]}) + "\n")
    n0 = len(cases)
    for f, wl, fam, src in pending:
        v = known.get(hashlib.sha1(f"{f}|{wl}".encode()).hexdigest())
        if v in ("zero", "nonzero"):
            add(f, wl, v, fam, src)
    print(f"  {name}: labels {labels}, {len(cases) - n0} new cases (+ Mathilda PASS rows)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    cases = {}

    def add(f, wl, verdict, family, src):
        k = hashlib.sha1(f"{f}|{wl}".encode()).hexdigest()[:16]
        c = cases.get(k)
        if c is None:
            cases[k] = {"key": k, "f": f, "F": wl, "verdict": verdict, "family": family, "srcs": [src]}
        else:
            c["srcs"].append(src)
            if c["verdict"] != verdict:       # one text judged both ways (two builds): not usable
                c["verdict"] = "conflict"

    collect_json(cases, add)
    collect_266(cases, add, a.jobs)
    with open(a.out, "w") as out:
        for c in cases.values():
            if c["verdict"] in ("zero", "nonzero"):
                out.write(json.dumps(c) + "\n")
    from collections import Counter
    print(f"{len(cases)} distinct cases: {dict(Counter(c['verdict'] for c in cases.values()))} -> {a.out}")


if __name__ == "__main__":
    main()
