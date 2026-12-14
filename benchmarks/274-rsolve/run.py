#!/usr/bin/env python3
"""274-rsolve: RSolve / RSolveValue against the stored reference outputs.

    python3 benchmarks/274-rsolve/run.py                     # all cases, REPORT.md + results/<date>.json
    python3 benchmarks/274-rsolve/run.py --cases I01,H06     # a subset (REPORT-partial.md)
    python3 benchmarks/274-rsolve/run.py --binary ./Mathilda --timeout 60 -j 2

Every case runs in its own Mathilda process (`Mathilda -file`), with a timeout.
The reference column is read from reference.jsonl, produced ONCE by
reference_run.wl; this pipeline never starts the reference kernel.  The
verdict for each case is computed by classify.m, again in its own Mathilda
process: it parses the input, Mathilda's answer and the reference's answer,
checks Mathilda's answer by substitution into every equation (n = 0..20,
random rational constants, 40 digits) and compares the two families.
"""
import argparse
import concurrent.futures as cf
import datetime
import json
import os
import re
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CLASSES = ["SAME", "EQUIVALENT", "DIFFERENT-BUT-CORRECT", "WRONG", "UNEVALUATED", "REF-FAIL"]


def load_corpus():
    cases = []
    pat = re.compile(r'^\{"([A-Z0-9]+)", "([a-z0-9-]+)", "(.*)"\},?$')
    for line in open(os.path.join(HERE, "corpus.m")):
        m = pat.match(line.strip())
        if m:
            cases.append({"id": m.group(1), "cat": m.group(2), "input": m.group(3)})
    return cases


def load_reference():
    ref = {}
    for line in open(os.path.join(HERE, "reference.jsonl")):
        d = json.loads(line)
        ref[d["id"]] = d
    return ref


def mstr(s):
    """A Mathilda string literal."""
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def run_mathilda(binary, script, timeout):
    with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False) as f:
        f.write(script)
        path = f.name
    try:
        t0 = time.time()
        p = subprocess.run([binary, "-file", path], capture_output=True, text=True, timeout=timeout)
        return p.stdout, time.time() - t0, False
    except subprocess.TimeoutExpired:
        return "", timeout, True
    finally:
        os.unlink(path)


def solve_case(binary, case, timeout):
    script = ("{rs274t, rs274r} = AbsoluteTiming[" + case["input"] + "];\n"
              'Print["@@TIME ", ToString[rs274t, InputForm]];\n'
              'Print["@@OUT ", ToString[rs274r, InputForm]];\n')
    out, wall, to = run_mathilda(binary, script, timeout)
    if to:
        return {"status": "timeout", "time": timeout, "output": "$TimedOut"}
    t = re.search(r"^@@TIME (.*)$", out, re.M)
    o = re.search(r"^@@OUT (.*)$", out, re.M)
    if not o:
        return {"status": "error", "time": wall, "output": "$Failed"}
    output = o.group(1).strip()
    try:
        tm = float(t.group(1).replace("*^", "e"))
    except Exception:
        tm = wall
    status = "unevaluated" if ("RSolve[" in output or "RSolveValue[" in output) else "ok"
    return {"status": status, "time": tm, "output": output}


def classify(binary, case, mres, ref, timeout):
    script = ('Get[' + mstr(os.path.join(HERE, "classify.m")) + '];\n'
              'Print["@@VERDICT ", ToString[clsVerdict[' + ", ".join(
                  mstr(x) for x in (case["input"], mres["output"], ref["output"], ref["status"])) +
              '], InputForm]];\n')
    out, _, to = run_mathilda(binary, script, timeout)
    v = re.search(r'^@@VERDICT \{"([A-Z-]+)", "(.*)"\}$', out, re.M)
    if to or not v:
        return ("WRONG" if mres["status"] == "ok" else "UNEVALUATED",
                "classifier " + ("timed out" if to else "failed"))
    return v.group(1), v.group(2)


def one(binary, case, ref, timeout):
    mres = solve_case(binary, case, timeout)
    cls, note = classify(binary, case, mres, ref, timeout * 2)
    return dict(case, mathilda=mres, reference=ref, cls=cls, note=note)


def report(rows, partial, stamp):
    lines = ["# 274: RSolve against the reference" + (" (partial run)" if partial else ""), "",
             f"Run {stamp}, {len(rows)} cases, load average at the end {os.getloadavg()[0]:.1f}."
             " Times are the in-process `AbsoluteTiming` of the call, in seconds; the reference's were"
             " recorded once by reference_run.wl.",
             "Verdicts are computed by Mathilda (`classify.m`) from the stored reference outputs.", ""]
    cats = []
    for r in rows:
        if r["cat"] not in cats:
            cats.append(r["cat"])
    lines.append("| category | cases | " + " | ".join(CLASSES) + " |")
    lines.append("|---|---|" + "---|" * len(CLASSES))
    for c in cats + ["all"]:
        rs = [r for r in rows if c == "all" or r["cat"] == c]
        cnt = [sum(1 for r in rs if r["cls"] == k) for k in CLASSES]
        lines.append(f"| {'**all**' if c == 'all' else c} | {len(rs)} | " + " | ".join(map(str, cnt)) + " |")
    both = [r for r in rows if r["mathilda"]["status"] == "ok" and r["reference"]["status"] == "ok"]
    if both:
        mt = sorted(r["mathilda"]["time"] for r in both)
        rt = sorted(r["reference"]["time"] for r in both)
        med = lambda v: v[len(v) // 2]
        faster = sum(1 for r in both if r["mathilda"]["time"] <= r["reference"]["time"])
        lines += ["", "## Timing (cases both systems answered)", "",
                  f"- {len(both)} cases; median Mathilda {med(mt):.3f} s, median reference {med(rt):.3f} s;"
                  f" total Mathilda {sum(mt):.2f} s, total reference {sum(rt):.2f} s.",
                  f"- Mathilda is as fast or faster on {faster} of {len(both)}."]
    lines += ["", "## Cases", "", "| id | category | verdict | Mathilda s | reference s | note | input |",
              "|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['id']} | {r['cat']} | {r['cls']} | {r['mathilda']['time']:.3f} | "
                     f"{r['reference']['time']:.3f} | {r['note']} | `{r['input']}` |")
    lines += ["", "## Outputs", ""]
    for r in rows:
        lines += [f"**{r['id']}** `{r['input']}`", "",
                  f"- Mathilda: `{r['mathilda']['output']}`",
                  f"- reference: `{r['reference']['output']}`", ""]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--timeout", type=float, default=60)
    ap.add_argument("--cases", default="")
    ap.add_argument("-j", type=int, default=2)
    a = ap.parse_args()
    cases = load_corpus()
    ref = load_reference()
    if a.cases:
        want = set(a.cases.split(","))
        cases = [c for c in cases if c["id"] in want]
    with cf.ThreadPoolExecutor(a.j) as ex:
        rows = list(ex.map(lambda c: one(a.binary, c, ref[c["id"]], a.timeout), cases))
    for r in rows:
        print(f"{r['id']:4} {r['cls']:22} {r['mathilda']['time']:7.3f} {r['note']}")
    stamp = datetime.date.today().isoformat()
    partial = bool(a.cases)
    md = report(rows, partial, stamp)
    open(os.path.join(HERE, "REPORT-partial.md" if partial else "REPORT.md"), "w").write(md)
    if not partial:
        os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
        json.dump(rows, open(os.path.join(HERE, "results", stamp + ".json"), "w"), indent=1)
        summary = {k: sum(1 for r in rows if r["cls"] == k) for k in CLASSES}
        with open(os.path.join(HERE, "history.jsonl"), "a") as h:
            h.write(json.dumps({"date": stamp, "cases": len(rows), **summary}) + "\n")
    bad = sum(1 for r in rows if r["cls"] == "WRONG")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
