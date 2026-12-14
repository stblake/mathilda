#!/usr/bin/env python3.11
"""run.py -- benchmark 275, the piecewise-integrand battery of NIntegrate
(issue #159): every case of corpus.jsonl in Mathilda, scored against the exact
value, one process per case.

    PY=/usr/local/bin/python3.11; B=benchmarks/275-nintegrate-piecewise
    $PY $B/run.py --binary ./Mathilda --out results/after.jsonl
    $PY $B/run.py --binary ./Mathilda --cases F01,B03 --out results/probe.jsonl
    $PY $B/run.py --report results/before.jsonl results/after.jsonl [--md REPORT.md]

The reference column is read from reference.jsonl (the reference kernel's
answers to the same text, recorded once by hand; this script never starts the
reference kernel).

Each row: id, status, value, digits (-log10 relative error against the exact
value, absolute when it is 0; capped at 16, or at the WorkingPrecision), time_s
(the best of the timed calls: the call is evaluated once to get its value and
messages, then timed; a call under 0.3 s is timed as 3 batches and the best
batch mean kept), messages.  Status: OK (>= 6 digits; >= WP/2 at
WorkingPrecision), INACCURATE (2 up to that), WRONG (< 2), TIMEOUT, ERROR (not
a number).
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import tempfile

import mpmath

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
GTIMEOUT = shutil.which("gtimeout") or "/usr/local/bin/gtimeout"
TIMEOUT = 120

WL_SCRIPT = r"""$HistoryLength = 0;
bw = First[AbsoluteTiming[br = EXPR;]];
Print["@@VAL ", ToString[br, InputForm]];
Print["@@WARM ", Round[10^9 bw]];
bt1 = First[AbsoluteTiming[Quiet[EXPR];]];
If[bt1 < 0.3,
  bn = Max[1, Min[200, Ceiling[0.1/Max[bt1, 10.^-6]]]];
  bbest = Min[Table[First[AbsoluteTiming[Quiet[Do[EXPR, {bn}]]]]/bn, {3}]],
  bn = 1; bbest = bt1];
Print["@@TIME ", Round[10^9 bbest], " ", bn];
"""
MSG_RE = re.compile(r"\b([A-Z$][A-Za-z0-9$`]*)::([A-Za-z][A-Za-z0-9]*)\b")
mpmath.mp.dps = 60


def load(path):
    with open(path) as fh:
        return [json.loads(line) for line in fh if line.strip()]


def parse_value(s):
    s = (s or "").strip()
    if not s or re.search(r"[A-Za-z_]{2,}|\[", s):
        return None
    s = re.sub(r"`[\d.]*", "", s).replace("*^", "e")
    try:
        return mpmath.mpf(s)
    except Exception:  # noqa: BLE001
        return None


def score(case, v):
    if v is None:
        return None, "ERROR"
    cap = case["wp"] or 16
    r = mpmath.mpf(case["ref"])
    err = abs(v - r)
    d = float(cap) if err == 0 else -float(mpmath.log10(err / (abs(r) if r != 0 else 1)))
    d = round(max(min(d, cap), -99.0), 2) + 0.0
    thr = case["wp"] / 2 if case["wp"] else 6
    return d, "OK" if d >= thr else ("INACCURATE" if d >= 2 else "WRONG")


def run_case(case, binary, tmpdir):
    path = os.path.join(tmpdir, f"{case['id']}.m")
    with open(path, "w") as fh:
        fh.write(WL_SCRIPT.replace("EXPR", case["expr"]))
    try:
        p = subprocess.run([GTIMEOUT, "-s", "KILL", str(TIMEOUT), binary, "-file", path],
                           capture_output=True, text=True, cwd=ROOT, stdin=subprocess.DEVNULL)
        out, err, rc = p.stdout, p.stderr, p.returncode
    except Exception as e:  # noqa: BLE001
        out, err, rc = "", str(e), 1
    vals = {}
    for line in out.splitlines():
        m = re.match(r"^@@(VAL|WARM|TIME) ?(.*)$", line)
        if m:
            vals[m.group(1)] = m.group(2).strip()
    row = {"id": case["id"], "group": case["group"], "dim": case["dim"]}
    if "VAL" not in vals:
        row.update(status="TIMEOUT" if rc in (124, 137, -9) else "ERROR", value=None, digits=None,
                   time_s=None, messages=[])
        return row
    warm = out.split("@@WARM")[0] + "\n" + err
    v = parse_value(vals["VAL"])
    d, st = score(case, v)
    t = vals.get("TIME", vals.get("WARM", "0")).split()[0]
    row.update(status=st, value=vals["VAL"], digits=d, time_s=int(t) / 1e9,
               messages=sorted({f"{a}::{b}" for a, b in MSG_RE.findall(warm)}))
    return row


def summary(rows):
    n = len(rows)
    ok = sum(r["status"] == "OK" for r in rows)
    ts = sorted(r["time_s"] for r in rows if r.get("time_s") is not None)
    tot = sum(ts)
    med = ts[len(ts) // 2] if ts else float("nan")
    return f"{ok}/{n} OK, total {tot:.2f} s, median {med * 1000:.1f} ms"


def report(paths, md=None):
    corpus = {c["id"]: c for c in load(os.path.join(HERE, "corpus.jsonl"))}
    cols = [(os.path.splitext(os.path.basename(p))[0], {r["id"]: r for r in load(p)}) for p in paths]
    refp = os.path.join(HERE, "reference.jsonl")
    if os.path.exists(refp):
        cols.append(("reference", {r["id"]: r for r in load(refp)}))
    lines = ["| id | integral | exact | " + " | ".join(f"{n} digits | {n} time" for n, _ in cols) + " |",
             "|---|---|---|" + "---|---|" * len(cols)]
    for cid, c in corpus.items():
        cells = []
        for _, rs in cols:
            r = rs.get(cid)
            if not r:
                cells += ["", ""]
                continue
            dg = "" if r.get("digits") is None else f"{r['digits']:.1f}"
            mark = "" if r["status"] == "OK" else f" {r['status']}"
            msg = (" " + ",".join(m.split("::")[1] for m in r.get("messages", []))) if r.get("messages") else ""
            tm = "" if r.get("time_s") is None else f"{r['time_s'] * 1000:.1f} ms"
            cells += [dg + mark + msg, tm]
        expr = c["expr"].replace("NIntegrate[", "", 1)[:-1].replace("|", "\\|")
        lines.append(f"| {cid} | `{expr}` | {c['ref'][:12]} | " + " | ".join(cells) + " |")
    out = ["Summary:", ""] + [f"- **{n}**: {summary(list(rs.values()))}" for n, rs in cols] + ["", *lines]
    text = "\n".join(out) + "\n"
    if md:
        with open(md, "w") as fh:
            fh.write(text)
    print("\n".join(out[:len(cols) + 2]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--out")
    ap.add_argument("--cases")
    ap.add_argument("--report", nargs="+")
    ap.add_argument("--md")
    a = ap.parse_args()
    if a.report:
        report([p if os.path.isabs(p) else os.path.join(HERE, p) for p in a.report],
               a.md and (a.md if os.path.isabs(a.md) else os.path.join(HERE, a.md)))
        return
    corpus = load(os.path.join(HERE, "corpus.jsonl"))
    if a.cases:
        want = set(a.cases.split(","))
        corpus = [c for c in corpus if c["id"] in want]
    out = a.out if os.path.isabs(a.out) else os.path.join(HERE, a.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rows = []
    with tempfile.TemporaryDirectory() as td, open(out, "w") as fh:
        for c in corpus:
            r = run_case(c, os.path.abspath(a.binary), td)
            rows.append(r)
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(f"{r['id']} {r['status']:10s} {r['digits']} {r['time_s']} {' '.join(r['messages'])}", flush=True)
    print(summary(rows))


if __name__ == "__main__":
    main()
