"""fuzz.py -- malformed, degenerate and extreme inputs to every algebraic-curves head (benchmark 268).

Each line of fuzz_inputs.txt runs in its OWN Mathilda process (a crash names its input), under a
TimeConstrained limit and a process timeout.  Recorded per input: wall time, whether the process
survived, the messages issued, and the result's InputForm.  Classification:

  CRASH     the process died (signal / abort) or printed no result
  HANG      the TimeConstrained limit fired, or the process timeout did
  UNEVAL    returned unevaluated (with or without a message) -- the expected outcome for bad input
  VALUE     returned a value; the report shows it for review
"""
import concurrent.futures as cf
import json
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MATHILDA = os.environ.get("AC_MATHILDA", os.path.join(REPO, "Mathilda"))
LIMIT = int(os.environ.get("FUZZ_LIMIT", "20"))


def one(expr, tmpdir):
    fn = os.path.join(tmpdir, f"f{abs(hash(expr))}.m")
    open(fn, "w").write(
        f'r = TimeConstrained[{expr}, {LIMIT}, $fuzzTimeout];\n'
        'Print["@@RES " <> ToString[InputForm[r]]];\n')
    t0 = time.time()
    try:
        p = subprocess.run([MATHILDA, "-file", fn], capture_output=True, text=True, timeout=LIMIT * 3,
                           errors="replace")
        out, err, rc, to = p.stdout, p.stderr, p.returncode, False
    except subprocess.TimeoutExpired as e:
        out, err, rc, to = "", "", None, True
    wall = time.time() - t0
    res = None
    for line in out.splitlines():
        if line.startswith("@@RES "):
            res = line[6:]
    msgs = [l for l in (out + "\n" + err).splitlines() if "::" in l and not l.startswith("@@RES")]
    if to or (res and "$fuzzTimeout" in res):
        kind = "HANG"
    elif res is None or (rc not in (0, None)):
        kind = "CRASH"
    else:
        head = expr.split("[", 1)[0]
        kind = "UNEVAL" if res.startswith(head + "[") else "VALUE"
    return {"input": expr, "kind": kind, "wall": round(wall, 2), "rc": rc, "messages": msgs[:4],
            "result": (res or (err[-400:] if err else ""))[:600]}


def main():
    inputs = [l.strip() for l in open(os.path.join(HERE, "fuzz_inputs.txt")) if l.strip() and not l.startswith("#")]
    tmpdir = tempfile.mkdtemp(prefix="ac268fz-")
    with cf.ThreadPoolExecutor(int(os.environ.get("FUZZ_JOBS", "6"))) as ex:
        recs = list(ex.map(lambda e: one(e, tmpdir), inputs))
    with open(os.path.join(HERE, "results", "fuzz.jsonl"), "w") as fh:
        for r in recs:
            fh.write(json.dumps(r) + "\n")
    from collections import Counter
    print(Counter(r["kind"] for r in recs))
    for r in recs:
        if r["kind"] in ("CRASH", "HANG"):
            print(f"{r['kind']:6} {r['wall']:6.1f}s  {r['input']}\n        {r['result'][:300]}")


if __name__ == "__main__":
    main()
