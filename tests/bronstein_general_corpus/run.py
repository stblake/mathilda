#!/usr/bin/env python3
"""run.py -- run tests/bronstein_general_corpus/corpus.m, one process per case,
with a hard time cap and a resident-memory cap, and print a table.

    python3 run.py --engine DIR [--mode general|ship] [--filter REGEX]
                   [--cat elementary,...] [--time 60] [--rss 3000] [--jobs 2]
                   [--out results.json (merged by id)] [--expr 'INTEGRAND' ...] [--list]

DIR holds ./Mathilda and src/internal.  --mode general calls
Bronstein`Private`brGeneralIntegrate; --mode ship calls
Integrate[f, x, Method -> "Bronstein"].  --filter matches the id, the category
or a tag.  --expr runs integrands given on the command line instead.

Outcome (column 'class'), worst first:
  WRONG         an answer whose derivative is not the integrand at 37/17
  FALSE-CERT    "NonElementary" for a derivative of an elementary function
  ANSWERED-NE   a verified answer to a case recorded as non-elementary
                (the corpus record or the check is wrong: resolve by hand)
  CRASH, INTERNAL, TIMEOUT, MEMORY
  UNVERIFIED    an answer that could not be checked
  UNIMPL, DECLINE   a known gap / a give-up
  BRANCH        right by the sample point, wrong on another branch
  OK            verified answer, or a certificate on a non-elementary case
Exit status 1 if there is a WRONG, FALSE-CERT or ANSWERED-NE.
"""
import argparse, json, os, re, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORDER = ["WRONG", "FALSE-CERT", "ANSWERED-NE", "CRASH", "INTERNAL", "TIMEOUT", "MEMORY",
         "UNVERIFIED", "UNIMPL", "DECLINE", "BRANCH", "OK"]


def capped(cmd, cwd, env, cap, rss_mb, stdin=None):
    """(stdout, status, seconds, peak MB); status ok | TIMEOUT | MEMORY | CRASH"""
    p = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         stdin=subprocess.PIPE if stdin is not None else subprocess.DEVNULL, text=True, errors="replace",
                         start_new_session=True)
    state = {"why": "ok", "peak": 0}
    t0 = time.monotonic()

    def watch():
        while p.poll() is None:
            # the whole session: FriCAS runs its kernel in a child process
            o = subprocess.run(["ps", "-A", "-o", "pgid=,rss="], capture_output=True, text=True).stdout
            mb = sum(int(a[1]) for a in (l.split() for l in o.splitlines()) if a[0] == str(p.pid)) // 1024
            state["peak"] = max(state["peak"], mb)
            if mb > rss_mb or time.monotonic() - t0 > cap:
                state["why"] = "MEMORY" if mb > rss_mb else "TIMEOUT"
                try: os.killpg(p.pid, 9)
                except OSError: pass
                return
            time.sleep(0.25)
    w = threading.Thread(target=watch, daemon=True); w.start()
    out, _ = p.communicate(stdin); secs = time.monotonic() - t0; w.join()
    if state["why"] == "ok" and p.returncode != 0: state["why"] = "CRASH"
    return out, state["why"], secs, state["peak"]


def classify(expect, d, status):
    v, ck = d.get("verdict"), d.get("check")
    if v == "ANSWER":
        if ck in ("WRONG", "BAD-NO-HOME"): return "WRONG"
        if ck in ("OK", "BRANCH"):
            return "ANSWERED-NE" if expect == "nonelementary" else ck
        return "UNVERIFIED"
    if v == "NonElementary": return "FALSE-CERT" if expect in ("elementary", "undecided") else "OK"
    if v in ("Unimplemented", "UNEVALUATED"): return "OK" if expect == "undecided" else "UNIMPL"
    if v == "Internal": return "INTERNAL"
    if v == "Decline": return "DECLINE"
    if v == "TIMEOUT": return "TIMEOUT"
    return status if status != "ok" else "CRASH"


def run_case(a, rec):
    env = dict(os.environ, GC_CORPUS=str(a.corpus), GC_MODE=a.mode, GC_CAP=str(max(5, int(a.time * 0.8))),
               GC_CHECK=str(max(5, int(a.time * 0.15))))
    env.pop("GC_F", None)
    env["GC_ID"] = rec["id"]
    if "expr" in rec: env["GC_F"] = rec["expr"]
    out, st, secs, peak = capped(["./Mathilda", "-file", str(HERE / "check.m")], a.engine, env, a.time, a.rss)
    d = {}
    for l in out.splitlines():
        m = re.match(r"@@(\w+) (.*)", l)
        if m: d[m.group(1)] = m.group(2)
    if d.get("verdict") == "UNEVALUATED":      # --mode ship reports by messages
        m = re.search(r"Integrate::(nonelem|incomplete): .*?(?:\(([^()]*)\)\.)?$", out, re.M)
        if m and m.group(1) == "nonelem": d["verdict"] = "NonElementary"
        d["reason"] = (m.group(2) or m.group(1)) if m else ""
    r = {"id": rec["id"], "cat": rec.get("cat", ""), "expect": rec.get("expect", "?"), "class": classify(rec.get("expect", "?"), d, st),
         "verdict": d.get("verdict", st), "reason": d.get("reason", ""), "check": d.get("check", ""), "points": d.get("points", ""),
         "seconds": round(float(d["seconds"]), 2) if "seconds" in d else None, "wall": round(secs, 1), "mb": peak,
         "leaves": int(d["leaves"]) if "leaves" in d else None, "f": d.get("f", rec.get("expr", "")), "answer": d.get("answer", "")[:3000]}
    if r["class"] == "CRASH": r["tail"] = out[-600:]
    return r


def show(r):
    s = "-" if r["seconds"] is None else f"{r['seconds']:.2f}"
    x = r["reason"] or (f"leaves {r['leaves']} {r['points']}" if r["leaves"] else "")
    print(f"{r['class']:11s} {r['id']:16s} {r['expect'][:7]:7s} {s:>7s}s {r['mb']:5d}MB  {x[:90]}", flush=True)


def export(a):
    """the records without their expressions, from Mathilda itself"""
    src = ('Get[Environment["GC_CORPUS"]]; Do[Print["@@", StringJoin[Riffle[{r["id"], r["cat"], r["expect"], '
           'StringJoin[Riffle[r["tags"], ","]], ToString[FullForm[ReleaseHold[r["f"]]]]}, "\\t"]]], {r, bronsteinGeneralCorpus}];')
    f = Path(os.environ.get("TMPDIR", "/tmp")) / f"gc_export_{os.getpid()}.m"
    f.write_text(src)
    try:
        out, st, _, _ = capped(["./Mathilda", "-file", str(f)], a.engine, dict(os.environ, GC_CORPUS=str(a.corpus)), 120, 3000)
    finally: f.unlink()
    recs = [dict(zip(("id", "cat", "expect", "tags", "full"), l[2:].split("\t"))) for l in out.splitlines() if l.startswith("@@")]
    if not recs: sys.exit("no records: " + out[-500:])
    return recs


def select(recs, flt, cat):
    if cat: recs = [r for r in recs if r["cat"] in cat.split(",")]
    if flt: recs = [r for r in recs if re.search(flt, " ".join((r["id"], r["cat"], r["tags"])))]
    return recs


def merge(path, res):
    """write res into the results file, replacing the records of the same id"""
    old = {r["id"]: r for r in json.loads(Path(path).read_text())} if Path(path).exists() else {}
    old.update({r["id"]: r for r in res})
    Path(path).write_text(json.dumps(list(old.values()), indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=str(HERE.parent.parent)); ap.add_argument("--mode", default="general", choices=["general", "ship"])
    ap.add_argument("--corpus", default=str(HERE / "corpus.m")); ap.add_argument("--filter"); ap.add_argument("--cat")
    ap.add_argument("--time", type=float, default=60); ap.add_argument("--rss", type=int, default=3000)
    ap.add_argument("--jobs", type=int, default=2); ap.add_argument("--out"); ap.add_argument("--expr", nargs="*"); ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    recs = [{"id": f"expr-{i + 1}", "expr": e} for i, e in enumerate(a.expr)] if a.expr else select(export(a), a.filter, a.cat)
    if a.list:
        for r in recs: print(r["id"], r["cat"], r["expect"], r["tags"], sep="\t")
        return
    res = []
    with ThreadPoolExecutor(a.jobs) as ex:
        for r in ex.map(lambda q: run_case(a, q), recs):
            res.append(r); show(r)
            if a.out: merge(a.out, [r])
    n = {}
    for r in res: n[r["class"]] = n.get(r["class"], 0) + 1
    print("\nTOTAL", len(res), " ".join(f"{k}={n[k]}" for k in ORDER if k in n))
    sys.exit(1 if any(k in n for k in ORDER[:3]) else 0)


if __name__ == "__main__":
    main()
