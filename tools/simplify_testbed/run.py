#!/usr/bin/env python3
"""run.py -- run Simplify[D[F, x] - f] over the testbed's cases (collect.py) and classify.

    python3 tools/simplify_testbed/run.py                    # the full set, tiers 10 s then 60 s
    python3 tools/simplify_testbed/run.py --sample 500       # a deterministic sample (by key)
    python3 tools/simplify_testbed/run.py --only 263         # cases from one benchmark
    python3 tools/simplify_testbed/run.py --keys k1,k2       # named cases
    python3 tools/simplify_testbed/run.py --class C3         # the cases of one triage class
    python3 tools/simplify_testbed/run.py --retabulate       # outcomes + REPORT from the cache only
    python3 tools/simplify_testbed/run.py --tiers 10         # a single tier

Outcome of each case (its verdict comes from PossibleZeroQ[D[F, x] - f], collect.py):

    zero cases     ZERO (time band <0.1 / <1 / <10 / <60 s), RESIDUE (Simplify returned
                   something else), TIMEOUT, MEMOUT (MemoryConstrained caught it), MEMKILL
                   (the process passed the external RSS cap, SIMPTB_RSS_CAP_MB, 2500 by
                   default: an allocation MemoryConstrained does not see), CRASH
    nonzero cases  OK-NONZERO, UNSOUND (Simplify returned 0 -- re-confirmed by triage.py
                   at 50 digits before it is believed), TIMEOUT, MEMOUT, CRASH
    either         PARSE, DSLOW (D itself over 60 s): not a Simplify measurement

Tiers: every case runs at the first budget; a case that ran out of it (TIMEOUT, MEMOUT,
CRASH) is rerun at the next one.  Results are cached in results/cache.jsonl keyed by the Mathilda build
stamp (shootout.mathilda_stamp), the case and the budget, so a rerun of an unchanged build
measures nothing twice.  A full (unfiltered) run writes results/<date>.json and appends a
line to history.jsonl; a filtered one writes results/<date>-partial.json.  The
ratchet against the previous full run is triage.py --ratchet.
"""
import argparse
import collections
import datetime
import json
import os
import re
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "tools", "integration_shootout"))
import adapters as A  # noqa: E402
import shootout as SH  # noqa: E402

BENCH = os.path.join(REPO, "benchmarks", "267-simplify-residuals")
CASES = os.path.join(BENCH, "cases.jsonl")
RDIR = os.path.join(BENCH, "results")
DRIVER = os.path.join(HERE, "driver.m")


def load_cases(path=CASES):
    return [json.loads(ln) for ln in open(path)]


def band(t):
    return "<0.1" if t < 0.1 else "<1" if t < 1 else "<10" if t < 10 else "<60"


def outcome(case, rec):
    """The run record of one case at its final tier -> outcome label."""
    st = rec["status"]
    if st in ("PARSE", "DSLOW", "TIMEOUT", "MEMOUT", "MEMKILL", "CRASH"):
        return st
    if case["verdict"] == "zero":
        return "ZERO" if st == "ZERO" else "RESIDUE"
    return "UNSOUND" if st == "ZERO" else "OK-NONZERO"


RSS_CAP_KB = int(os.environ.get("SIMPTB_RSS_CAP_MB", "2500")) * 1024


def run_capped(cmd, timeout, env):
    """Run cmd; kill it past `timeout` seconds or past RSS_CAP_KB of resident memory.

    MemoryConstrained does not see every allocation (a FLINT or GMP call allocates
    outside Mathilda's accounting), and one runaway case can take a 16 GB machine down
    with seven others running beside it -- so the cap is enforced from outside, by
    polling the process's RSS.  -> (stdout, killed_for_memory)."""
    import subprocess
    with tempfile.TemporaryFile("w+") as fo:
        p = subprocess.Popen(cmd, stdout=fo, stderr=subprocess.DEVNULL, text=True, cwd=REPO, env=env)
        t0, killed = time.time(), False
        while p.poll() is None:
            time.sleep(0.25)
            try:
                rss = int(subprocess.run(["ps", "-o", "rss=", "-p", str(p.pid)], capture_output=True,
                                         text=True).stdout.strip() or 0)
            except ValueError:
                rss = 0
            if rss > RSS_CAP_KB:
                p.kill()
                killed = True
            elif time.time() - t0 > timeout:
                p.kill()
        p.wait()
        fo.seek(0)
        return fo.read(), killed


def run_chunk(chunk, T, tmpdir, env):
    """chunk: [case] -> {key: record}.  One Mathilda process per chunk."""
    body = [f'Get["{DRIVER}"];']
    for c in chunk:
        body.append(f'stRun["{c["key"]}", {c["f"]}, "{c["F"]}", {T}];')
    fd, path = tempfile.mkstemp(suffix=".m", dir=tmpdir)
    with os.fdopen(fd, "w") as fh:
        fh.write("\n".join(body) + "\n")
    # every case may use its whole budget, and D its own 60 s
    out, killed = run_capped([A.MATHILDA, "-file", path], 30 + len(chunk) * (1.5 * T + 10), env)
    os.unlink(path)
    got = {}
    if killed and len(chunk) == 1:      # alone and over the RSS cap: that case is the culprit
        got[chunk[0]["key"]] = {"status": "MEMKILL", "cpu": 0.0, "dcpu": 0.0, "lr": 0, "ls": 0,
                                "text": "", "stats": ""}
    for ln in out.splitlines():
        p = ln.split("\t")
        if len(p) >= 9 and p[0] == "@@S":
            try:
                got[p[1]] = {"status": p[2], "cpu": float(p[3]), "dcpu": float(p[4]), "lr": int(p[5]),
                             "ls": int(p[6]), "text": p[7], "stats": p[8]}
            except ValueError:
                pass
    return got


def run_all(todo, T, jobs, chunk, cache_out, stamp, progress=True):
    tmpdir = tempfile.mkdtemp(prefix="simptb-")
    env = dict(os.environ, MATHILDA_SIMP_STATS="1")
    chunks = [todo[i:i + chunk] for i in range(0, len(todo), chunk)]
    res, done, t0 = {}, 0, time.time()

    def work(ch):
        got = run_chunk(ch, T, tmpdir, env)
        for c in ch:                          # a crash or a runaway takes its chunk: rerun alone
            if c["key"] not in got:
                got.update(run_chunk([c], T, tmpdir, env))
                got.setdefault(c["key"], {"status": "CRASH", "cpu": 0.0, "dcpu": 0.0, "lr": 0, "ls": 0,
                                          "text": "", "stats": ""})
        return ch, got

    with ThreadPoolExecutor(jobs) as ex:
        for ch, got in ex.map(work, chunks):
            for c in ch:
                rec = dict(got[c["key"]], key=c["key"], T=T, stamp=stamp)
                res[c["key"]] = rec
                cache_out.write(json.dumps(rec) + "\n")
            cache_out.flush()
            done += len(ch)
            if progress and (done % 500 < chunk or done == len(todo)):
                el = time.time() - t0
                print(f"    T={T}: {done}/{len(todo)}  {el:.0f}s  ETA {el / done * (len(todo) - done):.0f}s",
                      flush=True)
    return res


def binary_digest(path):
    """The first 12 hex digits of the binary's sha1. The shootout stamp is an mtime, and
    two copies made in the same second (an A/B pair) would share its cache."""
    import hashlib
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()[:12]


def load_cache(stamp):
    """{(key, T): record} for the current build."""
    out = {}
    path = os.path.join(RDIR, "cache.jsonl")
    if os.path.exists(path):
        for ln in open(path):
            try:
                r = json.loads(ln)
            except ValueError:
                continue
            if r.get("stamp") == stamp:
                out[(r["key"], r["T"])] = r
    return out


def select(cases, a):
    sel = cases
    if a.only:
        pre = tuple(a.only.split(","))
        sel = [c for c in sel if any(s[0].startswith(pre) for s in c["srcs"])]
    if a.keys or a.keys_file:
        ks = set(a.keys.split(",")) if a.keys else set(open(a.keys_file).read().split())
        sel = [c for c in sel if c["key"] in ks]
    if a.cls:
        tri = json.load(open(os.path.join(BENCH, "triage.json")))
        ks = set(tri["classes"].get(a.cls, {}).get("keys", []))
        sel = [c for c in sel if c["key"] in ks]
    if a.sample:
        sel = sorted(sel, key=lambda c: c["key"])[:a.sample]
    return sel


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tiers", default="10,60")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--chunk", type=int, default=20)
    ap.add_argument("--sample", type=int)
    ap.add_argument("--only")
    ap.add_argument("--keys")
    ap.add_argument("--keys-file", help="whitespace-separated case keys")
    ap.add_argument("--out", help="results file name (default <date>[-partial].json)")
    ap.add_argument("--class", dest="cls")
    ap.add_argument("--retabulate", action="store_true")
    a = ap.parse_args()
    tiers = [int(t) for t in a.tiers.split(",")]
    os.makedirs(RDIR, exist_ok=True)
    cases = load_cases()
    sel = select(cases, a)
    partial = len(sel) != len(cases)
    stamp = SH.mathilda_stamp() + "-" + binary_digest(A.MATHILDA)
    cache = load_cache(stamp)
    ver = os.popen(f"{A.MATHILDA} -v").read().split("\n")[0]
    load = os.getloadavg()[0]
    print(f"{len(sel)} cases ({'subset' if partial else 'full'}), tiers {tiers}, {a.jobs} jobs, "
          f"load {load:.1f}, {ver}", flush=True)

    final = {}
    t_start = time.time()
    with open(os.path.join(RDIR, "cache.jsonl"), "a") as cache_out:
        todo = sel
        for i, T in enumerate(tiers):
            have = {c["key"]: cache[(c["key"], T)] for c in todo if (c["key"], T) in cache}
            need = [c for c in todo if c["key"] not in have]
            print(f"  tier {T}s: {len(todo)} cases, {len(have)} cached, {len(need)} to run", flush=True)
            if need and not a.retabulate:
                have.update(run_all(need, T, a.jobs, a.chunk, cache_out, stamp))
            final.update(have)
            # the next tier reruns the cases that ran out of budget (a NONZERO result came back
            # inside its budget: a larger one would not change it)
            todo = [c for c in todo if c["key"] in have
                    and have[c["key"]]["status"] in ("TIMEOUT", "MEMOUT", "CRASH")]   # not MEMKILL
    wall = time.time() - t_start

    byk = {c["key"]: c for c in sel}
    rows = []
    for k, rec in final.items():
        c = byk[k]
        o = outcome(c, rec)
        rows.append({"key": k, "verdict": c["verdict"], "outcome": o,
                     "band": band(rec["cpu"]) if o == "ZERO" else "", "cpu": rec["cpu"], "dcpu": rec["dcpu"],
                     "T": rec["T"], "lr": rec["lr"], "ls": rec["ls"], "text": rec["text"], "stats": rec["stats"],
                     "family": c["family"], "bench": c["srcs"][0][0][:3], "nsrc": len(c["srcs"]),
                     "systems": sorted({s[2].split(":")[0] for s in c["srcs"]})})
    tally = collections.Counter(r["outcome"] for r in rows)
    bands = collections.Counter(r["band"] for r in rows if r["outcome"] == "ZERO")
    zc = [r["cpu"] for r in rows if r["verdict"] == "zero"]
    zc.sort()
    pct = (lambda q: zc[min(len(zc) - 1, int(q * len(zc)))] if zc else 0)
    summary = {"date": datetime.date.today().isoformat(), "version": ver, "stamp": stamp, "load": load,
               "cases": len(rows), "partial": partial, "tiers": tiers, "wall": round(wall, 1),
               "outcomes": dict(tally), "zero_bands": dict(bands),
               "cpu_total": round(sum(r["cpu"] for r in rows), 1), "p50": pct(0.5), "p95": pct(0.95),
               "p99": pct(0.99)}
    name = a.out or (summary["date"] + ("-partial" if partial else "") + ".json")
    json.dump({"summary": summary, "rows": rows}, open(os.path.join(RDIR, name), "w"), indent=0)
    if not partial and not a.retabulate:
        with open(os.path.join(BENCH, "history.jsonl"), "a") as h:
            h.write(json.dumps(summary) + "\n")
    print(json.dumps(summary, indent=1))
    print(f"-> results/{name}")


if __name__ == "__main__":
    main()
