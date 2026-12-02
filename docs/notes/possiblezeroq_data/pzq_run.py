#!/usr/bin/env python3
"""pzq_run.py -- the PossibleZeroQ measurements of docs/notes/possiblezeroq_design.tex.

    python3 docs/notes/possiblezeroq_data/pzq_run.py \
        --mathilda ./Mathilda \
        --cases benchmarks/267-simplify-residuals/cases.jsonl \
        --simplify benchmarks/267-simplify-residuals/results/v0.6944.json \
        --mode C --sets NZ,UZ,CZ --jobs 4

Cases are the labelled residuals r = D[F, x] - f of benchmark 267 (cases.jsonl, built by
tools/simplify_testbed/collect.py; the label is the PossibleZeroQ verdict recorded when
the integration benchmarks were verified).  Three strata, chosen deterministically:

    NZ   every case labelled nonzero (a wrong antiderivative)                    556
    UZ   every case labelled zero that Simplify did NOT prove 0 in the v0.6944 run
         (RESIDUE, TIMEOUT, MEMKILL, CRASH): PossibleZeroQ is the only judge   2 948
    CZ   a uniform sample (random.Random(20261202)) of the cases labelled zero that
         Simplify DID prove 0 -- an independent, sampling-free certificate     --ncz

One Mathilda process per chunk of cases, at most --jobs at once, each with a CPU budget
per test (--budget, inside Mathilda), a 1.5 GB MemoryConstrained, and an external RSS cap
(--rss-mb), because a GMP/FLINT allocation is invisible to MemoryConstrained.  Each
process writes MATHILDA_PZQ_PROFILE to its own file, from which the deciding stage and the
internal three-valued verdict (T/F/U: U is "undecided", which PossibleZeroQ reports as
True) of every test are read back.  Output: one JSON line per case in --out.
"""
import argparse
import json
import os
import random
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVER = os.path.join(HERE, "pzq_driver.m")


def load(a):
    cases = {}
    with open(a.cases) as fh:
        for ln in fh:
            c = json.loads(ln)
            cases[c["key"]] = c
    simp = {r["key"]: r["outcome"] for r in json.load(open(a.simplify))["rows"]}
    keys = sorted(cases)
    nz = [k for k in keys if cases[k]["verdict"] == "nonzero"]
    uz = [k for k in keys if cases[k]["verdict"] == "zero" and simp.get(k) != "ZERO"]
    cz_all = [k for k in keys if cases[k]["verdict"] == "zero" and simp.get(k) == "ZERO"]
    cz = random.Random(20261202).sample(cz_all, min(a.ncz, len(cz_all)))
    return cases, {"NZ": nz, "UZ": uz, "CZ": cz}


def run_capped(cmd, timeout, env, rss_kb):
    with tempfile.TemporaryFile("w+") as fo:
        p = subprocess.Popen(cmd, stdout=fo, stderr=subprocess.DEVNULL, text=True, env=env)
        t0 = time.time()
        killed = None
        while p.poll() is None:
            time.sleep(0.25)
            try:
                rss = int(subprocess.run(["ps", "-o", "rss=", "-p", str(p.pid)],
                                         capture_output=True, text=True).stdout.strip() or 0)
            except ValueError:
                rss = 0
            if rss > rss_kb:
                p.kill(); killed = "MEMKILL"
            elif time.time() - t0 > timeout:
                p.kill(); killed = "WALLKILL"
        p.wait()
        fo.seek(0)
        return fo.read(), killed


def parse_profile(path):
    """Profile lines of the PossibleZeroQ calls, cut into cases at the separator lines.

    The profile is written with MATHILDA_PZQ_PROFILE_EXPR=1, so each line ends with the
    tested expression; the separator is the line whose expression is the string "@@"."""
    blocks, cur = [], None
    if not os.path.exists(path):
        return blocks
    for ln in open(path, errors="replace"):
        p = ln.rstrip("\n").split("\t")
        if len(p) < 6:
            continue
        entry, caller, leaves, us, verdict, stage = p[:6]
        if len(p) >= 7 and p[6] in ('"@@"', '@@'):
            cur = []
            blocks.append(cur)
            continue
        if cur is not None and caller == "PossibleZeroQ":
            cur.append({"entry": entry, "us": float(us), "iv": verdict, "stage": stage,
                        "leaves": int(leaves)})
    return blocks


def run_chunk(chunk, a, cases, tmpdir):
    body = [f'Get["{DRIVER}"];']
    for k in chunk:
        c = cases[k]
        body.append(f'pzRun["{k}", {c["f"]}, "{c["F"]}", {a.budget}, "{a.mode}"];')
    fd, path = tempfile.mkstemp(suffix=".m", dir=tmpdir)
    with os.fdopen(fd, "w") as fh:
        fh.write("\n".join(body) + "\n")
    prof = path + ".prof"
    env = dict(os.environ, MATHILDA_PZQ_PROFILE=prof, MATHILDA_PZQ_PROFILE_EXPR="1")
    out, killed = run_capped([a.mathilda, "-file", path],
                             60 + len(chunk) * (1.5 * a.budget + 70), env, a.rss_mb * 1024)
    blocks = parse_profile(prof)
    got, order = {}, []
    for ln in out.splitlines():
        p = ln.split("\t")
        if len(p) >= 7 and p[0] == "@@P":
            got[p[1]] = {"verdict": p[3], "cpu": float(p[4]), "leaves": int(p[5]),
                         "dcpu": float(p[6])}
            if p[3] not in ("PARSE", "DSLOW"):
                order.append(p[1])
    # the k-th tested case owns the k-th profile block (a case aborted by its budget
    # writes its block's lines only if the outermost decision returned)
    for k, blk in zip(order, blocks):
        if blk:
            last = blk[-1]
            got[k].update(stage=last["stage"], iv=last["iv"], us=last["us"], nprof=len(blk))
    os.unlink(path)
    if os.path.exists(prof):
        os.unlink(prof)
    for k in chunk:
        if k not in got:
            got[k] = {"verdict": killed or "CRASH", "cpu": 0.0, "leaves": 0, "dcpu": 0.0}
    return got


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mathilda", default="./Mathilda")
    ap.add_argument("--cases", required=True)
    ap.add_argument("--simplify", required=True)
    ap.add_argument("--mode", default="C", choices=["C", "R", "K3"])
    ap.add_argument("--sets", default="NZ,UZ,CZ")
    ap.add_argument("--ncz", type=int, default=2500)
    ap.add_argument("--limit", type=int, default=0, help="first N keys of each set (pilot)")
    ap.add_argument("--budget", type=float, default=60)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--chunk", type=int, default=20)
    ap.add_argument("--rss-mb", type=int, default=2000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cases, sets = load(a)
    todo = []
    for s in a.sets.split(","):
        ks = sets[s][:a.limit] if a.limit else sets[s]
        todo += [(s, k) for k in ks]
    done = set()
    if os.path.exists(a.out):
        for ln in open(a.out):
            done.add(json.loads(ln)["key"])
    todo = [(s, k) for s, k in todo if k not in done]
    setof = dict((k, s) for s, k in todo)
    keys = [k for _, k in todo]
    chunks = [keys[i:i + a.chunk] for i in range(0, len(keys), a.chunk)]
    print(f"{len(keys)} cases, mode {a.mode}, {len(chunks)} chunks, {a.jobs} jobs", flush=True)
    tmpdir = tempfile.mkdtemp(prefix="pzqrun-")
    t0 = time.time()
    n = 0
    with open(a.out, "a") as fo, ThreadPoolExecutor(a.jobs) as ex:
        for got in ex.map(lambda ch: run_chunk(ch, a, cases, tmpdir), chunks):
            for k, rec in got.items():
                rec.update(key=k, set=setof.get(k), label=cases[k]["verdict"], mode=a.mode,
                           family=cases[k].get("family"))
                fo.write(json.dumps(rec) + "\n")
            fo.flush()
            n += len(got)
            print(f"  {n}/{len(keys)}  {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
