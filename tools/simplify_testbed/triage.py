#!/usr/bin/env python3
"""triage.py -- group the Simplify testbed's failures into classes by mechanism; write REPORT.md.

    python3 tools/simplify_testbed/triage.py                 # the latest full results/<date>.json
    python3 tools/simplify_testbed/triage.py --results results/2026-11-30-partial.json
    python3 tools/simplify_testbed/triage.py --oracle 25     # oracle-ladder sample per class (0: none)
    python3 tools/simplify_testbed/triage.py --ratchet results/<old>.json   # regressions vs a run

What is triaged (from run.py's outcomes):
    RESIDUE   a zero case Simplify did not reduce to 0 within its budget
    TIMEOUT   a zero case whose budget ran out (TIMEOUT / MEMOUT / MEMKILL grouped)
    SLOW      a zero case that reached 0 in >= 1 s CPU
    UNSOUND   a nonzero case Simplify called 0 -- confirmed by N[r, 50] at three points
              (triage.m stConfirm) before it is reported as a soundness bug
    CRASH     the process died on the case alone

Each failure gets the structural signature of r = D[F, x] - f (triage.m stSig): its kernels,
the kinds of radicals of x, whether constant radicals are nested.  The class is the outcome
group and the primary family read off the signature:

    RootSum | Root | SF (a special function) | Trig | otherwise [Log][Exp] x [R2|R3|R4+|rat]
    x [cnest|cflat]     e.g. "RESIDUE:Log+R2+cnest", "TIMEOUT:RootSum"

For a sample of each class (its smallest cases by LeafCount[r]) the oracle ladder
(triage.m stOracle) records which cheaper mechanism *would* have reached 0, which names the
missing route: Together alone, Together over the extension, the constant-field reduction,
TrigToExp, Log of the factored argument, PowerExpand (a branch-dependent identity -- not a
Simplify bug), FunctionExpand.  Signatures and oracle verdicts are cached per build in
triage_cache.jsonl.  Writes triage.json (class -> keys, for run.py --class) and REPORT.md.
"""
import argparse
import collections
import json
import os
import re
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run as RUN  # noqa: E402

BENCH = RUN.BENCH
TRIAGE_M = os.path.join(HERE, "triage.m")
SF_HEADS = re.compile(r"Hypergeometric|Elliptic|Gamma|Beta|Erf|ExpIntegral|LogIntegral|SinIntegral|"
                      r"CosIntegral|SinhIntegral|CoshIntegral|PolyLog|ProductLog|Bessel|Airy|Fresnel|"
                      r"Appell|MeijerG|Legendre|Zeta|LerchPhi|Polygamma|PolyGamma")
TRIG = {"Sin", "Cos", "Tan", "Cot", "Sec", "Csc", "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch"}
LOGLIKE = {"Log", "ArcTan", "ArcTanh", "ArcCot", "ArcCoth", "ArcSin", "ArcCos", "ArcSinh", "ArcCosh",
           "ArcSec", "ArcCsc", "ArcSech", "ArcCsch"}


def group_of(row):
    o = row["outcome"]
    if o == "ZERO":
        return "SLOW" if row["cpu"] >= 1.0 else None
    if o in ("TIMEOUT", "MEMOUT", "MEMKILL"):
        return "TIMEOUT"
    if o in ("RESIDUE", "UNSOUND", "CRASH"):
        return o
    return None


def family_of(sig):
    ks = set(filter(None, sig["kernels"].split(",")))
    if "RootSum" in ks:
        return "RootSum"
    if "Root" in ks:
        return "Root"
    if any(SF_HEADS.search(k) for k in ks):
        return "SF"
    if ks & TRIG:
        return "Trig"
    parts = []
    if ks & LOGLIKE:
        parts.append("Log")
    if "Exp" in ks:
        parts.append("Exp")
    qs = [int(q) for q in sig["xrad"].split(",") if q]
    m = max(qs) if qs else 0
    parts.append("rat" if m == 0 else "R2" if m == 2 else "R3" if m == 3 else "R4+")
    if sig["crad"] != "none":
        parts.append("cnest" if sig["crad"] == "nested" else "cflat")
    if ks & {"Abs", "Sign", "Re", "Im", "Arg"}:
        parts.append("abs")          # an identity on the reals only: not a Simplify bug
    other = ks - LOGLIKE - {"Exp", "Abs", "Sign", "Re", "Im", "Arg"}
    if other:
        parts.append("+".join(sorted(other)))
    return "+".join(parts)


STAGE_RE = re.compile(r'"(\w+)" -> \{(\d+), (\d+), ([-\d.e*^]+)\}')
OPEN_RE = re.compile(r'\{"(\w+)", ([-\d.e*^]+)\}')
INNER = ("DispatchAlgebraicField", "DispatchRadicalRational", "DispatchSpecialFunctions", "DispatchSplit",
         "PipelinePolynomial", "PipelineRational", "PipelineLogExp", "PipelineTrig", "PipelineGeneral")
TOP = ("ConstantFieldPre", "RationalTop", "TrigExpVanish", "NestedConstantField", "AlgebraicFieldTop",
       "TogetherExtension", "TrigRationalTop", "BottomUpTop", "PostPasses")


def time_sink(stats):
    """The stage a slow or timed-out case spent its time in: the innermost stage left
    open by an abort (Internal`SimplifyStats "Open"), else the top-level stage with the
    most CPU and, under it, the costliest dispatch stage."""
    if not stats:
        return "?"
    m = re.search(r'"Open" -> \{(.*?)\}\}', stats)
    if m:
        op = OPEN_RE.findall(m.group(1) + "}")
        if op:
            return "open:" + op[-1][0]
    st = {k: float(t.replace("*^", "e")) for k, _c, _w, t in STAGE_RE.findall(stats)}
    top = max((k for k in TOP if k in st), key=lambda k: st[k], default="?")
    inner = max((k for k in INNER if k in st), key=lambda k: st[k], default=None)
    return top + (f"/{inner}" if inner and st[inner] > 0.5 * st.get(top, 0) else "")


def run_m(func, items, jobs, tag, per_case):
    """Run triage.m's `func` over items [(key, f, F)] -> {key: [fields]}."""
    tmp = tempfile.mkdtemp(prefix="simptri-")
    chunks = [items[i:i + 25] for i in range(0, len(items), 25)]

    def work(ch):
        body = [f'Get["{TRIAGE_M}"];'] + [f'{func}["{k}", {f}, "{F}"];' for k, f, F in ch]
        fd, path = tempfile.mkstemp(suffix=".m", dir=tmp)
        with os.fdopen(fd, "w") as fh:
            fh.write("\n".join(body) + "\n")
        out, _killed = RUN.run_capped([RUN.A.MATHILDA, "-file", path], 30 + len(ch) * per_case, os.environ)
        os.unlink(path)
        got = {}
        for ln in out.splitlines():
            p = ln.split("\t")
            if p[0] == tag and len(p) >= 2:
                got[p[1]] = p[2:]
        return got

    res = {}
    with ThreadPoolExecutor(jobs) as ex:
        for got in ex.map(work, chunks):
            res.update(got)
    return res


def latest_full():
    js = sorted(f for f in os.listdir(RUN.RDIR) if re.match(r"\d{4}-\d\d-\d\d\.json$", f))
    return os.path.join(RUN.RDIR, js[-1])


def ratchet(new_rows, old_path):
    old = {r["key"]: r for r in json.load(open(old_path))["rows"]}
    bad = []
    for r in new_rows:
        o = old.get(r["key"])
        if not o:
            continue
        if o["outcome"] == "ZERO" and r["outcome"] != "ZERO":
            bad.append(("lost-zero", r["key"], o["outcome"], r["outcome"], o["cpu"], r["cpu"]))
        elif o["outcome"] == "OK-NONZERO" and r["outcome"] == "UNSOUND":
            bad.append(("unsound", r["key"], o["outcome"], r["outcome"], o["cpu"], r["cpu"]))
        elif o["outcome"] == r["outcome"] == "ZERO" and r["cpu"] > 2 * o["cpu"] and r["cpu"] - o["cpu"] > 0.2:
            bad.append(("slower", r["key"], o["outcome"], r["outcome"], o["cpu"], r["cpu"]))
    won = sum(1 for r in new_rows if r["key"] in old and old[r["key"]]["outcome"] != "ZERO"
              and r["outcome"] == "ZERO")
    return bad, won


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results")
    ap.add_argument("--oracle", type=int, default=25)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--ratchet")
    a = ap.parse_args()
    rpath = a.results or latest_full()
    if not os.path.isabs(rpath) and not os.path.exists(rpath):
        rpath = os.path.join(BENCH, rpath)
    saved = json.load(open(rpath))
    rows, summary = saved["rows"], saved["summary"]
    cases = {c["key"]: c for c in RUN.load_cases()}

    if a.ratchet:
        bad, won = ratchet(rows, a.ratchet if os.path.isabs(a.ratchet) else os.path.join(BENCH, a.ratchet))
        print(f"ratchet vs {a.ratchet}: {won} new ZERO, {len(bad)} regressions")
        for b in bad[:60]:
            print("  ", *b)
        sys.exit(1 if bad else 0)

    fails = [r for r in rows if group_of(r)]
    stamp = summary["stamp"]
    cpath = os.path.join(BENCH, "triage_cache.jsonl")
    cache = {}
    if os.path.exists(cpath):
        for ln in open(cpath):
            try:
                rec = json.loads(ln)
            except ValueError:
                continue
            if rec.get("stamp") == stamp:
                cache[(rec["kind"], rec["key"])] = rec["v"]
    cout = open(cpath, "a")

    def cached_run(kind, func, tag, keys, per_case):
        need = [k for k in keys if (kind, k) not in cache]
        if need:
            print(f"  {func}: {len(need)} cases", flush=True)
            got = run_m(func, [(k, cases[k]["f"], cases[k]["F"]) for k in need], a.jobs, tag, per_case)
            for k in need:
                v = got.get(k)
                if v is None:
                    v = ["CRASH"]
                cache[(kind, k)] = v
                cout.write(json.dumps({"kind": kind, "key": k, "stamp": stamp, "v": v}) + "\n")
            cout.flush()
        return {k: cache[(kind, k)] for k in keys}

    sigs_raw = cached_run("sig", "stSig", "@@G", [r["key"] for r in fails], 70)
    sigs = {}
    for k, v in sigs_raw.items():
        v = v + [""] * 5
        sigs[k] = {"kernels": v[0], "xrad": v[1], "crad": v[2], "nxrad": v[3], "leaves": v[4]}
    classes = collections.defaultdict(lambda: {"keys": [], "cpu": 0.0})
    for r in fails:
        s = sigs[r["key"]]
        fam = "unparsed" if s["kernels"] in ("PARSE", "CRASH") else family_of(s)
        name = f"{group_of(r)}:{fam}"
        cl = classes[name]
        cl["keys"].append(r["key"])
        cl["cpu"] += r["cpu"]
        if group_of(r) in ("TIMEOUT", "SLOW"):
            cl.setdefault("sinks", collections.Counter())[time_sink(r["stats"])] += 1
    # UNSOUND: confirm numerically before believing it
    uns = [r["key"] for r in fails if group_of(r) == "UNSOUND"]
    conf = cached_run("confirm", "stConfirm", "@@C", uns, 70) if uns else {}
    # the oracle ladder on the smallest cases of each class (RESIDUE / TIMEOUT / SLOW)
    rowk = {r["key"]: r for r in rows}
    leaves = (lambda k: int(sigs[k]["leaves"] or 0) if (sigs[k]["leaves"] or "0").isdigit() else 0)
    sample = []
    for name, cl in classes.items():
        cl["keys"].sort(key=leaves)
        if a.oracle and not name.startswith(("UNSOUND", "CRASH")):
            sample += cl["keys"][:a.oracle]
    orc = cached_run("oracle", "stOracle", "@@O", sample, 60) if sample else {}

    out = {"results": os.path.basename(rpath), "summary": summary, "classes": {}}
    for name, cl in sorted(classes.items(), key=lambda kv: (-len(kv[1]["keys"]), kv[0])):
        hist = collections.Counter(orc[k][0] for k in cl["keys"] if k in orc)
        ex = cl["keys"][0]
        out["classes"][name] = {"count": len(cl["keys"]), "cpu": round(cl["cpu"], 1), "keys": cl["keys"],
                                "oracle": dict(hist), "example": ex,
                                "example_leaves": leaves(ex),
                                "sinks": dict(cl.get("sinks", collections.Counter()).most_common(4))}
    out["unsound_confirmed"] = {k: v[0] for k, v in conf.items()}
    json.dump(out, open(os.path.join(BENCH, "triage.json"), "w"), indent=0)
    write_report(out, rows, cases, rowk, sigs)
    print(f"{len(fails)} failures in {len(classes)} classes -> triage.json, REPORT.md")


def write_report(tri, rows, cases, rowk, sigs):
    s = tri["summary"]
    L = [f"# 267 — Simplify on the integration benchmarks' residuals",
         "",
         f"`Simplify[D[F, x] - f]` for every answer F (any system) in benchmarks 256–266 with a "
         f"PossibleZeroQ verdict. Run {s['date']}, {s['version'].split(' (')[0]}, "
         f"{s['cases']} cases, tiers {s['tiers']} s, load {s['load']:.1f}, wall {s['wall']:.0f} s.",
         "", "## Outcomes", "", "| outcome | cases |", "|---|---:|"]
    for o, n in sorted(s["outcomes"].items(), key=lambda kv: -kv[1]):
        L.append(f"| {o} | {n} |")
    L += ["", "ZERO by CPU band: " + ", ".join(f"{b} s: {n}" for b, n in sorted(s["zero_bands"].items())),
          "", f"CPU over all zero cases: p50 {s['p50']:.4f} s, p95 {s['p95']:.3f} s, p99 {s['p99']:.3f} s; "
          f"total {s['cpu_total']:.0f} s.", ""]
    if tri.get("unsound_confirmed"):
        L += ["## UNSOUND (Simplify returned 0 for a wrong answer)", "",
              "| key | max abs N[r, 50] at 3 points |", "|---|---|"]
        for k, v in tri["unsound_confirmed"].items():
            L.append(f"| `{k}` | {v} |")
        L.append("")
    L += ["## Classes", "",
          "Ranked by count. *oracle*: of the class's smallest cases, which cheaper mechanism "
          "reaches 0 (`none`: no oracle does).", "",
          "| class | cases | CPU s | oracle (sample) | time sink (TIMEOUT/SLOW) | smallest example (leaves) |",
          "|---|---:|---:|---|---|---|"]
    for name, cl in tri["classes"].items():
        o = ", ".join(f"{k} {v}" for k, v in sorted(cl["oracle"].items(), key=lambda kv: -kv[1]))
        sk = ", ".join(f"{k} {v}" for k, v in cl.get("sinks", {}).items())
        L.append(f"| {name} | {cl['count']} | {cl['cpu']:.0f} | {o} | {sk} | `{cl['example']}` ({cl['example_leaves']}) |")
    L += ["", "## Smallest example per class (top 30)", ""]
    for name, cl in list(tri["classes"].items())[:30]:
        c = cases[cl["example"]]
        r = rowk[cl["example"]]
        L += [f"### {name} — `{c['key']}` ({', '.join(r['systems'])}, {r['bench']})", "",
              "```", f"f = {c['f'][:400]}", f"F = {c['F'][:600]}"]
        if r["text"]:
            L.append(f"Simplify -> {r['text'][:600]}")
        L += ["```", ""]
    L += ["Regenerate: `python3 tools/simplify_testbed/run.py && python3 tools/simplify_testbed/triage.py`.", ""]
    open(os.path.join(BENCH, "REPORT.md"), "w").write("\n".join(L))


if __name__ == "__main__":
    main()
