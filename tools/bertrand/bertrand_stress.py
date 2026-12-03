#!/usr/bin/env python3
"""bertrand_stress.py -- benchmark 269: Bertrand's hyperelliptic integration
(Integrate[f, x, Method -> "Bertrand"]) against Trager's algorithm and the
GeneralisedGoursat package, and the Automatic cascade, on one corpus.

The corpus (benchmarks/269-hyperelliptic-bertrand/corpus.tsv) is built from
  - the synthetic families of tools/bertrand/make_corpus.m (seeded): the paper's
    examples, constructed elementary integrals, torsion families, first/second/
    third-kind non-elementary integrands, even-degree curves, scaling sweeps;
  - B6: the one-square-root cases of tests/data/trager_stress_corpus.m;
  - B7: the square-root cases of the GeneralisedGoursat corpora
    (benchmarks/265-goursat-stress/corpus.tsv),
keeping only what Bertrand's cascade gate admits.

Every (case, method) run is classified in Mathilda itself (no external oracle):
  VERIFIED    an elementary antiderivative, PossibleZeroQ[D[F, x] - f] is True
  SPECIAL     a verified antiderivative in non-elementary functions (EllipticF,
              Hypergeometric2F1, ...): the Automatic cascade's answer on a
              non-elementary integral; no claim of elementarity
  UNVERIFIED  an antiderivative PossibleZeroQ does not confirm, numerically right
  WRONG       an antiderivative that is numerically wrong
  CERT        a non-elementarity certificate ({"not elementary", _})
  DECLINE     no verdict ({"failed", _}, $Failed, unevaluated)
  OUTSCOPE    Bertrand's own decline on a genus-0 radicand, also after unnesting (outside its class by
              definition; the Automatic cascade hands it to Trager)
  TIMEOUT     past the per-case limit
and across methods:
  DISAGREE    one method VERIFIED where another CERT (one of them is wrong)
  FALSECERT   CERT on a case that is elementary by construction
  FALSEELEM   VERIFIED on a case that is non-elementary by theorem

Usage
  python3 tools/bertrand/bertrand_stress.py                 # build corpus, run, write REPORT.md
  python3 tools/bertrand/bertrand_stress.py --timeout 30 --jobs 6
  python3 tools/bertrand/bertrand_stress.py --methods Bertrand,Trager
  python3 tools/bertrand/bertrand_stress.py --families B3,B8
  python3 tools/bertrand/bertrand_stress.py --retabulate    # REPORT.md from the last results
  python3 tools/bertrand/bertrand_stress.py --check         # ctest gate: exit 1 on WRONG /
                                                            # DISAGREE / FALSECERT / FALSEELEM, or
                                                            # a B1-B3 elementary case Bertrand misses
"""
import argparse
import concurrent.futures as cf
import datetime as dt
import json
import os
import re
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MATHILDA = os.path.join(ROOT, "Mathilda")
BENCH = os.path.join(ROOT, "benchmarks", "269-hyperelliptic-bertrand")
CORPUS = os.path.join(BENCH, "corpus.tsv")
METHODS = ["Bertrand", "Trager", "GeneralisedGoursat", "Automatic"]
STATUSES = ["VERIFIED", "SPECIAL", "UNVERIFIED", "WRONG", "CERT", "DECLINE", "OUTSCOPE", "TIMEOUT", "ERROR"]

# The per-batch Mathilda driver: one RES line per (case, method).
RUNNER = r'''
btsSpecial = {EllipticF, EllipticE, EllipticPi, EllipticK, Hypergeometric2F1, HypergeometricPFQ, AppellF1,
  InverseJacobiSN, JacobiSN, WeierstrassP, InverseWeierstrassP, MeijerG, Gamma, Beta, BetaRegularized};
btsCall["Bertrand", f_] := Integrate`Bertrand[f, x];
btsCall["Trager", f_] := Integrate`Trager[f, x];
btsCall["GeneralisedGoursat", f_] := Integrate`GeneralisedGoursat[f, x];
btsCall["Automatic", f_] := Integrate[f, x];
btsNum[F_, f_] := Module[{pts = {7/5, 23/10, -3/7 + 2 I/3}, d},
  d = Quiet[Table[N[(D[F, x] - f) /. x -> p, 30], {p, pts}]];
  If[AllTrue[d, NumericQ], Max[Abs[d]/(1 + Abs[Quiet[N[f /. x -> #, 30] & /@ pts]])], Infinity]];
btsRun[id_String, m_String, f_, T_] := Module[{r, t, F, st, v, lc = 0},
  r = TimeConstrained[AbsoluteTiming[Quiet[btsCall[m, f]]], T, $Aborted];
  st = Which[
    r === $Aborted, "TIMEOUT",
    MatchQ[r[[2]], {"not elementary", __}], "CERT",
    MatchQ[r[[2]], {"failed", s_String /; StringContainsQ[s, "genus 0"]}], "OUTSCOPE",
    ListQ[r[[2]]] || r[[2]] === $Failed || !FreeQ[r[[2]], Integrate | Integrate`Bertrand | Integrate`Trager |
       Integrate`GeneralisedGoursat | Bertrand`BertrandIntegrate | Trager`TragerIntegrate], "DECLINE",
    True,
      F = r[[2]]; lc = LeafCount[F];
      v = TimeConstrained[Quiet[PossibleZeroQ[D[F, x] - f]], T, $Aborted];
      Which[TrueQ[v] && !FreeQ[F, h_Symbol /; MemberQ[btsSpecial, h]], "SPECIAL",
            TrueQ[v], "VERIFIED",
            btsNum[F, f] < 10^-12, "UNVERIFIED",
            True, "WRONG"]];
  t = If[r === $Aborted, T, r[[1]]];
  Print["RES\t", id, "\t", m, "\t", st, "\t", ToString[N[t, 6]], "\t", lc]];
'''


def run_proc(args, timeout):
    try:
        p = subprocess.run(args, capture_output=True, text=True, timeout=timeout, cwd=ROOT)
        return p.stdout, p.returncode, False
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
        return out, -1, True


def build_corpus():
    """Synthetic families + B6 (Trager corpus) + B7 (Goursat corpora), gated."""
    out, rc, _ = run_proc([MATHILDA, "-file", os.path.join(ROOT, "tools", "bertrand", "make_corpus.m")], 600)
    cases = []
    for line in out.splitlines():
        if line.startswith("CASE\t"):
            _, cid, fam, exp, f = line.split("\t", 4)
            cases.append({"id": cid, "family": fam, "expect": exp, "f": f})
    cand = []
    tc = os.path.join(ROOT, "tests", "data", "trager_stress_corpus.m")
    if os.path.exists(tc):
        for m in re.finditer(r'\{"([^"]+)",\s*"([^"]+)",\s*"([^"]+)",\s*"([^"]*)"\}', open(tc).read()):
            cid, fam, f, exp = m.groups()
            if "Sqrt[" in f and not re.search(r"\^\(\s*-?\d+\s*/\s*[013-9]", f):
                cand.append({"id": "B6-" + cid, "family": "B6 trager-corpus", "expect": exp, "f": f})
    gc = os.path.join(ROOT, "benchmarks", "265-goursat-stress", "corpus.tsv")
    if os.path.exists(gc):
        for line in open(gc):
            p = line.rstrip("\n").split("\t")
            if len(p) > 5 and p[0] == "CASE" and re.search(r"\^\(\s*-?\d+/2\)|Sqrt\[", p[5]):
                exp = {"elem": "elem", "nonelem": "nonelem"}.get(p[4], "")
                cand.append({"id": "B7-" + p[1], "family": "B7 goursat-corpus", "expect": exp, "f": p[5]})
    # keep the candidates Bertrand's cascade gate admits
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "gate.m")
        with open(path, "w") as fh:
            for i, c in enumerate(cand):
                fh.write(f'Print["GATE\\t{i}\\t", Integrate`CascadeGateQ["Bertrand", {c["f"]}, x]];\n')
        out, _, _ = run_proc([MATHILDA, "-file", path], 600)
    ok = {int(l.split("\t")[1]) for l in out.splitlines() if l.startswith("GATE\t") and l.endswith("True")}
    cases += [c for i, c in enumerate(cand) if i in ok]
    seen, uniq = set(), []
    for c in cases:
        if c["id"] not in seen:
            seen.add(c["id"]); uniq.append(c)
    os.makedirs(BENCH, exist_ok=True)
    with open(CORPUS, "w") as fh:
        fh.write("# id\tfamily\texpect\tintegrand  (generated by tools/bertrand/bertrand_stress.py)\n")
        for c in uniq:
            fh.write(f'{c["id"]}\t{c["family"]}\t{c["expect"]}\t{c["f"]}\n')
    return uniq


def load_corpus():
    cases = []
    for line in open(CORPUS):
        if line.startswith("#") or not line.strip():
            continue
        cid, fam, exp, f = line.rstrip("\n").split("\t", 3)
        cases.append({"id": cid, "family": fam, "expect": exp, "f": f})
    return cases


def run_batch(batch, method, timeout):
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "run.m")
        with open(path, "w") as fh:
            fh.write(RUNNER)
            for c in batch:
                fh.write(f'btsRun["{c["id"]}", "{method}", {c["f"]}, {timeout}];\n')
        out, rc, to = run_proc([MATHILDA, "-file", path], 120 + len(batch) * (3 * timeout + 20))
    got = {}
    for line in out.splitlines():
        if line.startswith("RES\t"):
            _, cid, m, st, t, lc = line.split("\t")
            got[cid] = {"status": st, "time": float(t), "leaf": int(lc)}
    if len(got) < len(batch) and len(batch) > 1:      # a crash or a hang: rerun the rest one by one
        for c in batch:
            if c["id"] not in got:
                got.update(run_batch([c], method, timeout))
    elif len(got) < len(batch):
        got[batch[0]["id"]] = {"status": "TIMEOUT" if to else "ERROR", "time": float(timeout), "leaf": 0}
    return got


def classify_cross(cases, res):
    flags = {}
    for c in cases:
        st = {m: res[m][c["id"]]["status"] for m in res if c["id"] in res[m]}
        f = []
        if "VERIFIED" in st.values() and "CERT" in st.values():
            f.append("DISAGREE")
        for m, s in st.items():
            if s == "CERT" and c["expect"] == "elem":
                f.append(f"FALSECERT:{m}")
            if s in ("VERIFIED", "UNVERIFIED") and c["expect"] == "nonelem":
                f.append(f"FALSEELEM:{m}")
            if s == "WRONG":
                f.append(f"WRONG:{m}")
        if f:
            flags[c["id"]] = f
    return flags


def med(xs):
    return statistics.median(xs) if xs else float("nan")


def geomean(xs):
    xs = [x for x in xs if x > 0]
    if not xs:
        return float("nan")
    import math
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def write_report(saved):
    cases, res, flags = saved["cases"], saved["results"], saved["flags"]
    methods = [m for m in METHODS if m in res]
    fams = sorted({c["family"] for c in cases})
    L = ["# 269: Bertrand's hyperelliptic integration against Trager and GeneralisedGoursat", "",
         f"Run {saved['date']}, {saved['mathilda']}; {len(cases)} cases; per-case timeout "
         f"{saved['timeout']} s; {saved['jobs']} jobs; wall {saved['wall']:.0f} s; load average at start "
         f"{saved['load']}.", "",
         "Every verdict is Mathilda's own: VERIFIED means `PossibleZeroQ[D[F, x] - f]` is True; "
         "CERT is a non-elementarity certificate; WRONG is a numerically wrong antiderivative. "
         "`Automatic` is the default cascade, where Bertrand now runs just before Trager; it leaves a "
         "non-elementary integral unevaluated (counted as decline) or answers it in special functions "
         "(SPECIAL).", "",
         "## Summary", "",
         "| method | n | verified | special functions | unverified | cert | decline | out of scope (genus 0) | timeout | wrong | median s (decided) |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for m in methods:
        rs = [res[m][c["id"]] for c in cases if c["id"] in res[m]]
        cnt = {s: sum(1 for r in rs if r["status"] == s) for s in STATUSES}
        dec = [r["time"] for r in rs if r["status"] in ("VERIFIED", "CERT")]
        L.append(f"| {m} | {len(rs)} | {cnt['VERIFIED']} | {cnt['SPECIAL']} | {cnt['UNVERIFIED']} | {cnt['CERT']} | "
                 f"{cnt['DECLINE']} | {cnt['OUTSCOPE']} | {cnt['TIMEOUT'] + cnt['ERROR']} | {cnt['WRONG']} | {med(dec):.3f} |")
    L += ["", "## Correctness flags", ""]
    if flags:
        L += ["| case | family | flags |", "|---|---|---|"]
        byid = {c["id"]: c for c in cases}
        L += [f"| {cid} | {byid[cid]['family']} | {', '.join(fl)} |" for cid, fl in sorted(flags.items())]
    else:
        L.append("None: no WRONG answer, no DISAGREE between methods, no false certificate.")
    if "Bertrand" in res and "Trager" in res:
        both, ratios, faster, leaf = [], [], 0, []
        for c in cases:
            b, t = res["Bertrand"].get(c["id"]), res["Trager"].get(c["id"])
            if b and t and b["status"] in ("VERIFIED", "CERT") and t["status"] in ("VERIFIED", "CERT"):
                both.append(c["id"])
                ratios.append(t["time"] / max(b["time"], 1e-4))
                faster += b["time"] <= t["time"]
                if b["status"] == "VERIFIED" and t["status"] == "VERIFIED" and b["leaf"] and t["leaf"]:
                    leaf.append(b["leaf"] / t["leaf"])
        bonly = [c["id"] for c in cases if res["Bertrand"].get(c["id"], {}).get("status") in ("VERIFIED", "CERT")
                 and res["Trager"].get(c["id"], {}).get("status") not in ("VERIFIED", "CERT")]
        tonly = [c["id"] for c in cases if res["Trager"].get(c["id"], {}).get("status") in ("VERIFIED", "CERT")
                 and res["Bertrand"].get(c["id"], {}).get("status") not in ("VERIFIED", "CERT")]
        L += ["", "## Bertrand against Trager", "",
              f"Both decided {len(both)} cases. Speed-up (Trager time / Bertrand time): median "
              f"{med(ratios):.2f}x, geometric mean {geomean(ratios):.2f}x; Bertrand at least as fast on "
              f"{faster} of {len(both)} ({100.0 * faster / max(len(both), 1):.0f}%). Answer size "
              f"(LeafCount Bertrand / Trager, both verified): median {med(leaf):.2f}.", "",
              f"Decided by Bertrand only: {len(bonly)}" + (f" ({', '.join(bonly[:20])})" if bonly else "") + ".",
              f"Decided by Trager only: {len(tonly)}" + (f" ({', '.join(tonly[:20])})" if tonly else "") + ".", ""]
    L += ["## Per family", "", "| family | n | " + " | ".join(f"{m} ver/cert/dec/to" for m in methods) + " |",
          "|---|---|" + "---|" * len(methods)]
    for fam in fams:
        ids = [c["id"] for c in cases if c["family"] == fam]
        cells = []
        for m in methods:
            rs = [res[m][i]["status"] for i in ids if i in res[m]]
            cells.append(f"{rs.count('VERIFIED') + rs.count('UNVERIFIED')}/{rs.count('CERT')}/"
                         f"{rs.count('DECLINE')}/{rs.count('TIMEOUT') + rs.count('ERROR')}")
        L.append(f"| {fam} | {len(ids)} | " + " | ".join(cells) + " |")
    L += ["", "## Per case (seconds; status)", "", "| case | " + " | ".join(methods) + " |",
          "|---|" + "---|" * len(methods)]
    for c in cases:
        L.append(f"| {c['id']} | " + " | ".join(
            (f"{res[m][c['id']]['time']:.3f} {res[m][c['id']]['status']}" if c["id"] in res[m] else "")
            for m in methods) + " |")
    open(os.path.join(BENCH, "REPORT.md"), "w").write("\n".join(L) + "\n")


def mathilda_version():
    with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False) as fh:
        fh.write("Print[$VersionNumber]\n")
        path = fh.name
    out, _, _ = run_proc([MATHILDA, "-file", path], 60)
    os.unlink(path)
    return "Mathilda v" + out.strip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--timeout", type=int, default=60)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--methods", default=",".join(METHODS))
    ap.add_argument("--families", default="", help="comma-separated family prefixes (B1, B3, ...)")
    ap.add_argument("--no-rebuild", action="store_true", help="reuse corpus.tsv")
    ap.add_argument("--retabulate", action="store_true")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    rdir = os.path.join(BENCH, "results")
    os.makedirs(rdir, exist_ok=True)
    last = os.path.join(rdir, "latest.json")
    if a.retabulate:
        write_report(json.load(open(last)))
        return 0
    cases = load_corpus() if ((a.no_rebuild or a.check) and os.path.exists(CORPUS)) else build_corpus()
    if a.families:
        pre = tuple(p.strip() for p in a.families.split(","))
        cases = [c for c in cases if c["family"].startswith(pre)]
    methods = [m for m in a.methods.split(",") if m]
    load = os.getloadavg()[0] if hasattr(os, "getloadavg") else None
    t0 = time.time()
    res = {m: {} for m in methods}
    work = [(m, cases[i:i + a.batch]) for m in methods for i in range(0, len(cases), a.batch)]
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(run_batch, b, m, a.timeout): m for m, b in work}
        for fu in cf.as_completed(futs):
            res[futs[fu]].update(fu.result())
    flags = classify_cross(cases, res)
    date = dt.date.today().isoformat()
    saved = {"date": date, "mathilda": mathilda_version(), "timeout": a.timeout, "jobs": a.jobs,
             "wall": time.time() - t0, "load": None if load is None else round(load, 1),
             "cases": cases, "results": res, "flags": flags}
    if not a.check:          # the ctest gate reads, it does not rewrite the benchmark record
        json.dump(saved, open(last, "w"), indent=1)
        json.dump(saved, open(os.path.join(rdir, f"{date}.json"), "w"), indent=1)
        write_report(saved)
        hist = {"date": date, "version": saved["mathilda"], "n": len(cases), "timeout": a.timeout,
                "counts": {m: {s: sum(1 for r in res[m].values() if r["status"] == s) for s in STATUSES} for m in res},
                "flags": len(flags)}
        with open(os.path.join(BENCH, "history.jsonl"), "a") as fh:
            fh.write(json.dumps(hist) + "\n")
    bad = dict(flags)
    if "Bertrand" in res:
        for c in cases:
            if c["family"][:2] in ("B1", "B2", "B3") and c["expect"] == "elem" and \
                    res["Bertrand"].get(c["id"], {}).get("status") != "VERIFIED":
                bad.setdefault(c["id"], []).append("BERTRAND-MISSED")
    print(f"{len(cases)} cases, {len(flags)} flagged" + ("" if a.check else "; REPORT.md written") +
          f" ({time.time() - t0:.0f} s)")
    for cid, fl in sorted(bad.items()):
        print(f"  {cid}: {', '.join(fl)}")
    return 1 if (a.check and bad) else 0


if __name__ == "__main__":
    sys.exit(main())
