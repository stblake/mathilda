#!/usr/bin/env python3
"""
trager_param_audit.py -- audit of Trager's algorithm over Q(params).

Does Integrate[f, x, Method -> "Trager"] work on integrands with symbolic
parameters as it does on rational ones?  Every integrand of
tests/data/trager_param_corpus.tsv is run

  * with every parameter symbolic (variant "ab" / "a"), each parameter alone
    with the other at its base value (variants "a", "b" of a two-parameter
    case), and with all parameters at their base values (variant "base": the
    rational baseline the integrand was taken from);
  * through the raw worker Integrate`Trager[f, x] (what Method -> "Trager"
    calls) under TimeConstrained, one fresh Mathilda process per variant, a
    process timeout and an RSS watchdog (ulimit -v does not work on macOS),
    so a crash, hang or blow-up loses only that one run.

Per variant it records the outcome (ELEM answer, NONELEM certificate,
DECLINE, TIMEOUT, INTERNAL error, CHECKFAIL -- the final antiderivative check
failing inside Trager -- or ERROR / RSS for a dead process), the time, the
leaf count, whether the answer holds RootSum or I, and its correctness:
PossibleZeroQ[D[F, x] - f] (the exact verifier), and, as a DIAGNOSTIC only
(never an acceptance inside Mathilda), D[F, x] - f at random rational
parameter values and points to 30 digits.

SPECIALISATION (--spec, on by default).  For every answered or certified
parametric variant the parameters are specialised at 3 random rationals and
at up to 4 special values -- the rational roots, in one parameter with the
others at their base values, of the discriminant of the radicand, the
resultant of the denominator with the radicand, the discriminant of the
denominator, the radicand's leading and trailing coefficients, the
discriminants of the RootSum polynomials of the answer and the denominators
of its coefficients.  At each point s:

  * the generic answer F(s) is checked numerically against f(s)
    (ok / bad / singular: F(s) does not evaluate to a number);
  * Trager is run on f(s) (30 s) and its verdict compared with the generic one.

A generic answer that is singular or wrong at a RANDOM point, or a generic
certificate contradicted by an elementary answer at a random point, is a bug.
At a special point it is the legitimate failure of a generic answer, which a
conditional answer (Piecewise / ConditionalExpression) would make explicit.

Usage (repository root):
    python3 tools/trager_param_audit.py                 # full run (--jobs 3)
    python3 tools/trager_param_audit.py --filter q4- --jobs 2
    python3 tools/trager_param_audit.py --no-spec --timeout 30
    python3 tools/trager_param_audit.py --report-only   # tables from the JSON
Output: tests/data/trager_param_audit.json (one record per variant) and a
markdown summary on stdout (--md FILE to write it).
"""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CORPUS = os.path.join(REPO, "tests", "data", "trager_param_corpus.tsv")
OUT = os.path.join(REPO, "tests", "data", "trager_param_audit.json")
WORKER = "Integrate`Trager"   # --worker: Integrate`TragerKauers for the Kauers engine
HOME = ""   # --home: MATHILDA_HOME (a frozen src/internal, for before/after runs)
RANDOM_VALUES = ["5/3", "7/2", "11/4", "13/5", "17/3", "-9/4", "19/7", "23/6"]


def load_corpus(path):
    cases = []
    for ln, line in enumerate(open(path), 1):
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) != 6:
            raise SystemExit(f"{path}:{ln}: expected 6 columns, got {len(cols)}")
        cid, cls, f, base, pos, src = cols
        basev = dict(kv.split("=", 1) for kv in base.split(","))
        posd = dict(kv.split(":", 1) for kv in pos.split(","))
        cases.append(dict(id=cid, cls=cls, f=f, base=basev, pos=posd, src=src))
    return cases


def variants(case):
    """[(variant, params, fixed-substitutions)]"""
    ps = sorted(case["base"])
    out = [("".join(ps), ps, {})]
    if len(ps) > 1:
        for p in ps:
            out.append((p, [p], {q: case["base"][q] for q in ps if q != p}))
    out.append(("base", [], dict(case["base"])))
    return out


def rules(d):
    return "{" + ", ".join(f"{k} -> ({v})" for k, v in sorted(d.items())) + "}"


def pick_random(cid, params, k=3):
    """k distinct parameter points, deterministic in the case id."""
    h = int(hashlib.sha1(cid.encode()).hexdigest(), 16)
    pts, i = [], 0
    while len(pts) < k and i < 40:
        pt = {p: RANDOM_VALUES[(h >> (3 * (i * len(params) + j))) % len(RANDOM_VALUES)]
              for j, p in enumerate(params)}
        # distinct values within a point: a = b is a special value of many
        # integrands (g0-05: 1/((x^2 + b) Sqrt[x^2 + a]))
        if pt not in pts and len(set(pt.values())) == len(pt):
            pts.append(pt)
        i += 1
    return pts


SCRIPT = r"""
$HistoryLength = 0;
f0 = (%INTEGRAND%) /. %FIXED%;
f = f0;
params = %PARAMS%;
Print["@@F ", InputForm[f]];
%WORKER%[x, x];
{t, r} = AbsoluteTiming[TimeConstrained[%WORKER%[f, x], %TIMEOUT%, $Aborted]];
Print["@@TIME ", InputForm[N[t]]];
Print["@@RES ", InputForm[r]];
status = Which[
  r === $Aborted, "timeout",
  ListQ[r] && Length[r] == 2 && StringQ[r[[1]]], r[[1]],
  !FreeQ[r, Integrate`Trager | Integrate`TragerKauers | Integrate], "unevaluated",
  True, "elem"];
Print["@@STATUS ", status];
Print["@@ENGINE ", Trager`$LastEngine];
numCheck[F_, g_, s_] := Module[{d = Quiet[D[F /. s, x] - (g /. s)], vals},
  vals = Table[Module[{dv = TimeConstrained[Quiet[N[d /. x -> p, 30]], 10, $Aborted],
                       fv = Quiet[N[(g /. s) /. x -> p, 30]]},
      Which[!NumberQ[fv], "na", !NumberQ[dv], "sing",
            Abs[dv] <= 10^-15 Max[1, Abs[fv]], "ok", True, "bad"]],
    {p, {3/2, 5/2, 7/2, 6/5 + 2 I/7}}];
  Which[Count[vals, "ok"] >= 2 && Count[vals, "bad"] == 0, "ok",
        Count[vals, "bad"] >= 2, "bad",
        Count[vals, "sing"] >= 2, "singular",
        True, "unclear:" <> StringRiffle[vals, "/"]]];
If[status === "elem",
  Print["@@LEAF ", LeafCount[r]];
  Print["@@ROOTSUM ", !FreeQ[r, RootSum | Root]];
  Print["@@COMPLEX ", !FreeQ[r, Complex]];
  {tp, pz} = AbsoluteTiming[TimeConstrained[Quiet[PossibleZeroQ[D[r, x] - f, Assumptions -> Element[x, Complexes]]], 60, $Aborted]];
  Print["@@PZQ ", pz, " ", N[tp]];
  Do[Print["@@NUM ", InputForm[s], " ", numCheck[r, f, s]], {s, %RANDPTS%}]];
(* specialisation *)
ratRoots[e_, p_] := Module[{pp = Quiet[Together[e]]},
  pp = Numerator[pp];
  If[!PolynomialQ[pp, p] || FreeQ[pp, p], {},
    Cases[FactorList[pp], {fac_, _} /; Exponent[fac, p] === 1 && FreeQ[fac, Alternatives @@ DeleteCases[params, p]] :>
      -Coefficient[fac, p, 0]/Coefficient[fac, p, 1]]]];
specials[] := Module[{rads, nums, dens, out = {}, den, conds},
  rads = DeleteDuplicates[Cases[{f}, Power[b_, _Rational] /; !FreeQ[b, x] :> Together[b], {0, Infinity}]];
  den = Times @@ Cases[FactorList[Denominator[Together[f /. Power[b_, _Rational] /; !FreeQ[b, x] -> 1]]], {g_, _} /; !FreeQ[g, x] :> g];
  Do[
    Module[{base = DeleteCases[%BASE%, p -> _], cs = {}},
      conds = Join[
        Flatten[Table[{Quiet[Discriminant[Numerator[rr], x]], Quiet[Discriminant[Denominator[rr], x]],
          Coefficient[Numerator[rr], x, Exponent[Numerator[rr], x]], Coefficient[Numerator[rr], x, 0],
          If[FreeQ[den, x], 1, Quiet[Resultant[den, Numerator[rr], x]]]}, {rr, rads}]],
        {If[FreeQ[den, x], 1, Quiet[Discriminant[den, x]]]},
        If[status === "elem",
          Join[Cases[r, RootSum[q_Function, _] :> With[{z = Unique["z"]}, Quiet[Discriminant[q[z], z]]], {0, Infinity}],
               Cases[r, c_ /; FreeQ[c, x] && !FreeQ[c, p] && NumericQ[c /. Thread[params -> 3/7]] :> Denominator[Together[c]], {0, Infinity}]],
          {}]];
      cs = DeleteDuplicates[Flatten[ratRoots[# /. base, p] & /@ conds]];
      cs = Select[cs, Abs[#] < 10^4 &];
      out = Join[out, Table[Join[{p -> cv}, base], {cv, Take[Sort[cs, Abs[#1] < Abs[#2] &], UpTo[3]]}]]],
    {p, params}];
  Take[DeleteDuplicates[out], UpTo[4]]];
If[%SPEC% && params =!= {} && MemberQ[{"elem", "not elementary"}, status],
  Do[
    Module[{fs = Together[f /. s], rs, st, nc, ts},
      {ts, rs} = AbsoluteTiming[TimeConstrained[%WORKER%[f /. s, x], %SPECTIME%, $Aborted]];
      st = Which[rs === $Aborted, "timeout", ListQ[rs] && Length[rs] == 2 && StringQ[rs[[1]]], rs[[1]],
                 !FreeQ[rs, Integrate`Trager | Integrate`TragerKauers | Integrate], "unevaluated", True, "elem"];
      nc = If[status === "elem", numCheck[r, f, s], "-"];
      Print["@@SPEC ", kind, " ", InputForm[s], " | generic=", nc, " | spec=", st, " | ", N[ts]]],
    {kind, {"random", "special"}}, {s, If[kind === "random", %RANDPTS%, specials[]]}]];
Print["@@DONE"];
"""


def rss_kb(pid):
    try:
        out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True,
                             text=True, timeout=5).stdout.strip()
        return int(out) if out else 0
    except Exception:
        return 0


def run_proc(cmd, timeout, rss_cap_kb):
    t0 = time.time()
    env = dict(os.environ)
    if HOME:
        env["MATHILDA_HOME"] = HOME
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=REPO, env=env)
    killed = {"why": None}

    def watch():
        while p.poll() is None:
            if time.time() - t0 > timeout:
                killed["why"] = "timeout"
                p.kill()
                return
            if rss_kb(p.pid) > rss_cap_kb:
                killed["why"] = "rss"
                p.kill()
                return
            time.sleep(1.0)
    th = threading.Thread(target=watch, daemon=True)
    th.start()
    out, err = p.communicate()
    th.join()
    return out, err, p.returncode, time.time() - t0, killed["why"]


def classify(status, res):
    if status == "timeout":
        return "TIMEOUT"
    if status == "not elementary":
        return "NONELEM"
    if status == "elem":
        return "ELEM"
    if status in ("failed", "implementation incomplete", "unevaluated"):
        if res and "AntiderivativeCheckFailed" in res:
            return "CHECKFAIL"
        if res and "internal" in res:
            return "INTERNAL"
        return "DECLINE"
    return "ERROR"


def run_case(mbin, case, var, params, fixed, timeout, spec, tmpdir, rss_cap_kb):
    randpts = pick_random(case["id"] + var, params) if params else [{}]
    body = (SCRIPT.replace("%INTEGRAND%", case["f"]).replace("%FIXED%", rules(fixed))
            .replace("%PARAMS%", "{" + ", ".join(params) + "}")
            .replace("%RANDPTS%", "{" + ", ".join(rules(s) for s in randpts) + "}")
            .replace("%BASE%", rules({p: case["base"][p] for p in params}))
            .replace("%SPECTIME%", str(max(10, timeout // 2)))
            .replace("%SPEC%", "True" if spec else "False")
            .replace("%TIMEOUT%", str(timeout)).replace("%WORKER%", WORKER))
    path = os.path.join(tmpdir, f"{case['id']}_{var}.m")
    with open(path, "w") as fh:
        fh.write(body)
    budget = timeout + 90 + (8 * (max(10, timeout // 2) + 15) if spec and params else 0)
    out, err, rc, wall, killed = run_proc([mbin, "-file", path], budget, rss_cap_kb)

    def grab(tag):
        m = re.search(rf"^@@{tag} (.*)$", out, re.M)
        return m.group(1).strip() if m else None
    rec = dict(id=case["id"], cls=case["cls"], var=var, params=params, src=case["src"],
               pos={p: case["pos"].get(p, "?") for p in params},
               f=grab("F"), wall=round(wall, 2))
    t = grab("TIME")
    rec["time"] = float(re.sub(r"`.*", "", t)) if t and re.match(r"[\d.]", t) else None
    rec["result"] = grab("RES")
    rec["engine"] = grab("ENGINE")
    st = grab("STATUS")
    if st is None:
        rec["outcome"] = {"rss": "RSS", "timeout": "TIMEOUT"}.get(killed, "ERROR")
        if rec["outcome"] == "TIMEOUT":
            rec["time"] = rec["time"] or round(wall, 2)
        rec["detail"] = (killed or f"rc={rc}") + ": " + (err.strip()[-300:] or out.strip()[-300:])
        return rec
    rec["outcome"] = classify(st, rec["result"])
    msgs = sorted(set(re.findall(r"([A-Za-z`$]+::[A-Za-z]+)", err)))
    if msgs:
        rec["messages"] = msgs[:8]
    if rec["outcome"] == "ELEM":
        rec["leaf"] = int(grab("LEAF") or 0)
        rec["rootsum"] = grab("ROOTSUM") == "True"
        rec["complex"] = grab("COMPLEX") == "True"
        pz = (grab("PZQ") or "?").split()
        rec["pzq"] = pz[0]
        rec["pzq_time"] = float(re.sub(r"`.*", "", pz[1])) if len(pz) > 1 else None
        rec["numeric"] = [m.split()[-1] for m in re.findall(r"^@@NUM (.*)$", out, re.M)]
    specs = []
    for m in re.findall(r"^@@SPEC (.*)$", out, re.M):
        parts = [s.strip() for s in m.split("|")]
        kind, s = parts[0].split(" ", 1)
        specs.append(dict(kind=kind, s=s, generic=parts[1].split("=", 1)[1],
                          spec=parts[2].split("=", 1)[1], t=parts[3]))
    if specs:
        rec["specs"] = specs
    if killed and not re.search(r"^@@DONE", out, re.M):
        rec["spec_incomplete"] = killed
    return rec


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------

OUTCOMES = ["ELEM", "NONELEM", "DECLINE", "TIMEOUT", "CHECKFAIL", "INTERNAL", "RSS", "ERROR"]


def spec_flags(r):
    """(bugs, legit) lists of specialisation findings for one record."""
    bugs, legit = [], []
    for s in r.get("specs", []):
        gen_ok = s["generic"] in ("ok", "-")
        gen = "elem" if r["outcome"] == "ELEM" else "nonelem"
        sp = s["spec"]
        bad = None
        if gen == "elem" and not gen_ok:
            bad = f"generic answer {s['generic']}"
        if gen == "elem" and sp == "not elementary" and gen_ok:
            bad = "specialised integrand certified NOT elementary, generic answer specialises correctly"
        if gen == "nonelem" and sp == "elem":
            bad = "generic certificate, specialised integrand elementary"
        if bad:
            (bugs if s["kind"] == "random" else legit).append(f"{s['s']}: {bad} (spec {sp})")
    return bugs, legit


def report(recs):
    L = []
    by = {}
    for r in recs:
        by.setdefault((r["id"], r["var"]), r)
    par = [r for r in recs if r["var"] != "base"]
    base = {r["id"]: r for r in recs if r["var"] == "base"}
    L.append(f"Variants: {len(par)} parametric, {len(base)} baseline.\n")

    def table(rows, key):
        groups = {}
        for r in rows:
            groups.setdefault(key(r), []).append(r)
        L.append("| group | n | " + " | ".join(OUTCOMES) + " | median s |")
        L.append("|---|---|" + "---|" * len(OUTCOMES) + "---|")
        for g in sorted(groups):
            rs = groups[g]
            ts = sorted(x["time"] for x in rs if x.get("time") is not None)
            med = ts[len(ts) // 2] if ts else float("nan")
            L.append(f"| {g} | {len(rs)} | " + " | ".join(str(sum(x['outcome'] == o for x in rs)) for o in OUTCOMES)
                     + f" | {med:.2f} |")
        L.append("")
    L.append("### Parametric variants by curve class\n")
    table(par, lambda r: r["cls"])
    L.append("### Baseline (parameters at their rational values) by curve class\n")
    table(list(base.values()), lambda r: r["cls"])
    L.append("### Parametric variants by parameter position\n")
    table(par, lambda r: "+".join(sorted(set(r["pos"].values()))) + (" (2 params)" if len(r["params"]) > 1 else ""))
    # baseline vs param
    L.append("### Parametric outcome against the baseline outcome\n")
    cross = {}
    for r in par:
        b = base.get(r["id"])
        cross[(b["outcome"] if b else "?", r["outcome"])] = cross.get((b["outcome"] if b else "?", r["outcome"]), 0) + 1
    L.append("| baseline \\ parametric | " + " | ".join(OUTCOMES) + " |")
    L.append("|---|" + "---|" * len(OUTCOMES))
    for bo in OUTCOMES:
        if any(k[0] == bo for k in cross):
            L.append(f"| {bo} | " + " | ".join(str(cross.get((bo, o), 0)) for o in OUTCOMES) + " |")
    L.append("")
    # timings
    L.append("### Time against the baseline (both answered or both certified)\n")
    pairs = []
    for r in par:
        b = base.get(r["id"])
        if b and b.get("time") and r.get("time") and b["outcome"] == r["outcome"] and r["outcome"] in ("ELEM", "NONELEM"):
            pairs.append((r["time"] / max(b["time"], 0.05), r, b))
    pairs.sort(key=lambda p: -p[0])
    if pairs:
        rat = sorted(p[0] for p in pairs)
        L.append(f"{len(pairs)} pairs; median ratio {rat[len(rat)//2]:.1f}x, max {rat[-1]:.1f}x.\n")
        L.append("| case | outcome | base s | param s | ratio | base leaf | param leaf |")
        L.append("|---|---|---|---|---|---|---|")
        for q, r, b in pairs[:15]:
            L.append(f"| {r['id']}/{r['var']} | {r['outcome']} | {b['time']:.2f} | {r['time']:.2f} | {q:.1f} | "
                     f"{b.get('leaf', '')} | {r.get('leaf', '')} |")
        L.append("")
    # correctness
    L.append("### Correctness of the parametric answers\n")
    el = [r for r in par if r["outcome"] == "ELEM"]
    L.append(f"{len(el)} answers; PossibleZeroQ True {sum(r.get('pzq') == 'True' for r in el)}, "
             f"RootSum {sum(bool(r.get('rootsum')) for r in el)}, I {sum(bool(r.get('complex')) for r in el)}.")
    badn = [r for r in el if any(n == "bad" for n in r.get("numeric", []))]
    L.append(f"Numeric diagnostic bad at a random point: {len(badn)} " + ", ".join(f"{r['id']}/{r['var']}" for r in badn))
    L.append("")
    # failure modes
    L.append("### Failure modes (parametric variants that are not ELEM/NONELEM)\n")
    modes = {}
    for r in par:
        if r["outcome"] in ("ELEM", "NONELEM"):
            continue
        d = r.get("result") or r.get("detail") or ""
        m = re.search(r"Trager:[A-Za-z-]+", d)
        key = r["outcome"] + ": " + (m.group(0) if m else re.sub(r"\s+", " ", d)[:90])
        modes.setdefault(key, []).append(f"{r['id']}/{r['var']}")
    for k, v in sorted(modes.items(), key=lambda kv: -len(kv[1])):
        L.append(f"- **{len(v)}** {k}  ({', '.join(v[:8])}{' ...' if len(v) > 8 else ''})")
    L.append("")
    # specialisation
    L.append("### Specialisation\n")
    nb = nl = 0
    for r in par:
        bugs, legit = spec_flags(r)
        if bugs or legit:
            L.append(f"- {r['id']}/{r['var']} ({r['outcome']}): "
                     + "; ".join(["BUG " + b for b in bugs] + ["special " + l for l in legit]))
        nb += len(bugs)
        nl += len(legit)
    L.append(f"\nRandom-point inconsistencies (bugs): {nb}; special-value failures of a generic result: {nl}.")
    # verdict mismatch with the baseline
    L.append("\n### Verdict against the rational baseline\n")
    for r in par:
        b = base.get(r["id"])
        if not b:
            continue
        pair = (b["outcome"], r["outcome"])
        if pair in (("ELEM", "NONELEM"), ("NONELEM", "ELEM")):
            L.append(f"- {r['id']}/{r['var']}: baseline {b['outcome']}, parametric {r['outcome']} (base values {b['f']})")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default=os.path.join(REPO, "Mathilda"))
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=60)
    ap.add_argument("--rss-gb", type=float, default=4.0)
    ap.add_argument("--filter", default="")
    ap.add_argument("--home", default="", help="MATHILDA_HOME for the runs: a src/internal directory "
                    "(e.g. a frozen copy of an older revision, for before/after comparisons)")
    ap.add_argument("--worker", default="Integrate`Trager", help="the raw worker: Integrate`Trager "
                    "(Method -> \"Trager\") or Integrate`TragerKauers (Method -> \"TragerKauers\")")
    ap.add_argument("--corpus", default=CORPUS)
    ap.add_argument("--var", default="", help="only variants matching (base, a, b, ab)")
    ap.add_argument("--no-spec", action="store_true")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--md", default="")
    ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--merge", action="store_true", help="update records in --out instead of replacing it")
    args = ap.parse_args()
    global HOME, WORKER
    HOME = args.home
    WORKER = args.worker
    if args.report_only:
        recs = json.load(open(args.out))
    else:
        cases = [c for c in load_corpus(args.corpus) if re.search(args.filter, c["id"])]
        jobs = [(c, v, p, fx) for c in cases for (v, p, fx) in variants(c)
                if not args.var or re.fullmatch(args.var, v)]
        tmpdir = tempfile.mkdtemp(prefix="trager_param_")
        recs = []
        lock = threading.Lock()

        def one(j):
            c, v, p, fx = j
            r = run_case(args.bin, c, v, p, fx, args.timeout, not args.no_spec, tmpdir,
                         int(args.rss_gb * 1024 * 1024))
            with lock:
                recs.append(r)
                print(f"[{len(recs)}/{len(jobs)}] {r['id']}/{r['var']}: {r['outcome']} "
                      f"{r.get('time')} s {r.get('leaf', '')}", flush=True)
            return r
        with ThreadPoolExecutor(args.jobs) as ex:
            list(ex.map(one, jobs))
        if args.merge and os.path.exists(args.out):
            old = {(r["id"], r["var"]): r for r in json.load(open(args.out))}
            for r in recs:
                old[(r["id"], r["var"])] = r
            recs = list(old.values())
        recs.sort(key=lambda r: (r["id"], r["var"]))
        with open(args.out, "w") as fh:
            json.dump(recs, fh, indent=1)
    md = report(recs)
    if args.md:
        open(args.md, "w").write(md + "\n")
    print(md)


if __name__ == "__main__":
    main()
