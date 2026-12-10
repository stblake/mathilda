#!/usr/bin/env python3
"""
trager_form_compare.py -- the FORM of Trager's answers, side by side with
FriCAS and with Mathilda's GeneralisedGoursat method.

tools/trager_fricas_stress.py decides correctness: is the antiderivative
right, is the non-elementarity certificate right.  This tool asks the next
question, on the cases where the answer is elementary: how large is it, and
over which constant field is it written?

For every case it measures (tools/trager_form_metrics.m)
  leaf       LeafCount of the answer as the system writes it (algebraic
             numbers inline at each occurrence)
  leafNamed  each distinct algebraic number counted once
  fieldMax   the largest degree over Q of the constant field that ONE
             additive term of the answer needs (a RootSum term needs one root
             of each irreducible factor of its polynomial)
  fieldAll   the degree of the field of all the answer's constants together
  nLog, nAtan, rootSums   the logarithmic terms: Log, ArcTan/ArcTanh, and the
             degrees of the RootSum families
  presentation  real / rootsum (real with RootSum families) / complex
for up to four answers:
  Trager     Integrate[f, x, Method -> "Trager"] with the current options
  Trager0    the same with the options of the former route (--before-options,
             default: the minimal-field log part and the presentation pass off),
             the "before" column
  Goursat    Integrate[f, x, Method -> "GeneralisedGoursat"], when it answers
  FriCAS     the stored FriCAS answer of the stress run (no FriCAS process is
             started unless --fricas-rerun ID,... asks for single cases)

Every Mathilda answer is checked (PossibleZeroQ of the derivative difference,
on a curve modulo F) and only checked answers are measured.

Corpora:
  --corpus fricas   (default) the AGREE-ELEM cases of the two FriCAS stress
                    reports, tests/data/trager_stress_report.json (simple
                    radicals) and tests/data/trager_general_report.json
                    (nested radicals, composita, plane curves)
  --corpus 265      benchmark 265 (benchmarks/265-goursat-stress/corpus.tsv),
                    the cases whose expect is not "nonelem"; no FriCAS column

Usage (repository root):
    python3 tools/trager_form_compare.py                    # fricas corpus
    python3 tools/trager_form_compare.py --corpus 265 --jobs 3
    python3 tools/trager_form_compare.py --filter goursat --limit 20
    python3 tools/trager_form_compare.py --retabulate       # table from the last JSON
    python3 tools/trager_form_compare.py --fricas-rerun random-027,curve01-alg

Outputs: tests/data/trager_form_compare[_265].{json,md}.  The run is
resumable: finished cases are cached in the JSON under the binary's mtime and
the newest src/internal/trager/*.m mtime.
"""

import argparse
import concurrent.futures as cf
import glob
import json
import os
import re
import statistics
import subprocess
import sys
import tempfile
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "tools"))
METRICS_M = os.path.join(REPO, "tools", "trager_form_metrics.m")
FRICAS_JSONS = [os.path.join(REPO, "tests", "data", "trager_stress_report.json"),
                os.path.join(REPO, "tests", "data", "trager_general_report.json")]
B265 = os.path.join(REPO, "benchmarks", "265-goursat-stress", "corpus.tsv")
SYSTEMS = ("Trager", "Trager0", "Goursat", "FriCAS")
BEFORE_OPTIONS = ("MinimalFieldLogPart", "SymmetrisedOrbits", "ScaledOrbits", "LogPresentation")


# --------------------------------------------------------------------------
# FriCAS input form -> Mathilda input form
# --------------------------------------------------------------------------

FUNS = {"log": "Log", "atan": "ArcTan", "acot": "ArcCot", "atanh": "ArcTanh",
        "sin": "Sin", "cos": "Cos", "tan": "Tan", "exp": "Exp", "sqrt": "Sqrt",
        "asin": "ArcSin", "acos": "ArcCos"}


def _match(s, i):
    """index of the parenthesis closing the one at s[i]"""
    depth = 0
    for j in range(i, len(s)):
        if s[j] == "(":
            depth += 1
        elif s[j] == ")":
            depth -= 1
            if depth == 0:
                return j
    raise ValueError("unbalanced")


def _split_top(s):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return out


def _calls(s):
    """f(args) -> F[args] for the known functions; grouping parens kept"""
    out, i = [], 0
    while i < len(s):
        m = re.match(r"[A-Za-z][A-Za-z0-9]*", s[i:])
        if m and (i == 0 or not re.match(r"[A-Za-z0-9_`]", s[i - 1])):
            name = m.group(0)
            j = i + len(name)
            if j < len(s) and s[j] == "(" and name in FUNS:
                k = _match(s, j)
                out.append(FUNS[name] + "[" + ",".join(_calls(a) for a in _split_top(s[j + 1:k])) + "]")
                i = k + 1
                continue
            out.append(name)
            i = j
            continue
        out.append(s[i])
        i += 1
    return "".join(out)


def fricas_to_mathilda(r):
    """(expression, defs): every rootOf(p, %%V) innermost first becomes a symbol
    fcRho<k> with definition (p in fcRho<k>, relative degree); a rootOf whose
    polynomial involves x is the curve function y of a curve case."""
    s = r.replace(" ", "").replace("%i", "I").replace("%pi", "Pi").replace("%e", "E")
    defs, k, seen = [], 0, {}
    while "rootOf(" in s:
        # innermost: the last rootOf( whose argument contains no rootOf(
        cands = [m.start() for m in re.finditer(r"rootOf\(", s)]
        for st in reversed(cands):
            en = _match(s, st + 6)
            inner = s[st + 7:en]
            if "rootOf(" not in inner:
                break
        args = _split_top(inner)
        poly, var = args[0], args[1]
        key = poly.replace(var, "@")
        if re.search(r"\bx\b", poly):
            sym = "y"
        elif key in seen:
            sym = seen[key]
        else:
            k += 1
            sym = f"fcRho{k}"
            deg = max([int(e) if e else 1 for e in re.findall(re.escape(var) + r"(?:\^(\d+))?", poly)] or [1])
            defs.append([sym, _calls(poly.replace(var, sym)), deg])
            seen[key] = sym
        s = s[:st] + sym + s[en + 1:]
    s = re.sub(r"%%\w+", "fcFree", s)
    return _calls(s), defs


# --------------------------------------------------------------------------
# cases
# --------------------------------------------------------------------------

def load_fricas_cases(paths):
    cases = []
    for p in paths:
        if not os.path.exists(p):
            print(f"note: {p} missing (run tools/trager_fricas_stress.py)", file=sys.stderr)
            continue
        d = json.load(open(p))
        for c in d["cases"]:
            if c["class"].get("Trager") != "AGREE-ELEM":
                continue
            fr = c.get("fricas", {}).get("result") or ""
            if "truncated" in fr:
                continue
            cases.append({"id": c["id"], "family": c["family"], "f": c["f"],
                          "curve": c.get("curve"), "fricas": fr,
                          "general": "general" in os.path.basename(p)})
    return cases


def load_265_cases():
    cases = []
    for line in open(B265):
        if not line.startswith("CASE"):
            continue
        t = line.rstrip("\n").split("\t")
        if t[4] == "nonelem":
            continue
        cases.append({"id": t[1], "family": t[3], "f": t[5], "curve": None, "fricas": None,
                      "general": False})
    return cases


# --------------------------------------------------------------------------
# one case: one Mathilda process
# --------------------------------------------------------------------------

def mathilda_body(c, timeout, systems, before_opts):
    L = [f'Get["{METRICS_M}"];', "Trager`$GeneralCurves = True;",
         "Integrate`Trager[x, x];", f"f = ({c['f']});"]
    if c.get("curve"):
        L.append(f"F = ({c['curve']});")
        L.append("chk[r_] := PossibleZeroQ[Expand[PolynomialRemainder[Expand[Numerator[Together["
                 "D[r, x] - D[r, y] D[F, x]/D[F, y] - f]]], Expand[F], y]]];")
        run = "Trager`TragerIntegrateCurve[f, {F, y}, x]"
    else:
        L.append("chk[r_] := PossibleZeroQ[D[r, x] - f];")
        run = 'Integrate[f, x, Method -> "Trager"]'
    L.append("opts0 = Association[(# -> Trager`Private`tragerOption[#]) & /@ " +
             "{" + ", ".join(f'"{o}"' for o in before_opts) + "}];")
    for sysname in systems:
        if sysname == "FriCAS":
            continue
        if sysname == "Goursat" and c.get("curve"):
            continue
        call = run if sysname != "Goursat" else 'Integrate[f, x, Method -> "GeneralisedGoursat"]'
        pre = ""
        if sysname == "Trager0":
            pre = " ".join(f'Trager`Private`tragerOption["{o}"] = False;' for o in before_opts)
        post = 'KeyValueMap[(Trager`Private`tragerOption[#1] = #2) &, opts0];'
        L.append(f'Print["@@SYS {sysname}"]; {pre} Trager`Private`tragerLogRoutes = {{}};')
        L.append(f"{{t, r}} = AbsoluteTiming[TimeConstrained[Quiet[{call}], {timeout}, $Aborted]]; {post}")
        L.append('Print["@@TIME ", N[t]]; Print["@@ROUTE ", InputForm[Trager`Private`tragerLogRoutes]];')
        L.append('ok = If[r === $Aborted || !FreeQ[r, Integrate | Inactive | Trager`TragerIntegrateCurve] || '
                 '(ListQ[r] && StringQ[First[r]]), False, TimeConstrained[Quiet[chk[r]], 60, $Aborted]];')
        L.append('Print["@@OK ", ok];')
        L.append('If[TrueQ[ok], Print["@@RES ", InputForm[r]]; FormCompare`Metrics[r, x, {}]];')
    if "FriCAS" in systems and c.get("fricas"):
        expr, defs = fricas_to_mathilda(c["fricas"])
        dl = "{" + ", ".join(f"{{{d[0]}, {d[1]}, {d[2]}, fcReal[{d[1]}, {d[0]}]}}" for d in defs) + "}"
        L.append('fcReal[p_, v_] := Module[{e = Expand[p]}, FreeQ[e, Complex | I] && '
                 'FreeQ[e, s_Symbol /; StringMatchQ[SymbolName[s], "fcRho*"] && s =!= v] && '
                 'Length[Select[N[v /. Solve[e == 0, v], 20], Abs[Im[#]] < 10^-10 &]] > 0];')
        L.append('Print["@@SYS FriCAS"]; Print["@@OK True"];')
        L.append(f"Quiet[FormCompare`Metrics[({expr}), x, {dl}]];")
    L.append('Print["@@DONE"];')
    return "\n".join(L) + "\n"


def parse_output(out):
    res, cur = {}, None
    for line in out.splitlines():
        if line.startswith("@@SYS "):
            cur = line[6:].strip()
            res[cur] = {}
        elif cur and line.startswith("@@TIME "):
            try:
                res[cur]["time"] = float(re.sub(r"`.*", "", line[7:].strip()))
            except ValueError:
                pass
        elif cur and line.startswith("@@ROUTE "):
            res[cur]["routes"] = re.findall(r'"(\w+)"', line)
        elif cur and line.startswith("@@OK "):
            res[cur]["ok"] = line[5:].strip() == "True"
        elif cur and line.startswith("@@RES "):
            res[cur]["result"] = line[6:].strip()[:20000]
        elif cur and line.startswith("@@M "):
            _, key, val = line.split(" ", 2)
            val = val.strip()
            if key in ("leaf", "leafNamed", "nLog", "nAtan"):
                res[cur][key] = int(val) if val.isdigit() else None
            elif key in ("fieldMax", "fieldAll"):
                m = re.match(r"(\d+)(\+?)", val)
                res[cur][key] = int(m.group(1)) if m else None
                if m and m.group(2):
                    res[cur][key + "Bound"] = True
            elif key == "rootSums":
                res[cur][key] = [int(v) for v in re.findall(r"\d+", val)]
            else:
                res[cur][key] = val
    return res


def run_case(mbin, c, timeout, systems, before_opts, tmpdir):
    path = os.path.join(tmpdir, re.sub(r"[^\w.-]", "_", c["id"]) + ".m")
    with open(path, "w") as fh:
        fh.write(mathilda_body(c, timeout, systems, before_opts))
    t0 = time.time()
    try:
        pr = subprocess.run([mbin, "-file", path], capture_output=True, text=True,
                            timeout=len(systems) * (timeout + 90), cwd=REPO)
        out = pr.stdout
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode(errors="replace") if isinstance(e.stdout, bytes) else (e.stdout or "")
    rec = dict(c)
    rec["runs"] = parse_output(out)
    rec["wall"] = round(time.time() - t0, 2)
    return rec


# --------------------------------------------------------------------------
# tables
# --------------------------------------------------------------------------

def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def fmt(x):
    if x is None:
        return "-"
    return f"{x:.0f}" if float(x).is_integer() else f"{x:.2f}"


def tabulate(recs, title, systems):
    L = [f"# {title}", "",
         f"Generated {time.strftime('%Y-%m-%d %H:%M')} by `tools/trager_form_compare.py`. "
         "Metrics: tools/trager_form_metrics.m (see the tool's docstring). Only verified answers "
         "are measured; FriCAS answers are those of the stored stress run.", ""]
    ans = {s: [r for r in recs if r["runs"].get(s, {}).get("ok") and "leaf" in r["runs"][s]] for s in systems}
    L += ["## Coverage and medians", "",
          "| system | answered | median leaf | median leafNamed | median fieldMax | mean fieldMax | "
          "median log terms | real | rootsum | complex | median time (s) |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for s in systems:
        a = [r["runs"][s] for r in ans[s]]
        if not a:
            continue
        nterm = [x.get("nLog", 0) + x.get("nAtan", 0) + len(x.get("rootSums", [])) for x in a]
        pres = [x.get("presentation") for x in a]
        fm = [x.get("fieldMax") for x in a if x.get("fieldMax")]
        L.append(f"| {s} | {len(a)} | {fmt(med([x.get('leaf') for x in a]))} | "
                 f"{fmt(med([x.get('leafNamed') for x in a]))} | {fmt(med(fm))} | "
                 f"{fmt(statistics.mean(fm)) if fm else '-'} | {fmt(med(nterm))} | "
                 f"{pres.count('real')} | {pres.count('rootsum')} | {pres.count('complex')} | "
                 f"{fmt(med([x.get('time') for x in a]))} |")
    L.append("")
    # field-degree distribution
    L += ["## fieldMax distribution", "", "| system | " + " | ".join(
        ["1", "2", "3-4", "5-8", "9-16", "17-64", ">64"]) + " |", "|---|" + "---|" * 7]
    bins = [(1, 1), (2, 2), (3, 4), (5, 8), (9, 16), (17, 64), (65, 10 ** 9)]
    for s in systems:
        fm = [r["runs"][s].get("fieldMax") for r in ans[s] if r["runs"][s].get("fieldMax")]
        if fm:
            L.append(f"| {s} | " + " | ".join(str(sum(lo <= v <= hi for v in fm)) for lo, hi in bins) + " |")
    L.append("")
    # pairwise
    pairs = [(a, b) for a in systems for b in systems if a < b or (a == "Trager" and b != "Trager")]
    pairs = [("Trager", b) for b in systems if b != "Trager"] + \
            [("Trager0", b) for b in ("Goursat", "FriCAS") if b in systems and "Trager0" in systems]
    L += ["## Pairwise (cases both answered)", "",
          "| A vs B | cases | A smaller leaf | B smaller leaf | tie | A smaller fieldMax | "
          "B smaller fieldMax | median leaf ratio A/B |", "|---|---|---|---|---|---|---|---|"]
    for a, b in pairs:
        both = [r for r in recs if r in ans[a] and r in ans[b]]
        if not both:
            continue
        la = [(r["runs"][a]["leaf"], r["runs"][b]["leaf"]) for r in both]
        fa = [(r["runs"][a].get("fieldMax") or 0, r["runs"][b].get("fieldMax") or 0) for r in both]
        L.append(f"| {a} vs {b} | {len(both)} | {sum(x < y for x, y in la)} | {sum(x > y for x, y in la)} | "
                 f"{sum(x == y for x, y in la)} | {sum(x < y for x, y in fa)} | {sum(x > y for x, y in fa)} | "
                 f"{fmt(med([x / y for x, y in la if y]))} |")
    L.append("")
    # log-part routes (Trager`Private`tragerLogRoutes)
    L += ["## Log-part routes", "",
          "Which construction built the logarithmic part (a case may have several components). "
          "Orbit / SymmetrisedOrbit: one Galois orbit at a time over K(gamma); QBasis: Trager's Q-basis over "
          "the field of all residues; OrbitFailed: an orbit divisor not shown torsion, the former route followed.", "",
          "| system | Orbit | SymmetrisedOrbit | QBasis | QuadraticOrbitBasis | OrbitFailed | none |",
          "|---|---|---|---|---|---|---|"]
    for s in [s for s in systems if s.startswith("Trager")]:
        rs = [r["runs"][s].get("routes", []) for r in ans[s]]
        cnt = lambda k: sum(k in x for x in rs)
        L.append(f"| {s} | {cnt('Orbit')} | {cnt('SymmetrisedOrbit')} | {cnt('QBasis')} | "
                 f"{cnt('QuadraticOrbitBasis')} | {cnt('OrbitFailed')} | {sum(not x for x in rs)} |")
    L.append("")
    # per case
    L += ["## Per case", "",
          "leaf / fieldMax / log terms (Log+ArcTan, RootSum degrees) / presentation; `-` no verified answer.", "",
          "| id | " + " | ".join(systems) + " |", "|---|" + "---|" * len(systems)]
    for r in recs:
        cells = []
        for s in systems:
            x = r["runs"].get(s, {})
            if not (x.get("ok") and "leaf" in x):
                cells.append("-")
                continue
            rs = x.get("rootSums") or []
            cells.append(f"{x['leaf']} / {x.get('fieldMax')}{'+' if x.get('fieldMaxBound') else ''} / "
                         f"{x.get('nLog', 0) + x.get('nAtan', 0)}{(' RS' + ','.join(map(str, rs))) if rs else ''}"
                         f" / {(x.get('presentation') or '?')[0]}")
        L.append(f"| {r['id']} | " + " | ".join(cells) + " |")
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------

def stamp(mbin):
    ms = [os.path.getmtime(p) for p in glob.glob(os.path.join(REPO, "src", "internal", "trager", "*.m"))]
    return f"{os.path.getmtime(mbin):.0f}-{max(ms):.0f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--corpus", choices=["fricas", "265"], default="fricas")
    ap.add_argument("--filter", default=None)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=60)
    ap.add_argument("--systems", default=None, help="comma list of " + ",".join(SYSTEMS))
    ap.add_argument("--before-options", default=",".join(BEFORE_OPTIONS))
    ap.add_argument("--fricas-json", default=None, help="comma list of stress-report JSONs")
    ap.add_argument("--out", default=None, help="output stem (default tests/data/trager_form_compare[_265])")
    ap.add_argument("--retabulate", action="store_true")
    ap.add_argument("--fresh", action="store_true", help="ignore the cache")
    ap.add_argument("--rerun-systems", default=None,
                    help="comma list of systems: re-run only these on every case of the existing "
                         "JSON and keep the other columns (after a change that cannot affect them, "
                         "e.g. a presentation change and the Trager0/Goursat columns)")
    ap.add_argument("--fricas-rerun", default=None,
                    help="comma list of case ids: rerun FriCAS on these (single integrals) first")
    args = ap.parse_args()

    stem = args.out or os.path.join(REPO, "tests", "data",
                                    "trager_form_compare" + ("_265" if args.corpus == "265" else ""))
    systems = tuple(args.systems.split(",")) if args.systems else \
        (SYSTEMS if args.corpus == "fricas" else ("Trager", "Trager0", "Goursat"))
    title = ("Answer form: Trager vs FriCAS vs Goursat (FriCAS stress corpora)" if args.corpus == "fricas"
             else "Answer form: Trager vs Goursat (benchmark 265)")
    if args.retabulate:
        recs = json.load(open(stem + ".json"))["cases"]
        open(stem + ".md", "w").write(tabulate(recs, title, systems))
        print(f"wrote {stem}.md")
        return

    import trager_fricas_stress as tfs
    mbin = tfs.find_mathilda()
    cases = load_fricas_cases(args.fricas_json.split(",") if args.fricas_json else FRICAS_JSONS) \
        if args.corpus == "fricas" else load_265_cases()
    if args.filter:
        cases = [c for c in cases if re.search(args.filter, c["id"] + " " + c["family"] + " " + c["f"])]
    if args.limit:
        cases = cases[:args.limit]

    if args.fricas_rerun:
        fbin = tfs.find_fricas()
        want = set(args.fricas_rerun.split(","))
        with tempfile.TemporaryDirectory(prefix="formcmp_fr_") as td:
            for c in cases:
                if c["id"] in want:
                    fr = tfs.run_fricas(fbin, dict(c, points=[]), args.timeout, td)
                    if fr.get("result") and "integral(" not in fr["result"]:
                        c["fricas"] = fr["result"]

    st = stamp(mbin)
    if args.rerun_systems:
        old = json.load(open(stem + ".json"))
        rer = tuple(args.rerun_systems.split(","))
        systems = tuple(old["systems"])
        recs = {r["id"]: r for r in old["cases"]}
        todo = [recs[c["id"]] for c in cases if c["id"] in recs]
        print(f"re-running {','.join(rer)} on {len(todo)} cases, {args.jobs} jobs", file=sys.stderr)
        t0 = time.time()
        with tempfile.TemporaryDirectory(prefix="formcmp_") as td:
            with cf.ThreadPoolExecutor(max_workers=args.jobs) as ex:
                futs = {ex.submit(run_case, mbin, c, args.timeout, rer, args.before_options.split(","), td): c
                        for c in todo}
                for i, fu in enumerate(cf.as_completed(futs), 1):
                    r = fu.result()
                    recs[r["id"]]["runs"].update({k: v for k, v in r["runs"].items() if k in rer})
                    if i % 10 == 0 or i == len(todo):
                        print(f"  {i}/{len(todo)}  {time.time() - t0:.0f}s", file=sys.stderr)
        out = [recs[c["id"]] for c in cases if c["id"] in recs]
        json.dump({"stamp": "merged " + st, "systems": list(systems), "rerun": list(rer),
                   "generated": time.strftime("%Y-%m-%dT%H:%M:%S"), "cases": out}, open(stem + ".json", "w"), indent=1)
        open(stem + ".md", "w").write(tabulate(out, title, systems))
        print(f"wrote {stem}.json, {stem}.md")
        return
    cache = {}
    if os.path.exists(stem + ".json") and not args.fresh:
        old = json.load(open(stem + ".json"))
        if old.get("stamp") == st and old.get("systems") == list(systems):
            cache = {r["id"]: r for r in old["cases"]}
    todo = [c for c in cases if c["id"] not in cache]
    print(f"{len(cases)} cases, {len(todo)} to run, {args.jobs} jobs", file=sys.stderr)
    recs = dict(cache)
    before = args.before_options.split(",")
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="formcmp_") as td:
        with cf.ThreadPoolExecutor(max_workers=args.jobs) as ex:
            futs = {ex.submit(run_case, mbin, c, args.timeout, systems, before, td): c for c in todo}
            for i, fu in enumerate(cf.as_completed(futs), 1):
                r = fu.result()
                recs[r["id"]] = r
                if i % 10 == 0 or i == len(todo):
                    print(f"  {i}/{len(todo)}  {time.time() - t0:.0f}s", file=sys.stderr)
                    json.dump({"stamp": st, "systems": list(systems), "cases":
                               [recs[c["id"]] for c in cases if c["id"] in recs]},
                              open(stem + ".json", "w"), indent=1)
    out = [recs[c["id"]] for c in cases if c["id"] in recs]
    json.dump({"stamp": st, "systems": list(systems), "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
               "cases": out}, open(stem + ".json", "w"), indent=1)
    open(stem + ".md", "w").write(tabulate(out, title, systems))
    print(f"wrote {stem}.json, {stem}.md")


if __name__ == "__main__":
    main()
