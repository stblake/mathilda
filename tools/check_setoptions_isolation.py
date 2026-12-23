#!/usr/bin/env python3
"""
check_setoptions_isolation.py -- does SetOptions on one head change anything
but that head?

THE INVARIANT. `SetOptions[f, opt -> v]` changes the default of `f` for the
calls the USER makes. It must not reach the calls that the library makes
internally: Solve's own Factor, Simplify's own Together, the Map inside a
src/internal/*.m definition. In the reference this holds because the library is
compiled code that passes its options explicitly; here the library is partly C
(calls through evaluate() from inside a builtin) and partly Mathilda code (the
.m definitions loaded at startup), and both used to see the stored value:
after SetOptions[Factor, Modulus -> 3], Simplify[3] was 0 and Solve gave the
roots of x^3 - 2 x as {0, -I, I}.

WHAT IT DOES. A battery of library operations (BATTERY: Solve, Simplify,
FullSimplify, Integrate, Sum, Limit, DSolve, Reduce, Series, Roots, Together,
Apart, Factor, Expand, Det, Inverse, NSolve, NIntegrate, FindRoot, NDSolve,
RSolve, ...) is run once with no stored options -- the baseline -- and then
once per head with Options[], in a fresh ./Mathilda process, with EVERY option
of that head moved off its default (perturb[] below: a boolean flipped, an
integer made small, Modulus -> 3, Extension -> Sqrt[2], WorkingPrecision -> 30,
anything else a bogus symbol, which a leaked call would reject loudly). Each
battery result and its messages are compared with the baseline. A battery
operation whose own head is the head under test is skipped: only that head may
change. When a head mismatches, its options are re-run one per process, so the
report names the option that leaks.

WHAT IT REPORTS. Per (head, option, battery case): LEAK. A leak is a bug until
shown otherwise; a deliberate cross-head dependency goes in EXEMPT with a
one-line reason. BASELINE is the ratchet of known leaks not yet fixed; it is
empty, so the gate is assert-empty. SKIP lists heads that are not swept.

Usage:
    python3 tools/check_setoptions_isolation.py             # audit (exit 1 on a leak)
    python3 tools/check_setoptions_isolation.py --verbose   # per-head progress
    python3 tools/check_setoptions_isolation.py Factor Map  # just these heads
    make check-setoptions-isolation
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MATHILDA = os.environ.get("MATHILDA_BIN", os.path.join(ROOT, "Mathilda"))
CALL_TIMEOUT = float(os.environ.get("SOISO_CALL_TIMEOUT", "30"))    # per case, s
PROC_TIMEOUT = float(os.environ.get("SOISO_PROC_TIMEOUT", "900"))   # per process, s
MAX_RSS_MB = int(os.environ.get("SOISO_MAX_RSS_MB", "4096"))
JOBS = int(os.environ.get("SOISO_JOBS", str(min(6, os.cpu_count() or 4))))

# The library operations: (case label, the heads the case calls itself, held
# body). A case is skipped when one of its heads ("A|B") is the head under test.
BATTERY = [
    ("solve-cubic", "Solve", "Solve[x^3 - 2 x == 0, x]"),
    ("solve-linear", "Solve", "Solve[{x + y == 3, x - y == 1}, {x, y}]"),
    ("solve-param", "Solve", "Solve[a x^2 + b == 0, x]"),
    ("simplify", "Simplify", "Simplify[Sqrt[9] + Sin[x]^2 + Cos[x]^2]"),
    ("simplify-assum", "Simplify", "Simplify[Sqrt[x^2], x > 0]"),
    ("simplify-rat", "Simplify", "Simplify[(x^2 - 1)/(x - 1)]"),
    ("fullsimplify", "FullSimplify", "FullSimplify[(x^2 - 1)/(x - 1) + Sqrt[x^2] /. x -> 3]"),
    ("integrate-rat", "Integrate", "Integrate[1/(x^3 - 2 x), x]"),
    ("integrate-def", "Integrate", "Integrate[x Exp[x], {x, 0, 1}]"),
    ("integrate-trig", "Integrate", "Integrate[Sin[x]^2 Cos[x], x]"),
    ("sum-inf", "Sum", "Sum[1/(k^2 - 1/4), {k, 1, Infinity}]"),
    ("sum-sym", "Sum", "Sum[k^2, {k, 1, n}]"),
    ("product", "Product", "Product[k, {k, 1, n}]"),
    ("limit", "Limit", "Limit[Sin[x]/x, x -> 0]"),
    ("limit-inf", "Limit", "Limit[(1 + 1/n)^n, n -> Infinity]"),
    ("dsolve", "DSolve", "DSolve[y'[x] == y[x], y[x], x]"),
    ("dsolve-2", "DSolve", "DSolve[y''[x] + y[x] == 0, y[x], x]"),
    ("reduce-ineq", "Reduce", "Reduce[x^2 < 1, x, Reals]"),
    ("reduce-cubic", "Reduce", "Reduce[x^3 - 2 x == 0, x]"),
    ("series", "Series", "Series[Exp[x] Sin[x], {x, 0, 4}]"),
    ("roots", "Roots", "Roots[x^3 - 2 x == 0, x]"),
    ("together", "Together", "Together[1/x + 1/(x + 1)]"),
    ("apart", "Apart", "Apart[1/(x^2 - 1), x]"),
    ("factor", "Factor", "Factor[x^4 - 1]"),
    ("expand", "Expand", "Expand[(x + 1)^3]"),
    ("polygcd", "PolynomialGCD", "PolynomialGCD[x^2 - 1, x^2 + 2 x + 1]"),
    ("eliminate", "Eliminate", "Eliminate[{x == y + 1, y == 2 z}, y]"),
    ("groebner", "GroebnerBasis", "GroebnerBasis[{x^2 - y, x y - 1}, {x, y}]"),
    ("det", "Det", "Det[{{1, 2}, {3, 4}}]"),
    ("inverse", "Inverse", "Inverse[{{1, 2}, {3, 4}}]"),
    ("eigenvalues", "Eigenvalues", "Eigenvalues[{{2, 1}, {1, 2}}]"),
    ("linearsolve", "LinearSolve", "LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]"),
    ("nsolve", "NSolve", "NSolve[x^3 - 2 x == 0, x]"),
    ("nintegrate", "NIntegrate", "NIntegrate[Exp[-x^2], {x, 0, 1}]"),
    ("nsum", "NSum", "NSum[1/n^2, {n, 1, Infinity}]"),
    ("findroot", "FindRoot", "FindRoot[Cos[x] == x, {x, 1}]"),
    ("findminimum", "FindMinimum", "FindMinimum[(x - 1)^2 + 3, {x, 0}]"),
    ("ndsolve", "NDSolveValue", "NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1.], {x, 0, 1}]"),
    ("minimize", "Minimize", "Minimize[(x - 1)^2 + 3, x]"),
    ("d", "D", "D[Sin[x]^2 Exp[x], x]"),
    ("rsolve", "RSolve", "RSolve[{a[n + 1] == 2 a[n], a[0] == 1}, a[n], n]"),
    ("laplace", "LaplaceTransform", "LaplaceTransform[t Exp[-t], t, s]"),
    ("refine", "Refine", "Refine[Sqrt[x^2], x > 0]"),
    ("n", "N", "N[Pi, 20]"),
    ("structural", "Map|Position|Cases|Level|Count|FreeQ", "{Map[f, {1, 2}], Position[{a, b, a}, a], Cases[{1, a, 2}, _Integer], "
                           "Level[{{a}, b}, {2}], Count[{1, a}, _Integer], FreeQ[f[x], x]}"),
    ("strings", "StringReplace|StringSplit|StringMatchQ", "{StringReplace[\"abc\", \"b\" -> \"x\"], StringSplit[\"a b\"], "
                        "StringMatchQ[\"abc\", \"a*\"]}"),
]

# Heads not swept, each with a reason.
SKIP = {
    "Dialog": "interactive: opens a subsession reading stdin",
}

# Deliberate cross-head dependencies: (head, option) or (head, option, case),
# each with a one-line reason. Empty.
EXEMPT = {
}

# Known leaks not yet fixed: (head, option, case). Empty -- assert-empty.
BASELINE = set()

ENUMERATE = r'''
Do[With[{s = ToExpression[$$n, InputForm, HoldComplete]},
     $$o = Quiet[Options @@ s];
     If[ListQ[$$o] && Length[$$o] > 0 &&
        Context @@ s =!= "Global`" && !StringContainsQ[Context @@ s, "Private`"],
        Print["@@H\t", $$n]]],
   {$$n, Names["*`*"]}];
'''

# The value an option is moved to: off its default, and either meaningful
# (Modulus -> 3) or one a leaked call would reject with a message.
DRIVER_HEAD = r'''
$$pert[Modulus, 0] = 3;
$$pert[Extension, None | Automatic] = Sqrt[2];
$$pert[GaussianIntegers, _] = True;
$$pert[WorkingPrecision, MachinePrecision] = 30;
$$pert[Assumptions, _] = x > 0;
$$pert[_, True] = False;
$$pert[_, False] = True;
$$pert[_, n_Integer] := If[n == 1, 3, 1];
$$pert[_, r_Real] := If[r == 0.25, 0.75, 0.25];
$$pert[_, Infinity] = 2;
$$pert[_, _] = $$bogusOptionValue;
$$perturb[opt_ -> v_] := opt -> $$pert[opt, v];
$$perturb[opt_ :> v_] := opt -> $$pert[opt, v];
$$run[label_, held_] := Module[{r, m},
    SeedRandom[1]; $MessageList = {};
    r = HoldComplete @@ {TimeConstrained[ReleaseHold[held], %(tc)s, $$TIMEDOUT]};
    m = $MessageList;
    Print["@@R\t", label, "\t", ToString[r, InputForm], "\t", ToString[m, InputForm]]];
'''

# One statement per case: General::stop counts per top-level statement.
CASE = '$$run["%(label)s", Hold[%(body)s]];\n'


def driver(head, options, skip_heads):
    """Mathilda source: store the perturbed `options` (indices into Options[head],
    1-based; None = every option) on `head`, then run the battery."""
    src = DRIVER_HEAD % {"tc": CALL_TIMEOUT}
    if head is not None:
        src += f'$$saved = Options[{head}];\nPrint["@@O\\t", Length[$$saved]];\n'
        idx = ("Range[Length[$$saved]]" if options is None
               else "{" + ", ".join(str(i) for i in options) + "}")
        src += (f'Do[If[i <= Length[$$saved], With[{{p = $$perturb[$$saved[[i]]]}},\n'
                f'   Quiet[SetOptions[{head}, p]];\n'
                f'   Print["@@S\\t", i, "\\t", ToString[$$saved[[i]], InputForm], "\\t",\n'
                f'         ToString[p, InputForm], "\\t",\n'
                f'         ToString[Options[{head}] =!= $$saved, InputForm]]]], {{i, {idx}}}];\n')
    for label, chead, body in BATTERY:
        if skip_heads & set(chead.split("|")):
            continue
        src += CASE % {"label": label, "body": body}
    return src + 'Print["@@END"];\n'


def run_watched(args, timeout):
    """Run args; kill it on timeout or when its RSS passes MAX_RSS_MB."""
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        p = subprocess.Popen(args, stdout=out, stderr=err, stdin=subprocess.DEVNULL)
        status = None
        t0 = time.time()
        while p.poll() is None:
            if time.time() - t0 > timeout:
                status = "timeout"
                p.kill()
                break
            try:
                rss = subprocess.run(["ps", "-o", "rss=", "-p", str(p.pid)],
                                     capture_output=True, text=True).stdout.strip()
                if rss and int(rss) // 1024 > MAX_RSS_MB:
                    status = "memory"
                    p.kill()
                    break
            except (ValueError, OSError):
                pass
            time.sleep(0.25)
        p.wait()
        if status is None:
            status = "ok" if p.returncode == 0 else f"exit {p.returncode}"
        out.seek(0)
        err.seek(0)
        return (out.read().decode("utf-8", "replace"),
                err.read().decode("utf-8", "replace"), status)


def mathilda_file(src, timeout):
    with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False) as f:
        f.write(src)
        path = f.name
    try:
        return run_watched([MATHILDA, "-file", path], timeout)
    finally:
        os.unlink(path)


NORM = re.compile(r"\$\d+")


def norm(s):
    """Module-local serials (x$123) differ between otherwise equal runs."""
    return NORM.sub("$n", s)


def run_battery(head, options=None):
    """{case: (result, messages)}, {option index: (rule, perturbed, stored)},
    and notes."""
    skip = {head} if head else set()
    out, err, status = mathilda_file(driver(head, options, skip), PROC_TIMEOUT)
    res, opts, notes = {}, {}, []
    for line in out.splitlines():
        parts = line.split("\t")
        if parts[0] == "@@R" and len(parts) >= 4:
            res[parts[1]] = (norm(parts[2]), norm(parts[3]))
        elif parts[0] == "@@S" and len(parts) >= 5:
            opts[int(parts[1])] = (parts[2], parts[3], parts[4] == "True")
    if "@@END" not in out:
        tail = (err.strip().splitlines() or [""])[-1][:200]
        notes.append(f"process did not finish ({status}) {tail}")
    return res, opts, notes


def opt_name(rule_text):
    m = re.match(r'\s*("?[^\s:-]+"?)\s*(->|:>)', rule_text)
    return m.group(1).split("`")[-1] if m else rule_text


CASE_HEADS = {label: set(chead.split("|")) for label, chead, _ in BATTERY}


def diffs(base, got, head):
    """Cases whose result or messages differ from the baseline. A case of the
    head under test is not run; one missing otherwise (the process died before
    it) is a difference."""
    run = [c for c in base if head not in CASE_HEADS[c]]
    return [c for c in run if c not in got or got[c] != base[c]]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("heads", nargs="*", help="sweep only these heads")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    if not os.access(MATHILDA, os.X_OK):
        print(f"no Mathilda binary at {MATHILDA} (build it with make)", file=sys.stderr)
        return 2

    out, _, status = mathilda_file(ENUMERATE, 300)
    with_opts = sorted({l.split("\t")[1] for l in out.splitlines() if l.startswith("@@H\t")})
    if status != "ok" or not with_opts:
        print(f"enumeration failed ({status})", file=sys.stderr)
        return 2
    heads = [h for h in (a.heads or with_opts) if h not in SKIP]

    # The baseline, twice: a case that differs between two clean runs is
    # nondeterministic and cannot be compared.
    b1, _, n1 = run_battery(None)
    b2, _, n2 = run_battery(None)
    if n1 or n2 or not b1:
        print(f"baseline run failed: {n1 + n2}", file=sys.stderr)
        return 2
    unstable = sorted(c for c in b1 if b1.get(c) != b2.get(c))
    base = {c: v for c, v in b1.items() if c not in unstable}
    timed_out = sorted(c for c, v in base.items() if "$$TIMEDOUT" in v[0])

    lock = threading.Lock()
    done = [0]

    def work(head):
        got, opts, notes = run_battery(head)
        bad = diffs(base, got, head)
        rec = {"head": head, "options": opts, "notes": notes, "leaks": []}
        if bad:
            # Which option? One process per option, so the leak is named.
            for i in sorted(opts) or [None]:
                if i is None:
                    break
                g1, o1, nn = run_battery(head, [i])
                for c in diffs(base, g1, head):
                    rec["leaks"].append((opts[i][0], opts[i][1], c, base[c], g1.get(c)))
                rec["notes"] += nn
            if not rec["leaks"]:          # only the options together leak
                for c in bad:
                    rec["leaks"].append(("(all options together)", "", c, base[c], got.get(c)))
        with lock:
            done[0] += 1
            if a.verbose:
                print(f"[{done[0]}/{len(heads)}] {head}: {len(opts)} options, "
                      f"{len(rec['leaks'])} leaks", flush=True)
        return rec

    with ThreadPoolExecutor(JOBS) as ex:
        recs = list(ex.map(work, heads))

    new, exempted, seen = [], [], set()
    for r in recs:
        for (rule, pert, case, b, g) in r["leaks"]:
            key = (r["head"], opt_name(rule), case)
            seen.add(key)
            if key in EXEMPT or key[:2] in EXEMPT:
                exempted.append(key)
            elif key not in BASELINE:
                new.append((r["head"], rule, pert, case, b, g))
    stale = sorted(k for k in BASELINE if k not in seen and (not a.heads or k[0] in a.heads))
    nopt = sum(len(r["options"]) for r in recs)
    unstored = [(r["head"], v[0]) for r in recs for v in r["options"].values() if not v[2]]

    print(f"SetOptions isolation sweep: {len(recs)} heads, {nopt} options moved off "
          f"their defaults, {len(base)} battery cases")
    print(f"EXEMPT={len(EXEMPT)}  BASELINE={len(BASELINE)}  exempted findings={len(exempted)}")
    if unstable:
        print(f"note: nondeterministic battery cases, not compared: {', '.join(unstable)}")
    if timed_out:
        print(f"note: battery cases that time out in the baseline: {', '.join(timed_out)}")
    if unstored and a.verbose:
        print(f"note: {len(unstored)} perturbed options SetOptions did not store")
    for r in recs:
        for n in r["notes"]:
            print(f"note: {r['head']}: {n}")
    if SKIP:
        print("SKIPPED: " + ", ".join(f"{h} ({w})" for h, w in sorted(SKIP.items())))

    failed = False
    if new:
        failed = True
        print("\nSetOptions isolation FAILED -- a stored option changed another "
              "head's answer:\n", file=sys.stderr)
        for head, rule, pert, case, b, g in new:
            print(f"  SetOptions[{head}, {pert}]   (default {rule})   case={case}\n"
                  f"    baseline : {b[0][:160]}   messages {b[1][:100]}\n"
                  f"    stored   : {(g or ('<missing>', ''))[0][:160]}   "
                  f"messages {(g or ('', ''))[1][:100]}\n", file=sys.stderr)
    if stale:
        failed = True
        print("\nSetOptions isolation FAILED -- BASELINE entries now pass; delete them:",
              file=sys.stderr)
        for k in stale:
            print(f"  {k}", file=sys.stderr)
    if any("did not finish" in n for r in recs for n in r["notes"]):
        failed = True
        print("\nSetOptions isolation FAILED -- a process did not finish "
              "(crash, timeout or memory cap); see the notes above.", file=sys.stderr)
    if not failed:
        print("\nOK: no stored option reaches another head (BASELINE empty)."
              if not BASELINE else f"\nOK: no new leaks; {len(BASELINE)} on the BASELINE.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
