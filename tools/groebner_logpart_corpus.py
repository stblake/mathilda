#!/usr/bin/env python3
"""groebner_logpart_corpus.py -- Trager`GroebnerLogPart against Method -> "Trager"
on the algebraic integrands of the integrate-family suites.

The corpus is every string literal of tests/test_{trager,bertrand,integrat,
bronstein,alg_curves,generalised_goursat,goursat,cherry,risch}*.c that is a
rational expression in x with Sqrt[...] or a rational power (no other heads),
balanced and under 200 characters.  For each one the script asks
Trager`GroebnerLogPart[f, x] (60 s) and, when it decides, Integrate`Trager[f, x]
(120 s), and compares the verdicts; an Elementary verdict must also pass
PossibleZeroQ[D[F, x] - f] on the record's "Antiderivative".

    python3 tools/groebner_logpart_corpus.py [--binary ./Mathilda]

Prints one line per decided integrand, one "DECLINE <reason> | f" line per decline,
and the summary (declines by reason, agreement counts); --jobs N runs N shards in
parallel (one summary per shard), --filter REGEX a subset.

The run recorded in tests/test_groebner_logpart.c (twists, local expansions at
place conflicts, Galois descent of algebraic constants, genus-0 per-factor stage,
Czichowski for rational integrands; 2026-12-22): 419 integrands, 401 decided by
the Groebner procedure, all 401 in agreement with Trager (250 elementary, every
antiderivative verified; 151 not); 9 past the time limit (one-point models of
genus 4 to 12, a genus-1 splitting field, an Unnest map-back verification); 9
declined (4 nested radicals Unnest does not flatten, 2 curves not over Q up to an
affine change, 1 compositum, 1 residue field past "GroebnerFieldDegreeMax", 1 not
algebraic).  The previous run (one-point models only): 338 decided, 6 past the
limit, 75 declined.
"""
import argparse
import glob
import json
import os
import re
import subprocess
import sys
import tempfile

SUITES = r"test_(trager|bertrand|integrat|bronstein|alg_curves|generalised_goursat|goursat|cherry|risch)"

DRIVER = r'''
LoadModule["trager/Trager.m"];
res = {};
Do[Module[{f = Quiet[ToExpression[s]], d, t1, t2, tr, gv, tv},
   If[!FreeQ[f, $Failed] || FreeQ[f, x], Continue[]];
   {t1, d} = AbsoluteTiming[TimeConstrained[Quiet[Trager`GroebnerLogPart[f, x]], 60, $Aborted]];
   If[!AssociationQ[d], Print["TIMEOUT ", s]; AppendTo[res, {s, "Timeout", None, t1, 0}]; Continue[]];
   gv = d["Verdict"];
   If[gv === "Decline", AppendTo[res, {s, "Decline", d["Reason"], t1, 0}];
     Print["DECLINE ", d["Reason"], " | ", s]; Continue[]];
   {t2, tr} = AbsoluteTiming[TimeConstrained[Quiet[Integrate`Trager[f, x]], 120, $Aborted]];
   tv = Which[tr === $Aborted, "Timeout", MatchQ[tr, {"not elementary", __}], "NotElementary",
     ListQ[tr] || !FreeQ[tr, Integrate`Trager], "Fail", True, "Elementary"];
   If[gv === "Elementary" && !TrueQ[PossibleZeroQ[D[d["Antiderivative"], x] - f]], gv = "ElementaryUNVERIFIED"];
   AppendTo[res, {s, gv, tv, t1, t2}];
   Print[s, " | ", gv, " ", d["Engine"], " ", Round[1000 t1], "ms | Trager ", tv, " ", Round[1000 t2], "ms",
     If[gv =!= tv, "  <<< DIFF", ""]]],
 {s, corpusStrings}];
Print["TOTAL ", Length[res]];
Print["DECLINED ", Count[res, {_, "Decline", __}], " ", Tally[Cases[res, {_, "Decline", r_, __} :> r]]];
dec = Select[res, MemberQ[{"Elementary", "NotElementary", "ElementaryUNVERIFIED"}, #[[2]]] &];
Print["DECIDED ", Length[dec], " agree ", Count[dec, {_, v_, v_, __}], " tally ", Tally[dec[[All, {2, 3}]]]];
Print["seconds: Groebner ", Total[dec[[All, 4]]], ", Trager ", Total[dec[[All, 5]]]];
'''


def corpus(root):
    lits = set()
    for f in glob.glob(os.path.join(root, "tests", "test_*.c")):
        if not re.search(SUITES, f):
            continue
        s = open(f, errors="ignore").read()
        for m in re.finditer(r'"((?:[^"\\]|\\.)*)"', s):
            t = m.group(1)
            if ('x' in t and ('Sqrt[' in t or '^(' in t) and len(t) < 200
                    and re.fullmatch(r'[0-9x\s\+\-\*/\^\(\)\[\]]+', t.replace('Sqrt', ''))
                    and t.count('[') == t.count(']') and t.count('(') == t.count(')')):
                lits.add(t.strip())
    return sorted(lits)


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser()
    ap.add_argument("--binary", default=os.path.join(root, "Mathilda"))
    ap.add_argument("--jobs", type=int, default=1,
                    help="run the corpus in this many processes (round-robin shards); "
                         "the summary lines are then per shard")
    ap.add_argument("--filter", default=None, help="only the literals matching this regex")
    args = ap.parse_args()
    lits = corpus(root)
    if args.filter:
        lits = [l for l in lits if re.search(args.filter, l)]
    paths = []
    for k in range(max(1, args.jobs)):
        shard = lits[k::max(1, args.jobs)]
        with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False) as fh:
            fh.write("corpusStrings = {\n" + ",\n".join(json.dumps(l) for l in shard) + "\n};\n")
            fh.write(DRIVER)
            paths.append(fh.name)
    try:
        procs = [subprocess.Popen([args.binary, "-file", p]) for p in paths]
        return max(pr.wait() for pr in procs)
    finally:
        for p in paths:
            os.unlink(p)


if __name__ == "__main__":
    sys.exit(main())
