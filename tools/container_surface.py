#!/usr/bin/env python3
"""
container_surface.py -- does every head give the same answer, at comparable
cost, whichever container holds the elements?

The per-container audits (check_linkedlist_surface.py, nd_surface_audit.py,
sparse_head_sweep.py) each see one container; none sees Association, and none
compares cost across containers. This one calls every live System` head, in
the call shapes its List form accepts, over six representations of one fixture:

    list     a plain, boxed List (the reference)
    packed   the same List, packed
    ndarray  a visible NDArray
    sparse   a SparseArray with no (or a zero) background
    linked   a LinkedList
    assoc    an Association with those values, under string keys

Findings of the default (semantic) pass:

    CRASH   the process died        HANG    only this container timed out
    UNEVAL  the List call evaluates, this one does not
    DIFF    different answers, every container in them opened to its elements
            (an Association to its values), reals compared to 1e-9
    MSG     a message on one side only

A DIFF is a question, not a verdict: Position on an Association rightly
answers with keys. Pass --timing measures CPU time per call at n and 2n for
the calls that agree, and reports:

    SLOW    more than --ratio times the List call
    QUAD    doubling n multiplies the time by more than 3.3, the List's does not

Every child runs under an RSS cap, since TimeConstrained cannot stop a single
large GMP call.

Usage:
    python3 tools/container_surface.py [--only H1,H2] [-j N] [--out f.tsv]
        [--containers assoc,linked] [--timing --n 20000]
"""
import argparse
import concurrent.futures as cf
import os
import re
import subprocess
import sys
import tempfile
import time

import check_linkedlist_surface as LL

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONTAINERS = ["packed", "ndarray", "sparse", "linked", "assoc"]
RSS_CAP_KB = int(os.environ.get("CS_MEM_CAP_MB", "3000")) * 1024

# List-data plots return a Graphics expression, which compares like any other.
ALLOW = {"ListPlot", "ListLinePlot", "ListLogPlot", "ListLogLogPlot",
         "ListLogLinearPlot", "ListStepPlot", "ListDensityPlot",
         "ListContourPlot", "ListPlot3D", "DiscretePlot", "BarChart",
         "PieChart", "Histogram", "BoxWhiskerChart", "ArrayPlot", "MatrixPlot",
         "DeleteCases", "DeleteDuplicates", "DeleteDuplicatesBy", "Delete",
         "DeleteMissing", "DeleteAdjacentDuplicates"}
# Identity, printing, randomness: no common answer to ask for.
SKIP = {"Head", "ListQ", "AtomQ", "ToString", "Hash", "ByteCount", "SameQ",
        "UnsameQ", "Order", "FullForm", "InputForm", "OutputForm", "TeXForm",
        "MathMLForm", "CForm", "FortranForm", "Short", "Shallow", "TreeForm",
        "StandardForm", "TraditionalForm", "ToBoxes", "MakeBoxes", "Unique",
        "RandomChoice", "RandomSample", "OwnValues", "DownValues", "UpValues",
        "Nothing", "BinarySerialize", "Parenthesize", "LeafCount", "Depth",
        "MemoryInUse", "MaxMemoryUsed", "NDArrayQ", "AssociationQ", "ArrayQ",
        "NumberForm", "ScientificForm", "EngineeringForm", "AccountingForm",
        "PaddedForm", "BaseForm", "MatrixForm", "TableForm", "Precedence",
        "Compress", "ToNDArray", "SparseArray", "NDArray", "Association"}

VECS = [("int", "{3, 1, 2, 2}"), ("real", "{1.5, -2., 3., 0.5}"),
        ("sym", "{a, b, a, c}"), ("str", '{"b", "a", "c", "a"}'),
        ("bool", "{True, False, True, True}")]
NUMERIC = {"int", "real"}
MAT = {"int": "{{2, 1, 0, 0}, {1, 3, 1, 0}, {0, 1, 4, 1}, {0, 0, 1, 5}}",
       "real": "{{2., 1., 0., 0.}, {1., 3., 1., 0.}, {0., 1., 4., 1.}, {0., 0., 1., 5.}}"}
VSHAPES = ["h[x]", "h[x, 2]", "h[2, x]", "h[ff, x]", "h[x, ff]", "h[x, EvenQ]",
           "h[x, x]", "h[{x, x}]", "h[x, 2, 2]", "h[x, {1, 2}]"]
MSHAPES = ["h[m]", "h[m, 2]", "h[ff, m]", "h[m, ff]", "h[m, x]", "h[m, m]",
           "h[m, {2}]"]

PRELUDE = r"""
SetAttributes[R, HoldRest];
keyed[l_] := Association[Table["k" <> IntegerString[i, 10, 7] -> l[[i]], {i, Length[l]}]];
dt[l_] := If[MatchQ[Flatten[l], {__Integer}], "int64", "float64"];
plain[l_] := Developer`FromPackedArray[l];
mk["list", l_] := plain[l];
mk["packed", l_] := ToNDArray[l];
mk["ndarray", l_] := With[{d = dt[l]}, NDArray[l, DataType -> d]];
mk["sparse", l_] := SparseArray[l];
mk["linked", l_] := LinkedList[l];
mk["assoc", l_] := keyed[plain[l]];
op[r_] := Hold[r] //. {a_Association :> With[{v = Values[a]}, v /; True],
   l_LinkedList :> With[{v = Normal[l]}, v /; True],
   s_SparseArray :> With[{v = Normal[s]}, v /; True],
   s_?NDArrayQ :> With[{v = Normal[s]}, v /; True]};
"""
SEM = r"""
R[id_, e_] := Module[{m = False, r},
  r = TimeConstrained[Quiet[Check[e, m = True; $Msg]], 2, $TimedOut];
  If[m, r = TimeConstrained[Quiet[e], 2, $TimedOut]];
  WriteString["stdout", "\n@@", id, "\t", ToString[Head[r]], "\t", If[m, 1, 0], "\t",
    StringTake[ToString[op[Evaluate[r]], InputForm], UpTo[1500]], "\n"]];
"""
TIM = r"""
SetAttributes[T, HoldFirst];
T[e_] := Module[{t, b = 9., k = 0},
  While[k < 2, k++;
    t = TimeConstrained[First[Timing[Quiet[e];]], 1, 9.]; b = Min[b, t]; If[t > 0.1, k = 2]]; b];
"""


def run(mathilda, text, timeout):
    """Run a script under a time limit and an RSS cap; return its stdout."""
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "p.m")
        with open(path, "w") as f:
            f.write(text)
        out = open(os.path.join(d, "out"), "w+", errors="replace")
        p = subprocess.Popen([mathilda, "-file", path], stdout=out,
                             stderr=subprocess.DEVNULL, cwd=d)
        end = time.time() + timeout
        while p.poll() is None:
            time.sleep(0.05)
            if time.time() > end:
                p.kill()
                break
            if int(time.time() * 20) % 10 == 0:
                rss = subprocess.run(["ps", "-o", "rss=", "-p", str(p.pid)],
                                     capture_output=True, text=True).stdout.strip()
                if rss and int(rss) > RSS_CAP_KB:
                    p.kill()
                    break
        p.wait()
        out.seek(0)
        return out.read()


def parse(text):
    res = {}
    for line in text.splitlines():
        if line.startswith("@@"):
            p = line[2:].split("\t", 3)
            if len(p) == 4:
                res[p[0]] = (p[1], p[2] == "1", p[3])
    return res


def script(cs, kind, body, n=None):
    lines = [PRELUDE, body]
    for cid, _h, fx, call in cs:
        if n:
            lines += [big(fx, kind, n), f"t1 = T[{call}];", big(fx, kind, 2 * n),
                      f"t2 = If[t1 > 1, 9., T[{call}]];",
                      f'WriteString["stdout", "\\n@@{cid}\\tT\\t0\\t",'
                      ' ToString[t1, InputForm], "/", ToString[t2, InputForm], "\\n"];']
            continue
        lines.append(f'ClearAll[ff]; x = mk["{kind}", {dict(VECS)[fx]}];'
                     + (f' m = mk["{kind}", {MAT[fx]}];' if fx in MAT else ""))
        lines.append(f'R["{cid}", {call}];')
    return "\n".join(lines) + "\n"


def big(fx, kind, n):
    data = {"int": f"Mod[Range[{n}] 7919, 1009]",
            "real": f"N[Mod[Range[{n}] 7919, 1009]]/7.",
            "sym": f"Table[{{a, b, c, d}}[[Mod[i, 4] + 1]], {{i, {n}}}]",
            "str": f"Table[IntegerString[Mod[7919 i, 1009]], {{i, {n}}}]",
            "bool": f"Table[EvenQ[i], {{i, {n}}}]"}[fx]
    return f'ClearAll[ff]; x = mk["{kind}", {data}];'


def batch(mathilda, cs, kind, body, n=None, per=4.5):
    got = parse(run(mathilda, script(cs, kind, body, n), 20 + per * min(len(cs), 20)))
    missing = [c for c in cs if c[0] not in got]
    if missing and len(cs) > 1:
        # The first missing call is the suspect; the rest just never ran.
        got.update(batch(mathilda, missing[:1], kind, body, n, per))
        if missing[1:]:
            got.update(batch(mathilda, missing[1:], kind, body, n, per))
    elif missing:
        got[missing[0][0]] = ("CRASH", False, "")
    return got


def sweep(mathilda, cs, kind, body, jobs, size=300, n=None, per=4.5):
    res, parts = {}, [cs[i:i + size] for i in range(0, len(cs), size)]
    with cf.ThreadPoolExecutor(jobs) as ex:
        for got in ex.map(lambda p: batch(mathilda, p, kind, body, n, per), parts):
            res.update(got)
    return res


def heads(mathilda):
    out = run(mathilda, 'Scan[WriteString["stdout", #, "\\n"] &, Names["System`*"]]', 60)
    return sorted(h for h in set(out.split()) if re.fullmatch(r"[A-Z][A-Za-z0-9]*", h)
                  and h not in SKIP and (h in ALLOW or not LL.DENY_RE.search(h)))


def calls(hs, extra):
    out = []
    for h in hs:
        for fx, _ in VECS:
            for k, s in enumerate(VSHAPES):
                out.append((f"{h}#v{k}#{fx}", h, fx, s.replace("h[", h + "[", 1)))
            if fx in MAT:
                for k, s in enumerate(MSHAPES):
                    out.append((f"{h}#m{k}#{fx}", h, fx, s.replace("h[", h + "[", 1)))
    for k, c in enumerate(LL.EXTRA):
        if re.search(r"\bnn?\b", c):
            continue
        h = re.match(r"[A-Za-z]+", c).group(0)
        if extra or h in hs:
            out += [(f"{h}#x{k}#{fx}", h, fx, c) for fx, _ in VECS[:3]]
    return out


NUM = re.compile(r"(?<![A-Za-z_$\d])\d+\.?\d*(?:\*\^-?\d+|e-?\d+)?")


def same(a, b):
    """Textual equality, reals to 1e-9; 2 and 2. are the same number here."""
    if a == b:
        return True
    a, b = a.replace(" ", ""), b.replace(" ", "")
    if NUM.sub("#", a) != NUM.sub("#", b):
        return False
    for u, v in zip(NUM.findall(a), NUM.findall(b)):
        u, v = (float(t.replace("*^", "e")) for t in (u, v))
        if abs(u - v) > 1e-9 * max(1.0, abs(u), abs(v)):
            return False
    return True


def evaluated(r, h):
    return r is not None and r[0] not in (h, "CRASH", "$TimedOut", "$Aborted") \
        and r[2] != "" and not r[2].startswith("Hold[" + h + "[")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mathilda", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--only", default="")
    ap.add_argument("--containers", default=",".join(CONTAINERS))
    ap.add_argument("--shard", default="0/1", help="i/k: every k-th head from i")
    ap.add_argument("-j", type=int, default=3)
    ap.add_argument("--out", default="container_surface.tsv")
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--n", type=int, default=4000)
    ap.add_argument("--ratio", type=float, default=5.0)
    a = ap.parse_args()
    mathilda = os.path.abspath(a.mathilda)
    hs = a.only.split(",") if a.only else heads(mathilda)
    i, k = map(int, a.shard.split("/"))
    hs = hs[i::k]
    kinds = a.containers.split(",")
    cs = calls(hs, not a.only)
    print(f"{len(hs)} heads, {len(cs)} calls", file=sys.stderr, flush=True)
    ref = sweep(mathilda, cs, "list", SEM, a.j)
    live = [c for c in cs if evaluated(ref.get(c[0]), c[1])]
    # Sin[{3, 1}, 2] only threads: an arity the head does not take. A numeric
    # answer still holding the head is no answer, and then neither is the
    # symbolic call of that shape.
    def inert(c):
        return c[1] + "[" in ref[c[0]][2]
    real = {(c[1], c[3]) for c in live if c[2] in NUMERIC and not inert(c)}
    live = [c for c in live if not inert(c) or
            (c[2] not in NUMERIC and (c[1], c[3]) in real)]
    print(f"{len(live)} calls evaluate on a List", file=sys.stderr, flush=True)
    rows, agree = [], {k: [] for k in kinds}
    for k in kinds:
        use = [c for c in live if k not in ("packed", "ndarray") or c[2] in NUMERIC]
        got = sweep(mathilda, use, k, SEM, a.j)
        for c in use:
            r, g = ref[c[0]], got.get(c[0], ("CRASH", False, ""))
            kind = ("CRASH" if g[0] == "CRASH" else "HANG" if g[0] == "$TimedOut"
                    else "DIFF" if not same(r[2], g[2]) and evaluated(g, c[1])
                    else "UNEVAL" if not same(r[2], g[2])
                    else "MSG" if r[1] != g[1] else None)
            if kind:
                rows.append((k, kind, c[1], c[3], c[2], r[2][:400], g[2][:400]))
            else:
                agree[k].append(c)
        print(f"{k}: {len(use)} calls, {len(use) - len(agree[k])} findings",
              file=sys.stderr, flush=True)
    if a.timing:
        # One fixture per call shape is enough to see a cost.
        def pick(cs):
            seen = {}
            for c in cs:
                if "#m" not in c[0]:
                    seen.setdefault((c[1], c[3], c[2] in NUMERIC), c)
            return list(seen.values())
        t = {k: sweep(mathilda, pick(live) if k == "list" else pick(agree[k]),
                      k, TIM, a.j, size=25, n=a.n, per=4)
             for k in ["list"] + kinds}

        def sec(k, cid):
            v = t[k].get(cid, ("CRASH", False, ""))
            return [float(u.replace("*^", "e")) for u in v[2].split("/")] \
                if v[0] == "T" else [9.0, 9.0]
        for k in kinds:
            for c in agree[k]:
                if c[0] not in t[k] or c[0] not in t["list"]:
                    continue
                (l1, l2), (s1, s2) = sec("list", c[0]), sec(k, c[0])
                note = f"{l1:.4f}/{l2:.4f}", f"{s1:.4f}/{s2:.4f}"
                if s2 > 0.02 and s2 > 3.3 * s1 and l2 < 3.3 * max(l1, 1e-3):
                    rows.append((k, "QUAD", c[1], c[3], c[2]) + note)
                elif s2 > 0.01 and s2 > a.ratio * max(l2, 1e-3):
                    rows.append((k, "SLOW", c[1], c[3], c[2]) + note)
    with open(a.out, "w") as f:
        f.write("container\tkind\thead\tcall\tfixture\tlist\tgot\n")
        for r in sorted(rows):
            f.write("\t".join(r) + "\n")
    count = {}
    for r in rows:
        count.setdefault((r[0], r[1]), set()).add(r[2])
    for k in sorted(count):
        print(f"{k[0]:8} {k[1]:7} {len(count[k]):4} heads")
    return 0


if __name__ == "__main__":
    sys.exit(main())
