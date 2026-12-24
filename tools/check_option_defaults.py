#!/usr/bin/env python3
"""
check_option_defaults.py -- does every builtin accept its own registered option
defaults?

THE INVARIANT. `Options[f]` is a promise: each rule in it names a value that
`f` reads as "the default". So for every option `opt -> v` in `Options[f]`,

    (a)  f[args]                          no options
    (b)  f[args, opt -> v]                the default, spelled out
    (b') f[args, opt :> v]                the same, as a RuleDelayed
    (c)  SetOptions[f, opt -> v]; f[args] the default, stored
    (c') SetOptions[f, opt :> v]; f[args] the same, stored as a RuleDelayed

must give the same result and the same messages. In the reference this holds by
construction (a builtin reads OptionValue, which falls back to Options[f]);
here each builtin parses its own call in C, and nothing tied that parser to the
table. So the table drifted: `Modulus -> 0` was in Options[PolynomialGCD] and
PolynomialGCD[p, q, Modulus -> 0] declined; `SameTest -> Automatic` was in
Options[FixedPoint] and FixedPoint[f, x, SameTest -> Automatic] called
`Automatic[a, b]`; ND's AccuracyGoal / PrecisionGoal were listed and rejected.

WHY IT MATTERS MORE SINCE v0.7377. SetOptions on a builtin is honoured by central
dispatch (src/eval.c, options_inject_call): a call that does not name a stored,
modified option gets it appended. So every value a user can legitimately store
-- the reference default first of all -- reaches the builtin's own parser on
every call, and a parser that rejects it breaks the function wholesale.

WHAT IT DOES. One fresh ./Mathilda process per head (so SetOptions state, a
crash or a runaway allocation is confined to that head), under an RSS watchdog
that kills a process above MAX_RSS_MB (`ulimit -v` is refused on macOS). In it,
the head's sample call (SAMPLES below, a held expression with the placeholder
`$$opt` where options go) is warmed up once -- lazy .m installs and first-call
messages must not count against form (a) -- then each form is run under
TimeConstrained with a fixed SeedRandom, and its InputForm and the messages it
fired ($MessageList, reset per call) are printed. `Options[f]` is read AFTER the
warm-up, so options a lazy package installs are seen. The forms are built from
the Options[f] expressions themselves (no textual round trip), and SetOptions is
undone after each (c) by restoring the saved list, which is checked. Note what
(c) can and cannot see: central dispatch appends a stored option only when it
differs from the registered one, so (c) with the identical rule is a no-op unless
SetOptions itself rejects or rewrites the value; (c') stores a rule that differs
(:> for ->), so it drives the appended-option path for real.

WHAT IT REPORTS. Per (head, option, form): MISMATCH (result or messages differ
from (a)). A mismatch is a bug until shown otherwise; a deliberate one goes in
EXEMPT with a one-line reason. BASELINE is the ratchet: known mismatches not yet
fixed (empty -- assert-empty), so a new one fails and a fixed BASELINE entry
must be deleted. Heads with a non-empty Options[f] and no sample are listed as
SKIPPED (not a failure: add a sample to cover one); SKIP records the heads that
cannot have a sample, with the reason.

WHAT IT DOES NOT CHECK. Whether the default is the RIGHT default (that is a
comparison with the reference's Options[f], recorded where it was made, in the
option tables of src/options_builtin.c), nor whether a NON-default value is
honoured. Only that the table and the parser agree on what the default means.

Usage:
    python3 tools/check_option_defaults.py              # audit (exit 1 on a finding)
    python3 tools/check_option_defaults.py --verbose    # every form's verdict
    python3 tools/check_option_defaults.py Head1 Head2  # just these heads
    make check-option-defaults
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
CALL_TIMEOUT = float(os.environ.get("OPTDEF_CALL_TIMEOUT", "20"))   # per call, s
PROC_TIMEOUT = float(os.environ.get("OPTDEF_PROC_TIMEOUT", "600"))  # per head, s
MAX_RSS_MB = int(os.environ.get("OPTDEF_MAX_RSS_MB", "4096"))
JOBS = int(os.environ.get("OPTDEF_JOBS", str(min(8, os.cpu_count() or 4))))

# ---------------------------------------------------------------------------
# Sample calls: one small, fast, deterministic call per head. Written as the
# body of a Hold[]; `$$opt` marks where the option goes (it is replaced by the
# rule, or by Sequence[] for form (a)). Without a marker the option is the last
# argument of the outermost call. Seeded with SeedRandom[1] before each form. A
# list of samples is run one process each: a second call reaches a branch the
# first does not (an infinite limit point, a system, a parameter), and each
# branch has its own option parser to agree with the table.
# ---------------------------------------------------------------------------
SAMPLES = {
    # --- algebra: polynomials and rational functions ---
    "AlgebraicNumberNorm": "AlgebraicNumberNorm[AlgebraicNumber[Sqrt[2], {1, 3}]]",
    "AlgebraicNumberTrace": "AlgebraicNumberTrace[AlgebraicNumber[Sqrt[2], {1, 3}]]",
    "Apart": ["Apart[(x + 2)/(x^2 - 1), x]", "Apart[1/(x^2 - 2), x]"],
    "Cancel": "Cancel[(x^2 - 1)/(x - 1)]",
    "Together": ["Together[1/x + 1/(x + 1)]", "Together[a/(x - a) + 1/(x + Sqrt[2])]"],
    "Expand": "Expand[(x + 1)^3]",
    "ExpandAll": "ExpandAll[f[(x + 1)^2]]",
    "Factor": ["Factor[x^4 - 1]", "Factor[x^2 y - y^3]"],
    "FactorList": "FactorList[x^4 - 1]",
    "FactorSquareFree": "FactorSquareFree[x^3 - x^2]",
    "FactorSquareFreeList": "FactorSquareFreeList[x^3 - x^2]",
    "PolynomialGCD": ["PolynomialGCD[x^2 - 1, x^2 + 2 x + 1]", "PolynomialGCD[x^2 y - y, x y + y, x^3 - x]"],
    "PolynomialLCM": "PolynomialLCM[x^2 - 1, x + 1]",
    "PolynomialQuotient": "PolynomialQuotient[x^3 + 2, x - 1, x]",
    "PolynomialRemainder": "PolynomialRemainder[x^3 + 2, x - 1, x]",
    "PolynomialQuotientRemainder": "PolynomialQuotientRemainder[x^3 + 2, x - 1, x]",
    "PolynomialExtendedGCD": "PolynomialExtendedGCD[x^2 - 1, x^2 + 3 x + 2, x]",
    "PolynomialReduce": "PolynomialReduce[x^2 y + y^2, {x - y, y^2 - 1}, {x, y}]",
    "Resultant": ["Resultant[x^2 - 2, x^3 - 3, x]", "Resultant[x^2 - a, x - b, x]"],
    "GroebnerBasis": "GroebnerBasis[{x^2 - y, x y - 1}, {x, y}]",
    "InterpolatingPolynomial": "InterpolatingPolynomial[{1, 4, 9, 16}, x]",
    "IrreduciblePolynomialQ": "IrreduciblePolynomialQ[x^2 + 1]",
    "SquareFreeQ": "SquareFreeQ[x^2 - 1]",
    "MinimalPolynomial": ["MinimalPolynomial[Sqrt[2] + Sqrt[3], x]", "MinimalPolynomial[2^(1/3)]"],
    "RootReduce": "RootReduce[Sqrt[2] + Sqrt[8]]",
    "RootApproximant": "RootApproximant[1.4142135623730951]",
    "PowerExpand": "PowerExpand[Sqrt[x^2 y^4]]",
    "Simplify": ["Simplify[Sin[x]^2 + Cos[x]^2 + x]", "Simplify[Sqrt[x^2]]"],
    "FullSimplify": "FullSimplify[Sin[x]^2 + Cos[x]^2 + x]",
    "Refine": "Refine[Sqrt[x^2], x > 0]",
    "PossibleZeroQ": "PossibleZeroQ[Sin[x]^2 + Cos[x]^2 - 1]",
    "Eliminate": "Eliminate[{x == y + 1, y == 2 z}, y]",
    "Solve": ["Solve[x^2 - 3 x + 2 == 0, x]", "Solve[{x + y == 3, x - y == 1}, {x, y}]", "Solve[a x^2 + b == 0, x]"],
    "Reduce": ["Reduce[x^2 == 1, x]", "Reduce[x^2 < 1, x, Reals]"],
    "Minimize": "Minimize[(x - 1)^2 + 3, x]",
    "Maximize": "Maximize[3 - (x - 1)^2, x]",
    # --- calculus ---
    "D": "D[x^2 y, x]",
    "Dt": "Dt[x^2 y, x]",
    "Integrate": ["Integrate[x Sin[x], x]", "Integrate[Exp[-x^2], {x, 0, Infinity}]"],
    "Limit": ["Limit[Sin[x]/x, x -> 0]", "Limit[(1 + a/n)^n, n -> Infinity]"],
    "Series": ["Series[Exp[x], {x, 0, 3}]", "Series[Sqrt[x^2], {x, 0, 2}]"],
    "Sum": "Sum[k^2, {k, 1, n}]",
    "Product": "Product[k, {k, 1, n}]",
    "DSolve": "DSolve[y'[x] == y[x], y[x], x]",
    # --- numerics ---
    "NIntegrate": ["NIntegrate[x^2, {x, 0, 1}]", "NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}]"],
    "NSum": ["NSum[1/n^2, {n, 1, Infinity}]", "NSum[(-1)^n/n, {n, 1, Infinity}]"],
    "NProduct": "NProduct[1 + 1/n^2, {n, 1, Infinity}]",
    "NLimit": ["NLimit[Sin[x]/x, x -> 0]", "NLimit[(1 + 1/n)^n, n -> Infinity]"],
    "ND": ["ND[Sin[x], x, 1]", "ND[Exp[x], {x, 2}, 0]"],
    "NResidue": "NResidue[1/x, {x, 0}]",
    "NSeries": "NSeries[Exp[x], {x, 0, 3}]",
    "NRoots": ["NRoots[x^2 - 2 == 0, x]", "NRoots[x^5 - x - 1 == 0, x]"],
    "NSolve": ["NSolve[x^2 == 2, x]", "NSolve[{x^2 + y^2 == 1, x == y}, {x, y}]"],
    "FindRoot": ["FindRoot[x^2 - 2, {x, 1}]", "FindRoot[{x + y == 3, x - y == 1}, {{x, 0}, {y, 0}}]"],
    "FindMinimum": "FindMinimum[(x - 1)^2 + 3, {x, 0}]",
    "FindMaximum": "FindMaximum[3 - (x - 1)^2, {x, 0}]",
    "NMinimize": "NMinimize[{(x - 1)^2, -2 <= x <= 2}, x]",
    "NMaximize": "NMaximize[{-(x - 1)^2, -2 <= x <= 2}, x]",
    "Fit": "Fit[{{1, 2.}, {2, 4.1}, {3, 5.9}}, {1, x}, x]",
    "FindFit": "FindFit[{{1, 2.}, {2, 4.1}, {3, 5.9}}, a x + b, {a, b}, x]",
    "NDSolve": "(y /. First[NDSolve[{y'[x] == y[x], y[0] == 1}, y, {x, 0, 1}, $$opt]])[1.]",
    "NDSolveValue": "NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1.], {x, 0, 1}]",
    "NDEigenvalues": "Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, "
                     "u[x, y], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 2, $$opt], 0.01]",
    "NDEigensystem": "Round[First[NDEigensystem[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, "
                     "u[x, y], Element[{x, y}, Rectangle[{0, 0}, {Pi, Pi}]], 2, $$opt]], 0.01]",
    "FunctionInterpolation": "FunctionInterpolation[Sin[x], {x, 0, 1}, $$opt][0.5]",
    "Interpolation": "Interpolation[{1, 4, 9, 16, 25}, $$opt][2.5]",
    "ListInterpolation": "ListInterpolation[{1, 4, 9, 16, 25}, $$opt][2.5]",
    "ListGradient": "ListGradient[{1, 4, 9, 16, 25}]",
    "Fourier": "Fourier[{1, 2, 3, 4}]",
    "InverseFourier": "InverseFourier[{1, 2, 3, 4}]",
    "WaveletPhi": "WaveletPhi[DaubechiesWavelet[2], 0.5]",
    "LerchPhi": "LerchPhi[0.5, 2, 1]",
    "Zeta": "Zeta[2]",
    "Compile": "Compile[{x}, x^2 + 1, $$opt][3.]",
    "NDArray": "Normal[NDArray[{1, 2, 3}, $$opt]]",
    "ToNDArray": "Normal[ToNDArray[{1, 2, 3}, $$opt]]",
    # --- linear algebra ---
    "Det": ["Det[{{1, 2}, {3, 4}}]", "Det[{{a, b}, {c, d}}]"],
    "Permanent": "Permanent[{{1, 2}, {3, 4}}]",
    "LinearSolve": ["LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]", "LinearSolve[{{1., 2.}, {3., 4.}}, {5., 6.}]", "LinearSolve[{{a, 1}, {1, a}}, {1, 0}]"],
    "RowReduce": ["RowReduce[{{1, 2, 3}, {4, 5, 6}}]", "RowReduce[{{1., 2.}, {3., 4.}}]"],
    "NullSpace": "NullSpace[{{1, 2}, {2, 4}}]",
    "MatrixRank": "MatrixRank[{{1, 2}, {2, 4}}]",
    "LeastSquares": "LeastSquares[{{1, 0}, {0, 1}, {1, 1}}, {1, 2, 3}]",
    "PseudoInverse": "PseudoInverse[{{1, 2}, {3, 4}}]",
    "Orthogonalize": "Orthogonalize[{{1, 0}, {1, 1}}]",
    "Eigenvalues": ["Eigenvalues[{{2, 1}, {1, 2}}]", "Eigenvalues[{{1., 2.}, {3., 4.}}]"],
    "Eigenvectors": "Eigenvectors[{{2, 1}, {1, 2}}]",
    "Eigensystem": "Eigensystem[{{2, 1}, {1, 2}}]",
    "SingularValueList": "SingularValueList[{{3, 0}, {0, 4}}]",
    "SingularValueDecomposition": "SingularValueDecomposition[{{1., 2.}, {3., 4.}}]",
    "QRDecomposition": "QRDecomposition[{{1., 2.}, {3., 4.}}]",
    "SchurDecomposition": "SchurDecomposition[{{1., 2.}, {3., 4.}}]",
    "HessenbergDecomposition": ["HessenbergDecomposition[{{1., 2., 3.}, {4., 5., 6.}, {7., 8., 10.}}]", "HessenbergDecomposition[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}, 30]]"],
    "CholeskyDecomposition": "CholeskyDecomposition[{{2, 1}, {1, 2}}]",
    "HilbertMatrix": "HilbertMatrix[3]",
    "UnitVector": "UnitVector[3, 2]",
    "DiagonalMatrixQ": "DiagonalMatrixQ[{{1, 0}, {0, 2}}]",
    "LowerTriangularMatrixQ": "LowerTriangularMatrixQ[{{1, 0}, {2, 3}}]",
    "UpperTriangularMatrixQ": "UpperTriangularMatrixQ[{{1, 2}, {0, 3}}]",
    # --- number theory ---
    "Divisors": "Divisors[12]",
    "DivisorSigma": "DivisorSigma[1, 12]",
    "FactorInteger": "FactorInteger[360]",
    "PrimeNu": "PrimeNu[360]",
    "PrimeOmega": "PrimeOmega[360]",
    "PrimePi": "PrimePi[1000]",
    "PrimePowerQ": "PrimePowerQ[8]",
    "PrimeQ": "PrimeQ[97]",
    # --- lists, patterns, structure ---
    "Apply": "Apply[f, {1, 2}]",
    "Map": "Map[f, {1, 2}]",
    "MapAll": "MapAll[f, {1, {2}}]",
    "MapIndexed": "MapIndexed[f, {a, b}]",
    "Scan": "Reap[Scan[Sow, {1, 2}, $$opt]]",
    "Cases": "Cases[{1, a, 2}, _Integer]",
    "Count": "Count[{1, a, 2}, _Integer]",
    "DeleteCases": "DeleteCases[{1, a, 2}, _Integer]",
    "MemberQ": "MemberQ[{1, 2}, 2]",
    "FreeQ": "FreeQ[f[x], x]",
    "Position": "Position[{a, b, a}, a]",
    "FirstPosition": "FirstPosition[{a, b, c}, b]",
    "Level": "Level[{{a}, b}, {2}]",
    "Depth": "Depth[{1, {2, {3}}}]",
    "LeafCount": "LeafCount[f[x, y]]",
    "Replace": "Replace[x, x -> 1]",
    "ReplaceRepeated": "ReplaceRepeated[f[f[x]], f[a_] :> a]",
    "Complement": "Complement[{1, 2, 3}, {2}]",
    "IntersectingQ": "IntersectingQ[{1, 2}, {2, 3}]",
    "FixedPoint": ["FixedPoint[Floor[#/2] &, 100]", "FixedPoint[(# + 2/#)/2 &, 1.]"],
    "FixedPointList": "FixedPointList[Floor[#/2] &, 100]",
    "ArrayPad": "ArrayPad[{1, 2, 3}, 1]",
    "JoinAcross": "JoinAcross[{<|\"a\" -> 1, \"b\" -> 2|>}, {<|\"a\" -> 1, \"c\" -> 3|>}, \"a\"]",
    "FindClusters": "FindClusters[{1, 2, 10, 11}]",
    "CheckAbort": "CheckAbort[1 + 1, failed]",
    # --- strings ---
    "StringCases": "StringCases[\"abcab\", \"ab\"]",
    "StringContainsQ": "StringContainsQ[\"abc\", \"b\"]",
    "StringCount": "StringCount[\"abab\", \"ab\"]",
    "StringDelete": "StringDelete[\"abc\", \"b\"]",
    "StringEndsQ": "StringEndsQ[\"abc\", \"c\"]",
    "StringFreeQ": "StringFreeQ[\"abc\", \"z\"]",
    "StringMatchQ": "StringMatchQ[\"abc\", \"a*\"]",
    "StringPosition": "StringPosition[\"abab\", \"ab\"]",
    "StringReplace": "StringReplace[\"abc\", \"b\" -> \"x\"]",
    "StringReplaceList": "StringReplaceList[\"abab\", \"a\" -> \"x\"]",
    "StringSplit": "StringSplit[\"a b c\"]",
    "StringStartsQ": "StringStartsQ[\"abc\", \"a\"]",
    "StringTrim": "StringTrim[\"  a  \"]",
    "NumberForm": "ToString[NumberForm[3.14159, 3, $$opt]]",
    # --- files and streams (no side effects) ---
    "FileNameJoin": "FileNameJoin[{\"a\", \"b\"}]",
    "FileNameSplit": "FileNameSplit[\"a/b/c\"]",
    "FileNames": "FileNames[\"*.no-such-extension-zz\"]",
    "Read": "Read[StringToStream[\"123 456\"], Number]",
    "ReadList": "ReadList[StringToStream[\"1 2 3\"], Number]",
    # --- random (seeded) and images ---
    "RandomReal": "RandomReal[]",
    "RandomComplex": "RandomComplex[]",
    "RandomGraph": "EdgeCount[RandomGraph[{5, 4}, $$opt]]",
    "RandomImage": "ImageDimensions[RandomImage[1, {4, 4}, $$opt]]",
    "CornerFilter": "ImageData[CornerFilter[Image[{{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}], $$opt]]",
    "ImageCorners": "ImageCorners[Image[Table[If[2 <= i <= 6 && 2 <= j <= 6, 1., 0.], {i, 8}, {j, 8}]], $$opt]",
}

# Heads with a non-empty Options[] that cannot have a sample call here. Each
# entry is a reason. (A head with no sample and no SKIP entry is still listed as
# SKIPPED in the report; this table only says why it stays that way.)
SKIP = {
    "Plot": "graphics: renders",
    "ContourPlot3D": "graphics: renders",
    "RegionPlot3D": "graphics: renders",
    "Plot3D": "graphics: renders",
    "DiscretePlot": "graphics: renders",
    "RegionPlot": "graphics: renders",
    "ListPlot": "graphics: renders",
    "ParametricPlot": "graphics: renders",
    "ParametricPlot3D": "graphics: renders",
    "RevolutionPlot3D": "graphics: renders",
    "SphericalPlot3D": "graphics: renders",
    "PolarPlot": "graphics: renders",
    "ContourPlot": "graphics: renders",
    "DensityPlot": "graphics: renders",
    "ComplexPlot": "graphics: renders",
    "ComplexPlot3D": "graphics: renders",
    "Graphics": "graphics: the head is inert, its options are read by the renderer",
    "Graphics3D": "graphics: the head is inert, its options are read by the renderer",
    "Dialog": "interactive: opens a subsession reading stdin",
    "Certify": "needs a Lean toolchain",
    "Conjecture": "needs a Lean toolchain",
    "Refute": "needs a Lean toolchain",
    "LeanVerify": "needs a Lean toolchain",
}

# Deliberate mismatches, keyed (head, option) or (head, option, form), each with
# a one-line reason. form is one of FORMS: "rule", "delayed", "setoptions",
# "setdelayed".
EXEMPT = {
}

# Known mismatches not yet fixed: (head, option, form). Empty -- assert-empty.
BASELINE = set()

FORMS = ("rule", "delayed", "setoptions", "setdelayed")

# ---------------------------------------------------------------------------
# The per-head driver (Mathilda source). One process per head.
# ---------------------------------------------------------------------------
MAX_OPTS = 48   # the most options one sampled head registers (NumberForm: 12)

# Each call is its own top-level statement: General::stop counts per statement,
# so a message repeated across forms would otherwise turn into ::stop. The
# result is captured in HoldComplete so that printing an unevaluated call does
# not evaluate it (and fire its messages) a second time.
DRIVER_HEAD = r'''
$$tc = %(tc)s;
$$run[held_, tag_] := Module[{r, m},
    SeedRandom[1]; $MessageList = {};
    r = HoldComplete @@ {TimeConstrained[ReleaseHold[held], $$tc, $$TIMEDOUT]};
    m = $MessageList;
    Print["@@R\t", tag, "\t", ToString[r, InputForm], "\t", ToString[m, InputForm]]];
$$held = Hold[%(sample)s];
$$plain = $$held /. HoldPattern[$$opt] -> Sequence[];
SeedRandom[1]; Quiet[TimeConstrained[ReleaseHold[$$plain], $$tc, Null]];
$$saved = Options[%(head)s];
Print["@@O\t", ToString[Length[$$saved]]];
$$run[$$plain, "a"];
'''

DRIVER_OPT = r'''
If[%(i)d <= Length[$$saved], Print["@@K\t%(i)d\t", ToString[$$saved[[%(i)d]], InputForm]]];
If[%(i)d <= Length[$$saved], $$run[$$held /. HoldPattern[$$opt] -> $$saved[[%(i)d]], "rule"]];
If[%(i)d <= Length[$$saved], $$run[$$held /. HoldPattern[$$opt] -> (RuleDelayed @@ $$saved[[%(i)d]]), "delayed"]];
If[%(i)d <= Length[$$saved], $MessageList = {}; SetOptions[%(head)s, $$saved[[%(i)d]]];
   If[$MessageList =!= {}, Print["@@SOMSG\t", ToString[$MessageList, InputForm]]]];
If[%(i)d <= Length[$$saved], $$run[$$plain, "setoptions"]];
If[%(i)d <= Length[$$saved], SetOptions[%(head)s, $$saved];
   If[Options[%(head)s] =!= $$saved, Print["@@RESTORE\t", ToString[Options[%(head)s], InputForm]]]];
If[%(i)d <= Length[$$saved], $MessageList = {}; SetOptions[%(head)s, RuleDelayed @@ $$saved[[%(i)d]]];
   If[$MessageList =!= {}, Print["@@SOMSG\t", ToString[$MessageList, InputForm]]]];
If[%(i)d <= Length[$$saved], $$run[$$plain, "setdelayed"]];
If[%(i)d <= Length[$$saved], SetOptions[%(head)s, $$saved];
   If[Options[%(head)s] =!= $$saved, Print["@@RESTORE\t", ToString[Options[%(head)s], InputForm]]]];
'''


def driver(head, sample):
    p = {"tc": CALL_TIMEOUT, "head": head, "sample": with_marker(sample)}
    return (DRIVER_HEAD % p + "".join(DRIVER_OPT % dict(p, i=i) for i in range(1, MAX_OPTS + 1))
            + 'Print["@@END"];\n')


ENUMERATE = r'''
Do[With[{s = ToExpression[$$n, InputForm, HoldComplete]},
     $$o = Quiet[Options @@ s];
     If[ListQ[$$o] && Length[$$o] > 0 &&
        Context @@ s =!= "Global`" && !StringContainsQ[Context @@ s, "Private`"],
        Print["@@H\t", $$n]]],
   {$$n, Names["*`*"]}];
'''


def with_marker(sample):
    """The held body with `$$opt` where the option goes: as given, or appended
    as the last argument of the outermost call."""
    if "$$opt" in sample:
        return sample
    i = sample.rstrip().rfind("]")
    sep = "" if sample[:i].rstrip().endswith("[") else ", "
    return sample[:i] + sep + "$$opt" + sample[i:]


def run_watched(args, timeout):
    """Run args; kill it on timeout or when its RSS passes MAX_RSS_MB.
    Returns (stdout, stderr, status) where status is "ok", "timeout",
    "memory" or "exit <n>"."""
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
    """Module-local serials (x$123) differ between otherwise equal calls."""
    return NORM.sub("$n", s)


def unhold(s):
    return s[len("HoldComplete["):-1] if s.startswith("HoldComplete[") and s.endswith("]") else s


def samples_of(head):
    v = SAMPLES[head]
    return v if isinstance(v, (list, tuple)) else [v]


def audit_head(job):
    head, sample = job
    out, err, status = mathilda_file(driver(head, sample), PROC_TIMEOUT)
    rec = {"head": head, "sample": sample, "status": status, "options": [],
           "findings": [], "notes": []}
    base = None
    cur = None
    for line in out.splitlines():
        parts = line.split("\t")
        if parts[0] == "@@K":
            cur = parts[2]
            rec["options"].append(cur)
        elif parts[0] == "@@R" and len(parts) >= 4:
            tag, res, msgs = parts[1], norm(unhold(parts[2])), parts[3]
            if tag == "a":
                base = (res, msgs)
                if "$$TIMEDOUT" in res:
                    rec["notes"].append("form (a) timed out: sample too slow")
            elif base is not None and cur is not None:
                if (res, msgs) != base:
                    rec["findings"].append((cur, tag, base, (res, msgs)))
        elif parts[0] == "@@SOMSG":
            rec["findings"].append((cur, "setoptions", ("SetOptions", "{}"),
                                    ("SetOptions", parts[1])))
        elif parts[0] == "@@RESTORE":
            rec["notes"].append(f"SetOptions restore failed after {cur}: {parts[1]}")
    if "@@END" not in out:
        tail = (err.strip().splitlines() or [""])[-1][:200]
        rec["notes"].append(f"process did not finish ({status}) {tail}")
    return rec


def opt_name(rule_text):
    m = re.match(r'\s*("?[^\s:-]+"?)\s*(->|:>)', rule_text)
    return m.group(1).split("`")[-1] if m else rule_text


def is_exempt(head, opt, form):
    return (head, opt, form) in EXEMPT or (head, opt) in EXEMPT


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("heads", nargs="*", help="audit only these heads")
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
    heads = a.heads or sorted(SAMPLES)
    jobs = [(h, smp) for h in heads if h in SAMPLES for smp in samples_of(h)]
    skipped = [h for h in with_opts if h not in SAMPLES]

    lock = threading.Lock()
    done = [0]

    def work(job):
        r = audit_head(job)
        with lock:
            done[0] += 1
            if a.verbose:
                print(f"[{done[0]}/{len(jobs)}] {job[0]}: {len(r['options'])} options, "
                      f"{len(r['findings'])} mismatches", flush=True)
        return r

    with ThreadPoolExecutor(JOBS) as ex:
        recs = list(ex.map(work, jobs))

    new, exempted, seen = [], [], set()
    for r in recs:
        for (rule, form, base, got) in r["findings"]:
            opt = opt_name(rule)
            key = (r["head"], opt, form)
            seen.add(key)
            if is_exempt(*key):
                exempted.append(key)
            elif key not in BASELINE:
                new.append((r, rule, form, base, got))
    stale = sorted(k for k in BASELINE if k not in seen and (not a.heads or k[0] in a.heads))
    no_opts = sorted({r["head"] for r in recs if not r["options"] and not r["notes"]})
    notes = [(r["head"], n) for r in recs for n in r["notes"]]

    nopt = sum(len(r["options"]) for r in recs)
    print(f"option-defaults audit: {len({r['head'] for r in recs})} heads sampled "
          f"({len(recs)} sample calls), {nopt} options, "
          f"{len(FORMS) * nopt} forms; {len(with_opts)} heads have Options[]")
    print(f"EXEMPT={len(EXEMPT)}  BASELINE={len(BASELINE)}  exempted findings={len(exempted)}")
    unexplained = [h for h in skipped if h not in SKIP]
    if skipped:
        print(f"\nSKIPPED (Options[] but no sample): {len(skipped)}")
        for h in skipped:
            print(f"  {h:28s} {SKIP.get(h, 'no sample yet -- add one to SAMPLES')}")
    if no_opts and not a.heads:
        print(f"\nnote: sampled heads with an empty Options[] (stale SAMPLES entries?): "
              f"{', '.join(no_opts)}")
    for h, n in notes:
        print(f"note: {h}: {n}")

    failed = False
    if new:
        failed = True
        print("\noption-defaults audit FAILED -- a registered default the builtin does "
              "not read as its default:\n", file=sys.stderr)
        for r, rule, form, base, got in new:
            print(f"  {r['head']}  [{rule}]  form={form}\n"
                  f"    sample     : {r['sample']}\n"
                  f"    no options : {base[0][:160]}   messages {base[1][:120]}\n"
                  f"    with       : {got[0][:160]}   messages {got[1][:120]}\n",
                  file=sys.stderr)
    if stale:
        failed = True
        print("\noption-defaults audit FAILED -- BASELINE entries now pass; delete them:",
              file=sys.stderr)
        for k in stale:
            print(f"  {k}", file=sys.stderr)
    if any("did not finish" in n for _, n in notes):
        failed = True
        print("\noption-defaults audit FAILED -- a head's process did not finish "
              "(crash, timeout or memory cap); see the notes above.", file=sys.stderr)
    if not failed:
        print("\nOK: every sampled head reads its registered option defaults as its "
              "defaults (BASELINE empty)." if not BASELINE else
              f"\nOK: no new mismatches; {len(BASELINE)} on the BASELINE.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
