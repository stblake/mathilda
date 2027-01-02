/* Tests for interval arithmetic — Interval[{min, max}] and its union form.
 *
 * Covers canonicalization (ordering, merging, disjoint unions), the arithmetic
 * kernels threaded through Plus/Times/Power/Divide/Subtract, elementary-function
 * threading with critical-point range analysis (Sin/Cos/Tan/Exp/Log/Sqrt),
 * Min/Max endpoint extraction, and interval-vs-scalar comparisons.
 *
 * Results are compared on the printed form (interval endpoints are exact where
 * the inputs are exact), matching the Wolfram Language reference outputs.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

/* Assert that `input` evaluates to exactly `expected` (printed form). */
static bool check(const char* input, const char* expected) {
    char* s = eval_str(input);
    bool ok = (strcmp(s, expected) == 0);
    if (!ok) fprintf(stderr, "  FAIL: %s  =>  %s   (expected %s)\n", input, s, expected);
    free(s);
    return ok;
}

int main(void) {
    symtab_init();
    core_init();
    int failures = 0;

    /* --- canonicalization --- */
    if (!check("Interval[{6, 1}]", "Interval[{1, 6}]")) failures++;
    if (!check("Interval[3]", "Interval[{3, 3}]")) failures++;
    if (!check("Interval[{1, 3}, {2, 4}]", "Interval[{1, 4}]")) failures++;   /* overlap merges */
    if (!check("Interval[{1, 2}, {2, 3}]", "Interval[{1, 3}]")) failures++;   /* touching merges */
    if (!check("Interval[{1, 2}, {5, 6}]", "Interval[{1, 2}, {5, 6}]")) failures++; /* disjoint kept */
    if (!check("Interval[{a, b}]", "Interval[{a, b}]")) failures++;           /* symbolic preserved */

    /* --- arithmetic (exact endpoints stay exact) --- */
    if (!check("Interval[{1, 6}] + Interval[{0, 2}]", "Interval[{1, 8}]")) failures++;
    if (!check("Interval[{1, 2}] + 3", "Interval[{4, 5}]")) failures++;
    if (!check("Interval[{5, 8}] - Interval[{1, 2}]", "Interval[{3, 7}]")) failures++;
    if (!check("-Interval[{1, 3}]", "Interval[{-3, -1}]")) failures++;
    if (!check("2 Interval[{1, 3}]", "Interval[{2, 6}]")) failures++;
    if (!check("Interval[{-1, 2}] Interval[{3, 4}]", "Interval[{-4, 8}]")) failures++;
    if (!check("Interval[{-2, 5}]^2", "Interval[{0, 25}]")) failures++;       /* even power straddles 0 */
    if (!check("Interval[{-3, 2}]^3", "Interval[{-27, 8}]")) failures++;      /* odd power */
    if (!check("1/Interval[{-2, 5}]", "Interval[{-Infinity, -1/2}, {1/5, Infinity}]")) failures++;
    if (!check("1/Interval[{-2, -1}]", "Interval[{-1, -1/2}]")) failures++;
    if (!check("Interval[{2, 3}]^(-1)", "Interval[{1/3, 1/2}]")) failures++;

    /* --- elementary functions --- */
    if (!check("Sin[Interval[{2, 7}]]", "Interval[{-1, Sin[2]}]")) failures++;  /* trough pinned, max symbolic */
    if (!check("Sin[Interval[{2, 10}]]", "Interval[{-1, 1}]")) failures++;      /* crest + trough */
    if (!check("Cos[Interval[{0, 1}]]", "Interval[{Cos[1], 1}]")) failures++;   /* crest at 0 */
    if (!check("Exp[Interval[{0, 1}]]", "Interval[{1, E}]")) failures++;        /* monotone, exact */
    if (!check("Log[Interval[{1, E}]]", "Interval[{0, 1}]")) failures++;
    if (!check("Sqrt[Interval[{4, 9}]]", "Interval[{2, 3}]")) failures++;
    if (!check("Interval[{4, 9}]^(1/2)", "Interval[{2, 3}]")) failures++;
    if (!check("Tan[Interval[{0, 1}]]", "Interval[{0, Tan[1]}]")) failures++;
    if (!check("Abs[Interval[{-2, 1}]]", "Interval[{0, 2}]")) failures++;    /* straddles 0: min 0 */
    if (!check("Abs[Interval[{-5, -2}]]", "Interval[{2, 5}]")) failures++;   /* all negative */
    if (!check("Abs[Interval[{2, 5}]]", "Interval[{2, 5}]")) failures++;     /* all positive */

    /* --- reciprocal trig / hyperbolic (built as 1/base) --- */
    if (!check("Sec[Interval[{0, 1}]]", "Interval[{1, Sec[1]}]")) failures++;
    if (!check("Sec[Interval[{1, 2}]]",
               "Interval[{-Infinity, Sec[2]}, {Sec[1], Infinity}]")) failures++;   /* pole at Pi/2 */
    if (!check("Sech[Interval[{0, 1}]]", "Interval[{Sech[1], 1}]")) failures++;
    if (!check("Csch[Interval[{1, 2}]]", "Interval[{Csch[2], Csch[1]}]")) failures++;
    if (!check("Coth[Interval[{1, 2}]]", "Interval[{Coth[2], Coth[1]}]")) failures++;

    /* --- Sign / Floor / Ceiling (monotone non-decreasing) --- */
    if (!check("Sign[Interval[{-2, 3}]]", "Interval[{-1, 1}]")) failures++;
    if (!check("Sign[Interval[{2, 5}]]", "Interval[{1, 1}]")) failures++;
    if (!check("Floor[Interval[{1.2, 3.8}]]", "Interval[{1, 3}]")) failures++;
    if (!check("Ceiling[Interval[{1.2, 3.8}]]", "Interval[{2, 4}]")) failures++;

    /* --- special functions (monotone on a region) --- */
    if (!check("Erf[Interval[{0, 1}]]", "Interval[{0, Erf[1]}]")) failures++;
    if (!check("Erfc[Interval[{0, 1}]]", "Interval[{Erfc[1], 1}]")) failures++;       /* decreasing */
    if (!check("Gamma[Interval[{2, 3}]]", "Interval[{1, 2}]")) failures++;            /* increasing branch */
    if (!check("Gamma[Interval[{1/2, 1}]]", "Interval[{1, Sqrt[Pi]}]")) failures++;   /* decreasing branch */
    if (!check("Gamma[Interval[{1, 2}]]", "Gamma[Interval[{1, 2}]]")) failures++;     /* straddles min: symbolic */
    if (!check("LogGamma[Interval[{2, 3}]]", "Interval[{0, Log[2]}]")) failures++;
    if (!check("Zeta[Interval[{2, 3}]]", "Interval[{Zeta[3], 1/6 Pi^2}]")) failures++; /* decreasing on (1,inf) */
    if (!check("Zeta[Interval[{1, 2}]]", "Zeta[Interval[{1, 2}]]")) failures++;        /* pole at 1: symbolic */
    if (!check("PolyGamma[0, Interval[{1, 2}]]", "Interval[{-EulerGamma, 1 - EulerGamma}]")) failures++;
    if (!check("PolyGamma[1, Interval[{1, 2}]]", "Interval[{-1 + 1/6 Pi^2, 1/6 Pi^2}]")) failures++; /* decreasing */

    /* --- inverse-reciprocal functions (built as inverse_base(1/x)) --- */
    if (!check("ArcCot[Interval[{1, 2}]]", "Interval[{ArcTan[1/2], 1/4 Pi}]")) failures++;
    if (!check("ArcCot[Interval[{-1, 1}]]",
               "Interval[{-1/2 Pi, -1/4 Pi}, {1/4 Pi, 1/2 Pi}]")) failures++;   /* discontinuity at 0 */
    if (!check("ArcSec[Interval[{2, 3}]]", "Interval[{1/3 Pi, ArcCos[1/3]}]")) failures++;
    if (!check("ArcCsc[Interval[{2, 3}]]", "Interval[{ArcSin[1/3], 1/6 Pi}]")) failures++;
    if (!check("ArcCoth[Interval[{2, 3}]]", "Interval[{ArcTanh[1/3], ArcTanh[1/2]}]")) failures++;
    if (!check("ArcSech[Interval[{1/2, 1}]]", "Interval[{0, ArcCosh[2]}]")) failures++;
    if (!check("ArcCsch[Interval[{1, 2}]]", "Interval[{ArcSinh[1/2], ArcSinh[1]}]")) failures++;
    if (!check("ArcCsch[Interval[{-2, 3}]]",
               "Interval[{-Infinity, -ArcSinh[1/2]}, {ArcSinh[1/3], Infinity}]")) failures++;

    /* --- domain guard: out-of-domain intervals stay symbolic (not complex) --- */
    if (!check("ArcSec[Interval[{1/5, 1/2}]]", "ArcSec[Interval[{1/5, 1/2}]]")) failures++;
    if (!check("ArcSin[Interval[{2, 3}]]", "ArcSin[Interval[{2, 3}]]")) failures++;
    if (!check("Log[Interval[{-2, -1}]]", "Log[Interval[{-2, -1}]]")) failures++;

    /* --- rigor / containment regression (interval_endpoint_cmp tolerance bug) ---
     * The outward-rounded min/max in the kernels compares endpoints that differ
     * by only a ULP or two; a tolerant comparison there let it pick the INNER
     * endpoint, so the computed interval excluded the true value. Each of these
     * returned False before the exact-comparison fix. */
    if (!check("IntervalMemberQ[4 Interval[0.5] (1 - Interval[0.5]), 1]", "True")) failures++;
    if (!check("IntervalMemberQ[Nest[4 # (1 - #) &, Interval[0.5], 2], 0]", "True")) failures++;
    if (!check("IntervalMemberQ[Nest[4 # (1 - #) &, Interval[0.5], 3], 0]", "True")) failures++;
    if (!check("IntervalMemberQ[Interval[{0.3, 0.3}] - Interval[{0.3, 0.3}], 0]", "True")) failures++;
    if (!check("IntervalMemberQ[Sqrt[Interval[{2.0, 2.0}]]^2, 2.0]", "True")) failures++;
    if (!check("IntervalMemberQ[Exp[Log[Interval[{3.0, 3.0}]]], 3.0]", "True")) failures++;
    if (!check("IntervalMemberQ[Interval[{1.0, 1.0}] Interval[{3.0, 3.0}], 3.0]", "True")) failures++;

    /* --- Min / Max --- */
    if (!check("Min[Interval[{2, 7}]]", "2")) failures++;
    if (!check("Max[Interval[{2, 7}]]", "7")) failures++;

    /* --- comparisons (disjoint decide, straddling stays symbolic) --- */
    if (!check("Interval[{5, 8}] > Pi", "True")) failures++;
    if (!check("Interval[{5, 8}] < Pi", "False")) failures++;
    if (!check("Interval[{1, 2}] == 5", "False")) failures++;
    if (!check("Interval[{1, 4}] > Pi", "Interval[{1, 4}] > Pi")) failures++;   /* Pi inside: symbolic */

    /* --- N threads over endpoints --- */
    if (!check("N[Interval[{1, 2}]]", "Interval[{1.0, 2.0}]")) failures++;

    /* --- companion set operations --- */
    if (!check("IntervalUnion[Interval[{1, 3}], Interval[{5, 7}]]", "Interval[{1, 3}, {5, 7}]")) failures++;
    if (!check("IntervalUnion[Interval[{1, 3}], Interval[{2, 5}]]", "Interval[{1, 5}]")) failures++;
    if (!check("IntervalIntersection[Interval[{1, 5}], Interval[{3, 8}]]", "Interval[{3, 5}]")) failures++;
    if (!check("IntervalIntersection[Interval[{1, 2}], Interval[{5, 6}]]", "Interval[]")) failures++;
    if (!check("IntervalMemberQ[Interval[{1, 5}], 3]", "True")) failures++;
    if (!check("IntervalMemberQ[Interval[{1, 5}], 7]", "False")) failures++;
    if (!check("IntervalMemberQ[Interval[{1, 5}], Pi]", "True")) failures++;
    if (!check("IntervalMemberQ[Interval[{1, 5}], Interval[{2, 3}]]", "True")) failures++;

    /* --- interval vs interval comparisons --- */
    if (!check("Interval[{1, 2}] < Interval[{5, 6}]", "True")) failures++;
    if (!check("Interval[{1, 2}] > Interval[{5, 6}]", "False")) failures++;
    if (!check("Interval[{1, 4}] < Interval[{3, 6}]", "Interval[{1, 4}] < Interval[{3, 6}]")) failures++;

    /* --- more elementary functions --- */
    if (!check("Sinh[Interval[{0, 1}]]", "Interval[{0, Sinh[1]}]")) failures++;
    if (!check("Cosh[Interval[{-1, 2}]]", "Interval[{1, Cosh[2]}]")) failures++;      /* even, min 1 at 0 */
    if (!check("Tanh[Interval[{0, 1}]]", "Interval[{0, Tanh[1]}]")) failures++;
    if (!check("ArcTan[Interval[{0, 1}]]", "Interval[{0, 1/4 Pi}]")) failures++;
    if (!check("ArcSin[Interval[{0, 1}]]", "Interval[{0, 1/2 Pi}]")) failures++;
    if (!check("ArcCos[Interval[{0, 1}]]", "Interval[{0, 1/2 Pi}]")) failures++;       /* decreasing */

    /* --- general power --- */
    if (!check("2^Interval[{1, 3}]", "Interval[{2, 8}]")) failures++;                  /* scalar^interval */
    if (!check("(1/2)^Interval[{1, 3}]", "Interval[{1/8, 1/2}]")) failures++;          /* base < 1: decreasing */
    if (!check("Interval[{2, 3}]^Interval[{1, 2}]", "Interval[{2, 9}]")) failures++;   /* interval^interval */

    /* --- special functions threaded by the general derivative-sign certifier
     * (interval_thread_call): any NumericFunction whose derivative reduces to
     * already-threading heads gets a rigorous enclosure, with no per-function
     * monotonicity analysis. Symbolic fallback where a bound can't be certified. */
    if (!check("Erfi[Interval[{0, 1}]]", "Interval[{0, Erfi[1]}]")) failures++;
    if (!check("ExpIntegralEi[Interval[{1, 2}]]",
               "Interval[{ExpIntegralEi[1], ExpIntegralEi[2]}]")) failures++;
    if (!check("ExpIntegralEi[Interval[{-2, -1}]]",
               "Interval[{ExpIntegralEi[-1], ExpIntegralEi[-2]}]")) failures++;  /* decreasing branch */
    if (!check("ExpIntegralEi[Interval[{-1, 1}]]",
               "ExpIntegralEi[Interval[{-1, 1}]]")) failures++;                   /* pole at 0: symbolic */
    if (!check("LogIntegral[Interval[{2, 3}]]",
               "Interval[{LogIntegral[2], LogIntegral[3]}]")) failures++;
    if (!check("PolyLog[2, Interval[{0, 1/2}]]",
               "Interval[{0, 1/12 Pi^2 - 1/2 Log[2]^2}]")) failures++;
    if (!check("PolyLog[3, Interval[{0, 1/2}]]",
               "Interval[{0, -1/12 Pi^2 Log[2] + 1/6 Log[2]^3 + 7/8 Zeta[3]}]")) failures++; /* chained */
    if (!check("Gamma[3, Interval[{1, 2}]]", "Interval[{5/E^2, 10/E}]")) failures++;  /* incomplete, 2nd arg */

    /* --- special functions with self-referential/awkward derivatives (bespoke
     * monotone-on-a-sub-domain rows) --- */
    if (!check("InverseErf[Interval[{0, 1/2}]]", "Interval[{0, InverseErf[1/2]}]")) failures++;
    if (!check("InverseErfc[Interval[{1/2, 1}]]", "Interval[{0, InverseErfc[1/2]}]")) failures++; /* decreasing */
    if (!check("ProductLog[Interval[{1, 2}]]", "Interval[{ProductLog[1], ProductLog[2]}]")) failures++;
    if (!check("HarmonicNumber[Interval[{1, 5}]]", "Interval[{1, 137/60}]")) failures++;

    /* --- piecewise / step functions (non-decreasing: endpoint threading encloses) --- */
    if (!check("UnitStep[Interval[{-1, 2}]]", "Interval[{0, 1}]")) failures++;
    if (!check("Ramp[Interval[{-1, 2}]]", "Interval[{0, 2}]")) failures++;
    if (!check("Round[Interval[{-1/2, 5/2}]]", "Interval[{0, 2}]")) failures++;
    if (!check("IntegerPart[Interval[{1/2, 5/2}]]", "Interval[{0, 2}]")) failures++;

    /* --- oscillatory / sawtooth heads stay symbolic (no certifiable bound;
     * the certifier must also terminate quickly, not chase a derivative chain
     * that never bottoms out) --- */
    if (!check("BesselJ[0, Interval[{1, 2}]]", "BesselJ[0, Interval[{1, 2}]]")) failures++;
    if (!check("Sinc[Interval[{1, 2}]]", "Sinc[Interval[{1, 2}]]")) failures++;
    if (!check("FractionalPart[Interval[{1/2, 5/2}]]", "FractionalPart[Interval[{1/2, 5/2}]]")) failures++;

    /* --- inexact endpoints enclose the true value --- the ordinary machine
     * value moved by one ulp does not: libm's Tan is 1.2 ulp off at the first
     * argument below. The value at the exact binary argument is taken at 60
     * digits, and everything is compared as exact rationals. */
    {
        char* d = eval_str(
            "ivex[x_] := SetPrecision[x, Infinity]; "
            "ivin[f_, x_] := Module[{i = f[Interval[x]], ab, t}, If[Head[i] =!= Interval, Return[False]]; "
            "  ab = ivex /@ (List @@ i)[[1]]; "
            "  t = ivex[f[SetPrecision[ivex[x], 60]]]; "
            /* the reference has a rounding error of its own, which shows where
             * the value is a machine number and the interval a point */
            "  TrueQ[ab[[1]] - 10^-50 Abs[t] <= t <= ab[[2]] + 10^-50 Abs[t]]]; "
            "ivall[f_, a_, b_] := And @@ Table[ivin[f, a + (b - a) k/41.], {k, 1, 40}]");
        free(d);
    }
    if (!check("ivin[Tan, 0.44363077687845953]", "True")) failures++;
    if (!check("ivin[Tan, 2.1993305761859547]", "True")) failures++;
    if (!check("ivin[#^(1/3) &, 1.*^300]", "True")) failures++;
    if (!check("ivall[#, 0.1, 3.] & /@ {Sin, Cos, Tan, Cot, Exp, Log, Sqrt, Erf, Erfc, LogGamma}",
               "{True, True, True, True, True, True, True, True, True, True}")) failures++;
    if (!check("ivall[#, 0.1, 3.] & /@ {ExpIntegralEi, Erfi, HarmonicNumber, ProductLog, PolyGamma[0, #] &, "
               "#^(1/3) &, #^2.5 &, 2.5^# &, # + 1/3 &, #/7 &}",
               "{True, True, True, True, True, True, True, True, True, True}")) failures++;
    if (!check("ivall[#, 0.02, 0.98] & /@ {ArcSin, ArcCos, ArcTanh, EllipticK, EllipticE, InverseErf}",
               "{True, True, True, True, True, True}")) failures++;
    /* directed rounding: an exactly representable endpoint is not moved */
    if (!check("InputForm[Interval[{1., 2.}] + 1]", "Interval[{2.0, 3.0}]")) failures++;
    if (!check("InputForm[Interval[3.]^2]", "Interval[{9.0, 9.0}]")) failures++;
    /* and an inexact one is the next number outward, one ulp wide in all */
    if (!check("InputForm[1/Interval[3.]]", "Interval[{0.3333333333333333, 0.33333333333333337}]")) failures++;

    /* N rounds the endpoints outward, and takes an exact constant beside an
     * Interval as an enclosure: N[Pi] is not Pi. */
    {
        char* d = eval_str(
            "ivhas[i_, t_] := Module[{ab = ivex /@ (List @@ i)[[1]]}, TrueQ[ab[[1]] <= t <= ab[[2]]]]");
        free(d);
    }
    if (!check("InputForm[N[Interval[{1/3, Pi}]]]", "Interval[{0.3333333333333333, 3.1415926535897936}]")) failures++;
    if (!check("InputForm[N[Interval[{1, 2}]]]", "Interval[{1.0, 2.0}]")) failures++;
    if (!check("ivhas[N[Interval[{Pi, Pi}], 20], Pi]", "True")) failures++;
    if (!check("And @@ Table[ivhas[N[Pi + Interval[1 + k/41.]], Pi + ivex[1 + k/41.]], {k, 40}]", "True")) failures++;
    if (!check("And @@ Table[ivhas[N[Pi Interval[1 + k/41.]], Pi ivex[1 + k/41.]], {k, 40}]", "True")) failures++;
    if (!check("ivhas[N[Interval[2.]^Pi], 2^Pi]", "True")) failures++;

    if (failures == 0) {
        printf("All interval tests passed.\n");
        return 0;
    }
    fprintf(stderr, "%d interval test(s) FAILED.\n", failures);
    return 1;
}
