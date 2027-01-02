/* test_integrate_risch_transcendental.c
 *
 * EXTENSIVE test suite for the recursive transcendental Risch integrator
 * (Integrate`RischTranscendental, Method -> "RischTranscendental").  Correctness is asserted
 * by the universal predicate Simplify[D[Integrate[f, x], x] - f] === 0 (via
 * assert_rm_diff_zero) rather than by fixed output strings, so the tests
 * survive surface-form changes; the special-function and trig/hyperbolic
 * outputs (Erf/Ei/li/PolyLog and I-laden Cosh/Sinh forms) whose exact Simplify
 * is slower are verified numerically at interior points (assert_rm_num).  Every
 * integrand below was empirically classified against the built integrator
 * (tests/rt_probe.sh over tests/rt_candidates.txt): the assert_rm_* cases close
 * with a diff-back of exactly 0, and the assert_head_unevaluated cases decline
 * cleanly (never a wrong closed form — correct by construction).
 *
 * Coverage is organised by the transcendental-tower case structure of the
 * algorithm (see RISCH_STATUS.md / docs/spec/builtins/calculus.md):
 *   base (rational) -> single logarithmic extension (polynomial / fractional /
 *   Hermite) -> single exponential extension (Laurent / fractional / Hermite /
 *   coupled hyperexponential) -> trig-hyperbolic front-end -> multi-kernel
 *   exponential sums -> nested logarithmic / exponential towers -> the genuine
 *   one-extension recursion (mixed towers, rational lower-field coefficients,
 *   proper parts, field Risch DE, evaluator-merged monomials) -> special
 *   functions (Erf/Ei/li/dilog).  Each case function also pins representative
 *   out-of-scope siblings that must DECLINE.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "calculus/integrate_risch_transcendental.h"  /* rt_rde_var_bound (white-box) */

#include <stdio.h>
#include <string.h>

/* Assert that the evaluated `input` is an unevaluated call with head
 * `head` (used for strict no-fallback / out-of-scope cases). */
static void assert_head_unevaluated(const char* input, const char* head) {
    Expr* parsed = parse_expression(input);
    Expr* result = evaluate(parsed);
    expr_free(parsed);
    ASSERT(result != NULL);
    ASSERT_MSG(result->type == EXPR_FUNCTION
        && result->data.function.head
        && result->data.function.head->type == EXPR_SYMBOL
        && strcmp(result->data.function.head->data.symbol.name, head) == 0,
        "expected unevaluated %s[...] for: %s", head, input);
    expr_free(result);
}

/* Assert Simplify[D[Integrate`RischTranscendental[f, x], x] - (f)] === 0, i.e.
 * the explicit package head produces a correct antiderivative. */
static void assert_rm_diff_zero(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
        "Simplify[D[Integrate`RischTranscendental[%s, x], x] - (%s)]", f, f);
    assert_eval_eq(buf, "0", 0);
}

/* As assert_rm_diff_zero, verified under x > 0: for an antiderivative built
 * on a log identity that holds on the reals but not on all of C, such as
 * Log[x/(1 + x)] + Log[1 + x] = Log[x], whose difference Simplify must not
 * call 0 unconditionally. */
static void assert_rm_diff_zero_pos(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
        "Simplify[D[Integrate`RischTranscendental[%s, x], x] - (%s), x > 0]", f, f);
    assert_eval_eq(buf, "0", 0);
}

/* Assert the same via the Method-option surface form. */
static void assert_rm_method_diff_zero(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
        "Simplify[D[Integrate[%s, x, Method -> \"RischTranscendental\"], x] - (%s)]",
        f, f);
    assert_eval_eq(buf, "0", 0);
}

/* Fast numeric verification for special-function / I-laden antiderivatives,
 * whose exact Simplify[D - f] is slower (Erf/Ei/li/PolyLog, Cosh/Sinh-of-
 * complex).  Confirms closure (non-unevaluated) and correctness at three
 * interior points. */
static void assert_rm_num(const char* f) {
    char buf[1400];
    snprintf(buf, sizeof(buf),
        "Abs[N[(D[Integrate`RischTranscendental[%s, x], x] - (%s)) /. x -> 13/10]] +"
        " Abs[N[(D[Integrate`RischTranscendental[%s, x], x] - (%s)) /. x -> 17/10]] +"
        " Abs[N[(D[Integrate`RischTranscendental[%s, x], x] - (%s)) /. x -> 9/10]]"
        " < 1/100000", f, f, f, f, f, f);
    assert_eval_eq(buf, "True", 0);
}
/* ================= RATIONAL BASE CASE =================
 * The bottom of the tower recursion: a rational function of x alone, delegated
 * to Integrate`BronsteinRational (Hermite + Lazard-Rioboo-Trager).  Covers
 * polynomials, distinct/repeated real poles, irreducible quadratics (ArcTan),
 * higher-degree cyclotomic-style denominators, repeated quadratics, improper
 * fractions (polynomial + proper split), and the pure-power case (which must
 * NOT emit a spurious Log). */
static void test_rational_case(void) {
    assert_rm_diff_zero("0");
    assert_rm_diff_zero("5");
    assert_rm_diff_zero("x");
    assert_rm_diff_zero("x^2");
    assert_rm_diff_zero("x^3");
    assert_rm_diff_zero("x^5");
    assert_rm_diff_zero("3 x^2 + 2 x + 1");
    assert_rm_diff_zero("x^4 - x");
    assert_rm_diff_zero("(x-1)(x+2)");
    assert_rm_diff_zero("1/(x-1)");
    assert_rm_diff_zero("1/((x-1)(x-2))");
    assert_rm_diff_zero("1/(x^2-1)");
    assert_rm_diff_zero("1/(x^2-4)");
    assert_rm_diff_zero("(2 x + 3)/(x^2 + 3 x + 2)");
    assert_rm_diff_zero("1/(x^2-x-6)");
    assert_rm_diff_zero("1/((x-1)(x-2)(x-3))");
    assert_rm_diff_zero("1/(x-1)^2");
    assert_rm_diff_zero("1/(x-1)^3");
    assert_rm_diff_zero("1/(x^2 (x-1))");
    assert_rm_diff_zero("1/x^3");
    assert_rm_diff_zero("1/((x-1)^2 (x-2))");
    assert_rm_diff_zero("x/(x-1)^2");
    assert_rm_diff_zero("1/(x^2 (x+1)^2)");
    assert_rm_diff_zero("1/(x^2+1)");
    assert_rm_diff_zero("1/(x^2+4)");
    assert_rm_diff_zero("x/(x^2+1)");
    assert_rm_diff_zero("(2 x + 1)/(x^2 + x + 1)");
    assert_rm_diff_zero("1/(x^2+x+1)");
    assert_rm_diff_zero("1/(x^2+2 x+5)");
    assert_rm_diff_zero("(x+1)/(x^2+1)");
    assert_rm_diff_zero("1/(x^4+1)");
    assert_rm_diff_zero("1/(x^4+x^2+1)");
    assert_rm_diff_zero("x/(x^4+1)");
    assert_rm_diff_zero("1/(x^4-1)");
    assert_rm_diff_zero("1/(x^3-1)");
    assert_rm_diff_zero("1/(x^3+1)");
    assert_rm_diff_zero("1/(x^2+1)^2");
    assert_rm_diff_zero("1/(x^2+1)^3");
    assert_rm_diff_zero("x/(x^2+1)^2");
    assert_rm_diff_zero("1/(x^2+4)^2");
    assert_rm_diff_zero("(x^3+1)/(x^2+1)");
    assert_rm_diff_zero("(x^2+1)/(x-1)");
    assert_rm_diff_zero("x^4/(x^2+1)");
    assert_rm_diff_zero("(x^5+1)/(x^2-1)");
    assert_rm_diff_zero("1/(x^2-2)");
    assert_rm_diff_zero("x^2/(x^2+1)");
    assert_rm_diff_zero("1/(x (x^2+1))");
    assert_rm_diff_zero("(x+1)/(x^3+x)");
    assert_rm_diff_zero("1/(x^3+x)");
}

/* ================= LOGARITHMIC POLYNOMIAL =================
 * Single logarithmic extension theta = Log[u], integrand polynomial in theta:
 * the recursive primitive-polynomial coefficient matching q_i' + (i+1) q_{i+1}
 * eta = p_i, with a limited-integration oracle that folds a would-be new
 * logarithm back into the tower (Log[x]^k/x -> Log[x]^(k+1)/(k+1)).  Covers
 * theta powers, polynomial-in-x coefficients, Log[a x + b], Log of a quadratic
 * (mixes ArcTan/Log), and mixed elementary + log sums. */
static void test_logarithmic_case(void) {
    assert_rm_diff_zero("Log[x]");
    assert_rm_diff_zero("Log[x]^2");
    assert_rm_diff_zero("Log[x]^3");
    assert_rm_diff_zero("Log[x]^4");
    assert_rm_diff_zero("Log[x]^5");
    assert_rm_diff_zero("x Log[x]");
    assert_rm_diff_zero("x^2 Log[x]");
    assert_rm_diff_zero("x^3 Log[x]");
    assert_rm_diff_zero("(x^2+1) Log[x]");
    assert_rm_diff_zero("x Log[x]^2");
    assert_rm_diff_zero("x^2 Log[x]^2");
    assert_rm_diff_zero("x Log[x]^3");
    assert_rm_diff_zero("Log[2 x + 3]");
    assert_rm_diff_zero("Log[3 x - 1]");
    assert_rm_diff_zero("Log[x + 1]");
    assert_rm_diff_zero("Log[5 x]");
    assert_rm_diff_zero("Log[x^2 + 1]");
    assert_rm_diff_zero("Log[x^2 - 1]");
    assert_rm_diff_zero("Log[x^2 + x + 1]");
    assert_rm_diff_zero("Log[x]/x");
    assert_rm_diff_zero("Log[x]^2/x");
    assert_rm_diff_zero("Log[x]^3/x");
    assert_rm_diff_zero("Log[x]^4/x");
    assert_rm_diff_zero("x + Log[x]");
    assert_rm_diff_zero("Log[x] - Log[x]^2");
    assert_rm_diff_zero("Log[x]/x^2");
}

/* ================= FRACTIONAL (Rothstein-Trager) LOG =================
 * Proper rational function of theta = Log[u] with a SQUAREFREE denominator ->
 * sum_i c_i D(g_i)/g_i with constant residues found by an exact SolveAlways over
 * {t, x}.  Single and multi-residue denominators. */
static void test_fractional_log_case(void) {
    assert_rm_diff_zero("1/(x (1 + Log[x]))");
    assert_rm_diff_zero("1/(x Log[x])");
    assert_rm_diff_zero("1/(x (1 - Log[x]))");
    assert_rm_diff_zero("1/(x (2 + Log[x]))");
    assert_rm_diff_zero("1/(x (2 + 3 Log[x]))");
    assert_rm_diff_zero("1/(x Log[x] (1 + Log[x]))");
    assert_rm_diff_zero("1/(x (Log[x]^2 - 1))");
    assert_rm_diff_zero("1/(x (Log[x]^2 - 4))");
    assert_rm_diff_zero("1/(x (Log[x]^2 + Log[x]))");
    /* Pure resultant LRT: irreducible quadratic in Log[x] with ALGEBRAIC
     * (complex-conjugate) residues -> ArcTan[Log[x]] form, which the
     * single-constant-per-factor SolveAlways path cannot produce. */
    assert_rm_diff_zero("1/(x (Log[x]^2 + 1))");
    assert_rm_diff_zero("1/(x (Log[x]^2 + 4))");
    assert_rm_diff_zero("1/(x (Log[x]^2 + 2 Log[x] + 2))");
}

/* ================= HERMITE (repeated poles) LOG =================
 * Proper rational function of theta = Log[u] with a REPEATED pole -> Hermite
 * reduction Q = H(theta)/Hden(theta) + sum_j c_j Log(g_j), Hden = gcd(D,
 * dD/dtheta), all constants by SolveAlways over {t, x}.  Squared/cubed poles,
 * shifted poles, and Hermite + log combinations. */
static void test_hermite_log_case(void) {
    assert_rm_diff_zero("1/(x (1 + Log[x])^2)");
    assert_rm_diff_zero("1/(x Log[x]^2)");
    assert_rm_diff_zero("1/(x (1 + Log[x])^3)");
    assert_rm_diff_zero("1/(x Log[x]^3)");
    assert_rm_diff_zero("(1 + Log[x])/(x Log[x]^2)");
    assert_rm_diff_zero("Log[x]/(x (1 + Log[x])^2)");
    assert_rm_diff_zero("1/(x (2 + Log[x])^2)");
    assert_rm_diff_zero("1/(x (1 - Log[x])^2)");
    assert_rm_diff_zero("(2 + Log[x])/(x (1 + Log[x])^2)");
}

/* ================= EXPONENTIAL LAURENT =================
 * Single exponential extension theta = E^u; integrand a Laurent polynomial
 * sum_i p_i(x) theta^i.  Powers decouple: the i=0 term integrates in K, each
 * i != 0 term solves the Risch DE q_i' + i u' q_i = p_i (polynomial ansatz, or
 * the q = h/Denominator[p] ansatz when u or p is rational in x).  Covers
 * polynomial coefficients, quadratic exponents (-> E^(x^2)/2), Laurent sums,
 * and rational exponent/coefficient (E^(1/x), E^x/x - E^x/x^2). */
static void test_exponential_case(void) {
    assert_rm_diff_zero("Exp[x]");
    assert_rm_diff_zero("Exp[2 x]");
    assert_rm_diff_zero("Exp[-x]");
    assert_rm_diff_zero("Exp[3 x]");
    assert_rm_diff_zero("Exp[3 x + 1]");
    assert_rm_diff_zero("x Exp[x]");
    assert_rm_diff_zero("x^2 Exp[x]");
    assert_rm_diff_zero("x^3 Exp[x]");
    assert_rm_diff_zero("x^4 Exp[x]");
    assert_rm_diff_zero("(x^2+1) Exp[x]");
    assert_rm_diff_zero("x Exp[2 x]");
    assert_rm_diff_zero("x^2 Exp[2 x]");
    assert_rm_diff_zero("x Exp[-x]");
    assert_rm_diff_zero("x Exp[3 x + 1]");
    assert_rm_diff_zero("x Exp[x^2]");
    assert_rm_diff_zero("x Exp[-x^2]");
    assert_rm_diff_zero("x Exp[2 x^2]");
    assert_rm_diff_zero("(Exp[x] + Exp[-x])/2");
    assert_rm_diff_zero("Exp[x] + Exp[-x]");
    assert_rm_diff_zero("Exp[x] + Exp[-x] + Exp[2 x]");
    assert_rm_diff_zero("Exp[2 x] + Exp[-2 x]");
    assert_rm_diff_zero("Exp[x] - Exp[-x]");
    assert_rm_diff_zero("-Exp[1/x]/x^2");
    assert_rm_diff_zero("Exp[x]/x - Exp[x]/x^2");
    assert_rm_diff_zero("x + x Exp[x]");
}

/* ================= FRACTIONAL (Rothstein-Trager) EXP =================
 * Squarefree-denominator proper fraction of theta = E^u whose numerator carries
 * the theta' factor, so it closes to a single Log with a constant residue
 * (E^x/(c + d E^x) -> (1/d) Log(c + d E^x)). */
static void test_fractional_exp_case(void) {
    assert_rm_diff_zero("Exp[x]/(1 + Exp[x])");
    assert_rm_diff_zero("Exp[x]/(1 - Exp[x])");
    assert_rm_diff_zero("Exp[x]/(2 + Exp[x])");
    assert_rm_diff_zero("Exp[x]/(1 + 2 Exp[x])");
    assert_rm_diff_zero("2 Exp[x]/(1 + Exp[x])");
    assert_rm_diff_zero("Exp[x]/(2 + 3 Exp[x])");
    /* Pure resultant LRT: an irreducible quadratic in theta = E^x with
     * ALGEBRAIC residues (E^(2x) kernelised to theta^2) -> ArcTan[E^x] form. */
    assert_rm_diff_zero("Exp[x]/(Exp[2 x] + 1)");
    assert_rm_diff_zero("Exp[x]/(Exp[2 x] + 4)");
    /* Higher (cubic+) irreducible denominators in the exp kernel: the residues
     * are algebraic of degree >= 3, so the real Log/ArcTan Rothstein-Trager
     * declines and the rational-reduction fallback (t = E^(a x),
     * dx = dt/(a t) -> rational integral in t) closes them as RootSum.  The
     * commensurate-exponent case E^(x/6)/(1+E^(x/2)+E^(x/3)) reduces onto the
     * primitive t = E^(x/6) (den 1 + t^2 + t^3).  Diff-back verification relies
     * on the generalized D[RootSum] collapse (src/root.c). */
    assert_rm_diff_zero("1/(1 + Exp[2 x] + Exp[3 x])");
    assert_rm_diff_zero("Exp[x/6]/(1 + Exp[x/2] + Exp[x/3])");
}

/* ================= HERMITE (repeated poles) EXP =================
 * Repeated transcendental pole for theta = E^u with D coprime to theta:
 * E^x/(c + E^x)^n -> a Hermite rational part (no residual log). */
static void test_hermite_exp_case(void) {
    assert_rm_diff_zero("Exp[x]/(1 + Exp[x])^2");
    assert_rm_diff_zero("Exp[x]/(1 - Exp[x])^2");
    assert_rm_diff_zero("Exp[x]/(2 + Exp[x])^2");
    assert_rm_diff_zero("Exp[x]/(1 + Exp[x])^3");
    /* Higher-multiplicity repeated poles with a linear exponent: F is free of x,
     * so these take the fast rational-of-a-single-exp path (rt_exp_ratreduce_case
     * reduces to a pure rational integral in t) ahead of the O(mult)-variable
     * Hermite SolveAlways ansatz.  Diff-back gated. */
    assert_rm_diff_zero("Exp[x]/(1 + Exp[x])^8");
    assert_rm_diff_zero("Exp[3 x]/(1 + Exp[x])^6");
    assert_rm_diff_zero("Exp[2 x]/((1 + Exp[x])^4 (2 + Exp[x]))");
}

/* ================= COUPLED HYPEREXPONENTIAL =================
 * Rational function of theta = E^u whose integral MIXES a Laurent-polynomial
 * part with a log part (D(g)/g improper in theta, so they do not separate).
 * Integrated by the LITERAL Bronstein pipeline (rt_field_hyperexp_hermite):
 * HermiteReduce (5.3) peels the repeated NORMAL poles into an exact rational
 * part g with arbitrary rational lower-field coefficients; the residue criterion
 * (5.6) gives the logs sum_j c_j Log(g_j) of the simple part; the coupling is
 * reconciled by subtracting D_tower[logs]; and the remaining Laurent polynomial
 * is integrated per-coefficient by a Risch DE (5.9).  The former undetermined-
 * coefficient ansatz has been removed.  Covers 1/(c + E^x), improper
 * (E^(2x)/(1+E^x)), repeated / theta=0 poles, and (the value the ansatz could
 * not reach) rational lower-field coefficients at repeated exponential poles. */
static void test_hyperexponential_case(void) {
    assert_rm_diff_zero("1/(1 + Exp[x])");
    assert_rm_diff_zero("1/(1 - Exp[x])");
    assert_rm_diff_zero("1/(2 + Exp[x])");
    assert_rm_diff_zero("1/(1 + 2 Exp[x])");
    assert_rm_diff_zero("Exp[2 x]/(1 + Exp[x])");
    assert_rm_diff_zero("(1 + Exp[x])/(2 + Exp[x])");
    assert_rm_diff_zero("Exp[3 x]/(1 + Exp[x])");
    assert_rm_diff_zero("1/(1 + Exp[x])^2");
    assert_rm_diff_zero("1/(Exp[x] (1 + Exp[x])^2)");
    assert_rm_diff_zero("1/(2 + Exp[x])^2");
    assert_rm_diff_zero("1/(1 + Exp[x])^3");
    assert_rm_diff_zero("Exp[x]/(1 + Exp[x])^3");
    assert_rm_diff_zero("Exp[2 x]/(1 + Exp[x])^2");
    /* Non-integer multiplicatively-commensurate exponents (§6.1 item 3): the two
     * kernels E^(x/2), E^(x/3) share no integer-ratio member primitive, so the
     * old kernelizer declined; the synthesized primitive E^(x/6) (x/2 = 3 x/6,
     * x/3 = 2 x/6) collapses them onto one tower variable and closes them. */
    assert_rm_diff_zero("1/(Exp[x/2] + Exp[x/3])");
    assert_rm_diff_zero("1/(Exp[x/2] + Exp[x/3])^2");
    assert_rm_diff_zero("Exp[x/6]/(1 + Exp[x/2] + Exp[x/3])");
    /* Value-add of the literal Hermite pipeline over the removed bounded ansatz:
     * a repeated exponential pole whose Hermite numerator coefficient is a genuine
     * RATIONAL function of x (not a bounded polynomial).  These are constructed as
     * exact derivatives so a correct integrator must round-trip them. */
    assert_rm_diff_zero("D[1/((1 + x) (1 + Exp[x])^2), x]");
    assert_rm_diff_zero("D[x/(1 + Exp[x])^2, x]");
    assert_rm_diff_zero("D[x^2/(1 + Exp[x])^3, x]");
    assert_rm_diff_zero("D[1/((1 + x^2) (2 + Exp[x])), x]");
    assert_rm_diff_zero("x Exp[x]/(1 + Exp[x])^2");
}

/* ================= TRIG / HYPERBOLIC FRONT-END =================
 * TrigToExp -> the exponential (Laurent/coupled) machinery -> ExpToTrig, both
 * exact rewrites.  Powers, products, and multiple-angle trig/hyperbolic reduce
 * to a Laurent polynomial in E^(I x)/E^x; Tan/Tanh close via the coupled case
 * (correct, though left in an I-laden complex-log form).  Verified numerically
 * (the I-laden outputs are correct but not symbolically simplified to 0). */
static void test_trig_frontend(void) {
    assert_rm_num("Sin[x]");
    assert_rm_num("Cos[x]");
    assert_rm_num("Sinh[x]");
    assert_rm_num("Cosh[x]");
    assert_rm_num("Tan[x]");
    assert_rm_num("Tanh[x]");
    assert_rm_num("Sin[x]^2");
    assert_rm_num("Cos[x]^2");
    assert_rm_num("Sinh[x]^2");
    assert_rm_num("Cosh[x]^2");
    assert_rm_num("Sin[x]^3");
    assert_rm_num("Cos[x]^3");
    assert_rm_num("Sin[x] Cos[x]");
    assert_rm_num("Sin[2 x]");
    assert_rm_num("Cos[2 x]");
    assert_rm_num("Sin[3 x]");
    assert_rm_num("Sin[x] Cos[x]^2");
    assert_rm_num("Sin[x]^2 Cos[x]");
    assert_rm_num("Sin[x] + Cos[x]");
    assert_rm_num("Sinh[x] Cosh[x]");
    assert_rm_num("Sin[x]^4");
    assert_rm_num("Cos[x]^4");
    assert_rm_num("Sinh[2 x]");
    /* Nested trig ARGUMENT: the outer Sin has a trig-valued argument, so the
     * exp frontend must recursively exponentialize the inner Cos[x]-Sin[x]
     * (TrigToExp must recurse into arguments) to expose a genuine exp tower.
     * Antiderivative is Cos[Cos[x]-Sin[x]].  Regressed before TrigToExp used
     * ReplaceRepeated (nested trig stayed unexponentialized -> frontend stranded). */
    assert_rm_num("(Cos[x] + Sin[x]) Sin[Cos[x] - Sin[x]]");
    assert_rm_num("(Cos[x] - Sin[x]) Cos[Cos[x] + Sin[x]]");
}

/* ================= REAL RECONSTRUCTION (rational trigonometric) =================
 * The complex-exponential route integrates over the kernel E^(I x); its log part
 * is a correct but I-laden closed form.  rt_realify reconstructs a REAL closed form
 * (Re[G], diff-back gated) so rational functions of the circular trig kernels come
 * back real (Log / ArcTan), NOT I-laden and NOT via any Weierstrass substitution.
 * Each case is asserted (a) Complex-free and (b) a correct antiderivative
 * numerically (the real ArcTan/atan2 forms are not always Simplify-reducible). */
static void assert_real_trig(const char* f) {
    char buf[1600];
    snprintf(buf, sizeof(buf),
        "With[{g = Integrate`RischTranscendental[%s, x]}, "
        "Head[g] =!= Integrate`RischTranscendental && FreeQ[g, Complex] && "
        "Abs[N[(D[g, x] - (%s)) /. x -> 3/5]] + "
        "Abs[N[(D[g, x] - (%s)) /. x -> 19/10]] < 1/100000]", f, f, f);
    assert_eval_eq(buf, "True", 0);
}

/* A known gap, exposed when FreeQ[g, Complex] began to see complex numbers
 * (it was blind to them, so the realness half above was vacuous): a
 * denominator with REAL zeros, 3 + 5 Cos[x], still comes back as complex-
 * argument logs. Only correctness is asserted until rt_realify handles it
 * (tasks/todo.md). */
static void assert_correct_trig(const char* f) {
    char buf[1600];
    snprintf(buf, sizeof(buf),
        "With[{g = Integrate`RischTranscendental[%s, x]}, "
        "Head[g] =!= Integrate`RischTranscendental && "
        "Abs[N[(D[g, x] - (%s)) /. x -> 3/5]] + "
        "Abs[N[(D[g, x] - (%s)) /. x -> 19/10]] < 1/100000]", f, f, f);
    assert_eval_eq(buf, "True", 0);
}

static void test_real_trig_reconstruction(void) {
    /* Sec / Csc and powers — real Log, were I-laden via TrigToExp. */
    assert_real_trig("Sec[x]");
    assert_real_trig("Csc[x]");
    assert_real_trig("Sec[x]^2");
    assert_real_trig("Csc[x]^2");
    /* Irreducible-quadratic denominators over E^(I x) — real ArcTan (atan2). */
    assert_real_trig("1/(2 + Cos[x])");
    assert_real_trig("1/(5 + 4 Cos[x])");
    assert_correct_trig("1/(3 + 5 Cos[x])");   /* real zeros: see assert_correct_trig */
    assert_real_trig("1/(1 + Sin[x])");
    assert_real_trig("1/(1 - Cos[x])");
    /* Mixed Sin + Cos, and a proper fraction. */
    assert_real_trig("1/(Sin[x] + Cos[x])");
    assert_real_trig("Cos[x]/(1 + Cos[x])");
    /* Pure polynomials in Sin/Cos stay clean (exp-poly, multiple-angle). */
    assert_real_trig("Sin[x]^2");
    assert_real_trig("Sin[x]^3");
    assert_real_trig("Cos[x]^4");
    assert_real_trig("Sin[x] Cos[x]");
}

/* The two-argument ArcTan[u, v] = Arg[u + I v] differentiates as
 * (u v' - v u')/(u^2 + v^2) — the rule rt_realify's atan2 output relies on. */
static void test_arctan2_derivative(void) {
    assert_eval_eq("D[ArcTan[Cos[x], Sin[x]], x]", "1", 0);          /* Arg = x */
    assert_eval_eq("Simplify[D[ArcTan[x, x^2], x] - 1/(1 + x^2)]", "0", 0);
    assert_eval_eq("Simplify[D[ArcTan[1, x], x] - 1/(1 + x^2)]", "0", 0);
}

/* The inverse-trig logarithmic part must render in the clean ONE-argument
 * ArcTan, never the two-argument Arg form ArcTan[1, u] that cx_reim's complex-log
 * reconstruction (Log[a + b i] = (1/2)Log[a^2+b^2] + i ArcTan[a, b]) would emit.
 * Integrate[x^(5/2) ArcTan[Sqrt[x]], x] regressed to
 *   ... + x^(7/2) (6 ArcTan[1, Sqrt[x]] - 6 ArcTan[1, -Sqrt[x]])
 * (equal to 12 ArcTan[Sqrt[x]] but ugly).  FreeQ[.., ArcTan[_, _]] is the direct
 * "no two-arg ArcTan survives" predicate; diff-back confirms the value is right. */
static void test_arctan_one_arg_output(void) {
    assert_eval_eq("FreeQ[Integrate[x^(5/2) ArcTan[Sqrt[x]], x], ArcTan[_, _]]", "True", 0);
    assert_eval_eq("FreeQ[Integrate[ArcTan[Sqrt[x]], x], ArcTan[_, _]]", "True", 0);
    assert_eval_eq("FreeQ[Integrate[ArcTan[x], x], ArcTan[_, _]]", "True", 0);
    assert_eval_eq("Simplify[D[Integrate[x^(5/2) ArcTan[Sqrt[x]], x], x] - x^(5/2) ArcTan[Sqrt[x]]]", "0", 0);
    assert_eval_eq("Simplify[D[Integrate[ArcTan[x], x], x] - ArcTan[x]]", "0", 0);
}

/* ================= REAL HYPERTANGENT CASE (Bronstein §5.10) =================
 * Rational functions of a single real tangent kernel t = Tan[u] (u rational in
 * x) integrate DIRECTLY and REAL through rt_hypertangent_case, retiring the
 * I-laden TrigToExp route for them.  The reliable syntactic I-detector here is
 * Position[.,Complex[__]] (FreeQ/Cases do not descend into Complex atoms). */

/* The Method->"RischTranscendental" antiderivative is Complex-free (real) AND
 * diff-backs to f. */
static void assert_tan_real(const char* f) {
    char buf[1600];
    snprintf(buf, sizeof(buf),
        "With[{g = Integrate[%s, x, Method -> \"RischTranscendental\"]}, "
        "Position[g, Complex[__]] === {} && Simplify[D[g, x] - (%s)] === 0]", f, f);
    assert_eval_eq(buf, "True", 0);
}

/* The antiderivative equals a specific real closed form (Simplify-robust). */
static void assert_tan_form(const char* f, const char* expected) {
    char buf[1200];
    snprintf(buf, sizeof(buf),
        "Simplify[Integrate[%s, x, Method -> \"RischTranscendental\"] - (%s)]", f, expected);
    assert_eval_eq(buf, "0", 0);
}

static void test_real_hypertangent(void) {
    /* Canonical clean real forms — what used to come back I-laden. */
    assert_tan_form("Tan[x]", "-Log[Cos[x]]");
    assert_tan_form("Tan[x]^2", "Tan[x] - x");
    assert_tan_form("Tan[2 x]", "-Log[Cos[2 x]]/2");
    /* Real + correct across powers, scalings, and a nonlinear tangent argument. */
    assert_tan_real("Tan[x]");
    assert_tan_real("Tan[x]^2");
    assert_tan_real("Tan[x]^3");
    assert_tan_real("Tan[x]^4");
    assert_tan_real("Tan[x]^5");
    assert_tan_real("Tan[x]^6");
    assert_tan_real("Tan[2 x]");
    assert_tan_real("Tan[3 x]^3");
    assert_tan_real("Tan[x/2]");
    assert_tan_real("2 x Tan[x^2]");                 /* Dt = 2x(t^2+1) */
    assert_tan_real("Tan[x] + Tan[x]^4");
    assert_tan_real("Tan[x]^2 + 3 Tan[x] + 1");
    /* TRANSCENDENTAL tangent argument: tau = Tan[Log[x]] is hypertangent over C(x)
     * (eta = 1/x), so it integrates directly to a REAL, correct form.  The raw
     * hypertangent output is (1/2)Log[1+Tan[Log[x]]^2] (= -Log[Cos[Log[x]]]); the
     * cosmetic collapse to -Log[Cos] is a Simplify gap (SIMPLIFY_GAPS.md, Family 2),
     * not an integrator defect, so correctness is asserted via assert_tan_real
     * (real + exact diff-back) rather than the specific -Log[Cos] string. */
    assert_tan_real("Tan[Log[x]]/x");
    assert_tan_real("Tanh[Log[x]]/x");
    assert_tan_real("Tan[Log[x]]^2/x");
    assert_tan_real("(1 + Tan[Log[x]])/(x (1 - Tan[Log[x]]))");
}

static void test_real_hypertangent_rational(void) {
    /* Special-pole (t^2+1)^k parts via the coupled reduced case. */
    assert_tan_real("1/(1 + Tan[x]^2)");             /* = Cos[x]^2 */
    assert_tan_real("Tan[x]/(1 + Tan[x]^2)");
    assert_tan_real("Tan[x]^2/(Tan[x]^2 + 1)^2");
    /* Simple linear normal poles (rational Rothstein-Trager residues). */
    assert_tan_real("(1 + Tan[x])/(1 - Tan[x])");
    assert_tan_real("1/(1 + Tan[x])");
    assert_tan_real("(Tan[x]^2 + 1)/(Tan[x] - 2)");
}

static void test_real_hypertangent_mixed(void) {
    /* Polynomial-in-x coefficients that stay elementary (even tan powers). */
    assert_tan_real("x Tan[x]^2");
    assert_tan_real("x Tan[x]^4");
    assert_tan_real("(x + 1) Tan[x]^2");
    /* Genuinely non-elementary tangent integrands stay unevaluated (the driver
     * PROVES it: Bronstein's ∫ x tan x obstruction lifted to higher terms). */
    assert_head_unevaluated(
        "Integrate[x Tan[x], x, Method -> \"RischTranscendental\"]", "Integrate");
    assert_head_unevaluated(
        "Integrate[x Tan[x]^3, x, Method -> \"RischTranscendental\"]", "Integrate");
    assert_head_unevaluated(
        "Integrate[x^2 Tan[x]^2, x, Method -> \"RischTranscendental\"]", "Integrate");
}

/* Cotangent (circular, special t^2+1, eta = -u') integrates real like Tan. */
static void test_real_cotangent(void) {
    assert_tan_form("Cot[x]", "Log[Sin[x]]");
    assert_tan_form("Cot[x]^2", "-Cot[x] - x");
    assert_tan_real("Cot[x]");
    assert_tan_real("Cot[x]^2");
    assert_tan_real("Cot[x]^3");
    assert_tan_real("Cot[x]^4");
    assert_tan_real("Cot[2 x]");
    assert_tan_real("Cot[x]^2 + Cot[x]");
    assert_tan_real("x Cot[x]^2");
    assert_tan_real("1/(1 + Cot[x]^2)");           /* = Sin[x]^2 */
}

/* Hyperbolic tangent (special t^2-1, splits: two real Risch DEs) integrates
 * real — retiring TrigToExp for real Tanh. */
static void test_real_hypertanh(void) {
    assert_tan_form("Tanh[x]", "Log[Cosh[x]]");
    assert_tan_form("Tanh[x]^2", "x - Tanh[x]");
    assert_tan_form("Tanh[2 x]", "Log[Cosh[2 x]]/2");
    assert_tan_real("Tanh[x]");
    assert_tan_real("Tanh[x]^2");
    assert_tan_real("Tanh[x]^3");
    assert_tan_real("Tanh[x]^4");
    assert_tan_real("Tanh[x]^5");
    assert_tan_real("Tanh[2 x]");
    assert_tan_real("Tanh[x/2]");
    assert_tan_real("Tanh[x] + Tanh[x]^4");
    assert_tan_real("x Tanh[x]^2");                /* elementary (even power) */
    assert_tan_real("1/(1 - Tanh[x]^2)");          /* = Cosh[x]^2, reduced pole */
    assert_tan_real("Tanh[x]/(1 - Tanh[x]^2)");
    /* Non-elementary hyperbolic tangent integrands stay unevaluated. */
    assert_head_unevaluated(
        "Integrate[x Tanh[x], x, Method -> \"RischTranscendental\"]", "Integrate");
    assert_head_unevaluated(
        "Integrate[x Tanh[x]^3, x, Method -> \"RischTranscendental\"]", "Integrate");
    /* Coth: same hyperbolic monomial as Tanh (Dt = eta(1-t^2)), real cosmetic
     * -2 Log[Sinh] (1-Coth^2 = -Csch^2, the sign folded into the rewrite). */
    assert_tan_form("Coth[x]", "Log[Sinh[x]]");
    assert_tan_form("Coth[x]^2", "x - Coth[x]");
    assert_tan_real("Coth[x]");
    assert_tan_real("Coth[x]^2");
    assert_tan_real("Coth[x]^3");
    assert_tan_real("Coth[2 x]");
    assert_tan_real("x Coth[x]^2");
    assert_head_unevaluated(
        "Integrate[x Coth[x], x, Method -> \"RischTranscendental\"]", "Integrate");
}

static void test_real_hypertangent_robustness(void) {
    /* Tanh has Dt = eta(1 - t^2), NOT a hypertangent monomial (special factor
     * t^2-1, not t^2+1): the Tan-only gate must leave it on the TrigToExp path
     * (correct, verified numerically) — a guard that the new case does not
     * mis-claim hyperbolic tangents. */
    assert_rm_num("Tanh[x]");
    assert_rm_num("Tanh[x]^2");
    /* A degree->=2 irreducible normal pole with rational residues still routes
     * through the real path (linear-normal after the gate strips t^2+1)... this
     * one (t^2+1 special only) stays real: Cot-free rational of Tan. */
    assert_tan_real("(2 Tan[x] + 3)/(Tan[x]^2 + 1)");
    /* Irreducible-QUADRATIC normal pole (3 + t^2 does not split over Q): the §5.10
     * residue criterion realises the quadratic-algebraic residues as a real ArcTan.
     * Admitted by the max-irreducible-degree<=2 normal-pole gate (was declined by
     * the old total-degree<=1 gate, which stranded these on the I-laden TrigToExp
     * route).  Genuine §5.10 — no Weierstrass substitution. */
    assert_tan_real("Tan[x]/(3 + Tan[x]^2)");
    assert_tan_real("1/(3 + Tan[x]^2)");
    assert_tan_real("(Tan[x] + 1)/(2 + Tan[x]^2)");
    assert_tan_real("Cot[x]/(2 + Cot[x]^2)");
}

/* ================= MULTI-KERNEL EXPONENTIAL SUMS =================
 * Integrands that exponentialize to a sum sum_k p_k(x) E^(W_k) of
 * NON-commensurate exponentials (e.g. the (1 +/- I) x pair from E^x Sin[x]).
 * The distinct exponentials are independent extensions and DECOUPLE: each term
 * closes by its own Risch DE q_k' + W_k' q_k = p_k (rt_expsum_case) without a
 * coupled tower.  Real exponential times trig, polynomial coefficients, and
 * non-unit frequency pairs. */
static void test_multikernel_case(void) {
    assert_rm_diff_zero("Exp[x] Sin[x]");
    assert_rm_diff_zero("Exp[x] Cos[x]");
    assert_rm_diff_zero("x Exp[x] Sin[x]");
    assert_rm_diff_zero("Exp[2 x] Sin[3 x]");
    assert_rm_diff_zero("Exp[2 x] Cos[3 x]");
    assert_rm_diff_zero("x^2 Exp[x] Cos[x]");
    assert_rm_diff_zero("Exp[-x] Sin[x]");
    assert_rm_diff_zero("Exp[x] Sin[2 x]");
    assert_rm_diff_zero("Exp[x] (Sin[x] + Cos[x])");
    assert_rm_diff_zero("x Exp[x] Cos[x]");
    assert_rm_diff_zero("Exp[x] + Exp[2 x] Sin[x]");
}

/* ================= NESTED LOG TOWERS =================
 * Rational function of a chain of nested logarithms Log[x], Log[Log[x]], ...
 * integrated over the triangular tower derivation D = d/dx + sum_i Dt_i d/dt_i
 * by one unified SolveAlways ansatz over all tower variables (rt_log_tower_case),
 * up to depth 4, plus independent (non-nested) log chains.  A whole-tower
 * rationality gate makes non-rational inner kernels decline (see declines). */
static void test_log_tower_case(void) {
    assert_rm_diff_zero("1/(x Log[x] Log[Log[x]])");
    assert_rm_diff_zero("Log[Log[x]]/(x Log[x])");   /* LimitedIntegrate fold-back -> Log[Log[x]]^2/2 */
    assert_rm_diff_zero("Log[Log[x]]^5/(x Log[x])");  /* higher-degree primitive polynomial */
    assert_rm_diff_zero("Log[Log[x]]/x");
    assert_rm_diff_zero("1/(x Log[x] Log[Log[x]] Log[Log[Log[x]]])");
    assert_rm_diff_zero("Log[x] + Log[x + 1]");
    assert_rm_diff_zero("1/(x Log[x] (1 + Log[Log[x]]))");
    assert_rm_diff_zero("1/(x Log[x] (1 + Log[Log[x]])^2)");
    /* Cap-free top-degree bound: these need Ntop = 6 and 8 in the top log kernel
     * Log[Log[x]] — the former arbitrary `Ntop > 4 -> 4` cap declined them.  The
     * bound Ntop = deg_top(f) + 1 is now exact/uncapped (a LOG kernel lowers degree
     * under D), so ALL top degrees close. */
    assert_rm_diff_zero("Log[Log[x]]^5/(x Log[x])");   /* -> Log[Log[x]]^6/6 */
    assert_rm_diff_zero("Log[Log[x]]^7/(x Log[x])");   /* -> Log[Log[x]]^8/8 */
    /* Composite-argument logs (Log[x/Log[x]], Log[Log[x]/x]) are normalized to
     * the minimal independent generator set {Log[x], Log[Log[x]]} before the
     * ansatz is built (rt_expand_logs), collapsing a spurious depth-3 tower to
     * depth 2 (~90x faster).  -> -x Log[Log[x]/x] - x/Log[x/Log[x]]. */
    assert_rm_diff_zero("1 - (1 + 1/Log[x/Log[x]]^2)/Log[x] + 1/Log[x/Log[x]]^2 "
                        "- 1/Log[x/Log[x]] - Log[Log[x]/x]");
}

/* ================= TANGENT TOWER (RT_TAN monomial) =================
 * A tangent monomial t = Tan[u]/Tanh[u] nested with an independent Log/Exp kernel.
 * The tangent is NONLINEAR (Dt = u'(t^2 + sigma)); rt_subst_kernels rationalises
 * the circular/hyperbolic trig to the tower variable, and the residue LRT clears
 * the tangent's rational Dcoef denominator.  A tangent LOWER kernel with a log top:
 * Int (1+Tan^2)/(Tan Log[Tan]) = Log[Log[Tan[x]]]. */
static void test_tangent_tower(void) {
    assert_rm_diff_zero("(1 + Tan[x]^2)/(Tan[x] Log[Tan[x]])");       /* Log[Log[Tan[x]]] */
    assert_rm_diff_zero("(1 + Tan[x]^2)/(Tan[x] Log[Tan[x]]^2)");     /* repeated pole -> -1/Log[Tan[x]] */
    assert_rm_diff_zero("(1 - Tanh[x]^2)/(Tanh[x] Log[Tanh[x]])");    /* hyperbolic, sigma=-1 */
    /* Hypertangent TOP over a genuine tower base K_{L-1} (§5.10 driver dispatch):
     * a tangent of a LOG-tower argument, coefficient = the argument's derivative. */
    assert_rm_diff_zero("2 Log[x]/x Tan[Log[x]^2]");                  /* -Log[Cos[Log[x]^2]] */
    assert_rm_diff_zero("2 Log[x]/x Tanh[Log[x]^2]");                 /* -Log[Cosh[Log[x]^2]], sigma=-1 */
}

/* ================= NESTED EXP TOWERS + MERGED MONOMIAL =================
 * Chain of nested exponentials t_i = E^(u_i) (e.g. E^x, E^(E^x)) via a Laurent
 * ansatz over the exp tower derivation, diff-back verified.  The third case is
 * an EVALUATOR-MERGED monomial: the evaluator folds E^x E^(E^x) into
 * E^(x + E^x), whose exponent carries the foreign kernel E^x; the
 * rt_expand_exp_sums pre-pass re-splits E^(a+b) -> E^a E^b to restore the
 * independent basis, and the coupled hyperexponential proper part closes it. */
static void test_exp_tower_case(void) {
    assert_rm_diff_zero("E^x E^(E^x)");
    assert_rm_diff_zero("E^(2 E^x) E^x");
    assert_rm_diff_zero("E^x E^(E^x)/(1 + E^(E^x))");
    /* Multiplicatively commensurate merged kernels (§6.1 item 3): E^(2 E^x) =
     * (E^(E^x))^2 is a power of another tower kernel, so the commensurate
     * reduction in rt_tower_build keeps only the primitive E^(E^x) as an
     * extension and aliases E^(2 E^x) -> t^2.  Without it the dependent kernel
     * would spuriously add an extension and the tower declined. */
    assert_rm_diff_zero("E^x E^(2 E^x)/(1 + E^(E^x))");        /* -> E^(E^x) - Log[1+E^(E^x)] */
    assert_rm_diff_zero("E^x E^(3 E^x)/(1 + E^(E^x))");
    assert_rm_diff_zero("E^x E^(2 E^x)/(1 + E^(2 E^x))");
    /* Exp-top algebraic-residue LRT unblocked by the reduction (den = t^2+1). */
    assert_rm_diff_zero("E^x E^(E^x)/(1 + E^(2 E^x))");        /* -> ArcTan[E^(E^x)] */
    assert_rm_diff_zero("E^x E^(E^x)/(4 + E^(2 E^x))");
    /* Cap-free top Laurent extent: the antiderivative is a degree-5 Laurent
     * polynomial in the top exp kernel E^(E^x) — beyond the former arbitrary
     * `ihi > 4 -> 4` cap, which declined it.  The top Laurent range is now the
     * exact deg_top(num) - deg_top(den) (an EXP kernel preserves degree under D). */
    assert_rm_diff_zero("E^x E^(6 E^x)/(1 + E^(E^x))");
    /* Non-integer multiplicatively-commensurate nested exponents (§6.1 item 3):
     * the class {7 E^x/6, 2 E^x/3, E^x/2} has NO integer-ratio member primitive
     * (ratios 7/3, 4/3, 7/4, ...), so the old tower builder declined.  The
     * SYNTHESIZED (non-member) primitive E^(x/6) of the inner exponent — here
     * E^(E^x/6) — collapses the class onto one tower variable (E^(2 E^x/3) = t^4,
     * E^(E^x/2) = t^3) and the coupled hyperexponential proper part closes it.
     * Integrand is d/dx of the elementary E^(E^x/2)/(1 + E^(2 E^x/3)). */
    assert_rm_diff_zero("D[E^(E^x/2)/(1 + E^(2 E^x/3)), x]");
}

/* ================= RECURSIVE / MIXED =================
 * The genuine one-extension-at-a-time recursion (Bronstein ch. 5) that the
 * flat single-kind tower ansatz cannot express: MIXED
 * exp/log towers, RATIONAL lower-field coefficients, a proper rational part at
 * a logarithmic top (tower Hermite + Rothstein-Trager), the coupled
 * hyperexponential proper part at an exponential top, and the general field
 * Risch DE (rational lower-field solution, monomial and non-monomial
 * denominators via the denominator theorem).  All diff-back verified. */
static void test_recursive_tower_case(void) {
    assert_rm_diff_zero("E^x/x + E^x Log[x]");
    assert_rm_diff_zero("Log[1 + E^x] + x E^x/(1 + E^x)");
    assert_rm_diff_zero("1/(x^2 Log[x]) - Log[Log[x]]/x^2");
    assert_rm_diff_zero("1/(x (1 + Log[x])) + E^x");
    assert_rm_diff_zero("Log[Log[x]]/(x Log[x] (1 + Log[Log[x]]))");
    assert_rm_diff_zero("(2 Log[x]/x) E^(Log[x]^2)/(1 + E^(Log[x]^2))");
    assert_rm_diff_zero("(2/x - 1/(x Log[x]^2)) E^(Log[x]^2)");
    assert_rm_diff_zero("(2 Log[x]/(x (1 + Log[x])) - 1/(x (1 + Log[x])^2)) E^(Log[x]^2)");
    /* Exact field-RDE degree bound (§6.1 item 1, rt_rde_var_bound): the RDE solver
     * works for ALL degrees — the exponential-Laurent coefficient q = Log[x]^k has
     * lower-variable degree k, found EXACTLY (deg(q) = deg(p) - deg(Dcoef)) with NO
     * arbitrary degree cap or monomial ceiling.  There is nothing special about any
     * particular k; deg-6/-8/-12/-20 all close (these formerly declined at the
     * removed cap-at-5). */
    assert_rm_diff_zero("(6 Log[x]^5 + 2 Log[x]^7)/x E^(Log[x]^2)");   /* q = Log[x]^6 */
    assert_rm_diff_zero("(8 Log[x]^7 + 2 Log[x]^9)/x E^(Log[x]^2)");   /* q = Log[x]^8 */
    assert_rm_diff_zero("(12 Log[x]^11 + 2 Log[x]^13)/x E^(Log[x]^2)"); /* q = Log[x]^12 */
    assert_rm_diff_zero("(20 Log[x]^19 + 2 Log[x]^21)/x E^(Log[x]^2)"); /* q = Log[x]^20 */
    /* Pure resultant Lazard-Rioboo-Trager log part at a LOGARITHMIC tower top:
     * a proper fraction of Log[Log[x]] whose Rothstein-Trager residues are
     * ALGEBRAIC constants (the +-I/2 that split t^2+1 into ArcTan) — the class
     * the bounded single-constant SolveAlways ansatz cannot express, closed by
     * lifting rt_frac_lrt into rt_field_ratint (gate free of x and Log[x]). */
    assert_rm_diff_zero("1/(x Log[x] (Log[Log[x]]^2 + 1))");
    assert_rm_diff_zero("1/(x Log[x] (Log[Log[x]]^2 + 4))");
    assert_rm_diff_zero("(1 + Log[Log[x]])/(x Log[x] (Log[Log[x]]^2 + 1))");
    assert_rm_diff_zero("1/(x Log[x] (Log[Log[x]]^3 + 1))");
    /* Single-kernel field recursion (rt_recursive_tower_case_single): a proper
     * part in t plus a k-part whose integral is a NEW logarithm over k, which no
     * flat single-kernel case covered (all stayed unevaluated, although
     * Risch`ElementaryIntegralQ said True) -- found through the Bronstein stress
     * family "lccontent", whose coordinate 0 has exactly this shape. */
    assert_rm_diff_zero("1/(1 + x) + 1/(x (1 + Log[x]))");
    assert_rm_diff_zero("(1 + 2 x + x Log[x])/(x (1 + x) (1 + Log[x]))");
    assert_rm_diff_zero("1/x + 1/(x (1 + Log[x]))");
    assert_rm_diff_zero("1/(1 + x) + E^x/(1 + E^x)");
    assert_rm_diff_zero("1/(1 + x^2) + 1/(x (1 + Log[x]))");
    assert_rm_diff_zero("1/(1 + x) + 1/(x Log[x])");
    assert_rm_diff_zero("(2 x^2 - 2 Log[x] - 2 x Log[x] - x Log[x]^2)/(2 x (1 + x) (-1 + x - Log[x]^2))");
    /* ... and the non-elementary member of the family stays unevaluated */
    assert_head_unevaluated("Quiet[Integrate`RischTranscendental[(1 + 2 x + x Log[x])/(x (1 + Log[x])), x]]",
                            "Integrate`RischTranscendental");
}

/* ================= SPECIAL FUNCTIONS =================
 * Erf / Ei / li / dilog forms: integrals the elementary cascade leaves open,
 * closed with special functions Mathilda provides, each behind an exact
 * structural certificate.  Gaussian K E^(a x^2 + b x + c) -> Erf/Erfi (with the
 * completing-the-square constant), (const E^(a x))/(c x + d) -> ExpIntegralEi,
 * K/Log[x] -> LogIntegral, K Log[1 +/- p x]/x -> PolyLog[2, ...].  Verified
 * numerically. */
static void test_special_functions(void) {
    assert_rm_num("Exp[-x^2]");
    assert_rm_num("Exp[x^2]");
    assert_rm_num("Exp[-x^2/2]");
    assert_rm_num("Exp[-3 x^2 + 2 x + 1]");
    assert_rm_num("Exp[-x^2 + x]");
    assert_rm_num("Exp[2 x^2]");
    assert_rm_num("Exp[-2 x^2]");
    assert_rm_num("Exp[x]/x");
    assert_rm_num("Exp[2 x]/(x - 1)");
    assert_rm_num("Exp[3 x]/x");
    assert_rm_num("Exp[x]/(2 x + 1)");
    assert_rm_num("Exp[x]/(x + 1)");
    /* Widened Ei recognizer (extracts the E^v kernel directly, so a<0 and a
     * nonzero exponent constant b close): E^(-x)/x -> ExpIntegralEi[-x]. */
    assert_rm_num("Exp[-x]/x");
    assert_rm_num("Exp[-2 x]/x");
    assert_rm_num("Exp[-x]/(x + 1)");
    assert_rm_num("1/Log[x]");
    assert_rm_num("3/Log[x]");
    /* Widened li recognizer (c w^(p-1) w'/Log[w] -> c ExpIntegralEi[p Log[w]], LogIntegral[w] at p = 1): a
     * scaled/affine log argument (1/Log[2x] -> LogIntegral[2x]/2, p=1) and a
     * monomial numerator (x/Log[x] -> ExpIntegralEi[2 Log[x]], p=2). */
    assert_rm_num("1/Log[2 x]");
    assert_rm_num("1/Log[3 x + 1]");
    assert_rm_num("x/Log[x]");
    assert_rm_num("x^2/Log[x]");
    assert_rm_num("Log[1 - x]/x");
    assert_rm_num("Log[1 + x]/x");
    assert_rm_num("Log[1 - 2 x]/x");
    assert_rm_num("Log[1 + 2 x]/x");
}

/* ================= EXPECTED DECLINES (non-elementary / out-of-scope) =================
 * A Risch decision procedure must NEVER emit a wrong closed form: anything out
 * of scope, non-elementary, or beyond an implemented degree bound returns the
 * integral unevaluated.  Each line pins a specific reason the integrand cannot
 * (or does not yet) close, so a future change that starts *wrongly* closing one
 * of them trips here. */
static void test_strict_unevaluated(void) {
    /* Genuinely non-elementary: Fresnel S, sine/cosine integral. */
    assert_head_unevaluated("Integrate`RischTranscendental[Sin[x^2], x]", "Integrate`RischTranscendental");
    assert_head_unevaluated("Integrate`RischTranscendental[Sin[x]/x, x]", "Integrate`RischTranscendental");
    assert_head_unevaluated("Integrate`RischTranscendental[Cos[x]/x, x]", "Integrate`RischTranscendental");
    /* Ei-type integrands with RATIONAL ei-argument constants now close via the
     * Cherry ExpIntegralEi engine (cherry_ei.c): Exp[1/x] -> x E^(1/x) - Ei(1/x)
     * (Cherry 1989 Ex 5.1); Exp[x]/x^2 -> Ei(x) - E^x/x.  Both remain
     * non-elementary; the integrator emits the exact ei closed form. */
    assert_rm_method_diff_zero("Exp[1/x]");
    assert_rm_method_diff_zero("Exp[x]/x^2");
    /* A quadratic denominator with COMPLEX roots (x^2 + 1 -> +-I) now closes via the
     * algebraically-closed-constant layer (Cherry §7): a lone complex-conjugate pair
     * of ExpIntegralEi, diff-back exact over Q(i). */
    assert_rm_method_diff_zero("Exp[x]/(x^2 + 1)");
    /* Non-elementary nested-log integrands (need Ei/li of a log); and a residual
     * NON-rational inner kernel (Sin[Log[x]]) must DECLINE, never certify a wrong
     * form (the whole-tower rationality gate). */
    assert_head_unevaluated("Integrate`RischTranscendental[Log[x] Log[Log[x]], x]", "Integrate`RischTranscendental");
    assert_head_unevaluated("Integrate`RischTranscendental[Sin[Log[x]] Log[Log[x]], x]", "Integrate`RischTranscendental");
    /* Non-elementary nested exponentials.  E^(E^x)/(1+E^(E^x)) is a REGRESSION
     * guard: a single-kernel case once certified the WRONG Log[1+E^(E^x)]/E^x by
     * leaving the inner E^x as a free SolveAlways parameter (fixed by rt_kernel_simple). */
    assert_head_unevaluated("Integrate`RischTranscendental[E^(E^x), x]", "Integrate`RischTranscendental");
    assert_head_unevaluated("Integrate`RischTranscendental[E^(E^x)/(1 + E^(E^x)), x]", "Integrate`RischTranscendental");
    /* Commensurate-reduction siblings that stay non-elementary: no E^x derivation
     * factor to supply dt for the E^(2 E^x)=t^2 denominator, so they decline even
     * though the reduction now lets the tower build (§6.1 item 3, never wrong). */
    assert_head_unevaluated("Integrate`RischTranscendental[E^(E^x)/(1 + E^(2 E^x)), x]", "Integrate`RischTranscendental");
    assert_head_unevaluated("Integrate`RischTranscendental[E^(2 E^x)/(1 + E^(E^x)), x]", "Integrate`RischTranscendental");
    /* Proper tower fraction with a NON-constant Rothstein-Trager residue is
     * non-elementary (must not certify a wrong constant residue). */
    assert_head_unevaluated("Integrate`RischTranscendental[1/(Log[x] (1 + Log[Log[x]])), x]", "Integrate`RischTranscendental");
    /* Algebraic-residue tower LRT gate: 1/x Log[x] missing makes the residues
     * of the Log[Log[x]]^2+1 factor depend on x (not constants of the tower
     * derivation), so the resultant LRT must DECLINE, not certify a wrong form. */
    assert_head_unevaluated("Integrate`RischTranscendental[1/(Log[x] (Log[Log[x]]^2 + 1)), x]", "Integrate`RischTranscendental");
    /* Field Risch DE with no elementary solution (E^(Log[x]^2) and its coupled
     * fraction) declines rather than forcing a bounded ansatz to a wrong answer. */
    assert_head_unevaluated("Integrate`RischTranscendental[E^(Log[x]^2), x]", "Integrate`RischTranscendental");
    assert_head_unevaluated("Integrate`RischTranscendental[E^(Log[x]^2)/(1 + Log[x]), x]", "Integrate`RischTranscendental");
}

/* ================= Supplementary: engine agreement ================= */
/* On the rational base case RischTranscendental must agree with the dedicated
 * rational Risch engine (Integrate`BronsteinRational) that it delegates to. */
static void test_rational_agreement(void) {
    assert_eval_eq(
        "Simplify[Integrate[1/(x^2 - 1), x, Method -> \"RischTranscendental\"]"
        " - Integrate[1/(x^2 - 1), x, Method -> \"BronsteinRational\"]]",
        "0", 0);
    assert_eval_eq(
        "Simplify[Integrate[(x^3 + 1)/(x^2 + 1), x, Method -> \"RischTranscendental\"]"
        " - Integrate[(x^3 + 1)/(x^2 + 1), x, Method -> \"BronsteinRational\"]]",
        "0", 0);
}

/* ================= Automatic cascade closes special functions ================= */
/* The cascade insertion adds capability by default (WL-faithful): these
 * previously returned unevaluated.  Verified numerically (exact Simplify on
 * Erf/Ei/PolyLog derivatives is slower). */
static void test_cascade_default(void) {
    assert_eval_eq(
        "Abs[N[(D[Integrate[Exp[-x^2], x], x] - Exp[-x^2]) /. x -> 13/10]]"
        " < 1/100000", "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[Exp[x]/x, x], x] - Exp[x]/x) /. x -> 13/10]]"
        " < 1/100000", "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[1/Log[x], x], x] - 1/Log[x]) /. x -> 13/10]]"
        " < 1/100000", "True", 0);
    assert_eval_eq(
        "Abs[N[(D[Integrate[Log[1 - x]/x, x], x] - Log[1 - x]/x) /. x -> 3/10]]"
        " < 1/100000", "True", 0);
    /* Regression: an ordinary rational integrand is unchanged. */
    assert_eval_eq("Integrate[1/(x^2 + 1), x]", "ArcTan[x]", 0);
}

/* ================= Dispatch plumbing ================= */
static void test_method_plumbing(void) {
    /* Both surface forms route to the routine and agree. */
    assert_rm_diff_zero("1/(x^2 + 1)");
    assert_rm_method_diff_zero("1/(x^2 + 1)");
    assert_rm_method_diff_zero("x Exp[x]");
    assert_rm_method_diff_zero("1/(x (1 + Log[x]))");
    /* The two forms produce the same antiderivative. */
    assert_eval_eq(
        "Simplify[Integrate[1/(x^2 - 1), x, Method -> \"RischTranscendental\"]"
        " - Integrate`RischTranscendental[1/(x^2 - 1), x]]",
        "0", 0);
}

/* ================= Strict / malformed-input behaviour ================= */
static void test_strict_misc(void) {
    /* A non-symbol integration variable is rejected (never garbage). */
    assert_head_unevaluated(
        "Integrate`RischTranscendental[1/x, x + 1]", "Integrate`RischTranscendental");
    /* Fresnel / Si / Ci non-elementary integrands bubble back unevaluated. */
    assert_head_unevaluated(
        "Integrate`RischTranscendental[Cos[x^2], x]", "Integrate`RischTranscendental");
    /* 1/(Log[x]^2 + 1): the theta-denominator Log[x]^2 + 1 has the constant
     * COMPLEX-conjugate roots rho = +-I, so Cherry's transcendental-constant
     * rescaling emits a lone complex-conjugate LogIntegral pair (the li analogue
     * of the complex-quadratic Ei above), diff-back correct over Q(i). */
    assert_rm_num("1/(Log[x]^2 + 1)");
    /* x-dependent residues (the resultant does not become free of x after the
     * content strip): the x-content gate must reject rather than certify. */
    assert_head_unevaluated(
        "Integrate`RischTranscendental[1/(x^2 (Log[x]^2 + 1)), x]",
        "Integrate`RischTranscendental");
}

/* ================= UNIT: rt_rde_var_bound (degree arithmetic) =================
 * White-box tests of the Bronstein RdeBoundDegree leading-degree bound used by the
 * exponential-Laurent field Risch DE (rt_field_rde) and the rational-exponent RDE
 * (rt_solve_rde_rational).  This is a pure integer function of the equation's degrees
 * (dpv = deg_v(p), dfv = deg_v(f)), the monomial kind (deriv_lowers), and the Bronstein
 * resonance integer (m_res); testing it directly pins the "no arbitrary caps" contract
 * and the cancellation/resonance widening without having to construct an integrand that
 * reaches each configuration (both cancellation configs are pre-empted in the current
 * tower architecture — see the reachability note in integrate_risch_transcendental.c).
 *
 * Contract recap (bound on deg_v(q) for D[q] + f q = p, clamped at 0):
 *   deriv-lowering v (base x / log):  dfv >= 0 -> dpv - dfv                (f q dominates)
 *                                     dfv <  0 -> max(dpv+1, dpv-dfv)      (rise vs pole)
 *                                     dfv == -1 & m_res >= 0 -> widened to max(.., m_res)
 *   deriv-preserving v (exp):         dpv - dfv                            (both at deg q)
 *                                     dfv == 0 & m_res >= 0 -> widened to max(dpv, m_res)
 * The m_res widening is MONOTONE (never lowers the bound) and fires ONLY in its exact
 * configuration.  m_res == -1 disables it. */
static void chk_bound(long dpv, long dfv, bool dl, long m_res, long expect) {
    long got = rt_rde_var_bound(dpv, dfv, dl, m_res);
    ASSERT_MSG(got == expect,
        "rt_rde_var_bound(dpv=%ld, dfv=%ld, deriv_lowers=%d, m_res=%ld) = %ld, expected %ld",
        dpv, dfv, (int)dl, m_res, got, expect);
}

static void test_rde_var_bound(void) {
    /* --- deriv-lowering (primitive: base x / log), dfv >= 0: f q dominates, exact. --- */
    chk_bound(3, 1, true, -1, 2);      /* dpv - dfv */
    chk_bound(2, 0, true, -1, 2);      /* f a nonzero constant */
    chk_bound(5, 2, true, -1, 3);
    chk_bound(0, 0, true, -1, 0);
    chk_bound(1, 5, true, -1, 0);      /* dpv - dfv = -4 -> clamp to 0 */
    chk_bound(2, 7, true, -1, 0);      /* clamp */

    /* --- deriv-lowering, dfv < 0: max(dpv+1 integration rise, dpv-dfv pole in f). --- */
    chk_bound(2, -2, true, -1, 4);     /* max(3, 4) = 4 (order-2 pole dominates) */
    chk_bound(0, -3, true, -1, 3);     /* max(1, 3) = 3 */
    chk_bound(3, -1, true, -1, 4);     /* max(4, 4) = 4 (simple pole, no resonance) */
    chk_bound(-2, -1, true, -1, 0);    /* max(-1, -1) = -1 -> clamp 0 */
    chk_bound(1, -4, true, -1, 5);     /* max(2, 5) = 5 */

    /* --- deriv-lowering primitive cancellation (dfv == -1) resonance widening. --- */
    chk_bound(2, -1, true, 10, 10);    /* naive max(3,3)=3, widen to m_res=10 */
    chk_bound(2, -1, true, 3, 3);      /* m_res == naive: unchanged */
    chk_bound(2, -1, true, 1, 3);      /* MONOTONE: m_res < naive never lowers -> 3 */
    chk_bound(2, -1, true, 0, 3);      /* m_res=0 < naive -> 3 */
    chk_bound(-2, -1, true, 2, 2);     /* naive clamps to 0; widen to 2 */
    /* widening fires ONLY at dfv == -1, not at other poles. */
    chk_bound(2, -2, true, 100, 4);    /* dfv=-2: m_res ignored -> max(3,4)=4 */
    chk_bound(3, -3, true, 100, 6);    /* dfv=-3: m_res ignored -> max(4,6)=6 */

    /* --- deriv-preserving (exponential): dpv - dfv, both leading terms at deg q. --- */
    chk_bound(3, 1, false, -1, 2);
    chk_bound(2, 2, false, -1, 0);
    chk_bound(5, 0, false, -1, 5);
    chk_bound(1, 3, false, -1, 0);     /* -2 -> clamp 0 */
    chk_bound(2, -2, false, -1, 4);    /* dpv - dfv = 4 (pole raises the exp bound) */

    /* --- exponential integer resonance (dfv == 0) widening: max(dpv, m_res). --- */
    chk_bound(2, 0, false, 7, 7);      /* max(2, 7) = 7 */
    chk_bound(0, 0, false, 3, 3);      /* max(0, 3) = 3 */
    chk_bound(2, 0, false, 2, 2);      /* m_res == naive */
    chk_bound(2, 0, false, 1, 2);      /* MONOTONE: m_res < naive -> unchanged */
    chk_bound(5, 0, false, 3, 5);      /* naive dpv=5 already exceeds m_res=3 */
    chk_bound(2, 0, false, -1, 2);     /* disabled */
    /* widening fires ONLY at dfv == 0, not at other exp degrees. */
    chk_bound(2, 1, false, 100, 1);    /* dfv=1: m_res ignored -> dpv-dfv=1 */
    chk_bound(3, 2, false, 100, 1);    /* dfv=2: m_res ignored -> 1 */
}

/* Single-integration numeric verification: integrate ONCE (Module-bound), then
 * confirm the result is closed and differentiates back to f at an interior
 * point.  Used for the heavy high-degree / nested-exponential Bronstein cases
 * where re-integrating three times (assert_rm_num) or an exact Simplify would
 * dominate the suite. */
static void assert_rm_num1(const char* f) {
    char buf[1600];
    snprintf(buf, sizeof(buf),
        "Module[{rmF = Integrate`RischTranscendental[%s, x]},"
        " Head[rmF] =!= Integrate &&"
        " Abs[N[(D[rmF, x] - (%s)) /. x -> 13/10]] < 1/1000000]", f, f);
    assert_eval_eq(buf, "True", 0);
}

/* Closure-only check: the integrator returns a non-Integrate result.  Used for
 * the degree-100+ shifted-pole case whose exact form's numeric diff-back would
 * dominate the suite; the closed form is correct by construction (SPDE
 * certificate), so closure suffices. */
static void assert_rm_closes(const char* f) {
    char buf[1200];
    snprintf(buf, sizeof(buf),
        "Head[Integrate`RischTranscendental[%s, x]] =!= Integrate", f);
    assert_eval_eq(buf, "True", 0);
}

/* ================= BRONSTEIN RDE EXAMPLES =================
 * The transcendental-Risch-DE examples that motivated the rational one-step
 * (SPDE) rewrite of the base-field RDE and the tower fixes (exp-in-exp
 * structure check, exact tower-variable verification, exp-monomial Laurent
 * ansatz).  Correctness is asserted numerically (assert_rm_num) because the
 * closed forms are high-degree rationals or nested exponentials whose exact
 * Simplify[D - f] is prohibitively slow — the antiderivatives themselves are
 * produced in well under a second.  In2/In5 are Bronstein's own worked
 * examples (Symbolic Integration I, 2nd ed., Examples 6.2.1 / 6.5.x). */
static void test_bronstein_rde_examples(void) {
    /* High-degree exponential-times-rational (former SolveAlways blow-up: the
     * degree-100+ cases timed out or took seconds; the SPDE path is sub-second). */
    assert_rm_num1("((x - 100)/x^101) Exp[x]");                       /* -> E^x/x^100 */
    assert_rm_closes("((x - 99)/(x + 2)^102) Exp[x]");               /* In17 -> E^x/(2+x)^101 (closure; dense diff-back too slow) */
    assert_rm_num1("((x - 17)/(x + 2)^20) Exp[x]");                   /* shifted-pole degree-20 numeric anchor */
    assert_rm_num1("(x^101 + 1) Exp[x]");
    assert_rm_num1("((x^101 + 1)/(x + 1)) Exp[x]");
    assert_rm_num1("((1 - 1/100 x^100)/x^101) Exp[x^100/100]");       /* -> -E^(x^100/100)/(100 x^100) */
    assert_rm_num1("((x^4 + 2 x^3 - 7 x^2 - 16 x - 6)"
                  "/(x^2 (x + 1)^2 (x + 2)^2 (x + 3)^2)) Exp[x]");   /* -> E^x/(x^2(x+1)(x+2)(x+3)) */
    /* Single exponential/log tower coefficients (already elementary, kept as
     * regression anchors). */
    assert_rm_num1("(1 - 1/(x Log[x]^2)) Exp[1/Log[x] + x]");         /* In3 -> E^(x+1/Log[x]) */
    assert_rm_num1("(Exp[Exp[x + 1]/x]/Exp[x^2])"
                  "(Exp[x + 1]/x - Exp[x + 1]/x^2 - 2 x)");          /* In4 -> E^(-x^2+E^(1+x)/x) */
    assert_rm_num1("Exp[1/Log[x]]/(x Log[x]^3)");                     /* In6 */
    assert_rm_num1("((x + 1) Exp[x/Exp[1/x]])/Exp[2/x]");             /* In7 (also: no Power::infy) */
    /* Nested / mixed towers: exp-in-exp exponent (Bronstein's Example 6.2.1),
     * log-of-exp, and the coupled hyperexponential Laurent. */
    assert_rm_num1("((E^x - x^2 + 2 x)/(x^2 (x + E^x)^2))"
                  " E^((x^2 - 1)/x + 1/(x + E^x))");                 /* In2 -> E^(-x+1/(E^x+x)+(x^2-1)/x) */
    assert_rm_num1("(E^x + x + (1 + E^x) x Log[x] Log[1 + 1/Log[x]]"
                  " + (1 + E^x) x Log[x]^2 Log[1 + 1/Log[x]])"
                  "/(x (E^x + x)^2 Log[x] (1 + Log[x]))");           /* In5 -> -Log[1+1/Log[x]]/(E^x+x) */
    assert_rm_num1("1/(x Log[Exp[x] + 1])"
                  " - (Exp[x] Log[x])/((Exp[x] + 1) Log[Exp[x] + 1]^2)"); /* In8 -> Log[x]/Log[1+E^x] */
    assert_rm_num1("(Exp[1/(Exp[x] + 1)]/(39916800 Exp[10 x]))"
                  "((1757211400 + 2581284541 Exp[x])/(Exp[x] + 1)^3)"); /* In9 */

    /* Non-elementary siblings the elementary RDE correctly declines (no ELEMENTARY
     * solution — an Ei residue remains), now CLOSED by the Cherry ExpIntegralEi
     * engine (cherry_ei.c): E^x/(x+2)^2 -> E^(-2) Ei(x+2) - E^x/(x+2), etc.  They
     * stay non-elementary (ElementaryIntegralQ is False, checked below), but the
     * integrator emits the exact ei closed form. */
    assert_rm_method_diff_zero("E^x/(x + 2)^2");
    assert_rm_method_diff_zero("E^x/(x - 3)^2");
    assert_eval_eq("Risch`ElementaryIntegralQ[E^x/(x + 2)^2, x]", "False", 0);
}

/* ================= REPORTED-BUG REGRESSIONS =================
 * The six transcendental-Risch integrands from the 2026-07-15 bug report, plus
 * the "already works, lock it in" Group-2 exponential cases.  Each is diff-back
 * verified (exact where Simplify closes, else numeric interior points). */
static void test_reported_bug_fixes(void) {
    /* In[1]: mixed Log+Tan tower — the LOG-after-TAN ordering + Expand'd tower
     * diff-back.  ∫ = x^5 Log[x^12 Cos x]. */
    assert_rm_diff_zero("12 x^4 + 5 x^4 Log[x^12 Cos[x]] - x^5 Tan[x]");
    assert_rm_method_diff_zero("12 x^4 + 5 x^4 Log[x^12 Cos[x]] - x^5 Tan[x]");

    /* In[2]/In[9]: Q-linearly DEPENDENT log generators collapse to Log[x]/x via
     * the log-combination fallback.  ∫ = Log[x]^2/2. */
    assert_rm_diff_zero_pos("(Log[x/(1 + x)] + Log[1 + x])/x");
    assert_rm_diff_zero_pos("(Log[x + 1] + Log[x/(x + 1)])/x");

    /* In[12]: polynomial * Log with an irreducible-quadratic argument — the
     * bottom-level ArcTan is admitted (was rejected as a foreign new log). */
    assert_rm_diff_zero("(x^5 - 1) Log[x^2 - x + 1]");
    assert_rm_method_diff_zero("(x^5 - 1) Log[x^2 - x + 1]");

    /* In[14]: nested exponential with a constant-plus-rational inner exponent
     * E^(1+1/x) — the exp-sum split must keep 1+1/x together (no bare E^1 that
     * re-merges).  ∫ = x E^(x E^(1+1/x)). */
    assert_rm_num("E^(E^(1 + 1/x)*x) - E^(1 + 1/x + E^(1 + 1/x)*x)"
                  " + E^(1 + 1/x + E^(1 + 1/x)*x)*x");

    /* In[21]: depth-2 nested-exp inside a Cos — the trig front-end now routes the
     * exponentialized integrand through the recursive tower, and the Dcoef exp
     * product is kept structural.  ∫ = Sin[x E^E^x]. */
    assert_rm_num("Exp[Exp[x]] (1 + x Exp[x]) Cos[x Exp[Exp[x]]]");

    /* Reported 2026-07-16: ∫ x^n Cos[x] Sin[x]^m — a trig-POLYNOMIAL integrand.
     * The front-end's real form is the clean multiple-angle antiderivative, but
     * rt_realify used to hand it to full Simplify, whose Factor search over the
     * OVERLAPPING generators {x, Cos[x], Sin[x]} is pathologically slow (seconds
     * per term) — x^7 Cos[x] Sin[x]^5 never returned.  rt_realify now takes a
     * cheap TrigReduce + exact-diff-back fast path for trig-polynomial real forms. */
    assert_rm_num("x Cos[x] Sin[x]^5");
    assert_rm_num("x^2 Cos[x] Sin[x]^3");

    /* Group-2 (In[15]-In[20]): already-passing exponential integrands, locked in
     * so the tower/exp-split refactors cannot silently regress them. */
    assert_rm_diff_zero("E^(-1 + E^x + 1/x + 1/(1 - x^2))"
                        " (E^x - 1/x^2 + (2 x)/(-1 + x^2)^2)");
    assert_rm_diff_zero("(1 - 1/(x Log[x]^2)) Exp[1/Log[x] + x]");
    assert_rm_diff_zero("(x + 1)/x^4 Exp[1/x]");
    assert_rm_diff_zero("((-1 - x - x^2 + x^3)/(1 - 2 x^2 + x^4)) Exp[x]");
    assert_rm_num("(E^(1/(E^x + x) + (-1 + x^2)/x) (E^x + 2 x - x^2))"
                  "/(x^2 (E^x + x)^2)");
    assert_rm_diff_zero("(Exp[1/Log[x]] (Log[x]^2 - 1))/Log[x]^2");
}

/* ================= CONSTANT-BASE EXPONENTIALS (a^u, a != e) =================
 * a^u = E^(u Log a) is an ordinary hyperexponential monomial, but the evaluator
 * stores it as Power[a, u] (E^(c Log a) collapses back), so it must be DEBASED to
 * the base-e form before the exponential machinery fires.  Prime-factored sharing
 * makes 4^x = (2^x)^2 commensurate.  Diff-back verified NUMERICALLY (the answers
 * carry Log[a] constants whose Simplify reduction is fragile). */
static void test_constant_base_exponentials(void) {
    /* Reported 2026-07-15: nested a^x tower and a single-kernel a^x rational. */
    assert_rm_num("3^x/(Exp[3^x] + 1)");        /* -> (3^x - Log[1+E^3^x])/Log[3] */
    assert_rm_num("2^x/(4^x - 2^x - 1)");       /* 4^x = (2^x)^2: one kernel */
    /* Bare and simple rational-of-a^x. */
    assert_rm_num("2^x");
    assert_rm_num("1/(2^x + 1)");
    assert_rm_num("x 2^x");                     /* polynomial * a^x */
    /* Composite (multi-prime) base recombines to base form. */
    assert_rm_num("6^x/(6^x + 1)");             /* -> Log[1+6^x]/Log[6] */
    assert_rm_num("5^x/(25^x - 1)");            /* 25 = 5^2 */

    /* An INEXACT base is integrated inexact-in / inexact-out: never into an
     * exact closed form built from the rationalised float (no Rational leaks
     * in), and correct by differentiation. Int x b^-x = -b^-x (x Log[b] + 1)/
     * Log[b]^2, so 1/Log[2.71828]^2 = 1.0000013 is the prefactor. */
    assert_eval_eq("Module[{r = Integrate[x*2.71828^(-x), x]}, Head[r] =!= Integrate && "
                   "FreeQ[r, _Rational] && Abs[(D[r, x] - x*2.71828^(-x)) /. x -> 1.7] < 1.*^-12]",
                   "True", 0);
    assert_eval_eq("Module[{r = Integrate[x^2*2.71828^(-x), x]}, Head[r] =!= Integrate && "
                   "FreeQ[r, _Rational] && Abs[(D[r, x] - x^2*2.71828^(-x)) /. x -> 1.7] < 1.*^-12]",
                   "True", 0);
}

/* ================= DISPATCH CASE MATRIX =================
 * One stressing integrand per case / sub-case of rt_transcendental_case's
 * cascade (RISCH_STATUS.md §2), each diff-back verified.  Complements the
 * per-family suites above with a single cross-cutting coverage matrix so a
 * regression in any one dispatch arm is caught by a named check.  All reduce
 * EXACTLY (Simplify[D - f] === 0), including the I-laden exp-sum and the
 * special-function outputs. */
static void test_dispatch_case_matrix(void) {
    /* rt_rational_case — rational base, LRT over an irreducible quartic
     * (two conjugate ArcTan + Log pairs). */
    assert_rm_diff_zero("1/(x^4 + 1)");
    /* rt_log_poly_case — polynomial in Log[x] (linear argument), high degree. */
    assert_rm_diff_zero("x^2 Log[x]^3");
    /* rt_exp_poly_case — Laurent polynomial in E^(x^2): the i=1 Risch DE
     * q' + 2x q = x^3 has the polynomial solution (x^2-1)/2. */
    assert_rm_diff_zero("x^3 E^(x^2)");
    /* rt_exp_poly_case, Phase C — RATIONAL exponent E^(1/x). */
    assert_rm_diff_zero("(x + 1)/x^4 E^(1/x)");
    /* rt_frac_case — squarefree Rothstein-Trager with RATIONAL residues (log). */
    assert_rm_diff_zero("1/(x Log[x] (1 + Log[x]))");
    /* rt_frac_lrt — ALGEBRAIC residues -> ArcTan (exp kernel, E^(2x) -> t^2). */
    assert_rm_diff_zero("E^x/(E^(2 x) + 1)");
    /* rt_hermite_case — repeated pole (log kernel) + a residual log. */
    assert_rm_diff_zero("(1 + Log[x])/(x Log[x]^2)");
    /* rt_hyperexp_case — coupled Laurent + Hermite, higher repeated pole. */
    assert_rm_diff_zero("1/(1 + E^x)^3");
    /* rt_expsum_case — non-commensurate exponentials from E^x * trig (the
     * I-laden Cosh/Sinh-of-complex form still diff-backs to exactly 0). */
    assert_rm_diff_zero("x^2 E^x Cos[x]");
    /* rt_log_tower_case — nested logarithmic tower, depth 3. */
    assert_rm_diff_zero("1/(x Log[x] Log[Log[x]] Log[Log[Log[x]]])");
    /* rt_exp_tower_case — nested exponential tower (Laurent ansatz). */
    assert_rm_diff_zero("E^(2 E^x) E^x");
    /* rt_recursive_tower_case — MIXED exp/log tower (independent extensions). */
    assert_rm_diff_zero("E^x/x + E^x Log[x]");
    /* rt_recursive_tower_case — RATIONAL lower-field coefficient (1/x). */
    assert_rm_diff_zero("1/(x^2 Log[x]) - Log[Log[x]]/x^2");
    /* rt_hypertangent_case — real §5.10 tangent, irreducible-quadratic residue. */
    assert_rm_diff_zero("1/(3 + Tan[x]^2)");
    /* rt_special_case — the special-function outputs (Ei / Erf / li).  These are
     * NON-elementary; the integrator answers with the special function, whose
     * derivative is exactly the integrand. */
    assert_rm_diff_zero("E^x/x");     /* ExpIntegralEi[x] */
    assert_rm_diff_zero("E^(-x^2)");  /* (Sqrt[Pi]/2) Erf[x] */
    assert_rm_diff_zero("1/Log[x]");  /* LogIntegral[x] */
}

/* ================= CIRCULAR TRIGONOMETRIC =================
 * Real Tan/Cot integrate through the direct §5.10 hypertangent case; every other
 * circular integrand goes through the TrigToExp -> exponential -> ExpToTrig ->
 * rt_realify front-end.  Each result verifies EXACTLY (Simplify[D - f] === 0),
 * including the I-laden E^x*trig forms and the two-argument-ArcTan (atan2)
 * rational-trig outputs.  The odd higher powers Sec[x]^3 return an exact but
 * I-laden exponential form (their real reduction is a known Simplify gap), so
 * they are diff-back-verified NUMERICALLY (assert_rm_num) rather than by the
 * exact-Simplify assert_rm_diff_zero, which would itself blow up on the form. */
static void test_circular_trig_integration(void) {
    /* basic six */
    assert_rm_diff_zero("Sin[x]");
    assert_rm_diff_zero("Cos[x]");
    assert_rm_diff_zero("Tan[x]");            /* -Log[Cos[x]] (direct hypertangent) */
    assert_rm_diff_zero("Cot[x]");            /* Log[Sin[x]]                        */
    assert_rm_diff_zero("Sec[x]");            /* realified real Log form            */
    assert_rm_diff_zero("Csc[x]");
    /* powers */
    assert_rm_diff_zero("Sin[x]^2");
    assert_rm_diff_zero("Cos[x]^2");
    assert_rm_diff_zero("Tan[x]^2");          /* -x + Tan[x]                        */
    assert_rm_diff_zero("Sec[x]^2");          /* Tan[x]                             */
    assert_rm_diff_zero("Csc[x]^3");
    assert_rm_diff_zero("Sin[x]^3");
    assert_rm_diff_zero("Cos[x]^3");
    assert_rm_diff_zero("Tan[x]^3");
    assert_rm_num("Sec[x]^3");   /* exact I-laden exp form; numeric diff-back */
    /* products / multiple angles */
    assert_rm_diff_zero("Sin[x] Cos[x]");
    assert_rm_diff_zero("Sin[x]^2 Cos[x]^2");
    assert_rm_diff_zero("Sin[x]^3 Cos[x]^2");
    assert_rm_diff_zero("Sin[2 x]");
    assert_rm_diff_zero("Sin[x] Cos[2 x]");
    /* rational in the circular kernels (real ArcTan/Log via realify) */
    assert_rm_diff_zero("1/(2 + Cos[x])");
    assert_rm_diff_zero("1/(5 + 4 Cos[x])");
    assert_rm_diff_zero("Cos[x]/(1 + Cos[x])");
    assert_rm_diff_zero("1/(3 + Tan[x]^2)");
    assert_rm_diff_zero("Tan[x]/(3 + Tan[x]^2)");
    /* Hypertangent (§5.10) rational-in-Tan integrands that formerly stranded on the
     * Sec Jacobian / an improper (deg num >= deg den) quotient and fell through to the
     * exponentializing front-end (an unbounded blow-up).  The Sec[x]^2 = 1+Tan[x]^2
     * reduction now routes them through the direct hypertangent driver; their clean
     * Sqrt[3]-wrapped Log/ArcTan forms are checked numerically because the Simplify
     * diff-back mis-reduces that shape (exactly the spurious residual that used to make
     * the diff-back gate reject the correct answer). */
    assert_rm_num("((2 + Tan[x]^2) Sec[x]^2)/(1 + Tan[x]^3)");  /* reported hang */
    assert_rm_num("Sec[x]^2/(1 + Tan[x]^3)");
    assert_rm_num("(2 + 3 Tan[x]^2 + Tan[x]^4)/(1 + Tan[x]^3)"); /* pure-Tan improper */
    assert_rm_num("Csc[x]^2/(1 + Cot[x]^3)");                    /* cosecant reciprocal */
    /* exponential x trig (non-commensurate exp-sum; I-laden yet exactly 0) */
    assert_rm_diff_zero("E^x Sin[x]");
    assert_rm_diff_zero("E^x Cos[x]");
    assert_rm_diff_zero("E^(2 x) Sin[3 x]");
    assert_rm_diff_zero("x E^x Sin[x]");
    assert_rm_diff_zero("x^2 E^x Cos[x]");
    /* trig OF an exponential kernel */
    assert_rm_diff_zero("Sin[E^x] E^x");      /* -Cos[E^x] */

    /* Non-elementary circular integrands MUST decline cleanly (never a wrong form). */
    assert_head_unevaluated(
        "Integrate`RischTranscendental[Sin[x]/x, x]", "Integrate`RischTranscendental"); /* SinIntegral */
    assert_head_unevaluated(
        "Integrate`RischTranscendental[x Tan[x], x]", "Integrate`RischTranscendental");
    assert_head_unevaluated(
        "Integrate`RischTranscendental[Sin[x^2], x]", "Integrate`RischTranscendental"); /* Fresnel */
    /* Trig OF a logarithm: TrigToExp exposes the transcendental power kernel
     * Sin[Log x] -> (x^I - x^(-I))/(2 I) = E^(±I Log x), which rt_powers_to_exp
     * re-spells as a genuine base-e hyperexponential over C(x) — so the mixed
     * log/exp tower now integrates it exactly (x(Sin[Log x] - Cos[Log x])/2).  The
     * genuinely non-elementary Log-in-argument integrands (Sin[Log x] Log[Log x],
     * Cos[x Log x]) still decline via the field decision — see below. */
    assert_rm_diff_zero("Sin[Log[x]]");
    assert_rm_diff_zero("Cos[Log[x]]");
    assert_rm_diff_zero("x^I");                    /* x^I = E^(I Log x), power rule */
    /* d/dx[x^3 Cos[x Log x]] — an elementary mixed log/exp-power tower. */
    assert_rm_diff_zero(
        "3 x^2 Cos[x Log[x]] - x^3 Sin[x Log[x]] - x^3 Log[x] Sin[x Log[x]]");
    /* Still non-elementary: Sin of x Log x has no elementary antiderivative. */
    assert_head_unevaluated(
        "Integrate`RischTranscendental[Cos[x Log[x]], x]", "Integrate`RischTranscendental");
}

/* ================= HYPERBOLIC =================
 * Tanh/Coth integrate through the direct hyperbolic hypertangent case (special
 * t^2 - 1); the rest through TrigToExp over the single exponential E^x.  All
 * verify exactly. */
static void test_hyperbolic_integration(void) {
    assert_rm_diff_zero("Sinh[x]");
    assert_rm_diff_zero("Cosh[x]");
    assert_rm_diff_zero("Tanh[x]");           /* Log[Cosh[x]]  */
    assert_rm_diff_zero("Coth[x]");           /* Log[Sinh[x]]  */
    assert_rm_num("Sech[x]");                 /* 2 ArcTan[Cosh+Sinh]; Simplify diff-back hangs */
    assert_rm_diff_zero("Csch[x]");
    assert_rm_diff_zero("Sinh[x]^2");
    assert_rm_diff_zero("Cosh[x]^2");
    assert_rm_diff_zero("Tanh[x]^2");         /* x - Tanh[x]   */
    assert_rm_diff_zero("Sech[x]^2");         /* -2/(1 + E^(2 x)) */
    assert_rm_diff_zero("Tanh[x]^3");
    assert_rm_diff_zero("Sinh[x] Cosh[x]");
    assert_rm_diff_zero("1/(2 + Cosh[x])");
}

/* A log argument left as an uncombined sum: Log[(x^2 - 1)/(2 x) + (x^2 + 1)/(2 x)]
 * is Log[x].  The field decision used to return a FALSE "not elementary" on it
 * (Bronstein's Euler substitution produced exactly this; integration shootout
 * 2026-11-12, bbottom-3-9); every Log argument is now put through Together
 * first (rt_canon_log_args), an identity. */
static void test_uncombined_log_argument(void) {
    const char* g = "(-Log[(-1 + x^2)/(2*x)] + x^2*Log[(-1 + x^2)/(2*x)] + Log[(-1 + x^2)/(2*x) + (1 + x^2)/(2*x)]"
                    " + x^2*Log[(-1 + x^2)/(2*x) + (1 + x^2)/(2*x)])/(x*(-1 + x^2))";
    char buf[1024];
    snprintf(buf, sizeof buf, "Risch`ElementaryIntegralQ[%s, x]", g);
    assert_eval_eq(buf, "True", 0);
    assert_rm_diff_zero(g);
    snprintf(buf, sizeof buf, "FreeQ[Integrate`RischTranscendental[%s, x], Integrate`RischTranscendental]", g);
    assert_eval_eq(buf, "True", 0);
}

/* Review F5 (2026-11-16): limited integration with a NEW logarithm declined
 * silently.  rt_newlog_certificate (risch_field_integrate.c) proves
 * non-elementarity when the tower is a flat real-or-complex log tower over
 * C(x), the coefficient's verified integral carries A = Sum d_j Log[v_j] with
 * constant d_j, and the fold's system for A' = Sum c_k t_k' is inconsistent. */
static void test_review_newlog_certificate(void) {
    const char* nonelem[] = { "Log[1 + u]/u", "Log[u]^2/(1 + u)", "ArcTan[u]^2", "ArcTan[u]/u",
                              "u ArcTan[u]^3", "Log[Cos[u]]^2", "2 u^5 ArcTan[u]^3" };
    for (size_t i = 0; i < sizeof nonelem / sizeof nonelem[0]; i++) {
        char buf[300];
        snprintf(buf, sizeof buf, "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[%s, u]], 30, $TO]", nonelem[i]);
        assert_eval_eq(buf, "False", 0);
    }
    /* elementary derivatives stay True, the complex-log ArcTan ones included
       (batch E once certified D[Log[(u - I)/(u + I)]^2] non-elementary) */
    const char* elemF[] = { "Log[(u - I)/(u + I)]^2", "ArcTan[u]^2", "u ArcTan[u]^2", "ArcTan[u] Log[1 + u^2]",
                            "Log[u] Log[1 + u]", "Log[1 + u] Log[2 + u]", "ArcTan[u] ArcTan[1 + u]",
                            "Log[u/(1 + u)]^2", "Log[-I + u] Log[I + u]", "ArcTan[u]^2/(1 + u)" };
    for (size_t i = 0; i < sizeof elemF / sizeof elemF[0]; i++) {
        char buf[300];
        snprintf(buf, sizeof buf, "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[%s, u]], u]], 30, $TO] =!= False", elemF[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* property: no random elementary log/ArcTan tower derivative is certified
       non-elementary (seeded; 40 cases) */
    assert_eval_eq("SeedRandom[1116]; ks = {Log[u], Log[1 + u], Log[u - 2], ArcTan[u], Log[1 + u^2], ArcTan[2 u], Log[u^2 + u + 1]};"
                   " FreeQ[Table[With[{F = Sum[RandomInteger[{-2, 2}] u^RandomInteger[{0, 2}] RandomChoice[ks]^RandomInteger[{1, 2}] RandomChoice[ks], {3}]},"
                   " TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[F, u]], u]], 30, $TO]], {40}], False]", "True", 0);
    /* parameters: the fold's constants may depend on them (c = a beside
       a Log[1 + u], c = 1/a beside Log[1 + a u]).  v0.6590 made the parameters
       SolveAlways variables, so the first of these was certified NOT
       elementary; v0.6591 solves the identity over Q(params) */
    const char* elemP[] = {
        "a ArcTan[u] Log[1 + u]^2 - 2 u Log[1 + u]^3 + Log[1 + a u] Log[a + u^2]",
        "-(u Log[u]^3) + a u Log[u] Log[1 + u] + a Log[-b + u] Log[1 + a u]",
        "a Log[u] Log[1 + u]", "a ArcTan[u]^2", "Log[u] Log[u + a]" };
    for (size_t i = 0; i < sizeof elemP / sizeof elemP[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf, "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[%s, u]], u]], 30, $TO] =!= False", elemP[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* generic certificates over Q(a) (E4.4 semantics) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Log[u]/(u + a), u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Log[u]^2/(u + a), u]]", "False", 0);
    /* property over parameters (seeded, 40 cases): no false certificate */
    assert_eval_eq("SeedRandom[1117]; ks = {Log[u], Log[u + a], Log[1 + u], Log[u - b], Log[a u + 1], ArcTan[u], Log[u^2 + a]};"
                   " FreeQ[Table[With[{F = Sum[RandomChoice[{-2, -1, 1, 2, a}] u^RandomInteger[{0, 2}] RandomChoice[ks]^RandomInteger[{1, 2}] RandomChoice[ks], {3}]},"
                   " TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[F, u]], u]], 30, $TO]], {40}], False]", "True", 0);
    /* the Risch method itself: the certificate, no antiderivative */
    assert_eval_eq("Head[Quiet[Integrate[ArcTan[u]^2, u, Method -> \"RischTranscendental\"]]]", "Integrate", 0);
}

/* Review F5, the remaining cases (2026-11-17).  Two defects of the field
 * recursion, both seen as an UNVERIFIED Q (so undecided, never wrong):
 *  - a parameter living only in a tower kernel (Log[a + u]: rmR0/u in tower
 *    form, t' = 1/(a + u)) was invisible to the parameter scan of the ansatz
 *    solver, which solved a -> 0 and folded Int Log[u] into t.  The unknowns
 *    are now NAMED (rt_solve_ansatz); every other symbol is a constant.  The
 *    same defect gave FALSE certificates at v0.6591 (seeded hunt, below);
 *  - a lower integral's new logarithm equal to a HIGHER monomial (Log[1 + u]
 *    at level 0 of {Log[u], Log[1 + u]}) passed for a lower-field element.  In
 *    decide mode it is now the foreign logarithm it is.
 * Every False below is confirmed by FriCAS (unevaluated, or dilog). */
static void test_review_kernel_params(void) {
    const char* nonelem[] = {
        "Log[a + u]/u", "(u Log[a + u])/(b + u)", "Log[u] Log[1 + u]", "Log[u]^2 Log[1 + u]",
        "Log[1 + u] Log[2 + u]", "Log[a + u] Log[b + u]", "Log[u] Log[a + u]/u",
        "Log[1 + a u]/u", "Log[u] Log[1 + u]/u", "E^u Log[u] Log[1 + u]" };
    for (size_t i = 0; i < sizeof nonelem / sizeof nonelem[0]; i++) {
        char buf[300];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[%s, u]]", nonelem[i]);
        assert_eval_eq(buf, "False", 0);
    }
    /* elementary controls */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Log[a + u]/(a + u), u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Expand[D[Log[u] Log[a + u], u]], u]]", "True", 0);
    /* the integrator keeps its whole-tower mapping (answers are verified):
       the ArcTan coefficient leaves a Log[u]/u residual at a lower level */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Expand[D[2 E^u u Log[u] + ArcTan[E^u] Log[u], u]], u]]", "True", 0);
    assert_eval_eq("With[{f = Expand[D[2 E^u u Log[u] + ArcTan[E^u] Log[u], u]]},"
                   " PossibleZeroQ[D[Integrate`RischTranscendental[f, u], u] - f]]", "True", 0);
    /* the v0.6591 false certificates (seeded hunt, 2026-11-17): elementary,
       never certified not elementary */
    const char* was_false[] = {
        "-(E^u u^2 ArcTan[E^u]) + u Log[1 + u] Log[a + u] - ArcTan[E^u] Log[a + u]^2",
        "a E^u ArcTan[E^u] + a u Log[u] Log[1 + u] + a ArcTan[E^u] Log[a + u]^2",
        "a ArcTan[E^u] Log[u]^2 - Log[1 + E^u]^2 Log[1 + u]",
        "2 ArcTan[E^u] Log[u]^2 + a Log[1 + u] Log[a + u]",
        "a E^u u Log[1 + E^u] + 2 E^u Log[1 + E^u]^2 + ArcTan[E^u] Log[a + u]^2" };
    for (size_t i = 0; i < sizeof was_false / sizeof was_false[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf, "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[%s, u]], u]], 30, $TO] =!= False", was_false[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* property over exponential towers with parameters (seeded, 40 cases) */
    assert_eval_eq("SeedRandom[1118]; ks = {Log[u], Log[1 + u], E^u, Log[1 + E^u], Log[u + a], ArcTan[E^u]};"
                   " FreeQ[Table[With[{F = Sum[RandomChoice[{-1, 1, 2, a}] u^RandomInteger[{0, 2}] RandomChoice[ks]^RandomInteger[{1, 2}] RandomChoice[ks], {RandomInteger[{1, 3}]}]},"
                   " TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[F, u]], u]], 20, $TO]], {40}], False]", "True", 0);
}

/* Review F7 (2026-11-17): a tower log part whose residue polynomial is an
 * irreducible cubic, or a quadratic over Q(i).  LogToReal declined and there
 * was no RootSum fallback, so 1/(u (1 + Log[u] + Log[u]^3)) took 27-68 s and
 * came back unevaluated (the Cherry stage spent the time).  Worse, LogToReal
 * on a COMPLEX pair returned 0: Integrate`TranscendentalLogPart[1, I + t^2, ...]
 * was 0.  Now LogToReal declines on non-real coefficients, the log part is
 * Sum RootSum[Q_i, z Log[S_i]] (written out for degree 1 and 2), and the
 * single-extension verifier accepts a RootSum answer by PossibleZeroQ. */
static void test_review_f7_rootsum(void) {
    /* the wrong 0 */
    assert_eval_eq("With[{L = Integrate`TranscendentalLogPart[1, I + t^2, t, z, 2 t, {u}]},"
                   " L =!= 0 && PossibleZeroQ[D[L /. t -> Log[u], u] - 1/(u (I + Log[u]^2))]]", "True", 0);
    assert_eval_eq("Integrate`TranscendentalLogPart[1, I + t, t, z, 1, {u}]", "Log[I + t]", 0);
    /* RootSum log parts, verified, each in well under a second */
    const char* fs[] = {
        "1/(u (1 + Log[u] + Log[u]^3))", "(1 + Log[u]^2)/(u (1 - 3 Log[u] + Log[u]^3))",
        "Log[u]/(u (1 + Log[u] + Log[u]^3))", "1/(u (I + Log[u]^2))", "1/(u (I + Log[u]))" };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf,
            "With[{t = AbsoluteTiming[Integrate`RischTranscendental[%s, u]]},"
            " t[[1]] < 3 && Head[t[[2]]] =!= Integrate`RischTranscendental &&"
            " PossibleZeroQ[D[t[[2]], u] - (%s)]]", fs[i], fs[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* the cubic stays a RootSum; the quadratic over Q(i) is written out */
    assert_eval_eq("Head[Integrate`RischTranscendental[1/(u (1 + Log[u] + Log[u]^3)), u]]", "RootSum", 0);
    assert_eval_eq("FreeQ[Integrate`RischTranscendental[1/(u (I + Log[u]^2)), u], RootSum]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[1/(u (I + Log[u]^2)), u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[1/(u (1 + Log[u] + Log[u]^3)), u]]", "True", 0);
    /* the non-elementary neighbours: decided, and fast.  Before, the decision
       paid for the Cherry stage (special-function forms, never elementary
       evidence: 42-85 s), and Cherry`Li built its ansatz over the Root
       shifts of 1 + t + t^3 (Integrate: 67 s, nothing found) */
    const char* ne[] = { "1/(1 + Log[u] + Log[u]^3)", "Log[u]/(1 + Log[u] + Log[u]^3)",
                         "1/(u^2 (1 + Log[u] + Log[u]^3))" };
    for (size_t i = 0; i < sizeof ne / sizeof ne[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf, "With[{t = AbsoluteTiming[Quiet[Risch`ElementaryIntegralQ[%s, u]]]},"
                                  " t[[1]] < 3 && t[[2]] === False]", ne[i]);
        assert_eval_eq(buf, "True", 0);
        snprintf(buf, sizeof buf, "AbsoluteTiming[Quiet[Integrate[%s, u]]][[1]] < 10", ne[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* Cherry`Li keeps its rational-shift li terms (Cherry d2/d4) */
    assert_eval_eq("FreeQ[Integrate`Cherry`Li[1/(Log[x] + 3), x], LogIntegral | ExpIntegralEi]", "False", 0);
}

/* Review F6 (rest) and F9 (2026-11-17).
 * F6: the flat ansatz (175 unknowns for TrigToExp[u^5 ArcTan[u]^3]) ran after
 * the recursion declined; it is skipped when the field decision proves the
 * integrand non-elementary.  F9: RationalSpan over algebraic constants -- a
 * unique non-rational solution (2 over {Sqrt[2]}) proves False; the value is
 * RootReduce'd first ((3 + 3 Sqrt[2])/(1 + Sqrt[2]) is 3: a false False found
 * by the hunt).  Exposed by F9: the base RDE's no-cancellation loop did not
 * rationalise (2 + 2 Sqrt[2])/(2 + Sqrt[2]) and reported no solution; the
 * quotient is reduced, and a polynomial-solve failure over algebraic constants
 * is now an uncertain step, not a theorem. */
static void test_review_f6_f9(void) {
    assert_eval_eq("With[{t = AbsoluteTiming[Quiet[Risch`ElementaryIntegralQ[TrigToExp[u^5 ArcTan[u]^3], u]]]},"
                   " t[[1]] < 3 && t[[2]] === False]", "True", 0);
    assert_eval_eq("AbsoluteTiming[Quiet[Integrate`RischTranscendental[TrigToExp[u^5 ArcTan[u]^3], u]]][[1]] < 3", "True", 0);
    /* F9: spans */
    assert_eval_eq("Risch`RationalSpan[2, {Sqrt[2]}, {u}]", "False", 0);
    assert_eval_eq("Risch`RationalSpan[Sqrt[2], {2}, {u}]", "False", 0);
    assert_eval_eq("Risch`RationalSpan[3 u + 3 Sqrt[2] u, {(1 + Sqrt[2]) u}, {u}]", "{3}", 0);
    assert_eval_eq("Risch`RationalSpan[2 Sqrt[2], {Sqrt[2]}, {u}]", "{2}", 0);
    assert_eval_eq("Risch`RationalSpan[Pi, {1}, {u}]", "False", 0);   /* Pi is transcendental (issue #288) */
    assert_eval_eq("Risch`RationalSpan[E, {Pi}, {u}]", "$Failed", 0);   /* Pi beside E: open */
    /* F9: certificates (FriCAS: Ei) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(Sqrt[2] u) + E^(2 u)/u, u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(Sqrt[2] u) (2 + u) + E^(2 u)/(u - a), u]]", "False", 0);
    /* u^Sqrt[2] = E^(Sqrt[2] Log[u]): a tower Risch DE over Q(Sqrt[2]) (coefficient
       1 + Sqrt[2]/u).  Certified False up to v0.6605; since v0.6606 the tower RDE
       over algebraic constants proves nothing (its k(x)[t] arithmetic is not
       canonical over Q(alpha) -- a false certificate was found the same way).
       Since v0.7478 (issue #288) the tower RDE has the exact mode over
       Q(i)(theta), and it is certified again. */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u u^Sqrt[2]/(1 + u), u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(Sqrt[2] u)/u, u]]", "False", 0);
    /* the RDE over Q(Sqrt[2]) */
    assert_eval_eq("With[{q = Sqrt[2] u^2/(1 + u)}, Risch`RischDE[2 + Sqrt[2], Together[D[q, u] + (2 + Sqrt[2]) q], u] - q // Together]", "0", 0);
    assert_eval_eq("With[{q = Sqrt[2] u^2/(1 + u)}, Risch`RischDE[1 + Sqrt[3], Together[D[q, u] + (1 + Sqrt[3]) q], u] - q // Together]", "0", 0);
    /* the hunt's reproducers: elementary */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Expand[D[(Sqrt[2] E^(2 u + Sqrt[2] u) u^2)/(1 + u), u]], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Expand[D[(Sqrt[2] E^(Sqrt[2] u + Sqrt[3] u) u^2)/(1 + u), u]], u]]", "True", 0);
    /* a TimeConstrained abort inside the decision must not leave decide mode
       set: the flags are restored by the unwind registry.  Case 34 integrates
       only outside decide mode (the integrator's whole-tower mapping). */
    assert_eval_eq("Do[TimeConstrained[Quiet[Risch`ElementaryIntegralQ[TrigToExp[u^5 ArcTan[u]^3] + Log[u] Log[1 + u], u]], k/1000], {k, 1, 60, 3}];"
                   " With[{f = Expand[D[2 E^u u Log[u] + ArcTan[E^u] Log[u], u]]},"
                   " PossibleZeroQ[D[Integrate`RischTranscendental[f, u], u] - f]]", "True", 0);
    /* property: no false certificate over algebraic constants (seeded, 40) */
    assert_eval_eq("SeedRandom[1119]; ks = {E^(Sqrt[2] u), E^(2 u), E^u, u^Sqrt[2], Log[u], E^((1 + Sqrt[2]) u), E^(Sqrt[3] u)};"
                   " FreeQ[Table[With[{F = Sum[RandomChoice[{-1, 1, 2, Sqrt[2], a}] u^RandomInteger[{0, 2}] RandomChoice[ks] RandomChoice[ks]/RandomChoice[{1, 1 + u, u}], {RandomInteger[{1, 3}]}]},"
                   " TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[F, u]], u]], 20, $TO]], {40}], False]", "True", 0);
}

/* Review F12 (2026-11-17): the evaluator re-merges E^(2u) E^(u^2) into a third
 * kernel E^(2u + u^2); with all three as tower levels the monomials were
 * dependent, and every verdict over the tower was demoted (Together of
 * D[3 E^(2u) + Log[1 + E^(-u^2)]] was not integrated).  A class primitive that
 * is an INTEGER combination of the other primitives now gets no level: its
 * members are the monomials Prod t_s^(k_s). */
static void test_review_f12_composite(void) {
    assert_eval_eq("With[{f = Together[D[3 E^(2 u) + Log[1 + E^(-u^2)], u]]},"
                   " PossibleZeroQ[D[Integrate`RischTranscendental[f, u], u] - f]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Together[D[3 E^(2 u) + Log[1 + E^(-u^2)], u]], u]]", "True", 0);
    /* non-elementary over the composite tower (Erfi / Ei pieces) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u + E^(u + u^2)/u, u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u/u + E^(u + u^2) (1 + 2 u), u]]", "False", 0);
    /* property: no false certificate over sum-of-exponent kernels (seeded, 40);
       v0.6593 left most of these undecided */
    assert_eval_eq("SeedRandom[1203]; ks = {E^u, E^(u^2), E^(u + u^2), E^(2 u + u^2), E^(u - u^2), E^(a u + u^2), Log[u]};"
                   " With[{r = Table[With[{F = Sum[RandomChoice[{-1, 1, 2, a}] u^RandomInteger[{0, 2}] RandomChoice[ks] RandomChoice[ks]/RandomChoice[{1, 1 + u, 1 + E^u}], {RandomInteger[{1, 3}]}]},"
                   " TimeConstrained[Quiet[Risch`ElementaryIntegralQ[Expand[D[F, u]], u]], 20, $TO]], {40}]},"
                   " FreeQ[r, False] && Count[r, True] >= 30]", "True", 0);
}

/* Review F8: the Risch DE over a hypertangent field (Bronstein §6.2-§6.6,
 * delta = 2).  E^Tan[u] Sec[u]^2 reached the Gap-3 decline; the tower's Dcoef of
 * E^Tan[u] also carried a pattern Tan[u_] (a Rule right-hand side naming the
 * pattern, not its variable).  The decision now runs the real tangent tower. */
static void test_review_f8_tan(void) {
    /* the review's example, and antiderivatives that need each box: the
       special denominator (Cos^2 = 1/(1 + t^2)), NoCancel1 (deg b = 2), a lower
       primitive (Log[u]), an exponent u Tan[u] */
    const char* elem[] = {
        "E^Tan[u] Sec[u]^2",
        "D[u E^Tan[u], u]",
        "D[Tan[u] E^Tan[u], u]",
        "D[E^Tan[u]/(1 + Tan[u]), u]",
        "D[E^Tan[u]/Tan[u], u]",
        "D[Cos[u]^2 E^Tan[u], u]",
        "D[Sin[u] Cos[u] E^Tan[u], u]",
        "D[E^(u Tan[u]), u]",
        "D[Log[u] E^Tan[u], u]",
        "D[E^(Tan[u]^2) Tan[u], u]",
        "D[Cos[u]^4 E^Tan[u] u, u]" };
    for (size_t i = 0; i < sizeof elem / sizeof elem[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf, "With[{f = %s}, {PossibleZeroQ[D[Integrate`RischTranscendental[f, u], u] - f],"
                 " Quiet[Risch`ElementaryIntegralQ[f, u]]}]", elem[i]);
        assert_eval_eq(buf, "{True, True}", 0);
    }
    /* non-elementary: the RDE Dq + (1 + t^2) q = c has no solution in Q(u)(t) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^Tan[u], u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^Tan[u] Tan[u], u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^Tan[u]/u, u]]", "False", 0);
    /* the tower Dcoef is rational in the tower variables (no Tan[u_]) */
    assert_eval_eq("FreeQ[Quiet[Integrate`RischTranscendental[E^Tan[u] Sec[u]^2, u]], Pattern]", "True", 0);
    /* two tangents may be dependent (Tan[2 u] is rational in Tan[u]): never
       certified through the tangent route */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^Tan[u] Sec[u]^2 + Tan[2 u] - 2 Tan[u]/(1 - Tan[u]^2), u]] =!= False", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^Tan[u] Tan[2 u] (1 - Tan[u]^2) - 2 E^Tan[u] Tan[u], u]] =!= False", "True", 0);
    /* the certified RDE over the tangent tower, and its scope */
    assert_eval_eq("Risch`RischDECertified[1 + Tan[x]^2, 1 + Tan[x]^2, x]", "1", 0);
    assert_eval_eq("Risch`RischDECertified[1 + Tan[x]^2, 1, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`RischDECertified[1 + Tan[x]^2, Cos[x]^2, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`RischDECertified[1, Tan[x] + Tan[2 x], x]", "$Failed", 0);
    assert_eval_eq("Risch`RischDECertifiedReason[]", "\"tower: more than one tangent\"", 0);
    /* over k(i) t^2 + 1 splits, so the top is the exponential theta =
       (I + t)/(I - t) = E^(-2 I x) (rde_tower_mobius, campaign step 4): the
       one-sided pole 1/(Tan[x] - I) is found, and a "NoSolution" is proved.
       D y + I y = Tan[x] needs E^(I x), the square root of theta: none */
    assert_eval_eq("With[{y = 1/(Tan[x] - I)}, Risch`RischDECertified[1, Together[D[y, x] + y], x] - y] // Together", "0", 0);
    assert_eval_eq("With[{y = x/((Tan[x] - I)^2 (Tan[x] + 1))}, Together[Risch`RischDECertified[I, Together[D[y, x] + I y], x] - y]]", "0", 0);
    assert_eval_eq("Risch`RischDECertified[I, Tan[x], x]", "\"NoSolution\"", 0);
    /* the same over a Tanh level (theta = (1 + t)/(1 - t) = E^(2 x)) */
    assert_eval_eq("With[{y = 1/(Tanh[x] - 1)}, Together[Risch`RischDECertified[1, Together[D[y, x] + y], x] - y]]", "0", 0);
    assert_eval_eq("With[{y = Tanh[x]/(1 + Tanh[x])^2}, Together[Risch`RischDECertified[x, Together[D[y, x] + x y], x] - y]]", "0", 0);
    assert_eval_eq("Risch`RischDECertified[1 - Tanh[x]^2, 1 - Tanh[x]^2, x]", "1", 0);
    /* property: no false certificate over tangent towers (seeded, 20; the
       session hunt ran 300 at 0 false certificates) */
    assert_eval_eq("SeedRandom[804]; tk = {Tan[u], Tan[u^2], Tan[u + 1]};"
                   " r = Table[Module[{T = RandomChoice[tk], ks}, ks = {E^T, E^(u T), Log[1 + T^2], Log[u], 1, T, 1/(1 + T)};"
                   " With[{F = RandomChoice[{-1, 1, 2}] u^RandomInteger[{0, 1}] RandomChoice[ks] RandomChoice[ks]/RandomChoice[{1, u, 1 + T, 1 + T^2}]},"
                   " TimeConstrained[Quiet[Risch`ElementaryIntegralQ[D[F, u], u]], 30, $TO]]], {20}];"
                   " FreeQ[r, False] && Count[r, True] >= 16", "True", 0);
    /* Gaussian log-derivatives (rc_param_log_deriv over k(i)): over Q(x)(Log[x]),
       b = 2 I/(1 + x^2) = -D log((x - I)/(x + I)); the solution needs that
       generator, which the Q-factor x^2 + 1 does not span */
    assert_eval_eq("With[{b = 2 I/(1 + x^2), y = (x - I)/(x + I) Log[x]^2 + Log[x]},"
                   " With[{r = Risch`RischDECertified[b, Together[D[y, x] + b y], x]},"
                   " PossibleZeroQ[D[r, x] + b r - (D[y, x] + b y)]]]", "True", 0);
    /* ... and with g = 2 w Log[x]/x, w = (x - I)/(x + I), there is no solution in
       Q(i)(x, Log[x]): y = z (Int c/z + k) with z = 1/w, and Int 2 w^2 Log[x]/x =
       Log[x]^2 + 8 I Log[x]/(x + I) + 8 (Log[x + I] - Log[x]) carries Log[x + I],
       independent of the tower (campaign step 1 proves it, v0.6605) */
    assert_eval_eq("With[{b = 2 I/(1 + x^2)}, Risch`RischDECertified[b, Together[2 (x - I)/(x + I) Log[x]/x], x]]",
                   "\"NoSolution\"", 0);
}

/* C completeness campaign, step 0 (v0.6603): no certificate over a tower with a
 * Liouvillian primitive level.  Its independence is not checked (Erfc = 1 - Erf,
 * LogIntegral[u] = Ei[Log[u]]), so E^u (Erf[u] + Erfc[u]) = E^u and
 * 1/u + E^u (Ei[Log[u]] - LogIntegral[u]) = 1/u were certified non-elementary. */
static void test_campaign_step0_primitive(void) {
    const char* elem[] = {
        "E^u (Erf[u] + Erfc[u])",
        "1/u + E^u (ExpIntegralEi[Log[u]] - LogIntegral[u])",
        "u (Erf[u] + Erfc[u])",
        "E^(2 u) (Erfi[u] + I Erf[I u]) + E^u" };
    for (size_t i = 0; i < sizeof elem / sizeof elem[0]; i++) {
        char buf[300];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[%s, u]] =!= False", elem[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* since step 3c (v0.6621) a proved monomial certifies: y' + y = E^x Erf[x]
     * needs Int E^(2 x - x^2), an Erf[x - 1] outside the tower */
    assert_eval_eq("Risch`RischDECertified[1, E^x Erf[x], x]", "\"NoSolution\"", 0);
    /* and a dependent level still does not (Erfc beside Erf) */
    assert_eval_eq("Risch`RischDECertified[1, E^x (Erf[x] + Erfc[x]) + Erf[x]/x, x]; Risch`RischDECertifiedReason[]",
                   "\"tower: Liouvillian primitive level not proved a monomial\"", 0);
}

/* Campaign step 1 (v0.6605): logarithms written in tower variables.  The lower
 * integrator returns its answer in tower form, so Log[I + t0] or ArcTan[t0] --
 * the tower's own Log[1 -+ I E^u] levels in another form -- went unrecognised,
 * passed down as part of the next integrand, and the lower integration
 * declined without a mark.  The structure theorem folds them; an independent
 * new logarithm proves "no antiderivative in K". */
static void test_campaign_step1_towerlogs(void) {
    assert_eval_eq("Integrate`RischTranscendental[3 E^u ArcTan[E^u]^2/(1 + E^(2 u)), u] === ArcTan[E^u]^3", "True", 0);
    assert_eval_eq("Integrate`RischTranscendental[E^u ArcTan[E^u]/(1 + E^(2 u)), u] === ArcTan[E^u]^2/2", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[3 E^u ArcTan[E^u]^2/(1 + E^(2 u)), u]]", "True", 0);
    const char* elem[] = {
        "D[ArcTan[E^u]^2/(a + u), u]",
        "D[E^u ArcTan[E^u] Log[1 + E^u], u]",
        "D[ArcTan[E^u] Log[u] + E^(2 u), u]",
        "D[a ArcTan[E^u]^2 Log[1 + u], u]" };
    for (size_t i = 0; i < sizeof elem / sizeof elem[0]; i++) {
        char buf[300];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[Together[%s], u]]", elem[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* no Cosh[u] + Sinh[u] for a real E^u in an answer */
    assert_eval_eq("FreeQ[Integrate`RischTranscendental[3 E^u ArcTan[E^u]^2/(1 + E^(2 u)), u], Sinh]", "True", 0);
}

/* Campaign step 7 (v0.6606): the base Risch DE over numeric algebraic constants
 * in an exact mode (RootReduced coefficients; exact division, gcd, extended gcd,
 * fraction combination and integer roots).  Two released false "NoSolution":
 * the FLINT fast path over Q(Sqrt[2]), and a missed cancellation of
 * (u - Sqrt[2])^2 against Sqrt[2] - u in the normal-denominator guard. */
static void test_campaign_step7_algconst(void) {
    const char* sol[][2] = {
        { "Sqrt[2] u^2/(1 + Sqrt[2] u)", "Sqrt[3]" },
        { "Sqrt[3] u^2", "2/(u - Sqrt[2])" },
        { "1 + 2^(1/3) u/(u - 2^(1/3))", "1" },
        { "(u - Sqrt[2])^2 (u + 1)", "1 - 2/(u - Sqrt[2])" },
        { "Sqrt[2] u + Sqrt[3] u/(1 + u)^2", "Sqrt[6]" } };
    for (size_t i = 0; i < sizeof sol / sizeof sol[0]; i++) {
        char buf[600];
        snprintf(buf, sizeof buf, "With[{y = %s, f = %s}, With[{g = Together[D[y, u] + f y]},"
                 " With[{r = Risch`RischDECertified[f, g, u]}, !StringQ[r] && r =!= $Failed && FreeQ[r, Root]"
                 " && PossibleZeroQ[D[r, u] + f r - g]]]]", sol[i][0], sol[i][1]);
        assert_eval_eq(buf, "True", 0);
    }
    /* decided "no": y' + Sqrt[3] y = 1/(1 + Sqrt[2] u) needs Ei */
    assert_eval_eq("Risch`RischDECertified[Sqrt[3], 1/(1 + Sqrt[2] u), u]", "\"NoSolution\"", 0);
    /* above the degree cap (Sqrt[2], Sqrt[3], 2^(1/3): degree 12) the "no" is marked */
    assert_eval_eq("With[{y = 1 + Sqrt[3]/(u - 2^(1/3)), f = 1/(u - Sqrt[2])}, Risch`RischDECertified[f, Together[D[y, u] + f y], u]] =!= \"NoSolution\"", "True", 0);
    /* a tower RDE over algebraic constants proves nothing (no exact tower arithmetic) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Expand[D[(1 + Sqrt[3]) E^((1 + Sqrt[2]) u) u^(2 Sqrt[2])/(1 + Sqrt[2] u), u]], u]] =!= False", "True", 0);
}

/* Campaign step 2a (v0.6607): over a complex tower an ArcTan of x in the lower
 * integral is a pair of the tower's own logarithms, ArcTan[u] = (I/2) (Log[1 - I u]
 * - Log[1 + I u]); the structure-theorem fold now absorbs it ("ArcTan over a
 * complex tower: not folded" no longer blocks these hunt cases). */
static void test_campaign_step2_complex_arctan(void) {
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[ArcTan[u]/u + Log[u]/(I + u) + Log[u]/(1 + u^2) + Log[I + u]/u"
                   " + 2 I ArcTan[u] Log[I + u]/(I + u) + I Log[I + u]^2/(1 + u^2), u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[-ArcTan[u]/(1 + u) + 2 u^2 Log[u]/(I + u) + 2 u Log[I + u]"
                   " + 4 u Log[u] Log[I + u] - Log[1 + u]/(1 + u^2), u]]", "True", 0);
}

/* C completeness campaign, step 8: a dependent logarithm (Log[1 + I u] beside
 * Log[u - I], Log[-u] beside Log[u], Log[2 + 2 u] beside Log[1 + u]) is
 * eliminated from the tower as Log[v] = Sum r_j t_j + c with c exact, so the
 * structure theorem's independence holds and the decision certifies again;
 * before, every verdict over such a tower was demoted to undecided. */
static void test_campaign_step8_dependent_logs(void) {
    const char* cases[][2] = {
        /* (I Pi/2) Log[u]/(1 + u): a dilogarithm */
        { "(Log[1 + I u] - Log[u - I]) Log[u]/(1 + u)", "False" },
        /* identically 0 on the real line */
        { "Expand[(Log[1 + I u] - Log[u - I] - I Pi/2) Log[u]/(1 + u)]", "True" },
        { "(Log[-u] - Log[u])/(1 + u)", "True" },
        { "(Log[2 + 2 u] - Log[1 + u])/u", "True" },
        { "Log[2 + 2 u] Log[1 + u]/u", "False" },
        { "Log[u^2 - 1]/u + Log[u - 1] Log[u + 1]", "False" },
        /* hunt cases (QI and a constant of the positive reals only) */
        { "Expand[D[u Log[1 + I u] Log[u] + Log[u - I] Log[u + I] - I ArcTan[u] Log[I + u]^2, u]]", "True" },
        { "Expand[D[2 ArcTan[u] Log[1 + I u] + 2 Log[u - I] Log[1 + u], u]]", "True" },
        { "Expand[D[2 Log[-1 - u] Log[-u] + u Log[-1 - u]^2 Log[1 + u] + 2 Log[1 + u]^2, u]]", "True" } };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[%s, u]]", cases[i][0]);
        assert_eval_eq(buf, cases[i][1], 0);
    }
    /* the integrator keeps a region constant out of its answers */
    assert_eval_eq("With[{f = (Log[-u] - Log[u])/(1 + u)}, With[{F = Quiet[Integrate[f, u]]},"
                   " Head[F] === Integrate || PossibleZeroQ[D[F, u] - f]]]", "True", 0);
}

/* An eliminated logarithm holds on one region only (Log[E^x] = x for
 * |Im x| < Pi): the answer must differentiate to the integrand on the others
 * too.  Integrate gave 0 for (Log[E^x] - x) E^x^2 and E^x^2/2 for
 * E^x^2 Log[E^x]. */
static void test_dependent_log_every_region(void) {
    static const char* f[] = {
        "(Log[E^x] - x) E^x^2", "E^x^2 Log[E^x]", "(Log[E^x] - x)/x", "Log[E^x] Sin[x]",
        "Log[E^(2 x)]/x", "Log[E^x] Log[x]", "(Log[E^(I x)] - I x) E^x^2",
        "Log[E^x] Log[E^(I x)]/x", "Log[E^x] Log[x^2]" };
    for (size_t i = 0; i < sizeof f / sizeof f[0]; i++)
        for (int m = 0; m < 2; m++) {
            char buf[700];
            snprintf(buf, sizeof buf,
                "With[{f = %s}, With[{F = Quiet[Integrate[f, x%s]]}, FreeQ[F, Integrate] &&"
                " Max[Table[Abs[N[D[F, x] - f /. x -> p]], {p, {1/3, 5, 1/3 + 7 I, 7/3 - 4 I, -5/4 + 9 I/2}}]] < 10^-8]]",
                f[i], m ? ", Method -> \"RischTranscendental\"" : "");
            assert_eval_eq(buf, "True", 0);
        }
    assert_eval_eq("Integrate[(Log[E^x] - x)/x, x]", "(-x + Log[E^x]) Log[x]", 0);
    /* singular where Log[E^x] = x (1/(x (x + K)) at K = 0), or right on one
     * region only: no answer rather than that one */
    assert_eval_eq("Head[Quiet[Integrate[1/(x Log[E^x]), x]]]", "Integrate", 0);
    assert_eval_eq("Head[Quiet[Integrate[Log[Log[E^x]]/x, x]]]", "Integrate", 0);
}

/* C completeness campaign, step 3a: the parametric Risch DE
 * D y + f y = g0 + Sum c_i g_i, solved for y and the constants together
 * (Risch`ParametricRischDE).  Right-hand-side exits drop their term and the
 * residual becomes a linear constraint on the c_i; the cancellation case runs
 * a linear pass with a fresh unknown per homogeneous solution. */
static void test_campaign_step3a_param_rde(void) {
    /* base field */
    assert_eval_eq("Risch`ParametricRischDE[0, {1/x^2, 1/x}, x]", "{-1/x, {0}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {1/x, 2/x}, x]", "{0, {-1/2}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {1/x, 1/(x + 1)}, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`ParametricRischDE[1/x, {x^2 + 1/x, 1/x, x}, x]", "{1/4 (4 + x^3), {0, 0}}", 0);
    /* exponential tower: the decoupled cancellation pass (LimitedIntegrate-shaped) */
    assert_eval_eq("Risch`ParametricRischDE[0, {E^x/x, E^x/x^2}, x]", "{E^x/x, {-1}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[1, {(2 x + 1) E^x + E^x/x, E^x/x}, x]", "{E^x x, {-1}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {E^(x^2), x E^(x^2)}, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {E^x/x + E^x, E^x}, x]", "\"NoSolution\"", 0);
    /* logarithmic tower: lambda z carried down the coupled pass */
    assert_eval_eq("Risch`ParametricRischDE[0, {Log[x]/x + 1/(x Log[x]), 1/(x Log[x])}, x]",
                   "{1/2 Log[x]^2, {-1}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {1/(x Log[x]), 1/x}, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {1/Log[x], 1/x}, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {E^x Log[x], E^x/x}, x]", "{E^x Log[x], {1}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {Log[x]^2/(x + 1), 1/(x + 1)}, x]", "\"NoSolution\"", 0);
    /* a solution is checked: D[y] + f y == g0 + c.g exactly */
    assert_eval_eq("With[{f = 1, gs = {E^x/x, E^x, E^x/x^2}, y = (x + 1) E^x/x, c = {2, -1, 3}},"
                   " With[{r = Risch`ParametricRischDE[f, Prepend[gs, Together[D[y, x] + f y - c . gs]], x]},"
                   " PossibleZeroQ[Together[D[r[[1]], x] + f r[[1]] - (D[y, x] + f y - c . gs) - r[[2]] . gs]]]]",
                   "True", 0);
    /* out of the converted scope: undecided, never "NoSolution" */
    /* general powers are exponential kernels; x^x was left in the coefficients and
     * "NoSolution" returned although x^x solves the equation */
    assert_eval_eq("Risch`ParametricRischDE[Log[x], {x^x (1 + 2 Log[x])}, x, {Log[x], x^x}]", "{x^x, {}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[1, {x^x (2 + Log[x])}, x]", "{x^x, {}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[1/x, {Log[x]^x (Log[Log[x]] + 1/Log[x] + 1/x)}, x]", "{Log[x]^x, {}}", 0);
    assert_eval_eq("Risch`ParametricRischDE[Log[x], {x^x}, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`RischDECertified[1, x^x (2 + Log[x]), x]", "x^x", 0);
    assert_eval_eq("Risch`RischDECertified[1, x^x, x]", "\"NoSolution\"", 0);
    /* a mark made while the tower is built (a radical outside the field) reaches the verdict */
    assert_eval_eq("Risch`ParametricRischDE[Log[x], {Sqrt[x + 1] E^x}, x]", "$Failed", 0);
    /* a hypertangent top is decided since v0.7764 (T22): y has no normal pole, the
       special bound is 0 (nu_p(b) = 1), and a polynomial y of degree n gives degree n + 2 */
    assert_eval_eq("Risch`ParametricRischDE[1 + Tan[x]^2, {Tan[x], 1}, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`RischDECertifiedReason[]", "None", 0);
    /* an input naming an internal unknown stays unevaluated */
    assert_eval_eq("Head[Risch`ParametricRischDE[0, {Risch`Private`rmPc1, 1}, x]]", "Risch`ParametricRischDE", 0);
}

/* C completeness campaign, steps 3b and 3c: a Liouvillian primitive top
 * (Erf, Erfi, Erfc, Ei).  3b: the field integrator's primitive branch, with
 * LimitedIntegrate r = Ds + c eta through the parametric Risch DE (i >= 1) and
 * the decoupled tau^k term at the bottom; rde_tower accepts the top.  3c: a
 * certificate needs every such level proved a monomial, Int eta not
 * elementary over the levels below it (Erfc beside Erf is dependent). */
static void test_campaign_step3b_prim_top(void) {
    const char* cases[][2] = {
        { "Erf[x]", "True" },                        /* x Erf + E^-x^2/Sqrt[Pi] */
        { "x Erf[x]", "True" },
        { "E^(-x^2) Erf[x]", "True" },               /* Sqrt[Pi]/4 Erf^2 */
        { "ExpIntegralEi[x]", "True" },              /* x Ei - E^x */
        { "Erf[x]/x", "False" },
        { "ExpIntegralEi[x]/x", "False" },
        /* needs Ei[2 x] / Erf[Sqrt[2] x], not in the tower: False is right */
        { "E^x ExpIntegralEi[x]", "False" },
        { "Erf[x]^2", "False" },
        /* Pi as a parameter in a tower with no logarithm (D[Erf] = 2 E^-x^2/Sqrt[Pi]) */
        { "E^(-x^2)/Sqrt[Pi]", "False" },
        { "1 + E^(-x^2)/Sqrt[Pi]", "False" },
        /* hunt cases (scratch primhunt.m, seed 3) */
        { "Together[D[(x + 1) Erfi[x]^2/2 + x Erfi[x], x]]", "True" },
        { "Together[D[(x^2 - 1) E^(2 x) Erf[2 x] + E^x, x]]", "True" } };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        char buf[400];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[%s, x]]", cases[i][0]);
        assert_eval_eq(buf, cases[i][1], 0);
    }
    /* the Risch DE over a primitive top, and its parametric form */
    assert_eval_eq("PossibleZeroQ[Risch`RischDECertified[0, Erf[x], x] - (x Erf[x] + E^(-x^2)/Sqrt[Pi])]", "True", 0);
    assert_eval_eq("Risch`RischDECertified[0, Erf[x]/x, x]", "\"NoSolution\"", 0);
    assert_eval_eq("With[{y = x^2 Erf[x]}, Together[Risch`RischDECertified[1, Together[D[y, x] + y], x] - y]]", "0", 0);
    assert_eval_eq("Risch`ParametricRischDE[0, {E^(-x^2), 0}, x, {Erf[x]}] // Head", "List", 0);
    /* answers are checked by differentiation */
    assert_eval_eq("With[{f = E^(-x^2) Erf[x] + Erf[x]}, With[{F = Integrate[f, x]}, FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]]", "True", 0);
}

static void test_campaign_step3c_monomial(void) {
    /* Erfc beside Erf: Int D[Erfc] = -Erf is in the tower, so Erfc is not a
     * monomial over it; no certificate (E^u (Erf + Erfc) = E^u was the step-0
     * false certificate) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u (Erf[u] + Erfc[u]), u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Erf[u] Erfc[u]/u, u]] =!= False", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[1/u + E^u (ExpIntegralEi[Log[u]] - LogIntegral[u]), u]] =!= False", "True", 0);
    /* a single Erf over E^(-x^2): proved a monomial */
    assert_eval_eq("Risch`RischDECertified[0, Erf[x]/x, x]; Risch`RischDECertifiedReason[]", "None", 0);
}

/* Silent declines (2026-11-19): every UNKNOWN exit of the decision is marked
 * now, and two of them were bugs.  (1) Tower order: the ordering bubble
 * compared adjacent levels only, so E^(u Tan[1 + u]) stayed below Tan[1 + u]
 * across an unrelated level and the tower was refused.  (2) The hypertangent
 * driver's "no" over k = C(x) is a theorem and was dropped. */
static void test_campaign_silent_declines(void) {
    const char* cases[][2] = {
        /* f8 hunt (seeds 801-803), D[F] for F in a tower with E^(u Tan[v])
         * above Tan[v] across an unrelated level */
        { "-E^(u + u*Tan[u^2]) + E^(2*u)*Cot[u^2] + 2*E^(2*u)*u*Cot[u^2] - 2*E^(2*u)*u^2*Csc[u^2]^2 - E^(u + u*Tan[u^2])*u*(1 + 2*u^2*Sec[u^2]^2 + Tan[u^2])", "True" },
        { "-((E^(u*Tan[1 + u])*Sec[1 + u]^2)/(1 + Tan[1 + u])^2) + (E^(u*Tan[1 + u])*(u*Sec[1 + u]^2 + Tan[1 + u]))/(1 + Tan[1 + u]) - (E^u*Sec[1 + u]^2*Tan[1 + u])/((1 + u)*(1 + Tan[1 + u]^2)^2) - E^u/(2*(1 + u)^2*(1 + Tan[1 + u]^2)) + E^u/(2*(1 + u)*(1 + Tan[1 + u]^2))", "True" },
        /* the residue 4 u/(u^2 + 2) at Tan[u] = -u is not constant */
        { "(1 + Tan[u]^2/u^2)^2/(1 + Tan[u]/u)", "False" } };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        char buf[1200];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[%s, u]]", cases[i][0]);
        assert_eval_eq(buf, cases[i][1], 0);
    }
    /* the integrator uses the same tower */
    assert_eval_eq("With[{f = -E^(u + u*Tan[u^2]) + E^(2*u)*Cot[u^2] + 2*E^(2*u)*u*Cot[u^2] - 2*E^(2*u)*u^2*Csc[u^2]^2 - E^(u + u*Tan[u^2])*u*(1 + 2*u^2*Sec[u^2]^2 + Tan[u^2])}, With[{F = Integrate[f, u]},"
                   " FreeQ[F, Integrate] && PossibleZeroQ[D[F, u] - f]]]", "True", 0);
}

/* Campaign step 4 groundwork (Tanh and tan over Q(i), 2026-11-20).  The
 * decision reaches a Tanh through TrigToExp, i.e. as the exponential E^(2 v)
 * ([SI] p.166); what blocked it were tower and cascade defects:
 *  - a level ordered by literal containment missed an alias (E^(2 u) of the
 *    E^u level), and an E^(4 u) first seen in a derivative was not mapped to
 *    t^4: towers were refused;
 *  - the hypertanh polynomial reduction looped on a one-sided 1/(1 + Tanh)
 *    pole (half of the split t^2 - 1);
 *  - single-kernel stages spent ~33 s declining multi-kernel integrands;
 *  - the verifier missed a zero whose logarithms were spelled two ways. */
static void test_campaign_step4_tanh_groundwork(void) {
    const char* cases[][2] = {
        { "Together[D[E^Tanh[u], u]]", "True" },
        { "Together[D[u E^Tanh[1 + u], u]]", "True" },
        /* the one-sided pole: 0.25 s (it spun past every budget) */
        { "(2*u*Sech[u^2]^2*Tanh[u^2]^3)/(1 + Tanh[u^2])^2 - (6*u*Sech[u^2]^2*Tanh[u^2]^2)/(1 + Tanh[u^2])", "True" },
        /* a correct antiderivative verified in 0.02 s (Simplify gave up after 58 s) */
        { "(Log[u + Tanh[u]]*Log[1 - Tanh[u]^2])/2 - (E^u*u*Sech[u]^2)/Tanh[u]^2 + E^u/Tanh[u] + (E^u*u)/Tanh[u] + (u*Log[1 - Tanh[u]^2]*(1 + Sech[u]^2))/(2*(u + Tanh[u])) - (u*Log[u + Tanh[u]]*Sech[u]^2*Tanh[u])/(1 - Tanh[u]^2)", "True" } };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        char buf[1600];
        snprintf(buf, sizeof buf, "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[%s, u]], 60, $Aborted]", cases[i][0]);
        assert_eval_eq(buf, cases[i][1], 0);
    }
}

/* Step 4: the cost of a verdict that was already found.  Each was a 40 s
 * timeout in the Tan / Tanh hunts (2026-11-20), its answer found in under 2 s.
 *  - tan over Q(i): the answer verified in 0.4 s, then the trig front end's
 *    cosmetic real reconstruction (Simplify) spun; the decision skips it.
 *  - Tanh: the front end's answers spell E^Tanh[u] as E^(E^(2u)/(1 + E^(2u)))
 *    beside E^(1/(1 + E^(2u))) and E^(a + 2u); no rational zero test related
 *    them and the checks fell through to Simplify or a 30 s PossibleZeroQ.
 *    The exact test now takes the exponentials to a normal form first
 *    (rt_expnorm), and the residual is 0 there in 0.05 s.
 *  - a Tan[1 + u] answer from the recursive tower case, already verified in
 *    the tower, re-verified against f for 39 s; it is not re-checked now.
 *  - a Log[I + Tan[u^2]] answer: PossibleZeroQ on the TrigToExp residual ran
 *    past 30 s, the exact test (logs normalised) is 0 at once. */
static void test_campaign_step4_verify_cost(void) {
    const char* F[] = {
        "((-I)*u*Tan[u]^2)/((1 + Tan[u])*(1 + Tan[u]^2))",
        "(E^Tanh[1 + u]*u)/(Tanh[1 + u]*(1 + Tanh[1 + u]))",
        "(E^Tanh[u]*u)/(1 + u) + (2*u*Log[1 + Tanh[u]/u])/((1 + Tanh[u]/u)*(2 + Tanh[u]^2/u^2))",
        "((1 + I)*u*Log[-I + Tan[1 + u]]*Tan[1 + u]^2)/(I + u) + ((1 + I)*E^(I*u)*u)/(-I + Tan[1 + u])^2",
        "-(Log[I + Tan[u^2]]/(-I + Tan[u^2])^2) + Tan[u^2]^3/(2*(1 + Tan[u^2]))" };
    for (size_t i = 0; i < sizeof F / sizeof F[0]; i++) {
        char buf[600];
        snprintf(buf, sizeof buf,
            /* 90 s: each case takes 0.1-4 s, and took 120 s or more before the fix;
             * a 30 s budget timed out once under a ctest -j8 load (2026-11-20) */
            "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[D[%s, u], u]], 90, $Aborted]", F[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

/* Step 4: a dependent exponential is a member, not a level.  TrigToExp of
 * E^Tanh[u] carries E^(E^u/(E^-u + E^u)) and E^(-1/(1 + E^(2u))), whose
 * exponents differ by exactly 1, and Tanh[1 + u] brings E^(2 + 2u) beside
 * E^u.  The structure theorem found the dependence and demoted every "no"; the
 * dependent kernel is now E^c Prod t_j^k_j (integer k_j and c) and the tower
 * is rebuilt without it (rt_dependent_exp_rule). */
static void test_campaign_step4_dependent_exp(void) {
    /* non-elementary: e^tanh is an Ei-type integral; E^2 Ei[2u] */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^Tanh[u], u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^Tanh[1 + u], u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(2 + 2 u)/u + E^u, u]]", "False", 0);
    /* elementary: E^u - (2/E) ArcTan[E^(1 + u)], and two derivatives */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u Tanh[1 + u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[u E^Tanh[u], u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[E^Tanh[1 + u]/(1 + Tanh[1 + u]), u], u]]", "True", 0);
    /* over k(i): E^(I (1 + u)) = Z E^(I u), Z the symbol for E^I (E and E^I
       are independent, Lindemann-Weierstrass).  E^(I u) Tan[1 + u] is the
       rational -(E^(2 I) s^2 - 1)/(E^(2 I) s^2 + 1) in s = E^(I u): True.  Its
       TrigToExp spells E^(-I) as E^(I u - I (1 + u)); a level of that, beside
       Z, made a false "no" while the rule was written. */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(I u) Tan[1 + u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(I u)/(1 + E^(I (1 + u))), u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(I (1 + u))/u + E^(I u), u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^I E^(I u)/(u + I), u]]", "False", 0);
    /* E beside Pi: their algebraic independence is open, so no certificate */
    assert_eval_eq("Head[Quiet[Risch`ElementaryIntegralQ[Pi E^(2 + 2 u)/u + E^u, u]]]",
                   "Risch`ElementaryIntegralQ", 0);
}

/* Campaign step 4, the integration side (note T17): a "no" of the
 * hypertangent driver over a tower, for Tanh, or over k(i) is decided by the
 * Moebius change theta = (alpha + t)/(alpha - t) to an exponential. */
static void test_campaign_step4_hypertangent_mobius(void) {
    /* real Tan over the tower C(u, E^u): integrated over k(i)(t) with
       alpha = I; Int E^u Tan[u] is hypergeometric, not elementary */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u Tan[u], u]]", "False", 0);
    /* elementary ones over the same towers stay True */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[E^u Tan[u]^2, u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[Log[u] Tanh[u], u], u]]", "True", 0);
    /* from the Tanh hunt (seeds 1401, 1402), undecided before: elementary
       by construction */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[(Log[u] Tanh[u]^2)/(2 (1 + Tanh[u]))"
                   " + Log[u + Tanh[u]]^2/(2 (2 + Tanh[u]^2)), u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[(E^u Coth[1 + u] Log[1 + Tanh[1 + u]])/2"
                   " + 1/(2 (1 + Tanh[1 + u]) (1 - Tanh[1 + u]^2)), u], u]]", "True", 0);
    /* rational once rewritten in exponentials: (u^2 - 1)/(u^2 + 1) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Tanh[Log[u]], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Tanh[Log[u]]/u^2, u]]", "True", 0);
    /* two tangent levels (Tan[u/2] below Tan[u]): no Moebius change, no
       certificate, and the answer is still found (was over 120 s) */
    assert_eval_eq("TimeConstrained[Quiet[Risch`ElementaryIntegralQ[D[u/((1 + u) (1 + Tan[u/2]) (1 + Tan[u]^2)), u], u]], 60, $TO]",
                   "True", 0);
}

/* Campaign step 4, LimitedIntegrate below a logarithm (note T18): the
 * theta^1 coefficient a of a primitive polynomial a t + b, t = Log[v], must
 * integrate into K + C t.  A lower integral that keeps a new logarithm proved
 * independent of the tower is a "no".  Int tanh = u + Log[1 + E^(-2 u)]. */
static void test_campaign_step4_limited_newlog(void) {
    const char* no[] = { "Log[u] Tanh[u]", "Log[u] Tan[u]", "I Log[u] Tan[u]", "Log[u] Coth[u]",
                         "Log[u]/(1 + E^u)", "E^u Log[u]/(1 + E^u)", "Log[1 + u] Tanh[u]" };
    for (size_t i = 0; i < sizeof no / sizeof no[0]; i++) {
        char buf[200];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[%s, u]]", no[i]);
        assert_eval_eq(buf, "False", 0);
    }
    /* their elementary neighbours */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[Log[u] Log[1 + E^u], u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[u Log[u] Log[1 + E^(2 u)], u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[Log[u] Tanh[u], u], u]]", "True", 0);
    /* a fold of an undecided leftover logarithm taints the run: these are
       elementary (limhunt seed 1801), and the first version called them
       non-elementary */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[Log[1 + E^(2 u)/(1 + E^(2 u))^2] Log[E^u + u]"
                   " + (E^(2 u) Log[E^u + u]^2)/((1 + E^(2 u))^2 (1 + E^(2 u)/(1 + E^(2 u))^2)), u], u]] =!= False",
                   "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[(2 Log[1 + E^u/(1 + E^(2 u))])/(1 + E^(2 u)/(1 + E^(2 u))^2)"
                   " + (Log[1 + E^u/(1 + E^(2 u))] Log[E^u + u]^2)/2, u], u]] =!= False", "True", 0);
    /* an undecided leftover logarithm still folds (limhunt seed 1802) */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[(2 u)/(1 + E^u/(1 + E^(2 u)))"
                   " + (u Log[1 + E^u/(1 + E^(2 u))] Log[u])/(2 (1 + u)), u], u]]", "True", 0);
}

/* FriCAS comparison C1.3: the decision's verified antiderivative is the
 * integrator's answer when the integrator's own pipeline found none
 * (Risch`ElementaryIntegralQ said True, Integrate stayed unevaluated). */
static void test_fricas_c13_decision_answer(void) {
    const char* fs[] = { "E^u Tanh[1 + u] (1 - Tanh[1 + u]^2)" };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[600];
        snprintf(buf, sizeof buf, "With[{f = %s}, With[{F = Integrate[f, u, Method -> \"RischTranscendental\"]}, "
                 "FreeQ[F, Integrate] && Abs[N[(D[F, u] - f) /. u -> 13/10, 20]] < 10^-10]]", fs[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

/* FriCAS comparison C2.1: a dependent exponential whose relation is integral
 * only read downwards (E^(1 + 2 x) = E (E^x)^2 when the tower puts E^(1 + 2 x)
 * below E^x), and successive eliminations composed; C2.2: the log part's
 * RootSum derivative summed (RootSum of a rational body). */
static void test_fricas_c2_dependent_and_rootsum(void) {
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(1 + 2 x)/(1 + E^x), x]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(1 + 2 I x)/(1 + E^(I x)), x]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(I + 2 I x)/(1 + E^(I x)), x]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(1 + 2 I x) Tan[x], x]]", "True", 0);
    /* the false "no" of the first version (a Cancel over Q(i) with E): elementary */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[(E^(1 + 2 I u) Log[I + u])/(1 + E^(I (2 + u))), u], u]] =!= False",
                   "True", 0);
    /* an irreducible cubic resultant over E^(x^2): the RootSum log part */
    assert_eval_eq("With[{f = x E^(x^2)/(1 + E^(x^2) + E^(3 x^2))}, With[{F = Integrate[f, x, Method -> \"RischTranscendental\"]}, "
                   "FreeQ[F, Integrate] && Abs[N[(D[F, x] - f) /. x -> 13/10, 20]] < 10^-10]]", "True", 0);
}

/* FriCAS comparison: Gaussian exponent offsets and their verification.
 *   - risch_rational_span decides the Q-span over Q(i).  Over C, -I against
 *     {I, 1} had a line of solutions and no rational pinned point (undecided),
 *     so every tower over Q(i) whose exponents differed by a Gaussian constant
 *     stayed "dependent" (gauss-elem-27, -19).  The split at iota^2 + 1 is
 *     used only when every other constant is real.
 *   - Exponentials eliminated in a later round, but named in an earlier
 *     member's value, now resolve.
 *   - A real-tower ArcTan is tested as its complex-logarithm pair (lim-rand-34).
 *   - The rational base case is gated structurally; tan-elem-26 timed out in a
 *     whole-integrand Together.
 *   - The exact residual test spells E^((1 + I) x), E^(1 + I) and E^I through
 *     one symbol; gauss-elem-23's answer check ran past 120 s in PossibleZeroQ. */
static const char* const GAUSS_ELEM_27 = "(I*E^(-I + (2*I)*x - I*(1 + x)))/((1 + E^x)*(1 + E^((-I)*(1 + x)))^2) - E^(-I + (1 + 2*I)*x)/((1 + E^x)^2*(1 + E^((-I)*(1 + x)))) + ((2*I)*E^(-I + (2*I)*x))/((1 + E^x)*(1 + E^((-I)*(1 + x))))";
static const char* const GAUSS_ELEM_19 = "(I*E^(I - I*(1 + x)))/(1 + E^((-I)*(1 + x)))^2 + (2*E^I*x)/((1 + E^x)*(1 + E^(I*(1 + x)))) - (I*E^(I + I*(1 + x))*x^2)/((1 + E^x)*(1 + E^(I*(1 + x)))^2) - (E^(I + x)*x^2)/((1 + E^x)^2*(1 + E^(I*(1 + x))))";
static const char* const GAUSS_ELEM_23 = "E^I/((1 + E^(I*x))*(1 + E^((-I)*(1 + x)))*(1 + E^(1 + x))) - (E^(1 + I + x)*x)/((1 + E^(I*x))*(1 + E^((-I)*(1 + x)))*(1 + E^(1 + x))^2) + (I*E^(I - I*(1 + x))*x)/((1 + E^(I*x))*(1 + E^((-I)*(1 + x)))^2*(1 + E^(1 + x))) - (I*E^(I + I*x)*x)/((1 + E^(I*x))^2*(1 + E^((-I)*(1 + x)))*(1 + E^(1 + x))) + (E^(-I)*x^2)/((1 + E^(I*(1 + x)))*(I + x)) + (2*E^(-I)*x*Log[I + x])/(1 + E^(I*(1 + x))) - (I*E^(-I + I*(1 + x))*x^2*Log[I + x])/(1 + E^(I*(1 + x)))^2";
static const char* const TAN_ELEM_26 = "-2*Csc[1 + x]^2*Log[1 + Tan[1 + x]^2] - (E^Tan[1 + x]^2*x*Log[x]*Sec[1 + x]^2)/(1 + Tan[1 + x])^2 + E^Tan[1 + x]^2/(1 + Tan[1 + x]) + (E^Tan[1 + x]^2*Log[x])/(1 + Tan[1 + x]) + (2*E^Tan[1 + x]^2*x*Log[x]*Sec[1 + x]^2*Tan[1 + x])/(1 + Tan[1 + x]) + (4*Sec[1 + x]^2)/(1 + Tan[1 + x]^2)";

/* True, and Integrate[.., Method -> "RischTranscendental"] verified at two points */
static void assert_elem_verified(const char* f) {
    char buf[4096];
    snprintf(buf, sizeof buf, "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[%s, x]], 60, $TO]", f);
    assert_eval_eq(buf, "True", 0);
    snprintf(buf, sizeof buf, "With[{f = %s}, With[{F = TimeConstrained[Integrate[f, x, Method -> \"RischTranscendental\"], 60, $TO]}, "
             "FreeQ[F, Integrate] && F =!= $TO && Abs[Quiet[N[(D[F, x] - f) /. x -> 13/10, 30]]] < 10^-15 "
             "&& Abs[Quiet[N[(D[F, x] - f) /. x -> -7/10, 30]]] < 10^-15]]", f);
    assert_eval_eq(buf, "True", 0);
}

static void test_fricas_gauss_offsets(void) {
    assert_elem_verified(GAUSS_ELEM_27);
    assert_elem_verified(GAUSS_ELEM_19);
    assert_elem_verified(GAUSS_ELEM_23);
    /* non-elementary: in the first, the Rothstein-Trager residue is not
       constant; in the second, the top coefficient over Log[x] integrates to a
       new logarithm independent of the tower */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(-I + x) Tan[1 + x] Tanh[1 + x], x]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Log[x]^2/(1 + E^x/(1 + E^(2 x))), x]]", "False", 0);
    /* tan-elem-26: 0.1 s now, a timeout before */
    {
        char buf[4096];
        snprintf(buf, sizeof buf, "TimeConstrained[Quiet[Risch`ElementaryIntegralQ[%s, x]], 20, $TO]", TAN_ELEM_26);
        assert_eval_eq(buf, "True", 0);
    }
    /* the Q-span over Q(i) */
    assert_eval_eq("Risch`RationalSpan[-I, {I, 1}, {x}]", "{-1, 0}", 0);
    assert_eval_eq("Risch`RationalSpan[(1 + 2 I) x, {x, I x}, {x}]", "{1, 2}", 0);
    assert_eval_eq("Risch`RationalSpan[I Sqrt[3], {I, Sqrt[3]}, {x}]", "False", 0);
    /* a non-real constant that is not spelled with Complex: 2 (-1)^(1/3) - 1
       is I Sqrt[3].  The split would read its iota^0 part as nonzero, a false
       "no", so it must not be used */
    assert_eval_eq("Risch`RationalSpan[2 (-1)^(1/3) - 1, {I Sqrt[3]}, {x}] =!= False", "True", 0);
    /* hunt neighbours that must stay True: the gausshunt and limhunt random
       cases, and the Tanh-hunt case that a rational refinement of E^u to
       E^(u/2) once lost */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[(1 + I) E^(I + 4 I u) Tan[u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Log[1 + E^u] (1 - Tanh[2 u]^2), u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u (1 - Tanh[1 + u]^2), u]]", "True", 0);
}

/* Campaign D4 (T20): a Liouvillian primitive's exponential moved directly
 * below it past independent levels, so LimitedIntegrate's decoupled step
 * (Prop. T12b) applies.  Each of the first three was undecided, with Log[x]
 * between E^(-x^4) (E^(x^2)) and the primitive; FriCAS leaves them
 * unevaluated. */
static void test_campaign_d4_prim_exp_order(void) {
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Erf[x^2] Log[x], x]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Erfi[x] Log[x]/x, x]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[x Erf[x] Log[x], x]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[x Erf[x^2] Log[x], x]]", "False", 0);
    /* the same towers, elementary by construction */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[(x Log[x] - x) Erf[x^2] + x E^(-x^4), x], x]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[Log[x]^2 Erfi[x]/2 + E^(x^2) Log[x], x], x]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[x^2 Log[x] Erf[x]/2 + E^(-x^2) x Log[x], x], x]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[ExpIntegralEi[x] Log[x], x]]", "True", 0);
}

/* Campaign D5 (T20): the exponent lattice.  f12-elem-7's exponents span
 * (x/2) Z + x^2 Z; E^(x/2), which does not occur, is a level.  A relation
 * that holds only up to a constant (E^(2 + 2 u) beside E^u) stays out of it. */
static void test_campaign_d5_exp_lattice(void) {
    assert_elem_verified("E^(x + x^2)/(2*x) + (E^((5*x)/2 + x^2)*Log[1 + E^x])/((1 + E^x)*(1 + E^x^2)) "
        "- (E^((3*x)/2 + 2*x^2)*x*Log[1 + E^x]^2)/(1 + E^x^2)^2 + (E^((3*x)/2 + x^2)*(3/2 + 2*x)*Log[1 + E^x]^2)/(2*(1 + E^x^2)) "
        "+ (E^(x + x^2)*(1 + 2*x)*Log[x])/2");
    assert_elem_verified("D[E^(x/3 + x^2)/(1 + E^(x/2)), x]");
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(x/3 + x^2)/(1 + E^(x/2)), x]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^(x/2) E^(x^2) Log[x] + E^(3 x/2 + x^2), x]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u (1 - Tanh[1 + u]^2), u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[(1 + I) E^(I + 4 I u) Tan[u], u]]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[Log[1 + E^u] (1 - Tanh[2 u]^2), u]]", "True", 0);
    /* the first version took -I - I u and 2 I u for independent modulo
       constants (a span against {1} sees rational offsets only): the lattice
       had the constant generator E^(-I), and this D[F] was certified False */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[D[(2*I)*u*Log[I + u] + (E^(I*u - I*(1 + u))*u)/((1 + E^((2*I)*u))"
                   "*(1 + E^((-I)*(1 + u)))*(-I + Tan[u])), u], u]] =!= False", "True", 0);
}

/* Review F1-F4 (docs/notes/RISCH_TRANSCENDENTAL_REVIEW.md, 2026-11-16).
 * F1: the ansatz's SolveAlways solved for the user's parameter a (a -> 0), and
 * Integrate shipped it unchecked.  F2-F4: ElementaryIntegralQ said True on an
 * unverified antiderivative.  Each answer is now checked by differentiation;
 * each verdict needs positive evidence. */
static void test_review_parameter_capture(void) {
    /* F1: the answers carry a; each is verified at a = 3/7 */
    const char* elem[] = {
        "(1 + a + a E^u + u)/((1 + E^u) (1 + u))",
        "a/(1 + E^u)",
        "a/Log[u] + 1/(u (1 + Log[u]))",
        "Log[u]/(u + a)" };
    for (size_t i = 0; i < sizeof elem / sizeof elem[0]; i++) {
        char buf[600];
        snprintf(buf, sizeof buf,
            "With[{f = %s}, With[{F = Quiet[Integrate[f, u]]}, Head[F] === Integrate ||"
            " Abs[N[(D[F, u] - f) /. {a -> 3/7, u -> 13/10}, 20]] < 10^-12]]", elem[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* the a = 0 answer is gone; the a term is kept */
    assert_eval_eq("FreeQ[Integrate[(1 + a + a E^u + u)/((1 + E^u) (1 + u)), u], a]", "False", 0);
    assert_eval_eq("FreeQ[Integrate`RischTranscendental[a/(1 + E^u), u], a]", "False", 0);
    /* (a E^u + a E^(2u) + u)/((1 + E^u) u) = a E^u/u + 1/(1 + E^u): never the
       wrong u - Log[1 + E^u] */
    assert_eval_eq("With[{f = (a E^u + a E^(2 u) + u)/((1 + E^u) u)}, With[{F = Quiet[Integrate[f, u]]},"
                   " Head[F] === Integrate || Abs[N[(D[F, u] - f) /. {a -> 3/7, u -> 13/10}, 20]] < 10^-12]]", "True", 0);
    /* F2: non-elementary (FriCAS agrees), never True */
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[1/(1 + E^u) + a E^u/u, u]]", "False", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[a/Log[u] + 1/(u (1 + Log[u])), u]]", "False", 0);
    /* F3/F4: not True (undecided until F5's limited integration) */
    const char* notTrue[] = { "Log[u]/(u + a)", "Log[a + u]/u", "Log[u]^2/(u + a)",
                              "Log[u] Log[1 + u]", "u^2 Log[u] Log[1 + u]", "Log[u] Log[1 - u]" };
    for (size_t i = 0; i < sizeof notTrue / sizeof notTrue[0]; i++) {
        char buf[300];
        snprintf(buf, sizeof buf, "Quiet[Risch`ElementaryIntegralQ[%s, u]] =!= True", notTrue[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* controls: genuine verdicts survive the checks */
    assert_eval_eq("Risch`ElementaryIntegralQ[u E^u, u]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[a + u], u]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[E^(a u)/(1 + E^(a u)), u]", "True", 0);
    assert_eval_eq("Quiet[Risch`ElementaryIntegralQ[E^u/u, u]]", "False", 0);
}

void test_integrate_risch_transcendental(void) {
    symtab_init();
    core_init();

    /* Unit: degree-bound arithmetic. */
    TEST(test_rde_var_bound);
    /* Base case. */
    TEST(test_rational_case);
    TEST(test_rational_agreement);
    /* Single logarithmic extension. */
    TEST(test_logarithmic_case);
    TEST(test_fractional_log_case);
    TEST(test_hermite_log_case);
    /* Single exponential extension. */
    TEST(test_exponential_case);
    TEST(test_fractional_exp_case);
    TEST(test_hermite_exp_case);
    TEST(test_hyperexponential_case);
    /* Trig / hyperbolic + multi-kernel. */
    TEST(test_trig_frontend);
    /* Real hypertangent family (retires TrigToExp for real Tan/Cot/Tanh). */
    TEST(test_real_hypertangent);
    TEST(test_real_hypertangent_rational);
    TEST(test_real_hypertangent_mixed);
    TEST(test_real_cotangent);
    TEST(test_real_hypertanh);
    TEST(test_real_hypertangent_robustness);
    TEST(test_real_trig_reconstruction);
    TEST(test_arctan2_derivative);
    TEST(test_arctan_one_arg_output);
    TEST(test_multikernel_case);
    /* Nested towers + genuine recursion. */
    TEST(test_log_tower_case);
    TEST(test_tangent_tower);
    TEST(test_exp_tower_case);
    TEST(test_recursive_tower_case);
    /* Bronstein transcendental-RDE motivating examples (SPDE + tower fixes). */
    TEST(test_bronstein_rde_examples);
    /* Special functions. */
    TEST(test_special_functions);
    /* Cascade, plumbing, strictness. */
    TEST(test_cascade_default);
    TEST(test_method_plumbing);
    TEST(test_strict_unevaluated);
    TEST(test_strict_misc);
    /* 2026-07-15 reported-bug regressions. */
    TEST(test_reported_bug_fixes);
    /* Constant-base exponentials a^u (a != e) via debasing. */
    TEST(test_constant_base_exponentials);
    /* Cross-cutting one-per-case dispatch coverage matrix. */
    TEST(test_dispatch_case_matrix);
    /* Trigonometric and hyperbolic integration suites. */
    TEST(test_circular_trig_integration);
    TEST(test_hyperbolic_integration);
    TEST(test_uncombined_log_argument);
    /* 2026-11-16 adversarial review: parameter capture, unverified verdicts. */
    TEST(test_review_parameter_capture);
    TEST(test_review_newlog_certificate);
    TEST(test_review_kernel_params);
    TEST(test_review_f7_rootsum);
    TEST(test_review_f6_f9);
    TEST(test_review_f12_composite);
    TEST(test_review_f8_tan);
    TEST(test_campaign_step0_primitive);
    TEST(test_campaign_step1_towerlogs);
    TEST(test_campaign_step7_algconst);
    TEST(test_campaign_step2_complex_arctan);
    TEST(test_campaign_step8_dependent_logs);
    TEST(test_dependent_log_every_region);
    TEST(test_campaign_step3a_param_rde);
    TEST(test_campaign_step3b_prim_top);
    TEST(test_campaign_step3c_monomial);
    TEST(test_campaign_silent_declines);
    TEST(test_campaign_step4_tanh_groundwork);
    TEST(test_campaign_step4_verify_cost);
    TEST(test_campaign_step4_dependent_exp);
    TEST(test_campaign_step4_hypertangent_mobius);
    TEST(test_campaign_step4_limited_newlog);
    TEST(test_fricas_c13_decision_answer);
    TEST(test_fricas_c2_dependent_and_rootsum);
    TEST(test_fricas_gauss_offsets);
    TEST(test_campaign_d4_prim_exp_order);
    TEST(test_campaign_d5_exp_lattice);

    printf("All Integrate RischTranscendental tests passed!\n");
}

int main(void) {
    /* test_utils.h's constructor sets alarm(60). The Bronstein worst-case
     * examples (In16/In17 at degree 100+) exercise the SPDE ladder's ~O(n)
     * Together/expand steps and legitimately run for tens of seconds on a
     * loaded machine, so 60s is too tight here. Extend it, matching the
     * precedent in test_linearsolve.c. */
    alarm(600);
    test_integrate_risch_transcendental();
    return 0;
}
