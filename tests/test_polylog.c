/* Tests for PolyLog: the polylogarithm PolyLog[n, z] (and the accepted-but-
 * symbolic Nielsen form PolyLog[n, p, z]).
 *
 * Covers the exact closed forms (order <= 1 logarithmic/rational, negative
 * integer Eulerian rationals, PolyLog[n, +-1] in terms of Zeta, and the famous
 * PolyLog[2, 1/2] / PolyLog[3, 1/2] values), Listable threading (including the
 * empty list), machine and arbitrary-precision (MPFR) real and complex
 * numerics, symbolic fall-through, the derivative rules, argument-count
 * diagnostics, and attributes. */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include "test_nd_surfaces.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* M_PI is POSIX, not C99 -- provide a fallback (see CLAUDE.md). */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- numeric helpers ------------------------------------------------- */

static double eval_real(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT_MSG(r->type == EXPR_REAL, "%s: expected a Real result", input);
    double v = r->data.real;
    expr_free(r);
    return v;
}

static void assert_close(const char* input, double expected, double tol) {
    double v = eval_real(input);
    ASSERT_MSG(fabs(v - expected) <= tol,
               "%s: expected %.10g, got %.10g", input, expected, v);
}

/* ---- exact closed forms: order <= 1 --------------------------------- */

void test_polylog_low_order() {
    /* PolyLog[1, z] = -Log[1 - z];  PolyLog[0, z] = z/(1 - z). */
    assert_eval_eq("PolyLog[1, z]", "-Log[1 - z]", 0);
    assert_eval_eq("PolyLog[0, z]", "z/(1 - z)", 0);
    /* PolyLog[n, 0] = 0 for any n. */
    assert_eval_eq("PolyLog[2, 0]", "0", 0);
    assert_eval_eq("PolyLog[n, 0]", "0", 0);
    assert_eval_eq("PolyLog[-3, 0]", "0", 0);
}

void test_polylog_negative_order() {
    /* Negative integer orders are Eulerian-number rational functions. */
    assert_eval_eq("PolyLog[-1, z]", "z/(1 - z)^2", 0);
    assert_eval_eq("PolyLog[-2, z]", "(z + z^2)/(1 - z)^3", 0);
    assert_eval_eq("PolyLog[-3, z]", "(z + 4 z^2 + z^3)/(1 - z)^4", 0);
    assert_eval_eq("PolyLog[-4, z]", "(z + 11 z^2 + 11 z^3 + z^4)/(1 - z)^5", 0);
    /* Exact numeric argument reduces to an exact rational: Li_{-1}(2) = 2. */
    assert_eval_eq("PolyLog[-1, 2]", "2", 0);
}

/* ---- exact closed forms: order >= 2 special arguments --------------- */

void test_polylog_at_one() {
    /* PolyLog[n, 1] = Zeta[n] for integer n >= 2. */
    assert_eval_eq("PolyLog[2, 1]", "1/6 Pi^2", 0);
    assert_eval_eq("PolyLog[3, 1]", "Zeta[3]", 0);
    assert_eval_eq("PolyLog[4, 1]", "1/90 Pi^4", 0);
    assert_eval_eq("PolyLog[6, 1]", "1/945 Pi^6", 0);
}

void test_polylog_at_minus_one() {
    /* PolyLog[n, -1] = (2^(1-n) - 1) Zeta[n] = -eta(n). */
    assert_eval_eq("PolyLog[2, -1]", "-1/12 Pi^2", 0);
    assert_eval_eq("PolyLog[4, -1]", "-7/720 Pi^4", 0);
}

void test_polylog_half() {
    /* The famous PolyLog[2, 1/2] and PolyLog[3, 1/2] closed forms. */
    assert_eval_eq("PolyLog[2, 1/2]", "1/12 Pi^2 - 1/2 Log[2]^2", 0);
    assert_eval_eq("PolyLog[3, 1/2]",
                   "-1/12 Pi^2 Log[2] + 1/6 Log[2]^3 + 7/8 Zeta[3]", 0);
    /* Numerical agreement with the closed form. */
    assert_close("N[PolyLog[2, 1/2]]", 0.5822405264650125, 1e-12);
}

/* ---- Listable threading --------------------------------------------- */

void test_polylog_listable() {
    assert_eval_eq("PolyLog[{1, 0}, z]", "{-Log[1 - z], z/(1 - z)}", 0);
    assert_eval_eq("PolyLog[{2, 4}, -1]", "{-1/12 Pi^2, -7/720 Pi^4}", 0);
}

void test_polylog_empty_list() {
    /* Listable threading over an empty list yields an empty list. */
    assert_eval_eq("PolyLog[{}, x]", "{}", 0);
    assert_eval_eq("PolyLog[2, {}]", "{}", 0);
}

/* ---- numeric evaluation: machine precision -------------------------- */

void test_polylog_machine_real() {
    /* Direct real series (|z| < 1). */
    assert_close("PolyLog[2, 0.9]", 1.2997147230049587, 1e-12);
    assert_close("PolyLog[2, 0.3]", 0.3261295100754761, 1e-12);
    assert_close("PolyLog[2, -0.5]", -0.4484142069236462, 1e-12);
    /* Order-0 closed form, evaluated numerically: 5/(1-5) = -1.25. */
    assert_close("PolyLog[0, 5.0]", -1.25, 1e-12);
    /* Inexact order is treated as the integer it rounds to. */
    assert_close("PolyLog[2.0, 0.5]", 0.5822405264650125, 1e-12);
}

void test_polylog_branch_cut() {
    /* Real z > 1 sits on the branch cut [1, Infinity); the value is taken
     * continuous from below (Mathematica's convention): for the dilogarithm
     * Im Li_2(x) = -Pi Log[x] and Re Li_2(x) = Pi^2/3 - Log[x]^2/2. */
    assert_close("Re[PolyLog[2, 2.0]]", 2.4674011002723395, 1e-9);
    assert_close("Im[PolyLog[2, 2.0]]", -M_PI * log(2.0), 1e-9);
    assert_close("Im[PolyLog[2, 5.0]]", -M_PI * log(5.0), 1e-8);
    /* Trilogarithm on the cut: Im Li_3(x) = -Pi Log[x]^2/2. */
    assert_close("Im[PolyLog[3, 2.0]]", -M_PI * log(2.0) * log(2.0) / 2.0, 1e-9);
    /* The branch point z = 1 is finite and real: Li_2(1) = Pi^2/6. */
    assert_close("PolyLog[2, 1.0]", M_PI * M_PI / 6.0, 1e-9);
    assert_close("PolyLog[3, 1.0]", 1.2020569031595942, 1e-9); /* Zeta[3] */
    /* Arbitrary precision on the cut: arb's real part plus the closed-form
     * jump (was the per-term MPFR zeta expansion; 300 digits did not finish).
     * Li_2(2) = Pi^2/4 - I Pi Log[2] exactly. */
    assert_eval_eq("Abs[N[PolyLog[2, 2], 300] - N[Pi^2/4 - I Pi Log[2], 300]] < 10^-295", "True", 0);
    assert_eval_eq("Abs[N[PolyLog[2, 2], 30] - N[Pi^2/4 - I Pi Log[2], 30]] < 10^-28", "True", 0);
    /* non-integer order: Im Li_s(x - 0 I) = -Pi Log[x]^(s-1)/Gamma[s] */
    assert_eval_eq("Abs[Im[N[PolyLog[5/2, 4], 60]] + N[Pi Log[4]^(3/2)/Gamma[5/2], 60]] < 10^-57", "True", 0);
    assert_eval_eq("Abs[Im[N[PolyLog[-3/2, 5/2], 40]] + N[Pi Log[5/2]^(-5/2)/Gamma[-3/2], 40]] < 10^-37", "True", 0);
    /* just above the branch point: Im ~ -Pi 10^-20, still from below */
    assert_eval_eq("Abs[Im[N[PolyLog[2, 1 + 10^-20], 40]] + N[Pi Log[1 + 10^-20], 40]] < 10^-55", "True", 0);
    assert_eval_eq("PossibleZeroQ[PolyLog[2, 2]]", "False", 0);
}

void test_polylog_machine_complex() {
    /* Complex argument, |z| > 1, complex order: zeta expansion + reflection. */
    assert_close("Re[PolyLog[.2 + I, .5 - I]]", -0.08985259, 1e-6);
    assert_close("Im[PolyLog[.2 + I, .5 - I]]", -0.59586506, 1e-6);
    /* Integer order, complex argument with |z| > 1/2. */
    assert_close("Re[PolyLog[2, 0.5 + 0.3 I]]", 0.5309619, 1e-6);
    assert_close("Im[PolyLog[2, 0.5 + 0.3 I]]", 0.4034368, 1e-6);
}

/* ---- numeric evaluation: arbitrary precision ------------------------ */

void test_polylog_arbitrary_precision() {
    /* PolyLog[1, 1/3] = -Log[2/3]; 50-digit numericalisation. */
    assert_eval_startswith("N[PolyLog[1, 1/3], 50]",
                           "0.40546510810816438197801311546434913657199042346249");
    /* Direct real series at 100-digit precision. */
    assert_eval_startswith(
        "PolyLog[3.0`100, 0.5`100]",
        "0.5372131936080402009406232255949658266704024993403781706897619307");
    /* Non-integer order, high precision (the prompt's timing example value). */
    assert_eval_startswith(
        "PolyLog[2/3, 1/3`100]",
        "0.428036823753647804105765196060585302286899263746351143200978600558");
}

/* ---- symbolic fall-through ------------------------------------------ */

void test_polylog_symbolic() {
    /* No closed form / no inexact operand -> stays unevaluated. */
    assert_eval_eq("PolyLog[2, 1/3]", "PolyLog[2, 1/3]", 0);
    assert_eval_eq("PolyLog[5, 1/2]", "PolyLog[5, 1/2]", 0);
    assert_eval_eq("PolyLog[2, x]",   "PolyLog[2, x]",   0);
    assert_eval_eq("PolyLog[n, z]",   "PolyLog[n, z]",   0);
    /* Nielsen 3-argument form is accepted but left symbolic. */
    assert_eval_eq("PolyLog[2, 3, x]", "PolyLog[2, 3, x]", 0);
}

/* ---- derivatives ---------------------------------------------------- */

void test_polylog_derivative() {
    /* d/dz PolyLog[n, z] = PolyLog[n-1, z]/z. */
    assert_eval_eq("D[PolyLog[n, z], z]", "PolyLog[-1 + n, z]/z", 0);
    /* PolyLog[1, x] folds, giving -Log[1-x]/x. */
    assert_eval_eq("D[PolyLog[2, x], x]", "-Log[1 - x]/x", 0);
    /* Chain rule through an inner function. */
    assert_eval_eq("D[PolyLog[3, x^2], x]", "(2 PolyLog[2, x^2])/x", 0);
    /* Order derivative has no elementary form. */
    assert_eval_eq("D[PolyLog[s, z], s]", "Derivative[1, 0][PolyLog][s, z]", 0);
    /* Nielsen: d/dz S_{n,p}(z) = S_{n-1,p}(z)/z; the orders stay inert. */
    assert_eval_eq("D[PolyLog[n, p, z], z]", "PolyLog[-1 + n, p, z]/z", 0);
    assert_eval_eq("D[PolyLog[n, p, z], n]", "Derivative[1, 0, 0][PolyLog][n, p, z]", 0);
    assert_eval_eq("D[PolyLog[n, p, z], p]", "Derivative[0, 1, 0][PolyLog][n, p, z]", 0);
    assert_eval_eq("D[PolyLog[n, p, y], z]", "0", 0);
}

/* ---- Nielsen machine values: a real value carries no imaginary dust --- */

void test_polylog_nielsen_real_value() {
    /* PolyLog[0, 2, 2.] = Log(-1)^2/2 = -Pi^2/2, exactly real: an integer
     * power of the complex logarithm used to go through cpow and leave
     * -6e-16 I behind. The value must be a Real, on every surface. */
    assert_eval_eq("Head[PolyLog[0, 2, 2.]]", "Real", 0);
    assert_eval_eq("Abs[PolyLog[0, 2, 2.] + Pi^2/2] < 10^-15", "True", 0);
    assert_eval_eq("With[{v = {2., 3., 0.5, -1.5}}, "
                   "(PolyLog[0, 2, #] & /@ v) === PolyLog[0, 2, v] === "
                   "Normal[PolyLog[0, 2, NDArray[v]]] === "
                   "Compile[{{x, _Real, 1}}, PolyLog[0, 2, x]][v]]", "True", 0);
}

/* ---- diagnostics & attributes --------------------------------------- */

void test_polylog_argcount() {
    /* Wrong argument counts emit PolyLog::argt and stay unevaluated. */
    assert_eval_eq("PolyLog[]",  "PolyLog[]",  0);
    assert_eval_eq("PolyLog[2]", "PolyLog[2]", 0);
    assert_eval_eq("PolyLog[1, 2, 3, 4]", "PolyLog[1, 2, 3, 4]", 0);
}

/* ---- FunctionExpand at roots of unity -------------------------------- */

static void check30_eq(const char* a, const char* b) {
    char buf[2048];
    snprintf(buf, sizeof buf, "Abs[N[(%s) - (%s), 40]] < 10^-30 Max[1, Abs[N[%s, 40]]]", a, b, a);
    assert_eval_eq(buf, "True", 0);
}

void test_polylog_roots_of_unity() {
    /* closed forms (the reference system's values) */
    assert_eval_eq("FunctionExpand[PolyLog[3, I] + PolyLog[3, -I]]", "-3/16 Zeta[3]", 0);
    assert_eval_eq("FunctionExpand[PolyLog[3, I]]", "(1/32*I) Pi^3 - 3/32 Zeta[3]", 0);
    assert_eval_eq("FunctionExpand[PolyLog[2, I] - PolyLog[2, -I]]", "(2*I) Catalan", 0);
    assert_eval_eq("FunctionExpand[PolyLog[2, E^(I Pi/3)] + PolyLog[2, E^(-I Pi/3)]]", "1/18 Pi^2", 0);
    assert_eval_eq("FunctionExpand[PolyLog[3, E^(2 Pi I/3)]]", "(2/81*I) Pi^3 - 4/9 Zeta[3]", 0);
    assert_eval_eq("FunctionExpand[PolyLog[5, -I]]", "(-5/1536*I) Pi^5 - 15/512 Zeta[5]", 0);
    assert_eval_eq("FunctionExpand[Re[PolyLog[3, E^(I Pi/3)]]]", "1/3 Zeta[3]", 0);
    assert_eval_eq("FunctionExpand[Re[PolyLog[5, E^(I Pi/3)]]]", "25/54 Zeta[5]", 0);
    assert_eval_eq("FunctionExpand[PolyLog[3, I] + PolyLog[3, -I] - Zeta[3]/4]", "-7/16 Zeta[3]", 0);
    assert_eval_eq("FunctionExpand[PolyLog[3, (-1)^(2/3)]]", "(2/81*I) Pi^3 - 4/9 Zeta[3]", 0);
    /* a non-root and a symbolic argument are left alone */
    assert_eval_eq("FunctionExpand[PolyLog[3, 2 I]]", "PolyLog[3, 2*I]", 0);
    assert_eval_eq("FunctionExpand[PolyLog[3, z]]", "PolyLog[3, z]", 0);

    /* every (order, root) pair: the expansion against the MPFR polylog */
    const char* roots[] = { "I", "-I", "(-1)^(1/3)", "E^(I Pi/3)", "E^(2 I Pi/3)", "E^(-I Pi/4)",
                            "E^(3 I Pi/4)", "E^(I Pi/6)", "E^(-5 I Pi/6)", "E^(2 I Pi/5)",
                            "E^(I Pi/8)", "-I E^(-I Pi/4)", "E^(7 I Pi/12)" };
    for (int n = 2; n <= 7; n++)
        for (size_t k = 0; k < sizeof roots / sizeof roots[0]; k++) {
            char a[256], b[256];
            snprintf(a, sizeof a, "FunctionExpand[PolyLog[%d, %s]]", n, roots[k]);
            snprintf(b, sizeof b, "PolyLog[%d, N[%s, 50]]", n, roots[k]);
            check30_eq(a, b);
        }

    /* Log at roots of unity, and 1 + root */
    assert_eval_eq("FunctionExpand[Log[E^(I Pi/4)]]", "(1/4*I) Pi", 0);
    /* Cos[3 Pi/8] is Sin[Pi/8] in the canonical angle (2026-12) */
    assert_eval_eq("FunctionExpand[Log[1 - E^(I Pi/4)]]", "(-3/8*I) Pi + Log[2 Sin[1/8 Pi]]", 0);
    const char* logs[] = { "Log[1 - E^(I Pi/4)]", "Log[1 + I]", "Log[1 - I E^(-I Pi/4)]",
                           "Log[1 + E^(5 I Pi/6)]", "Log[E^(-2 I Pi/3)]" };
    for (size_t k = 0; k < sizeof logs / sizeof logs[0]; k++) {
        char a[256];
        snprintf(a, sizeof a, "FunctionExpand[%s]", logs[k]);
        check30_eq(a, logs[k]);
    }

    /* PolyGamma at 1/2, 1/4, 3/4 */
    assert_eval_eq("FunctionExpand[PolyGamma[1, 1/4]]", "8 Catalan + Pi^2", 0);
    assert_eval_eq("FunctionExpand[PolyGamma[2, 1/4]]", "-2 Pi^3 - 56 Zeta[3]", 0);
    assert_eval_eq("FunctionExpand[PolyGamma[3, 1/4]]", "PolyGamma[3, 1/4]", 0);
    const char* pg[] = { "PolyGamma[1, 1/4]", "PolyGamma[1, 3/4]", "PolyGamma[2, 3/4]",
                         "PolyGamma[4, 1/4]", "PolyGamma[3, 1/2]", "PolyGamma[2, 1/2]" };
    for (size_t k = 0; k < sizeof pg / sizeof pg[0]; k++) {
        char a[256];
        snprintf(a, sizeof a, "FunctionExpand[%s]", pg[k]);
        check30_eq(a, pg[k]);
    }
}

/* ---- |z| > 1 at arbitrary precision ----------------------------------- *
 * Beyond the MPFR kernels' reach (|Log z| >= 2 Pi, any order): arb's
 * polylogarithm, on the cut taken from below. References: the integral
 * z/Gamma(s) Int t^(s-1)/(e^t - z) dt on a contour above the pole (NIntegrate,
 * WorkingPrecision 40) for s = 3, 5/2, 7 at x = 600, 1000, 10^5, and the
 * inversion formula Li_3(z) = Li_3(1/z) - (2 Pi I)^3/3! B_3(1 + Log x/(2 Pi I)). */
static void check_lit28(const char* lit, const char* e) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Abs[N[%s, 40] - (%s)] < 10^-28 Abs[%s]", e, lit, lit);
    assert_eval_eq(buf, "True", 0);
}

void test_polylog_large_z() {
    check_lit28("-32.2097178991900212709572328268 - 74.9538186928224352279576726553 I",
               "PolyLog[3, 1000]");
    check_lit28("-28.0173149697657277571149855510 - 42.9061046888912393121194830858 I",
               "PolyLog[5/2, 1000]");
    check_lit28("415.265574417683248905395092476 - 474.066248802865922528046825516 I",
               "PolyLog[7, 1000]");
    check_lit28("-122.748412111232493815169340568 - 92.3192382837265175838247494030 I",
               "PolyLog[5/2, 10^5]");
    const char* xs[] = { "1000", "10^6", "10^30" };
    for (size_t k = 0; k < sizeof xs / sizeof xs[0]; k++) {
        char a[256], b[512];
        snprintf(a, sizeof a, "PolyLog[3, %s]", xs[k]);
        snprintf(b, sizeof b, "PolyLog[3, 1/(%s)] - (2 Pi I)^3/6 BernoulliB[3, 1 + Log[%s]/(2 Pi I)]",
                 xs[k], xs[k]);
        check30_eq(a, b);
    }
    /* off the cut: inversion with Log[-z] principal */
    check30_eq("PolyLog[3, 1000 I]",
               "PolyLog[3, 1/(1000 I)] - (2 Pi I)^3/6 BernoulliB[3, 1/2 + Log[-1000 I]/(2 Pi I)]");
    assert_eval_eq("Head[N[PolyLog[3, 1000], 40]] === Complex && Precision[N[PolyLog[3, 1000], 40]] > 39",
                   "True", 0);
    /* the machine values agree with it, on every surface */
    assert_eval_eq("Abs[PolyLog[3, 1000.] - N[PolyLog[3, 1000], 30]] < 10^-13", "True", 0);
    assert_eval_eq("With[{v = {1000., 2000., 1.*^10}}, (PolyLog[3, #] & /@ v) === PolyLog[3, v] === "
                   "Normal[PolyLog[3, NDArray[v]]]]", "True", 0);
}

void test_polylog_attributes() {
    SymbolDef* d = symtab_get_def("PolyLog");
    ASSERT(d != NULL);
    ASSERT_MSG((d->attributes & ATTR_LISTABLE) != 0, "PolyLog must be Listable");
    ASSERT_MSG((d->attributes & ATTR_NUMERICFUNCTION) != 0,
               "PolyLog must be a NumericFunction");
    ASSERT_MSG((d->attributes & ATTR_PROTECTED) != 0, "PolyLog must be Protected");
}

/* ---- real integer order just below z = 1 (the Jonquiere kernel) ------ *
 * Checked against identities whose other terms the kernel does not compute
 * (arguments below 1/2, or negative): Euler's reflection for Li_2, the
 * three-term identity for Li_3, and the defining series for Li_5. */
static void check60_zero(const char* expr) {
    char buf[2048];
    snprintf(buf, sizeof buf, "Abs[%s] < 10^-60", expr);
    assert_eval_eq(buf, "True", 0);
}

void test_polylog_near_one_real() {
    /* Li_2(z) + Li_2(1 - z) = Pi^2/6 - Log[z] Log[1 - z] */
    const char* zs[] = { "3/4", "9/10", "1 - 10^-5", "1 - 10^-30", "1 - 10^-60" };
    for (size_t k = 0; k < sizeof zs / sizeof zs[0]; k++) {
        char e[1024];
        snprintf(e, sizeof e,
                 "With[{z = N[%s, 80]}, PolyLog[2, z] + PolyLog[2, 1 - z] - Pi^2/6 + Log[z] Log[1 - z]]",
                 zs[k]);
        check60_zero(e);
    }
    /* Li_3(z) + Li_3(1-z) + Li_3(1-1/z) = Zeta[3] + Log[z]^3/6 + Pi^2/6 Log[z]
     *                                     - Log[z]^2 Log[1-z]/2 */
    const char* z3[] = { "3/4", "2/3", "99/100", "1 - 10^-30" };
    for (size_t k = 0; k < sizeof z3 / sizeof z3[0]; k++) {
        char e[1024];
        snprintf(e, sizeof e,
                 "With[{z = N[%s, 80]}, PolyLog[3, z] + PolyLog[3, 1 - z] + PolyLog[3, 1 - 1/z]"
                 " - Zeta[3] - Log[z]^3/6 - Pi^2/6 Log[z] + Log[z]^2 Log[1 - z]/2]", z3[k]);
        check60_zero(e);
    }
    /* a z below 1 that rounds to the double 1.0 stays real */
    assert_eval_eq("Head[PolyLog[3, N[1 - 10^-30, 60]]]", "Real", 0);
    /* higher order, against the defining series at z = 3/4 */
    check60_zero("With[{z = N[3/4, 80]}, PolyLog[5, z] - Sum[z^k/k^5, {k, 1, 700}]]");
}

/* Real PolyLog[s, x] at machine precision: the series to |x| <= 3/4,
 * Jonquiere for -e^4.5 < x < -1, arb where those decline (the MPFR kernel cost
 * 1.3 ms at x ~ 0.55 and 30 ms at x = -5). */
static void test_polylog_real_kernel_routes(void) {
    nd_surfaces_install();
    assert_nd_surfaces("PolyLog[2.5, #] &", "{0.3, 0.55, 0.6, 0.7, 0.9, -0.6, -0.9, -2., -5., -200.}");
    assert_nd_surfaces("PolyLog[-0.5, #] &", "{0.3, 0.55, -0.7, -27.}");
    assert_eval_eq("Max[Table[Abs[PolyLog[2.5, x] / N[PolyLog[5/2, SetPrecision[x, Infinity]], 30] - 1], "
                   "{x, {0.55, 0.62, -0.6, -2., -5., -89.}}]] < 10^-15", "True", 0);
    assert_eval_eq("Head[PolyLog[2.5, 3.]]", "Complex", 0);
}

/* Complex order at machine precision: arb's polylog at 53 bits inside the
 * machine kernel (sf_polylog_c), so the scalar, packed, NDArray and Compile[]
 * surfaces all answer it.  The MPFR zeta expansion it replaced called the
 * Zeta and Gamma builtins per term and lost every digit to cancellation once
 * |Im s| grew: PolyLog[0.5 + 3000. I, 0.9 + 0.1 I] was -1.9*10^18 (0.26 s);
 * mpmath at 80 digits on the same doubles. */
static void assert_cclose(const char* in, double er, double ei, double rel) {
    char buf[512];
    snprintf(buf, sizeof buf, "Module[{v = %s}, If[MachineNumberQ[Re[v]] && MachineNumberQ[Im[v]], "
             "Abs[v - (%.17g + %.17g I)]/Abs[%.17g + %.17g I] < %g, v]]", in, er, ei, er, ei, rel);
    assert_eval_eq(buf, "True", 0);
}
static void test_polylog_complex_order_machine(void) {
    assert_cclose("PolyLog[0.5 + 300. I, 0.9]", 1.1282097528793856932, -0.43037454532502532606, 1e-15);
    assert_cclose("PolyLog[0.5 + 3000. I, 0.9 + 0.1 I]", 0.89378571469637359157, 0.51773697669047784858, 1e-15);
    assert_cclose("PolyLog[-2.5 + 7. I, 0.3 - 0.2 I]", 0.6243671206619766856, 0.053156242185172168139, 1e-15);
    assert_cclose("PolyLog[1.5 - 20. I, -3.]", -169.34366087511400842, 90.958974877785092836, 1e-15);
    assert_cclose("PolyLog[0.2 + 1. I, 0.5 - 1. I]", -0.089852589662841296517, -0.59586482412106455654, 1e-15);
    /* on the cut: the value from below, as for a real order */
    assert_eval_eq("PolyLog[2.5 + 1. I, 3.] == PolyLog[2.5 + 1. I, 3. - 1.*^-14 I]", "True", 0);
    /* the arbitrary-precision zeta expansion declines where its terms peak
     * past the guard bits (it returned -1.25*10^744 here; arb: 1.93*10^772) */
    assert_eval_eq("Abs[N[PolyLog[41/2 + 3000 I, 100 - 10^-12 I], 20] / "
                   "(1.9263896555401006595`20*^772 + 5.6481096536416189054`20*^771 I) - 1] < 10^-15", "True", 0);
    /* machine value past the double range: arb, a 53-bit number, in
     * milliseconds (the MPFR series summed 4*10^6 terms, 4 s) */
    assert_eval_eq("Abs[PolyLog[-200.3, 0.999] / 2.7790128069029039312`20*^979 - 1] < 10^-15", "True", 0);
    assert_eval_eq("First[AbsoluteTiming[PolyLog[-200.3, 0.999]]] < 0.5", "True", 0);
    assert_eval_eq("First[AbsoluteTiming[Do[PolyLog[0.5 + 300. I + k, 0.9], {k, 20}]]] < 0.5", "True", 0);
    /* every surface, bit for bit */
    nd_surfaces_install();
    assert_nd_surfaces("PolyLog[0.5 + 300. I, #] &", "{0.3, 0.9, -0.7, Complex[0.2, 0.6]}");
}

int main() {
    symtab_init();
    core_init();

    TEST(test_polylog_low_order);
    TEST(test_polylog_near_one_real);
    TEST(test_polylog_negative_order);
    TEST(test_polylog_at_one);
    TEST(test_polylog_at_minus_one);
    TEST(test_polylog_half);
    TEST(test_polylog_listable);
    TEST(test_polylog_empty_list);
    TEST(test_polylog_machine_real);
    TEST(test_polylog_branch_cut);
    TEST(test_polylog_machine_complex);
    TEST(test_polylog_arbitrary_precision);
    TEST(test_polylog_symbolic);
    TEST(test_polylog_derivative);
    TEST(test_polylog_nielsen_real_value);
    TEST(test_polylog_argcount);
    TEST(test_polylog_attributes);
    TEST(test_polylog_large_z);
    TEST(test_polylog_roots_of_unity);
    TEST(test_polylog_real_kernel_routes);
    TEST(test_polylog_complex_order_machine);

    printf("All PolyLog tests passed.\n");
    return 0;
}
