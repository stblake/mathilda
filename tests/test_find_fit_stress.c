/* test_find_fit_stress.c — FindFit under load (nightly tier: the name carries
 * "stress").
 *
 *   - parameter recovery over ~200 random problems from six model families
 *     (exponential decay + offset, Gaussian peak, logistic, damped cosine,
 *     rational, power law), with noise and perturbed start values;
 *   - large data: 10^6 points, each surface (List / packed / NDArray) giving
 *     the same answer;
 *   - degenerate problems that must not crash: one point, more parameters
 *     than points, a redundant parameterisation, a model that is not real
 *     on part of the parameter space, a constant model, an Indeterminate;
 *   - repeated calls on large data, which must not grow memory. */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include "print.h"
#include <unistd.h>
#include <string.h>
#include <stdlib.h>

static void run(const char* s) {
    Expr* e = parse_expression(s);
    Expr* r = evaluate(e);
    expr_free(e);
    expr_free(r);
}
static void ok(const char* s) { assert_eval_eq(s, "True", 0); }

/* One family: `gen` sets p (true parameters, a List) from a seed; the model
 * is fitted from starts perturbed by up to 15% and must recover p to `tol`
 * relative, on every one of `trials` seeds. */
static void recover(const char* name, const char* model, const char* pars, const char* gen,
                    const char* xs, const char* tol, int trials) {
    char buf[4096];
    snprintf(buf, sizeof buf,
        "Module[{bad = 0, p, data, starts, r, xs = %s, pv = %s}, "
        "  Do[SeedRandom[seed$]; p = %s; "
        "     data = Transpose[{xs, (%s /. Thread[pv -> p] /. x -> #) & /@ xs + "
        "        RandomReal[{-10^-6, 10^-6}, Length[xs]]}]; "
        "     starts = Transpose[{pv, p (1 + RandomReal[{-0.15, 0.15}, Length[p]])}]; "
        "     r = Quiet[FindFit[data, %s, starts, x]]; "
        "     If[!MatchQ[r, {__Rule}] || Max[Abs[(pv /. r) - p]/(1 + Abs[p])] > %s, bad++], "
        "  {seed$, %d}]; "
        "  If[bad > 0, Print[\"%s: \", bad, \" of %d not recovered\"]]; bad == 0]",
        xs, pars, gen, model, model, tol, trials, name, trials);
    ok(buf);
}

void test_recovery(void) {
    recover("exp decay", "a Exp[-k x] + c", "{a, k, c}",
            "{RandomReal[{0.5, 5}], RandomReal[{0.1, 2}], RandomReal[{-1, 1}]}",
            "N[Range[0, 10, 0.1]]", "10^-4", 40);
    recover("gaussian", "h Exp[-(x - m)^2/(2 s^2)]", "{h, m, s}",
            "{RandomReal[{1, 3}], RandomReal[{3, 7}], RandomReal[{0.5, 1.5}]}",
            "N[Range[0, 10, 0.05]]", "10^-4", 40);
    recover("logistic", "L/(1 + Exp[-g (x - x0)])", "{L, g, x0}",
            "{RandomReal[{1, 10}], RandomReal[{0.5, 2}], RandomReal[{3, 7}]}",
            "N[Range[0, 10, 0.1]]", "10^-4", 30);
    recover("damped cosine", "A Exp[-k x] Cos[w x + ph]", "{A, k, w, ph}",
            "{RandomReal[{1, 2}], RandomReal[{0.05, 0.3}], RandomReal[{1, 3}], RandomReal[{0, 1}]}",
            "N[Range[0, 15, 0.05]]", "10^-4", 30);
    recover("rational", "(p0 + p1 x)/(1 + q1 x)", "{p0, p1, q1}",
            "{RandomReal[{0.5, 2}], RandomReal[{0.5, 2}], RandomReal[{0.1, 1}]}",
            "N[Range[0, 10, 0.1]]", "10^-4", 30);
    recover("power law", "c x^e", "{c, e}",
            "{RandomReal[{0.5, 3}], RandomReal[{-1.5, 2.5}]}",
            "N[Range[1, 10, 0.05]]", "10^-4", 30);
}

void test_large_data(void) {
    run("SeedRandom[7]; bx = RandomReal[{0, 5}, 10^6]; "
        "by = 2. Exp[-0.7 bx] + 0.5 + RandomReal[{-0.01, 0.01}, 10^6]; big = Transpose[{bx, by}];");
    ok("Module[{r = FindFit[big, a Exp[-k x] + c, {a, k, c}, x]}, "
       "Max[Abs[({a, k, c} /. r) - {2, 0.7, 0.5}]] < 10^-3 && "
       "r === FindFit[NDArray[big], a Exp[-k x] + c, {a, k, c}, x] && "
       "r === FindFit[Developer`ToPackedArray[big], a Exp[-k x] + c, {a, k, c}, x]]");
    /* a linear model at size: Fit's buffer path */
    ok("Max[Abs[({u, v} /. FindFit[big, u + v x, {u, v}, x]) - "
       "CoefficientList[Fit[big, {1, x}, x], x]]] < 10^-10");
    /* a general norm at moderate size */
    ok("Module[{small = big[[;; 2000]]}, "
       "MatchQ[FindFit[small, a Exp[-k x] + c, {a, k, c}, x, NormFunction -> (Norm[#, 1] &)], {__Rule}]]");
    /* properties at size come back packed */
    ok("Developer`PackedArrayQ[FindFit[big, a Exp[-k x] + c, {a, k, c}, x, \"FitResiduals\"]]");
}

/* Scale invariance (adversarial round 1, #2): the same problem with the
 * response scaled by 1e-12 .. 1e4 gives the same shape parameters.  (1e6 from
 * the start (1, 1, 1) is a curved valley -- scipy lm fails there -- that LM
 * crosses in ~285 iterations, inside the Automatic limit of 500.) */
void test_scale_sweep(void) {
    ok("Module[{mk, ref}, mk[s_] := Table[{x, s (1 + 2 x + 0.5 x^2) + s 1.*^-3 Sin[13 x]}, {x, 0., 5., 0.05}];"
       " ref = {a, b, c} /. FindFit[mk[1.], a (1 + b x + c x^2), {a, b, c}, x];"
       " And @@ Table[Module[{r = Quiet[FindFit[mk[s], a (1 + b x + c x^2), {a, b, c}, x]]},"
       "   MatchQ[r, {__Rule}] && Max[Abs[({a/s, b, c} /. r) - ref]] < 10^-7], {s, 10.^Range[-12, 6, 2]}]]");
}

/* A non-linear 1-norm fit at 1e5 points is reweighted least squares over the
 * compiled residual -- it was 0.7 ms per point through an explicit objective
 * (27 s at 3e4, > 290 s at 1e6). */
void test_l1_large(void) {
    ok("Module[{t, r}, {t, r} = AbsoluteTiming[FindFit[big[[;; 100000]], a Exp[-k x] + c, {a, k, c}, x, "
       "NormFunction -> (Norm[#, 1] &)]]; t < 30 && Max[Abs[({a, k, c} /. r) - {2, 0.7, 0.5}]] < 10^-2]");
}

void test_degenerate(void) {
    const char* cases[] = {
        "FindFit[{{1, 2.}}, a Exp[b x], {a, b}, x]",                 /* one point, two parameters */
        "FindFit[{{1, 2.}, {2, 3.}}, a + b x + c x^2, {a, b, c}, x]",/* underdetermined linear */
        "FindFit[{{1, 2.}, {2, 3.}}, a Exp[b x] + c, {a, b, c}, x]", /* underdetermined nonlinear */
        "FindFit[{1., 2., 3.}, a b x, {a, b}, x]",                   /* redundant parameters */
        "FindFit[{1., 2., 3.}, Sqrt[x - c], c, x]",                  /* not real for c > 1 */
        "FindFit[{1., 2., 3.}, 1/(a - x), {{a, 2}}, x]",             /* a pole at a data point */
        "FindFit[{1., 2., 3.}, 5, a, x]",                            /* parameter-free model */
        "FindFit[{1., 2., 3.}, a Indeterminate, a, x]",
        "FindFit[{1., 2., 3.}, a x, a, x, MaxIterations -> 1]",
        "FindFit[Table[{x, Sin[x]}, {x, 0., 1., 0.1}], a Sin[w x], {a, {w, 50}}, x]", /* far start */
        "FindFit[{0., 0., 0.}, a Exp[b x], {a, b}, x]",              /* zero data */
        "FindFit[{1., 2., 3.}, a x, a, x, AccuracyGoal -> Infinity, PrecisionGoal -> Infinity]",
    };
    char buf[512];
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        /* any result -- rules, or FindFit unevaluated -- but no crash, no hang */
        snprintf(buf, sizeof buf, "MatchQ[Quiet[%s], {___Rule} | _FindFit]", cases[i]);
        ok(buf);
    }
    /* the zero data fit is exactly a = 0 */
    ok("Chop[a /. Quiet[FindFit[{0., 0., 0.}, a Exp[b x], {a, b}, x]]] === 0");
}

void test_repeat_no_growth(void) {
    run("mid = big[[;; 20000]];");
    assert_eval_leak_free("FindFit[mid, a Exp[-k x] + c, {a, k, c}, x]");
    assert_eval_leak_free("FindFit[mid, a Exp[-k x] + c, {a, k, c}, x, \"FitResiduals\"]");
    assert_eval_leak_free("FindFit[NDArray[mid], a Exp[-k x] + c, {a, k, c}, x]");
    assert_eval_leak_free("FindFit[mid[[;; 500]], {a Exp[-k x] + c, k > 0.8}, {a, k, c}, x]");
}

int main(void) {
    alarm(1800);   /* the suite's own budget: recovery runs ~200 fits */
    symtab_init();
    core_init();
    test_mute_messages();

    TEST(test_recovery);
    TEST(test_large_data);
    TEST(test_scale_sweep);
    TEST(test_l1_large);
    TEST(test_degenerate);
    TEST(test_repeat_no_growth);

    printf("All FindFit stress tests passed!\n");
    return 0;
}
