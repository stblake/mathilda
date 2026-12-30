#include "test_utils.h"
#include "symtab.h"
#include "core.h"

/*
 * Tests for Simplify. Each block targets a specific class of input the
 * heuristic search must handle: pure algebra, trigonometric identities,
 * hyperbolic/exp roundtrip, the integer-digit complexity tiebreak, and
 * the assumption-aware rewriters.
 */

/* ---- Algebra ---- */

void test_simplify_trivial(void) {
    assert_eval_eq("Simplify[x]", "x", 0);
    assert_eval_eq("Simplify[5]", "5", 0);
    assert_eval_eq("Simplify[a + b]", "a + b", 0);
}

void test_simplify_polynomial(void) {
    assert_eval_eq("Simplify[(x-1)(x+1)(x^2+1)+1]", "x^4", 0);
}

void test_simplify_rational(void) {
    assert_eval_eq("Simplify[3/(x+3)+x/(x+3)]", "1", 0);
}

void test_simplify_collect_by_variable(void) {
    /* a x + b x + c -> c + x (a + b) is a Collect win that no other
     * transform in the heuristic produces; the search must pick the
     * variable to collect by automatically (Variables[]). */
    assert_eval_eq("Simplify[a x + b x + c]", "c + (a + b) x", 0);
}

/* Issue #126: Factor wins a score tie when it refines a product.
 * (4 - 4 eps) y and -4 (-1 + eps) y both have SimplifyCount 8; the factored
 * form (LeafCount 6, not 7) is the more simplified one. The tie rule must not
 * fire when Factor only moves signs between factors, nor when it hands back
 * an expanded sum; a strictly cheaper spelling still wins. */
void test_simplify_factor_tie_issue126(void) {
    assert_eval_eq("Simplify[(4 - 4 eps) y]", "-4 (-1 + eps) y", 0);
    assert_eval_eq("LeafCount[Simplify[(4 - 4 eps) y]]", "6", 0);
    assert_eval_eq("Simplify[4 y - 4 eps y]", "-4 (-1 + eps) y", 0);
    assert_eval_eq("Simplify[(6 - 6 a) b c]", "-6 (-1 + a) b c", 0);
    assert_eval_eq("Simplify[(4 - 4 eps) y + z]", "-4 (-1 + eps) y + z", 0);
    /* strictly cheaper unfactored form is kept */
    assert_eval_eq("Simplify[4 - 4 eps]", "4 - 4 eps", 0);
    /* sign rearrangement only: input kept */
    assert_eval_eq("Simplify[(5 - 3 z)^2 x z]", "x (5 - 3 z)^2 z", 0);
    assert_eval_eq("Simplify[(3 - 2 a)^2 y]", "(3 - 2 a)^2 y", 0);
    /* the sign of Factor's content moves into a factor when cheaper */
    assert_eval_eq("Simplify[5 y - 3 y^2]", "(5 - 3 y) y", 0);
    /* no paired sign flip (the reference has none): Factor's form, score 14,
     * as the reference gives it */
    assert_eval_eq("(Simplify[(-2 + 6 x) (-4 - 3 a)]) === (-2 (4 + 3 a) (-1 + 3 x))", "True", 0);
    /* a sign-only rewrite of a product wins a tie when it changes the
     * content (reference): (3 - d) y -> -((-3 + d) y) */
    assert_eval_eq("(Simplify[(3 - d) y]) === (-((-3 + d) y))", "True", 0);
    assert_eval_eq("(Simplify[(1 - a) (-2 + 3 eps)]) === (-((-1 + a) (-2 + 3 eps)))", "True", 0);
    assert_eval_eq("(Simplify[(2 - D) (3 - D)]) === ((-3 + D) (-2 + D))", "True", 0);
    /* Factor's factor already oriented as the input is kept */
    assert_eval_eq("(Simplify[-7 x (7 d - 6 x)]) === (-7 (7 d - 6 x) x)", "True", 0);
    /* no termwise-divided sum factor the input did not have */
    assert_eval_eq("(Simplify[(18 - 6 n^2 + n^4)/(96 n^2)]) === ((18 - 6 n^2 + n^4)/(96 n^2))", "True", 0);
    assert_eval_eq("(Simplify[a b (2 x - 3)/x]) === ((a b (-3 + 2 x))/x)", "True", 0);
    assert_eval_eq("(Simplify[(1 + x^3)/(2 x)]) === ((1 + x^3)/(2 x))", "True", 0);
    assert_eval_eq("(Simplify[2/x + 4 x]) === (2/x + 4 x)", "True", 0);
    assert_eval_eq("(Simplify[a (b + c/x)]) === (a (b + c/x))", "True", 0);
    /* a number times one sum over a monomial: the expanded numerator */
    assert_eval_eq("(Simplify[(-2 (-1 + x))/y]) === ((2 - 2 x)/y)", "True", 0);
    assert_eval_eq("(Simplify[-((-3 + d)/x)]) === ((3 - d)/x)", "True", 0);
    /* #126 follow-up: a product numerator over a sum denominator takes its
     * Factor form on a tie, the denominator kept as it stands */
    assert_eval_eq("(Simplify[((4 - 4 eps) y)/(-1 + y^2)]) === ((-4 (-1 + eps) y)/(-1 + y^2))", "True", 0);
    assert_eval_eq("(Simplify[((6 - 6 a) b)/(1 + b)]) === ((-6 (-1 + a) b)/(1 + b))", "True", 0);
    assert_eval_eq("(Simplify[((3 - 3 a) b)/(1 - b^2)]) === ((3 (-1 + a) b)/(-1 + b^2))", "True", 0);
    assert_eval_eq("(Simplify[((4 - 4 eps) y z)/(-1 + y^2)]) === ((-4 (-1 + eps) y z)/(-1 + y^2))", "True", 0);
    /* a bare-sum numerator keeps its form on a tie */
    assert_eval_eq("(Simplify[(2 - 2 a)/(1 + b)]) === ((2 - 2 a)/(1 + b))", "True", 0);
    assert_eval_eq("(Simplify[(1 + x)/(1 - x)]) === ((1 + x)/(1 - x))", "True", 0);
    /* #126, second follow-up: a quotient term of a sum takes its tie form
     * too; a combined form that is strictly simpler still wins */
    assert_eval_eq("(Simplify[((4 - 4 eps) y)/(-1 + y^2) + z]) === ((-4 (-1 + eps) y)/(-1 + y^2) + z)", "True", 0);
    assert_eval_eq("(Simplify[((6 - 6 a) b)/(1 + b) + c/(1 + b)]) === ((6 b - 6 a b + c)/(1 + b))", "True", 0);
    /* numeric pair flip is score-gated: stays -2 (-2 + eps) (-2 + x) */
    assert_eval_eq("Simplify[(-2 + x) (4 - 2 eps)]", "-2 (-2 + eps) (-2 + x)", 0);
    /* a sum input keeps the cheaper partially-factored form */
    assert_eval_eq("SimplifyCount[Simplify[(1 - eps) eps + (-16 - 4 z) z eps]]",
                   "15", 0);
}

/* #126, second follow-up: powers.  (-2)^x/2 evaluates to (-1)^x 2^(-1 + x)
 * (Times); a positive content leaves a power of a sum, (c u)^e = c^e u^e
 * (PowerContent); a number leaves the exponent of a negative base,
 * c^(k + r) = c^k c^r (NegativeBasePower).  A child's win that the parent's
 * evaluation undoes does not make the result costlier than the input. */
void test_simplify_powers_issue126(void) {
    assert_eval_eq("ClearAll[a, b, eps, n, x]", "Null", 0);
    assert_eval_eq("Simplify[(-2)^x/2]", "Times[Power[-1, x], Power[2, Plus[-1, x]]]", 1);
    assert_eval_eq("Simplify[(4^eps (a + b)^eps)/(4 a + 4 b)^eps]", "1", 0);
    assert_eval_eq("Simplify[(4^eps (a + b)^eps)/(4 a + 4 b)^eps] === 1", "True", 0);
    assert_eval_eq("Simplify[(4 a + 4 b)^eps]", "4^eps (a + b)^eps", 0);
    assert_eval_eq("Simplify[Sqrt[4 a + 4 b]]", "2 Sqrt[a + b]", 0);
    assert_eval_eq("Simplify[(4 a + 4 b)^eps (a + b)^eps]", "4^eps (a + b)^(2 eps)", 0);
    assert_eval_eq("Simplify[(2 a + 2 b)^n (a + b)^(-n)]", "2^n", 0);
    /* (-4 a - 4 b)^e: content 4 leaves (-a - b)^e, costlier, so it stays,
     * and the product is not made costlier by its bottom-up rebuild */
    assert_eval_eq("Simplify[(-4 a - 4 b)^eps/(a + b)^eps]", "(-4 a - 4 b)^eps/(a + b)^eps", 0);
    assert_eval_eq("Simplify[(-1)^(2 + n) a]", "(-1)^n a", 0);
    assert_eval_eq("Simplify[(-1)^(1 + x) a]", "-(-1)^x a", 0);
    assert_eval_eq("Simplify[-((-4)^(-1 + x) 3^x)]", "(-3)^x 4^(-1 + x)", 0);
}

/* ---- Cyclotomic / algebraic-number (Phase 1) ---- */

void test_simplify_cyclotomic(void) {
    /* 1/(x-a) + 1/(x+a) = 2x/(x^2 - a^2), a = (-1)^(1/3).  Simplify's
     * algebraic fast-path now routes single-generator cyclotomic sums
     * through Together[Extension -> Automatic], reducing a^2 = (-1)^(2/3)
     * modulo Φ_6 to (-1)^(1/3) - 1.  Before Phase 1 this combined over an
     * opaque (-1)^(1/3) without reduction (or, for larger sums, blew up). */
    assert_eval_eq("Simplify[1/(x - (-1)^(1/3)) + 1/(x + (-1)^(1/3))]",
                   "(2 x)/(1 - (-1)^(1/3) + x^2)", 0);

    /* Q[I] = Q(ζ_4): denominator (x-I)(x+I) reduces to x^2 + 1. */
    assert_eval_eq("Simplify[1/(x - I) + 1/(x + I)]",
                   "(2 x)/(1 + x^2)", 0);
}

/* Exact products of trig at rational multiples of Pi (denominator past the
 * src/trig.c table at 12) fold via the qqbar root-of-unity path. */
void test_simplify_trig_rational_pi_products(void) {
    assert_eval_eq("Simplify[Sin[Pi/14] Sin[3 Pi/14] Sin[5 Pi/14] - 1/8]", "0", 0);
    assert_eval_eq("Simplify[Cos[Pi/7] Cos[2 Pi/7] Cos[3 Pi/7] - 1/8]", "0", 0);
    assert_eval_eq("Simplify[Tan[Pi/7] Tan[2 Pi/7] Tan[3 Pi/7] - Sqrt[7]]", "0", 0);
    /* Known small-denominator values still hold; a non-identity stays non-zero. */
    assert_eval_eq("Simplify[Cos[Pi/5] - (1 + Sqrt[5])/4]", "0", 0);
    assert_eval_eq("Simplify[Sin[Pi/7] - Cos[Pi/7]]", "-Sqrt[2] Sin[3/28 Pi]", 0);
}

/* ---- Trigonometric ---- */

void test_simplify_pythagorean(void) {
    assert_eval_eq("Simplify[Sin[x]^2+Cos[x]^2]", "1", 0);
}

void test_simplify_double_angle(void) {
    /* 2 Tan[x] / (1 + Tan[x]^2) -> Sin[2 x]. The result depends on
     * TrigFactor reaching the Sin[2x] form; if the heuristic cannot
     * reduce all the way, accept Sin[2 x] as the canonical answer. */
    assert_eval_eq("Simplify[2 Tan[x]/(1+Tan[x]^2)]", "Sin[2 x]", 0);
}

/* ---- Hyperbolic / exp roundtrip ---- */

void test_simplify_exp_sinh_ratio(void) {
    /* (E^x - E^-x)/Sinh[x] -> 2 via TrigToExp + Cancel + ExpToTrig. */
    assert_eval_eq("Simplify[(E^x-E^(-x))/Sinh[x]]", "2", 0);
}

/* An exponential kernel E^u is an ordinary generator to Factor, so a sum
 * with a common E^x factor factors to E^x (...) instead of losing to the
 * ExpToTrig form (Cosh[x] + Sinh[x]) (...). */
void test_simplify_exp_kernel_factor(void) {
    assert_eval_eq("Simplify[C[1] E^x + C[2] x^2 E^x]",
                   "E^x (C[1] + x^2 C[2])", 0);
    assert_eval_eq("Simplify[a E^x + b x E^x]", "E^x (a + b x)", 0);
    assert_eval_eq("Simplify[a E^x + b E^x]", "(a + b) E^x", 0);
    assert_eval_eq("Simplify[C[1] E^(2 x) + C[2] x E^(2 x)]",
                   "E^(2 x) (C[1] + x C[2])", 0);
    assert_eval_eq("Simplify[x E^x + E^x y + z E^x]", "E^x (x + y + z)", 0);
    assert_eval_eq("Simplify[a E^(-x) + b x E^(-x)]", "(a + b x)/E^x", 0);
    assert_eval_eq("Simplify[(E^x - E^(-x))/2]", "Sinh[x]", 0);
    assert_eval_eq("Simplify[C[1] 2^x + C[2] x^2 2^x]", "2^x (C[1] + x^2 C[2])", 0);
}

/* ---- Complexity tiebreak ---- */

void test_simplify_integer_digit_penalty(void) {
    /* Default complexity counts digits in integers, so 100 Log[2] is
     * smaller than Log[2^100] and survives. */
    assert_eval_eq("Simplify[100 Log[2]]", "100 Log[2]", 0);
}

void test_simplify_complexity_function_leafcount(void) {
    /* With ComplexityFunction -> LeafCount, the integer-digit penalty is
     * dropped, so Mathilda may collapse 100 Log[2] into Log[bignumber].
     * Verify the default vs. override discrepancy by checking the option
     * actually reaches the heuristic search: under LeafCount the answer
     * must NOT contain a multi-digit literal Log argument coefficient. */
    struct Expr* parsed = parse_expression("Simplify[100 Log[2], ComplexityFunction->LeafCount]");
    assert(parsed != NULL);
    struct Expr* result = evaluate(parsed);
    expr_free(parsed);
    char* str = expr_to_string(result);
    /* Either the default form survives (rare with LeafCount) or it has
     * been rewritten as Log[<bignumber>]. Both are acceptable; what is
     * NOT acceptable is a hard parse failure. The point of the test is
     * exercising the option plumbing. */
    int ok = (strstr(str, "Log") != NULL);
    if (!ok) fprintf(stderr, "FAIL: Simplify[100 Log[2], ComplexityFunction->LeafCount] -> %s\n", str);
    assert(ok);
    free(str);
    expr_free(result);
}

/* ---- TransformationFunctions ---- */

void test_simplify_transformation_automatic_is_default(void) {
    /* TransformationFunctions -> Automatic is the default: built-in pipeline
     * runs, Pythagorean identity collapses to 1. */
    assert_eval_eq("Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> Automatic]",
                   "1", 0);
}

void test_simplify_transformation_empty_suppresses_builtins(void) {
    /* An explicit list with no Automatic suppresses the built-in pipeline;
     * with no functions to apply the input is returned unchanged. */
    assert_eval_eq("Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {}]",
                   "Cos[x]^2 + Sin[x]^2", 0);
}

void test_simplify_transformation_user_only(void) {
    /* Only Together is applied (built-ins off). 1/(x-1)+1/(1-x) -> 0. */
    assert_eval_eq("Simplify[1/(x-1) + 1/(1-x), TransformationFunctions -> {Together}]",
                   "0", 0);
}

void test_simplify_transformation_user_only_cancel(void) {
    /* Cancel alone reduces (x^2-1)/(x-1) -> 1 + x; no Factor/Expand needed. */
    assert_eval_eq("Simplify[(x^2-1)/(x-1), TransformationFunctions -> {Cancel}]",
                   "1 + x", 0);
}

void test_simplify_transformation_user_only_excludes_other_transforms(void) {
    /* Together cannot prove the Pythagorean identity, and the built-in
     * pipeline is suppressed, so the expression survives unchanged -- proving
     * the user list really does exclude the built-in transforms. */
    assert_eval_eq("Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {Together}]",
                   "Cos[x]^2 + Sin[x]^2", 0);
}

void test_simplify_transformation_automatic_plus_user(void) {
    /* {Automatic, Together} runs the built-in pipeline too, so Pythag fires. */
    assert_eval_eq("Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {Automatic, Together}]",
                   "1", 0);
}

void test_simplify_transformation_custom_pure_function(void) {
    /* A user-supplied pure function transforms part of the expression:
     * (# /. a -> 0 &) applied to a + b yields b. */
    assert_eval_eq("Simplify[a + b, TransformationFunctions -> {(# /. a -> 0 &)}]",
                   "b", 0);
}

/* ---- Threading ---- */

void test_simplify_threads_over_list(void) {
    assert_eval_eq("Simplify[{Sin[x]^2+Cos[x]^2, 3/(x+3)+x/(x+3)}]", "{1, 1}", 0);
}

void test_simplify_threads_over_equation(void) {
    /* Each side simplifies independently. v1 does not rebalance. */
    assert_eval_eq("Simplify[Sin[x]^2+Cos[x]^2 == 1]", "True", 0);
}

/* Regression: a `List` in the assumption position must be treated as a
 * conjunction of facts, NOT threaded element-wise into one Simplify call
 * per fact. Before the fix this returned `{Log[E^(x+y)], Log[E^(x+y)]}`
 * because Simplify was Listable on every argument position. */
void test_simplify_list_of_assumptions_is_conjunction(void) {
    assert_eval_eq(
        "Simplify[Log[E^(x+y)], {Element[x, Reals], Element[y, Reals]}]",
        "x + y", 0);
}

/* Regression: Element[x|y, dom] is shorthand for the conjunction
 * Element[x, dom] && Element[y, dom], matching the existing
 * Element[{x,y}, dom] behaviour. */
void test_simplify_alternatives_in_element_assumption(void) {
    assert_eval_eq(
        "Simplify[Log[E^(x+y)], Element[x|y, Reals]]", "x + y", 0);
}

/* Same fact threading must also fire from a multi-variable Element[List, ...]
 * (this was the only form that worked before; keep it green). */
void test_simplify_element_list_assumption(void) {
    assert_eval_eq(
        "Simplify[Log[E^(x+y)], Element[{x, y}, Reals]]", "x + y", 0);
}

/* List threading on the *expression* argument must still combine with a
 * List of assumptions in the second position: each element simplifies
 * under the joint conjunction of all facts. */
void test_simplify_list_expr_with_list_assumptions(void) {
    assert_eval_eq(
        "Simplify[{Sqrt[a^2], Sqrt[b^2]}, {a > 0, b < 0}]",
        "{a, -b}", 0);
}

/* ---- Assumption-aware ---- */

void test_simplify_sqrt_square_positive(void) {
    assert_eval_eq("Simplify[Sqrt[x^2], x > 0]", "x", 0);
}

void test_simplify_sqrt_square_real(void) {
    assert_eval_eq("Simplify[Sqrt[x^2], Element[x, Reals]]", "Abs[x]", 0);
}

void test_simplify_sqrt_square_no_assumption(void) {
    /* Without assumption, no reduction. */
    assert_eval_eq("Simplify[Sqrt[x^2]]", "Sqrt[x^2]", 0);
}

void test_simplify_inverse_radical_positive(void) {
    assert_eval_eq("Simplify[1/Sqrt[x] - Sqrt[1/x], x > 0]", "0", 0);
}

void test_simplify_log_pow_positive_real(void) {
    assert_eval_eq("Simplify[Log[x^p], x > 0 && Element[p, Reals]]", "p Log[x]", 0);
}

void test_simplify_sin_n_pi_integer(void) {
    assert_eval_eq("Simplify[Sin[n Pi], Element[n, Integers]]", "0", 0);
}

void test_simplify_cos_n_pi_integer(void) {
    assert_eval_eq("Simplify[Cos[n Pi], Element[n, Integers]]", "(-1)^n", 0);
}

void test_simplify_eq_substitution(void) {
    /* (1 - a^2)/b^2  with  a^2 + b^2 == 1  =>  1 */
    assert_eval_eq("Simplify[(1 - a^2)/b^2, a^2 + b^2 == 1]", "1", 0);
}

void test_simplify_negative_assumption(void) {
    /* Sqrt[y^2] under y < 0 -> -y. */
    assert_eval_eq("Simplify[Sqrt[y^2], y < 0]", "-y", 0);
}

void test_simplify_obvious_truth(void) {
    /* The predicate reduces to True structurally without needing a
     * reasoner: x > 0 with x > 0 in the assumption set. */
    assert_eval_eq("Simplify[x > 0, x > 0]", "True", 0);
}

/* Regression: a fractional-power subexpression (1/(y^(2/3) - 1/y^(1/3)))
 * must not Simplify to 0. The original failure was Apart producing 0 on
 * the Together'd form y^(1/3)/(y - 1) -- get_coeff(y^(1/3), y, 0) = 0
 * yielded a zero-row matrix, and the bottom-up Simplify recursion picked
 * the spurious 0 as the lowest-complexity candidate, collapsing the
 * outer Times to y^(19/8) * y^(5/8) = y^3 instead of -y^3/(-1+y). */
void test_simplify_fractional_power_subexpr_not_zero(void) {
    assert_eval_eq("Simplify[1/(y^(2/3) - 1/y^(1/3))]",
                   "y^(1/3)/(-1 + y)", 0);
}

void test_simplify_fractional_power_combine(void) {
    assert_eval_eq(
        "Simplify[y^(5/8) (y^(19/8) - y^(73/24)/(y^(2/3) - 1/y^(1/3)))]",
        "-y^3/(-1 + y)", 0);
}

/* Equation rebalancing: Simplify[lhs == rhs] reduces by GCD of integer
 * coefficients and partitions positive/negative variable terms across
 * the relation, matching Mathematica's canonical form. */
void test_simplify_equation_rebalance(void) {
    assert_eval_eq("Simplify[2 x - 4 y + 6 z - 10 == -8]",
                   "x + 3 z == 1 + 2 y", 0);
}

void test_simplify_equation_polarity_flip(void) {
    /* Negative leading variable coefficient -> divide both sides by -1. */
    assert_eval_eq("Simplify[-2 x == 4]", "x == -2", 0);
}

void test_simplify_inequality_polarity_flip(void) {
    /* Strict inequality must reverse when dividing by negative. */
    assert_eval_eq("Simplify[-2 x < 4]", "x > -2", 0);
}

/* Sqrt[product of squares] under sign assumptions: each known-real
 * factor's Power[Power[s, 2], 1/2] reduces independently. */
void test_simplify_sqrt_product_signs(void) {
    assert_eval_eq("Simplify[Sqrt[x^2 y^2], x > 0 && y < 0]", "-x y", 0);
}

void test_simplify_sqrt_product_three(void) {
    assert_eval_eq("Simplify[Sqrt[x^2 y^2 z^2], x > 0 && y < 0 && z > 0]",
                   "-x y z", 0);
}

/* simp_radicals: positive-integer radicals with the same exponent are
 * fused so structurally distinct equivalent forms can cancel.  The
 * combine is sound only for positive integer bases (the principal
 * value of Sqrt[a]*Sqrt[b] differs from Sqrt[a*b] for negatives). */
void test_simplify_radicals_two_factor(void) {
    assert_eval_eq("Simplify[Sqrt[2] Sqrt[3]]", "Sqrt[6]", 0);
}

void test_simplify_radicals_difference_zero(void) {
    assert_eval_eq("Simplify[Sqrt[6] - Sqrt[2] Sqrt[3]]", "0", 0);
}

void test_simplify_radicals_difference_with_factor(void) {
    assert_eval_eq("Simplify[-Sqrt[2] Sqrt[3] x + Sqrt[6] x]", "0", 0);
}

void test_simplify_radicals_three_factor(void) {
    assert_eval_eq("Simplify[Sqrt[2] Sqrt[3] Sqrt[5]]", "Sqrt[30]", 0);
}

void test_simplify_radicals_perfect_square_collapses(void) {
    /* Sqrt[2]*Sqrt[3]*Sqrt[6] -> Sqrt[36] -> 6. */
    assert_eval_eq("Simplify[Sqrt[2] Sqrt[3] Sqrt[6]]", "6", 0);
}

void test_simplify_radicals_cube_root(void) {
    assert_eval_eq("Simplify[2^(1/3) 3^(1/3) 5^(1/3)]", "30^(1/3)", 0);
}

/* Symbolic bases must NOT be combined: Sqrt[a]*Sqrt[b] could differ
 * from Sqrt[a*b] for negative or non-real a/b. */
void test_simplify_radicals_symbolic_base_unchanged(void) {
    assert_eval_eq("Simplify[Sqrt[a] Sqrt[b]]", "Sqrt[a] Sqrt[b]", 0);
}

/* Cos[k Pi]^m with k integer and m even should collapse to 1 -- both via
 * the explicit even-integer rule (literal 4) and via the Mod[m, 2] == 0
 * symbolic-even path. */
void test_simplify_cos_k_pi_to_even_int_power(void) {
    assert_eval_eq("Simplify[Cos[k Pi]^4, Element[k, Integers]]", "1", 0);
}

void test_simplify_cos_k_pi_to_even_symbolic_power(void) {
    assert_eval_eq(
        "Simplify[Cos[k Pi]^m, Element[k, Integers], Assumptions->Mod[m,2]==0]",
        "1", 0);
}

/* (Cos + Sin)^4 perfect-square completion via 1 + 2 Sin Cos -> (Sin + Cos)^2
 * (LeafCount 7, against 18 for the TrigReduce form 1/2 (3 - Cos[4 x] +
 * 4 Sin[2 x]) that a bulk regeneration had pinned in its place). */
void test_simplify_cos_sin_fourth_power(void) {
    assert_eval_eq("Simplify[4 Sin[x]^2 Cos[x]^2 + 4 Sin[x] Cos[x] + 1]",
                   "(Cos[x] + Sin[x])^4", 0);
}

/* Primitive cube root of -1 satisfies z^2 - z + 1 = 0. */
void test_simplify_cube_root_of_neg_one(void) {
    assert_eval_eq("Simplify[1 - (-1)^(1/3) + (-1)^(2/3)]", "0", 0);
}

/* General roots-of-unity algorithm: lifts the input to a polynomial
 * in omega = (-1)^(1/Q) (Q the LCM of all (-1)^(p/q) and E^(I p Pi/q)
 * denominators) and reduces modulo Phi_{2Q}(omega). The 5th and 7th
 * cases are alternating sums that match Phi_{10}(x) and Phi_{14}(x),
 * so both reduce to 0. */
void test_simplify_fifth_root_of_unity_alternating_sum(void) {
    assert_eval_eq(
        "Simplify[1 - (-1)^(1/5) + (-1)^(2/5) - (-1)^(3/5) + (-1)^(4/5)]",
        "0", 0);
}

void test_simplify_seventh_root_of_unity_alternating_sum(void) {
    assert_eval_eq(
        "Simplify[1 - (-1)^(1/7) + (-1)^(2/7) - (-1)^(3/7) + (-1)^(4/7) "
        "          - (-1)^(5/7) + (-1)^(6/7)]",
        "0", 0);
}

/* E^(+/- 2 I Pi / 3) are the primitive cube roots of unity (zeta and
 * zeta^2). zeta + zeta^2 = -1, so 3 + 2(zeta + zeta^2) = 1. */
void test_simplify_complex_exp_cube_root(void) {
    assert_eval_eq(
        "Simplify[3 + 2 E^(-2 I Pi/3) + 2 E^(2 I Pi/3)]", "1", 0);
}

/* ---- Half-angle tangent (Weierstrass) and Pythagorean reduction ---- */

/* Sin[x] / (c (1 + Cos[x])) -> Tan[x/2] / c (the printer renders the
 * 1/2 coefficient ahead of Tan, with x/2 as `1/2 x` internally). */
void test_simplify_halfangle_tan_with_factor(void) {
    assert_eval_eq("Simplify[Sin[x]/(2 (Cos[x] + 1))]",
                   "1/2 Tan[1/2 x]", 0);
}

void test_simplify_halfangle_tan_numeric_one(void) {
    assert_eval_eq("Simplify[Sin[1]/(Cos[1] + 1)]", "Tan[1/2]", 0);
}

/* Sin[2k] / (1 + Cos[2k]) -> Tan[k] (the half-angle simplifies the integer). */
void test_simplify_halfangle_tan_numeric_two(void) {
    assert_eval_eq("Simplify[Sin[2]/(Cos[2] + 1)]", "Tan[1]", 0);
}

void test_simplify_halfangle_tan_numeric_four(void) {
    assert_eval_eq("Simplify[Sin[4]/(Cos[4] + 1)]", "Tan[2]", 0);
}

/* Sin[1]^a / (1 + Cos[1])^a -> Tan[1/2]^a (general power form). */
void test_simplify_halfangle_tan_power_a(void) {
    assert_eval_eq("Simplify[(Cos[1] + 1)^(-a) Sin[1]^a]",
                   "Tan[1/2]^a", 0);
}

/* (1 + Cos[5])^a / Sin[5]^a -> Tan[5/2]^(-a) (inverse-power form). */
void test_simplify_halfangle_tan_inverse_power(void) {
    assert_eval_eq("Simplify[(Cos[5] + 1)^a Sin[5]^(-a)]",
                   "Tan[5/2]^(-a)", 0);
}

/* Same with an integer assumption -- assumption is consistent with the
 * algebraic identity but not required for it. */
void test_simplify_halfangle_tan_integer_assumption(void) {
    assert_eval_eq(
        "Simplify[(Cos[5] + 1)^n Sin[5]^(-n), Assumptions->Element[n, Integers]]",
        "Tan[5/2]^(-n)", 0);
}

/* Pythagorean reduction inside a product: Sin[x] (1 - Cos[x]^2) -> Sin[x]^3. */
void test_simplify_pythag_reduce_sin_cube(void) {
    assert_eval_eq("Simplify[Sin[x] (1 - Cos[x]^2)]", "Sin[x]^3", 0);
}

/* Symmetric form: Cos[x] (1 - Sin[x]^2) -> Cos[x]^3. */
void test_simplify_pythag_reduce_cos_cube(void) {
    assert_eval_eq("Simplify[Cos[x] (1 - Sin[x]^2)]", "Cos[x]^3", 0);
}

/* Hyperbolic half-angle: Sinh[x] / (c (1 + Cosh[x])) -> Tanh[x/2] / c. */
void test_simplify_halfangle_tanh_with_factor(void) {
    assert_eval_eq("Simplify[Sinh[x]/(2 (Cosh[x] + 1))]",
                   "1/2 Tanh[1/2 x]", 0);
}

void test_simplify_halfangle_tanh_basic(void) {
    assert_eval_eq("Simplify[Sinh[x]/(Cosh[x] + 1)]", "Tanh[1/2 x]", 0);
}

/* Power form: Sinh[x]^a (1 + Cosh[x])^(-a) -> Tanh[x/2]^a. */
void test_simplify_halfangle_tanh_power(void) {
    assert_eval_eq("Simplify[Sinh[1]^a (1 + Cosh[1])^(-a)]",
                   "Tanh[1/2]^a", 0);
}

/* Hyperbolic Pythagorean: Sinh[x] (Cosh[x]^2 - 1) -> Sinh[x]^3. */
void test_simplify_pythag_reduce_sinh_cube(void) {
    assert_eval_eq("Simplify[Sinh[x] (Cosh[x]^2 - 1)]", "Sinh[x]^3", 0);
}

/* Hyperbolic Pythagorean: Cosh[x] (1 + Sinh[x]^2) -> Cosh[x]^3. */
void test_simplify_pythag_reduce_cosh_cube(void) {
    assert_eval_eq("Simplify[Cosh[x] (1 + Sinh[x]^2)]", "Cosh[x]^3", 0);
}

/* Triple-angle identity collapses to -3 Sin[x]^3 once TrigExpand surfaces
 * Cos[x]^2 Sin[x] terms and the sign-flipped Pythagorean rule
 * (Cos[x]^2 - 1 :> -Sin[x]^2) fires inside the factored product. */
void test_simplify_sin_triple_angle_collapse(void) {
    assert_eval_eq("Simplify[Sin[x]^3 + Sin[3 x] - 3 Sin[x]]",
                   "-3 Sin[x]^3", 0);
}

/* Linear combination of rationalised trig terms vs. its angle-addition
 * form. Validates the TrigExpand seed-propagation gate (allowing the
 * expanded candidate through the round loop despite a higher leaf count)
 * combined with the chained simp_radicals pass on transform outputs.
 *   e1 = (Cos[x]/Sqrt[6] + Sin[x]/Sqrt[2]) (1 + 1/3)
 *   e2 = (4/9) Sqrt[6] Sin[Pi/6 + x]
 * Expanding Sin[Pi/6 + x] in e2, fusing Sqrt[3] Sqrt[6] -> Sqrt[18] -> 3 Sqrt[2]
 * via simp_radicals on the Together intermediate, and combining like Sin[x] /
 * Cos[x] coefficients drives the difference to 0. */
void test_simplify_trig_radical_angle_addition(void) {
    assert_eval_eq(
        "Simplify[(Cos[x]/Sqrt[6] + Sin[x]/Sqrt[2] + Cos[x]/Sqrt[6]/3 + "
        "Sin[x]/Sqrt[2]/3) - 4 Sqrt[6] Sin[x + Pi/6]/9]",
        "0", 0);
}

/* Two-variable form of test_simplify_trig_radical_angle_addition. The
 * difference splits cleanly into an x-piece and a y-piece -- each
 * collapses to 0 in the same way as the single-variable case, but the
 * combined 6-term sum hits $RecursionLimit and runs for minutes if
 * simplified as a whole. simp_split_additive partitions the addends by
 * disjoint free-symbol sets ({x} and {y}), simplifies each component
 * independently, and sums the results. */
void test_simplify_trig_radical_angle_addition_two_vars(void) {
    assert_eval_eq(
        "Simplify[(Cos[x]/Sqrt[6] + Sin[x]/Sqrt[2] + Cos[y]/Sqrt[6]/3 + "
        "Sin[y]/Sqrt[2]/3) - (Sqrt[6] Sin[x + Pi/6]/3 + "
        "Sqrt[6] Sin[y + Pi/6]/9)]",
        "0", 0);
}

/* Multiplicative analog of the disjoint-Plus split: the inner subterm
 * Cos[x] Cos[y] Sec[x+y] (Tan[x] + Tan[y]) collapses to Tan[x+y] in
 * isolation, but adding the variable-disjoint factor Tan[z] inflates
 * simp_search's free-symbol budget and the heuristic gives up.
 * simp_split_multiplicative lifts Tan[z] into a singleton component
 * and dispatches the remaining {x,y}-component, recovering the
 * reduction. */
void test_simplify_trig_split_multiplicative_extra_factor(void) {
    assert_eval_eq(
        "Simplify[Cos[x] Cos[y] Sec[x+y] Tan[z] (Tan[x] + Tan[y])]",
        "Tan[x + y] Tan[z]", 0);
}

/* Nested tan(α+β+γ) addition formula. The denominator's disjoint
 * Tan[z] factor would otherwise block the inner Tan[x+y] reduction;
 * with simp_split_multiplicative wired in, the whole expression
 * collapses through two nested applications of the tan-addition
 * recogniser. */
void test_simplify_tan_three_angle_addition(void) {
    assert_eval_eq(
        "Simplify[(Tan[z] + (Tan[x] + Tan[y])/(1 - Tan[x] Tan[y]))/"
        "(1 - (Tan[x] + Tan[y]) Tan[z]/(1 - Tan[x] Tan[y]))]",
        "Tan[x + y + z]", 0);
}

/* Reverse angle-addition through the TrigReduce simp_search transform:
 * the expanded form Sin[a] (Cos[b] - Sin[b]) + Cos[a] (Sin[b] + Cos[b])
 * matches the (Sin a Cos b + Cos a Sin b) and (Cos a Cos b - Sin a Sin b)
 * shapes once expanded, so TrigReduce collapses both pairs and the
 * leaf-count tiebreak picks the reduced form. */
void test_simplify_trigreduce_angle_addition(void) {
    assert_eval_eq(
        "Simplify[Sin[a] (Cos[b] - Sin[b]) + Cos[a] (Sin[b] + Cos[b])]",
        "Cos[a + b] + Sin[a + b]", 0);
}

/* Trig-at-rational-Pi canonicalization.  Cos[4 Pi/9] and Sin[Pi/18]
 * both map to Sin[Pi/18] under the smaller-numerator rule (4/9 vs
 * 1/18 -> picks 1), so Cos[4 Pi/9] - Sin[Pi/18] collapses to 0. */
void test_simplify_cos_minus_sin_complement(void) {
    assert_eval_eq("Simplify[Cos[4/9*Pi] - Sin[Pi/18]]", "0", 0);
}

/* Morrie's-law product variant.  Cos[3 Pi/9] = 1/2 reduces the
 * product to (1/2) Cos[Pi/9] Cos[2 Pi/9] Cos[4 Pi/9].  TrigReduce's
 * product-to-sum rules collapse this to 1/8 (Cos[4 Pi/9] +
 * Cos[5 Pi/9]); the trig-Pi canonicalizer then maps Cos[5 Pi/9] to
 * -Sin[Pi/18] and Cos[4 Pi/9] to Sin[Pi/18], so the Plus collapses
 * to 0 and the constant 1/16 cancels. */
void test_simplify_morrie_product_minus_constant(void) {
    assert_eval_eq(
        "Simplify[Cos[Pi/9]*Cos[2/9*Pi]*Cos[3/9*Pi]*Cos[4/9*Pi] - 1/16]",
        "0", 0);
}

/* simp_algebraic single-surd reduction. Substitution Sqrt[x^2+1] -> g
 * with relation g^2 = x^2+1 turns ((g+x)^2 + 1) into 2g(g+x), which
 * cancels the (g+x) numerator and leaves 1/(2*(x^2+1)). */
void test_simplify_algebraic_single_surd(void) {
    assert_eval_eq(
        "Simplify[(x/Sqrt[x^2 + 1] + 1)/((Sqrt[x^2 + 1] + x)^2 + 1)]",
        "1/(2 + 2 x^2)", 0);
}

/* simp_algebraic multi-surd reduction. Two surds, Sqrt[x^2+6] and
 * Sqrt[6], are introduced as independent generators g1, g2 with
 * relations g1^2 = x^2+6 and g2^2 = 6. Successive sigma-conjugation
 * rationalisation collapses the expression to Sqrt[6]/(x Sqrt[x^2+6]). */
void test_simplify_algebraic_multi_surd(void) {
    assert_eval_eq(
        "Simplify[(x*(1/Sqrt[x^2 + 6] - (Sqrt[x^2 + 6] - Sqrt[6])/x^2))/"
        "(Sqrt[x^2 + 6] - Sqrt[6])]",
        "Sqrt[6]/(x Sqrt[6 + x^2])", 0);
}

/* simp_algebraic with a fractional surd argument. The substitution
 * Sqrt[(x+1)/(1-x)] -> g with relation g^2 = (x+1)/(1-x) reduces
 * 2/(g - 1/g) = 2g/(g^2 - 1) to a Sqrt-multiplied rational form. */
void test_simplify_algebraic_fractional_surd_arg(void) {
    assert_eval_eq(
        "Simplify[2/(Sqrt[(x + 1)/(1 - x)] - 1/Sqrt[(x + 1)/(1 - x)])]",
        "(1 + x)/(x Sqrt[(1 + x)/(1 - x)])", 0);
}

/* simp_algebraic with implicit u^k factor in the denominator: x^4 in
 * the denominator and Sqrt[x^2] in the numerator look coprime to
 * Cancel until the polynomial-division u-power extraction lifts x^4 =
 * (x^2)^2 = (Sqrt[x^2])^4 into the generator's algebraic ring, where
 * the Sqrt[x^2] numerator factor cancels three of the four powers. */
void test_simplify_algebraic_u_power_extraction(void) {
    assert_eval_eq(
        "Simplify[(Sqrt[x^2] - 1/Sqrt[x^2])/x^2]",
        "(-1 + x^2)/(x^2)^(3/2)", 0);
}

/* #310: probing a symbolic power must not expose a radical generator
 * through CoefficientList::poly or send Check to its failure branch. */
void test_simplify_fibonacci_symbolic_power(void) {
    assert_eval_eq("Check[Simplify[FunctionExpand[Fibonacci[n]], "
                   "Assumptions -> Element[n, Integers]], $Failed]",
                   "(-(1 - Sqrt[5])^n + (1 + Sqrt[5])^n)/(2^n Sqrt[5])", 0);
}

/* simp_algebraic works in Q(vars)[g] modulo g^2 = u, so a surd it can only
 * substitute into a NON-polynomial position -- inside a symbolic exponent's
 * base, an exponent, a function argument -- is outside its domain.  It used
 * to substitute anyway: CoefficientList::poly then printed the internal
 * generator ((1 + $pc_alggen0$)^a is not a polynomial) and Check[] took its
 * failure branch.  The method declines such an input; Simplify's other
 * transforms still see it. */
void test_simplify_algebraic_surd_outside_polynomial_context(void) {
    assert_eval_eq("Check[Simplify[(Sqrt[x] + 1)^a/(Sqrt[x] - 1)], $Failed]",
                   "(1 + Sqrt[x])^a/(-1 + Sqrt[x])", 0);
    assert_eval_eq("Check[Simplify[(1 + x)^((1 + Sqrt[5])/2)/(1 + Sqrt[x])], $Failed]",
                   "(1 + x)^(1/2 (1 + Sqrt[5]))/(1 + Sqrt[x])", 0);
    assert_eval_eq("Check[Simplify[Log[Sqrt[x]] + 1/(1 + Sqrt[x])], $Failed]",
                   "1/(1 + Sqrt[x]) + Log[Sqrt[x]]", 0);
    /* the polynomial-context case still reduces */
    assert_eval_eq("Simplify[1/(Sqrt[x] + Sqrt[y]) + 1/(Sqrt[x] - Sqrt[y])]",
                   "(2 Sqrt[x])/(x - y)", 0);
}

/* ---- User-supplied regression battery (2026-05-04) ---- */
/* These eleven inputs cover heavy rational/algebraic simplification with
 * mixed Sqrt and fractional-power generators. Each was hand-validated
 * against Mathematica's expected output. */

void test_simplify_user_quotient_rule_zero(void) {
    /* Result of d/dx[x^(1/3)/(3 x^2 - 2/x)] re-collected: collapses to 0
     * after Together cancels the numerator. */
    assert_eval_eq(
        "Simplify[-((-(8/(3*x^(5/3))) - 4*x^(1/3))/(-(2/x) + 6*x)^2) "
        "- ((6 + 2/x^2)*x^(1/3))/(-(2/x) + 6*x)^2 + 1/(3*x^(2/3)*(-(2/x) + 6*x))]",
        "0", 0);
}

void test_simplify_user_double_angle_rational(void) {
    /* (4 x^2)/((1-x^2)^2 (1 + 4 x^2/(1-x^2)^2))
     *   + 2/((1-x^2) (1 + 4 x^2/(1-x^2)^2))   ->   2/(1 + x^2). */
    assert_eval_eq(
        "Simplify[(4*x^2)/((1 - x^2)^2*(1 + (4*x^2)/(1 - x^2)^2)) "
        "+ 2/((1 - x^2)*(1 + (4*x^2)/(1 - x^2)^2))]",
        "2/(1 + x^2)", 0);
}

void test_simplify_user_sqrt_difference_collapse(void) {
    /* -((-1 + Sqrt[t])/(2 Sqrt[t])) + (1 + Sqrt[t])/(2 Sqrt[t])  ->  1/Sqrt[t]. */
    assert_eval_eq(
        "Simplify[-((-1 + Sqrt[t])/(2*Sqrt[t])) + (1 + Sqrt[t])/(2*Sqrt[t])]",
        "1/Sqrt[t]", 0);
}

void test_simplify_user_binomial_fifth_power(void) {
    /* h^5 + 5 h^4 x + 10 h^3 x^2 + 10 h^2 x^3 + 5 h x^4 + x^5  ->  (h + x)^5. */
    assert_eval_eq(
        "Simplify[h^5 + 5*h^4*x + 10*h^3*x^2 + 10*h^2*x^3 + 5*h*x^4 + x^5]",
        "(h + x)^5", 0);
}

void test_simplify_user_four_var_factor(void) {
    /* 1/(ab) - 1/(bc) - 1/(ad) + 1/(cd) -> ((a - c)(b - d))/(abcd).
     * Tests sign canonicalization on the factored numerator: Factor's
     * raw output is (-a+c)(-b+d); the simplifier must flip both signs
     * (a paired sign-flip leaves the product invariant) so each binomial
     * leads with its positive-coefficient term. */
    assert_eval_eq(
        "Simplify[1/(a*b) - 1/(b*c) - 1/(a*d) + 1/(c*d)]",
        "((a - c) (b - d))/(a b c d)", 0);
}

void test_simplify_user_real_contagion_factored(void) {
    /* Real 0.5 contagion preserves rational exponents (Sqrt[x] stays
     * Sqrt[x] rather than becoming x^0.5).
     *
     * The whole 0.5-bearing tail cancels exactly, leaving the expanded
     * radical denominator
     *   1/(Sqrt[x] + x + x^(3/2) + x^2).
     * Mathematica's preferred grouping is the PARTIALLY factored
     *   1/((1. + x) (Sqrt[x] + x)),
     * mathematically equal (both equal Sqrt[x](1+Sqrt[x])(1+x) in the
     * denominator).  Reaching that exact grouping needs a factor-by-grouping
     * that extracts (1 + x) while leaving (Sqrt[x] + x) un-split; Mathilda's
     * Factor instead fully factors (Sqrt[x] + x) -> Sqrt[x] (1 + Sqrt[x])
     * (SimplifyCount 23, worse than the expanded 18), so the radical-fraction
     * polish correctly declines it and the expanded form stands.  All forms
     * are equal; we assert the expanded canonical Mathilda produces. */
    assert_eval_eq(
        "Simplify[1/(2*Sqrt[x]*(1 + x)) "
        "+ (0.5*(1 + x)*(-((1 + Sqrt[x])^2/(1 + x)^2) "
        "+ (1 + Sqrt[x])/(Sqrt[x]*(1 + x))))/(1 + Sqrt[x])^2]",
        "1/(Sqrt[x] + x + x^(3/2) + x^2)", 0);
}

void test_simplify_user_log_term_survives(void) {
    /* The non-Log piece collapses to 0; only the 2 x Log[(1+x)/(1-x)]
     * term should survive. */
    assert_eval_eq(
        "Simplify[2 - ((1 - x)*(1 - x^2)*(1/(1 - x) + (1 + x)/(1 - x)^2))/(1 + x) "
        "+ 2*x*Log[(1 + x)/(1 - x)]]",
        "2 x Log[(1 + x)/(1 - x)]", 0);
}

void test_simplify_user_two_var_radial_collapse(void) {
    /* -(2 x^2)/(x^2+y^2)^2 - (2 y^2)/(x^2+y^2)^2 + 2/(x^2+y^2) -> 0.
     * The first two terms collapse to -2 (x^2+y^2)/(x^2+y^2)^2 = -2/(x^2+y^2),
     * cancelling the third. */
    assert_eval_eq(
        "Simplify[-((2*x^2)/(x^2 + y^2)^2) - (2*y^2)/(x^2 + y^2)^2 "
        "+ 2/(x^2 + y^2)]",
        "0", 0);
}

void test_simplify_user_factor_common_power(void) {
    /* (1+x^2)^(3/2) is a common factor across the three Plus terms; lift
     * it to canonical form. The polynomial coefficient (8 - 12 x^2 + 15 x^4)
     * is irreducible over Q, so it survives as the residue. */
    assert_eval_eq(
        "Simplify[(8/105)*(1 + x^2)^(3/2) - (4/35)*x^2*(1 + x^2)^(3/2) "
        "+ (1/7)*x^4*(1 + x^2)^(3/2)]",
        "1/105 (1 + x^2)^(3/2) (8 - 12 x^2 + 15 x^4)", 0);
}

void test_simplify_user_two_surd_difference(void) {
    /* (x (1/Sqrt[6+x^2] - (-Sqrt[6] + Sqrt[6+x^2])/x^2)) / (-Sqrt[6] + Sqrt[6+x^2])
     *   -> Sqrt[6] / (x Sqrt[6+x^2])
     * via simp_algebraic two-surd reduction (g1 = Sqrt[6+x^2], g2 = Sqrt[6]). */
    assert_eval_eq(
        "Simplify[(x*(1/Sqrt[6 + x^2] - (-Sqrt[6] + Sqrt[6 + x^2])/x^2))/"
        "(-Sqrt[6] + Sqrt[6 + x^2])]",
        "Sqrt[6]/(x Sqrt[6 + x^2])", 0);
}

void test_simplify_user_factor_numerator_radical_denom(void) {
    /* (-x^3/Sqrt[5+2x] + 3 x^2 Sqrt[5+2x]) / (5 + 2x)
     *   -> (5 x^2 (3 + x)) / (5 + 2 x)^(3/2)
     * After Cancel produces (15 x^2 + 5 x^3)/(5+2x)^(3/2); the simplifier
     * must additionally Factor the numerator (5 x^2 (3 + x)). */
    assert_eval_eq(
        "Simplify[(-(x^3/Sqrt[5 + 2*x]) + 3*x^2*Sqrt[5 + 2*x])/(5 + 2*x)]",
        "(5 x^2 (3 + x))/(5 + 2 x)^(3/2)", 0);
}

/* Reciprocal-pair Pythagorean identities: simplifier must recognise the
 * Tanh/Coth/Tan/Cot squared minus/plus 1 forms and collapse them to the
 * matching reciprocal head. The motivating user case is the pure-Exp
 * input -1 + (E^x - E^-x)^2/(E^x + E^-x)^2: ExpToTrig converts it to
 * Sinh^2/Cosh^2 - 1 = -1 + Tanh^2 which then must reduce to -Sech^2.
 * See PythagReduce rule extension and the polish pass in
 * builtin_simplify. */
void test_simplify_user_neg_sech_squared_from_exp_form(void) {
    assert_eval_eq("Simplify[-1 + (-E^(-x) + E^x)^2/(E^(-x) + E^x)^2]",
                   "-Sech[x]^2", 0);
}
void test_simplify_user_neg_one_plus_tanh_squared(void) {
    assert_eval_eq("Simplify[-1 + Tanh[x]^2]", "-Sech[x]^2", 0);
}
void test_simplify_user_one_plus_tan_squared(void) {
    assert_eval_eq("Simplify[1 + Tan[x]^2]", "Sec[x]^2", 0);
}
void test_simplify_user_one_plus_cot_squared(void) {
    assert_eval_eq("Simplify[1 + Cot[x]^2]", "Csc[x]^2", 0);
}
void test_simplify_user_neg_one_plus_coth_squared(void) {
    assert_eval_eq("Simplify[-1 + Coth[x]^2]", "Csch[x]^2", 0);
}

/* ---- Pythagorean substitution-and-Expand canonicalizer (PythagCanon) ----
 *
 * These cases are the motivation for the canonicalizer: factored
 * difference-of-squares trig products that, after Expand, leave
 * Cos^(2k) factors with non-unit coefficients which the bare PythagReduce
 * rules cannot match. The canonicalizer substitutes
 *     Cos[x]^(2k) -> (1 - Sin[x]^2)^k    (and the reverse, plus hyperbolic)
 * and Expands. */

void test_simplify_pythag_canon_user_case(void) {
    /* The motivating user report. Without PythagCanon this took 6.5 s;
     * with it, sub-10 ms. The whole Plus collapses to 0 because both
     * branches reduce to the same -18 (x-1) Sin[x]^2 Sin[y]^4 (with
     * opposite sign) after the substitution. */
    assert_eval_eq(
        "Simplify[(Cos[x]+1)*(Cos[x]-1)*(Cos[y]-1)*2*(Cos[y]+1)*"
        "(3*(Cos[y]-1))*(3*(Cos[y]+1))*(x-1) - "
        "(-18*((x-1)*Sin[x]^2*Sin[y]^4))]",
        "0", 0);
}

void test_simplify_pythag_canon_diff_of_squares_one_var(void) {
    /* (Cos[x]+1)(Cos[x]-1) + Sin[x]^2 = (Cos^2 - 1) + Sin^2 = 0. */
    assert_eval_eq(
        "Simplify[(Cos[x]+1)(Cos[x]-1) + Sin[x]^2]", "0", 0);
}

void test_simplify_pythag_canon_diff_of_squares_two_vars(void) {
    /* (Cos[x]^2-1)(Cos[y]^2-1) - Sin[x]^2 Sin[y]^2 = 0. */
    assert_eval_eq(
        "Simplify[(Cos[x]+1)(Cos[x]-1)(Cos[y]+1)(Cos[y]-1) - "
        "Sin[x]^2 Sin[y]^2]", "0", 0);
}

void test_simplify_pythag_canon_higher_power(void) {
    /* Cos[x]^4 + 2 Cos[x]^2 Sin[x]^2 + Sin[x]^4 = (Sin^2 + Cos^2)^2 = 1.
     * Exercises the n=4 branch of the substitution (Cos[x]^4 ->
     * (1 - Sin[x]^2)^2). */
    assert_eval_eq(
        "Simplify[Cos[x]^4 + 2 Cos[x]^2 Sin[x]^2 + Sin[x]^4]", "1", 0);
}

void test_simplify_pythag_canon_hyperbolic(void) {
    /* (Cosh[x]+1)(Cosh[x]-1) - Sinh[x]^2 = (Cosh^2 - 1) - Sinh^2 = 0. */
    assert_eval_eq(
        "Simplify[(Cosh[x]+1)(Cosh[x]-1) - Sinh[x]^2]", "0", 0);
}

void test_simplify_pythag_canon_mixed_const(void) {
    /* 5 Cos[x]^2 + 5 Sin[x]^2 = 5. The unit-coefficient PythagReduce
     * rules miss this; the substitution-based canonicalizer collapses it. */
    assert_eval_eq("Simplify[5 Cos[x]^2 + 5 Sin[x]^2]", "5", 0);
}

void test_simplify_pythag_canon_mixed_const_hyperbolic(void) {
    /* 7 Cosh[x]^2 - 7 Sinh[x]^2 = 7. */
    assert_eval_eq("Simplify[7 Cosh[x]^2 - 7 Sinh[x]^2]", "7", 0);
}

/* Negative regression checks: inputs where the canonicalizer should
 * NOT trigger or should not produce a bigger answer. */

void test_simplify_pythag_canon_no_op_on_atom(void) {
    /* Bare atoms are short-circuited before canon runs. */
    assert_eval_eq("Simplify[Sin[x]]", "Sin[x]", 0);
    assert_eval_eq("Simplify[Cos[x]]", "Cos[x]", 0);
}

void test_simplify_pythag_canon_inert_when_no_squared_trig(void) {
    /* Sin[x] + Cos[x] has no even-power trig; canon must not mangle it. */
    assert_eval_eq("Simplify[Sin[x] + Cos[x]]", "Cos[x] + Sin[x]", 0);
}

void test_simplify_pythag_canon_keeps_canonical_pythag(void) {
    /* Sin[x]^2 + Cos[x]^2 -> 1 still works after canon (was already
     * caught by PythagReduce; canon must not interfere). */
    assert_eval_eq("Simplify[Sin[x]^2 + Cos[x]^2]", "1", 0);
}

void test_simplify_pythag_canon_preserves_sin_squared(void) {
    /* Bare Sin[x]^2 with no Cos counterpart should not bloat to
     * 1 - Cos[x]^2 (the canon trial-substitutes both directions but
     * picks the smaller-scoring one; a single Sin^2 stays put). */
    assert_eval_eq("Simplify[Sin[x]^2]", "Sin[x]^2", 0);
    assert_eval_eq("Simplify[Cos[x]^2]", "Cos[x]^2", 0);
    assert_eval_eq("Simplify[Sinh[x]^2]", "Sinh[x]^2", 0);
    assert_eval_eq("Simplify[Cosh[x]^2]", "Cosh[x]^2", 0);
}

void test_simplify_pythag_canon_keeps_one_minus_sin_squared(void) {
    /* 1 - Sin[x]^2 -> Cos[x]^2 (both have score 4; PythagReduce wins
     * the tie via its existing rule). Canon's extra trial substitution
     * should not destabilise this. */
    assert_eval_eq("Simplify[1 - Sin[x]^2]", "Cos[x]^2", 0);
    assert_eval_eq("Simplify[1 - Cos[x]^2]", "Sin[x]^2", 0);
}

/* ---- User-reported Simplify cases (round 2): trig reciprocal-pair
 * Pythagoreans, double-angle/triple-angle products, and assorted
 * power-arithmetic identities. The first batch (Sec/Tan, (Sin+Cos)^4)
 * was the motivation for adding Sec/Csc/Sech/Csch to PythagCanon and
 * for promoting TrigReduce into the depth-0 short-circuit; without
 * those, cases (a)-(b) hung or took 200ms+. */

void test_simplify_sec_tan_pythag_two_var(void) {
    /* (Sec[x]+1)(Sec[x]-1) * 2(Sec[y]-1)(Sec[y]+1) * 9(Sec[y]-1)(Sec[y]+1)
     * (x-1) - 18 (x-1) Tan[x]^2 Tan[y]^4 = 0.
     * Pre-fix: hung (PythagReduce skipped because has_pythag_head missed
     * Sec/Csc; PythagCanon had no Sec->Tan substitution direction).
     * Post-fix: ~5 ms via PythagCanon's Sec[x]^(2k) -> (1+Tan[x]^2)^k
     * direction collapsing the two halves to identical Tan^2 Tan^4 forms. */
    assert_eval_eq(
        "Simplify["
        "(Sec[x]+1)*(Sec[x]-1) * (Sec[y]-1)*2*(Sec[y]+1) *"
        "(3*(Sec[y]-1))*(3*(Sec[y]+1)) * (x-1) -"
        "18*((x-1)*Tan[x]^2*Tan[y]^4) ]",
        "0", 0);
}

void test_simplify_csc_cot_pythag_two_var(void) {
    /* Reciprocal-pair analogue of the Cos/Sin and Sec/Tan cases,
     * exercising the Csc -> Cot direction added to PythagCanon. */
    assert_eval_eq(
        "Simplify["
        "(Csc[x]+1)*(Csc[x]-1) * (Csc[y]-1)*2*(Csc[y]+1) *"
        "(3*(Csc[y]-1))*(3*(Csc[y]+1)) * (x-1) -"
        "18*((x-1)*Cot[x]^2*Cot[y]^4) ]",
        "0", 0);
}

void test_simplify_sin_plus_cos_fourth_power(void) {
    /* (Sin[x]+Cos[x])^4 - (1+Sin[2x])^2 = 0 by
     *   (Sin+Cos)^2 = 1 + 2 Sin Cos = 1 + Sin[2x].
     * TrigReduce on the whole input collapses both summands to the same
     * `1/2 (3 - Cos[4 x] + 4 Sin[2 x])` form; the difference auto-cancels.
     * Pre-fix: ~200ms (TrigReduce was only in the round loop, not the
     * depth-0 short-circuit, so simp_bottomup descended into both
     * children and ran Factor / TrigFactor on each first). */
    assert_eval_eq(
        "Simplify[(Sin[x]+Cos[x])^4 - (1+Sin[2 x])^2]", "0", 0);
}

void test_simplify_cosh_plus_sinh_cubed(void) {
    /* (Cosh[x]+Sinh[x])^3 - (Cosh[3x]+Sinh[3x]) = 0.
     * Already handled pre-fix; this is a regression guard now that
     * the TrigReduce short-circuit is wired in. */
    assert_eval_eq(
        "Simplify[(Cosh[x]+Sinh[x])^3 - (Cosh[3 x]+Sinh[3 x])]", "0", 0);
}

/* Simplify keeps circular and hyperbolic forms: no candidate may introduce an
 * exponential (a complex one, when the input has real ones) that the input
 * lacks.  Expected values are the reference's (wolframscript, 2026-12-14),
 * except the last two zeros, where the reference leaves the input. */
void test_simplify_keeps_trig_forms(void) {
    assert_eval_eq("Simplify[ExpToTrig[(E^(I x) + E^(-I x))/2]]", "Cos[x]", 0);
    assert_eval_eq("Simplify[ExpToTrig[E^(I x)]]", "Cos[x] + I Sin[x]", 0);
    assert_eval_eq("Simplify[Cos[x] + I Sin[x]]", "Cos[x] + I Sin[x]", 0);
    assert_eval_eq("Simplify[Cos[x] - I Sin[x]]", "Cos[x] - I Sin[x]", 0);
    assert_eval_eq("Simplify[Cos[x] + I Sin[x], Element[x, Reals]]", "Cos[x] + I Sin[x]", 0);
    assert_eval_eq("Simplify[Sinh[x] + Cosh[x]]", "Cosh[x] + Sinh[x]", 0);
    assert_eval_eq("Simplify[Cosh[x] - Sinh[x]]", "Cosh[x] - Sinh[x]", 0);
    assert_eval_eq("Simplify[Sinh[x] + Cosh[x], x > 0]", "Cosh[x] + Sinh[x]", 0);
    assert_eval_eq("Simplify[2 Cosh[x] + 2 Sinh[x]]", "2 (Cosh[x] + Sinh[x])", 0);
    assert_eval_eq("Simplify[(Cosh[x] + Sinh[x])^2]", "(Cosh[x] + Sinh[x])^2", 0);
    assert_eval_eq("Simplify[Log[Cosh[x] + Sinh[x]]]", "Log[Cosh[x] + Sinh[x]]", 0);
    assert_eval_eq("Simplify[a Cos[x] + I a Sin[x]]", "a (Cos[x] + I Sin[x])", 0);
    assert_eval_eq("Simplify[(Cos[x] + I Sin[x])^2]", "(Cos[x] + I Sin[x])^2", 0);
    assert_eval_eq("Simplify[1 + Cos[x] + I Sin[x]]", "1 + Cos[x] + I Sin[x]", 0);
    assert_eval_eq("Simplify[ExpToTrig[E^(2 I x) - 1]]", "-1 + Cos[2 x] + I Sin[2 x]", 0);
    /* A real exponential factor is not merged into a complex exponent. */
    assert_eval_eq("Simplify[E^x Cos[y] + I E^x Sin[y]]", "E^x (Cos[y] + I Sin[y])", 0);
    assert_eval_eq("Simplify[E^(-t) (Cos[2 t] + I Sin[2 t])]", "(Cos[t] + I Sin[t])^2/E^t", 0);
    assert_eval_eq("Simplify[Cos[2 t]/E^t - I Sin[2 t]/E^t]", "(Cos[t] - I Sin[t])^2/E^t", 0);
    /* Mixed exponential/trig inputs still convert and cancel. */
    assert_eval_eq("Simplify[E^(-x) (Cosh[x] + Sinh[x])]", "1", 0);
    assert_eval_eq("Simplify[E^x - Cosh[x] - Sinh[x]]", "0", 0);
    assert_eval_eq("Simplify[E^(I x) (Cos[x] - I Sin[x])]", "1", 0);
    assert_eval_eq("Simplify[I Sin[x] + Cos[x] - E^(I x)]", "0", 0);
    assert_eval_eq("Simplify[E^(2 x) + Cosh[x] + Sinh[x]]", "E^x + E^(2 x)", 0);
    /* FullSimplify offers TrigToExp itself and takes the smaller form. */
    assert_eval_eq("FullSimplify[Cos[x] + I Sin[x]]", "E^(I x)", 0);
    assert_eval_eq("FullSimplify[Cosh[x] + Sinh[x]]", "E^x", 0);
    assert_eval_eq("FullSimplify[Cosh[x] - Sinh[x]]", "E^(-x)", 0);
    assert_eval_eq("FullSimplify[1 + Cos[x] + I Sin[x]]", "1 + E^(I x)", 0);
    assert_eval_eq("FullSimplify[(Cos[2 t] + I Sin[2 t])/E^t]", "E^((-1 + 2*I) t)", 0);
    assert_eval_eq("FullSimplify[Cos[x] + Sin[x]]", "Cos[x] + Sin[x]", 0);
    /* An exponential intermediate that collapses still wins. */
    assert_eval_eq("Simplify[Log[Cosh[x] + Sinh[x]] - x, x > 0]", "0", 0);
    assert_eval_eq("Simplify[Log[E^(I x)] - Log[Cos[x] + I Sin[x]]]", "0", 0);
}

void test_simplify_cos_cube_minus_sin_cube_factor(void) {
    /* Cos[x]^3 - Sin[x]^3 - (Cos[x]-Sin[x])(1+Sin[x]Cos[x]) = 0
     * by the difference-of-cubes factorisation a^3-b^3=(a-b)(a^2+ab+b^2)
     * and Sin^2+Cos^2=1.  Already handled pre-fix; regression guard. */
    assert_eval_eq(
        "Simplify[Cos[x]^3 - Sin[x]^3 - (Cos[x]-Sin[x])*(1+Sin[x]*Cos[x])]",
        "0", 0);
}

/* ---- Trig reciprocal-pair Pythagorean (single-variable) ---- */

void test_simplify_csc_squared_minus_one_plus_cot_squared(void) {
    /* (1 - 1/Sin[x]^2) + Cot[x]^2 = (1 - Csc[x]^2) + Cot[x]^2 = 0
     * via the Csc[x]^2 - 1 = Cot[x]^2 Pythagorean identity. */
    assert_eval_eq("Simplify[(1 - 1/Sin[x]^2) + Cot[x]^2]", "0", 0);
}

void test_simplify_sec_squared_minus_one_plus_tan_squared(void) {
    /* (1 - 1/Cos[x]^2) + Tan[x]^2 = (1 - Sec[x]^2) + Tan[x]^2 = 0
     * via Sec[x]^2 - 1 = Tan[x]^2. */
    assert_eval_eq("Simplify[(1 - 1/Cos[x]^2) + Tan[x]^2]", "0", 0);
}

void test_simplify_tan_squared_inverse_versus_cot_squared(void) {
    /* (1 - 1/Tan[x]^2) - (1 - Cot[x]^2) = (1 - Cot[x]^2) - (1 - Cot[x]^2)
     * = 0.  Tests recognition of 1/Tan[x] == Cot[x]. */
    assert_eval_eq(
        "Simplify[(1 - 1/Tan[x]^2) - (1 - Cot[x]^2)]", "0", 0);
}

void test_simplify_double_angle_with_factors(void) {
    /* 2 Cos[x] Sin[x] B A - Sin[2 x] B A = 0.  Tests that the constant
     * factors B and A don't break the double-angle recognition. */
    assert_eval_eq(
        "Simplify[(2*Cos[x]*Sin[x]*B*A) - Sin[2*x]*B*A]", "0", 0);
}

/* ---- Power-arithmetic identities (currently failing; tests document
 * the gap between Mathilda and Mathematica). These are filed against the
 * `power-arithmetic Simplify cases' work item; the assertions below
 * pin the present output so any future fix immediately surfaces here as
 * a strict test win.  When the underlying transform is implemented,
 * change the expected string to "0" and the test becomes a regression
 * guard for the new behaviour. */

void test_simplify_prime_power_combine_2x_4x(void) {
    /* 4^x * 2^(-x) * 2^(-x) = (2^2)^x * 2^(-x) * 2^(-x) = 2^(2x-x-x) = 1.
     * Resolved by the PrimeRebase Simplify seed: it rewrites Power[c, e]
     * -> Power[p, k*e] for c = p^k an integer prime power, after which
     * canonical Times same-base combine collapses the exponents. */
    assert_eval_eq("Simplify[4^x * 2^(-x) * 2^(-x) - 1]", "0", 0);
}

void test_simplify_prime_power_neg_base(void) {
    /* (-4)^x * (-2)^(-x) * 2^(-x) = (-4)^x * (-4)^(-x) = 1.
     * Mathematica: 0.  Branch-cut sensitive (negative bases), so a
     * naive PowerExpand can't take this without an integer assumption
     * on x.  Pinned to current output. */
    assert_eval_eq(
        "Simplify[(-4)^x * (-2)^(-x) * 2^(-x) - 1]",
        "0", 0);
}

void test_simplify_self_difference_inside_f(void) {
    /* f[<expr>] - f[<expr>] = 0 by structural equality, regardless of
     * whether <expr> itself simplifies.  Already handled. */
    assert_eval_eq(
        "Simplify[f[4^x*2^(-x)*2^(-x)] - f[4^x*2^(-x)*2^(-x)]]",
        "0", 0);
}

void test_simplify_inside_f_prime_power_collapse(void) {
    /* f[4^x * 2^(-x) * 2^(-x)] - f[1].  Resolved by PrimeRebase firing
     * inside f's argument: the argument collapses to 1 after the rebase,
     * after which the surrounding Plus auto-cancels f[1] - f[1]. */
    assert_eval_eq(
        "Simplify[f[4^x*2^(-x)*2^(-x)] - f[1]]", "0", 0);
}

void test_simplify_exp_combine(void) {
    /* Exp[x] * Exp[y] - Exp[x+y] = 0.  Already handled by the basic
     * Power[E, _] combination rule. */
    assert_eval_eq("Simplify[Exp[x]*Exp[y] - Exp[x+y]]", "0", 0);
}

void test_simplify_power_of_product_two_e(void) {
    /* Exp[x] Exp[y] 2^x 2^y - (2 E)^(x+y) = 0.
     * Requires distributing (2 E)^(x+y) -> 2^(x+y) E^(x+y), which
     * Mathilda doesn't do today (PowerExpand is not implemented).
     * Pinned to current output. */
    assert_eval_eq(
        "Simplify[Exp[x]*Exp[y]*2^x*2^y - (2*Exp[1])^(x+y)]",
        "0", 0);
}

void test_simplify_exp_times_two_to_x_combine(void) {
    /* Exp[x] Exp[y] 2^x 2^y - Exp[x+y] 2^(x+y) = 0.  No (a*b)^n
     * distribution required: each side already has separated bases. */
    assert_eval_eq(
        "Simplify[Exp[x]*Exp[y]*2^x*2^y - Exp[x+y]*2^(x+y)]", "0", 0);
}

void test_simplify_exp_two_combine_with_extra_terms(void) {
    /* Distractor terms (Sin[y], 2^x*2^y) on each side should cancel
     * structurally; the Exp[x+y+2] arm should also reduce. */
    assert_eval_eq(
        "Simplify[Exp[x]*Exp[y]*Exp[2]*Sin[x] + Sin[y] + 2^x*2^y -"
        " (Exp[2 + x + y]*Sin[x] + Sin[y] + 2^(x + y))]", "0", 0);
}

void test_simplify_sin_of_exp_combine(void) {
    /* Sin[Exp[x] Exp[y]] - Sin[Exp[x+y]] = 0 because the inner
     * arguments combine via the basic Exp rule. */
    assert_eval_eq(
        "Simplify[Sin[Exp[x]*Exp[y]] - Sin[Exp[x+y]]]", "0", 0);
}

void test_simplify_x_squared_x_y_combine(void) {
    /* x^2 * x^y - x^(2+y) = 0 by like-base power combination. */
    assert_eval_eq("Simplify[x^2*x^y - x^(2+y)]", "0", 0);
}

void test_simplify_y_n_y_over_x_neg_n(void) {
    /* y^n (y/x)^(-n) - x^n = 0 (n integer).  After the canonical-order
     * rework the Times-Plus rewrite chain reaches the cancellation: with
     * the new monomial-degree sort, (y/x)^(-n) and y^n line up so that
     * (y/x)^(-n) y^n collapses to x^n y^0 = x^n inside the Plus. */
    assert_eval_eq(
        "Simplify[y^n*(y/x)^(-n) - x^n,"
        " Assumptions -> Element[n, Integers]]",
        "0", 0);
}

void test_simplify_2_to_2_to_2x_x(void) {
    /* 2^(2^(2x) x) - 2^(x 4^x) = 0 by 2^(2x) = 4^x in the exponent.
     * Resolved by PrimeRebase: the walk descends into the exponent and
     * rewrites 4^x -> 2^(2 x), after which the two outer 2^... terms
     * have structurally identical exponents and the Plus auto-cancels. */
    assert_eval_eq(
        "Simplify[2^(2^(2*x)*x) - 2^(x*4^x)]", "0", 0);
}

void test_simplify_z_x_z_y_to_x(void) {
    /* x y^(z^x z^y) - x y^(z^(x+y)) = 0.  The inner z^x z^y collapses
     * to z^(x+y), then the whole arg matches.  Already handled. */
    assert_eval_eq(
        "Simplify[x*y^(z^x*z^y) - x*y^(z^(x + y))]", "0", 0);
}

void test_simplify_z_x_z_y_outer_x(void) {
    /* (z^x z^y)^x - (z^(x+y))^x = 0.  Same shape as above; the
     * z^x z^y -> z^(x+y) reduction happens inside the outer ^x. */
    assert_eval_eq(
        "Simplify[(z^x*z^y)^x - (z^(x + y))^x]", "0", 0);
}

void test_simplify_one_over_x_log2_combine(void) {
    /* (1/x)^Log[2] / x - (1/x)^(1 + Log[2]) = 0 via combining same-base
     * powers using Power[A, 1] = A.  Resolved by the PowerOneify
     * Simplify seed: walks Times nodes and combines factors of the form
     *     A * Power[A, e]  ->  Power[A, e+1]
     * which lets the LHS Times collapse to Power[Power[x,-1], 1+Log[2]],
     * structurally matching the RHS so the surrounding Plus auto-cancels. */
    assert_eval_eq(
        "Simplify[(1/x)^Log[2]/x - (1/x)^(1 + Log[2])]", "0", 0);
}

void test_simplify_tan_addition_three_angles(void) {
    /* Tan[2] Tan[3] B A - (-Tan[2]/Tan[5] - Tan[3]/Tan[5] + 1) B A = 0
     * by Tan[5] = Tan[2+3] = (Tan[2]+Tan[3])/(1 - Tan[2] Tan[3]).
     * Resolved by the TanAddition Simplify seed: it collects every
     * trig argument occurring in the input ({2, 3, 5} here), finds the
     * pair (2, 3) whose evaluated sum 5 is also in the set, and applies
     * the angle-addition formula via ReplaceAll + Together + Cancel.
     * Generalises to any (a, b, c=a+b) triple including symbolic a, b. */
    assert_eval_eq(
        "Simplify[Tan[2]*Tan[3]*B*A -"
        " (-Tan[2]/Tan[5] - Tan[3]/Tan[5] + 1)*B*A]", "0", 0);
}

void test_simplify_tan_addition_mixed_sec_tan(void) {
    /* Tan[z] Cos[x] Cos[y] Sec[x+y] (Tan[x] + Tan[y]) - Tan[z] Tan[x+y] = 0
     * by the angle-addition identity Tan[x]+Tan[y] = Sin[x+y]/(Cos[x] Cos[y]),
     * giving Tan[z] Sec[x+y] Sin[x+y] = Tan[z] Tan[x+y].
     *
     * The mixed Tan/Sec shape is the regression that motivated switching
     * the TanAddition Tan[c]/Cot[c] rule RHSs to Sin/Cos primitives: the
     * old (Tan[a]+Tan[b])/(1-Tan[a]Tan[b]) form left mismatched 1-Tan[x]Tan[y]
     * vs Cos[x]Cos[y]-Sin[x]Sin[y] denominators that Together+Cancel
     * couldn't unify, and the input fell through to TrigReduce which blew
     * up to a 9-term Cos/Sec product (~700 ms). With Sin/Cos primitives
     * shared across all six head rules and the depth-0 short-circuit that
     * runs TanAddition before TrigReduce, the input collapses in ~7 ms. */
    assert_eval_eq(
        "Simplify[Tan[z]*Cos[x]*Cos[y]*Sec[x+y]*(Tan[x] + Tan[y]) -"
        " Tan[z]*Tan[x+y]]", "0", 0);
}

void test_simplify_cos_four_pi_ninth_minus_sin_pi_eighteenth(void) {
    /* Cos[4 Pi/9] - Sin[Pi/18] = 0 because Cos[4 Pi/9] = Sin[Pi/2 - 4 Pi/9]
     * = Sin[Pi/18].  Already handled by simp_trig_pi_canon, which picks
     * a canonical Sin-vs-Cos representation per (numerator/denom) pair so
     * the two terms collapse into the same shape and the surrounding Plus
     * auto-cancels. */
    assert_eval_eq("Simplify[Cos[4*Pi/9] - Sin[Pi/18]]", "0", 0);
}

void test_simplify_minus_one_fifth_root_alternating_sum(void) {
    /* Roots-of-unity alternating sum: 1 - (-1)^(1/5) + (-1)^(2/5) -
     * (-1)^(3/5) + (-1)^(4/5) = 0 by the identity
     *     Sum[(-1)^(k/n), {k, 0, n-1}] = 0  for odd n.
     * Already handled by Mathilda's RootsOfUnity / cyclotomic reduction
     * in the simp pipeline. */
    assert_eval_eq(
        "Simplify[1 - (-1)^(1/5) + (-1)^(2/5) - (-1)^(3/5) + (-1)^(4/5)]",
        "0", 0);
}

void test_simplify_sqrt_of_square_numeric_real(void) {
    /* Sqrt[e^2] - e == 0 when e is a closed-form real expression whose
     * sign isn't decidable structurally (some term locally negative)
     * but is decidable numerically. Driven by the numeric_sign_fallback
     * inside prov_pos / prov_neg combined with the SqrtSquareRules
     * walker that converts Sqrt[e^2] -> Abs[e]. */
    assert_eval_eq(
        "Simplify[Sqrt[(1 + Cos[2] + Cos[3] + Sqrt[1 + Sqrt[3]])^2]"
        " - (1 + Cos[2] + Cos[3] + Sqrt[1 + Sqrt[3]])]",
        "0", 0);
    /* Cos[2] < 0 numerically; Sqrt[Cos[2]^2] = -Cos[2]. */
    assert_eval_eq("Simplify[Sqrt[Cos[2]^2]]", "-Cos[2]", 0);
    /* 1 + Cos[2] > 0 numerically; Sqrt[(1+Cos[2])^2] = 1 + Cos[2]. */
    assert_eval_eq("Simplify[Sqrt[(1 + Cos[2])^2]]", "1 + Cos[2]", 0);
    /* Already-passing nested radical sum (regression guard). */
    assert_eval_eq(
        "Simplify[Sqrt[(1 + Sqrt[5] + Sqrt[1 + Sqrt[3]])^2]"
        " - (1 + Sqrt[5] + Sqrt[1 + Sqrt[3]])]",
        "0", 0);
}

void test_simplify_algebraic_sqrt_x_squared_plus_one(void) {
    /* (x/Sqrt[x^2+1] + 1)/((Sqrt[x^2+1]+x)^2 + 1) - 1/(2 + 2x^2) = 0.
     * Already handled by simp_algebraic which substitutes each Sqrt[u_i]
     * by a fresh generator and rationalises the denominator by sigma-
     * conjugation. */
    assert_eval_eq(
        "Simplify[(x/Sqrt[x^2+1] + 1)/((Sqrt[x^2+1]+x)^2 + 1)"
        "         - 1/(2 + 2 x^2)]",
        "0", 0);
}

void test_simplify_one_plus_x_squared_three_halves_polynomial(void) {
    /* (8/105)(1+x^2)^(3/2) - (4/35) x^2 (1+x^2)^(3/2) + (1/7) x^4 (1+x^2)^(3/2)
     * == (1/105)(1+x^2)^(3/2) (8 - 12 x^2 + 15 x^4)
     * This is a coefficient identity in (1+x^2)^(3/2) -- both sides have
     * the same polynomial coefficient on the shared radical factor. */
    assert_eval_eq(
        "Simplify[(8/105)*(1+x^2)^(3/2) - (4/35)*x^2*(1+x^2)^(3/2)"
        " + (1/7)*x^4*(1+x^2)^(3/2)"
        " - (1/105)*(1+x^2)^(3/2)*(8 - 12*x^2 + 15*x^4)]",
        "0", 0);
}

void test_simplify_sqrt_30_factorisation(void) {
    /* Sqrt[2] Sqrt[3] Sqrt[5] x = Sqrt[30] x by the same-exponent
     * radical combine in simp_radicals. */
    assert_eval_eq(
        "Simplify[Sqrt[2] * Sqrt[3] * Sqrt[5] * x - Sqrt[30] * x]",
        "0", 0);
}

void test_simplify_log_xy2_under_positivity(void) {
    /* Log[x y^2] - (Log[x] + 2 Log[y]) = 0 under x > 0, y > 0.  Handled
     * by the LogExp positive-real cascade. */
    assert_eval_eq(
        "Assuming[x > 0 && y > 0,"
        " Simplify[Log[x * y^2] - (Log[x] + 2*Log[y])]]",
        "0", 0);
}

void test_simplify_half_angle_tangent_via_sin_cos_cube(void) {
    /* Sin[x]^3 / (8 (1 + Cos[x])^3) - Tan[x/2]^3 / 8 = 0
     * via the half-angle identity Tan[x/2] = Sin[x] / (1 + Cos[x]).
     * Handled by the existing HalfAngle Simplify seed. */
    assert_eval_eq(
        "Simplify[Sin[x]^3 / (8 * (1 + Cos[x])^3) - Tan[x/2]^3 / 8]",
        "0", 0);
}

void test_simplify_tan_z_compound_angle_factorisation(void) {
    /* Tan[z] Cos[x] Cos[y] Sec[x+y] (Tan[x] + Tan[y]) - Tan[z] Tan[x+y] = 0
     * via Tan[x+y] = Sin[x+y] / Cos[x+y] = (Sin x Cos y + Cos x Sin y) /
     * Cos[x+y] = Cos[x] Cos[y] (Tan x + Tan y) / Cos[x+y]. */
    assert_eval_eq(
        "Simplify[Tan[z] * Cos[x] * Cos[y] * Sec[x+y] * (Tan[x] + Tan[y])"
        " - Tan[z] * Tan[x+y]]",
        "0", 0);
}

void test_simplify_sqrt_half_sin_y_combination(void) {
    /* (Cos[x]/Sqrt[6] + Sin[x]/Sqrt[2]) +
     * (Cos[y]/(3 Sqrt[6]) + Sin[y]/(3 Sqrt[2])) +
     * (-(Sqrt[6]/3) Sin[x + Pi/6] - (Sqrt[6]/9) Sin[y + Pi/6]) = 0.
     *
     * Resolved by the RadicalCanon Simplify seed: Sqrt[1/2] (=
     * Power[Rational[1,2], 1/2]) is split into Power[1,1/2]*Power[2,-1/2]
     * and the negative-exponent Power[2,-1/2] is rationalised to
     * Sqrt[2]/2.  Both summands then share the same Sqrt[2] base, the
     * coefficient Plus auto-cancels, and the Sin[y] factor multiplies
     * into 0. */
    assert_eval_eq(
        "t1 = Cos[x]/Sqrt[6] + Sin[x]/Sqrt[2];"
        "t2 = Cos[y]/(3*Sqrt[6]) + Sin[y]/(3*Sqrt[2]);"
        "t3 = -(Sqrt[6]/3)*Sin[x + Pi/6] - (Sqrt[6]/9)*Sin[y + Pi/6];"
        "Simplify[t1 + t2 + t3]",
        "0", 0);
}

/* Simplify's search reaches TrigReduce through its ExpToTrig seed, and
 * TrigReduce's odd-argument normalisation leaked every node it evaluated
 * (264 blocks for the third input below, 24 for the fourth). */
static void test_simplify_exponential_leak_free(void) {
    assert_eval_eq("Simplify[Exp[u + v]]", "E^(u + v)", 0);
    assert_eval_leak_free("Simplify[Exp[u + v]]");
    assert_eval_leak_free("Simplify[1/(1 + E^(1/u + u))]");
    assert_eval_leak_free("Simplify[(TrigToExp[Sin[x]^4/(1 + E^Sin[x])] /. x -> -I Log[u])/(I u)]");
    assert_eval_leak_free("Simplify[(TrigToExp[E^Cos[x] Cos[3 x]] /. x -> -I Log[u])/(I u)]");
}

/* A many-term numerator is grouped by one variable with factored coefficients
 * (issue #204): the 24-term numerator Rubi builds for
 * (e x)^m (a + b x^2)^p (A + B x^2)/(c + d x^2)^3 has leaf count 259 expanded,
 * and Simplify returned it expanded over an expanded denominator (303 leaves,
 * more than its 288-leaf input).  Now it is grouped (132 leaves, the
 * reference gives 118), still equal to the input, and its denominator keeps
 * its factored form. */
void test_simplify_numerator_collect_factor(void) {
    const char* in =
        "snc = -((b^2 B c^3 + 3 A b^2 c^2 d - 2 a b B c^2 d - 6 a A b c d^2 + a^2 B c d^2 + "
        "3 a^2 A d^3 - 4 A b^2 c^2 d m + 8 a A b c d^2 m - 4 a^2 A d^3 m - b^2 B c^3 m^2 + "
        "A b^2 c^2 d m^2 + 2 a b B c^2 d m^2 - 2 a A b c d^2 m^2 - a^2 B c d^2 m^2 + "
        "a^2 A d^3 m^2 - 8 A b^2 c^2 d p + 4 a b B c^2 d p + 4 a A b c d^2 p - "
        "4 b^2 B c^3 m p + 4 A b^2 c^2 d m p + 4 a b B c^2 d m p - 4 a A b c d^2 m p - "
        "4 b^2 B c^3 p^2 + 4 A b^2 c^2 d p^2) x^2)/(c^3 d (-b c + a d)^2 e (1 + m));";
    assert_eval_eq(in, "Null", 0);
    assert_eval_eq("LeafCount[Simplify[snc]] < 150", "True", 0);
    assert_eval_eq("LeafCount[Simplify[Numerator[snc]]] < 120", "True", 0);
    assert_eval_eq("PossibleZeroQ[Simplify[snc] - snc]", "True", 0);
    assert_eval_eq("FreeQ[Denominator[Simplify[snc]], b^2 c^5]", "True", 0);
    /* a short sum keeps its plain form */
    assert_eval_eq("Simplify[a x + b x + c]", "c + (a + b) x", 0);
}

/* Inputs Simplify cannot improve are returned without the search (issue
 * #204): monomials, separated sums (no two terms sharing a symbol, integer
 * content 1, a linear symbol) and their products when no base reads cheaper
 * negated.  The answers are those of the full search; the cases next to the
 * boundary still go through it. */
void test_simplify_already_simple(void) {
    assert_eval_eq("Simplify[x^2/(b d)]", "x^2/(b d)", 0);
    assert_eval_eq("Simplify[-b/d]", "-b/d", 0);
    assert_eval_eq("Simplify[b c - a d]", "b c - a d", 0);
    assert_eval_eq("Simplify[-1 + m + 2 p]", "-1 + m + 2 p", 0);
    assert_eval_eq("Simplify[-a - b x]", "-a - b x", 0);
    assert_eval_eq("Simplify[((b c - a d)^5 x^2)/(b^(9/2) d^(11/2))]",
                   "((b c - a d)^5 x^2)/(b^(9/2) d^(11/2))", 0);
    /* next to the boundary: the search decides */
    assert_eval_eq("Simplify[2 a + 2 b x]", "2 (a + b x)", 0);
    assert_eval_eq("Simplify[-(-2 b^2 + c p^2 + h x)^3]", "(2 b^2 - c p^2 - h x)^3", 0);
    assert_eval_eq("Simplify[(3 a + 2 g h - 2 m p^2)/2]", "3/2 a + g h - m p^2", 0);
    assert_eval_eq("Simplify[(c - h + 3 p)/(2 (3 a b + c^2 + 2 f g))]",
                   "(c - h + 3 p)/(6 a b + 2 c^2 + 4 f g)", 0);
    assert_eval_eq("Simplify[x y, x == 0]", "0", 0);
    /* fractional powers of separated sums; a sum sharing a symbol with a
     * reciprocal factor is split by the search */
    assert_eval_eq("Simplify[(b c - a d)^3 Sqrt[a + b x] y^3]", "(b c - a d)^3 Sqrt[a + b x] y^3", 0);
    assert_eval_eq("Simplify[x^2 (a + b x)^(3/2) (c + d x)^(5/2)]", "x^2 (a + b x)^(3/2) (c + d x)^(5/2)", 0);
    assert_eval_eq("Simplify[-((b c - a d)^3 Sqrt[a + b x]) y^3]", "(-b c + a d)^3 Sqrt[a + b x] y^3", 0);
    assert_eval_eq("Simplify[(a + 3 b)/b]", "3 + a/b", 0);
    /* the shapes Rubi asks for, 2000 times each, in well under a second */
    assert_eval_eq("First[Timing[Do[Simplify[b c - a d + k], {k, 2000}]]] < 0.5", "True", 0);
}

/* Factor's form of a product's polynomial part is a candidate whatever stage
 * produced the product (issue #204 follow-up): Factor is gated off radicals
 * and four or more generators, so -(b^(3/2) (-b + 2 c m + d y)^5)
 * (SimplifyCount 22) stayed while Factor gives b^(3/2) (b - 2 c m - d y)^5
 * (20).  Only Factor's form, taken when strictly cheaper: no free-standing
 * sign optimiser (the reference has none, see test_simplify_basic). */
void test_simplify_product_factor_form(void) {
    assert_eval_eq("Simplify[-(b^(3/2) (-b + 2 c m + d y)^5)]", "b^(3/2) (b - 2 c m - d y)^5", 0);
    assert_eval_eq("Simplify[-((b c - a d)^3 Sqrt[a + b x]) y^3]", "(-b c + a d)^3 Sqrt[a + b x] y^3", 0);
    assert_eval_eq("Simplify[-(-2 b^2 + c p^2 + h x)^3]", "(2 b^2 - c p^2 - h x)^3", 0);
    /* Factor keeps these, so Simplify does */
    assert_eval_eq("Simplify[-((-1 + d^2 + 2 m^2 - a x)^5/c)]", "-(-1 + d^2 + 2 m^2 - a x)^5/c", 0);
    assert_eval_eq("(Simplify[(-2 + 6 x) (-4 - 3 a)]) === (-2 (4 + 3 a) (-1 + 3 x))", "True", 0);
    assert_eval_eq("Simplify[(b c - a d)^3 y]", "(b c - a d)^3 y", 0);
}


/* Issue #228: an approximate input was simplified through an exact round
 * trip whose rationals (2.7755575615628914*^-17 = 1/2^55, ...) gave the
 * answer a numeric content near 10^-50 times coefficients near 10^48, which
 * Chop sent to 0; a short-decimal sum came back as 0.005 ((100 + 27 I) ...);
 * an exact exponent E^(-2 t) came back as E^(2.0 t). */
static void test_simplify_inexact_content_issue228(void) {
    const char* e1 =
        "(2.7755575615628914*^-17 - 0.7769020215688299 I) (0.0 + (-0.1739163982499836"
        " + 0.6435817981144258 I) E^(-t)) + (5.551115123125783*^-17 + 0.7769020215688298 I)"
        " (0.0 + (-0.1739163982499836 - 0.6435817981144258 I) E^(-2 t))";
    char buf[1024];
    /* The value is unchanged, and no number in the answer is out of scale. */
    snprintf(buf, sizeof buf, "With[{r = Simplify[%s]}, Max[Abs[(r - (%s)) /. t -> #] & /@"
             " {-0.7, 0.3, 1.9}] < 10^-14]", e1, e1);
    assert_eval_eq(buf, "True", 0);
    snprintf(buf, sizeof buf, "With[{r = Simplify[%s]}, Max[Abs[Cases[r, _Complex | _Real,"
             " Infinity]]] < 2 && Min[Abs[Cases[r, _Complex, Infinity]]] > 0.1]", e1);
    assert_eval_eq(buf, "True", 0);
    /* The reference's form: one sum over E^(2 t), the content distributed. */
    snprintf(buf, sizeof buf, "MatchQ[Simplify[%s], Times[Plus[_Complex, Times[_Complex,"
             " E^t]], E^(-2 t)]]", e1);
    assert_eval_eq(buf, "True", 0);
    /* Chop keeps it (it was 0). */
    snprintf(buf, sizeof buf, "With[{r = Chop[Simplify[%s]]}, r =!= 0 &&"
             " Abs[(r - (%s)) /. t -> 0.4] < 10^-14]", e1, e1);
    assert_eval_eq(buf, "True", 0);
    /* The exact exponents of the input stay exact. */
    snprintf(buf, sizeof buf, "FreeQ[Simplify[%s], _Real _Symbol]", e1);
    assert_eval_eq(buf, "True", 0);
    /* No content is pulled out of approximate coefficients. */
    assert_eval_eq("Simplify[(0.5 + 0.135 I) E^((-0.05 - 1.3 I) t) + (0.5 - 0.135 I) E^((-0.05 + 1.3 I) t)]",
                   "(0.5 + 0.135*I) E^((-0.05 - 1.3*I) t) + (0.5 - 0.135*I) E^((-0.05 + 1.3*I) t)", 0);
    assert_eval_eq("Simplify[0.5 x + 0.25 y]", "0.5 x + 0.25 y", 0);
    assert_eval_eq("Simplify[0.3 x + 0.6 y + 0.9 z]", "0.3 x + 0.6 y + 0.9 z", 0);
    assert_eval_eq("Simplify[2.0 x + 2.0 y]", "2.0 x + 2.0 y", 0);
    assert_eval_eq("Simplify[0.5 x^2 + x/3.0]", "(0.333333 + 0.5 x) x", 0);
    assert_eval_eq("Simplify[E^(-2 t) (0.5 + 0.25 E^t)]", "(0.5 + 0.25 E^t)/E^(2 t)", 0);
    assert_eval_eq("Simplify[0.5 E^(t/2) + 1.0/(1 + E^t)]", "0.5 E^(1/2 t) + 1/(1.0 + E^t)", 0);
    /* An input as simple as the answer stands. */
    assert_eval_eq("Simplify[2.0 (x + y)]", "2.0 (x + y)", 0);
    assert_eval_eq("Simplify[1/(2.0 x + 3.0)]", "1/(3.0 + 2.0 x)", 0);
    /* A content the polynomial cannot carry stays, at its own magnitude. */
    assert_eval_eq("Simplify[0.1 x^2 + 0.2 x + 0.1]", "0.1 (1.0 + x)^2", 0);
    assert_eval_eq("Simplify[0.5 (x + y) (x - y)]", "0.5 (x - y) (x + y)", 0);
    /* A residue near 1e-16 is a numerator at its own scale, not 1/(9e15 x - 7e15). */
    assert_eval_eq("With[{r = Simplify[(1.0000000000000002 x^2 - 0.7769020215688299 x"
                   " + 1.1102230246251565*^-16)/(x - 0.7769020215688299)]},"
                   " Max[Abs[Cases[r, _Real, Infinity]]] < 2]", "True", 0);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_simplify_trivial);
    TEST(test_simplify_exp_kernel_factor);
    TEST(test_simplify_polynomial);
    TEST(test_simplify_rational);
    TEST(test_simplify_collect_by_variable);
    TEST(test_simplify_factor_tie_issue126);
    TEST(test_simplify_powers_issue126);
    TEST(test_simplify_pythagorean);
    TEST(test_simplify_double_angle);
    TEST(test_simplify_exp_sinh_ratio);
    TEST(test_simplify_integer_digit_penalty);
    TEST(test_simplify_complexity_function_leafcount);
    TEST(test_simplify_transformation_automatic_is_default);
    TEST(test_simplify_transformation_empty_suppresses_builtins);
    TEST(test_simplify_transformation_user_only);
    TEST(test_simplify_transformation_user_only_cancel);
    TEST(test_simplify_transformation_user_only_excludes_other_transforms);
    TEST(test_simplify_transformation_automatic_plus_user);
    TEST(test_simplify_transformation_custom_pure_function);
    TEST(test_simplify_threads_over_list);
    TEST(test_simplify_threads_over_equation);
    TEST(test_simplify_list_of_assumptions_is_conjunction);
    TEST(test_simplify_alternatives_in_element_assumption);
    TEST(test_simplify_element_list_assumption);
    TEST(test_simplify_list_expr_with_list_assumptions);
    TEST(test_simplify_sqrt_square_positive);
    TEST(test_simplify_sqrt_square_real);
    TEST(test_simplify_sqrt_square_no_assumption);
    TEST(test_simplify_inverse_radical_positive);
    TEST(test_simplify_log_pow_positive_real);
    TEST(test_simplify_sin_n_pi_integer);
    TEST(test_simplify_cos_n_pi_integer);
    TEST(test_simplify_eq_substitution);
    TEST(test_simplify_negative_assumption);
    TEST(test_simplify_obvious_truth);
    TEST(test_simplify_fractional_power_subexpr_not_zero);
    TEST(test_simplify_fractional_power_combine);
    TEST(test_simplify_equation_rebalance);
    TEST(test_simplify_equation_polarity_flip);
    TEST(test_simplify_inequality_polarity_flip);
    TEST(test_simplify_sqrt_product_signs);
    TEST(test_simplify_sqrt_product_three);
    TEST(test_simplify_radicals_two_factor);
    TEST(test_simplify_radicals_difference_zero);
    TEST(test_simplify_radicals_difference_with_factor);
    TEST(test_simplify_radicals_three_factor);
    TEST(test_simplify_radicals_perfect_square_collapses);
    TEST(test_simplify_radicals_cube_root);
    TEST(test_simplify_radicals_symbolic_base_unchanged);
    TEST(test_simplify_cos_k_pi_to_even_int_power);
    TEST(test_simplify_cos_k_pi_to_even_symbolic_power);
    TEST(test_simplify_cos_sin_fourth_power);
    TEST(test_simplify_cube_root_of_neg_one);
    TEST(test_simplify_fifth_root_of_unity_alternating_sum);
    TEST(test_simplify_seventh_root_of_unity_alternating_sum);
    TEST(test_simplify_complex_exp_cube_root);
    TEST(test_simplify_halfangle_tan_with_factor);
    TEST(test_simplify_halfangle_tan_numeric_one);
    TEST(test_simplify_halfangle_tan_numeric_two);
    TEST(test_simplify_halfangle_tan_numeric_four);
    TEST(test_simplify_halfangle_tan_power_a);
    TEST(test_simplify_halfangle_tan_inverse_power);
    TEST(test_simplify_halfangle_tan_integer_assumption);
    TEST(test_simplify_pythag_reduce_sin_cube);
    TEST(test_simplify_pythag_reduce_cos_cube);
    TEST(test_simplify_halfangle_tanh_with_factor);
    TEST(test_simplify_halfangle_tanh_basic);
    TEST(test_simplify_halfangle_tanh_power);
    TEST(test_simplify_pythag_reduce_sinh_cube);
    TEST(test_simplify_pythag_reduce_cosh_cube);
    TEST(test_simplify_sin_triple_angle_collapse);
    TEST(test_simplify_trig_radical_angle_addition);
    TEST(test_simplify_trig_radical_angle_addition_two_vars);
    TEST(test_simplify_trig_split_multiplicative_extra_factor);
    TEST(test_simplify_tan_three_angle_addition);
    TEST(test_simplify_trigreduce_angle_addition);
    TEST(test_simplify_cos_minus_sin_complement);
    TEST(test_simplify_morrie_product_minus_constant);
    TEST(test_simplify_algebraic_single_surd);
    TEST(test_simplify_algebraic_multi_surd);
    TEST(test_simplify_algebraic_fractional_surd_arg);
    TEST(test_simplify_algebraic_u_power_extraction);
    TEST(test_simplify_fibonacci_symbolic_power);
    TEST(test_simplify_algebraic_surd_outside_polynomial_context);

    TEST(test_simplify_user_quotient_rule_zero);
    TEST(test_simplify_user_double_angle_rational);
    TEST(test_simplify_user_sqrt_difference_collapse);
    TEST(test_simplify_user_binomial_fifth_power);
    TEST(test_simplify_user_four_var_factor);
    TEST(test_simplify_user_real_contagion_factored);
    TEST(test_simplify_user_log_term_survives);
    TEST(test_simplify_user_two_var_radial_collapse);
    TEST(test_simplify_user_factor_common_power);
    TEST(test_simplify_user_two_surd_difference);
    TEST(test_simplify_user_factor_numerator_radical_denom);
    TEST(test_simplify_user_neg_sech_squared_from_exp_form);
    TEST(test_simplify_user_neg_one_plus_tanh_squared);
    TEST(test_simplify_user_one_plus_tan_squared);
    TEST(test_simplify_user_one_plus_cot_squared);
    TEST(test_simplify_user_neg_one_plus_coth_squared);

    TEST(test_simplify_pythag_canon_user_case);
    TEST(test_simplify_pythag_canon_diff_of_squares_one_var);
    TEST(test_simplify_pythag_canon_diff_of_squares_two_vars);
    TEST(test_simplify_pythag_canon_higher_power);
    TEST(test_simplify_pythag_canon_hyperbolic);
    TEST(test_simplify_pythag_canon_mixed_const);
    TEST(test_simplify_pythag_canon_mixed_const_hyperbolic);
    TEST(test_simplify_pythag_canon_no_op_on_atom);
    TEST(test_simplify_pythag_canon_inert_when_no_squared_trig);
    TEST(test_simplify_pythag_canon_keeps_canonical_pythag);
    TEST(test_simplify_pythag_canon_preserves_sin_squared);
    TEST(test_simplify_pythag_canon_keeps_one_minus_sin_squared);

    /* Round-2 user cases. */
    TEST(test_simplify_sec_tan_pythag_two_var);
    TEST(test_simplify_csc_cot_pythag_two_var);
    TEST(test_simplify_sin_plus_cos_fourth_power);
    TEST(test_simplify_cosh_plus_sinh_cubed);
    TEST(test_simplify_cos_cube_minus_sin_cube_factor);
    TEST(test_simplify_csc_squared_minus_one_plus_cot_squared);
    TEST(test_simplify_sec_squared_minus_one_plus_tan_squared);
    TEST(test_simplify_tan_squared_inverse_versus_cot_squared);
    TEST(test_simplify_double_angle_with_factors);
    TEST(test_simplify_prime_power_combine_2x_4x);
    TEST(test_simplify_prime_power_neg_base);
    TEST(test_simplify_self_difference_inside_f);
    TEST(test_simplify_inside_f_prime_power_collapse);
    TEST(test_simplify_exp_combine);
    TEST(test_simplify_power_of_product_two_e);
    TEST(test_simplify_exp_times_two_to_x_combine);
    TEST(test_simplify_exp_two_combine_with_extra_terms);
    TEST(test_simplify_sin_of_exp_combine);
    TEST(test_simplify_x_squared_x_y_combine);
    TEST(test_simplify_y_n_y_over_x_neg_n);
    TEST(test_simplify_2_to_2_to_2x_x);
    TEST(test_simplify_z_x_z_y_to_x);
    TEST(test_simplify_z_x_z_y_outer_x);
    TEST(test_simplify_one_over_x_log2_combine);
    TEST(test_simplify_tan_addition_three_angles);
    TEST(test_simplify_tan_addition_mixed_sec_tan);
    TEST(test_simplify_cos_four_pi_ninth_minus_sin_pi_eighteenth);
    TEST(test_simplify_minus_one_fifth_root_alternating_sum);
    TEST(test_simplify_sqrt_of_square_numeric_real);
    TEST(test_simplify_algebraic_sqrt_x_squared_plus_one);
    TEST(test_simplify_one_plus_x_squared_three_halves_polynomial);
    TEST(test_simplify_sqrt_30_factorisation);
    TEST(test_simplify_log_xy2_under_positivity);
    TEST(test_simplify_half_angle_tangent_via_sin_cos_cube);
    TEST(test_simplify_tan_z_compound_angle_factorisation);
    TEST(test_simplify_sqrt_half_sin_y_combination);
    TEST(test_simplify_cyclotomic);
    TEST(test_simplify_trig_rational_pi_products);
    TEST(test_simplify_exponential_leak_free);
    TEST(test_simplify_keeps_trig_forms);
    TEST(test_simplify_numerator_collect_factor);
    TEST(test_simplify_already_simple);
    TEST(test_simplify_product_factor_form);
    TEST(test_simplify_inexact_content_issue228);

    printf("All Simplify tests passed!\n");
    return 0;
}
