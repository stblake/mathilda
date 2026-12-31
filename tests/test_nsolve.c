/* Tests for NSolve — numerical solutions of equations and systems.
 *
 * Cover: univariate polynomial equations (real/complex roots, multiplicity,
 * Reals filter, MaxRoots, WorkingPrecision, positional precision, auto
 * variable, inexact coefficients); empty and universal solution sets; linear
 * systems (unique / underdetermined / inconsistent); zero-dimensional
 * polynomial systems via the eigenvalue method and the elimination
 * ("Symbolic") method, with method agreement; VerifySolutions; the Protected
 * attribute and docstring; and memory hygiene.
 *
 * Solutions are verified *inside* the language: univariate roots are pulled
 * out with Part[res, k, 1, 2]; system solutions are substituted back into the
 * residual list and the largest |f_i| is bounded.
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

#include <math.h>
#include <stdbool.h>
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

static bool lang_true(const char* input) {
    char* s = eval_str(input);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) fprintf(stderr, "  expected True: %s  =>  %s\n", input, s);
    free(s);
    return ok;
}

#define ASSERT_TRUE(input) ASSERT_MSG(lang_true(input), "expected True: %s", (input))

/* Largest |f_i| after substituting every solution of `call` into the residual
 * list `resids` is below `tol`. */
static bool system_ok(const char* resids, const char* call, const char* tol) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Total[Map[Function[s, Total[Abs[N[%s /. s]]]], %s]] < %s",
             resids, call, tol);
    bool ok = lang_true(buf);
    if (!ok) fprintf(stderr, "  system_ok FAIL: %s on %s\n", resids, call);
    return ok;
}
#define ASSERT_SYS(resids, call, tol) \
    ASSERT_MSG(system_ok((resids), (call), (tol)), "residual: %s on %s", (resids), (call))

/* ---------------------------------------------------------------------- */

/* A pole both sides share is not a solution (solve_canon_keep_poles). */
static void test_shared_poles_excluded(void) {
    ASSERT_TRUE("NSolve[1/x + x == 1/x, x] === {}");
    ASSERT_TRUE("Length[NSolve[x^2 + 1/(x - 1) == 1 + 1/(x - 1), x]] == 1");
    ASSERT_TRUE("Abs[(x /. First[NSolve[x^2 + 1/(x - 1) == 1 + 1/(x - 1), x]]) + 1] < 10^-12");
    ASSERT_TRUE("Length[NSolve[x^2 + 1/(x - 2) == 1 + 1/(x - 2), x]] == 2");
}

static void test_univariate_real(void) {
    /* x^5 - 2x + 3 == 0 : five roots, one real. */
    ASSERT_TRUE("Length[NSolve[x^5-2x+3==0, x]] == 5");
    ASSERT_TRUE("Length[NSolve[x^5-2x+3==0, x, Reals]] == 1");
    ASSERT_TRUE("N[Abs[Part[NSolve[x^5-2x+3==0,x,Reals],1,1,2] + 1.42361]] < 1e-4");

    /* Bare expression == 0 and a list-of-one variable. */
    ASSERT_TRUE("Length[NSolve[x^3+3x+1==0, {x}]] == 3");

    /* Solutions substitute back to ~0. */
    ASSERT_SYS("{x^5-2x+3}", "NSolve[x^5-2x+3==0, x]", "1e-8");
}

static void test_univariate_multiplicity(void) {
    /* (x^2-1)(x^4-1) : multiplicities -> 6 roots; reals -> 4. */
    ASSERT_TRUE("Length[NSolve[(x^2-1)(x^4-1)==0, x]] == 6");
    ASSERT_TRUE("Length[NSolve[(x^2-1)(x^4-1)==0, x, Reals]] == 4");
    /* (x-1)^2 (x-2)^3 : five solutions repeated by multiplicity. */
    ASSERT_TRUE("Length[NSolve[(x-1)^2 (x-2)^3==0, x]] == 5");
}

static void test_univariate_options(void) {
    /* MaxRoots caps the count. */
    ASSERT_TRUE("Length[NSolve[x^7-2==0, x, MaxRoots->3]] == 3");

    /* WorkingPrecision via option and as a trailing positional argument. */
    ASSERT_TRUE("N[Abs[Part[NSolve[x^2-2==0,x,Reals,WorkingPrecision->30],1,1,2]+Sqrt[2]],40] < 10^-25");
    ASSERT_TRUE("N[Abs[Part[NSolve[x^5-x+2,x,Reals,30],1,1,2]+1.26716830454212431725],40] < 10^-15");

    /* Inexact coefficients. */
    ASSERT_TRUE("Length[NSolve[x^3-1.234x+5.678==0, x]] == 3");
    ASSERT_SYS("{x^3-1.234x+5.678}", "NSolve[x^3-1.234x+5.678==0,x]", "1e-6");

    /* Auto variable: NSolve[expr] collects the variable. */
    ASSERT_TRUE("Length[NSolve[x^2+3x+1==0]] == 2");
}

static void test_degenerate(void) {
    /* Contradiction -> {} ; tautology -> {{}}. */
    ASSERT_TRUE("NSolve[x==1 && x==2, x] === {}");
    ASSERT_TRUE("NSolve[x==x, x] === {{}}");
}

static void test_linear_systems(void) {
    /* Unique solution. */
    ASSERT_TRUE("Length[NSolve[{x+2y+3z==4, 3x+4y+5z==6, 7x+9y+8z==10}, {x,y,z}]] == 1");
    ASSERT_SYS("{x+2y+3z-4, 3x+4y+5z-6, 7x+9y+8z-10}",
               "NSolve[{x+2y+3z==4,3x+4y+5z==6,7x+9y+8z==10},{x,y,z}]", "1e-6");

    /* Inconsistent -> {}. */
    ASSERT_TRUE("NSolve[x+2y+3z==4 && 3x+4y+5z==6 && 6x+7y+8z==0, {x,y,z}] === {}");

    /* Underdetermined: a non-empty (parametric) family via the Solve fallback. */
    ASSERT_TRUE("Length[NSolve[x+2y+3z==4 && 3x+4y+5z==6 && 6x+7y+8z==9, {x,y,z}]] >= 1");
}

static void test_poly_systems(void) {
    /* Six complex solutions; all satisfy both equations. */
    ASSERT_TRUE("Length[NSolve[{x^2+y^2==1, x^3-y^3==2}, {x,y}]] == 6");
    ASSERT_SYS("{x^2+y^2-1, x^3-y^3-2}",
               "NSolve[{x^2+y^2==1, x^3-y^3==2}, {x,y}]", "1e-6");

    /* Mixed-degree square system. */
    ASSERT_SYS("{x^2+y^3-1, 2x+3y-4}",
               "NSolve[{x^2+y^3==1, 2x+3y==4}, {x,y}]", "1e-6");
    /* Reals restricts to the single real solution. */
    ASSERT_TRUE("Length[NSolve[{x^2+y^3==1, 2x+3y==4}, {x,y}, Reals]] == 1");

    /* Arbitrary precision system: residual far below machine epsilon. */
    ASSERT_SYS("{x^2+y^2-1, x^3-y^3-2}",
               "NSolve[{x^2+y^2==1, x^3-y^3==2}, {x,y}, WorkingPrecision->25]", "10^-20");
}

static void test_method_agreement(void) {
    /* Every method returns the same number of solutions, all valid. */
    const char* sys = "{x^2+2y^2==3, x^3-4x y==5}";
    const char* res = "{x^2+2y^2-3, x^3-4x y-5}";
    char buf[1024];

    const char* methods[] = { "", ", Method->\"EndomorphismMatrix\"",
                              ", Method->\"Homotopy\"", ", Method->\"Symbolic\"" };
    for (int i = 0; i < 4; i++) {
        snprintf(buf, sizeof buf, "Length[NSolve[%s, {x,y}%s]] == 6", sys, methods[i]);
        ASSERT_MSG(lang_true(buf), "method count: %s", methods[i]);
        snprintf(buf, sizeof buf, "NSolve[%s, {x,y}%s]", sys, methods[i]);
        ASSERT_SYS(res, buf, "1e-6");
    }
}

static void test_verify_solutions(void) {
    /* VerifySolutions->False still returns the solutions for a clean system. */
    ASSERT_TRUE("Length[NSolve[{x^2+y^2==1, x^3-y^3==2}, {x,y}, VerifySolutions->False]] >= 6");
    ASSERT_TRUE("Length[NSolve[{x^2+y^2==1, x^3-y^3==2}, {x,y}, VerifySolutions->True]] == 6");
}

static void test_transcendental_seed(void) {
    /* E^x - x == 7 has two real roots; Solve cannot reduce it, so the
     * FindRoot grid-seeding fallback supplies them. */
    ASSERT_TRUE("Length[NSolve[E^x-x==7, x, Reals]] == 2");
    ASSERT_SYS("{E^x-x-7}", "NSolve[E^x-x==7, x, Reals]", "1e-6");
}

static void test_radical_verification(void) {
    /* Radical substitution (t = x^(1/6)) introduces extraneous complex roots
     * that do not satisfy the original equation; they must be filtered out, so
     * only the single real root x ~ 1.80863 survives. */
    ASSERT_TRUE("Length[NSolve[Sqrt[x] + 3 x^(1/3) == 5, x]] == 1");
    ASSERT_TRUE("Length[NSolve[Sqrt[x] + 3 x^(1/3) == 5, x, Reals]] == 1");
    ASSERT_TRUE("N[Abs[Part[NSolve[Sqrt[x]+3 x^(1/3)==5,x],1,1,2] - 1.80863]] < 1e-4");
    /* Every returned root genuinely satisfies the original equation. */
    ASSERT_SYS("{Sqrt[x] + 3 x^(1/3) - 5}", "NSolve[Sqrt[x]+3 x^(1/3)==5,x]", "1e-6");
}

static void test_degree_and_lcm_guards(void) {
    /* The degree is bounded by memory, not by a fixed number: a degree whose
     * roots cannot all be held is declined (NSolve::deg) ... */
    ASSERT_TRUE("Head[Quiet[NSolve[x^(10^30)-2 x+3==0, x]]] === NSolve");
    /* ... and any representable degree is solved, sparse-fast, every root a
     * root (the former fixed cap of 10000 refused this one). */
    ASSERT_TRUE("With[{r = NSolve[x^20000-2 x+3==0, x]}, Length[r] == 20000 && "
                "Max[Abs[(x^20000-2 x+3)/(Abs[x]^20000+2 Abs[x]+3) /. r]] < 10^-10]");  /* n eps ~ 4e-12 */
    ASSERT_TRUE("Length[NSolve[x^20000-2 x+3==0, x, MaxRoots->3]] == 3");
    /* Absurd radical denominator (x^(p/67890)): the radical path bails on the
     * LCM cap, so NSolve must not hang (here the grid seeder still finds real
     * roots that all satisfy the equation). */
    ASSERT_TRUE("Head[NSolve[2 x^(123451/67890) - x^2 + 4 Sqrt[x] - 4 x - 9/8 == 0, "
                "x, Reals]] === List");
}

static void test_attributes(void) {
    ASSERT_TRUE("MemberQ[Attributes[NSolve], Protected]");
}

static void test_memory_loop(void) {
    /* Exercise the univariate, system, and elimination paths repeatedly. */
    for (int i = 0; i < 30; i++) {
        free(eval_str("NSolve[x^4-3x+1==0, x]"));
        free(eval_str("NSolve[{x^2+y^2==1, x^3-y^3==2}, {x,y}]"));
        free(eval_str("NSolve[{x^2+2y^2==3, x^3-4x y==5}, {x,y}, Method->\"Symbolic\"]"));
        free(eval_str("NSolve[x==1 && x==2, x]"));
    }
}

/* Every isolated solution of a polynomial system, counted with multiplicity
 * by the quotient-ring dimension.  Katsura-5 has 32 solutions (a known
 * count; among them u0 = 1, u1..u5 = 0, whose coordinates vanish and make
 * a purely relative residual test reject it); the dense bivariate pair of
 * degrees 7 and 8 has the Bezout number 56.  Both lost solutions before:
 * candidates from ill-conditioned eigenvectors were dropped by the residual
 * test instead of being polished by Newton on the original equations. */
static void test_poly_systems_complete(void) {
    const char* katsura =
        "{-1 + u0 + 2*u1 + 2*u2 + 2*u3 + 2*u4 + 2*u5, -u0 + u0^2 + 2*u1^2 + 2*u2^2 + 2*u3^2 + 2*u4^2 + 2*u5^2, "
        "-u1 + 2*u0*u1 + 2*u1*u2 + 2*u2*u3 + 2*u3*u4 + 2*u4*u5, u1^2 - u2 + 2*u0*u2 + 2*u1*u3 + 2*u2*u4 + 2*u3*u5, "
        "2*u1*u2 - u3 + 2*u0*u3 + 2*u1*u4 + 2*u2*u5, u2^2 + 2*u1*u3 - u4 + 2*u0*u4 + 2*u1*u5}";
    char buf[4096];
    snprintf(buf, sizeof buf,
        "Module[{s = NSolve[%s, {u1, u2, u3, u4, u5, u0}]}, Length[s] == 32 && "
        "Max[Abs[%s /. s]] < 10^-10 && "
        "Count[s, r_ /; Abs[(u0 /. r) - 1] < 10^-12 && Max[Abs[{u1, u2, u3, u4, u5} /. r]] < 10^-12] == 1 && "
        "Length[Union[Round[10^8 {u1, u2, u3, u4, u5, u0} /. s]]] == 32]", katsura, katsura);
    ASSERT_TRUE(buf);
    snprintf(buf, sizeof buf,
        "Module[{s = NSolve[%s, {u1, u2, u3, u4, u5, u0}, WorkingPrecision -> 40]}, Length[s] == 32 && "
        "Max[Abs[%s /. s]] < 10^-35]", katsura, katsura);
    ASSERT_TRUE(buf);
    const char* bez =
        "{6 + 8*x - x^2 + 3*x^3 - 8*x^4 + x^5 + 2*x^6 - 3*x^7 - 2*y - 7*x*y - 5*x^2*y - 5*x^3*y - 3*x^4*y + 8*x^5*y - 7*x^6*y - 9*y^2 - 5*x*y^2 - 6*x^2*y^2 + 9*x^3*y^2 + 3*x^4*y^2 - 9*x^5*y^2 + 8*y^3 - 5*x*y^3 - 5*x^2*y^3 + 8*x^3*y^3 - 3*x^4*y^3 - 9*y^4 - 5*x*y^4 - 4*x^2*y^4 - 5*x^3*y^4 - 4*y^5 - 4*x*y^5 - x^2*y^5 + 2*y^6 + 5*x*y^6 - 8*y^7, "
        "-7 - 2*x + 7*x^2 + 8*x^3 - 8*x^4 - 4*x^5 - 7*x^6 - 7*x^7 + 2*x^8 + 5*y - 7*x*y + 3*x^2*y - 3*x^3*y - 8*x^4*y + 8*x^5*y - 4*x^6*y - 6*x^7*y + 6*y^2 - 3*x*y^2 + 8*x^2*y^2 - 5*x^3*y^2 - 8*x^4*y^2 + 2*x^5*y^2 - 9*x^6*y^2 - y^3 + 4*x*y^3 - 4*x^2*y^3 + 2*x^3*y^3 + 9*x^4*y^3 - 8*x^5*y^3 - 3*y^4 - 5*x*y^4 + 2*x^2*y^4 + x^3*y^4 - 2*x^4*y^4 - 9*y^5 + 3*x*y^5 - 4*x^2*y^5 - 9*x^3*y^5 + 4*y^6 - 3*x*y^6 - 5*x^2*y^6 + 7*y^7 + 5*x*y^7 + y^8}";
    snprintf(buf, sizeof buf,
        "Module[{s = NSolve[%s, {x, y}]}, Length[s] == 56 && "
        "Length[Union[Round[10^6 {x, y} /. s]]] == 56 && "
        "Max[Abs[(%s /. s)/(1 + Abs[x /. s]^8 + Abs[y /. s]^8)]] < 10^-10]", bez, bez);
    ASSERT_TRUE(buf);
    /* A double solution: (x - 1)^2 == 0, y == 2 counts twice. */
    ASSERT_TRUE("Length[NSolve[{(x - 1)^2 == 0, y - x == 1}, {x, y}]] == 2");
    /* Cyclic-5: 70 isolated solutions. */
    ASSERT_TRUE("Length[NSolve[{a + b + c + d + e, a b + b c + c d + d e + e a, "
                "a b c + b c d + c d e + d e a + e a b, a b c d + b c d e + c d e a + d e a b + e a b c, "
                "a b c d e - 1}, {a, b, c, d, e}]] == 70");
    /* Machine solutions come from a double-precision Newton polish of the
     * LAPACK eigenvector seeds: each must still be a machine number at full
     * double accuracy, all 70 distinct. */
    const char* cyc5 = "{a + b + c + d + e, a b + b c + c d + d e + e a, "
        "a b c + b c d + c d e + d e a + e a b, a b c d + b c d e + c d e a + d e a b + e a b c, "
        "a b c d e - 1}";
    snprintf(buf, sizeof buf,
        "Module[{s = NSolve[%s, {a, b, c, d, e}]}, Length[s] == 70 && "
        "Length[Union[Round[10^8 {a, b, c, d, e} /. s]]] == 70 && "
        "Max[Abs[%s /. s]] < 10^-13 && "
        "Union[Flatten[Precision /@ ({a, b, c, d, e} /. s)]] === {MachinePrecision}]", cyc5, cyc5);
    ASSERT_TRUE(buf);
    /* Closed form: x^2 + y^2 = 5, x y = 2 at (1, 2), (2, 1), (-1, -2), (-2, -1). */
    ASSERT_TRUE("Module[{s = Sort[{x, y} /. NSolve[{x^2 + y^2 == 5, x y == 2}, {x, y}]]}, "
                "Max[Abs[s - {{-2, -1}, {-1, -2}, {1, 2}, {2, 1}}]] < 10^-14]");
    /* Complex conjugate pairs: x^2 + 1 = 0, y = x + 3 -> x = +-I. */
    ASSERT_TRUE("Module[{s = Sort[{x, y} /. NSolve[{x^2 + 1 == 0, y - x == 3}, {x, y}]]}, "
                "Max[Abs[s - Sort[{{-I, 3 - I}, {I, 3 + I}}]]] < 10^-14]");
}

/* Issue #161: a solver reads an equation between lists as the equations
 * between their elements -- {a, b} == {c, d} is a == c && b == d, recursively,
 * a non-list member broadcast, lists of unequal length False.  Expected values
 * are the reference kernel's answers. */
static void test_list_equations_thread(void) {
    char* s = eval_str("NSolve[{x + y, x - y} == {3, 1}, {x, y}]");
    ASSERT_STR_EQ(s, "{{x -> 2.0, y -> 1.0}}"); free(s);
    s = eval_str("NSolve[{x, y} == {1, 2}, {x, y}, Reals]");
    ASSERT_STR_EQ(s, "{{x -> 1.0, y -> 2.0}}"); free(s);
    s = eval_str("NSolve[{x, y} == {1, 2, 3}, {x, y}]");
    ASSERT_STR_EQ(s, "{}"); free(s);
    s = eval_str("NSolve[{{x, y} == {1, 2}, z == 3}, {x, y, z}]");
    ASSERT_STR_EQ(s, "{{x -> 1.0, y -> 2.0, z -> 3.0}}"); free(s);
}

/* Issue #226: constraints beside the equations -- !=, <, <=, >, >=, chains,
 * Element / NotElement, And / Or / Not / Implies / Xor -- are decided on the
 * solutions of the equations, never dropped.  Expected values are the
 * reference kernel's answers. */
static void test_constraints_issue226(void) {
    char* s = eval_str("NSolve[{x^2 + y^2 == 5, x == y, x > 0}, {x, y}]");
    ASSERT_STR_EQ(s, "{{x -> 1.58114, y -> 1.58114}}"); free(s);
    s = eval_str("NSolve[{x^2 + y^2 == 5, x == y, x > 10}, {x, y}]");
    ASSERT_STR_EQ(s, "{}"); free(s);
    s = eval_str("NSolve[x^2 + y^2 == 5 && x == y && x > 0, {x, y}]");
    ASSERT_STR_EQ(s, "{{x -> 1.58114, y -> 1.58114}}"); free(s);
    s = eval_str("NSolve[{x^2 + y^2 == 5, x == y, x != y}, {x, y}]");
    ASSERT_STR_EQ(s, "{}"); free(s);
    s = eval_str("NSolve[x^2 == 5 && x > 0, x]");
    ASSERT_STR_EQ(s, "{{x -> 2.23607}}"); free(s);

    /* Chains, Inequality, several constraints at once. */
    s = eval_str("NSolve[{x^2 + y^2 == 5, x y == 2, 0 < x < 1.5}, {x, y}]");
    ASSERT_STR_EQ(s, "{{x -> 1.0, y -> 2.0}}"); free(s);
    s = eval_str("NSolve[{x^2 + y^2 == 5, x y == 2, x > 0, y > x}, {x, y}]");
    ASSERT_STR_EQ(s, "{{x -> 1.0, y -> 2.0}}"); free(s);
    s = eval_str("NSolve[{x^2 + y^2 + z^2 == 14, x + y + z == 6, x y z == 6, x < y < z}, {x, y, z}]");
    ASSERT_STR_EQ(s, "{{x -> 1.0, y -> 2.0, z -> 3.0}}"); free(s);
    s = eval_str("NSolve[{x^2 == 4, x > 0, x < 1}, x]");
    ASSERT_STR_EQ(s, "{}"); free(s);

    /* Domains: Element / NotElement; the Reals domain still applies. */
    ASSERT_TRUE("Length[NSolve[{x^5 - 3 x + 1 == 0, Element[x, Reals]}, x]] == 3");
    ASSERT_TRUE("NSolve[{x^4 - 5 x^2 + 4 == 0, Element[x, Integers], x != 1}, x] == {{x -> -2.}, {x -> -1.}, {x -> 2.}}");
    ASSERT_TRUE("NSolve[{x^2 + y^2 == 5, x y == 2, NotElement[x, Integers]}, {x, y}] == {}");
    ASSERT_TRUE("Length[NSolve[{x^2 + y^2 == 5, x y == 2, x > 0}, {x, y}, Reals]] == 2");

    /* Re / Im / Abs make the variable a complex one, not a real one. */
    ASSERT_TRUE("Length[NSolve[{x^4 + 1 == 0, Im[x] > 0}, x]] == 2");
    ASSERT_TRUE("Length[NSolve[{x^4 + 1 == 0, Abs[x - 1] < 1}, x]] == 2");
    ASSERT_TRUE("Length[NSolve[{x^4 + 1 == 0, x > 0}, x]] == 0");

    /* Logical structure: disjunctive normal form, then a union. */
    s = eval_str("NSolve[x^2 == 1 && (x > 0 || x < -5), x]");
    ASSERT_STR_EQ(s, "{{x -> 1.0}}"); free(s);
    s = eval_str("NSolve[{x^2 == 1, x > 0 || x < -5}, x]");
    ASSERT_STR_EQ(s, "{{x -> 1.0}}"); free(s);
    s = eval_str("NSolve[x^2 + y^2 == 5 && x y == 2 && Xor[x > 0, y > 1.5], {x, y}]");
    ASSERT_STR_EQ(s, "{{x -> 2.0, y -> 1.0}}"); free(s);
    ASSERT_TRUE("Length[NSolve[x^2 + y^2 == 5 && x y == 2 && !(x > 0 && y > 0), {x, y}]] == 2");
    ASSERT_TRUE("Length[NSolve[x^2 + y^2 == 5 && x y == 2 && Implies[x > 0, y > 1.5], {x, y}]] == 3");

    /* MaxRoots counts the solutions that satisfy the constraints. */
    ASSERT_TRUE("Length[NSolve[{x^6 == 1, x != 1}, x, MaxRoots -> 2]] == 2");

    /* Tolerance: boundary roots, tiny roots, coincident values. */
    ASSERT_TRUE("NSolve[x^2 == 0 && x >= 0, x] == {{x -> 0.}, {x -> 0.}}");
    ASSERT_TRUE("NSolve[x^2 == 0 && x > 0, x] == {}");
    ASSERT_TRUE("Length[NSolve[x^2 - 10^-20 == 0 && x > 0, x]] == 1");
    ASSERT_TRUE("Length[NSolve[(x - 10^6) (x - 10^-3) == 0 && x > 0, x]] == 2");
    /* A double root from the system engine sits on its boundary. */
    ASSERT_TRUE("Length[NSolve[{(x - 1)^2 == 0, y == x^2, x >= 1, y >= 1}, {x, y}]] == 2");
    ASSERT_TRUE("Length[NSolve[x^2 + 10^-20 == 0 && Element[x, Reals], x]] == 0");

    /* A pole of a constraint at a solution: the point fails, no message. */
    s = eval_str("Check[NSolve[x (x - 1) == 0 && 1/x > 0, x], fired]");
    ASSERT_STR_EQ(s, "{{x -> 1.0}}"); free(s);

    /* Arbitrary working precision decides at that precision. */
    ASSERT_TRUE("Module[{s = NSolve[{x^2 + y^2 == 5, x == y, x > 0}, {x, y}, WorkingPrecision -> 30]}, "
                "Length[s] == 1 && Abs[(x /. s[[1]]) - Sqrt[5/2]] < 10^-25]");

    /* Transcendental equation: the seeded roots are filtered. */
    ASSERT_TRUE("Module[{s = x /. NSolve[Sin[x] == 0 && 0 < x < 10, x]}, "
                "Length[s] == 3 && Max[Abs[Sort[s] - {Pi, 2 Pi, 3 Pi}]] < 10^-8]");

    /* A constraint that cannot be decided is never dropped: unevaluated. */
    s = eval_str("Quiet[NSolve[{x^2 == 1, x > a}, x]]");
    ASSERT_STR_EQ(s, "NSolve[{x^2 == 1, x > a}, x]"); free(s);
    s = eval_str("Quiet[NSolve[{x^2 == 1, f[x] > 0}, x]]");
    ASSERT_STR_EQ(s, "NSolve[{x^2 == 1, f[x] > 0}, x]"); free(s);
    s = eval_str("Check[NSolve[{x^2 == 1, x > a}, x], fired]");
    ASSERT_STR_EQ(s, "fired"); free(s);
    /* Constraints without an equation: not isolated points. */
    s = eval_str("Quiet[NSolve[x^2 + y^2 < 1, {x, y}]]");
    ASSERT_STR_EQ(s, "NSolve[x^2 + y^2 < 1, {x, y}]"); free(s);

    /* Every returned solution satisfies equations and constraints. */
    ASSERT_SYS("{x^2 + y^2 - 5, x y - 2}", "NSolve[{x^2 + y^2 == 5, x y == 2, x >= 1, y <= 2}, {x, y}]", "1e-10");
}

/* Multiple solutions of zero-dimensional polynomial systems: each m-fold
 * solution comes back m times, every coordinate within 1e-12 of the exact
 * value (machine precision) or 1e-25 (WorkingPrecision -> 30), with no
 * imaginary part on a real one -- by accuracy, never by printed digits, so
 * the check holds whatever LAPACK scatters a cluster.  Near-multiple but
 * distinct solutions (1e-6, 1e-10 apart) stay distinct.  The truths are
 * exact, from factored constructions.  mrCheck[s, vars, points, mults, tol]
 * assigns each returned solution to its nearest true point. */
static const char* MR_CHECK =
    "mrCheck[s_, vs_, pts_, ms_, tol_] := ListQ[s] && Length[s] == Total[ms] && "
    "Module[{P = vs /. s, T = N[pts, 40], idx}, "
    "idx = Map[Function[p, First[Ordering[Map[Function[t, Max[Abs[p - t]]], T], 1]]], P]; "
    "Max[MapThread[Function[{p, i}, Max[Abs[p - T[[i]]]]], {P, idx}]] < tol && "
    "Map[Function[i, Count[idx, i]], Range[Length[T]]] == ms && "
    "And @@ MapThread[Function[{p, i}, If[FreeQ[T[[i]], Complex], FreeQ[p, Complex], True]], {P, idx}]]";

static const struct { const char *label, *eqs, *vars, *pts, *mults; } MR_CORPUS[] = {
    { "m2 lin", "{(x-1)^2==0, y==x^2}", "{x,y}",
      "{{1,1}}", "{2}" },
    { "m3 lin", "{(x-1)^3==0, y==x^2}", "{x,y}",
      "{{1,1}}", "{3}" },
    { "m4 lin", "{(x-1)^4==0, y==x+1}", "{x,y}",
      "{{1,2}}", "{4}" },
    { "m5 lin", "{(x-1)^5==0, y==2x}", "{x,y}",
      "{{1,2}}", "{5}" },
    { "m2m3", "{(x-1)^2 (x-2)^3==0, y==x^3-x}", "{x,y}",
      "{{1,0}, {2,6}}", "{2, 3}" },
    { "m2+s", "{(x-1)^2 (x-3)==0, y==x^2}", "{x,y}",
      "{{1,1}, {3,9}}", "{2, 1}" },
    { "m3+s neg", "{(x+2)^3 (x-1)==0, y==x-1}", "{x,y}",
      "{{-2,-3}, {1,0}}", "{3, 1}" },
    { "m2m2 rat", "{(x-1/2)^2 (x+3/2)^2==0, y==x^2+1}", "{x,y}",
      "{{1/2,5/4}, {-3/2,13/4}}", "{2, 2}" },
    { "m2+irr", "{(x^2-2)(x-1)^2==0, y==x}", "{x,y}",
      "{{1,1}, {Sqrt[2],Sqrt[2]}, {-Sqrt[2],-Sqrt[2]}}", "{2, 1, 1}" },
    { "m3+cpx", "{(x-1)^3 (x^2+1)==0, y==x^2}", "{x,y}",
      "{{1,1}, {I,-1}, {-I,-1}}", "{3, 1, 1}" },
    { "cpx m2", "{(x^2+1)^2==0, y==x}", "{x,y}",
      "{{I,I}, {-I,-I}}", "{2, 2}" },
    { "cpx m3 w", "{(x^2+x+1)^3==0, y==x^2}", "{x,y}",
      "{{Exp[2 Pi I/3],Exp[2 Pi I/3]^2}, {Conjugate[Exp[2 Pi I/3]],Conjugate[Exp[2 Pi I/3]]^2}}", "{3, 3}" },
    { "cpx m2+s", "{(x^2+4)^2 (x-1)==0, y==1}", "{x,y}",
      "{{2I,1}, {-2I,1}, {1,1}}", "{2, 2, 1}" },
    { "cpx m3 cube", "{(x^2+1)^3==0, y==x^3}", "{x,y}",
      "{{I,-I}, {-I,I}}", "{3, 3}" },
    { "x2 y2", "{x^2==0, y^2==0}", "{x,y}",
      "{{0,0}}", "{4}" },
    { "x2-y y2", "{x^2-y==0, y^2==0}", "{x,y}",
      "{{0,0}}", "{4}" },
    { "tangent circ-line", "{x^2+y^2-2==0, x+y-2==0}", "{x,y}",
      "{{1,1}}", "{2}" },
    { "tangent parab", "{y==x^2, y==2x-1}", "{x,y}",
      "{{1,1}}", "{2}" },
    { "cubic tangent", "{y==x^3, y==3x-2}", "{x,y}",
      "{{1,1}, {-2,-8}}", "{2, 1}" },
    { "two circles", "{x^2+y^2==1, (x-2)^2+y^2==1}", "{x,y}",
      "{{1,0}}", "{2}" },
    { "cusp line", "{x^2-y^3==0, x-y==0}", "{x,y}",
      "{{0,0}, {1,1}}", "{2, 1}" },
    { "cusp parab", "{x^2-y^3==0, y==x^2}", "{x,y}",
      "{{0,0}, {1,1}, {-1,1}, {I,-1}, {-I,-1}}", "{2, 1, 1, 1, 1}" },
    { "x3 line", "{x^3==0, y-x==0}", "{x,y}",
      "{{0,0}}", "{3}" },
    { "(x-1)^2 (y+1)^3", "{(x-1)^2==0, (y+1)^3==0}", "{x,y}",
      "{{1,-1}}", "{6}" },
    { "(x-1)^2 (y-x)^2", "{(x-1)^2==0, (y-x)^2==0}", "{x,y}",
      "{{1,1}}", "{4}" },
    { "third", "{(x-1/3)^2==0, y==3x}", "{x,y}",
      "{{1/3,1}}", "{2}" },
    { "half m5", "{(2x-1)^5==0, y==x^2}", "{x,y}",
      "{{1/2,1/4}}", "{5}" },
    { "sqrt2 m2", "{(x^2-2)^2==0, y==x}", "{x,y}",
      "{{Sqrt[2],Sqrt[2]}, {-Sqrt[2],-Sqrt[2]}}", "{2, 2}" },
    { "phi m3", "{(x^2-x-1)^3==0, y==x^2}", "{x,y}",
      "{{GoldenRatio,GoldenRatio^2}, {1-GoldenRatio,(1-GoldenRatio)^2}}", "{3, 3}" },
    { "m2 y2", "{(x-1)^2 (x+1)^2==0, y^2==x+3}", "{x,y}",
      "{{1,2}, {1,-2}, {-1,Sqrt[2]}, {-1,-Sqrt[2]}}", "{2, 2, 2, 2}" },
    { "scale 10", "{(x-10)^3==0, y==x/10}", "{x,y}",
      "{{10,1}}", "{3}" },
    { "3v m2", "{(x-1)^2==0, y==x+1, z==x y}", "{x,y,z}",
      "{{1,2,2}}", "{2}" },
    { "3v x2y2z2", "{x^2==0, y^2==0, z^2==0}", "{x,y,z}",
      "{{0,0,0}}", "{8}" },
    { "3v m6", "{(x-1)^3==0, (y-2)^2==0, z==x+y}", "{x,y,z}",
      "{{1,2,3}}", "{6}" },
    { "3v sym", "{x+y+z==3, x y+y z+z x==3, x y z==1}", "{x,y,z}",
      "{{1,1,1}}", "{6}" },
    { "3v m2+s", "{(x-1)(x-2)^2==0, y==x^2, z==y-x}", "{x,y,z}",
      "{{1,1,0}, {2,4,2}}", "{1, 2}" },
    { "4v m2", "{(x-1)^2==0, y==x, z==y^2, w4==z+x}", "{x,y,z,w4}",
      "{{1,1,1,2}}", "{2}" },
    { "4v pm", "{x^2==0, y==1, z^2==1, w4==x+z}", "{x,y,z,w4}",
      "{{0,1,1,1}, {0,1,-1,-1}}", "{2, 2}" },
    { "4v cpx m2", "{(x^2+1)^2==0, y==x+1, z==y x, w4==z-1}", "{x,y,z,w4}",
      "{{I,1+I,-1+I,-2+I}, {-I,1-I,-1-I,-2-I}}", "{2, 2}" },
    { "bd x>=1", "{(x-1)^2==0, y==x^2, x>=1, y>=1}", "{x,y}",
      "{{1,1}}", "{2}" },
    { "bd m3 x>=1", "{(x-1)^3 (x-3)==0, y==x, x>=1}", "{x,y}",
      "{{1,1}, {3,3}}", "{3, 1}" },
    { "bd m2 x>=2", "{(x-2)^2 (x+1)==0, y==x^2, x>=2}", "{x,y}",
      "{{2,4}}", "{2}" },
    { "bd m2 x<=0", "{x^2 (x-1)==0, y==x, x<=0}", "{x,y}",
      "{{0,0}}", "{2}" },
    { "near 1e-6", "{(x-1)(x-1-10^-6)==0, y==x}", "{x,y}",
      "{{1,1}, {1+10^-6,1+10^-6}}", "{1, 1}" },
    { "near 1e-10", "{(x-1)(x-1-10^-10)==0, y==x}", "{x,y}",
      "{{1,1}, {1+10^-10,1+10^-10}}", "{1, 1}" },
    { "m2 + near 1e-6", "{(x-1)^2 (x-1-10^-6)==0, y==x}", "{x,y}",
      "{{1,1}, {1+10^-6,1+10^-6}}", "{2, 1}" },
    { "near tangent", "{y==x^2, y==2x-1+10^-12}", "{x,y}",
      "{{1+10^-6,1+2 10^-6+10^-12}, {1-10^-6,1-2 10^-6+10^-12}}", "{1, 1}" },
    { "near m3 1e-6", "{(x-2)^2 (x-2-10^-6)(x-2+10^-6)==0, y==1}", "{x,y}",
      "{{2,1}, {2+10^-6,1}, {2-10^-6,1}}", "{2, 1, 1}" },
};

static void test_multiple_solutions(void) {
    char* s = eval_str(MR_CHECK); free(s);
    char buf[2048];
    for (size_t k = 0; k < sizeof MR_CORPUS / sizeof MR_CORPUS[0]; k++) {
        snprintf(buf, sizeof buf, "mrCheck[NSolve[%s, %s], %s, %s, %s, 10^-12]",
                 MR_CORPUS[k].eqs, MR_CORPUS[k].vars, MR_CORPUS[k].vars,
                 MR_CORPUS[k].pts, MR_CORPUS[k].mults);
        ASSERT_MSG(lang_true(buf), "machine: %s", MR_CORPUS[k].label);
        snprintf(buf, sizeof buf,
                 "mrCheck[NSolve[%s, %s, WorkingPrecision -> 30], %s, %s, %s, 10^-25]",
                 MR_CORPUS[k].eqs, MR_CORPUS[k].vars, MR_CORPUS[k].vars,
                 MR_CORPUS[k].pts, MR_CORPUS[k].mults);
        ASSERT_MSG(lang_true(buf), "WorkingPrecision 30: %s", MR_CORPUS[k].label);
    }
    /* The reports that motivated it: real, repeated, exact to the last bits. */
    ASSERT_TRUE("Module[{s = NSolve[{(x - 1)^2 == 0, y == x^2, x >= 1, y >= 1}, {x, y}]}, "
                "Length[s] == 2 && FreeQ[s, Complex] && Max[Abs[({x, y} /. s) - 1]] < 10^-14]");
    ASSERT_TRUE("Module[{s = NSolve[{(x - 1)^3 == 0, y == x^2}, {x, y}]}, "
                "Length[s] == 3 && FreeQ[s, Complex] && Max[Abs[({x, y} /. s) - 1]] < 10^-14]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_univariate_real);
    TEST(test_shared_poles_excluded);
    TEST(test_univariate_multiplicity);
    TEST(test_univariate_options);
    TEST(test_degenerate);
    TEST(test_linear_systems);
    TEST(test_poly_systems);
    TEST(test_method_agreement);
    TEST(test_verify_solutions);
    TEST(test_radical_verification);
    TEST(test_degree_and_lcm_guards);
    TEST(test_poly_systems_complete);
    TEST(test_transcendental_seed);
    TEST(test_attributes);
    TEST(test_memory_loop);
    TEST(test_list_equations_thread);
    TEST(test_constraints_issue226);
    TEST(test_multiple_solutions);

    printf("All nsolve_tests passed.\n");
    return 0;
}
