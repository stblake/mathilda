/*
 * test_trig_multiangle.c -- the multiple-angle canonical form of circular and
 * hyperbolic functions (src/simp/simp_trig_multiangle.c, issue #274) and the
 * structure-theorem argument lattice it rests on (rt_lattice_build,
 * src/calculus/risch_tower.c).
 *
 * The lattice gives, over the arguments' variables, generators g_j that are
 * Q-linearly independent modulo constants with every argument an integer
 * combination of them plus a constant; over those generators the Pythagorean
 * relations reduce every kernel polynomial to a canonical form, so a 0 is a
 * proof.  Covered: the lattice itself (one and several variables, constants,
 * independence), the primitive's verdicts (zeros, genuine non-zeros, declines,
 * 0/0), Simplify on the issue's 6x6 determinant and its hyperbolic and cosine
 * twins (with a time bound), the exponent-normal-form pass whose quadratic
 * scan the issue exposed, a timeout, and leaks.
 */

#include "test_utils.h"
#include "symtab.h"
#include "core.h"
#include "parse.h"
#include "eval.h"
#include "simp_trig_multiangle.h"
#include "calculus/risch_tower.h"
#include <time.h>

static double seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}

static Expr* ev(const char* src) {
    Expr* p = parse_expression(src);
    Expr* e = evaluate(p);
    expr_free(p);
    return e;
}

/* The primitive's verdict: 0 (proven zero), 1 (a form returned), -1 (NULL). */
static int tma(const char* src, bool want_form) {
    Expr* e = ev(src);
    Expr* r = simp_trig_multiangle(e, want_form);
    expr_free(e);
    if (!r) return -1;
    int v = (r->type == EXPR_INTEGER && r->data.integer == 0) ? 0 : 1;
    expr_free(r);
    return v;
}

/* ---- the structure-theorem lattice ---- */

/* Build the lattice of the List `ps` over the List `vs`; r, or -1 on failure.
 * coords[i*8 + j] receives n_ij, cz[i] whether c_i == 0. */
static int lattice(const char* ps, const char* vs, int64_t* coords, bool* cz, Expr*** gens_out) {
    Expr* P = ev(ps);
    Expr* V = ev(vs);
    size_t s = P->data.function.arg_count;
    RtLattice L;
    int r = -1;
    if (rt_lattice_build(P->data.function.args, s, V, &L)) {
        r = (int)L.r;
        for (size_t i = 0; i < s; i++) {
            ASSERT(L.coord[i] != NULL);
            for (size_t j = 0; j < L.r; j++) coords[i * 8 + j] = L.coord[i][j];
            cz[i] = L.cnst[i]->type == EXPR_INTEGER && L.cnst[i]->data.integer == 0;
        }
        if (gens_out) {
            *gens_out = malloc((L.r ? L.r : 1) * sizeof(Expr*));
            for (size_t j = 0; j < L.r; j++) (*gens_out)[j] = expr_copy(L.gen[j]);
        }
        rt_lattice_free(&L, s);
    }
    expr_free(P); expr_free(V);
    return r;
}

static void test_lattice_one_variable(void) {
    int64_t c[64]; bool z[8]; Expr** g = NULL;
    /* 2 t, 3 t, 5 t: one generator t (up to sign), coordinates the multiples */
    ASSERT(lattice("{2 t, 3 t, 5 t}", "{t}", c, z, &g) == 1);
    ASSERT(g[0]->type == EXPR_SYMBOL || g[0]->type == EXPR_FUNCTION);
    int64_t sg = c[0] / 2;
    ASSERT(sg == 1 || sg == -1);
    ASSERT(c[0] == 2 * sg && c[8] == 3 * sg && c[16] == 5 * sg);
    ASSERT(z[0] && z[1] && z[2]);
    expr_free(g[0]); free(g);
    /* x and x^2 are independent */
    ASSERT(lattice("{x, x^2}", "{x}", c, z, NULL) == 2);
    /* t/2 beside t: the generator is t/2, t = 2 (t/2) */
    ASSERT(lattice("{t/2, t}", "{t}", c, z, &g) == 1);
    ASSERT(llabs((long long)c[0]) == 1 && llabs((long long)c[8]) == 2);
    expr_free(g[0]); free(g);
}

static void test_lattice_constants(void) {
    int64_t c[64]; bool z[8];
    /* x + Pi/3 and x differ by the constant Pi/3: one generator (either of
     * them), the other argument carrying the constant */
    ASSERT(lattice("{x + Pi/3, x}", "{x}", c, z, NULL) == 1);
    ASSERT(z[0] != z[1]);
    /* a constant argument: zero row, c = the argument */
    ASSERT(lattice("{x, 7}", "{x}", c, z, NULL) == 1);
    ASSERT(c[8] == 0 && !z[1]);
}

static void test_lattice_several_variables(void) {
    int64_t c[64]; bool z[8];
    /* x + y, x, y: rank 2 (the gradient span, not a per-variable one) */
    ASSERT(lattice("{x + y, x, y}", "{x, y}", c, z, NULL) == 2);
    /* t[1], 2 t[1], t[2], 3 t[2]: rank 2 over indexed variables */
    ASSERT(lattice("{t[1], 2 t[1], t[2], 3 t[2]}", "{t[1], t[2]}", c, z, NULL) == 2);
    /* a x and 2 a x share a generator; x does not */
    ASSERT(lattice("{a x, 2 a x, x}", "{a, x}", c, z, NULL) == 2);
}

/* ---- the primitive ---- */

static void test_zero_identities(void) {
    ASSERT(tma("Sin[2 x] - 2 Sin[x] Cos[x]", false) == 0);
    ASSERT(tma("16 Sin[u]^5 - 10 Sin[u] + 5 Sin[3 u] - Sin[5 u]", false) == 0);
    ASSERT(tma("Sin[x + y] - Sin[x] Cos[y] - Cos[x] Sin[y]", false) == 0);
    ASSERT(tma("Sin[x + Pi/3] - Sin[x]/2 - Sqrt[3] Cos[x]/2", false) == 0);
    ASSERT(tma("Sin[x + 1] - Sin[x] Cos[1] - Cos[x] Sin[1]", false) == 0);
    ASSERT(tma("Tan[2 x] - 2 Tan[x]/(1 - Tan[x]^2)", false) == 0);
    ASSERT(tma("Sec[x]^2 - Tan[x]^2 - 1", false) == 0);
    ASSERT(tma("Sin[x/2]^2 - (1 - Cos[x])/2", false) == 0);
    ASSERT(tma("Cos[3 a x] - 4 Cos[a x]^3 + 3 Cos[a x]", false) == 0);
    ASSERT(tma("Cosh[2 x] - Cosh[x]^2 - Sinh[x]^2", false) == 0);
    ASSERT(tma("Tanh[x + y] - (Tanh[x] + Tanh[y])/(1 + Tanh[x] Tanh[y])", false) == 0);
    /* exponential kernels beside circular and hyperbolic ones */
    ASSERT(tma("E^(I x) - Cos[x] - I Sin[x]", false) == 0);
    ASSERT(tma("E^(2 x) - (Cosh[x] + Sinh[x])^2", false) == 0);
    /* opaque coefficients and generators ride along */
    ASSERT(tma("f[y] (Sin[2 x] - 2 Sin[x] Cos[x]) + Log[z] (Cos[x]^2 + Sin[x]^2 - 1)", false) == 0);
}

static void test_genuine_nonzero(void) {
    /* never a false 0 */
    ASSERT(tma("Sin[3 x] - 3 Sin[x]", false) == -1);
    ASSERT(tma("Sin[x]^2 + Cos[x]^2 - 2", false) == -1);
    ASSERT(tma("Sin[Sqrt[2] x] - Sin[x]", false) == -1);
    ASSERT(tma("Sin[x y] - Sin[x] Sin[y]", false) == -1);
    ASSERT(tma("Sinh[x] - Sin[x]", false) == -1);
    ASSERT(tma("Sin[x] + Sin[2 x]", true) == -1);     /* the form is not smaller */
}

static void test_declines(void) {
    ASSERT(tma("x^2 + 1", false) == -1);               /* no kernel */
    ASSERT(tma("Sin[1]^2 + Cos[1]^2 - 1", false) == -1); /* constants only */
    ASSERT(tma("Sin[x] - 0.5", false) == -1);          /* inexact */
    ASSERT(tma("Sin[Cos[x]] + Cos[x]", false) == -1);  /* nested: opaque, no false 0 */
}

/* a smaller canonical form is returned on request: 8 products collapse */
static void test_form(void) {
    Expr* e = ev("Expand[(Sin[x]^2 + Cos[x]^2) (Sin[y]^2 + Cos[y]^2) (Sin[z] + Cos[z])^2]");
    Expr* r = simp_trig_multiangle(e, true);
    ASSERT(r != NULL);
    Expr* d = ev("1 + Sin[2 z]");
    ASSERT(expr_eq(r, d));
    expr_free(d); expr_free(r); expr_free(e);
}

/* ---- Simplify ---- */

static void test_issue_274(void) {
    double t0 = seconds();
    assert_eval_eq("Simplify[Det[Table[{Sin[t[i]], Sin[2 t[i]], Sin[3 t[i]], Sin[4 t[i]], "
                   "Sin[5 t[i]], Sin[t[i]]^5}, {i, 6}]]]", "0", 0);
    double dt = seconds() - t0;
    printf("  issue 274 determinant: %.3f s\n", dt);
    ASSERT(dt < 5.0);      /* ran past 60 s before; ~0.04 s now */
    assert_eval_eq("Simplify[Det[Table[{Sinh[t[i]], Sinh[2 t[i]], Sinh[3 t[i]], Sinh[4 t[i]], "
                   "Sinh[5 t[i]], Sinh[t[i]]^5}, {i, 6}]]]", "0", 0);
    assert_eval_eq("Simplify[Det[Table[{1, Cos[t[i]], Cos[2 t[i]], Cos[t[i]]^2}, {i, 4}]]]", "0", 0);
    assert_eval_eq("Simplify[Det[Table[{Sin[t[i]], Cos[t[i]], Sin[t[i] + Pi/5]}, {i, 3}]]]", "0", 0);
}

static void test_simplify_unchanged_small(void) {
    /* small inputs keep the bottom-up search's forms */
    assert_eval_eq("Simplify[Cos[x]^4 - Sin[x]^4]", "Cos[2 x]", 0);
    assert_eval_eq("Simplify[Sin[x] + Sin[2 x]]", "Sin[x] + Sin[2 x]", 0);
    assert_eval_eq("Simplify[Sin[2 x] - 2 Sin[x] Cos[x] + y]", "y", 0);
}

/* The exponent / argument normal form: twins in one place take the factored
 * form (the pass rewritten from an O(n^2) scan). */
static void test_exponent_normal_form(void) {
    assert_eval_eq("Simplify[a^(3 (-1 + e)) - a^(-3 + 3 e)]", "0", 0);
    assert_eval_eq("Simplify[g[2 (1 + e)] - g[2 + 2 e]]", "0", 0);
    assert_eval_eq("Simplify[la^(2 + 2 (-1 + e))]", "la^(2 e)", 0);
}

static void test_timeout_and_leaks(void) {
    assert_eval_eq("TimeConstrained[Simplify[Det[Table[{Sin[t[i]], Sin[2 t[i]], Sin[3 t[i]], "
                   "Sin[4 t[i]], Sin[5 t[i]], Sin[t[i]]^5}, {i, 6}]]], 0.001, tout]", "tout", 0);
    assert_eval_eq("1 + 1", "2", 0);
    assert_eval_leak_free("Simplify[Sin[x + y] - Sin[x] Cos[y] - Cos[x] Sin[y] + Tan[2 x] - 2 Tan[x]/(1 - Tan[x]^2)]");
    assert_eval_leak_free("Simplify[E^(I x) - Cos[x] - I Sin[x] + Sin[x + Pi/3]]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_lattice_one_variable);
    TEST(test_lattice_constants);
    TEST(test_lattice_several_variables);
    TEST(test_zero_identities);
    TEST(test_genuine_nonzero);
    TEST(test_declines);
    TEST(test_form);
    TEST(test_issue_274);
    TEST(test_simplify_unchanged_small);
    TEST(test_exponent_normal_form);
    TEST(test_timeout_and_leaks);

    printf("All trig_multiangle tests passed!\n");
    return 0;
}
