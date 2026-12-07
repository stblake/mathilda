/* Unit tests for the sparse FGLM in shape position (G3.7,
 * src/poly/gb_fglm_sparse.c, hooked into gb_flint.c's Lex routes through
 * gf_fglm_mod_drl).
 *
 *   1. The kernel alone: a hand-made multiplication matrix in shape position
 *      gives the expected h and g; one whose minimal polynomial is short
 *      declines.
 *   2. Sparse against dense: on shape-position systems (katsura, eco,
 *      random dense quadrics, a double root) Lex bases mod 65521, mod 2^31 - 19,
 *      mod 7 and over Q (certified and unproven) are IDENTICAL with the path
 *      on and off, and the path really ran (its hit counter moved).
 *   3. Fallbacks: ideals not in shape position (a squared coordinate, two
 *      points with the same last coordinate, cyclic-5, reimer-4) give the
 *      dense basis, and the path declined; a positive-dimensional ideal never
 *      reaches it.
 *   4. Q: the multimodular Lex lift (Method -> "F4", which skips the direct
 *      run; an ideal with solutions at infinity, so the shape route's
 *      certificate (c) declines and gf_modular_lex lifts per-prime images)
 *      gives the same basis on and off.
 *   5. TimeConstrained: aborts at a sweep of limits return $Aborted or the
 *      right basis, and leave nothing behind (the next call is right).
 *   6. Leaks.
 *
 * Run directly: ./groebner_fglm_tests */

#define _POSIX_C_SOURCE 200809L     /* alarm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "gb_flint.h"
#include "gb_fglm_sparse.h"

static char* eval_str(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    char* s = expr_to_string(r);
    expr_free(e);
    expr_free(r);
    return s;
}

static void run(const char* input) { free(eval_str(input)); }

static void check_true(const char* input) {
    char* got = eval_str(input);
    if (strcmp(got, "True") != 0) {
        fprintf(stdout, "FAIL: %s\n  got: %s\n", input, got);
        ASSERT_STR_EQ(got, "True");
    }
    free(got);
}

#ifdef USE_FLINT
/* 1. The kernel: the quotient F_p[w]/(w^3 - 2 w - 5), basis 1, w, w^2, and
 * x = w^2 + 3.  T (multiplication by w): 1 -> w, w -> w^2 (shifts),
 * w^2 -> w^3 = 2 w + 5 (dense).  Expected: w^3 = 5 + 2 w, x = 3 + w^2. */
static void test_kernel(void) {
    nmod_t mod; nmod_init(&mod, 65521);
    slong src[3] = { 1, 2, -1 };
    ulong dense[3] = { 5, 2, 0 };
    GbSparseMul T = { 3, src, dense, 1 };
    slong xs[1] = { -1 };
    ulong xv[3] = { 3, 0, 1 };
    ulong hc[3], gc[3];
    for (ulong seed = 1; seed < 6; seed++) {
        int r = gb_fglm_sparse_shape(&T, 0, 1, xs, xv, mod, seed, hc, gc);
        ASSERT(r == 1);
        ASSERT(hc[0] == 5 && hc[1] == 2 && hc[2] == 0);
        ASSERT(gc[0] == 3 && gc[1] == 0 && gc[2] == 1);
    }
    /* x a standard monomial (index 1, i.e. x = w) */
    xs[0] = 1;
    ASSERT(gb_fglm_sparse_shape(&T, 0, 1, xs, xv, mod, 7, hc, gc) == 1);
    ASSERT(gc[0] == 0 && gc[1] == 1 && gc[2] == 0);
    /* not shape: the quotient F_p[x, w]/(x^2 - 1, w^2 - 1), basis 1, w, x, xw;
     * T: 1 -> w, w -> 1, x -> xw, xw -> x: the minimal polynomial of 1 is
     * w^2 - 1, degree 2 < 4 */
    slong src2[4] = { 1, 0, 3, 2 };
    GbSparseMul T2 = { 4, src2, dense, 0 };
    slong xs2[1] = { 2 };
    ulong hc2[4], gc2[4];
    long d0 = gb_fglm_sparse_declines();
    for (ulong seed = 1; seed < 6; seed++)
        ASSERT(gb_fglm_sparse_shape(&T2, 0, 1, xs2, NULL, mod, seed, hc2, gc2) == 0);
    ASSERT(gb_fglm_sparse_declines() == d0 + 5);
}
#endif

/* The systems: name, polynomials, variables. */
typedef struct { const char* sys; const char* vars; int shape; } Sys;
static const Sys SHAPE[] = {
    /* katsura-5 */
    { "{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4+2 x4 x5-x1,"
      " 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5-x2, 2 x0 x3+2 x1 x2+2 x1 x4+2 x2 x5-x3,"
      " 2 x0 x4+2 x1 x3+x2^2+2 x1 x5-x4, x0+2 x1+2 x2+2 x3+2 x4+2 x5-1}",
      "{x0, x1, x2, x3, x4, x5}", 1 },
    /* eco-6 */
    { "{x1 x6+x1 x2 x6+x2 x3 x6+x3 x4 x6+x4 x5 x6-1, x2 x6+x1 x3 x6+x2 x4 x6+x3 x5 x6-2,"
      " x3 x6+x1 x4 x6+x2 x5 x6-3, x4 x6+x1 x5 x6-4, x5 x6-5, x1+x2+x3+x4+x5+1}",
      "{x1, x2, x3, x4, x5, x6}", 1 },
    /* reimer-4: four Lex elements but NOT shape position (D = 36, the
     * minimal polynomial of x4 has degree 18) */
    { "{2 x1^2-2 x2^2+2 x3^2-2 x4^2-1, 2 x1^3-2 x2^3+2 x3^3-2 x4^3-1,"
      " 2 x1^4-2 x2^4+2 x3^4-2 x4^4-1, 2 x1^5-2 x2^5+2 x3^5-2 x4^5-1}",
      "{x1, x2, x3, x4}", 0 },
    /* dense random quadrics */
    { "{3 x^2-2 x y+5 y^2+z^2-7 x z+4 y z+x-2 y+3 z-11, x^2+4 x y-y^2+2 z^2+x z-3 y z-x+5 y-z+6,"
      " 2 x^2-x y+3 y^2-5 z^2+2 x z+y z+4 x+y-2 z-9}",
      "{x, y, z}", 1 },
    { "{x^2+y^2-5, x y-2}", "{x, y}", 1 },
    /* not shape: x^2 in the Lex basis (two points per value of y) */
    { "{x^2 - y - 1 + (x + y) (y^3 - 2 y + 3), y^3 - 2 y + 3}", "{x, y}", 0 },
    /* not shape: points sharing the last coordinate */
    { "{(x - 1) (x - 2), (y - 3) (y - 4), z - x - y}", "{x, z, y}", 0 },
    /* not shape: cyclic-5 */
    { "{x1+x2+x3+x4+x5, x1 x2+x1 x5+x2 x3+x3 x4+x4 x5, x1 x2 x3+x1 x2 x5+x1 x4 x5+x2 x3 x4+x3 x4 x5,"
      " x1 x2 x3 x4+x1 x2 x3 x5+x1 x2 x4 x5+x1 x3 x4 x5+x2 x3 x4 x5, x1 x2 x3 x4 x5-1}",
      "{x1, x2, x3, x4, x5}", 0 },
    /* shape position with a double root (non-radical): sparse mod p; over
     * Q the shape route needs h squarefree */
    { "{(y - 1)^2 (y + 2), x - y^2 + 3 y - 1}", "{x, y}", 1 },
    { NULL, NULL, 0 }
};

static const char* MODS[] = { "", ", Modulus -> 65521", ", Modulus -> 2147483629", ", Modulus -> 7",
                              ", Method -> {Automatic, \"Certify\" -> False}", NULL };

/* 2 + 3: every system, every modulus: on == off; the path hit (shape, mod a
 * large prime) or declined (not shape). */
static void test_sparse_equals_dense(void) {
    char buf[4096];
    for (int i = 0; SHAPE[i].sys; i++) {
        snprintf(buf, sizeof buf, "sys = %s; vars = %s;", SHAPE[i].sys, SHAPE[i].vars);
        run(buf);
        for (int m = 0; MODS[m]; m++) {
            gb_fglm_sparse_set(0);
            snprintf(buf, sizeof buf, "ref = GroebnerBasis[sys, vars, MonomialOrder -> Lexicographic%s];", MODS[m]);
            run(buf);
            long h0 = gb_fglm_sparse_set(1), d0 = gb_fglm_sparse_declines();
            snprintf(buf, sizeof buf, "GroebnerBasis[sys, vars, MonomialOrder -> Lexicographic%s] === ref", MODS[m]);
            check_true(buf);
            long h1 = gb_fglm_sparse_set(-1), d1 = gb_fglm_sparse_declines();
            int bigp = m == 1 || m == 2;
            if (bigp && SHAPE[i].shape && h1 == h0) {
                printf("FAIL: system %d mod %d: the sparse path did not run\n", i, m);
                ASSERT(h1 > h0);
            }
            if (bigp && !SHAPE[i].shape && (h1 != h0 || d1 == d0)) {
                printf("FAIL: system %d mod %d: not shape, hits %ld -> %ld declines %ld -> %ld\n",
                       i, m, h0, h1, d0, d1);
                ASSERT(h1 == h0 && d1 > d0);
            }
        }
    }
    /* over Q the shape route takes the sparse path (katsura-5) */
    snprintf(buf, sizeof buf, "sys = %s; vars = %s;", SHAPE[0].sys, SHAPE[0].vars);
    run(buf);
    long h0 = gb_fglm_sparse_set(-1);
    run("GroebnerBasis[sys, vars, MonomialOrder -> Lexicographic]");
    ASSERT(gb_fglm_sparse_set(-1) > h0);
}

/* 3: a positive-dimensional ideal never reaches the path. */
static void test_positive_dimensional(void) {
    long h0 = gb_fglm_sparse_set(-1), d0 = gb_fglm_sparse_declines();
    gb_fglm_sparse_set(0);
    run("ref = {GroebnerBasis[{x^2 + y z - 1, x y - z^2 + 2}, {x, y, z}, Modulus -> 65521],"
        " GroebnerBasis[{x^2 + y z - 1, x y - z^2 + 2}, {x, y, z}]};");
    gb_fglm_sparse_set(1);
    check_true("{GroebnerBasis[{x^2 + y z - 1, x y - z^2 + 2}, {x, y, z}, Modulus -> 65521],"
               " GroebnerBasis[{x^2 + y z - 1, x y - z^2 + 2}, {x, y, z}]} === ref");
    gb_fglm_sparse_set(-1);
    ASSERT(gb_fglm_sparse_set(-1) == h0);
    ASSERT(gb_fglm_sparse_declines() == d0);
}

/* 4: the multimodular Lex lift over Q, per-prime images by sparse FGLM. */
static void test_q_lift(void) {
    /* solutions at infinity: the shape route's certificate (c) declines */
    const char* in = "{x y - 1, x + y^2 - 3, x z - y - 2 z^2 + 1}";
    char buf[1024];
    for (int u = 0; u < 2; u++) {
        const char* meth = u ? "{\"F4\", \"Certify\" -> False}" : "\"F4\"";
        gb_fglm_sparse_set(0);
        snprintf(buf, sizeof buf, "ref = GroebnerBasis[%s, {x, y, z}, Method -> %s];", in, meth);
        run(buf);
        long h0 = gb_fglm_sparse_set(1);
        snprintf(buf, sizeof buf, "GroebnerBasis[%s, {x, y, z}, Method -> %s] === ref", in, meth);
        check_true(buf);
        long h1 = gb_fglm_sparse_set(-1);
        ASSERT(h1 > h0);
    }
    /* the same basis as the default route, and the expected shape */
    snprintf(buf, sizeof buf, "GroebnerBasis[%s, {x, y, z}] === ref && Length[ref] == 3", in);
    check_true(buf);
}

/* 5: TimeConstrained at a sweep of limits inside the Lex call. */
static void test_time_constrained(void) {
    run("k7 = {x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2+2 x6^2+2 x7^2-x0,"
        " 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4+2 x4 x5+2 x5 x6+2 x6 x7-x1,"
        " 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5+2 x4 x6+2 x5 x7-x2,"
        " 2 x0 x3+2 x1 x2+2 x1 x4+2 x2 x5+2 x3 x6+2 x4 x7-x3,"
        " 2 x0 x4+2 x1 x3+2 x1 x5+x2^2+2 x2 x6+2 x3 x7-x4,"
        " 2 x0 x5+2 x1 x4+2 x1 x6+2 x2 x3+2 x2 x7-x5,"
        " 2 x0 x6+2 x1 x5+2 x1 x7+2 x2 x4+x3^2-x6,"
        " x0+2 x1+2 x2+2 x3+2 x4+2 x5+2 x6+2 x7-1}; k7v = {x0, x1, x2, x3, x4, x5, x6, x7};");
    run("ref = GroebnerBasis[k7, k7v, Modulus -> 65521];");
    const char* lim[] = { "0.001", "0.003", "0.006", "0.01", "0.015", "0.02", "0.03", "0.05", NULL };
    char buf[512];
    for (int i = 0; lim[i]; i++) {
        snprintf(buf, sizeof buf,
                 "MemberQ[{$Aborted, ref}, TimeConstrained[GroebnerBasis[k7, k7v, Modulus -> 65521], %s]]", lim[i]);
        check_true(buf);
        check_true("GroebnerBasis[k7, k7v, Modulus -> 65521] === ref");
    }
    /* over Q (the shape route's images) */
    check_true("TimeConstrained[GroebnerBasis[k7, k7v], 0.05] === $Aborted");
    check_true("GroebnerBasis[{x^2+y^2-5, x y-2}, {x, y}] === {4 - 5 y^2 + y^4, 2 x - 5 y + y^3}");
}

/* 6: leaks, the path on. */
static void test_leak_free(void) {
    gb_fglm_sparse_set(1);
    run("sys = {x1 x6+x1 x2 x6+x2 x3 x6+x3 x4 x6+x4 x5 x6-1, x2 x6+x1 x3 x6+x2 x4 x6+x3 x5 x6-2,"
        " x3 x6+x1 x4 x6+x2 x5 x6-3, x4 x6+x1 x5 x6-4, x5 x6-5, x1+x2+x3+x4+x5+1};"
        " vars = {x1, x2, x3, x4, x5, x6};");
    assert_eval_leak_free("GroebnerBasis[sys, vars, Modulus -> 65521]");
    assert_eval_leak_free("GroebnerBasis[sys, vars]");
    assert_eval_leak_free("GroebnerBasis[{x^2 - y - 1 + (x + y) (y^3 - 2 y + 3), y^3 - 2 y + 3}, {x, y},"
                          " Modulus -> 65521]");
    gb_fglm_sparse_set(-1);
}

int main(void) {
    symtab_init();
    core_init();
    alarm(900);
    test_mute_messages();
#ifdef USE_FLINT
    TEST(test_kernel);
    TEST(test_sparse_equals_dense);
    TEST(test_positive_dimensional);
    TEST(test_q_lift);
    TEST(test_time_constrained);
    TEST(test_leak_free);
#endif
    printf("All sparse FGLM tests passed!\n");
    return 0;
}
