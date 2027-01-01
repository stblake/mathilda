/* Unit tests for the GroebnerBasis engines, method by method: Automatic, "F4",
 * "F5", "Buchberger", "GroebnerWalk" (src/poly/gb_f4.c, gb_f5.c, gb_flint.c,
 * groebner.c, groebnerwalk.c), and Eliminate's Method option.
 *
 * Every case is checked three independent ways:
 *   1. the basis equals the "Buchberger" basis (the reduced basis is unique,
 *      so this is ideal equality with an independent engine);
 *   2. the S-pair criterion: every S-polynomial of the basis reduces to 0 by
 *      the basis under PolynomialReduce (polynomialreduce.c, not the engines'
 *      own normal form) -- it IS a Groebner basis;
 *   3. membership: every input reduces to 0 by the basis -- the ideal it
 *      generates contains the inputs.
 * over a table of systems (the benchmark families at small sizes and the
 * edge cases: zero ideal, unit ideal, principal ideals, non-regular
 * sequences, positive-dimensional ideals), three monomial orders and three
 * coefficient fields (Q, GF(32003), GF(7)).  The F5 engine is also driven
 * directly (gb_f5_nmod_stats): its signature statistics -- no reduction to
 * zero on a regular sequence -- and its agreement with F4.
 *
 * Run directly: ./groebner_methods_tests */

#define _POSIX_C_SOURCE 200809L     /* setenv: the F5 kill switches */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "gb_f4.h"
#include "gb_f5.h"
#include "gb_flint.h"         /* the lift's trace hooks */
#include <flint/ulong_extras.h>
#include "gb_dense.h"
#include "gb_f4_internal.h"   /* G3.3: the matrix kernel, driven directly */
#include "gb_mons.h"          /* G3.1: the packed monomial table */
#include "mp_parallel.h"

static char* eval_str(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    char* s = expr_to_string(r);
    expr_free(e);
    expr_free(r);
    return s;
}

static void check_true(const char* input) {
    char* got = eval_str(input);
    if (strcmp(got, "True") != 0) {
        fprintf(stdout, "FAIL: %s\n  got: %s\n", input, got);
        ASSERT_STR_EQ(got, "True");
    }
    free(got);
}

static void check_eq(const char* input, const char* expected) {
    char* got = eval_str(input);
    if (strcmp(got, expected) != 0) {
        fprintf(stdout, "FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        ASSERT_STR_EQ(got, expected);
    }
    free(got);
}

/* The checker, in Mathilda code.  gbOK[sys, vars, order, method, opts]:
 * True when all three checks hold. */
static void define_checker(void) {
    const char* defs[] = {
        "gbLT[f_, v_, o_] := First[MonomialList[f, v, o]]",
        "gbMono[t_, v_] := t / (t /. Thread[v -> 1])",
        "gbS[f_, g_, v_, o_] := Module[{a = gbLT[f, v, o], b = gbLT[g, v, o], l},"
        "  l = PolynomialLCM[gbMono[a, v], gbMono[b, v]]; Expand[l / a f - l / b g]]",
        "gbRed0[p_, G_, v_, o_, opts___] := Last[PolynomialReduce[p, G, v, MonomialOrder -> o, opts]] === 0",
        "gbIsGB[G_, v_, o_, opts___] := G === {} || And @@ Flatten[Table["
        "  gbRed0[gbS[G[[i]], G[[j]], v, o], G, v, o, opts], {i, Length[G]}, {j, i + 1, Length[G]}]]",
        "gbMember[sys_, G_, v_, o_, opts___] := And @@ (If[G === {}, Expand[#] === 0,"
        "  gbRed0[#, G, v, o, opts]] & /@ sys)",
        /* every order, every field: PolynomialReduce divides in DegLex over
         * GF(p) too since v0.6970 (it used Lex, so DegLex mod p was checked
         * by equality alone -- and GroebnerBasis computed Lex there as well) */
        "gbOK[sys_, v_, o_, m_, opts___] := Module[{G, R},"
        "  G = Quiet[GroebnerBasis[sys, v, MonomialOrder -> o, Method -> m, opts]];"
        "  R = GroebnerBasis[sys, v, MonomialOrder -> o, Method -> \"Buchberger\", opts];"
        "  ListQ[G] && G === R && gbIsGB[G, v, o, opts] && gbMember[sys, G, v, o, opts]]",
        NULL
    };
    for (int i = 0; defs[i]; i++) {
        char* s = eval_str(defs[i]);
        free(s);
    }
}

/* The systems: small benchmark families and edge cases. */
typedef struct { const char* name; const char* sys; const char* vars; } Sys;
static const Sys SYSTEMS[] = {
    { "cyclic4", "{a + b + c + d, a b + b c + c d + d a, a b c + b c d + c d a + d a b, a b c d - 1}",
      "{a, b, c, d}" },
    { "cyclic5", "{a+b+c+d+e, a b+b c+c d+d e+e a, a b c+b c d+c d e+d e a+e a b,"
                 " a b c d+b c d e+c d e a+d e a b+e a b c, a b c d e - 1}", "{a, b, c, d, e}" },
    { "katsura3", "{x0^2 + 2 x1^2 + 2 x2^2 + 2 x3^2 - x0, 2 x0 x1 + 2 x1 x2 + 2 x2 x3 - x1,"
                  " 2 x0 x2 + x1^2 + 2 x1 x3 - x2, x0 + 2 x1 + 2 x2 + 2 x3 - 1}", "{x0, x1, x2, x3}" },
    { "katsura4", "{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4-x1,"
                  " 2 x0 x2+x1^2+2 x1 x3+2 x2 x4-x2, 2 x0 x3+2 x1 x2+2 x1 x4-x3,"
                  " x0+2 x1+2 x2+2 x3+2 x4-1}", "{x0, x1, x2, x3, x4}" },
    { "eco5", "{x1 x2 x5 + x2 x3 x5 + x3 x4 x5 + x1 x5 - 1, x1 x3 x5 + x2 x4 x5 + x2 x5 - 2,"
              " x1 x4 x5 + x3 x5 - 3, x4 x5 - 4, x1 + x2 + x3 + x4 + 1}", "{x1, x2, x3, x4, x5}" },
    { "noon3", "{10 x1 x2^2 + 10 x1 x3^2 - 11 x1 + 10, 10 x2 x1^2 + 10 x2 x3^2 - 11 x2 + 10,"
               " 10 x3 x1^2 + 10 x3 x2^2 - 11 x3 + 10}", "{x1, x2, x3}" },
    { "reimer3", "{2 x1^2 - 2 x2^2 + 2 x3^2 - 1, 2 x1^3 - 2 x2^3 + 2 x3^3 - 1,"
                 " 2 x1^4 - 2 x2^4 + 2 x3^4 - 1}", "{x1, x2, x3}" },
    { "zero", "{0, 0}", "{x, y}" },
    { "unit", "{x + 1, x, y^2}", "{x, y}" },
    { "principal", "{x^2 y - 3 x + 1}", "{x, y}" },
    { "nonregular", "{x y, x z, y z}", "{x, y, z}" },
    { "nonregular2", "{x^2 y - y, x y^2 - x, x^3 - x}", "{x, y}" },
    { "twisted", "{y - x^2, z - x^3}", "{x, y, z}" },
    { "posdim", "{x^2 - y z, x y - z^2, y^2 - x z}", "{x, y, z}" },
    { "linear", "{x + y + z - 1, x - y + 2 z, 2 x + y - z - 3}", "{x, y, z}" },
    { "redundant", "{x^2 - 1, x^2 - 1, (x^2 - 1) (y + 1), x^3 - x}", "{x, y}" },
    { "univariate", "{x^6 - 1, x^4 - 1}", "{x}" },
    { "highdeg", "{x^5 - y^3, y^5 - x^3, x y - 1}", "{x, y}" },
    { "circle", "{x^2 + y^2 - 1, (x - 1)^2 + y^2 - 1}", "{x, y}" },
    { "rational", "{x^2/3 - 2 y/5 + 1/11, x y - 9/2}", "{x, y}" },
};
#define NSYS ((int)(sizeof SYSTEMS / sizeof SYSTEMS[0]))

static const char* ORDERS[] = { "DegreeReverseLexicographic", "Lexicographic", "DegreeLexicographic" };
static const char* FIELDS[] = { "", ", Modulus -> 32003", ", Modulus -> 7" };

/* One method over the whole table: returns the number of cases. */
static int run_method(const char* method) {
    int cases = 0;
    char buf[2048];
    for (int s = 0; s < NSYS; s++)
        for (int o = 0; o < 3; o++)
            for (int f = 0; f < 3; f++) {
                /* Lex over Q on the five-variable families is the slow corner
                 * of this table: covered for cyclic4/katsura3/noon3 */
                if (o == 1 && f == 0 && (!strcmp(SYSTEMS[s].name, "cyclic5") ||
                    !strcmp(SYSTEMS[s].name, "katsura4") || !strcmp(SYSTEMS[s].name, "eco5")))
                    continue;
                snprintf(buf, sizeof buf, "gbOK[%s, %s, %s, %s%s]", SYSTEMS[s].sys,
                         SYSTEMS[s].vars, ORDERS[o], method, FIELDS[f]);
                check_true(buf);
                cases++;
            }
    return cases;
}

static void test_method_automatic(void) { int n = run_method("Automatic"); printf("  Automatic: %d cases\n", n); ASSERT(n >= 30); }
static void test_method_f4(void) { int n = run_method("\"F4\""); printf("  F4: %d cases\n", n); ASSERT(n >= 30); }
static void test_method_f5(void) { int n = run_method("\"F5\""); printf("  F5: %d cases\n", n); ASSERT(n >= 30); }
static void test_method_buchberger(void) { int n = run_method("\"Buchberger\""); printf("  Buchberger: %d cases\n", n); ASSERT(n >= 30); }
static void test_method_walk(void) { int n = run_method("\"GroebnerWalk\""); printf("  GroebnerWalk: %d cases\n", n); ASSERT(n >= 30); }

/* Exact answers on the edge cases, for every method. */
static void test_edge_cases_exact(void) {
    const char* methods[] = { "Automatic", "\"F4\"", "\"F5\"", "\"Buchberger\"", "\"GroebnerWalk\"" };
    char buf[512];
    for (int m = 0; m < 5; m++) {
        snprintf(buf, sizeof buf, "GroebnerBasis[{0}, {x, y}, Method -> %s]", methods[m]);
        check_eq(buf, "{}");
        snprintf(buf, sizeof buf, "GroebnerBasis[{x y - 1, x}, {x, y}, Method -> %s]", methods[m]);
        check_eq(buf, "{1}");
        snprintf(buf, sizeof buf, "GroebnerBasis[{x y - 1, x}, {x, y}, Method -> %s, Modulus -> 5]", methods[m]);
        check_eq(buf, "{1}");
        snprintf(buf, sizeof buf, "GroebnerBasis[{2 x y - 4}, {x, y}, Method -> %s]", methods[m]);
        check_eq(buf, "{-2 + x y}");
        snprintf(buf, sizeof buf, "GroebnerBasis[{x^2 - y, x y - 1}, {x, y}, Method -> %s]", methods[m]);
        check_eq(buf, "{-1 + y^3, x - y^2}");
        snprintf(buf, sizeof buf, "GroebnerBasis[{x^2 - y, x y - 1}, {x, y}, Method -> %s, Modulus -> 7]", methods[m]);
        check_eq(buf, "{6 + y^3, x + 6 y^2}");
    }
}

/* The methods agree on the larger benchmark members over GF(p) (DRL), where
 * F4 and F5 do real work. */
static void test_methods_agree_families(void) {
    const char* defs[] = {
        "katsura[n_] := Module[{u, x = Table[Symbol[\"kx\" <> ToString[i]], {i, 0, n}]},"
        " u[l_] := If[Abs[l] <= n, x[[Abs[l] + 1]], 0];"
        " {Append[Table[Sum[u[l] u[m - l], {l, -n, n}] - u[m], {m, 0, n - 1}],"
        "  u[0] + 2 Sum[u[l], {l, 1, n}] - 1], x}]",
        "cyclic[n_] := Module[{x = Table[Symbol[\"cx\" <> ToString[i]], {i, n}]},"
        " {Append[Table[Sum[Product[x[[Mod[i + j, n] + 1]], {j, 0, k - 1}], {i, 0, n - 1}], {k, n - 1}],"
        "  Times @@ x - 1], x}]",
        "noon[n_] := Module[{x = Table[Symbol[\"nx\" <> ToString[i]], {i, n}]},"
        " {Table[10 x[[i]] Sum[If[j == i, 0, x[[j]]^2], {j, n}] - 11 x[[i]] + 10, {i, n}], x}]",
        "reimer[n_] := Module[{x = Table[Symbol[\"rx\" <> ToString[i]], {i, n}]},"
        " {Table[2 Sum[(-1)^(j + 1) x[[j]]^k, {j, n}] - 1, {k, 2, n + 1}], x}]",
        "agree[{s_, v_}] := Module[{g = Table[GroebnerBasis[s, v, MonomialOrder -> DegreeReverseLexicographic,"
        " Method -> m, Modulus -> 2147483629], {m, {\"F4\", \"F5\", \"Buchberger\", Automatic}}]},"
        " g[[1]] === g[[2]] === g[[3]] === g[[4]]]",
        NULL
    };
    for (int i = 0; defs[i]; i++) { char* s = eval_str(defs[i]); free(s); }
    check_true("And @@ (agree[katsura[#]] & /@ {5, 6})");
    check_true("And @@ (agree[cyclic[#]] & /@ {5, 6})");
    /* reimer: the matrix F5's redone batches (degree drops), and the hybrid's
     * hand-over to F4 */
    check_true("And @@ (agree[reimer[#]] & /@ {3, 4, 5})");
    /* noon-5 mod p: F5 discarded singular elements and lost 7 of the 72
     * reduced-basis elements (the add rewrite order needs them as rewriters);
     * noon-4 and noon-6 are its soundness siblings */
    check_true("And @@ (agree[noon[#]] & /@ {4, 5, 6})");
    check_eq("Length[GroebnerBasis[First[noon[5]], Last[noon[5]], MonomialOrder -> "
             "DegreeReverseLexicographic, Method -> \"F5\", Modulus -> 2147483629]]", "72");
}

/* F5 driven directly: no reduction reaches zero on a regular sequence
 * (katsura-n is one), and the basis is F4's. */
static int f5_vs_f4(const char* const* polys, int n, const char** vnames, int nv, ulong p,
                    ordering_t ord, GbF5Stats* st) {
    nmod_mpoly_ctx_t ctx; nmod_mpoly_ctx_init(ctx, nv, ord, p);
    nmod_mpoly_struct* F = flint_malloc((size_t)n * sizeof(nmod_mpoly_struct));
    for (int i = 0; i < n; i++) {
        nmod_mpoly_init(F + i, ctx);
        ASSERT(nmod_mpoly_set_str_pretty(F + i, polys[i], vnames, ctx) == 0);
    }
    nmod_mpoly_struct *G5 = NULL, *G4 = NULL; slong n5 = 0, n4 = 0; int e5 = 0, e4 = 0;
    ASSERT(gb_f5_nmod_stats(F, n, ctx, &G5, &n5, &e5, st));
    ASSERT(gb_f4_nmod(F, n, ctx, &G4, &n4, &e4));
    int same = n5 == n4;
    for (slong i = 0; i < n5 && same; i++) same = nmod_mpoly_equal(G5 + i, G4 + i, ctx);
    for (slong i = 0; i < n5; i++) nmod_mpoly_clear(G5 + i, ctx);
    for (slong i = 0; i < n4; i++) nmod_mpoly_clear(G4 + i, ctx);
    flint_free(G5); flint_free(G4);
    for (int i = 0; i < n; i++) nmod_mpoly_clear(F + i, ctx);
    flint_free(F);
    nmod_mpoly_ctx_clear(ctx);
    return same;
}

static void test_f5_regular_sequence_no_zero_reduction(void) {
    const char* v4[] = { "x0", "x1", "x2", "x3", "x4" };
    const char* k4[] = {
        "x0^2+2*x1^2+2*x2^2+2*x3^2+2*x4^2-x0", "2*x0*x1+2*x1*x2+2*x2*x3+2*x3*x4-x1",
        "2*x0*x2+x1^2+2*x1*x3+2*x2*x4-x2", "2*x0*x3+2*x1*x2+2*x1*x4-x3", "x0+2*x1+2*x2+2*x3+2*x4-1" };
    GbF5Stats st;
    ASSERT(f5_vs_f4(k4, 5, v4, 5, 32003, ORD_DEGREVLEX, &st));
    printf("  katsura4 mod 32003: pairs %ld syzygy %ld rewritten %ld zero %ld elements %ld\n",
           (long)st.pairs, (long)st.syzygy, (long)st.rewritten, (long)st.zero, (long)st.elements);
    ASSERT(st.zero == 0);
    ASSERT(st.syzygy + st.rewritten > 0);
    ASSERT(f5_vs_f4(k4, 5, v4, 5, 2147483629UL, ORD_DEGREVLEX, &st));
    ASSERT(st.zero == 0);
    ASSERT(f5_vs_f4(k4, 5, v4, 5, 32003, ORD_DEGLEX, &st));
    ASSERT(f5_vs_f4(k4, 5, v4, 5, 32003, ORD_LEX, &st));
    /* a generic dense regular sequence: three quadrics in three variables */
    const char* v3[] = { "x", "y", "z" };
    const char* q3[] = { "3*x^2+5*x*y-7*z^2+x-2", "x*y-4*y*z+6*x^2+3*z-1", "2*z^2-x*z+9*y^2-5*y+4" };
    ASSERT(f5_vs_f4(q3, 3, v3, 3, 32003, ORD_DEGREVLEX, &st));
    ASSERT(st.zero == 0);
}

static void test_f5_edge_inputs(void) {
    const char* v[] = { "x", "y", "z" };
    GbF5Stats st;
    /* duplicates and zero: a duplicate is a syzygy (reduces to zero) */
    const char* d[] = { "x^2-y", "0", "x^2-y", "x*y-1" };
    ASSERT(f5_vs_f4(d, 4, v, 3, 101, ORD_DEGREVLEX, &st));
    ASSERT(st.zero >= 1);
    /* the unit ideal */
    const char* u[] = { "x*y-1", "x" };
    ASSERT(f5_vs_f4(u, 2, v, 3, 101, ORD_DEGREVLEX, &st));
    /* non-regular: the monomial ideal of the coordinate axes */
    const char* m[] = { "x*y", "x*z", "y*z" };
    ASSERT(f5_vs_f4(m, 3, v, 3, 101, ORD_LEX, &st));
    /* a small prime, where coefficients wrap */
    const char* w[] = { "x^3+2*y^2-z", "y^3-x*z+1", "z^2+x*y-3" };
    ASSERT(f5_vs_f4(w, 3, v, 3, 2, ORD_DEGREVLEX, &st));
    ASSERT(f5_vs_f4(w, 3, v, 3, 3, ORD_LEX, &st));
}

/* An independent certificate, in FLINT's own arithmetic: every S-polynomial
 * of G and every input reduces to zero under nmod_mpoly_divrem_ideal. */
static int flint_is_gb_of(const nmod_mpoly_struct* G, slong ng, const nmod_mpoly_struct* F, slong n,
                          const nmod_mpoly_ctx_t ctx) {
    slong nv = ctx->minfo->nvars;
    int ok = 1;
    nmod_mpoly_t s, t, m, r;
    nmod_mpoly_init(s, ctx); nmod_mpoly_init(t, ctx); nmod_mpoly_init(m, ctx); nmod_mpoly_init(r, ctx);
    nmod_mpoly_struct* Q = flint_malloc((size_t)(ng ? ng : 1) * sizeof(nmod_mpoly_struct));
    nmod_mpoly_struct** Qp = flint_malloc((size_t)(ng ? ng : 1) * sizeof(nmod_mpoly_struct*));
    const nmod_mpoly_struct** Gp = flint_malloc((size_t)(ng ? ng : 1) * sizeof(nmod_mpoly_struct*));
    for (slong i = 0; i < ng; i++) { nmod_mpoly_init(Q + i, ctx); Qp[i] = Q + i; Gp[i] = G + i; }
    ulong *ea = flint_malloc((size_t)nv * sizeof(ulong)), *eb = flint_malloc((size_t)nv * sizeof(ulong)),
          *el = flint_malloc((size_t)nv * sizeof(ulong)), *eu = flint_malloc((size_t)nv * sizeof(ulong));
    for (slong i = 0; i < ng && ok; i++)
        for (slong j = i + 1; j < ng && ok; j++) {
            nmod_mpoly_get_term_exp_ui(ea, G + i, 0, ctx);
            nmod_mpoly_get_term_exp_ui(eb, G + j, 0, ctx);
            for (slong v = 0; v < nv; v++) el[v] = ea[v] > eb[v] ? ea[v] : eb[v];
            for (slong v = 0; v < nv; v++) eu[v] = el[v] - ea[v];
            nmod_mpoly_zero(m, ctx);
            nmod_mpoly_push_term_ui_ui(m, n_invmod(G[i].coeffs[0], ctx->mod.n), eu, ctx);
            nmod_mpoly_mul(s, m, G + i, ctx);
            for (slong v = 0; v < nv; v++) eu[v] = el[v] - eb[v];
            nmod_mpoly_zero(m, ctx);
            nmod_mpoly_push_term_ui_ui(m, n_invmod(G[j].coeffs[0], ctx->mod.n), eu, ctx);
            nmod_mpoly_mul(t, m, G + j, ctx);
            nmod_mpoly_sub(s, s, t, ctx);
            nmod_mpoly_divrem_ideal(Qp, r, s, (nmod_mpoly_struct* const*)Gp, ng, ctx);
            ok = nmod_mpoly_is_zero(r, ctx);
        }
    for (slong k = 0; k < n && ok; k++) {
        if (ng == 0) { ok = nmod_mpoly_is_zero(F + k, ctx); continue; }
        nmod_mpoly_divrem_ideal(Qp, r, F + k, (nmod_mpoly_struct* const*)Gp, ng, ctx);
        ok = nmod_mpoly_is_zero(r, ctx);
    }
    for (slong i = 0; i < ng; i++) nmod_mpoly_clear(Q + i, ctx);
    flint_free(Q); flint_free(Qp); flint_free(Gp);
    flint_free(ea); flint_free(eb); flint_free(el); flint_free(eu);
    nmod_mpoly_clear(s, ctx); nmod_mpoly_clear(t, ctx); nmod_mpoly_clear(m, ctx); nmod_mpoly_clear(r, ctx);
    return ok;
}

/* F4 at primes of two words (p >= 2^32: 128-bit lazy sums, full-word
 * coefficients; p >= 2^63: no laziness left) and at small ones (one-word
 * accumulator, 32-bit rows), checked two independent ways: the FLINT
 * certificate (G is a Groebner basis and contains the inputs), and equality
 * with the polynomial-at-a-time F5 (MATHILDA_GB_F5_SEQ), whose arithmetic is
 * nmod_mul -- not the matrix kernel -- so G is not a basis of a larger ideal.
 * The certificate alone missed exactly that: past 2^63 the kernel's lazy
 * sums overflowed and F4 returned a 5-element "basis" of katsura-4. */
static int f4_certified(const char* const* polys, int n, const char** vnames, int nv, ulong p,
                        ordering_t ord) {
    nmod_mpoly_ctx_t ctx; nmod_mpoly_ctx_init(ctx, nv, ord, p);
    nmod_mpoly_struct* F = flint_malloc((size_t)n * sizeof(nmod_mpoly_struct));
    for (int i = 0; i < n; i++) {
        nmod_mpoly_init(F + i, ctx);
        ASSERT(nmod_mpoly_set_str_pretty(F + i, polys[i], vnames, ctx) == 0);
    }
    nmod_mpoly_struct* G = NULL; slong ng = 0; int e = 0;
    ASSERT(gb_f4_nmod(F, n, ctx, &G, &ng, &e));
    int ok = flint_is_gb_of(G, ng, F, n, ctx);
    nmod_mpoly_struct* H = NULL; slong nh = 0;
    setenv("MATHILDA_GB_F5_SEQ", "1", 1);
    ASSERT(gb_f5_nmod_stats(F, n, ctx, &H, &nh, &e, NULL));
    unsetenv("MATHILDA_GB_F5_SEQ");
    ok = ok && nh == ng;
    for (slong i = 0; i < ng && ok; i++) ok = nmod_mpoly_equal(G + i, H + i, ctx);
    for (slong i = 0; i < ng; i++) nmod_mpoly_clear(G + i, ctx);
    for (slong i = 0; i < nh; i++) nmod_mpoly_clear(H + i, ctx);
    flint_free(G); flint_free(H);
    for (int i = 0; i < n; i++) nmod_mpoly_clear(F + i, ctx);
    flint_free(F);
    nmod_mpoly_ctx_clear(ctx);
    return ok;
}

static void test_f4_word_sizes(void) {
    const char* v5[] = { "x0", "x1", "x2", "x3", "x4" };
    const char* k4[] = {
        "x0^2+2*x1^2+2*x2^2+2*x3^2+2*x4^2-x0", "2*x0*x1+2*x1*x2+2*x2*x3+2*x3*x4-x1",
        "2*x0*x2+x1^2+2*x1*x3+2*x2*x4-x2", "2*x0*x3+2*x1*x2+2*x1*x4-x3", "x0+2*x1+2*x2+2*x3+2*x4-1" };
    const char* c5[] = { "x0+x1+x2+x3+x4", "x0*x1+x1*x2+x2*x3+x3*x4+x4*x0",
        "x0*x1*x2+x1*x2*x3+x2*x3*x4+x3*x4*x0+x4*x0*x1",
        "x0*x1*x2*x3+x1*x2*x3*x4+x2*x3*x4*x0+x3*x4*x0*x1+x4*x0*x1*x2", "x0*x1*x2*x3*x4-1" };
    const ulong primes[] = { 2, 7, 32003, 2147483629UL, 4294967291UL, UWORD(4294967311),
                             UWORD(2305843009213693951), UWORD(9223372036854775783),
                             UWORD(18446744073709551557) };
    const ordering_t ords[] = { ORD_DEGREVLEX, ORD_DEGLEX, ORD_LEX };
    for (int k = 0; k < 9; k++)
        for (int o = 0; o < 3; o++) {
            ASSERT(f4_certified(k4, 5, v5, 5, primes[k], ords[o]));
            if (ords[o] != ORD_LEX) ASSERT(f4_certified(c5, 5, v5, 5, primes[k], ords[o]));
        }
}

/* G3.1: the packed monomial table (gb_mons.h).  Exponents live in 8-bit
 * lanes with a total-degree lane; a monomial that would not fit widens the
 * table in place to 16-bit, then 64-bit lanes.  The widening must be
 * invisible: the same ids, order, divisibility and products as a table that
 * started wide.  Two tables are fed the same random stream -- one starting
 * in 8-bit lanes, one in 64-bit lanes (the pre-G3.1 layout) -- and compared
 * at every step, for each order and for 1..70 variables (one word, several
 * words, past 64 variables where the mask shares bits). */
static ulong g31_rand(ulong* z) {
    *z = *z * UWORD(6364136223846793005) + UWORD(1442695040888963407);
    return *z >> 33;
}

/* A random exponent vector: mostly small exponents (the masks' thresholds
 * 1..16 and the 8-bit lane's 127 are exercised), with the largest exponent
 * of the stream rising in stages to force the widenings. */
static void g31_vec(ulong* z, ulong* e, slong nv, ulong cap) {
    for (slong v = 0; v < nv; v++) {
        ulong r = g31_rand(z) % 16;
        e[v] = r < 6 ? 0 : r < 12 ? g31_rand(z) % 5 : r < 14 ? g31_rand(z) % 20 : g31_rand(z) % (cap + 1);
    }
}

/* The reference: divisibility and the order on plain vectors. */
static int g31_divides_ref(const ulong* a, const ulong* b, slong nv) {
    for (slong v = 0; v < nv; v++) if (a[v] > b[v]) return 0;
    return 1;
}
static int g31_cmp_ref(const ulong* a, const ulong* b, slong nv, int ord) {     /* < 0: a larger */
    if (ord != ORD_LEX) {
        ulong da = 0, db = 0;
        for (slong v = 0; v < nv; v++) { da += a[v]; db += b[v]; }
        if (da != db) return da > db ? -1 : 1;
    }
    if (ord == ORD_DEGREVLEX) {
        for (slong v = nv - 1; v >= 0; v--) if (a[v] != b[v]) return a[v] < b[v] ? -1 : 1;
        return 0;
    }
    for (slong v = 0; v < nv; v++) if (a[v] != b[v]) return a[v] > b[v] ? -1 : 1;
    return 0;
}
static int g31_sgn(int c) { return (c > 0) - (c < 0); }

static void test_packed_monomials_widen(void) {
    const ordering_t ords[] = { ORD_LEX, ORD_DEGLEX, ORD_DEGREVLEX };
    const slong nvs[] = { 1, 2, 7, 8, 12, 15, 20, 70 };
    /* the largest exponent per stage: 8-bit lanes, then past 127 (16-bit),
     * then past 32767 (64-bit) */
    const ulong caps[] = { 9, 100, 300, 40000 };
    int saved = gbm_start_fmt;
    for (int o = 0; o < 3; o++)
        for (int iv = 0; iv < 8; iv++) {
            slong nv = nvs[iv];
            GbMons A, B;
            gbm_start_fmt = GBM_FMT_8;  gbm_init(&A, nv, (int)ords[o]);
            gbm_start_fmt = GBM_FMT_64; gbm_init(&B, nv, (int)ords[o]);
            ASSERT(A.fmt == GBM_FMT_8 && A.lb == 8 && B.fmt == GBM_FMT_64);
            ulong* e = flint_malloc((size_t)nv * sizeof(ulong));
            ulong* f = flint_malloc((size_t)nv * sizeof(ulong));
            ulong* ea = flint_malloc((size_t)nv * sizeof(ulong));
            ulong* eb = flint_malloc((size_t)nv * sizeof(ulong));
            ulong z = (ulong)(17 + 31 * o + 101 * iv);
            int seen16 = 0;
            for (int st = 0; st < 4; st++) {
                for (int it = 0; it < 400; it++) {
                    /* interning an exponent vector */
                    g31_vec(&z, e, nv, caps[st]);
                    slong ia = gbm_id(&A, e), ib = gbm_id(&B, e);
                    ASSERT(ia == ib);
                    gbm_exp(&A, ia, ea);
                    ASSERT(memcmp(ea, e, (size_t)nv * sizeof(ulong)) == 0);
                    ASSERT(A.deg[ia] == B.deg[ib] && A.hash[ia] == B.hash[ib] && A.mask[ia] == B.mask[ib]);
                    /* products, quotients and packed vectors of two random ids */
                    slong a = (slong)(g31_rand(&z) % (ulong)A.n), b = (slong)(g31_rand(&z) % (ulong)A.n);
                    slong pa = gbm_mul(&A, a, b), pb = gbm_mul(&B, a, b);
                    ASSERT(pa == pb);
                    gbm_exp(&A, a, ea); gbm_exp(&A, b, eb);
                    for (slong v = 0; v < nv; v++) f[v] = ea[v] + eb[v];
                    ASSERT(gbm_id(&B, f) == pb);
                    ASSERT(gbm_divides(&A, a, pa) && gbm_divides(&A, b, pa));
                    ASSERT(gbm_div(&A, pa, b) == a && gbm_div(&B, pb, a) == b);
                    /* a vector packed before a widening is used after it */
                    GbmVec V, W;
                    gbm_vec_init(&A, &V); gbm_vec_init(&B, &W);
                    gbm_vec_quo(&A, &V, pa, a); gbm_vec_quo(&B, &W, pb, a);
                    g31_vec(&z, f, nv, caps[st]);
                    ASSERT(gbm_id(&A, f) == gbm_id(&B, f));     /* may widen A */
                    ASSERT(gbm_mul_vec(&A, a, &V) == gbm_mul_vec(&B, a, &W));
                    ASSERT(gbm_vec_id(&A, &V) == b);
                    gbm_vec_clear(&V); gbm_vec_clear(&W);
                    /* the order and divisibility against the reference */
                    for (int r = 0; r < 4; r++) {
                        slong x = (slong)(g31_rand(&z) % (ulong)A.n), y = (slong)(g31_rand(&z) % (ulong)A.n);
                        gbm_exp(&A, x, ea); gbm_exp(&A, y, eb);
                        int c = g31_sgn(g31_cmp_ref(ea, eb, nv, (int)ords[o]));
                        ASSERT(g31_sgn(gbm_cmp(&A, x, y)) == c && g31_sgn(gbm_cmp(&B, x, y)) == c);
                        int d = g31_divides_ref(ea, eb, nv);
                        ASSERT(gbm_divides(&A, x, y) == d && gbm_divides(&B, x, y) == d);
                        if (A.mask[x] & ~A.mask[y]) ASSERT(!d);    /* the mask is a necessary condition */
                        int cop = 1;
                        for (slong v = 0; v < nv; v++) if (ea[v] && eb[v]) cop = 0;
                        ASSERT(gbm_coprime(&A, x, y) == cop);
                    }
                }
                if (A.fmt == GBM_FMT_16) seen16 = 1;
                /* the format follows the largest degree seen */
                ulong dm = 0;
                for (slong k = 0; k < A.n; k++) if (A.deg[k] > dm) dm = A.deg[k];
                ASSERT(A.fmt == gbm_fmt_for(dm) || A.fmt > gbm_fmt_for(dm));
                ASSERT(dm <= A.dmax);
            }
            /* every stage widened at most once more: 8 -> 16 -> 64 */
            ASSERT(A.fmt == GBM_FMT_64 && A.widened >= 1 && A.widened <= 2 && B.widened == 0);
            ASSERT(seen16 || A.widened == 1);
            ASSERT(A.n == B.n);
            for (slong k = 0; k < A.n; k++) {
                gbm_exp(&A, k, ea); gbm_exp(&B, k, eb);
                ASSERT(memcmp(ea, eb, (size_t)nv * sizeof(ulong)) == 0);
            }
            flint_free(e); flint_free(f); flint_free(ea); flint_free(eb);
            gbm_clear(&A); gbm_clear(&B);
        }
    gbm_start_fmt = saved;
}

/* The lane-wise divisibility test at the edges of the 8- and 16-bit lanes:
 * every lane at 0, 1, max - 1 and max (127, 32767), where a borrow from one
 * lane into the next would show. */
static void test_packed_divisibility_mask(void) {
    const ordering_t ords[] = { ORD_LEX, ORD_DEGLEX, ORD_DEGREVLEX };
    int saved = gbm_start_fmt;
    for (int fmt = GBM_FMT_8; fmt <= GBM_FMT_64; fmt++)
        for (int o = 0; o < 3; o++) {
            slong nv = 3;
            ulong top = fmt == GBM_FMT_8 ? 127 : fmt == GBM_FMT_16 ? 32767 : UWORD(1) << 40;
            ulong vals[5];
            vals[0] = 0; vals[1] = 1; vals[2] = top / 3 - 2; vals[3] = top / 3 - 1; vals[4] = top / 3;
            gbm_start_fmt = fmt;
            GbMons M; gbm_init(&M, nv, (int)ords[o]);
            ulong e[3];
            for (int i = 0; i < 125; i++) {
                e[0] = vals[i % 5]; e[1] = vals[(i / 5) % 5]; e[2] = vals[i / 25];
                gbm_id(&M, e);
            }
            /* lanes at the format's maximum, the degree too */
            for (int v = 0; v < 3; v++) {
                e[0] = e[1] = e[2] = 0; e[v] = top;
                gbm_id(&M, e);
                e[v] = top - 1;
                gbm_id(&M, e);
            }
            ASSERT(M.fmt == fmt);                   /* nothing here needed a wider lane */
            ulong ea[3], eb[3];
            for (slong a = 0; a < M.n; a++)
                for (slong b = 0; b < M.n; b++) {
                    gbm_exp(&M, a, ea); gbm_exp(&M, b, eb);
                    ASSERT(gbm_divides(&M, a, b) == g31_divides_ref(ea, eb, nv));
                    ASSERT(g31_sgn(gbm_cmp(&M, a, b)) == g31_sgn(g31_cmp_ref(ea, eb, nv, (int)ords[o])));
                }
            /* one past the lane's maximum degree: the table widens */
            if (fmt != GBM_FMT_64) {
                e[0] = top; e[1] = 1; e[2] = 0;
                slong k = gbm_id(&M, e);
                ASSERT(M.fmt == fmt + 1 && M.widened == 1 && M.deg[k] == top + 1);
                gbm_exp(&M, k, ea);
                ASSERT(ea[0] == top && ea[1] == 1 && ea[2] == 0);
            }
            gbm_clear(&M);
        }
    gbm_start_fmt = saved;
}

/* End to end: GroebnerBasis of systems whose exponents or degrees pass the
 * 8-bit lane (127) and the 16-bit lane (32767), so the table widens during
 * the run -- one input past the lane at the start, or products and lcms
 * crossing it mid-run.  The answer must be the same string as with tables
 * that start in 64-bit lanes and never widen, for every engine, order and
 * field; and the methods must agree with Buchberger. */
static void test_packed_monomials_restart(void) {
    const char* sys[] = {
        "{x^100 y - z^2, y^30 - x, z^3 - 1}",           /* products cross 127 (8 -> 16) */
        "{x^130 - y, y^2 - z, z^2 - x}",                /* an input past 127 */
        "{x^70 y^70 - 1, x^3 - y^2}",                   /* an input of degree 140 */
        "{x^40000 - y, y^2 - 1}",                       /* an input past 32767 */
        "{x^20000 y^13000 - 1, y^3 - x}",               /* degree 33000: 8 -> 64 */
        "{x^90 - y, y^20 - x z, z^2 - 1}",              /* reductions cross 127 */
        "{a^64 b^64 - c, b^2 - a, c^2 - 1}",            /* degree 128 at the start */
    };
    const char* vars[] = { "{x, y, z}", "{x, y, z}", "{x, y}", "{x, y}", "{x, y}", "{x, y, z}", "{a, b, c}" };
    const char* ords[] = { "DegreeReverseLexicographic", "DegreeLexicographic", "Lexicographic" };
    const char* meths[] = { "Automatic", "\"F4\"", "\"F5\"" };
    const char* mods[] = { ", Modulus -> 32003", ", Modulus -> 65521", "" };
    int saved = gbm_start_fmt;
    int n = 0;
    char buf[1024];
    for (int s = 0; s < 7; s++)
        for (int o = 0; o < 3; o++)
            for (int md = 0; md < 3; md++) {
                /* one row is slow over Q in Lex (and the multimodular
                 * route runs the same GF(p) engines) */
                if (md == 2 && o == 2 && s == 1) continue;
                char* ref = NULL;
                for (int m = 0; m < 3; m++) {
                    snprintf(buf, sizeof buf, "GroebnerBasis[%s, %s, MonomialOrder -> %s, Method -> %s%s]",
                             sys[s], vars[s], ords[o], meths[m], mods[md]);
                    gbm_start_fmt = GBM_FMT_8;
                    char* a = eval_str(buf);
                    gbm_start_fmt = GBM_FMT_64;
                    char* b = eval_str(buf);
                    gbm_start_fmt = saved;
                    if (strcmp(a, b) != 0)
                        printf("FAIL: %s\n  8-bit start:  %.300s\n  64-bit start: %.300s\n", buf, a, b);
                    ASSERT_STR_EQ(a, b);
                    ASSERT(strncmp(a, "GroebnerBasis", 13) != 0);       /* evaluated */
                    if (!ref) ref = a;
                    else { ASSERT_STR_EQ(a, ref); free(a); }
                    free(b);
                    n++;
                }
                snprintf(buf, sizeof buf, "GroebnerBasis[%s, %s, MonomialOrder -> %s, Method -> \"Buchberger\"%s]",
                         sys[s], vars[s], ords[o], mods[md]);
                {
                    char* bb = eval_str(buf);
                    ASSERT_STR_EQ(bb, ref);
                    free(bb);
                }
                free(ref);
            }
    gbm_start_fmt = saved;
    printf("  %d bases equal across the lane formats\n", n);
    ASSERT(n >= 100);
}

/* Exponents past 2^31 - 1, the largest a GBPoly holds (GB_EXP_MAX).  These
 * segfaulted with every method: the Lex basis of three trinomials of degree
 * < 4 x 10^4 has an exponent near 3.1 x 10^9, which wrapped to a negative int
 * on the way back from FLINT and indexed the output's power cache with it; an
 * input x^3000000000 wrapped on the way in.  The native engines (FLINT off,
 * F5 declining to gbmod) wrapped inside their own monomial products.  Now
 * every such exponent is saturated and counted, and the call stays
 * unevaluated with GroebnerBasis::expbig -- under Check, Quiet, every
 * method, with and without FLINT. */
static void test_exponent_overflow(void) {
    const char* tri = "{3 + 3*x^7387*y^23619*z^39475, 2 - 4*x^36816*y^13740*z^2897, "
                      "4 - 4*x^22285*y^18916*z^38316}";
    const char* meths[] = { "Automatic", "\"F4\"", "\"F5\"", "\"Buchberger\"" };
    char buf[1024];
    for (int flint_off = 0; flint_off < 2; flint_off++) {
        if (flint_off) setenv("MATHILDA_GB_FLINT", "off", 1);
        for (int m = 0; m < 4; m++) {
            snprintf(buf, sizeof buf, "Check[GroebnerBasis[%s, {x, y, z}, MonomialOrder -> Lexicographic, "
                     "Method -> %s, Modulus -> 32003], big, GroebnerBasis::expbig]", tri, meths[m]);
            check_eq(buf, "big");
        }
        check_eq("Check[GroebnerBasis[{x^3000000000 - y, y^2 - 1}, {x, y}, Modulus -> 7], big, GroebnerBasis::expbig]", "big");
        check_eq("Check[GroebnerBasis[{x^3000000000 - y, y^2 - 1}, {x, y}], big, GroebnerBasis::expbig]", "big");
        if (flint_off) unsetenv("MATHILDA_GB_FLINT");
    }
    /* unevaluated, the input untouched */
    check_eq("Quiet[GroebnerBasis[{x^3000000000 - y}, {x, y}]]", "GroebnerBasis[{x^3000000000 - y}, {x, y}]");
    /* large exponents below the bound are answered: the output's power cache
     * is not a dense array of 10^9 slots (8.4 GB and 24 s before) */
    check_eq("GroebnerBasis[{x^1000000000 - y, y^2 - 1}, {x, y}, Modulus -> 7]",
             "{6 + y^2, x^1000000000 + 6 y}");
    check_eq("GroebnerBasis[{x^2147483647 - y, y^2 - 1}, {x, y}, Modulus -> 7]",
             "{6 + y^2, x^2147483647 + 6 y}");
    check_eq("GroebnerBasis[{x^100000000 - y, y^2 - 1}, {x, y}, MonomialOrder -> Lexicographic, Modulus -> 7]",
             "{6 + y^2, x^100000000 + 6 y}");
    /* a computation after an overflow is not affected (the count is a delta) */
    check_eq("GroebnerBasis[{x^3 - y, y^2 - 1}, {x, y}]", "{-1 + y^2, x^3 - y}");
    /* a BigInt power: an indeterminate only when its base occurs nowhere else
     * (it was always abstracted, and {x^(10^30) - y, x - 1} came back
     * unreduced) */
    check_eq("Quiet[Check[GroebnerBasis[{x^(10^30) - y, x - 1}, {x, y}], big]]", "big");
    check_eq("Quiet[Check[GroebnerBasis[{x^(10^30) - y, x - 1}, {x, y}, Modulus -> 7], big]]", "big");
    check_eq("Quiet[Check[GroebnerBasis[{a^(10^30) - y, a^(2*10^30) - 1}, {y}], big]]", "big");
    check_eq("GroebnerBasis[{a^(10^30) - y, y - 1}, {y}]",
             "{-1 + a^1000000000000000000000000000000, -1 + y}");
    check_eq("GroebnerBasis[{Exp[a]^(10^30) - y, y - 1}, {y}]",
             "{-1 + (E^a)^1000000000000000000000000000000, -1 + y}");
}

/* Inputs the differential fuzz found under the Faugere-Lachartre column
 * split before a reducer row's last column was recorded (its columns are not
 * ascending there: the entries past it were dropped -- an incomplete basis,
 * {y, x^3} for {y, x^2}).  Every method, against Buchberger. */
static void test_fuzz_regressions(void) {
    const char* cases[][3] = {
        { "{-4 w^2 x z + 3 x^2 z + 5 w x^2 z - 4 y^2 z, -2 w x - 5 y z, -3 y, -2 x y}", "DegreeReverseLexicographic", ", Modulus -> 32003" },
        { "{-4 x + 2 w x - 2 z + 5 w x y z, -2 w y z^2, 5 w^2 y^2 - 5 w^2 x^2 y^2 - 5 z, 5 z}", "DegreeReverseLexicographic", ", Modulus -> 7" },
        { "{w^2 x y^2 + x^2 y z + 3 w^2 x^2 y z^2 + 2 w x y^2 z^2, -(w y^2), -2 w x^2 y - 3 w^2 x^2 y^2 z, -2 w^2 x y^3 z^3}", "DegreeLexicographic", ", Modulus -> 101" },
        { "{2 w^2 x^3 - 4 w^3 x^2 y z + 2 x^3 z^2 - 2 w^3 x^3 z^3 - 5 y z^3, y z}", "Lexicographic", ", Modulus -> 32003" },
        { "{-(x y), -2 x y + 5 x^2 y^2, 3 x^2 - 2 x^2 y - y^2 - 5 y^3, -2 y - 4 x^2 y^2}", "DegreeLexicographic", ", Modulus -> 101" },
        { "{w^2 y - 3 w y^2 - 5 x^2 y z + 3 w^2 x^2 z^2, 5 w y^3 - 4 w x^3 z - 5 w^2 x y z^2 + 5 x^2 y z^2, -5 x, -3 w^2 - x y z + 4 x^2 y^2 z}", "DegreeLexicographic", ", Modulus -> 7" },
        { "{-x^2 - 4 y^2 + 5 x y^2, -2 x^3 + y - 2 x^2 y^2 - x^2 y^3 - 4 x^3 y^3, 6 y}", "DegreeLexicographic", ", Modulus -> 7" },
    };
    const char* methods[] = { "Automatic", "\"F4\"", "\"F5\"" };
    char buf[1024];
    for (int c = 0; c < 7; c++)
        for (int m = 0; m < 3; m++) {
            snprintf(buf, sizeof buf, "gbOK[%s, {x, y, z, w}, %s, %s%s]", cases[c][0], cases[c][1],
                     methods[m], cases[c][2]);
            check_true(buf);
        }
    check_eq("GroebnerBasis[{-4 w^2 x z + 3 x^2 z + 5 w x^2 z - 4 y^2 z, -2 w x - 5 y z, -3 y, -2 x y},"
             " {x, y, z, w}, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\", Modulus -> 32003]",
             "{y, w x, x^2 z}");
}

/* The basis is built in canonical form and stamped as evaluated
 * (gb_to_expr_canonical): it must be exactly what evaluating it gives --
 * whatever the variable names' collation, signs, rationals or big numbers. */
static void test_output_canonical(void) {
    const char* cases[] = {
        "GroebnerBasis[{b^2 - A a, a b - 3, A^3 - b + 7}, {b, a, A}, MonomialOrder -> DegreeReverseLexicographic]",
        "GroebnerBasis[{x10^2 - x2, x1 x2 - 1, x10 x1 + x2^2}, {x10, x2, x1}]",
        "GroebnerBasis[{\\[Alpha]^2 - y, y^3 - \\[Alpha] + 1}, {y, \\[Alpha]}]",
        "GroebnerBasis[{x^2/3 - 2 y/5 + 1/11, x y - 9/2}, {x, y}, MonomialOrder -> DegreeReverseLexicographic]",
        "GroebnerBasis[{x^3 - 123456789012345678901 y, y^2 - x}, {x, y}]",
        "GroebnerBasis[{x^2 - y, x y - 1}, {x, y}, Modulus -> 2147483629]",
        "GroebnerBasis[{x y z - 1, x + y + z, x y + y z + z x}, {z, y, x}, MonomialOrder -> DegreeReverseLexicographic, Modulus -> 32003]",
        "GroebnerBasis[{c[1]^2 - c[2], c[1] c[2] - 1}, {c[1], c[2]}]",
        "GroebnerBasis[{x - 1}, {x}]",
        "GroebnerBasis[{x^2 + 1}, {x}, Modulus -> 7]",
    };
    char buf[1024];
    for (int k = 0; k < 10; k++) {
        snprintf(buf, sizeof buf, "Module[{g = %s}, ListQ[g] && g === ToExpression[ToString[InputForm[g]]]]", cases[k]);
        check_true(buf);
    }
    /* a variable with a value is not plain: the evaluated path */
    check_true("Module[{g, r}, zz = 3; g = GroebnerBasis[{x^2 - zz y, y - 1}, {x, y}]; Clear[zz]; g === {-1 + y, -3 + x^2}]");
}

/* FullForm string match. */
static void check_ff(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    char* got = expr_to_string_fullform(r);
    if (strcmp(got, expected) != 0) {
        fprintf(stdout, "FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        ASSERT_STR_EQ(got, expected);
    }
    free(got);
    expr_free(e);
    expr_free(r);
}

/* G3.5 pinned the output's exact FullForm: the term order comes from one
 * packed key per exponent row (or the row comparison when the rows do not
 * pack into 64 bits), with no sort through expr_compare after it; machine
 * coefficients skip GMP; an expanded input skips Expand; one stamp is shared
 * by the terms.  Each expected string is the output of the build before. */
static void test_output_fullform_pinned(void) {
    /* GF(p): coefficients in [0, p), a constant term, products of powers */
    check_ff("GroebnerBasis[{x1^40 - x2, x2^40 - x3, x3^3 - x1 - x2}, {x1, x2, x3}, "
             "MonomialOrder -> DegreeReverseLexicographic, Modulus -> 32003]",
             "List[Plus[Times[32002, x1], Times[32002, x2], Power[x3, 3]], Plus[Power[x2, 40], "
             "Times[32002, x3]], Plus[Power[x1, 40], Times[32002, x2]]]");
    /* 9 variables, an exponent of 300: 81 bits, the unpacked comparison */
    check_ff("GroebnerBasis[{x1^300 - x2 x9 + 2, x3^2 - x4 x1, x5 x6 - x7, x8 - 3}, "
             "{x1, x2, x3, x4, x5, x6, x7, x8, x9}, MonomialOrder -> DegreeReverseLexicographic, Modulus -> 7]",
             "List[Plus[4, x8], Plus[Times[x5, x6], Times[6, x7]], Plus[Power[x3, 2], Times[6, x1, x4]], "
             "Plus[2, Power[x1, 300], Times[6, x2, x9]]]");
    /* a 64-bit prime: coefficients beyond int64 are BigInts */
    check_ff("GroebnerBasis[{a b - 3, A^3 - b + 7}, {b, a, A}, "
             "MonomialOrder -> DegreeReverseLexicographic, Modulus -> 18446744073709551557]",
             "List[Plus[18446744073709551554, Times[a, b]], Plus[7, Power[A, 3], Times[18446744073709551556, b]]]");
    /* Q: negative, rational and big coefficients */
    check_ff("GroebnerBasis[{x^2/3 - 2 y/5 + 1/11, x y - 9/2}, {x, y}]",
             "List[Plus[-1485, Times[-20, Power[y, 2]], Times[88, Power[y, 3]]], "
             "Plus[Times[165, x], Times[10, y], Times[-44, Power[y, 2]]]]");
    check_ff("GroebnerBasis[{x^3 - 123456789012345678901 y + 2, y^2 - x - 98765432109876543210}, {x, y}, "
             "MonomialOrder -> DegreeReverseLexicographic]",
             "List[Plus[-98765432109876543210, Times[-1, x], Power[y, 2]], "
             "Plus[2, Power[x, 3], Times[-123456789012345678901, y]]]");
    /* inputs that are not expanded polynomials still go through Expand */
    check_ff("GroebnerBasis[{(x - 1) (y + 2) == 3, x^2 == y}, {x, y}]",
             "List[Plus[-25, Times[-6, y], Times[3, Power[y, 2]], Power[y, 3]], "
             "Plus[5, Times[3, x], Times[-1, y], Times[-1, Power[y, 2]]]]");
    /* parameters: coefficients that are products with the parameters */
    check_ff("GroebnerBasis[{x y - a, x^2 - b y}, {x, y}, ParameterVariables -> {a, b}]",
             "List[Plus[Times[-1, Power[a, 2]], Times[b, Power[y, 3]]], Plus[Times[a, x], Times[-1, b, Power[y, 2]]], "
             "Plus[Times[-1, a], Times[x, y]], Plus[Power[x, 2], Times[-1, b, y]]]");
    /* the shared stamp still depends on the variables: binding one after the
     * call re-evaluates the stored basis, clearing it restores the basis */
    check_ff("g35 = GroebnerBasis[{x^2 - y z, x y - 1, z^3 - x}, {x, y, z}, "
             "MonomialOrder -> DegreeReverseLexicographic, Modulus -> 101]; z = 2; r35 = g35; Clear[z]; r35",
             "List[Plus[400, Power[y, 2]], Plus[100, Times[x, y]], Plus[Power[x, 2], Times[200, y]], "
             "Plus[8, Times[100, x]], Plus[Times[4, x], Times[100, y]]]");
    check_ff("g35",
             "List[Plus[Power[y, 2], Times[100, Power[z, 2]]], Plus[100, Times[x, y]], Plus[Power[x, 2], "
             "Times[100, y, z]], Plus[Times[100, x], Power[z, 3]], Plus[Times[100, y], Times[x, Power[z, 2]]]]");
    check_ff("h35 = GroebnerBasis[{x^2/3 - 2 y/5 + 1/11, x y - 9/2}, {x, y}, "
             "MonomialOrder -> DegreeReverseLexicographic]; y = 3; r35 = h35; Clear[y]; r35",
             "List[Plus[366, Times[-165, x]], Plus[-9, Times[6, x]], Plus[-183, Times[55, Power[x, 2]]]]");
    check_ff("Clear[g35, h35, r35]", "Null");
}

/* G5.1: a GF(p) basis bound for the canonical output comes from the engine
 * in machine words (GBWordBasis), with a shared Integer node per residue when
 * the basis has at least p terms; MATHILDA_GB_WORD_OUT=off keeps the GBPoly
 * path.  Both must give the same FullForm: the DRL engine, Lex by FGLM,
 * DegLex, a 64-bit prime (BigInt coefficients), the unit and zero ideals, a
 * constant, a tiny prime with the cache on, and the forms the word path
 * leaves to the GBPoly one (elimination, parameters). */
static void test_word_output(void) {
    const char* cases[] = {
        "GroebnerBasis[{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4-x1, "
        "2 x0 x2+x1^2+2 x1 x3+2 x2 x4-x2, 2 x0 x3+2 x1 x2+2 x1 x4-x3, x0+2 x1+2 x2+2 x3+2 x4-1}, "
        "{x0, x1, x2, x3, x4}, MonomialOrder -> DegreeReverseLexicographic, Modulus -> 101]",
        "GroebnerBasis[{x0^2+2 x1^2+2 x2^2+2 x3^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3-x1, "
        "2 x0 x2+x1^2+2 x1 x3-x2, x0+2 x1+2 x2+2 x3-1}, {x0, x1, x2, x3}, Modulus -> 7]",
        "GroebnerBasis[{x^3 - 2 y z, y^2 - 7 z + 1, z^2 - x}, {x, y, z}, Modulus -> 2147483647, "
        "MonomialOrder -> DegreeLexicographic]",
        "GroebnerBasis[{x^2 + y^2 - 1, x y - 2}, {x, y}, Modulus -> 18446744073709551557]",
        "GroebnerBasis[{x^2 + y^2 - 1, x y - 2}, {y, x}, MonomialOrder -> DegreeReverseLexicographic, "
        "Modulus -> 9223372036855775837]",
        "GroebnerBasis[{x^2 + 3 y^2 - 1, 5 x y - 2, x - y}, {x, y}, Modulus -> 65521]",
        "GroebnerBasis[{0}, {x, y}, Modulus -> 5]",
        "GroebnerBasis[{x^3 - 2 y z, y^2 - 7 z + 1, z^2 - x}, {x, y, z}, Modulus -> 2]",
        "GroebnerBasis[{a x^2 - 1, x - b}, {x}, Modulus -> 11]",
        "GroebnerBasis[{x^2 - y, y^2 - z}, {x, z}, {y}, Modulus -> 13]",
        "GroebnerBasis[{x^2 - 1, y - 3}, {x, y}, Modulus -> 3]",
    };
    int n = (int)(sizeof cases / sizeof cases[0]);
    for (int k = 0; k < n; k++) {
        Expr* e1 = parse_expression(cases[k]);
        Expr* r1 = evaluate(e1);
        setenv("MATHILDA_GB_WORD_OUT", "off", 1);
        Expr* e2 = parse_expression(cases[k]);
        Expr* r2 = evaluate(e2);
        unsetenv("MATHILDA_GB_WORD_OUT");
        char* s1 = expr_to_string_fullform(r1);
        char* s2 = expr_to_string_fullform(r2);
        if (strcmp(s1, s2) != 0)
            fprintf(stdout, "FAIL: %s\n  words: %s\n  mpq:   %s\n", cases[k], s1, s2);
        ASSERT_STR_EQ(s1, s2);
        free(s1); free(s2);
        expr_free(e1); expr_free(r1); expr_free(e2); expr_free(r2);
    }
    /* the output is still the fixed point evaluating it gives */
    check_true("Module[{g = GroebnerBasis[{x^3 - 2 y z, y^2 - 7 z + 1, z^2 - x}, {x, y, z}, Modulus -> 3, "
               "MonomialOrder -> DegreeReverseLexicographic]}, g === ToExpression[ToString[InputForm[g]]]]");
}

/* The matrix F5 and the Automatic hybrid, driven directly.  reimer-4 is not
 * a regular sequence in the affine sense: its reductions drop degree, an
 * element added by a batch then creates an S-pair of SMALLER signature than
 * a batch result still to be added, and the rest of the batch must be redone
 * (f5_batch) -- the case the matrix form has to get right.  The hybrid hands
 * it, and cyclic-4 (a reduction to zero), to F4 at the first such index. */
typedef int (*GbEngine)(const nmod_mpoly_struct*, slong, const nmod_mpoly_ctx_t,
                        nmod_mpoly_struct**, slong*, int*, GbF5Stats*);

static int engine_vs_f4(GbEngine eng, const char* const* polys, int n, const char** vnames, int nv,
                        ulong p, ordering_t ord, GbF5Stats* st) {
    nmod_mpoly_ctx_t ctx; nmod_mpoly_ctx_init(ctx, nv, ord, p);
    nmod_mpoly_struct* F = flint_malloc((size_t)n * sizeof(nmod_mpoly_struct));
    for (int i = 0; i < n; i++) {
        nmod_mpoly_init(F + i, ctx);
        ASSERT(nmod_mpoly_set_str_pretty(F + i, polys[i], vnames, ctx) == 0);
    }
    nmod_mpoly_struct *G5 = NULL, *G4 = NULL; slong n5 = 0, n4 = 0; int e5 = 0, e4 = 0;
    memset(st, 0, sizeof *st);
    ASSERT(eng(F, n, ctx, &G5, &n5, &e5, st));
    ASSERT(gb_f4_nmod(F, n, ctx, &G4, &n4, &e4));
    int same = n5 == n4 && flint_is_gb_of(G5, n5, F, n, ctx);
    for (slong i = 0; i < n5 && same; i++) same = nmod_mpoly_equal(G5 + i, G4 + i, ctx);
    for (slong i = 0; i < n5; i++) nmod_mpoly_clear(G5 + i, ctx);
    for (slong i = 0; i < n4; i++) nmod_mpoly_clear(G4 + i, ctx);
    flint_free(G5); flint_free(G4);
    for (int i = 0; i < n; i++) nmod_mpoly_clear(F + i, ctx);
    flint_free(F);
    nmod_mpoly_ctx_clear(ctx);
    return same;
}

static const char* R4V[] = { "x1", "x2", "x3", "x4" };
static const char* R4[] = { "2*x1^2-2*x2^2+2*x3^2-2*x4^2-1", "2*x1^3-2*x2^3+2*x3^3-2*x4^3-1",
                            "2*x1^4-2*x2^4+2*x3^4-2*x4^4-1", "2*x1^5-2*x2^5+2*x3^5-2*x4^5-1" };
static const char* C4V[] = { "a", "b", "c", "d" };
static const char* C4[] = { "a+b+c+d", "a*b+b*c+c*d+d*a", "a*b*c+b*c*d+c*d*a+d*a*b", "a*b*c*d-1" };
static const char* K4V[] = { "x0", "x1", "x2", "x3", "x4" };
static const char* K4[] = {
    "x0^2+2*x1^2+2*x2^2+2*x3^2+2*x4^2-x0", "2*x0*x1+2*x1*x2+2*x2*x3+2*x3*x4-x1",
    "2*x0*x2+x1^2+2*x1*x3+2*x2*x4-x2", "2*x0*x3+2*x1*x2+2*x1*x4-x3", "x0+2*x1+2*x2+2*x3+2*x4-1" };

static void test_f5_matrix_form(void) {
    GbF5Stats st;
    const ulong primes[] = { 7, 32003, 2147483629UL, UWORD(4294967311), UWORD(18446744073709551557) };
    for (int k = 0; k < 5; k++) {
        ASSERT(engine_vs_f4(gb_f5_nmod_stats, R4, 4, R4V, 4, primes[k], ORD_DEGREVLEX, &st));
        ASSERT(st.matrices > 0);
        if (k == 2) {
            printf("  reimer4 mod p: matrices %ld redone %ld elements %ld zero %ld\n",
                   (long)st.matrices, (long)st.redone, (long)st.elements, (long)st.zero);
            ASSERT(st.redone > 0);              /* the cut-short batches ran */
        }
        ASSERT(engine_vs_f4(gb_f5_nmod_stats, R4, 4, R4V, 4, primes[k], ORD_DEGLEX, &st));
        ASSERT(engine_vs_f4(gb_f5_nmod_stats, C4, 4, C4V, 4, primes[k], ORD_DEGREVLEX, &st));
        ASSERT(engine_vs_f4(gb_f5_nmod_stats, K4, 5, K4V, 5, primes[k], ORD_DEGREVLEX, &st));
        /* katsura: regular, nothing redone -- at a prime large enough not to
         * cancel by accident (mod 7 two pairs are redone) */
        if (k > 0) ASSERT(st.zero == 0 && st.redone == 0);
    }
    /* the sequential loop (Lex, and MATHILDA_GB_F5_SEQ) and F5C agree */
    ASSERT(engine_vs_f4(gb_f5_nmod_stats, R4, 4, R4V, 4, 32003, ORD_LEX, &st));
    ASSERT(st.matrices == 0);
    setenv("MATHILDA_GB_F5_SEQ", "1", 1);
    ASSERT(engine_vs_f4(gb_f5_nmod_stats, R4, 4, R4V, 4, 32003, ORD_DEGREVLEX, &st));
    ASSERT(st.matrices == 0);
    unsetenv("MATHILDA_GB_F5_SEQ");
    setenv("MATHILDA_GB_F5C", "1", 1);
    ASSERT(engine_vs_f4(gb_f5_nmod_stats, R4, 4, R4V, 4, 32003, ORD_DEGREVLEX, &st));
    ASSERT(st.interreduced > 0);
    ASSERT(engine_vs_f4(gb_f5_nmod_stats, K4, 5, K4V, 5, 32003, ORD_DEGREVLEX, &st));
    unsetenv("MATHILDA_GB_F5C");
}

static void test_hybrid_handover(void) {
    GbF5Stats st;
    const ulong primes[] = { 7, 32003, UWORD(4294967311) };
    for (int k = 0; k < 3; k++) {
        ASSERT(engine_vs_f4(gb_f5_nmod_hybrid, K4, 5, K4V, 5, primes[k], ORD_DEGREVLEX, &st));
        if (k > 0) ASSERT(st.handover == 0);    /* regular: F5 throughout (mod 7 it is not) */
        ASSERT(engine_vs_f4(gb_f5_nmod_hybrid, R4, 4, R4V, 4, primes[k], ORD_DEGREVLEX, &st));
        ASSERT(st.handover > 0);                /* a batch cut short: F4 from there */
        ASSERT(engine_vs_f4(gb_f5_nmod_hybrid, C4, 4, C4V, 4, primes[k], ORD_DEGREVLEX, &st));
        ASSERT(st.handover > 0);                /* a reduction to zero */
        ASSERT(engine_vs_f4(gb_f5_nmod_hybrid, C4, 4, C4V, 4, primes[k], ORD_LEX, &st));
    }
    /* Automatic is the hybrid; the A/B switch gives F4 alone: same bases */
    check_true("Module[{s = {2 x1^2 - 2 x2^2 + 2 x3^2 - 2 x4^2 - 1, 2 x1^3 - 2 x2^3 + 2 x3^3 - 2 x4^3 - 1,"
               " 2 x1^4 - 2 x2^4 + 2 x3^4 - 2 x4^4 - 1, 2 x1^5 - 2 x2^5 + 2 x3^5 - 2 x4^5 - 1}, v = {x1, x2, x3, x4}},"
               " Equal @@ Table[GroebnerBasis[s, v, MonomialOrder -> DegreeReverseLexicographic, Method -> m,"
               " Modulus -> 2147483629], {m, {Automatic, \"F4\", \"F5\", \"Buchberger\"}}]]");
    /* and over Q, where every prime's image comes from the hybrid */
    check_true("Module[{s = {x^2 + y^2 + z^2 - 1, x y - z, x - y + 2 z}, v = {x, y, z}},"
               " GroebnerBasis[s, v, MonomialOrder -> DegreeReverseLexicographic] ==="
               " GroebnerBasis[s, v, MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\"]]");
}

/* An overdetermined system (more nonzero inputs than variables: never a
 * regular sequence) goes to F4 whole, not through the matrix F5.  Boolean MQ
 * mod 2 -- 2n random quadratics vanishing at a planted point, then the n
 * field equations x^2 + x -- is the case: the position-over-term order
 * finished the basis of the leading quadratics, whose degree is far above
 * the whole system's, and the hand-over seeded F4 with it.  mqGen[16, 2]
 * took over 60 s (F4: 0.15 s), the benchmark's mq20 121-172 s.  The bound
 * is loose for CI; the basis must be F4's and the planted point.  And the
 * matrix F5 polls the deadline inside a batch: TimeConstrained used to
 * overshoot by up to 5 s: a batch ran for tens of seconds between polls,
 * and freeing its rows took seconds more. */
static void test_hybrid_overdetermined(void) {
    GbF5Stats st;
    /* cyclic-4 and one more equation: F4 whole, no matrix, no hand-over */
    const char* c5[] = { "a+b+c+d", "a*b+b*c+c*d+d*a", "a*b*c+b*c*d+c*d*a+d*a*b", "a*b*c*d-1", "a^2-b" };
    ASSERT(engine_vs_f4(gb_f5_nmod_hybrid, c5, 5, C4V, 4, 32003, ORD_DEGREVLEX, &st));
    ASSERT(st.matrices == 0 && st.handover == 0);
    /* square: still the hybrid */
    ASSERT(engine_vs_f4(gb_f5_nmod_hybrid, C4, 4, C4V, 4, 32003, ORD_DEGREVLEX, &st));
    ASSERT(st.matrices > 0);
    const char* defs[] = {
        "mqGen[n_, seed_] := Module[{x = Table[Symbol[\"mq\" <> ToString[i]], {i, n}], sol, q},"
        " SeedRandom[seed]; sol = RandomInteger[1, n];"
        " q = Table[Module[{f = Sum[RandomInteger[1] x[[i]] x[[j]], {i, n}, {j, i + 1, n}]"
        "   + Sum[RandomInteger[1] x[[i]], {i, n}]}, f + Mod[f /. Thread[x -> sol], 2]], {2 n}];"
        " {Join[q, x^2 + x], x, sol}]",
        "{mqS, mqV, mqSol} = mqGen[16, 2]",
        NULL
    };
    for (int i = 0; defs[i]; i++) { char* r = eval_str(defs[i]); free(r); }
    check_true("Module[{t = AbsoluteTiming[TimeConstrained[GroebnerBasis[mqS, mqV, Modulus -> 2], 30, $Aborted]]},"
               " t[[1]] < 10 && t[[2]] === GroebnerBasis[mqS, mqV, Modulus -> 2, Method -> \"F4\"]"
               " && Sort[t[[2]]] === Sort[mqV + Mod[mqSol, 2]]]");
    /* the field equations first: the same basis */
    check_true("GroebnerBasis[Reverse[mqS], mqV, Modulus -> 2] === GroebnerBasis[mqS, mqV, Modulus -> 2]");
    /* Method -> "F5" on it is slow (affine degree drops: redone batches);
     * the deadline is kept to within a fraction of a second */
    check_true("Module[{t = AbsoluteTiming[TimeConstrained[GroebnerBasis[mqS, mqV, Modulus -> 2,"
               " Method -> \"F5\"], 2, $Aborted]]}, t[[2]] === $Aborted && t[[1]] < 3.5]");
}

/* Modulus -> p in an order other than Lex and DRL.  Until v0.6970
 * GroebnerBasis and PolynomialReduce both computed in Lexicographic there --
 * GroebnerBasis without a word, PolynomialReduce with a nimpl note. */
static void test_modulus_orders(void) {
    /* the DegLex basis mod 7 is the Q DegLex basis mod 7 (no leading
     * coefficient vanishes), not the Lex basis {6 + y^5, x + 6 y^4} */
    check_eq("GroebnerBasis[{x^2 - y^3, x y - 1}, {x, y}, MonomialOrder -> DegreeLexicographic, Modulus -> 7]",
             "{6 + x y, 6 x^2 + y^3, x^3 + 6 y^2}");
    check_true("GroebnerBasis[{x^2 - y^3, x y - 1}, {x, y}, MonomialOrder -> DegreeLexicographic, Modulus -> 7] ==="
               " GroebnerBasis[{x^2 - y^3, x y - 1}, {x, y}, MonomialOrder -> DegreeLexicographic,"
               " Modulus -> 7, Method -> #] & /@ {\"F4\", \"F5\", \"Buchberger\"} // Apply[And]");
    /* PolynomialReduce: in DegLex y^3 leads x^2 - y^3, so x^3 is irreducible
     * (in Lex it reduced to x y^3) */
    check_eq("PolynomialReduce[x^3, {x^2 - y^3}, {x, y}, MonomialOrder -> DegreeLexicographic, Modulus -> 7]",
             "{{0}, x^3}");
    check_eq("PolynomialReduce[x^3, {x^2 - y^3}, {x, y}, Modulus -> 7]", "{{x}, x y^3}");
    /* a weight matrix: x weighs 1, y 2, so -y^3 leads x^2 - y^3 and x y leads
     * x y - 2.  By hand: 5 y^4 takes q1 = -5 y = 2 y, leaving x^3 y + 5 x^2 y;
     * those take q2 = x^2 + 5 x, leaving 2 x^2 + 10 x = 2 x^2 + 3 x */
    check_eq("PolynomialReduce[x^3 y + 5 y^4, {x^2 - y^3, x y - 2}, {x, y}, MonomialOrder -> {{1, 2}, {0, 1}},"
             " Modulus -> 7]", "{{2 y, 5 x + x^2}, 3 x + 2 x^2}");
    /* the identity and the irreducible remainder, on random dividends, in
     * DegLex and a weight matrix, at a small and a two-word prime */
    check_true("Module[{G = {x^2 y - 3 z + 1, y^2 - x z, x z^2 - 2}, v = {x, y, z}, ok = True},"
               " Do[Module[{f = Sum[RandomInteger[{-9, 9}] x^RandomInteger[3] y^RandomInteger[3] z^RandomInteger[3], {5}],"
               "  qr, lt},"
               "  qr = PolynomialReduce[f, G, v, MonomialOrder -> o, Modulus -> p];"
               "  lt = First[MonomialList[#, v, o, Modulus -> p]] & /@ G;"
               "  ok = ok && PolynomialMod[Expand[f - qr[[1]] . G - qr[[2]]], p] === 0 &&"
               "   And @@ Flatten[Table[!PolynomialQ[t / lt[[i]], v],"
               "    {t, DeleteCases[MonomialList[qr[[2]], v, o, Modulus -> p], 0]}, {i, Length[G]}]]],"
               " {o, {DegreeLexicographic, {{1, 2, 3}, {0, 0, 1}, {0, 1, 0}}}}, {p, {7, 32003, 4294967311}}, {6}]; ok]");
    /* GroebnerBasis has no GF(p) engine for a weight matrix: refused, not Lex */
    check_eq("Check[GroebnerBasis[{x^2 - 3 y, x y - 1}, {x, y}, MonomialOrder -> {{1, 2}, {0, 1}}, Modulus -> 7],"
             " refused, GroebnerBasis::modord]", "refused");
    check_eq("Quiet[GroebnerBasis[{x^2 - 3 y, x y - 1}, {x, y}, MonomialOrder -> {{1, 2}, {0, 1}}, Modulus -> 7]]",
             "GroebnerBasis[{x^2 - 3 y, -1 + x y}, {x, y}, MonomialOrder -> {{1, 2}, {0, 1}}, Modulus -> 7]");
}

/* What Modulus -> p means.  GF(p) needs a prime p; a coefficient a/b needs b
 * invertible mod p (1/p does not exist in GF(p)).  Until v0.6971 every case
 * without a field behind it came back as the basis over Q (with a note), and
 * the elimination form and parameters were computed over Q without one. */
static void test_modulus_semantics(void) {
    const char* bad[] = { "9", "1", "q", "7.5", "-1" };
    char buf[512];
    for (int k = 0; k < 5; k++) {
        snprintf(buf, sizeof buf, "Check[GroebnerBasis[{x^2 - 3}, {x}, Modulus -> %s], refused, GroebnerBasis::modp]", bad[k]);
        check_eq(buf, "refused");
        snprintf(buf, sizeof buf, "Check[PolynomialReduce[x^3, {x^2 - 3}, {x}, Modulus -> %s], refused, PolynomialReduce::modp]", bad[k]);
        check_eq(buf, "refused");
    }
    check_eq("Quiet[GroebnerBasis[{x^2 - 3}, {x}, Modulus -> 9]]", "GroebnerBasis[{-3 + x^2}, {x}, Modulus -> 9]");
    check_eq("Check[GroebnerBasis[{x^2 - 3}, {x}, Modulus -> 18446744073709551629], refused, GroebnerBasis::modbig]",
             "refused");
    /* -p is p, 0 the rationals (as for Factor) */
    check_eq("GroebnerBasis[{x^2 - 3}, {x}, Modulus -> -7]", "{4 + x^2}");
    check_eq("GroebnerBasis[{x^2 - 3}, {x}, Modulus -> 0]", "{-3 + x^2}");
    /* a denominator p divides: no image in GF(p) -- refused, as Factor does */
    check_eq("Check[GroebnerBasis[{x/7 + y, y^2 - 1}, {x, y}, Modulus -> 7], refused, GroebnerBasis::nmod]", "refused");
    check_eq("Quiet[GroebnerBasis[{x/7 + y, y^2 - 1}, {x, y}, Modulus -> 7]]",
             "GroebnerBasis[{1/7 x + y, -1 + y^2}, {x, y}, Modulus -> 7]");
    check_eq("GroebnerBasis[{x/7 + y, y^2 - 1}, {x, y}, Modulus -> 5]", "{4 + y^2, x + 2 y}");
    check_eq("Check[PolynomialReduce[x^3, {x^2/7 - y}, {x, y}, Modulus -> 7], refused, PolynomialReduce::modpole]",
             "refused");
    /* the elimination form and parameters: plain Lex, computed in GF(p) --
     * the eliminant of {x - 3 t^2, y - 5 t^3} is 25 x^3 - 27 y^2 over Q,
     * 4 x^3 + y^2 mod 7, monic x^3 + 2 y^2 */
    check_eq("GroebnerBasis[{x - 3 t^2, y - 5 t^3}, {x, y}, {t}, Modulus -> 7]", "{x^3 + 2 y^2}");
    check_true("Select[GroebnerBasis[{x - 3 t^2, y - 5 t^3}, {t, x, y}, Modulus -> 7], FreeQ[#, t] &] ==="
               " GroebnerBasis[{x - 3 t^2, y - 5 t^3}, {x, y}, {t}, Modulus -> 7]");
    check_eq("GroebnerBasis[{a x - 1, x^2 - 3}, {x}, Modulus -> 7]", "{2 + a^2, 4 a + x}");
    check_true("GroebnerBasis[{a x - 1, x^2 - 3}, {x}, Modulus -> 7] === GroebnerBasis[{a x - 1, x^2 - 3}, {x, a}, Modulus -> 7]");
    check_eq("Check[GroebnerBasis[{a x - 1, x^2 - 3}, {x}, CoefficientDomain -> RationalFunctions, Modulus -> 7],"
             " refused, GroebnerBasis::modnimpl]", "refused");
    /* primes past a machine half-word and past 2^63, every method, the full
     * check (Buchberger, S-pairs under PolynomialReduce, membership) */
    const char* primes[] = { "4294967311", "9223372036854775783", "18446744073709551557" };
    const char* sys[][2] = {
        { "{x0^2+2 x1^2+2 x2^2+2 x3^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3-x1, 2 x0 x2+x1^2+2 x1 x3-x2, x0+2 x1+2 x2+2 x3-1}",
          "{x0, x1, x2, x3}" },
        { "{a + b + c + d, a b + b c + c d + d a, a b c + b c d + c d a + d a b, a b c d - 1}", "{a, b, c, d}" },
        { "{x^2/3 - 2 y/5 + 1/11, x y - 9/2}", "{x, y}" },
    };
    const char* methods[] = { "Automatic", "\"F4\"", "\"F5\"" };
    for (int k = 0; k < 3; k++)
        for (int y = 0; y < 3; y++)
            for (int o = 0; o < 3; o++)
                for (int m = 0; m < 3; m++) {
                    snprintf(buf, sizeof buf, "gbOK[%s, %s, %s, %s, Modulus -> %s]", sys[y][0], sys[y][1],
                             ORDERS[o], methods[m], primes[k]);
                    check_true(buf);
                }
    check_eq("PolynomialReduce[3 x^3, {x^2 - 2}, {x}, Modulus -> 18446744073709551557]",
             "{{3 x}, 6 x}");
}

/* An aborted GroebnerBasis holds nothing.  A TimeConstrained timeout is
 * recorded, not jumped out of; a jump (the backstop) comes only when the
 * computation ignores it for a grace period.  Until v0.6972 the routes ran
 * on: gf_basis tried its next, slower route after one timed out, the
 * classical engines kept going on the recorded timeout, and a
 * tc_check_deadline deep in the engine took the backstop's jump past
 * gb_core's frees -- 1.1 MB lost over eight aborts under valgrind.
 *
 * An abort lands at a different point each time -- in the engines, or in
 * the evaluator before or after them, where bounded caches fill partly -- so
 * the live byte count churns by up to a few KB either way while nothing is
 * lost (`leaks --atExit`: 0 unreachable bytes over 45 GF(p) and 8 Lex aborts).
 * The assertion is therefore a bound: 16 aborts hold under 16 KB in all (the
 * old leak was of the order of 100 KB per abort), and no symbol survives. */
static void assert_aborts_hold_nothing(const char* input) {
    char buf[1024];
    snprintf(buf, sizeof buf, "%s === $Aborted", input);
    check_true(buf);
    int64_t d = test_eval_live_delta(input, 16);
    if (d > 16384) {
        fprintf(stderr, "FAIL: %s holds %lld bytes after 16 aborts\n", input, (long long)d);
        abort();
    }
    assert_symbols_stable(input, 8);
}

static void test_abort_leak_free(void) {
    const char* defs[] = {
        "abC6 = {a+b+c+d+e+f, a b+b c+c d+d e+e f+f a, a b c+b c d+c d e+d e f+e f a+f a b,"
        " a b c d+b c d e+c d e f+d e f a+e f a b+f a b c, a b c d e+b c d e f+c d e f a+d e f a b+e f a b c+f a b c d,"
        " a b c d e f - 1}",
        "abK6 = {x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2+2 x6^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4+2 x4 x5+2 x5 x6-x1,"
        " 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5+2 x4 x6-x2, 2 x0 x3+2 x1 x2+2 x1 x4+2 x2 x5+2 x3 x6-x3,"
        " 2 x0 x4+2 x1 x3+2 x1 x5+x2^2+2 x2 x6-x4, 2 x0 x5+2 x1 x4+2 x1 x6+2 x2 x3-x5, x0+2 x1+2 x2+2 x3+2 x4+2 x5+2 x6-1}",
        /* katsura-8: ~40 ms mod p, 40x the 1 ms deadline below */
        "abKat8 = Module[{n = 8, u, x = Table[Symbol[\"ak\" <> ToString[i]], {i, 0, 8}]},"
        " u[l_] := If[Abs[l] <= n, x[[Abs[l] + 1]], 0];"
        " {Append[Table[Sum[u[l] u[m - l], {l, -n, n}] - u[m], {m, 0, n - 1}],"
        "  u[0] + 2 Sum[u[l], {l, 1, n}] - 1], x}]",
        NULL
    };
    for (int i = 0; defs[i]; i++) { char* r = eval_str(defs[i]); free(r); }
    /* warm the one-time caches of the multimodular route (its prime tables) */
    char* w = eval_str("Do[GroebnerBasis[abC6, {a, b, c, d, e, f}]; GroebnerBasis[abK6, {x0, x1, x2, x3, x4, x5, x6}]; "
                       "TimeConstrained[GroebnerBasis[abC6, {a, b, c, d, e, f}], 0.05], {2}]");
    free(w);
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abC6, {a, b, c, d, e, f}, Method -> \"F5\"], 0.02]");
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abC6, {a, b, c, d, e, f}, Method -> \"F4\"], 0.03]");
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abC6, {a, b, c, d, e, f}], 0.05]");
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abC6, {a, b, c, d, e, f}, Method -> \"Buchberger\"], 0.02]");
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abK6, {x0, x1, x2, x3, x4, x5, x6}], 0.05]");
    /* The mod-p engine must abort inside the deadline.  katsura-8 mod p takes
     * ~40 ms, so a 1 ms deadline always fires; katsura-6 (abK6) took 2.6-3 ms
     * and, after the mod-p engine got faster (v0.7544), sometimes finished
     * inside 1 ms on a fast runner and failed this check (release gate,
     * 2027-01-01). */
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abKat8[[1]], abKat8[[2]],"
                               " MonomialOrder -> DegreeReverseLexicographic, Modulus -> 32003], 0.001]");
}

/* The threaded rounds and the dense D kernel change nothing: F4's trace (a
 * hash of every element it adds, in order) and its basis are the same with 1,
 * 2 and 8 worker threads, with the AVX2 and the scalar dense kernel, with the
 * sparse phase 2 and with threads switched off.  katsura-8 and cyclic-7
 * are large enough for the rounds to go parallel (asserted). */
static void f4_traced_run(const char* const* polys, int n, const char** vnames, int nv, ulong p,
                          ulong* trace, ulong* bhash) {
    nmod_mpoly_ctx_t ctx; nmod_mpoly_ctx_init(ctx, nv, ORD_DEGREVLEX, p);
    nmod_mpoly_struct* F = flint_malloc((size_t)n * sizeof(nmod_mpoly_struct));
    for (int i = 0; i < n; i++) {
        nmod_mpoly_init(F + i, ctx);
        ASSERT(nmod_mpoly_set_str_pretty(F + i, polys[i], vnames, ctx) == 0);
    }
    nmod_mpoly_struct* G = NULL; slong ng = 0; int e = 0;
    ASSERT(gb_f4_nmod_traced(F, n, ctx, &G, &ng, &e, trace));
    ulong h = (ulong)ng;
    for (slong i = 0; i < ng; i++) {
        for (slong t = 0; t < G[i].length; t++) h = h * UWORD(1000003) + G[i].coeffs[t];
        nmod_mpoly_clear(G + i, ctx);
    }
    *bhash = h;
    flint_free(G);
    for (int i = 0; i < n; i++) nmod_mpoly_clear(F + i, ctx);
    flint_free(F);
    nmod_mpoly_ctx_clear(ctx);
}

static void test_threads_and_kernels(void) {
    const char* k7v[] = { "x0", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8" };
    const char* k7[] = {
        "x0^2+2*x1^2+2*x2^2+2*x3^2+2*x4^2+2*x5^2+2*x6^2+2*x7^2+2*x8^2-x0",
        "2*x0*x1+2*x1*x2+2*x2*x3+2*x3*x4+2*x4*x5+2*x5*x6+2*x6*x7+2*x7*x8-x1",
        "2*x0*x2+x1^2+2*x1*x3+2*x2*x4+2*x3*x5+2*x4*x6+2*x5*x7+2*x6*x8-x2",
        "2*x0*x3+2*x1*x2+2*x1*x4+2*x2*x5+2*x3*x6+2*x4*x7+2*x5*x8-x3",
        "2*x0*x4+2*x1*x3+2*x1*x5+x2^2+2*x2*x6+2*x3*x7+2*x4*x8-x4",
        "2*x0*x5+2*x1*x4+2*x1*x6+2*x2*x3+2*x2*x7+2*x3*x8-x5",
        "2*x0*x6+2*x1*x5+2*x1*x7+2*x2*x4+2*x2*x8+x3^2-x6",
        "2*x0*x7+2*x1*x6+2*x1*x8+2*x2*x5+2*x3*x4-x7",
        "x0+2*x1+2*x2+2*x3+2*x4+2*x5+2*x6+2*x7+2*x8-1" };
    const char* c7v[] = { "a", "b", "c", "d", "e", "f", "g" };
    const char* c7[] = { "a+b+c+d+e+f+g", "a*b+b*c+c*d+d*e+e*f+f*g+g*a",
        "a*b*c+b*c*d+c*d*e+d*e*f+e*f*g+f*g*a+g*a*b",
        "a*b*c*d+b*c*d*e+c*d*e*f+d*e*f*g+e*f*g*a+f*g*a*b+g*a*b*c",
        "a*b*c*d*e+b*c*d*e*f+c*d*e*f*g+d*e*f*g*a+e*f*g*a*b+f*g*a*b*c+g*a*b*c*d",
        "a*b*c*d*e*f+b*c*d*e*f*g+c*d*e*f*g*a+d*e*f*g*a*b+e*f*g*a*b*c+f*g*a*b*c*d+g*a*b*c*d*e",
        "a*b*c*d*e*f*g-1" };
    const ulong primes[] = { 32003, 2147483629UL, UWORD(4294967311) };   /* dense / sparse D / two words */
    printf("  dense kernel: %s\n", gb_dense_kernel_name());
    for (int sys = 0; sys < 2; sys++)
        for (int k = 0; k < 3; k++) {
            const char* const* P = sys ? c7 : k7;
            int n = sys ? 7 : 9;
            const char** V = sys ? c7v : k7v;
            ulong t0, b0, t, b;
            mp_parallel_set_cap(1);
            f4_traced_run(P, n, V, n, primes[k], &t0, &b0);
            long par0 = gb_f4_parallel_rounds();
            const long caps[] = { 2, 8 };
            for (int c = 0; c < 2; c++) {
                mp_parallel_set_cap(caps[c]);
                f4_traced_run(P, n, V, n, primes[k], &t, &b);
                ASSERT(t == t0 && b == b0);
            }
            ASSERT(gb_f4_parallel_rounds() > par0);     /* the threaded path ran */
            const char* kernels[] = { "scalar", "sparse" };
            for (int q = 0; q < 2; q++) {
                setenv("MATHILDA_GB_KERNEL", kernels[q], 1); gb_dense_kernel_reset();
                f4_traced_run(P, n, V, n, primes[k], &t, &b);
                ASSERT(t == t0 && b == b0);
            }
            unsetenv("MATHILDA_GB_KERNEL"); gb_dense_kernel_reset();
            setenv("MATHILDA_GB_THREADS", "off", 1);
            f4_traced_run(P, n, V, n, primes[k], &t, &b);
            ASSERT(t == t0 && b == b0);
            unsetenv("MATHILDA_GB_THREADS");
        }
    mp_parallel_set_cap(0);
    /* the two dense kernels on random rows, entry for entry */
    ulong p = 2147483629UL, p2 = p * p;
    flint_rand_t st; flint_rand_init(st);
    for (int r = 0; r < 200; r++) {
        int64_t len = 1 + (int64_t)n_randint(st, 300);
        uint64_t* a = flint_malloc((size_t)len * sizeof(uint64_t));
        uint64_t* a2 = flint_malloc((size_t)len * sizeof(uint64_t));
        uint32_t* v = flint_malloc((size_t)len * sizeof(uint32_t));
        for (int64_t j = 0; j < len; j++) { a[j] = a2[j] = n_randint(st, p2); v[j] = (uint32_t)n_randint(st, p); }
        uint64_t x = n_randint(st, p);
        setenv("MATHILDA_GB_KERNEL", "scalar", 1); gb_dense_kernel_reset();
        gb_dense_axpy(a, v, len, x, p2);
        unsetenv("MATHILDA_GB_KERNEL"); gb_dense_kernel_reset();
        gb_dense_axpy(a2, v, len, x, p2);
        ASSERT(memcmp(a, a2, (size_t)len * sizeof(uint64_t)) == 0);
        for (int64_t j = 0; j < len; j++) ASSERT(a[j] < p2);
        flint_free(a); flint_free(a2); flint_free(v);
    }
    flint_rand_clear(st);
    /* Automatic, F4 and Buchberger agree at 1 and 8 threads (GroebnerBasis) */
    mp_parallel_set_cap(8);
    check_true("Module[{s = katsura[7]}, GroebnerBasis[First[s], Last[s], MonomialOrder -> DegreeReverseLexicographic,"
               " Method -> \"F4\", Modulus -> 32003] === GroebnerBasis[First[s], Last[s],"
               " MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\", Modulus -> 32003]]");
    /* an abort with the workers running holds nothing (0.02 s: on an idle
     * machine katsura-8 finishes in about 0.05 s at eight threads) */
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[First[katsura[8]], Last[katsura[8]],"
                               " MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\", Modulus -> 32003], 0.02]");
    mp_parallel_set_cap(0);
}

/* The reduction kernel for p < 2^31 (G3.3): the delayed-reduction kernel
 * (acc += (p - x) * pivot, reduced every dlim pivot rows) and the dense
 * tails (AVX2) against the borrow kernel and against a plain reduction
 * with nmod arithmetic, row by row, on random matrices.  The primes: 2, 3,
 * 7, 65521, 67108859 (just below 2^26, dlim 4095: a row of 4800 pivots
 * crosses the threshold by itself), 268435399 and 2147483629 (the borrow
 * kernel with tails; with a cap, the delayed kernel, at dlim 3 just below
 * 2^31), 4294967291
 * (one word, past 2^31: neither) and a two-word prime.  Caps of 1, 2 and 7
 * force a normalisation every few pivots at every prime.  Then through the
 * engines: F4's trace and basis, F5 and the hybrid, with every combination. */
typedef struct { ulong** cf; uint32_t** cf32; uint32_t** col; slong* len; slong* cmax; } KRows;

/* A random pivot set: n pivots over nc columns, each monic, leading in a
 * distinct column, its other entries right of the lead (ascending); a third
 * of them carry a long dense-ish run at the right end (tail candidates). */
static slong* kernel_pivots(flint_rand_t st, ulong p, slong nc, slong n, KRows* P) {
    slong* prow = flint_malloc((size_t)nc * sizeof(slong));
    for (slong c = 0; c < nc; c++) prow[c] = -1;
    P->cf = flint_calloc((size_t)n, sizeof(ulong*)); P->cf32 = flint_calloc((size_t)n, sizeof(uint32_t*));
    P->col = flint_calloc((size_t)n, sizeof(uint32_t*));
    P->len = flint_calloc((size_t)n, sizeof(slong)); P->cmax = flint_calloc((size_t)n, sizeof(slong));
    char* mark = flint_calloc((size_t)nc, 1);
    for (slong r = 0; r < n; r++) {
        slong lead;
        do lead = (slong)n_randint(st, (ulong)(nc - nc / 8)); while (prow[lead] >= 0);
        prow[lead] = r;
        memset(mark, 0, (size_t)nc);
        mark[lead] = 1;
        slong k = 1 + (slong)n_randint(st, 40);
        if (lead < nc - 1)
            for (slong i = 0; i < k; i++) mark[lead + 1 + (slong)n_randint(st, (ulong)(nc - lead - 1))] = 1;
        if (r % 3 == 0) {                       /* a dense run at the right end */
            slong s0 = nc - 1 - (slong)n_randint(st, (ulong)(nc / 4));
            if (s0 <= lead) s0 = lead + 1;
            for (slong c = s0; c < nc; c++) if (n_randint(st, 3)) mark[c] = 1;
        }
        slong len = 0;
        for (slong c = lead; c < nc; c++) len += mark[c];
        P->cf[r] = flint_malloc((size_t)len * sizeof(ulong));
        P->cf32[r] = flint_malloc((size_t)len * sizeof(uint32_t));
        P->col[r] = flint_malloc((size_t)len * sizeof(uint32_t));
        slong q = 0;
        for (slong c = lead; c < nc; c++) {
            if (!mark[c]) continue;
            P->col[r][q] = (uint32_t)c;
            P->cf[r][q] = c == lead ? 1 : n_randint(st, p);     /* zeros allowed, as in a replay */
            P->cf32[r][q] = (uint32_t)P->cf[r][q];
            q++;
        }
        P->len[r] = len; P->cmax[r] = P->col[r][len - 1];
    }
    flint_free(mark);
    return prow;
}

/* Reduce row (dense residues v[0..nc)) with the kernel under the current
 * settings; the extracted monic row in *rc/*rcol/*rl (rl 0: zero). */
static void kernel_reduce(nmod_t mod, const slong* prow, const KRows* P, slong n, slong nc,
                          const ulong* v, ulong** rc, uint32_t** rcol, slong* rl, int* tails) {
    GbMat X; memset(&X, 0, sizeof X);
    int small = mod.n < (UWORD(1) << 32);
    gb_mat_set_mod(&X, mod, small);
    X.prow = (slong*)prow; X.cf = P->cf; X.cf32 = small ? P->cf32 : NULL;
    X.col = P->col; X.len = P->len; X.cmax = P->cmax;
    gb_mat_tails_alloc(&X, n);
    for (slong r = 0; r < n; r++) gb_mat_tail(&X, r);
    if (X.dt) for (slong r = 0; r < n; r++) if (X.dt[r]) (*tails)++;
    ulong* acc = flint_calloc((size_t)(2 * nc), sizeof(ulong));
    slong first = nc, last = -1, k = 0;
    for (slong c = 0; c < nc; c++) if (v[c]) { if (c < first) first = c; last = c; k++; }
    ulong* cf = flint_malloc((size_t)(k ? k : 1) * sizeof(ulong));
    uint32_t* col = flint_malloc((size_t)(k ? k : 1) * sizeof(uint32_t));
    k = 0;
    for (slong c = 0; c < nc; c++) if (v[c]) { cf[k] = v[c]; col[k] = (uint32_t)c; k++; }
    gb_mat_load(&X, acc, cf, col, k);
    *rl = 0; *rc = NULL; *rcol = NULL;
    if (k) {
        slong nnz;
        slong lead = gb_mat_reduce(&X, acc, first, &last, &nnz);
        if (lead >= 0) {
            uint32_t* c32 = NULL;
            gb_mat_extract(&X, acc, first, lead, last, nnz, rc, &c32, rcol, rl);
            flint_free(c32);
        }
    }
    for (slong c = 0; c < 2 * nc; c++) ASSERT(acc[c] == 0);      /* left clean */
    flint_free(acc); flint_free(cf); flint_free(col);
    gb_mat_tails_free(&X, n);
}

static void test_delayed_reduction_kernel(void) {
    const ulong primes[] = { 2, 3, 7, 65521, 67108859, 268435399, 2147483629UL, UWORD(4294967291),
                             UWORD(4611686018427388039) };
    const ulong pcross = 67108859;
    const ulong caps[] = { 0, 1, 2, 7 };
    flint_rand_t st; flint_rand_init(st);
    /* dlim by prime: huge at 16 bits, 4095 just below 2^26, none above */
    {
        nmod_t m; GbMat X;
        nmod_init(&m, 65521); gb_mat_set_mod(&X, m, 1); ASSERT(X.dlim > UWORD(4000000000));
        nmod_init(&m, 67108859); gb_mat_set_mod(&X, m, 1); ASSERT(X.dlim == 4095);
        nmod_init(&m, 268435399); gb_mat_set_mod(&X, m, 1); ASSERT(X.dlim == 0);
        nmod_init(&m, 2147483629UL); gb_mat_set_mod(&X, m, 1); ASSERT(X.dlim == 0);
        gb_mat_delay_cap(3);
        gb_mat_set_mod(&X, m, 1); ASSERT(X.dlim == 3);         /* the true bound, (2^64 - p^2)/(p - 1)^2 */
        gb_mat_delay_cap(0);
        nmod_init(&m, UWORD(4294967291)); gb_mat_set_mod(&X, m, 1); ASSERT(X.dlim == 0);
    }
    long rows = 0, crossed = 0;
    for (int ip = 0; ip < 9; ip++) {
        ulong p = primes[ip];
        nmod_t mod; nmod_init(&mod, p);
        slong nc = p == pcross ? 6000 : 1200, n = p == pcross ? 4800 : 900;
        KRows P;
        slong* prow = kernel_pivots(st, p, nc, n, &P);
        int tails_seen = 0;
        for (int r = 0; r < 12; r++) {
            /* a long row: entries in most pivot columns, so hundreds of
             * pivots apply (past dlim 255 at the 28-bit prime) */
            ulong* v = flint_calloc((size_t)nc, sizeof(ulong));
            slong dens = r < 4 ? 2 : (r < 8 ? 10 : 1);
            for (slong c = 0; c < nc; c++) if (n_randint(st, (ulong)dens) == 0) v[c] = n_randint(st, p);
            /* the plain reduction: residues, every pivot applied as reached */
            ulong* w = flint_malloc((size_t)nc * sizeof(ulong));
            memcpy(w, v, (size_t)nc * sizeof(ulong));
            slong napp = 0, lead0 = -1;
            for (slong c = 0; c < nc; c++) {
                if (!w[c]) continue;
                if (prow[c] < 0) { if (lead0 < 0) lead0 = c; continue; }
                slong pr = prow[c]; ulong x = w[c];
                for (slong t = 0; t < P.len[pr]; t++)
                    w[P.col[pr][t]] = nmod_sub(w[P.col[pr][t]], nmod_mul(x, P.cf[pr][t], mod), mod);
                napp++;
            }
            if (p == pcross && napp > 4095) crossed++;       /* past its dlim, unforced */
            ulong* rc0; uint32_t* rcol0; slong rl0;
            setenv("MATHILDA_GB_DELAY", "off", 1); setenv("MATHILDA_GB_TAILS", "off", 1);
            int tdummy = 0;
            kernel_reduce(mod, prow, &P, n, nc, v, &rc0, &rcol0, &rl0, &tdummy);
            unsetenv("MATHILDA_GB_DELAY"); unsetenv("MATHILDA_GB_TAILS");
            /* the borrow kernel against the plain reduction */
            if (lead0 < 0) ASSERT(rl0 == 0);
            else {
                ASSERT(rl0 > 0 && (slong)rcol0[0] == lead0);
                ulong inv = n_invmod(w[lead0], p);
                slong q = 0;
                for (slong c = lead0; c < nc; c++) {
                    if (!w[c]) continue;
                    ASSERT(q < rl0 && (slong)rcol0[q] == c && rc0[q] == nmod_mul(w[c], inv, mod));
                    q++;
                }
                ASSERT(q == rl0);
            }
            /* every kernel setting against the borrow kernel, word for word */
            for (int ic = 0; ic < 4; ic++)
                for (int tl = 0; tl < 2; tl++)
                    for (int kk = 0; kk < 2; kk++) {
                        gb_mat_delay_cap(caps[ic]);
                        if (!tl) setenv("MATHILDA_GB_TAILS", "off", 1);
                        if (kk) { setenv("MATHILDA_GB_KERNEL", "scalar", 1); gb_dense_kernel_reset(); }
                        ulong* rc; uint32_t* rcol; slong rl;
                        kernel_reduce(mod, prow, &P, n, nc, v, &rc, &rcol, &rl, &tails_seen);
                        unsetenv("MATHILDA_GB_TAILS");
                        if (kk) { unsetenv("MATHILDA_GB_KERNEL"); gb_dense_kernel_reset(); }
                        ASSERT(rl == rl0);
                        if (rl) {
                            ASSERT(memcmp(rc, rc0, (size_t)rl * sizeof(ulong)) == 0);
                            ASSERT(memcmp(rcol, rcol0, (size_t)rl * sizeof(uint32_t)) == 0);
                        }
                        flint_free(rc); flint_free(rcol);
                        rows++;
                    }
            gb_mat_delay_cap(0);
            flint_free(rc0); flint_free(rcol0); flint_free(v); flint_free(w);
        }
        /* tails are built exactly when p < 2^31 */
        if (p < (UWORD(1) << 31)) ASSERT(tails_seen > 0); else ASSERT(tails_seen == 0);
        for (slong r = 0; r < n; r++) { flint_free(P.cf[r]); flint_free(P.cf32[r]); flint_free(P.col[r]); }
        flint_free(P.cf); flint_free(P.cf32); flint_free(P.col); flint_free(P.len); flint_free(P.cmax);
        flint_free(prow);
    }
    printf("  kernel: %ld rows compared; %ld rows at 67108859 cross its dlim unforced\n", rows, crossed);
    ASSERT(crossed > 0);
    /* the dense update kernels, AVX2 against scalar */
    for (int r = 0; r < 200; r++) {
        ulong p = r & 1 ? 2147483629UL : 65521;
        int64_t len = 1 + (int64_t)n_randint(st, 300);
        uint64_t* a = flint_malloc((size_t)len * sizeof(uint64_t));
        uint64_t* a2 = flint_malloc((size_t)len * sizeof(uint64_t));
        uint32_t* v = flint_malloc((size_t)len * sizeof(uint32_t));
        uint32_t* cl = flint_malloc((size_t)len * sizeof(uint32_t));
        for (int64_t j = 0; j < len; j++) { a[j] = a2[j] = n_randint(st, p * p); v[j] = (uint32_t)n_randint(st, p); cl[j] = (uint32_t)(len - 1 - j); }
        uint64_t x = n_randint(st, p);
        setenv("MATHILDA_GB_KERNEL", "scalar", 1); gb_dense_kernel_reset();
        gb_dense_addmul(a, v, len, x); gb_sparse_addmul(a, cl, v, len, x);
        unsetenv("MATHILDA_GB_KERNEL"); gb_dense_kernel_reset();
        gb_dense_addmul(a2, v, len, x); gb_sparse_addmul(a2, cl, v, len, x);
        ASSERT(memcmp(a, a2, (size_t)len * sizeof(uint64_t)) == 0);
        flint_free(a); flint_free(a2); flint_free(v); flint_free(cl);
    }
    flint_rand_clear(st);
    /* through the engines: F4's trace and basis (cyclic-6, katsura-6) with
     * every kernel setting, at one and four threads */
    const char* c6v[] = { "a", "b", "c", "d", "e", "f" };
    const char* c6[] = { "a+b+c+d+e+f", "a*b+b*c+c*d+d*e+e*f+f*a", "a*b*c+b*c*d+c*d*e+d*e*f+e*f*a+f*a*b",
        "a*b*c*d+b*c*d*e+c*d*e*f+d*e*f*a+e*f*a*b+f*a*b*c",
        "a*b*c*d*e+b*c*d*e*f+c*d*e*f*a+d*e*f*a*b+e*f*a*b*c+f*a*b*c*d", "a*b*c*d*e*f-1" };
    const ulong ep[] = { 7, 65521, 67108859, 2147483629UL };
    for (int k = 0; k < 4; k++) {
        ulong t0, b0, t, b;
        setenv("MATHILDA_GB_DELAY", "off", 1); setenv("MATHILDA_GB_TAILS", "off", 1);
        mp_parallel_set_cap(1);
        f4_traced_run(c6, 6, c6v, 6, ep[k], &t0, &b0);
        unsetenv("MATHILDA_GB_DELAY"); unsetenv("MATHILDA_GB_TAILS");
        for (int ic = 0; ic < 4; ic++)
            for (int th = 0; th < 2; th++) {
                gb_mat_delay_cap(caps[ic]);
                mp_parallel_set_cap(th ? 4 : 1);
                f4_traced_run(c6, 6, c6v, 6, ep[k], &t, &b);
                ASSERT(t == t0 && b == b0);
            }
        gb_mat_delay_cap(0);
    }
    mp_parallel_set_cap(0);
    /* F5, the hybrid and F4 through GroebnerBasis: the borrow kernel's basis */
    const char* calls[] = {
        "GroebnerBasis[First[katsura[6]], Last[katsura[6]], MonomialOrder -> DegreeReverseLexicographic, Method -> \"F5\", Modulus -> 65521]",
        "GroebnerBasis[First[cyclic[6]], Last[cyclic[6]], MonomialOrder -> DegreeReverseLexicographic, Modulus -> 268435399]",
        "GroebnerBasis[First[katsura[6]], Last[katsura[6]], MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\", Modulus -> 2147483629]",
        "GroebnerBasis[First[cyclic[5]], Last[cyclic[5]], Modulus -> 3]",
        "GroebnerBasis[First[katsura[5]], Last[katsura[5]], MonomialOrder -> DegreeReverseLexicographic, Method -> {Automatic, \"Certify\" -> False}]",
        NULL };
    for (int i = 0; calls[i]; i++) {
        setenv("MATHILDA_GB_DELAY", "off", 1); setenv("MATHILDA_GB_TAILS", "off", 1);
        char* ref = eval_str(calls[i]);
        unsetenv("MATHILDA_GB_DELAY"); unsetenv("MATHILDA_GB_TAILS");
        for (int ic = 0; ic < 4; ic++) {
            gb_mat_delay_cap(caps[ic]);
            char* got = eval_str(calls[i]);
            ASSERT_STR_EQ(got, ref);
            free(got);
        }
        gb_mat_delay_cap(0);
        free(ref);
    }
}

/* The final interreduction (G3.8): the one-matrix path and the heap path it
 * replaced (MATHILDA_GB_INTERREDUCE=heap) give the same reduced basis, word
 * for word -- on a Groebner basis padded with many redundant elements
 * (scaled copies, multiples, sums of multiples: every one in the ideal, so
 * the set is still a Groebner basis), at a one-word, a two-word and a tiny
 * prime, and through GroebnerBasis (F4, F5, the hybrid, Lex, over Q), at 1
 * and 8 threads. */
static ulong ir_hash(nmod_mpoly_struct* G, slong ng, const nmod_mpoly_ctx_t ctx) {
    ulong h = (ulong)ng;
    for (slong i = 0; i < ng; i++) {
        for (slong t = 0; t < G[i].length; t++) {
            h = h * UWORD(1000003) + G[i].coeffs[t];
            ulong ex[8];
            nmod_mpoly_get_term_exp_ui(ex, G + i, t, ctx);
            for (slong v = 0; v < ctx->minfo->nvars; v++) h = h * UWORD(131) + ex[v];
        }
    }
    return h;
}

static void test_final_interreduction(void) {
    const char* kv[] = { "x0", "x1", "x2", "x3", "x4", "x5" };
    const char* k5[] = {
        "x0^2+2*x1^2+2*x2^2+2*x3^2+2*x4^2+2*x5^2-x0",
        "2*x0*x1+2*x1*x2+2*x2*x3+2*x3*x4+2*x4*x5-x1",
        "2*x0*x2+x1^2+2*x1*x3+2*x2*x4+2*x3*x5-x2",
        "2*x0*x3+2*x1*x2+2*x1*x4+2*x2*x5-x3",
        "2*x0*x4+2*x1*x3+2*x1*x5+x2^2-x4",
        "x0+2*x1+2*x2+2*x3+2*x4+2*x5-1" };
    const ulong primes[] = { 32003, UWORD(4294967311), 7 };
    for (int k = 0; k < 3; k++) {
        nmod_mpoly_ctx_t ctx; nmod_mpoly_ctx_init(ctx, 6, ORD_DEGREVLEX, primes[k]);
        nmod_mpoly_struct F[6];
        for (int i = 0; i < 6; i++) {
            nmod_mpoly_init(F + i, ctx);
            ASSERT(nmod_mpoly_set_str_pretty(F + i, k5[i], kv, ctx) == 0);
        }
        nmod_mpoly_struct* G = NULL; slong ng = 0; int e = 0;
        ASSERT(gb_f4_nmod(F, 6, ctx, &G, &ng, &e));
        ulong h0 = ir_hash(G, ng, ctx);
        /* the padded basis: G, then 3 g, x_v g, x_v g_i + 5 x_w g_j + g_l */
        slong nr = 0, cr = 4 * ng + 8;
        nmod_mpoly_struct* R = flint_malloc((size_t)cr * sizeof(nmod_mpoly_struct));
        nmod_mpoly_t xv, a, b;
        nmod_mpoly_init(xv, ctx); nmod_mpoly_init(a, ctx); nmod_mpoly_init(b, ctx);
        for (slong i = 0; i < ng; i++) {
            nmod_mpoly_init(R + nr, ctx); nmod_mpoly_scalar_mul_ui(R + nr, G + ng - 1 - i, 3, ctx); nr++;
            nmod_mpoly_gen(xv, (slong)(i % 6), ctx);
            nmod_mpoly_init(R + nr, ctx); nmod_mpoly_mul(R + nr, xv, G + i, ctx); nr++;
            nmod_mpoly_mul(a, xv, G + i, ctx);
            nmod_mpoly_gen(xv, (slong)((i + 2) % 6), ctx);
            nmod_mpoly_mul(b, xv, G + (i + 1) % ng, ctx);
            nmod_mpoly_scalar_mul_ui(b, b, 5, ctx);
            nmod_mpoly_add(a, a, b, ctx);
            nmod_mpoly_add(a, a, G + (i + 3) % ng, ctx);
            nmod_mpoly_init(R + nr, ctx); nmod_mpoly_set(R + nr, a, ctx); nr++;
        }
        for (slong i = 0; i < ng; i++) { nmod_mpoly_init(R + nr, ctx); nmod_mpoly_set(R + nr, G + i, ctx); nr++; }
        nmod_mpoly_clear(xv, ctx); nmod_mpoly_clear(a, ctx); nmod_mpoly_clear(b, ctx);
        for (int mode = 0; mode < 2; mode++) {
            if (mode) setenv("MATHILDA_GB_INTERREDUCE", "heap", 1);
            for (int c = 0; c < 2; c++) {
                mp_parallel_set_cap(c ? 8 : 1);
                nmod_mpoly_struct* H = NULL; slong nh = 0; int e2 = 0;
                ASSERT(gb_f4_reduce_nmod(R, nr, ctx, &H, &nh, &e2));
                ASSERT(nh == ng);
                ASSERT(ir_hash(H, nh, ctx) == h0);
                for (slong i = 0; i < nh; i++) ASSERT(nmod_mpoly_equal(H + i, G + i, ctx));
                for (slong i = 0; i < nh; i++) nmod_mpoly_clear(H + i, ctx);
                flint_free(H);
            }
            unsetenv("MATHILDA_GB_INTERREDUCE");
        }
        mp_parallel_set_cap(0);
        for (slong i = 0; i < nr; i++) nmod_mpoly_clear(R + i, ctx);
        flint_free(R);
        for (slong i = 0; i < ng; i++) nmod_mpoly_clear(G + i, ctx);
        flint_free(G);
        for (int i = 0; i < 6; i++) nmod_mpoly_clear(F + i, ctx);
        nmod_mpoly_ctx_clear(ctx);
    }
    /* through GroebnerBasis: the matrix path against the heap path */
    const char* calls[] = {
        "GroebnerBasis[First[katsura[6]], Last[katsura[6]], MonomialOrder -> DegreeReverseLexicographic, Modulus -> 32003]",
        "GroebnerBasis[First[cyclic[6]], Last[cyclic[6]], MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\", Modulus -> 32003]",
        "GroebnerBasis[First[katsura[5]], Last[katsura[5]], MonomialOrder -> DegreeReverseLexicographic, Method -> \"F5\", Modulus -> 7]",
        "GroebnerBasis[First[katsura[5]], Last[katsura[5]], MonomialOrder -> DegreeReverseLexicographic, Modulus -> 4294967311]",
        "GroebnerBasis[First[cyclic[5]], Last[cyclic[5]], Modulus -> 32003]",
        "GroebnerBasis[First[katsura[5]], Last[katsura[5]], MonomialOrder -> DegreeReverseLexicographic]",
        "GroebnerBasis[First[cyclic[5]], Last[cyclic[5]]]",
        NULL };
    for (int i = 0; calls[i]; i++) {
        char* a = eval_str(calls[i]);
        setenv("MATHILDA_GB_INTERREDUCE", "heap", 1);
        char* b = eval_str(calls[i]);
        unsetenv("MATHILDA_GB_INTERREDUCE");
        mp_parallel_set_cap(8);
        char* c = eval_str(calls[i]);
        mp_parallel_set_cap(0);
        if (strcmp(a, b) != 0 || strcmp(a, c) != 0) fprintf(stdout, "FAIL: %s\n", calls[i]);
        ASSERT_STR_EQ(a, b);
        ASSERT_STR_EQ(a, c);
        free(a); free(b); free(c);
    }
    assert_eval_leak_free("GroebnerBasis[First[katsura[5]], Last[katsura[5]], "
                          "MonomialOrder -> DegreeReverseLexicographic, Modulus -> 32003]");
    assert_eval_leak_free("GroebnerBasis[First[cyclic[5]], Last[cyclic[5]], "
                          "MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\", Modulus -> 4294967311]");
    /* an abort inside the final interreduction's matrix holds nothing */
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[First[katsura[8]], Last[katsura[8]],"
                               " MonomialOrder -> DegreeReverseLexicographic, Modulus -> 32003], 0.01]");
}

/* Over Q, "F5" is the multimodular route with F5 at every prime; its
 * certificate is engine-independent.  A form neither F4 nor F5 covers warns. */
/* F4's learn-and-replay trace (G3.4: gb_f4_nmod_learn / _replay, the images
 * of the multimodular lift over Q).
 *  - The learning run is F4's run: the same basis.
 *  - A replay at another prime is the basis F4 computes there, element for
 *    element, at several primes of every word size (31-bit, 62-bit, small),
 *    and the same for 1, 2 and 8 worker threads.
 *  - At small primes some predictions fail (a pivot the learning prime had
 *    vanishes): the replay says so (-1) and holds nothing; whenever it does
 *    not fail, and F4 at that prime has the learned leading monomials, the
 *    two bases are equal.
 *  - In the lift, replays forced to fail (gb_flint_trace_inject_failures)
 *    are recomputed and the basis is unchanged, certified and unproven. */
static nmod_mpoly_struct* tr_parse(const char* const* polys, int n, const char** vn, nmod_mpoly_ctx_t ctx) {
    nmod_mpoly_struct* F = flint_malloc((size_t)n * sizeof(nmod_mpoly_struct));
    for (int i = 0; i < n; i++) {
        nmod_mpoly_init(F + i, ctx);
        ASSERT(nmod_mpoly_set_str_pretty(F + i, polys[i], vn, ctx) == 0);
    }
    return F;
}
static void tr_free(nmod_mpoly_struct* G, slong n, nmod_mpoly_ctx_t ctx) {
    for (slong i = 0; i < n; i++) nmod_mpoly_clear(G + i, ctx);
    flint_free(G);
}
static int tr_equal(const nmod_mpoly_struct* A, slong na, const nmod_mpoly_struct* B, slong nb,
                    const nmod_mpoly_ctx_t ctx) {
    if (na != nb) return 0;
    for (slong i = 0; i < na; i++) if (!nmod_mpoly_equal(A + i, B + i, ctx)) return 0;
    return 1;
}
static int tr_same_lms(const nmod_mpoly_struct* A, slong na, const nmod_mpoly_struct* B, slong nb,
                       const nmod_mpoly_ctx_t ctx) {
    if (na != nb) return 0;
    slong nv = ctx->minfo->nvars;
    ulong* ea = flint_malloc((size_t)nv * sizeof(ulong)); ulong* eb = flint_malloc((size_t)nv * sizeof(ulong));
    int same = 1;
    for (slong i = 0; i < na && same; i++) {
        nmod_mpoly_get_term_exp_ui(ea, A + i, 0, ctx);
        nmod_mpoly_get_term_exp_ui(eb, B + i, 0, ctx);
        same = memcmp(ea, eb, (size_t)nv * sizeof(ulong)) == 0;
    }
    flint_free(ea); flint_free(eb);
    return same;
}

/* Learn at p0, then replay at each of primes[]; returns the number of
 * replays that reported a failed prediction. */
static int tr_check_system(const char* const* polys, int n, const char** vn, int nv, ulong p0,
                           const ulong* primes, int np, int must_replay) {
    nmod_mpoly_ctx_t c0; nmod_mpoly_ctx_init(c0, nv, ORD_DEGREVLEX, p0);
    nmod_mpoly_struct* F0 = tr_parse(polys, n, vn, c0);
    nmod_mpoly_struct *G0 = NULL, *D0 = NULL; slong ng0 = 0, nd0 = 0; int e = 0;
    GbF4Trace* T = NULL;
    ASSERT(gb_f4_nmod_learn(F0, n, c0, &G0, &ng0, &e, &T) == 1);
    ASSERT(T != NULL && gb_f4_trace_bytes(T) > 0);
    ASSERT(gb_f4_nmod(F0, n, c0, &D0, &nd0, &e) == 1);
    ASSERT(tr_equal(G0, ng0, D0, nd0, c0));                 /* learning is F4's run */
    int missed = 0;
    for (int k = 0; k < np; k++) {
        nmod_mpoly_ctx_t c; nmod_mpoly_ctx_init(c, nv, ORD_DEGREVLEX, primes[k]);
        nmod_mpoly_struct* F = tr_parse(polys, n, vn, c);
        nmod_mpoly_struct *G = NULL, *D = NULL; slong ng = 0, nd = 0;
        int r = gb_f4_nmod_replay(T, F, n, c, &G, &ng, &e);
        ASSERT(gb_f4_nmod(F, n, c, &D, &nd, &e) == 1);
        if (r == 1) {
            if (tr_same_lms(G, ng, G0, ng0, c) && tr_same_lms(D, nd, G0, ng0, c)) ASSERT(tr_equal(G, ng, D, nd, c));
            tr_free(G, ng, c);
        } else {
            ASSERT(r == -1 && G == NULL && ng == 0);
            ASSERT(!must_replay);
            missed++;
        }
        tr_free(D, nd, c);
        for (int i = 0; i < n; i++) nmod_mpoly_clear(F + i, c);
        flint_free(F);
        nmod_mpoly_ctx_clear(c);
    }
    gb_f4_trace_free(T);
    tr_free(G0, ng0, c0); tr_free(D0, nd0, c0);
    for (int i = 0; i < n; i++) nmod_mpoly_clear(F0 + i, c0);
    flint_free(F0);
    nmod_mpoly_ctx_clear(c0);
    return missed;
}

static void test_f4_trace_replay(void) {
    const char* k7v[] = { "x0", "x1", "x2", "x3", "x4", "x5", "x6" };
    const char* k7[] = {
        "x0^2+2*x1^2+2*x2^2+2*x3^2+2*x4^2+2*x5^2+2*x6^2-x0",
        "2*x0*x1+2*x1*x2+2*x2*x3+2*x3*x4+2*x4*x5+2*x5*x6-x1",
        "2*x0*x2+x1^2+2*x1*x3+2*x2*x4+2*x3*x5+2*x4*x6-x2",
        "2*x0*x3+2*x1*x2+2*x1*x4+2*x2*x5+2*x3*x6-x3",
        "2*x0*x4+2*x1*x3+2*x1*x5+x2^2+2*x2*x6-x4",
        "2*x0*x5+2*x1*x4+2*x1*x6+2*x2*x3-x5",
        "x0+2*x1+2*x2+2*x3+2*x4+2*x5+2*x6-1" };
    const char* c6v[] = { "a", "b", "c", "d", "e", "f" };
    const char* c6[] = { "a+b+c+d+e+f", "a*b+b*c+c*d+d*e+e*f+f*a", "a*b*c+b*c*d+c*d*e+d*e*f+e*f*a+f*a*b",
        "a*b*c*d+b*c*d*e+c*d*e*f+d*e*f*a+e*f*a*b+f*a*b*c",
        "a*b*c*d*e+b*c*d*e*f+c*d*e*f*a+d*e*f*a*b+e*f*a*b*c+f*a*b*c*d", "a*b*c*d*e*f-1" };
    /* a system whose coefficients make small primes unlucky for the trace */
    const char* uv[] = { "x", "y", "z" };
    /* (a zero at (1, 1, 1): a proper ideal) */
    const char* us[] = { "x^2+3*y*z-5*x+1", "y^2-11*x*z+13*y-3", "z^2+17*x*y-19*z+1" };
    const ulong big[] = { 2147483647UL, 2147483587UL, 1073741827UL, UWORD(4611686018427388039),
                          UWORD(4611686018427388093), 65521, 32003 };
    const ulong p31 = 2147483629UL, p62 = UWORD(4611686018427387847);
    /* 1-2: replays at the large primes never miss, and equal F4 */
    ASSERT(tr_check_system(k7, 7, k7v, 7, p31, big, 7, 1) == 0);
    ASSERT(tr_check_system(k7, 7, k7v, 7, p62, big, 7, 1) == 0);
    ASSERT(tr_check_system(c6, 6, c6v, 6, p31, big, 7, 1) == 0);
    ASSERT(tr_check_system(us, 3, uv, 3, p31, big, 7, 1) == 0);
    /* 3: the small primes: some miss (an engineered unlucky prime for the
     * trace), none holds anything, every successful one is F4's basis */
    ulong small[160]; int ns = 0;
    for (ulong q = 3; ns < 160; q = n_nextprime(q, 1)) small[ns++] = q;
    int missed = tr_check_system(us, 3, uv, 3, p31, small, ns, 0);
    printf("  trace replays at %d small primes: %d missed\n", ns, missed);
    /* engineered: the S-polynomial y f1 - x f2 = 38 y^2 - x z leads in y^2
     * at the learning prime and in x z mod 19 (and mod 2) */
    const char* es[] = { "x^2+38*y", "x*y+z", "z^2+y-3" };
    const ulong e19[] = { 19 };
    ASSERT(tr_check_system(es, 3, uv, 3, p31, e19, 1, 0) == 1);
    missed = tr_check_system(es, 3, uv, 3, p31, small, ns, 0);
    printf("  engineered system at %d small primes: %d missed\n", ns, missed);
    ASSERT(missed >= 1);
    missed = tr_check_system(k7, 7, k7v, 7, p31, small, 40, 0);
    printf("  katsura-6 at 40 small primes: %d missed\n", missed);
    /* 4: the replay is the same for 1, 2 and 8 threads */
    {
        nmod_mpoly_ctx_t c0, c; nmod_mpoly_ctx_init(c0, 7, ORD_DEGREVLEX, p31);
        nmod_mpoly_ctx_init(c, 7, ORD_DEGREVLEX, 2147483647UL);
        nmod_mpoly_struct* F0 = tr_parse(k7, 7, k7v, c0);
        nmod_mpoly_struct* F = tr_parse(k7, 7, k7v, c);
        nmod_mpoly_struct *G0 = NULL, *G = NULL, *R = NULL; slong ng0 = 0, ng = 0, nr = 0; int e = 0;
        GbF4Trace* T = NULL;
        ASSERT(gb_f4_nmod_learn(F0, 7, c0, &G0, &ng0, &e, &T) == 1);
        mp_parallel_set_cap(1);
        ASSERT(gb_f4_nmod_replay(T, F, 7, c, &R, &nr, &e) == 1);
        const long caps[] = { 2, 8 };
        for (int k = 0; k < 2; k++) {
            mp_parallel_set_cap(caps[k]);
            ASSERT(gb_f4_nmod_replay(T, F, 7, c, &G, &ng, &e) == 1);
            ASSERT(tr_equal(G, ng, R, nr, c));
            tr_free(G, ng, c);
        }
        mp_parallel_set_cap(0);
        /* a trace does not fit another shape */
        nmod_mpoly_ctx_t c3; nmod_mpoly_ctx_init(c3, 3, ORD_DEGREVLEX, 2147483647UL);
        nmod_mpoly_struct* U = tr_parse(us, 3, uv, c3);
        ASSERT(gb_f4_nmod_replay(T, U, 3, c3, &G, &ng, &e) == -1 && G == NULL);
        for (int i = 0; i < 3; i++) nmod_mpoly_clear(U + i, c3);
        flint_free(U); nmod_mpoly_ctx_clear(c3);
        gb_f4_trace_free(T);
        tr_free(G0, ng0, c0); tr_free(R, nr, c);
        for (int i = 0; i < 7; i++) { nmod_mpoly_clear(F0 + i, c0); nmod_mpoly_clear(F + i, c); }
        flint_free(F0); flint_free(F);
        nmod_mpoly_ctx_clear(c0); nmod_mpoly_ctx_clear(c);
    }
    /* 5: the lift (MonomialOrder -> DegreeReverseLexicographic, Method -> "F4": the multimodular route even for a system
     * the direct run over Q would finish): replays used, forced failures
     * recovered, the same basis as the Buchberger engine's */
    char* w = eval_str("trV = {x0, x1, x2, x3, x4, x5, x6}; "
                       "trRef = GroebnerBasis[abK6, trV, MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\"];");
    free(w);
    long r0 = gb_flint_trace_replays(), m0 = gb_flint_trace_misses();
    check_true("GroebnerBasis[abK6, trV, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\"] === trRef");
    check_true("GroebnerBasis[abK6, trV, MonomialOrder -> DegreeReverseLexicographic, Method -> {\"F4\", \"Certify\" -> False}] === trRef");
    ASSERT(gb_flint_trace_replays() > r0);
    for (int k = 1; k <= 3; k++) {
        gb_flint_trace_inject_failures(k);
        check_true("GroebnerBasis[abK6, trV, MonomialOrder -> DegreeReverseLexicographic, Method -> {\"F4\", \"Certify\" -> False}] === trRef");
        gb_flint_trace_inject_failures(k);
        check_true("GroebnerBasis[abK6, trV, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\"] === trRef");
    }
    gb_flint_trace_inject_failures(0);
    printf("  lift: %ld replays, %ld missed\n", gb_flint_trace_replays() - r0, gb_flint_trace_misses() - m0);
    ASSERT(gb_flint_trace_misses() >= m0 + 6);       /* at least one per call */
    check_true("GroebnerBasis[abC6, {a, b, c, d, e, f}, MonomialOrder -> DegreeReverseLexicographic, Method -> {\"F4\", \"Certify\" -> False}] === "
               "GroebnerBasis[abC6, {a, b, c, d, e, f}, MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\"]");
    check_true("GroebnerBasis[abC6, {a, b, c, d, e, f}, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\"] === "
               "GroebnerBasis[abC6, {a, b, c, d, e, f}, MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\"]");
    /* a trace over its cap (MATHILDA_GB_TRACE_MB=0) is not kept: the lift
     * goes on from scratch at 62-bit primes, the same basis */
    setenv("MATHILDA_GB_TRACE_MB", "0", 1);
    r0 = gb_flint_trace_replays();
    check_true("GroebnerBasis[abK6, trV, MonomialOrder -> DegreeReverseLexicographic, Method -> {\"F4\", \"Certify\" -> False}] === trRef");
    check_true("GroebnerBasis[abK6, trV, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\"] === trRef");
    ASSERT(gb_flint_trace_replays() == r0);
    unsetenv("MATHILDA_GB_TRACE_MB");
    /* leak-free: learning, replaying, missing */
    assert_eval_leak_free("GroebnerBasis[abK6, {x0, x1, x2, x3, x4, x5, x6}, MonomialOrder -> DegreeReverseLexicographic, Method -> {\"F4\", \"Certify\" -> False}]");
    assert_eval_leak_free("GroebnerBasis[abC6, {a, b, c, d, e, f}, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\"]");
    gb_flint_trace_inject_failures(1000000);
    assert_eval_leak_free("GroebnerBasis[abK6, {x0, x1, x2, x3, x4, x5, x6}, MonomialOrder -> DegreeReverseLexicographic, Method -> {\"F4\", \"Certify\" -> False}]");
    gb_flint_trace_inject_failures(0);
}

/* Row reuse (G3.2): the rows' monomials kept by (element, multiplier) and
 * read back when a later matrix builds the same row.  The matrices do not
 * change, so neither does anything downstream: F4's trace (every element it
 * adds, in order) and basis are the same with the cache off, on, and capped
 * at 1 MB (some rows kept, the rest built as before), at 1 and 4 threads and
 * at a tiny, a 16-bit, a 31-bit and a two-word prime; a learned trace has the
 * same size and replays to F4's basis; and F5, the hybrid, F4, Lex and the Q
 * routes (learn and replay, certified) return the same FullForm.  The cache
 * must also be used (rows read back), or the test would prove nothing. */
static void test_row_reuse(void) {
    const char* c6v[] = { "a", "b", "c", "d", "e", "f" };
    const char* c6[] = { "a+b+c+d+e+f", "a*b+b*c+c*d+d*e+e*f+f*a", "a*b*c+b*c*d+c*d*e+d*e*f+e*f*a+f*a*b",
        "a*b*c*d+b*c*d*e+c*d*e*f+d*e*f*a+e*f*a*b+f*a*b*c",
        "a*b*c*d*e+b*c*d*e*f+c*d*e*f*a+d*e*f*a*b+e*f*a*b*c+f*a*b*c*d", "a*b*c*d*e*f-1" };
    const char* k7v[] = { "x0", "x1", "x2", "x3", "x4", "x5", "x6" };
    const char* k7[] = {
        "x0^2+2*x1^2+2*x2^2+2*x3^2+2*x4^2+2*x5^2+2*x6^2-x0",
        "2*x0*x1+2*x1*x2+2*x2*x3+2*x3*x4+2*x4*x5+2*x5*x6-x1",
        "2*x0*x2+x1^2+2*x1*x3+2*x2*x4+2*x3*x5+2*x4*x6-x2",
        "2*x0*x3+2*x1*x2+2*x1*x4+2*x2*x5+2*x3*x6-x3",
        "2*x0*x4+2*x1*x3+2*x1*x5+x2^2+2*x2*x6-x4",
        "2*x0*x5+2*x1*x4+2*x1*x6+2*x2*x3-x5",
        "x0+2*x1+2*x2+2*x3+2*x4+2*x5+2*x6-1" };
    const ulong ep[] = { 7, 65521, 2147483629UL, UWORD(4294967311) };
    for (int sys = 0; sys < 2; sys++)
        for (int k = 0; k < 4; k++) {
            const char* const* P = sys ? k7 : c6;
            int n = sys ? 7 : 6;
            const char** V = sys ? k7v : c6v;
            ulong t0, b0, t, b;
            gb_rows_force(0); mp_parallel_set_cap(1);
            long h0 = gb_rows_hits();
            f4_traced_run(P, n, V, n, ep[k], &t0, &b0);
            ASSERT(gb_rows_hits() == h0);                   /* off is off */
            gb_rows_force(1);
            for (int cap = 0; cap < 2; cap++)
                for (int th = 0; th < 2; th++) {
                    if (cap) setenv("MATHILDA_GB_REUSE_MB", "1", 1);
                    mp_parallel_set_cap(th ? 4 : 1);
                    long h1 = gb_rows_hits();
                    f4_traced_run(P, n, V, n, ep[k], &t, &b);
                    unsetenv("MATHILDA_GB_REUSE_MB");
                    ASSERT(t == t0 && b == b0);
                    ASSERT(gb_rows_hits() > h1);            /* rows were read back */
                }
        }
    mp_parallel_set_cap(0);
    /* learn and replay: the same trace with the cache on and off, and the
     * replays equal F4 */
    {
        const ulong pr[] = { 2147483587UL, 1073741827UL, UWORD(4611686018427388039) };
        size_t bytes[2];
        for (int on = 0; on < 2; on++) {
            gb_rows_force(on);
            ASSERT(tr_check_system(k7, 7, k7v, 7, 2147483629UL, pr, 3, 1) == 0);
            nmod_mpoly_ctx_t c0; nmod_mpoly_ctx_init(c0, 7, ORD_DEGREVLEX, 2147483629UL);
            nmod_mpoly_struct* F0 = tr_parse(k7, 7, k7v, c0);
            nmod_mpoly_struct* G0 = NULL; slong ng0 = 0; int e = 0;
            GbF4Trace* T = NULL;
            ASSERT(gb_f4_nmod_learn(F0, 7, c0, &G0, &ng0, &e, &T) == 1 && T);
            bytes[on] = gb_f4_trace_bytes(T);
            gb_f4_trace_free(T);
            tr_free(G0, ng0, c0); tr_free(F0, 7, c0);
            nmod_mpoly_ctx_clear(c0);
        }
        ASSERT(bytes[0] == bytes[1]);
    }
    /* through GroebnerBasis: F5, the hybrid (F5 then F4), F4, Lex, over Q
     * (the learned trace and its replays; certified) */
    const char* calls[] = {
        "GroebnerBasis[First[katsura[7]], Last[katsura[7]], MonomialOrder -> DegreeReverseLexicographic, Method -> \"F5\", Modulus -> 65521]",
        "GroebnerBasis[First[cyclic[6]], Last[cyclic[6]], MonomialOrder -> DegreeReverseLexicographic, Modulus -> 32003]",
        "GroebnerBasis[First[katsura[6]], Last[katsura[6]], MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\", Modulus -> 2147483629]",
        "GroebnerBasis[First[cyclic[5]], Last[cyclic[5]], Modulus -> 7]",
        "GroebnerBasis[First[katsura[6]], Last[katsura[6]], MonomialOrder -> DegreeReverseLexicographic, Method -> {Automatic, \"Certify\" -> False}]",
        "GroebnerBasis[First[katsura[5]], Last[katsura[5]], MonomialOrder -> DegreeReverseLexicographic]",
        "GroebnerBasis[First[cyclic[5]], Last[cyclic[5]], MonomialOrder -> DegreeReverseLexicographic, Method -> {\"F4\", \"Certify\" -> False}]",
        NULL };
    for (int i = 0; calls[i]; i++) {
        gb_rows_force(0); mp_parallel_set_cap(1);
        char* ref = eval_str(calls[i]);
        gb_rows_force(1);
        for (int th = 0; th < 2; th++) {
            mp_parallel_set_cap(th ? 4 : 1);
            long h = gb_rows_hits();
            char* got = eval_str(calls[i]);
            ASSERT_STR_EQ(got, ref);
            ASSERT(gb_rows_hits() > h);
            free(got);
        }
        free(ref);
    }
    mp_parallel_set_cap(0);
    gb_rows_force(-1);
}

static void test_f5_over_q_and_coverage(void) {
    check_true("GroebnerBasis[{x^2 + y^2 + z^2 - 1, x y - z, x - y + 2 z}, {x, y, z},"
               " MonomialOrder -> DegreeReverseLexicographic, Method -> \"F5\"] === "
               "GroebnerBasis[{x^2 + y^2 + z^2 - 1, x y - z, x - y + 2 z}, {x, y, z},"
               " MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\"]");
    check_eq("Check[GroebnerBasis[{2 x - 4, 3 y}, {x, y}, CoefficientDomain -> Integers, "
             "Method -> \"F5\"]; ok, f5na]", "f5na");
    check_eq("Check[GroebnerBasis[{x^2 - y, x y - 1}, {x, y}, Method -> \"F5\"]; ok, f5na]", "ok");
    /* the elimination form is a Lex basis: covered */
    check_eq("Check[GroebnerBasis[{x - t^2, y - t^3}, {x, y}, {t}, Method -> \"F5\"]; ok, f5na]", "ok");
    check_eq("GroebnerBasis[{x - t^2, y - t^3}, {x, y}, {t}, Method -> \"F5\"]", "{x^3 - y^2}");
    /* the F5 counter survives a TimeConstrained abort */
    check_eq("TimeConstrained[GroebnerBasis[{a+b+c+d+e+f, a b+b c+c d+d e+e f+f a,"
             " a b c+b c d+c d e+d e f+e f a+f a b, a b c d+b c d e+c d e f+d e f a+e f a b+f a b c,"
             " a b c d e+b c d e f+c d e f a+d e f a b+e f a b c+f a b c d, a b c d e f - 1},"
             " {a, b, c, d, e, f}, Method -> \"F5\"]; done, 0.002]", "$Aborted");
    check_eq("Check[GroebnerBasis[{x^2 - 2 y^2, x y - 3}, {x, y}, Method -> \"F4\"]; ok, f5na]", "ok");
}

/* Eliminate: Method shares GroebnerBasis's vocabulary; the eliminant is the
 * same whatever the engine. */
static void test_eliminate_method(void) {
    const char* methods[] = { "Automatic", "\"F4\"", "\"F5\"", "\"Buchberger\"", "\"GroebnerWalk\"" };
    char buf[512];
    for (int m = 0; m < 5; m++) {
        snprintf(buf, sizeof buf, "Eliminate[{x == y^2, z == y^3}, y, Method -> %s]", methods[m]);
        check_eq(buf, "z^2 == x^3");
        snprintf(buf, sizeof buf, "Eliminate[{f == x^5 + y^5, a == x + y, b == x y}, {x, y}, Method -> %s]",
                 methods[m]);
        check_eq(buf, "a^5 + 5 a b^2 == 5 a^3 b + f");
        snprintf(buf, sizeof buf, "Eliminate[{x == 1, x == 2}, x, Method -> %s]", methods[m]);
        check_eq(buf, "False");
    }
    check_eq("Options[Eliminate]", "{Method -> Automatic}");
    check_eq("Check[Eliminate[{x == y^2}, y, Method -> \"Foo\"], bad, Eliminate::bdmtd]", "bad");
    check_eq("Check[Eliminate[{x == y^2}, y, Foo -> 1], bad, Eliminate::optx]", "bad");
}

static void test_methods_leak_free(void) {
    /* the multimodular route over Q fills one-time caches (the prime tables of
     * its first primes): 32, 24, 0, 0 live bytes after 1, 4, 16, 64 calls --
     * warm them first, so what is measured is growth */
    char* w = eval_str("Do[GroebnerBasis[{x^2 + y^2 - 1, x y - 2, x - z^2}, {x, y, z}, Method -> #], {8}] & /@ {\"F4\", \"F5\"}");
    free(w);
    assert_eval_leak_free("GroebnerBasis[{x^2 + y^2 - 1, x y - 2, x - z^2}, {x, y, z}, "
                          "MonomialOrder -> DegreeReverseLexicographic, Method -> \"F5\", Modulus -> 32003]");
    assert_eval_leak_free("GroebnerBasis[{x^2 + y^2 - 1, x y - 2, x - z^2}, {x, y, z}, Method -> \"F5\"]");
    assert_eval_leak_free("GroebnerBasis[{x y, x z, y z}, {x, y, z}, Method -> \"F5\", Modulus -> 7]");
    assert_eval_leak_free("Eliminate[{x == y^2, z == y^3}, y, Method -> \"F5\"]");
    assert_eval_leak_free("Eliminate[{x == y^2, z == y^3}, y, Method -> \"GroebnerWalk\"]");
    /* the output paths of G3.5: packed keys, the unpacked fallback, BigInt
     * and Rational coefficients, a non-expanded input */
    assert_eval_leak_free("GroebnerBasis[{x1^300 - x2 x9 + 2, x3^2 - x4 x1, x5 x6 - x7, x8 - 3}, "
                          "{x1, x2, x3, x4, x5, x6, x7, x8, x9}, MonomialOrder -> DegreeReverseLexicographic, Modulus -> 7]");
    assert_eval_leak_free("GroebnerBasis[{a b - 3, A^3 - b + 7}, {b, a, A}, "
                          "MonomialOrder -> DegreeReverseLexicographic, Modulus -> 18446744073709551557]");
    assert_eval_leak_free("GroebnerBasis[{x^2/3 - 2 y/5 + 1/11, x y - 9/2}, {x, y}]");
    assert_eval_leak_free("GroebnerBasis[{(x - 1) (y + 2) == 3, x^2 == y}, {x, y}]");
}

int main(void) {
    symtab_init();
    core_init();
    alarm(600);                 /* the table is a few hundred bases */
    test_mute_messages();
    define_checker();

    TEST(test_edge_cases_exact);
    TEST(test_f5_regular_sequence_no_zero_reduction);
    TEST(test_f5_edge_inputs);
    TEST(test_f5_over_q_and_coverage);
    TEST(test_f4_word_sizes);
    TEST(test_packed_monomials_widen);
    TEST(test_packed_divisibility_mask);
    TEST(test_packed_monomials_restart);
    TEST(test_exponent_overflow);
    TEST(test_fuzz_regressions);
    TEST(test_output_canonical);
    TEST(test_output_fullform_pinned);
    TEST(test_word_output);
    TEST(test_f5_matrix_form);
    TEST(test_hybrid_handover);
    TEST(test_hybrid_overdetermined);
    TEST(test_modulus_orders);
    TEST(test_modulus_semantics);
    TEST(test_abort_leak_free);
    TEST(test_methods_agree_families);
    TEST(test_threads_and_kernels);
    TEST(test_delayed_reduction_kernel);
    TEST(test_f4_trace_replay);
    TEST(test_row_reuse);
    TEST(test_final_interreduction);
    TEST(test_eliminate_method);
    TEST(test_methods_leak_free);
    TEST(test_method_f5);
    TEST(test_method_f4);
    TEST(test_method_automatic);
    TEST(test_method_buchberger);
    TEST(test_method_walk);

    printf("All GroebnerBasis method tests passed!\n");
    return 0;
}
