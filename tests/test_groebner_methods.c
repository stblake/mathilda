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
        /* PolynomialReduce with Modulus has Lex and DRL only (it reduces in
         * Lex otherwise): DegLex over GF(p) is checked by equality alone */
        "gbOK[sys_, v_, o_, m_, opts___] := Module[{G, R},"
        "  G = Quiet[GroebnerBasis[sys, v, MonomialOrder -> o, Method -> m, opts]];"
        "  R = GroebnerBasis[sys, v, MonomialOrder -> o, Method -> \"Buchberger\", opts];"
        "  ListQ[G] && G === R && (o === DegreeLexicographic && {opts} =!= {} ||"
        "   gbIsGB[G, v, o, opts] && gbMember[sys, G, v, o, opts])]",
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
        "agree[{s_, v_}] := Module[{g = Table[GroebnerBasis[s, v, MonomialOrder -> DegreeReverseLexicographic,"
        " Method -> m, Modulus -> 2147483629], {m, {\"F4\", \"F5\", \"Buchberger\"}}]},"
        " g[[1]] === g[[2]] === g[[3]]]",
        NULL
    };
    for (int i = 0; defs[i]; i++) { char* s = eval_str(defs[i]); free(s); }
    check_true("And @@ (agree[katsura[#]] & /@ {5, 6})");
    check_true("And @@ (agree[cyclic[#]] & /@ {5, 6})");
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

/* Over Q, "F5" is the multimodular route with F5 at every prime; its
 * certificate is engine-independent.  A form neither F4 nor F5 covers warns. */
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
    TEST(test_methods_agree_families);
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
