/* Unit tests for GroebnerBasis's opt-in unproven multi-modular lift over Q,
 * Method -> {method, "Certify" -> False} (src/poly/gb_flint.c, gf_lift and the
 * routes that call it; scoping in src/poly/groebnerbasis.c).
 *
 *   1. On the small cases of benchmark 272 (grevlex and lex): the unproven
 *      basis is IDENTICAL to the certified one (the reduced basis is unique),
 *      and the unproven acceptance really ran (its hit counter moved).
 *   2. Unlucky primes: an input whose leading coefficient is divisible by the
 *      first k primes of the lift.  Those primes agree with each other on the
 *      wrong leading monomials; the candidate they give fails the input check
 *      (more primes), the lucky primes replace the reference, and the result
 *      is the certified basis.  Five such primes exhaust the check's budget:
 *      the request is withdrawn and the basis comes from the certified route.
 *      The fault injection (gb_flint_unproven_inject_failures) does the same
 *      on an ordinary input.
 *   3. Scoping: the request lives for the one user call -- not after it, not
 *      after a TimeConstrained abort inside it, not in a computation reached
 *      through a nested evaluation (Solve inside the bracket runs certified),
 *      not in a nested certified user call.
 *   4. Option parsing: the accepted spellings, the rejected ones (certified,
 *      with a message), Eliminate, GF(p) (a no-op).
 *
 * Run directly: ./groebner_unproven_tests */

#define _POSIX_C_SOURCE 200809L     /* setenv: MATHILDA_GB_TRACE=off */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "sym_names.h"
#include "test_utils.h"
#include "gb_flint.h"
#include "groebnerbasis.h"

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

/* TestUnprovenProbe[]: whether the unproven request is in force where this
 * builtin runs -- one evaluator level below whoever called evaluate(). */
static Expr* builtin_test_unproven_probe(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    return expr_new_symbol(gb_flint_unproven_active() ? SYM_True : SYM_False);
}

/* The modular routes' production counters (the certified and unproven both
 * count): a computation that moved one of them went through a lift. */
static long route_hits(void) {
    return gb_flint_modular_route(1) + gb_flint_shape_route(1);
}

/* The small Q cases of benchmarks/272-groebner-sympy-thread (gen.py). */
typedef struct { const char* name; const char* sys; const char* vars; } Sys;
static const Sys CASES[] = {
    { "cyclic5",
      "{x1+x2+x3+x4+x5, x1 x2+x1 x5+x2 x3+x3 x4+x4 x5, x1 x2 x3+x1 x2 x5+x1 x4 x5+x2 x3 x4+x3 x4 "
      "x5, x1 x2 x3 x4+x1 x2 x3 x5+x1 x2 x4 x5+x1 x3 x4 x5+x2 x3 x4 x5, x1 x2 x3 x4 x5-1}",
      "{x1, x2, x3, x4, x5}" },
    { "katsura5",
      "{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4+2 x4 x5-x1, 2 "
      "x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5-x2, 2 x0 x3+2 x1 x2+2 x1 x4+2 x2 x5-x3, 2 x0 x4+2 x1 "
      "x3+2 x1 x5+x2^2-x4, x0+2 x1+2 x2+2 x3+2 x4+2 x5-1}",
      "{x0, x1, x2, x3, x4, x5}" },
    { "katsura6",
      "{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2+2 x6^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4+2 x4 "
      "x5+2 x5 x6-x1, 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5+2 x4 x6-x2, 2 x0 x3+2 x1 x2+2 x1 x4+2 "
      "x2 x5+2 x3 x6-x3, 2 x0 x4+2 x1 x3+2 x1 x5+x2^2+2 x2 x6-x4, 2 x0 x5+2 x1 x4+2 x1 x6+2 x2 "
      "x3-x5, x0+2 x1+2 x2+2 x3+2 x4+2 x5+2 x6-1}",
      "{x0, x1, x2, x3, x4, x5, x6}" },
    { "katsura7",
      "{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2+2 x6^2+2 x7^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 "
      "x4+2 x4 x5+2 x5 x6+2 x6 x7-x1, 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5+2 x4 x6+2 x5 x7-x2, 2 "
      "x0 x3+2 x1 x2+2 x1 x4+2 x2 x5+2 x3 x6+2 x4 x7-x3, 2 x0 x4+2 x1 x3+2 x1 x5+x2^2+2 x2 x6+2 "
      "x3 x7-x4, 2 x0 x5+2 x1 x4+2 x1 x6+2 x2 x3+2 x2 x7-x5, 2 x0 x6+2 x1 x5+2 x1 x7+2 x2 "
      "x4+x3^2-x6, x0+2 x1+2 x2+2 x3+2 x4+2 x5+2 x6+2 x7-1}",
      "{x0, x1, x2, x3, x4, x5, x6, x7}" },
    { "eco6",
      "{x1 x2 x6+x2 x3 x6+x3 x4 x6+x4 x5 x6+x1 x6-1, x1 x3 x6+x2 x4 x6+x3 x5 x6+x2 x6-2, x1 x4 "
      "x6+x2 x5 x6+x3 x6-3, x1 x5 x6+x4 x6-4, x5 x6-5, x1+x2+x3+x4+x5+1}",
      "{x1, x2, x3, x4, x5, x6}" },
    { "eco7",
      "{x1 x2 x7+x2 x3 x7+x3 x4 x7+x4 x5 x7+x5 x6 x7+x1 x7-1, x1 x3 x7+x2 x4 x7+x3 x5 x7+x4 x6 "
      "x7+x2 x7-2, x1 x4 x7+x2 x5 x7+x3 x6 x7+x3 x7-3, x1 x5 x7+x2 x6 x7+x4 x7-4, x1 x6 x7+x5 "
      "x7-5, x6 x7-6, x1+x2+x3+x4+x5+x6+1}",
      "{x1, x2, x3, x4, x5, x6, x7}" },
    { "eco8",
      "{x1 x2 x8+x2 x3 x8+x3 x4 x8+x4 x5 x8+x5 x6 x8+x6 x7 x8+x1 x8-1, x1 x3 x8+x2 x4 x8+x3 x5 "
      "x8+x4 x6 x8+x5 x7 x8+x2 x8-2, x1 x4 x8+x2 x5 x8+x3 x6 x8+x4 x7 x8+x3 x8-3, x1 x5 x8+x2 x6 "
      "x8+x3 x7 x8+x4 x8-4, x1 x6 x8+x2 x7 x8+x5 x8-5, x1 x7 x8+x6 x8-6, x7 x8-7, "
      "x1+x2+x3+x4+x5+x6+x7+1}",
      "{x1, x2, x3, x4, x5, x6, x7, x8}" },
    { "noon4",
      "{10 x1 x2^2+10 x1 x3^2+10 x1 x4^2-11 x1+10, 10 x1^2 x2+10 x2 x3^2+10 x2 x4^2-11 x2+10, 10 "
      "x1^2 x3+10 x2^2 x3+10 x3 x4^2-11 x3+10, 10 x1^2 x4+10 x2^2 x4+10 x3^2 x4-11 x4+10}",
      "{x1, x2, x3, x4}" },
    { "noon5",
      "{10 x1 x2^2+10 x1 x3^2+10 x1 x4^2+10 x1 x5^2-11 x1+10, 10 x1^2 x2+10 x2 x3^2+10 x2 x4^2+10 "
      "x2 x5^2-11 x2+10, 10 x1^2 x3+10 x2^2 x3+10 x3 x4^2+10 x3 x5^2-11 x3+10, 10 x1^2 x4+10 x2^2 "
      "x4+10 x3^2 x4+10 x4 x5^2-11 x4+10, 10 x1^2 x5+10 x2^2 x5+10 x3^2 x5+10 x4^2 x5-11 x5+10}",
      "{x1, x2, x3, x4, x5}" },
    { "reimer4",
      "{2 x1^2-2 x2^2+2 x3^2-2 x4^2-1, 2 x1^3-2 x2^3+2 x3^3-2 x4^3-1, 2 x1^4-2 x2^4+2 x3^4-2 "
      "x4^4-1, 2 x1^5-2 x2^5+2 x3^5-2 x4^5-1}",
      "{x1, x2, x3, x4}" },
    { "reimer5",
      "{2 x1^2-2 x2^2+2 x3^2-2 x4^2+2 x5^2-1, 2 x1^3-2 x2^3+2 x3^3-2 x4^3+2 x5^3-1, 2 x1^4-2 "
      "x2^4+2 x3^4-2 x4^4+2 x5^4-1, 2 x1^5-2 x2^5+2 x3^5-2 x4^5+2 x5^5-1, 2 x1^6-2 x2^6+2 x3^6-2 "
      "x4^6+2 x5^6-1}",
      "{x1, x2, x3, x4, x5}" },
};
#define NCASES ((int)(sizeof CASES / sizeof CASES[0]))

static void define_case(const Sys* s) {
    char buf[8192];
    snprintf(buf, sizeof buf, "sys = %s; vars = %s;", s->sys, s->vars);
    run(buf);
}

/* unproven === certified, and the unproven acceptance ran (unless the
 * direct exact route answered first: Automatic on a small system). */
static void check_case(const char* order, const char* method, int want_hit) {
    char buf[1024];
    long h0 = gb_flint_unproven_hits();
    snprintf(buf, sizeof buf,
             "uG = GroebnerBasis[sys, vars, MonomialOrder -> %s, Method -> {%s, \"Certify\" -> False}];"
             "cG = GroebnerBasis[sys, vars, MonomialOrder -> %s];", order, method, order);
    run(buf);
    long h1 = gb_flint_unproven_hits();
    check_true("ListQ[uG] && Length[uG] > 0 && uG === cG");
    if (want_hit && h1 == h0) {
        fprintf(stdout, "FAIL: %s %s: the unproven lift did not run\n", order, method);
        ASSERT(h1 > h0);
    }
    ASSERT(*gb_flint_unproven_counter() == 0);
}

static void test_benchmark_cases_agree(void) {
    for (int i = 0; i < NCASES; i++) {
        define_case(CASES + i);
        printf("  %s\n", CASES[i].name);
        /* "F4" forces the modular routes: the lift must run */
        check_case("DegreeReverseLexicographic", "\"F4\"", 1);
        check_case("DegreeReverseLexicographic", "Automatic", 0);
        /* katsura-7 Lex (3 s a basis) is in the stress suite */
        if (strcmp(CASES[i].name, "katsura7") != 0) check_case("Lexicographic", "\"F4\"", 1);
    }
}

/* c x^2 + ... with c the product of the lift's first k primes (from 2^62
 * up): those k images have the wrong leading monomials, all alike. */
static void define_unlucky(int k) {
    char buf[512];
    snprintf(buf, sizeof buf,
             "ps = NestList[NextPrime, NextPrime[2^62], 7]; c = Times @@ Take[ps, %d];"
             "uF = {c x^2 + x y + z + 1, y^2 + x z - 2, z^2 - x + y}; uv = {x, y, z};", k);
    run(buf);
}

static void test_unlucky_primes_once(void) {
    /* the first prime IS unlucky: its basis has other leading monomials */
    define_unlucky(1);
    check_true("lms[G_] := (First[CoefficientRules[#, uv, \"DegreeReverseLexicographic\"]][[1]]) & /@ G;"
               "lms[GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic, Modulus -> First[ps]]] =!="
               " lms[GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic]]");
    for (int k = 1; k <= 6; k++) {
        define_unlucky(k);
        long h0 = gb_flint_unproven_hits();
        check_true("GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic,"
                   " Method -> {\"F4\", \"Certify\" -> False}] ==="
                   " GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\"]");
        long h1 = gb_flint_unproven_hits();
        /* k <= 4: at most two failed input checks (primes 3 and 4), then the
         * lucky primes take over and the unproven acceptance succeeds;
         * k >= 5: the third failure withdraws the request -- certified */
        if (k <= 4) ASSERT(h1 == h0 + 1);
        else ASSERT(h1 == h0);
        ASSERT(*gb_flint_unproven_counter() == 0);
    }
}

/* With and without F4's learn-and-replay trace (the small system settles in
 * the first images, which come from scratch either way). */
static void test_unlucky_primes(void) {
    test_unlucky_primes_once();
    setenv("MATHILDA_GB_TRACE", "off", 1);
    test_unlucky_primes_once();
    unsetenv("MATHILDA_GB_TRACE");
}

/* An unlucky LEARNING prime.  The lift learns F4's trace at its third prime,
 * the first one below 2^31, when an element is still open after two 62-bit
 * images (the big coefficient K sees to that).  c, the product of the first
 * k primes below 2^31, makes those primes unlucky: the trace learned there
 * has the wrong leading monomials, and a replay that succeeds always
 * reproduces the learning prime's -- so it must be caught by the
 * confirmed reference, dropped and learned again; the basis is the
 * Buchberger engine's, certified and unproven. */
static void test_unlucky_learning_prime(void) {
    for (int k = 1; k <= 3; k++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "c = Times @@ NestList[NextPrime[#, -1] &, NextPrime[2^31, -1], %d];"
                 "K = 10^60 + 7; uF = {c x^2 + x y + z + 1, y^2 + K x z - 2, z^2 - x + y}; uv = {x, y, z};"
                 "uRef = GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic, Method -> \"Buchberger\"];",
                 k - 1);
        run(buf);
        long r0 = gb_flint_trace_replays();
        check_true("GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic,"
                   " Method -> {\"F4\", \"Certify\" -> False}] === uRef");
        check_true("GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\"] === uRef");
        ASSERT(gb_flint_trace_replays() > r0);
        ASSERT(*gb_flint_unproven_counter() == 0);
    }
}

static void test_failed_check_falls_back(void) {
    define_case(CASES + 2);                /* katsura6 */
    const char* q = "GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic,"
                    " Method -> {\"F4\", \"Certify\" -> False}] ==="
                    " GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic]";
    /* two forced failures: more primes, still unproven */
    long h0 = gb_flint_unproven_hits();
    gb_flint_unproven_inject_failures(2);
    check_true(q);
    ASSERT(gb_flint_unproven_hits() == h0 + 1);
    /* three: withdrawn, the certified route answers */
    gb_flint_unproven_inject_failures(3);
    check_true(q);
    ASSERT(gb_flint_unproven_hits() == h0 + 1);
    gb_flint_unproven_inject_failures(0);
    /* the same in Lex (the DRL basis, then the Lex lift) */
    const char* ql = "GroebnerBasis[sys, vars, Method -> {\"F4\", \"Certify\" -> False}] ==="
                     " GroebnerBasis[sys, vars]";
    for (int nf = 1; nf <= 6; nf++) {
        gb_flint_unproven_inject_failures(nf);
        check_true(ql);
        ASSERT(*gb_flint_unproven_counter() == 0);
    }
    gb_flint_unproven_inject_failures(0);
}

static void test_scoping(void) {
    define_case(CASES + 1);                /* katsura5 */
    /* the internal computation: Solve on katsura-3 (8 solutions) */
    run("ks3 = {x0^2 + 2 x1^2 + 2 x2^2 + 2 x3^2 - x0, 2 x0 x1 + 2 x1 x2 + 2 x2 x3 - x1,"
        " 2 x0 x2 + x1^2 + 2 x1 x3 - x2, x0 + 2 x1 + 2 x2 + 2 x3 - 1}; ks3v = {x0, x1, x2, x3};");
    const char* solve = "Length[Solve[Thread[ks3 == 0], ks3v]] == 8";
    /* after a user call: nothing in force */
    run("GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic,"
        " Method -> {\"F4\", \"Certify\" -> False}]");
    ASSERT(*gb_flint_unproven_counter() == 0);
    long h0 = gb_flint_unproven_hits();
    check_true(solve);
    ASSERT(gb_flint_unproven_hits() == h0);

    /* inside the bracket of a call that asked: in force at its depth only */
    GBMethodToken tok;
    gb_method_enter(GB_METHOD_F4, false, &tok);
    ASSERT(gb_flint_unproven_active());
    check_true("TestUnprovenProbe[] === False");
    /* Solve reached through evaluate(): its Groebner bases run through the
     * modular routes (F4 is forced) -- and are certified */
    long r0 = route_hits();
    h0 = gb_flint_unproven_hits();
    check_true(solve);
    ASSERT(route_hits() > r0);
    ASSERT(gb_flint_unproven_hits() == h0);
    /* a nested certified user call is certified, and restores the request */
    run("GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic, Method -> \"F4\"]");
    ASSERT(gb_flint_unproven_hits() == h0);
    ASSERT(gb_flint_unproven_active());
    gb_method_leave(&tok);
    ASSERT(!gb_flint_unproven_active());
    ASSERT(*gb_flint_unproven_counter() == 0);

    /* a TimeConstrained abort inside the call (katsura-8 takes far longer
     * than 20 ms) leaves nothing in force */
    run("k8 = {x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2+2 x6^2+2 x7^2+2 x8^2-x0,"
        " 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4+2 x4 x5+2 x5 x6+2 x6 x7+2 x7 x8-x1,"
        " 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5+2 x4 x6+2 x5 x7+2 x6 x8-x2,"
        " 2 x0 x3+2 x1 x2+2 x1 x4+2 x2 x5+2 x3 x6+2 x4 x7+2 x5 x8-x3,"
        " 2 x0 x4+2 x1 x3+2 x1 x5+x2^2+2 x2 x6+2 x3 x7+2 x4 x8-x4,"
        " 2 x0 x5+2 x1 x4+2 x1 x6+2 x2 x3+2 x2 x7+2 x3 x8-x5,"
        " 2 x0 x6+2 x1 x5+2 x1 x7+2 x2 x4+2 x2 x8+x3^2-x6,"
        " 2 x0 x7+2 x1 x6+2 x1 x8+2 x2 x5+2 x3 x4-x7,"
        " x0+2 x1+2 x2+2 x3+2 x4+2 x5+2 x6+2 x7+2 x8-1};"
        " k8v = {x0, x1, x2, x3, x4, x5, x6, x7, x8};");
    for (int i = 0; i < 3; i++) {
        check_true("TimeConstrained[GroebnerBasis[k8, k8v, MonomialOrder -> DegreeReverseLexicographic,"
                   " Method -> {\"F4\", \"Certify\" -> False}], 0.02] === $Aborted");
        ASSERT(*gb_flint_unproven_counter() == 0);
        h0 = gb_flint_unproven_hits();
        check_true(solve);
        ASSERT(gb_flint_unproven_hits() == h0);
    }
    /* Eliminate: only its own Method asks */
    h0 = gb_flint_unproven_hits();
    check_true("Eliminate[Thread[ks3 == 0], {x0, x1}, Method -> {\"F4\", \"Certify\" -> False}] ==="
               " Eliminate[Thread[ks3 == 0], {x0, x1}]");
    ASSERT(*gb_flint_unproven_counter() == 0);
}

static void test_option_parsing(void) {
    define_case(CASES + 1);                /* katsura5 */
    run("ref = GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic];");
    const char* ok[] = {
        "{\"F4\", \"Certify\" -> False}", "{Automatic, \"Certify\" -> False}",
        "{\"Certify\" -> False}", "{\"F5\", \"Certify\" -> False}",
        "{\"Buchberger\", \"Certify\" -> False}", "{\"F4\", \"Certify\" -> True}",
        "{\"F4\"}", "{}", "{\"GroebnerWalk\", \"Certify\" -> False}", NULL };
    for (int i = 0; ok[i]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "Check[GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic,"
                 " Method -> %s] === ref, False]", ok[i]);
        check_true(buf);
    }
    /* a bad value: a message, and the certified Automatic basis */
    const char* bad[] = {
        "{\"F4\", \"Certify\" -> 3}", "{\"F4\", \"Verify\" -> False}", "{\"F6\", \"Certify\" -> False}",
        "{\"F4\", \"F5\"}", "{\"Certify\" -> False, \"F4\"}", "{\"F4\", Certify -> False}", NULL };
    for (int i = 0; bad[i]; i++) {
        char buf[512];
        long h0 = gb_flint_unproven_hits();
        snprintf(buf, sizeof buf,
                 "Check[GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic,"
                 " Method -> %s], $Failed, GroebnerBasis::nimpl] === $Failed && "
                 "Quiet[GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic,"
                 " Method -> %s]] === ref", bad[i], bad[i]);
        check_true(buf);
        ASSERT(gb_flint_unproven_hits() == h0);
    }
    check_true("Head[Quiet[Eliminate[{x == y^2, z == y^3}, y, Method -> {\"F4\", \"Certify\" -> 1}]]] === Eliminate");
    /* GF(p): accepted, the same basis */
    check_true("Check[GroebnerBasis[sys, vars, Modulus -> 65521, Method -> {\"F4\", \"Certify\" -> False}], $Failed] ==="
               " GroebnerBasis[sys, vars, Modulus -> 65521]");
    ASSERT(*gb_flint_unproven_counter() == 0);
}

static void test_leak_free(void) {
    define_case(CASES + 1);                /* katsura5 */
    assert_eval_leak_free("GroebnerBasis[sys, vars, MonomialOrder -> DegreeReverseLexicographic,"
                          " Method -> {\"F4\", \"Certify\" -> False}]");
    assert_eval_leak_free("GroebnerBasis[sys, vars, Method -> {\"F4\", \"Certify\" -> False}]");
    define_unlucky(3);
    assert_eval_leak_free("GroebnerBasis[uF, uv, MonomialOrder -> DegreeReverseLexicographic,"
                          " Method -> {\"F4\", \"Certify\" -> False}]");
}

int main(void) {
    symtab_init();
    core_init();
    alarm(900);
    test_mute_messages();
    symtab_add_builtin("TestUnprovenProbe", builtin_test_unproven_probe);

    TEST(test_option_parsing);
    TEST(test_unlucky_primes);
    TEST(test_unlucky_learning_prime);
    TEST(test_failed_check_falls_back);
    TEST(test_scoping);
    TEST(test_benchmark_cases_agree);
    TEST(test_leak_free);

    printf("All GroebnerBasis unproven-lift tests passed!\n");
    return 0;
}
