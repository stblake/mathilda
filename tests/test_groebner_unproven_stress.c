/* Nightly (by its *stress* name): GroebnerBasis's unproven lift over Q,
 * Method -> {method, "Certify" -> False}, on the larger Q cases of benchmark
 * 272 that the certified route finishes in about 20 s or less at one thread.
 * Each unproven basis must be IDENTICAL to the certified one (the reduced
 * basis is unique), and the unproven acceptance must have run.  The fast
 * cases are in test_groebner_unproven.c (push tier).
 *
 * Run directly: ./groebner_unproven_stress_tests */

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
#include "gb_flint.h"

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

/* benchmarks/272-groebner-sympy-thread (gen.py); `lex`: the Lex row too */
typedef struct { const char* name; const char* sys; const char* vars; } Sys;
static const Sys CASES[] = {
    { "cyclic6",
      "{x1+x2+x3+x4+x5+x6, x1 x2+x1 x6+x2 x3+x3 x4+x4 x5+x5 x6, x1 x2 x3+x1 x2 x6+x1 x5 x6+x2 x3 "
      "x4+x3 x4 x5+x4 x5 x6, x1 x2 x3 x4+x1 x2 x3 x6+x1 x2 x5 x6+x1 x4 x5 x6+x2 x3 x4 x5+x3 x4 x5 "
      "x6, x1 x2 x3 x4 x5+x1 x2 x3 x4 x6+x1 x2 x3 x5 x6+x1 x2 x4 x5 x6+x1 x3 x4 x5 x6+x2 x3 x4 x5 "
      "x6, x1 x2 x3 x4 x5 x6-1}",
      "{x1, x2, x3, x4, x5, x6}" },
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
    { "katsura8",
      "{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2+2 x6^2+2 x7^2+2 x8^2-x0, 2 x0 x1+2 x1 x2+2 x2 "
      "x3+2 x3 x4+2 x4 x5+2 x5 x6+2 x6 x7+2 x7 x8-x1, 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5+2 x4 "
      "x6+2 x5 x7+2 x6 x8-x2, 2 x0 x3+2 x1 x2+2 x1 x4+2 x2 x5+2 x3 x6+2 x4 x7+2 x5 x8-x3, 2 x0 "
      "x4+2 x1 x3+2 x1 x5+x2^2+2 x2 x6+2 x3 x7+2 x4 x8-x4, 2 x0 x5+2 x1 x4+2 x1 x6+2 x2 x3+2 x2 "
      "x7+2 x3 x8-x5, 2 x0 x6+2 x1 x5+2 x1 x7+2 x2 x4+2 x2 x8+x3^2-x6, 2 x0 x7+2 x1 x6+2 x1 x8+2 "
      "x2 x5+2 x3 x4-x7, x0+2 x1+2 x2+2 x3+2 x4+2 x5+2 x6+2 x7+2 x8-1}",
      "{x0, x1, x2, x3, x4, x5, x6, x7, x8}" },
    { "eco8",
      "{x1 x2 x8+x2 x3 x8+x3 x4 x8+x4 x5 x8+x5 x6 x8+x6 x7 x8+x1 x8-1, x1 x3 x8+x2 x4 x8+x3 x5 "
      "x8+x4 x6 x8+x5 x7 x8+x2 x8-2, x1 x4 x8+x2 x5 x8+x3 x6 x8+x4 x7 x8+x3 x8-3, x1 x5 x8+x2 x6 "
      "x8+x3 x7 x8+x4 x8-4, x1 x6 x8+x2 x7 x8+x5 x8-5, x1 x7 x8+x6 x8-6, x7 x8-7, "
      "x1+x2+x3+x4+x5+x6+x7+1}",
      "{x1, x2, x3, x4, x5, x6, x7, x8}" },
    { "eco9",
      "{x1 x2 x9+x2 x3 x9+x3 x4 x9+x4 x5 x9+x5 x6 x9+x6 x7 x9+x7 x8 x9+x1 x9-1, x1 x3 x9+x2 x4 "
      "x9+x3 x5 x9+x4 x6 x9+x5 x7 x9+x6 x8 x9+x2 x9-2, x1 x4 x9+x2 x5 x9+x3 x6 x9+x4 x7 x9+x5 x8 "
      "x9+x3 x9-3, x1 x5 x9+x2 x6 x9+x3 x7 x9+x4 x8 x9+x4 x9-4, x1 x6 x9+x2 x7 x9+x3 x8 x9+x5 "
      "x9-5, x1 x7 x9+x2 x8 x9+x6 x9-6, x1 x8 x9+x7 x9-7, x8 x9-8, x1+x2+x3+x4+x5+x6+x7+x8+1}",
      "{x1, x2, x3, x4, x5, x6, x7, x8, x9}" },
    { "noon6",
      "{10 x1 x2^2+10 x1 x3^2+10 x1 x4^2+10 x1 x5^2+10 x1 x6^2-11 x1+10, 10 x1^2 x2+10 x2 x3^2+10 "
      "x2 x4^2+10 x2 x5^2+10 x2 x6^2-11 x2+10, 10 x1^2 x3+10 x2^2 x3+10 x3 x4^2+10 x3 x5^2+10 x3 "
      "x6^2-11 x3+10, 10 x1^2 x4+10 x2^2 x4+10 x3^2 x4+10 x4 x5^2+10 x4 x6^2-11 x4+10, 10 x1^2 "
      "x5+10 x2^2 x5+10 x3^2 x5+10 x4^2 x5+10 x5 x6^2-11 x5+10, 10 x1^2 x6+10 x2^2 x6+10 x3^2 "
      "x6+10 x4^2 x6+10 x5^2 x6-11 x6+10}",
      "{x1, x2, x3, x4, x5, x6}" },
    { "noon7",
      "{10 x1 x2^2+10 x1 x3^2+10 x1 x4^2+10 x1 x5^2+10 x1 x6^2+10 x1 x7^2-11 x1+10, 10 x1^2 x2+10 "
      "x2 x3^2+10 x2 x4^2+10 x2 x5^2+10 x2 x6^2+10 x2 x7^2-11 x2+10, 10 x1^2 x3+10 x2^2 x3+10 x3 "
      "x4^2+10 x3 x5^2+10 x3 x6^2+10 x3 x7^2-11 x3+10, 10 x1^2 x4+10 x2^2 x4+10 x3^2 x4+10 x4 "
      "x5^2+10 x4 x6^2+10 x4 x7^2-11 x4+10, 10 x1^2 x5+10 x2^2 x5+10 x3^2 x5+10 x4^2 x5+10 x5 "
      "x6^2+10 x5 x7^2-11 x5+10, 10 x1^2 x6+10 x2^2 x6+10 x3^2 x6+10 x4^2 x6+10 x5^2 x6+10 x6 "
      "x7^2-11 x6+10, 10 x1^2 x7+10 x2^2 x7+10 x3^2 x7+10 x4^2 x7+10 x5^2 x7+10 x6^2 x7-11 x7+10}",
      "{x1, x2, x3, x4, x5, x6, x7}" },
    { "reimer5",
      "{2 x1^2-2 x2^2+2 x3^2-2 x4^2+2 x5^2-1, 2 x1^3-2 x2^3+2 x3^3-2 x4^3+2 x5^3-1, 2 x1^4-2 "
      "x2^4+2 x3^4-2 x4^4+2 x5^4-1, 2 x1^5-2 x2^5+2 x3^5-2 x4^5+2 x5^5-1, 2 x1^6-2 x2^6+2 x3^6-2 "
      "x4^6+2 x5^6-1}",
      "{x1, x2, x3, x4, x5}" },
};
#define NCASES ((int)(sizeof CASES / sizeof CASES[0]))

static void check(const Sys* s, const char* order) {
    char buf[16384];
    snprintf(buf, sizeof buf, "sys = %s; vars = %s;", s->sys, s->vars);
    run(buf);
    long h0 = gb_flint_unproven_hits();
    snprintf(buf, sizeof buf,
             "uG = GroebnerBasis[sys, vars, MonomialOrder -> %s, Method -> {\"F4\", \"Certify\" -> False}];"
             "cG = GroebnerBasis[sys, vars, MonomialOrder -> %s];", order, order);
    run(buf);
    printf("  %s %s\n", s->name, order);
    check_true("ListQ[uG] && Length[uG] > 0 && uG === cG");
    ASSERT(gb_flint_unproven_hits() > h0);
    ASSERT(*gb_flint_unproven_counter() == 0);
}

static void test_larger_cases_agree(void) {
    for (int i = 0; i < NCASES; i++) {
        check(CASES + i, "DegreeReverseLexicographic");
        /* the Lex rows of the benchmark: cyclic6, katsura6/7, eco8 */
        const char* n = CASES[i].name;
        if (!strcmp(n, "cyclic6") || !strcmp(n, "katsura6") || !strcmp(n, "katsura7") || !strcmp(n, "eco8"))
            check(CASES + i, "Lexicographic");
    }
}

int main(void) {
    symtab_init();
    core_init();
    alarm(3600);
    test_mute_messages();
    TEST(test_larger_cases_agree);
    printf("All GroebnerBasis unproven-lift stress tests passed!\n");
    return 0;
}
