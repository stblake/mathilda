/* test_method_elementaryq.c
 *
 * The per-method elementary-integrability predicates, the siblings of
 * Risch`ElementaryIntegralQ (test_risch_elementaryq.c):
 *
 *   Trager`ElementaryIntegralQ[f, x]              Method -> "Trager"
 *   Bronstein`ElementaryIntegralQ[f, x]           Method -> "Bronstein"
 *   GeneralisedGoursat`ElementaryIntegralQ[f, x]  Method -> "GeneralisedGoursat"
 *
 * Each returns True when its method exhibits a verified elementary
 * antiderivative, False when the method returns its non-elementarity
 * certificate, and stays UNEVALUATED (with an ElementaryIntegralQ::undec
 * message) on anything else -- a decline is never a False.  Per method: one
 * True case, one certified False case from that method's own corpus, one
 * out-of-scope case that stays unevaluated.
 *
 * The predicates are DownValues of the lazily read packages; a builtin carries
 * the usage and loads the package on the first call.  So the usage must be
 * there before any call (?Ctx`ElementaryIntegralQ in a fresh session), which
 * is checked first, before anything loads a package.
 *
 * Also checked: the two display fixes that came with three packages exporting
 * one short name -- an unevaluated call prints with its context when the short
 * name would read back as another package's predicate, and Information on a
 * missing symbol names it in full.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "attr.h"
#include "print.h"

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>

static const char* const PREDICATES[] = {
    "Trager`ElementaryIntegralQ",
    "Bronstein`ElementaryIntegralQ",
    "GeneralisedGoursat`ElementaryIntegralQ",
};

/* Evaluate `head[f, v]`; return the result (caller frees). */
static Expr* eiq(const char* head, const char* f, const char* v) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "%s[%s, %s]", head, f, v);
    Expr* e = parse_expression(buf);
    ASSERT_MSG(e != NULL, "parse failed: %s", buf);
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

static void assert_verdict(const char* head, const char* f, const char* v, const char* want) {
    Expr* r = eiq(head, f, v);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, want) == 0;
    if (!ok) {
        char* s = r ? expr_to_string_fullform(r) : NULL;
        printf("FAIL: %s[%s, %s] expected %s, got %s\n", head, f, v, want, s ? s : "NULL");
        free(s);
    }
    ASSERT_MSG(ok, "%s[%s, %s]: expected %s", head, f, v, want);
    expr_free(r);
}

/* The call stays unevaluated: same head (compared by name, not by print). */
static void assert_unevaluated(const char* head, const char* f, const char* v) {
    Expr* r = eiq(head, f, v);
    bool ok = r && r->type == EXPR_FUNCTION && r->data.function.arg_count == 2 &&
              r->data.function.head->type == EXPR_SYMBOL &&
              strcmp(r->data.function.head->data.symbol.name, head) == 0;
    if (!ok) {
        char* s = r ? expr_to_string_fullform(r) : NULL;
        printf("FAIL: %s[%s, %s] expected unevaluated, got %s\n", head, f, v, s ? s : "NULL");
        free(s);
    }
    ASSERT_MSG(ok, "%s[%s, %s]: expected unevaluated", head, f, v);
    expr_free(r);
}

static char* eval_to_string(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "parse failed: %s", input);
    Expr* r = evaluate(e);
    char* s = expr_to_string(r);
    expr_free(r);
    expr_free(e);
    return s;
}

/* ---- usage and attributes before the packages are read ------------------- */
static void test_usage_before_load(void) {
    for (size_t i = 0; i < sizeof PREDICATES / sizeof PREDICATES[0]; i++) {
        const char* doc = symtab_get_docstring(PREDICATES[i]);
        ASSERT_MSG(doc != NULL, "%s has no usage before its package is read", PREDICATES[i]);
        ASSERT_MSG(strncmp(doc, PREDICATES[i], strlen(PREDICATES[i])) == 0,
                   "%s usage does not start with its own name", PREDICATES[i]);
        ASSERT_MSG(get_attributes(PREDICATES[i]) & ATTR_PROTECTED, "%s is not Protected", PREDICATES[i]);
        /* the definition is the package's: nothing is defined until a call */
        ASSERT_MSG(symtab_get_down_values(PREDICATES[i]) == NULL,
                   "%s has a definition before any call", PREDICATES[i]);
    }
}

/* ---- Trager: tests/data/trager_stress_corpus.m ---------------------------- */
static void test_trager(void) {
    const char* h = "Trager`ElementaryIntegralQ";
    assert_verdict(h, "x^2/Sqrt[x^2 - 3]", "x", "True");    /* binom-001, elem    */
    assert_verdict(h, "x^3/Sqrt[x^6 + 2]", "x", "False");   /* binom-003, nonelem:
                                                               a pole at infinity */
    assert_verdict(h, "1/Sqrt[x^3 + 1]", "x", "False");     /* holomorphic, genus 1 */
    assert_unevaluated(h, "E^x/x", "x");                    /* transcendental: out of class */
    assert_unevaluated(h, "Sqrt[x^3 + 1]", "1");            /* not a variable: no match */
    ASSERT(symtab_get_down_values(h) != NULL);              /* the package was read */
}

/* ---- Bronstein: tests/bronstein_paper/examples.m -------------------------- */
static void test_bronstein(void) {
    const char* h = "Bronstein`ElementaryIntegralQ";
    assert_verdict(h, "Log[x^2] Sqrt[Log[x]]/x", "x", "True");     /* E6a-1, elementary    */
    assert_verdict(h, "E^(x + Log[x]/2)/x", "x", "False");         /* E6c-1, nonelementary */
    assert_verdict(h, "Sqrt[x] (x + 1)^(1/3)", "x", "False");      /* E6b-2, nonelementary */
    assert_unevaluated(h, "BesselJ[0, x]", "x");                   /* not over the tower   */
}

/* ---- GeneralisedGoursat: tests/data/generalised_goursat/unit.m ----------- */
static void test_generalised_goursat(void) {
    const char* h = "GeneralisedGoursat`ElementaryIntegralQ";
    assert_verdict(h, "1/(t^3 (t^3 - 1)^(1/3))", "t", "True");    /* Chebyshev t^-3, elementary */
    assert_verdict(h, "1/(t^2 (t^3 - 1)^(1/3))", "t", "False");   /* Chebyshev t^-2, non-elementary
                                                                     (partial part != 0) */
    assert_verdict(h, "1/Sqrt[t^3 - 1]", "t", "False");           /* elliptic, partial part 0 */
    assert_unevaluated(h, "E^t/t", "t");                          /* no radical: $Failed */
    assert_unevaluated(h, "Sqrt[t]", "t");                        /* genus 0: declined */
}

/* ---- the verdicts are quiet to Check, the undecided call is not ---------- */
static void test_messages(void) {
    char* s = eval_to_string("Check[Trager`ElementaryIntegralQ[x^3/Sqrt[x^6 + 2], x], \"msg\"]");
    ASSERT_STR_EQ(s, "False");          /* Integrate::nonelem stays inside */
    free(s);
    s = eval_to_string("Check[Bronstein`ElementaryIntegralQ[BesselJ[0, x], x], \"msg\"]");
    ASSERT_STR_EQ(s, "\"msg\"");        /* ElementaryIntegralQ::undec */
    free(s);
}

/* ---- display: the short name only when it reads back as the symbol ------- */
static void test_display(void) {
    /* every package is read by now, and each exports ElementaryIntegralQ:
     * the short name is ambiguous, so the unevaluated call keeps its context */
    char* s = eval_to_string("Quiet[Trager`ElementaryIntegralQ[E^x/x, x]]");
    ASSERT_STR_EQ(s, "Trager`ElementaryIntegralQ[E^x/x, x]");
    free(s);
    /* a missing symbol of a read (visible) kernel package is named in full */
    Expr* q = parse_expression("Information[\"GeneralisedGoursat`NoSuchSymbolHere\"]");
    Expr* r = evaluate(q);
    ASSERT(r && r->type == EXPR_STRING);
    ASSERT_STR_EQ(r->data.string,
                  "No information available for symbol \"GeneralisedGoursat`NoSuchSymbolHere\".");
    expr_free(r);
    expr_free(q);
}

int main(void) {
    symtab_init();
    core_init();

    printf("=== Trager` / Bronstein` / GeneralisedGoursat` ElementaryIntegralQ ===\n");
    TEST(test_usage_before_load);       /* first: before any package is read */
    TEST(test_trager);
    TEST(test_bronstein);
    TEST(test_generalised_goursat);
    TEST(test_messages);
    TEST(test_display);
    printf("All method ElementaryIntegralQ tests passed.\n");

    symtab_clear();
    return 0;
}
