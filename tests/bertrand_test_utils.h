/* bertrand_test_utils.h -- shared helpers for the Bertrand (hyperelliptic
 * integration) suites, src/internal/bertrand/.
 *
 * The Trager helpers (TR_EQ, TR_TRUE, TR_ANTIDERIV, tr_eval) are reused; the
 * package is loaded once and both private contexts are put on $ContextPath, so
 * the suites call the bt* routines and Trager's field layer by short name. */
#ifndef BERTRAND_TEST_UTILS_H
#define BERTRAND_TEST_UTILS_H

#include "trager_test_utils.h"

/* Start the kernel and load the Bertrand package (which loads Trager's). */
static void bt_init(void) {
    tr_init();
    char* r = tr_eval("LoadModule[\"bertrand/Bertrand.m\"]");
    free(r);
    r = tr_eval("$ContextPath = Append[$ContextPath, \"Bertrand`Private`\"]; True");
    free(r);
}

/* Integrate f by Method -> "Bertrand" and assert a verified antiderivative
 * (PossibleZeroQ only: the package verifies before it answers, and a correct
 * answer PossibleZeroQ cannot confirm would be a PossibleZeroQ bug). */
static void bt_antideriv(const char* f, const char* file, int line) {
    char buf[16384];
    snprintf(buf, sizeof buf,
             "Module[{btF = Integrate[%s, x, Method -> \"Bertrand\"]},"
             " FreeQ[btF, Integrate] && !ListQ[btF] && TrueQ[PossibleZeroQ[D[btF, x] - (%s)]]]",
             f, f);
    tr_eq(buf, "True", file, line);
}
#define BT_ANTIDERIV(f) bt_antideriv((f), __FILE__, __LINE__)

/* Bertrand`BertrandIntegrate returns a non-elementarity certificate for f. */
static void bt_nonelem(const char* f, const char* file, int line) {
    char buf[16384];
    snprintf(buf, sizeof buf,
             "MatchQ[Bertrand`BertrandIntegrate[%s, x], {\"not elementary\", _String}]", f);
    tr_eq(buf, "True", file, line);
}
#define BT_NONELEM(f) bt_nonelem((f), __FILE__, __LINE__)

/* Bertrand`BertrandIntegrate declines f ({"failed", reason}), and
 * Integrate[f, x, Method -> "Bertrand"] stays unevaluated. */
static void bt_decline(const char* f, const char* file, int line) {
    char buf[16384];
    snprintf(buf, sizeof buf,
             "MatchQ[Bertrand`BertrandIntegrate[%s, x], {\"failed\", _String}] &&"
             " MatchQ[Quiet[Integrate[%s, x, Method -> \"Bertrand\"]],"
             " HoldPattern[Integrate[_, x, Method -> \"Bertrand\"]]]", f, f);
    tr_eq(buf, "True", file, line);
}
#define BT_DECLINE(f) bt_decline((f), __FILE__, __LINE__)

#endif /* BERTRAND_TEST_UTILS_H */
