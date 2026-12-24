/* test_signal_util.h — shared checks for the signal-processing suites
 * (tests/test_signal_*.c).
 *
 * Expected values are scipy.signal's, recorded once by tools/signal_oracle.py
 * and checked in as literals: no Python runs at test time. Tolerances are
 * relative to the largest expected magnitude.
 *
 * The cross-surface check is the one the CLAUDE.md packed-array rule asks for:
 * the same expression over a plain List, a packed List, a visible NDArray and
 * a Compile[]d function must agree to the bit, and the compiled call must not
 * have fallen back to the interpreter (compiled_function_fallback_count).
 */
#ifndef MATHILDA_TEST_SIGNAL_UTIL_H
#define MATHILDA_TEST_SIGNAL_UTIL_H

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "ndarray.h"
#include "compile/compile.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline Expr* sig_test_eval(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT_MSG(p != NULL, "parse failed: %s", input);
    Expr* r = evaluate(p);
    expr_free(p);
    return r;
}

static inline void sig_assert_true(const char* input) {
    Expr* r = sig_test_eval(input);
    bool ok = r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    if (!ok) {
        char* s = expr_to_string(r);
        ASSERT_MSG(0, "expected True: %s\n  got: %s", input, s);
        free(s);
    }
    expr_free(r);
}

/* One element of a (possibly packed) numeric result as (re, im). */
static inline bool sig_elem(const Expr* r, size_t k, double* re, double* im) {
    if (r->type == EXPR_NDARRAY) {
        ndt_get(r->data.ndarray.data, k, r->data.ndarray.dtype, re, im);
        return true;
    }
    if (r->type != EXPR_FUNCTION || k >= r->data.function.arg_count) return false;
    const Expr* e = r->data.function.args[k];
    if (e->type == EXPR_REAL) { *re = e->data.real; *im = 0.0; return true; }
    if (e->type == EXPR_INTEGER) { *re = (double)e->data.integer; *im = 0.0; return true; }
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, "Complex") == 0) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        *re = a->type == EXPR_REAL ? a->data.real : (double)a->data.integer;
        *im = b->type == EXPR_REAL ? b->data.real : (double)b->data.integer;
        return true;
    }
    return false;
}

static inline size_t sig_len(const Expr* r) {
    if (r->type == EXPR_NDARRAY) return ndarray_size(r);
    if (r->type == EXPR_FUNCTION) return r->data.function.arg_count;
    return 0;
}

/* `input` evaluates to a flat real vector equal to want[0..n) within a
 * relative tolerance `rtol` (of the largest |want|). */
static inline void sig_chk_vec(const char* input, const double* want, size_t n, double rtol) {
    Expr* r = sig_test_eval(input);
    char* s = NULL;
    size_t m = sig_len(r);
    if (m != n) {
        s = expr_to_string(r);
        ASSERT_MSG(0, "%s: length %zu, expected %zu\n  got: %s", input, m, n, s);
    }
    double scale = 0.0;
    for (size_t k = 0; k < n; k++) if (fabs(want[k]) > scale) scale = fabs(want[k]);
    if (scale == 0.0) scale = 1.0;
    for (size_t k = 0; k < n; k++) {
        double re, im;
        ASSERT_MSG(sig_elem(r, k, &re, &im), "%s: element %zu not numeric", input, k);
        if (!(fabs(re - want[k]) <= rtol * scale) || im != 0.0) {
            s = expr_to_string(r);
            ASSERT_MSG(0, "%s: element %zu = %.17g%+.17gi, expected %.17g (rtol %g)\n  got: %s",
                       input, k, re, im, want[k], rtol, s);
        }
    }
    free(s);
    expr_free(r);
}

/* As sig_chk_vec for a complex vector: want is interleaved (re, im). */
static inline void sig_chk_cvec(const char* input, const double* want, size_t n, double rtol) {
    Expr* r = sig_test_eval(input);
    size_t m = sig_len(r);
    ASSERT_MSG(m == n, "%s: length %zu, expected %zu", input, m, n);
    double scale = 0.0;
    for (size_t k = 0; k < n; k++) {
        double a = hypot(want[2*k], want[2*k+1]);
        if (a > scale) scale = a;
    }
    if (scale == 0.0) scale = 1.0;
    for (size_t k = 0; k < n; k++) {
        double re, im;
        ASSERT_MSG(sig_elem(r, k, &re, &im), "%s: element %zu not numeric", input, k);
        if (!(hypot(re - want[2*k], im - want[2*k+1]) <= rtol * scale)) {
            char* s = expr_to_string(r);
            ASSERT_MSG(0, "%s: element %zu = %.17g%+.17gi, expected %.17g%+.17gi\n  got: %s",
                       input, k, re, im, want[2*k], want[2*k+1], s);
            free(s);
        }
    }
    expr_free(r);
}

/* The cross-surface identity. `tmpl` is an expression with `#1` .. `#k`
 * slots, `args` the k data literals (plain Lists) and `cargs` the Compile[]
 * argument declarations (e.g. "{a, _Real, 1}, {x, _Real, 1}"), `body` the
 * compiled body over those names. Asserts:
 *   plain List == packed List (Developer`ToPackedArray) == Normal[NDArray]
 *   == Normal[compiled], all with SameQ (bit-identical), and the compiled call
 *   did not fall back to the interpreter. */
static inline void sig_chk_surfaces(const char* fn, const char* const* args, int k,
                                    const char* cargs, const char* body) {
    /* Buffers sized from the arguments: a test signal of a few hundred
     * samples is a 10 KB literal, and a fixed buffer overflowed (FORTIFY
     * trapped the snprintf whose remaining size had gone negative). */
    size_t need = strlen(fn) + (cargs ? strlen(cargs) : 0) + (body ? strlen(body) : 0) + 256;
    for (int i = 0; i < k; i++) need += strlen(args[i]) + 64;
    char* plain = malloc(need);
    char* packed = malloc(need);
    char* nd = malloc(need);
    char* comp = malloc(need);
    char* t1 = malloc(3 * need);
    size_t p = (size_t)snprintf(plain, need, "(%s)[", fn);
    size_t q = (size_t)snprintf(packed, need, "(%s)[", fn);
    size_t r = (size_t)snprintf(nd, need, "Normal[(%s)[", fn);
    for (int i = 0; i < k; i++) {
        const char* sep = i ? ", " : "";
        p += (size_t)snprintf(plain + p, need - p, "%s%s", sep, args[i]);
        q += (size_t)snprintf(packed + q, need - q, "%sToPackedArray[%s]", sep, args[i]);
        /* NDArray[] makes float64 by default; an all-integer literal keeps
         * its int64 dtype, as its packed form does. */
        bool ints = strpbrk(args[i], ".I") == NULL;
        r += (size_t)snprintf(nd + r, need - r, ints ? "%sNDArray[%s, DataType -> \"int64\"]"
                                                     : "%sNDArray[%s]", sep, args[i]);
    }
    snprintf(plain + p, need - p, "]");
    snprintf(packed + q, need - q, "]");
    snprintf(nd + r, need - r, "]]");

    snprintf(t1, 3 * need, "(%s) === (%s)", plain, packed);
    sig_assert_true(t1);
    snprintf(t1, 3 * need, "(%s) === (%s)", plain, nd);
    sig_assert_true(t1);

    if (cargs && body) {
        size_t c = (size_t)snprintf(comp, need, "Normal[Compile[{%s}, %s][", cargs, body);
        for (int i = 0; i < k; i++)
            c += (size_t)snprintf(comp + c, need - c, "%s%s", i ? ", " : "", args[i]);
        snprintf(comp + c, need - c, "]]");
        uint64_t before = compiled_function_fallback_count();
        snprintf(t1, 3 * need, "(%s) === (%s)", plain, comp);
        sig_assert_true(t1);
        uint64_t after = compiled_function_fallback_count();
        ASSERT_MSG(after == before, "compiled call fell back to the interpreter: %.300s", comp);
        snprintf(t1, 3 * need,
                 "Lookup[CompileDiagnostics[{%s}, %s], \"Compiled\"] === True", cargs, body);
        sig_assert_true(t1);
    }
    free(plain); free(packed); free(nd); free(comp); free(t1);
}

#endif /* MATHILDA_TEST_SIGNAL_UTIL_H */
