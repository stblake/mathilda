/* test_crc_corpus.c
 *
 * Corpus runner for the CRC integral table (src/internal/CRCMathTablesIntegrals.m).
 *
 * Loads ../CRCIntegralsCorpus.m — a List of {integrand, var} pairs that
 * each exercise one rule from the CRC table.  For every pair the runner
 *
 *   1. computes  r = Integrate[integrand, var, Method -> "CRCTable"]
 *      (and, when the stage declines, the rule's raw IntegrateTable answer,
 *      so a rule the run-time check rejects still counts as wrong here)
 *   2. computes  d = D[r, var] - integrand
 *   3. checks    d == 0 numerically at points on both sides of the origin and
 *      over several periods, wherever the integrand is real (the symbolic
 *      Simplify[Cancel[Together[d]]] == 0 decides only when no point is)
 *
 * A case is "diff_zero" iff (3) succeeds.  Anything else — unevaluated,
 * diff nonzero, child timeout, child crash — is a regression flagged by
 * the test summary at the end.  The differential check is the same
 * pattern used by test_intrat_corpus.c, with the simplifier swapped to
 * Simplify[Cancel[Together[..]]] per project preference for CRC results
 * which often involve nested radicals / log arguments.
 *
 * Each case runs in a forked child with a per-case wall-clock timeout
 * so a single misbehaving rule cannot stall the whole run or corrupt
 * evaluator state between cases.
 */

#include "test_utils.h"
#include "expr.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <signal.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <time.h>

void symtab_init(void);
void core_init(void);

extern char* expr_to_string(struct Expr*);

static bool expr_contains_head_named(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_FUNCTION) {
        if (e->data.function.head
            && e->data.function.head->type == EXPR_SYMBOL
            && strcmp(e->data.function.head->data.symbol.name, name) == 0) {
            return true;
        }
        if (expr_contains_head_named(e->data.function.head, name)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (expr_contains_head_named(e->data.function.args[i], name)) return true;
        }
    }
    return false;
}

/* Diff-zero check: try symbolic first, fall back to numeric.
 *
 * Symbolic: Simplify[Cancel[Together[diff]]] == 0.  Together puts
 * everything over a common denominator; Cancel removes the GCD of
 * numerator and denominator; Simplify mops up the remaining residue.
 * This catches rational and algebraic-rational diffs.
 *
 * Numeric fallback: substitute the integration variable with three
 * concrete real values (1.7, 0.3, 2.6) and confirm |diff| is below
 * ~1e-8 at every sample.  This catches nested-radical normalization
 * cases like  1/Sqrt[1 - x^2/4] vs 2/Sqrt[4 - x^2]  which Simplify
 * cannot collapse but which N[] resolves trivially.  A pure-symbolic
 * check would mark these as DIFF_NONZERO even though the integral is
 * correct, so the numeric pass is essential coverage for CRC results
 * that drag radicals through Abs[a] / Abs[c] / branch-cut factors. */
/* True when an N[..] result is "real and finite" — a real/integer node,
 * or a Complex[..] with negligible imaginary part.  Used to filter
 * branch-cut samples in numeric_is_zero: a sample where the integrand
 * goes complex (e.g. Sqrt[(1+x)/(1-x)] at x = 1.7) or singular (e.g.
 * ArcSec[0.2], 1/Sqrt[1 - 4x^2] at x = 1) is outside the rule's natural
 * real domain and cannot meaningfully witness the antiderivative's
 * correctness — the diff there is dominated by branch choices /
 * directed-infinity arithmetic, not by the rule.  Anything that isn't
 * a finite real (ComplexInfinity, Indeterminate, unevaluated symbols,
 * etc.) is rejected. */
static bool n_value_is_real(Expr* nv, double tol) {
    if (!nv) return false;
    if (nv->type == EXPR_REAL || nv->type == EXPR_INTEGER) return true;
    if (nv->type == EXPR_FUNCTION
        && nv->data.function.head
        && nv->data.function.head->type == EXPR_SYMBOL
        && strcmp(nv->data.function.head->data.symbol.name, "Complex") == 0
        && nv->data.function.arg_count == 2) {
        Expr* re = nv->data.function.args[0];
        Expr* im = nv->data.function.args[1];
        /* Both parts must be finite numerics. */
        if (re->type != EXPR_REAL && re->type != EXPR_INTEGER) return false;
        if (im->type != EXPR_REAL && im->type != EXPR_INTEGER) return false;
        double iv = (im->type == EXPR_REAL) ? im->data.real
                  : (double)im->data.integer;
        return iv >= -tol && iv <= tol;
    }
    return false;
}

/* Evaluate `expr /. var -> sample` numerically, returning a fresh Expr.
 * Caller owns the result. */
static Expr* eval_at_point(Expr* expr, Expr* var, double sample) {
    Expr* rule = expr_new_function(expr_new_symbol("Rule"),
        (Expr*[]){ expr_copy(var), expr_new_real(sample) }, 2);
    Expr* sub = expr_new_function(expr_new_symbol("ReplaceAll"),
        (Expr*[]){ expr_copy(expr), rule }, 2);
    Expr* nv_call = expr_new_function(expr_new_symbol("N"),
        (Expr*[]){ sub }, 1);
    Expr* nv = evaluate(nv_call);
    expr_free(nv_call);
    return nv;
}

static bool n_value_near_zero(Expr* nv, double tol) {
    if (nv->type == EXPR_REAL) {
        double v = nv->data.real;
        return v >= -tol && v <= tol;
    }
    if (nv->type == EXPR_INTEGER && nv->data.integer == 0) return true;
    if (nv->type == EXPR_FUNCTION
        && nv->data.function.head
        && nv->data.function.head->type == EXPR_SYMBOL
        && strcmp(nv->data.function.head->data.symbol.name, "Complex") == 0
        && nv->data.function.arg_count == 2) {
        Expr* re = nv->data.function.args[0];
        Expr* im = nv->data.function.args[1];
        double rv = (re->type == EXPR_REAL) ? re->data.real
                  : (re->type == EXPR_INTEGER) ? (double)re->data.integer
                  : 1.0;
        double iv = (im->type == EXPR_REAL) ? im->data.real
                  : (im->type == EXPR_INTEGER) ? (double)im->data.integer
                  : 1.0;
        return rv >= -tol && rv <= tol && iv >= -tol && iv <= tol;
    }
    return false;
}

/* Real part of a finite numeric node (Integer, Real, Complex[re, im]). */
static double n_value_abs(Expr* nv) {
    if (nv->type == EXPR_REAL) return nv->data.real < 0 ? -nv->data.real : nv->data.real;
    if (nv->type == EXPR_INTEGER) return nv->data.integer < 0 ? -(double)nv->data.integer
                                                              : (double)nv->data.integer;
    if (nv->type == EXPR_FUNCTION && nv->data.function.arg_count == 2) {
        Expr* re = nv->data.function.args[0];
        double rv = (re->type == EXPR_REAL) ? re->data.real
                  : (re->type == EXPR_INTEGER) ? (double)re->data.integer : 0.0;
        return rv < 0 ? -rv : rv;
    }
    return 0.0;
}

/* numeric_check — the real-line verification of D[r, x] - integrand.
 *
 * The diff is evaluated at sample points on BOTH sides of the origin and over
 * several periods (|x| from 0.31 to 27.1, the point set of the table's own
 * run-time check, src/internal/IntegralTableCheck.m).  A sample where the
 * integrand is not finite-real is outside its real domain and is skipped: the
 * table formulas are real-variable statements, and outside the real domain the
 * diff is dominated by branch choices.  Every in-domain sample must agree.
 *
 * Sampling only 0 < x < 2.6 admitted formulas that are right on one component
 * of the real domain and wrong on the others: ArcSec[x/c] for
 * Int c/(x Sqrt[x^2 - c^2]) dx (its derivative is c/(|x| Sqrt[x^2 - c^2]),
 * wrong for x < -c: Formulas 171, 178, 181, ...), and the Cos[c x] vs
 * Abs[Cos[c x]] sign of Formula 422's 1/Sqrt[a + b Tan[c x]^2], wrong on every
 * other period.
 *
 * Returns +1 when every in-domain sample agrees and there is at least one,
 * -1 on any disagreement, 0 when no sample is in the real domain. */
static int numeric_check(Expr* diff, Expr* var, Expr* integrand) {
    static const double base[] = { 0.31, 0.77, 1.43, 2.29, 3.5, 4.1, 5.03,
                                   6.7, 9.3, 13.7, 27.1 };
    static const size_t nb = sizeof(base) / sizeof(base[0]);

    if (var->type != EXPR_SYMBOL) return -1;

    size_t in_domain = 0;
    for (size_t k = 0; k < 2 * nb; k++) {
        double sample = k < nb ? base[k] : -base[k - nb];
        Expr* nint = eval_at_point(integrand, var, sample);
        bool integrand_real = n_value_is_real(nint, 1e-9);
        double scale = integrand_real ? n_value_abs(nint) : 0.0;
        expr_free(nint);
        if (!integrand_real) continue;

        Expr* nv = eval_at_point(diff, var, sample);
        /* Skip if the diff itself is not finite — e.g. the sample sits
         * exactly on a domain boundary (ArcSec[1]) where 1/Sqrt[..] = 1/0;
         * the limit is finite, N[] just cannot see through 0/0. */
        if (!n_value_is_real(nv, 1e300)) {
            expr_free(nv);
            continue;
        }
        bool point_zero = n_value_near_zero(nv, 1e-7 * (scale > 1.0 ? scale : 1.0));
        expr_free(nv);

        if (!point_zero) {
            fprintf(stderr, "      -> residual at x = %g\n", sample);
            return -1;
        }
        in_domain++;
    }
    return in_domain > 0 ? 1 : 0;
}

static bool symbolic_is_zero(Expr* diff) {
    Expr* tg_call = expr_new_function(expr_new_symbol("Together"),
        (Expr*[]){ expr_copy(diff) }, 1);
    Expr* tg = evaluate(tg_call);
    expr_free(tg_call);

    Expr* cn_call = expr_new_function(expr_new_symbol("Cancel"),
        (Expr*[]){ tg }, 1);
    Expr* cn = evaluate(cn_call);
    expr_free(cn_call);

    Expr* s_call = expr_new_function(expr_new_symbol("Simplify"),
        (Expr*[]){ cn }, 1);
    Expr* s = evaluate(s_call);
    expr_free(s_call);

    bool is_zero = false;
    if (s->type == EXPR_INTEGER && s->data.integer == 0) {
        is_zero = true;
    } else if (s->type == EXPR_REAL) {
        double v = s->data.real;
        if (v >= -1e-9 && v <= 1e-9) is_zero = true;
    }
    expr_free(s);
    return is_zero;
}

/* The numeric real-line check always runs and decides: a symbolic zero cannot
 * overrule a sample where the derivative and the integrand disagree (a
 * simplifier that treats Sqrt[x^2] as x would hide exactly the branch errors
 * the samples catch).  Only when no sample is in the real domain does the
 * symbolic test decide alone. */
static bool is_zero_after_simplify(Expr* diff, Expr* var, Expr* integrand) {
    int nc = numeric_check(diff, var, integrand);
    if (nc < 0) return false;
    if (nc > 0) return true;
    return symbolic_is_zero(diff);
}

#define CORPUS_PER_CASE_TIMEOUT_SEC 5

enum {
    CORPUS_DIFF_ZERO    = 'Z',
    CORPUS_DIFF_NONZERO = 'D',
    CORPUS_UNEVALUATED  = 'U',
    /* a rule's answer verifies here but the run-time check declined it */
    CORPUS_CHECK_REJECTED = 'R',
};

int main(int argc, char** argv) {
    alarm(0);
    setvbuf(stderr, NULL, _IONBF, 0);

    const char* corpus_file =
        (argc > 1) ? argv[1] : "../CRCIntegralsCorpus.m";

    symtab_init();
    core_init();

    fprintf(stderr, "==> corpus file: %s\n", corpus_file);

    char get_buf[1024];
    snprintf(get_buf, sizeof(get_buf), "Get[\"%s\"]", corpus_file);
    Expr* get_call = parse_expression(get_buf);
    ASSERT(get_call != NULL);
    Expr* tests = evaluate(get_call);
    expr_free(get_call);

    if (!tests || tests->type != EXPR_FUNCTION
        || !tests->data.function.head
        || tests->data.function.head->type != EXPR_SYMBOL
        || strcmp(tests->data.function.head->data.symbol.name, "List") != 0) {
        fprintf(stderr,
            "FAIL: could not load %s as a List.\n", corpus_file);
        if (tests) expr_free(tests);
        ASSERT(false);
        return 1;
    }

    size_t n = tests->data.function.arg_count;
    fprintf(stderr, "==> CRC corpus: %zu cases\n", n);

    int diff_zero    = 0;
    int diff_nonzero = 0;
    int unevaluated  = 0;
    int check_rejected = 0;
    int malformed    = 0;
    int timed_out    = 0;
    int crashed      = 0;

    for (size_t i = 0; i < n; i++) {
        Expr* pair = tests->data.function.args[i];
        if (pair->type != EXPR_FUNCTION
            || !pair->data.function.head
            || pair->data.function.head->type != EXPR_SYMBOL
            || strcmp(pair->data.function.head->data.symbol.name, "List") != 0
            || pair->data.function.arg_count < 2) {
            malformed++;
            fprintf(stderr, "  [%3zu/%zu] MALFORMED\n", i + 1, n);
            continue;
        }
        Expr* integrand = pair->data.function.args[0];
        Expr* var       = pair->data.function.args[1];

        char* in_str = expr_to_string(integrand);
        fprintf(stderr, "  [%3zu/%zu] %s\n", i + 1, n, in_str);
        free(in_str);

        int pipefd[2];
        if (pipe(pipefd) != 0) {
            fprintf(stderr, "      -> pipe() failed; skipping\n");
            crashed++;
            continue;
        }
        pid_t pid = fork();
        if (pid < 0) {
            fprintf(stderr, "      -> fork() failed; skipping\n");
            close(pipefd[0]); close(pipefd[1]);
            crashed++;
            continue;
        }

        if (pid == 0) {
            /* --- Child --- */
            close(pipefd[0]);
            char code = CORPUS_UNEVALUATED;

            alarm(CORPUS_PER_CASE_TIMEOUT_SEC);

            /* Build Integrate[f, x, Method -> "CRCTable"] to bypass
             * Rational stages and exercise the CRC rules
             * directly. */
            Expr* method_rule = expr_new_function(expr_new_symbol("Rule"),
                (Expr*[]){
                    expr_new_symbol("Method"),
                    expr_new_string("CRCTable")
                }, 2);
            Expr* int_call = expr_new_function(expr_new_symbol("Integrate"),
                (Expr*[]){
                    expr_copy(integrand),
                    expr_copy(var),
                    method_rule
                }, 3);
            Expr* result = evaluate(int_call);
            expr_free(int_call);

            /* Any of the three integrator heads anywhere in the
             * result counts as unevaluated.  The CRC table's recursive
             * reduction rules (Formula 26, 38, 67, ...) leave residual
             * `IntegrateTable[..]` calls when the inner integrand
             * doesn't match another stored rule; these surface as
             * subterms of an otherwise closed expression.  Top-level
             * matching alone misses them. */
            bool is_unevaluated =
                expr_contains_head_named(result, "Integrate")
                || expr_contains_head_named(result, "Integrate`CRCTable")
                || expr_contains_head_named(result, "IntegrateTable");

            /* The stage declined.  It may have declined because a rule fired
             * and its answer failed the table's run-time real-line check: look
             * at the rule's raw answer, so a wrong rule is still a DIFF
             * NONZERO here rather than hiding as "unevaluated", and a correct
             * answer the run-time check rejected is flagged too. */
            bool raw_answer = false;
            if (is_unevaluated) {
                Expr* raw_call = expr_new_function(expr_new_symbol("IntegrateTable"),
                    (Expr*[]){ expr_copy(integrand), expr_copy(var) }, 2);
                Expr* raw = evaluate(raw_call);
                expr_free(raw_call);
                if (raw && !expr_contains_head_named(raw, "IntegrateTable")
                    && !(raw->type == EXPR_SYMBOL && strcmp(raw->data.symbol.name, "$Failed") == 0)) {
                    if (result) expr_free(result);
                    result = raw;
                    raw_answer = true;
                    is_unevaluated = false;
                } else if (raw) {
                    expr_free(raw);
                }
            }

            if (is_unevaluated) {
                code = CORPUS_UNEVALUATED;
            } else {
                Expr* d_call = expr_new_function(expr_new_symbol("D"),
                    (Expr*[]){ expr_copy(result), expr_copy(var) }, 2);
                Expr* d_res = evaluate(d_call);
                expr_free(d_call);

                Expr* neg_int = expr_new_function(expr_new_symbol("Times"),
                    (Expr*[]){
                        expr_new_integer(-1),
                        expr_copy(integrand)
                    }, 2);
                Expr* diff_raw = expr_new_function(expr_new_symbol("Plus"),
                    (Expr*[]){ d_res, neg_int }, 2);
                Expr* diff = evaluate(diff_raw);
                expr_free(diff_raw);

                bool zero = is_zero_after_simplify(diff, var, integrand);
                code = zero ? (raw_answer ? CORPUS_CHECK_REJECTED : CORPUS_DIFF_ZERO)
                            : CORPUS_DIFF_NONZERO;
                expr_free(diff);
            }
            alarm(0);
            if (result) expr_free(result);

            ssize_t w = write(pipefd[1], &code, 1);
            (void)w;
            close(pipefd[1]);
            _exit(0);
        }

        /* --- Parent --- */
        close(pipefd[1]);

        time_t deadline = time(NULL) + CORPUS_PER_CASE_TIMEOUT_SEC + 1;
        int status = 0;
        bool reaped = false;
        while (time(NULL) < deadline) {
            pid_t r = waitpid(pid, &status, WNOHANG);
            if (r == pid) { reaped = true; break; }
            if (r < 0) break;
            usleep(50000);
        }
        if (!reaped) {
            kill(pid, SIGKILL);
            waitpid(pid, &status, 0);
            close(pipefd[0]);
            timed_out++;
            fprintf(stderr, "      -> TIMEOUT (>%ds)\n",
                    CORPUS_PER_CASE_TIMEOUT_SEC);
            continue;
        }

        char code = 0;
        ssize_t r = read(pipefd[0], &code, 1);
        close(pipefd[0]);

        if (r != 1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
            if (WIFSIGNALED(status) && WTERMSIG(status) == SIGALRM) {
                timed_out++;
                fprintf(stderr, "      -> TIMEOUT (child alarm)\n");
                continue;
            }
            crashed++;
            fprintf(stderr,
                "      -> CRASH (exit %d, sig %d)\n",
                WIFEXITED(status) ? WEXITSTATUS(status) : -1,
                WIFSIGNALED(status) ? WTERMSIG(status)  : 0);
            continue;
        }

        switch (code) {
            case CORPUS_DIFF_ZERO:    diff_zero++;    break;
            case CORPUS_DIFF_NONZERO: {
                diff_nonzero++;
                char* in = expr_to_string(integrand);
                fprintf(stderr,
                    "      -> DIFF NONZERO  (integrand: %s)\n", in);
                free(in);
                fflush(stderr);
                break;
            }
            case CORPUS_CHECK_REJECTED: {
                check_rejected++;
                char* in = expr_to_string(integrand);
                fprintf(stderr,
                    "      -> CORRECT BUT DECLINED by the run-time check  (integrand: %s)\n", in);
                free(in);
                break;
            }
            case CORPUS_UNEVALUATED:
                unevaluated++;
                fprintf(stderr, "      -> UNEVALUATED\n");
                break;
            default:
                crashed++;
                fprintf(stderr, "      -> UNKNOWN classification 0x%02x\n",
                        (unsigned char)code);
                break;
        }
    }
    expr_free(tests);

    fprintf(stderr, "\n=== CRC integral corpus result ===\n");
    fprintf(stderr, "  Total cases:                  %zu\n", n);
    fprintf(stderr, "  Closed (diff zero):           %d  %.1f%%\n",
            diff_zero, n ? 100.0 * diff_zero / n : 0.0);
    fprintf(stderr, "  Diff nonzero  (REGRESSION):   %d\n", diff_nonzero);
    fprintf(stderr, "  Unevaluated:                  %d\n", unevaluated);
    fprintf(stderr, "  Correct, declined by check:   %d\n", check_rejected);
    fprintf(stderr, "  Timed out (>%d s/case):       %d\n",
            CORPUS_PER_CASE_TIMEOUT_SEC, timed_out);
    fprintf(stderr, "  Crashed (child fault):        %d\n", crashed);
    fprintf(stderr, "  Malformed (test file issue):  %d\n", malformed);
    fprintf(stderr, "===================================\n");

    /* The diff-nonzero pile is the hard regression bar: rules whose
     * Integrate output exists but does not differentiate back to the
     * integrand.  This is always a real correctness bug.  Unevaluated
     * / timeout / crash counts are tracked but tolerated until the
     * supporting machinery (e.g. nested-radical simplifier coverage)
     * is in place.  See tasks/lessons.md / Mathilda_spec.md for the
     * running baseline.
     *
     * Treat the test as passing when no DIFF NONZERO case is detected.
     * Raise this if integration improvements legitimately exceed the
     * cap; never lower it without investigating each regression. */
    /* The baseline is 0.  It was 3 until 2026-11-28: the three
     * `1/Sqrt[a + b Tan[c x]^2]` cases (Formula 422) were filed as "correct
     * on the principal real domain" because the diff vanished where
     * Cos[c x] > 0 -- but the integrand is real on every period and the
     * answer was wrong on every other one.  The rule now uses
     * Sin[c x] Sign[Cos[c x]] = Tan[c x]/Sqrt[1 + Tan[c x]^2] and closes.
     * A case that "differentiates back on part of its real domain" is a
     * wrong answer, never a baseline entry.
     *
     * Treat the test as passing when no DIFF NONZERO case appears. */
    const int CORPUS_DIFF_NONZERO_BASELINE = 0;
    if (check_rejected > 0) {
        fprintf(stderr,
            "FAIL: %d correct table answer(s) declined by the run-time "
            "real-line check.\n", check_rejected);
        return 1;
    }
    if (diff_nonzero > CORPUS_DIFF_NONZERO_BASELINE) {
        fprintf(stderr,
            "FAIL: %d case(s) closed but did not differentiate back to "
            "the integrand (above baseline %d).\n",
            diff_nonzero, CORPUS_DIFF_NONZERO_BASELINE);
        return 1;
    }

    return 0;
}
