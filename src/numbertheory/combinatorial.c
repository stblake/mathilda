/* combinatorial.c -- integer roots, digit reversal, Carmichael's function,
 * the classical combinatorial numbers and the divisor predicates:
 *
 *   IntegerSqrt[n]            floor(sqrt(n))
 *   IntegerReverse[n, b, len] the base-b digits of n reversed
 *   CarmichaelLambda[n]       the exponent of the group (Z/nZ)^*
 *   CatalanNumber[n]          Binomial[2n, n]/(n + 1), and its Gamma continuation
 *   Subfactorial[n]           the number of derangements of n objects
 *   StirlingS1[n, k]          signed Stirling numbers of the first kind
 *   StirlingS2[n, k]          Stirling numbers of the second kind
 *   PerfectNumberQ[n]         DivisorSigma[1, n] == 2 n
 *   CompositeQ[n]             |n| > 1 and not prime
 *   DivisorSum[n, f(, cond)]  the sum of f[d] over the positive divisors d of n
 *
 * Every integer-valued head has a machine helper in src/ndinteger.c behind it,
 * shared with its NDArray / packed element kernel and with Compile[], so the
 * scalar path dispatches to that SAME helper for an int64 argument and only
 * falls to GMP where the helper declines (the answer leaves int64).  The three
 * surfaces therefore agree by construction. */

#include "numbertheory.h"
#include "numbertheory_internal.h"
#include "arithmetic.h"
#include "eval.h"
#include "sym_names.h"
#include "internal.h"
#include "symtab.h"
#include "attr.h"
#include "parse.h"
#include "ndinteger.h"
#include "message.h"
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <gmp.h>

/* ---- small helpers -------------------------------------------------------- */

/* An exact integer that fits int64. */
static bool cb_int64(const Expr* e, int64_t* out) {
    if (e->type != EXPR_INTEGER) return false;
    *out = e->data.integer;
    return true;
}

/* A number atom or a Rational / Complex number node: the arguments for which
 * a numeric continuation is evaluated. */
static bool cb_is_number(Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    Expr *re, *im;
    if (is_rational_like(e)) return true;
    if (is_complex(e, &re, &im)) return cb_is_number(re) && cb_is_number(im);
    return false;
}

/* mpz -> Integer expression, demoted to int64 when it fits. */
static Expr* cb_from_mpz(const mpz_t v) {
    return expr_bigint_normalize(expr_new_bigint_from_mpz(v));
}

/* Apply the pure function written in `src` (one parameter) to a copy of `arg`
 * and evaluate.  Used for the Gamma-function continuations. */
static Expr* cb_apply_template(const char* src, Expr* arg) {
    Expr* f = parse_expression(src);
    if (!f) return NULL;
    Expr* a[1] = { expr_copy(arg) };
    Expr* call = expr_new_function(f, a, 1);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* ---- IntegerSqrt ---------------------------------------------------------- */

/* IntegerSqrt[n] = Floor[Sqrt[n]] for a nonnegative real number n.  Since
 * floor(sqrt(x)) = isqrt(floor(x)) for x >= 0, a Rational or Real argument is
 * floored first and the exact integer root taken.  Negative and symbolic
 * arguments stay unevaluated. */
Expr* builtin_integersqrt(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* x = res->data.function.args[0];
    int64_t n, r;
    if (cb_int64(x, &n)) return ndint_isqrt_i64(n, &r) ? expr_new_integer(r) : NULL;

    mpz_t v;
    if (expr_is_integer_like(x)) {
        expr_to_mpz(x, v);
    } else if (is_rational_like(x)) {
        mpz_t num, den;
        mpz_inits(num, den, NULL);
        rational_like_to_mpz_pair(x, num, den);
        mpz_init(v);
        mpz_fdiv_q(v, num, den);
        mpz_clears(num, den, NULL);
    } else if (x->type == EXPR_REAL) {
        double d = x->data.real;
        if (!isfinite(d) || d < 0) return NULL;
        mpz_init_set_d(v, floor(d));
    } else {
        return NULL;
    }
    if (mpz_sgn(v) < 0) { mpz_clear(v); return NULL; }
    mpz_sqrt(v, v);
    Expr* out = cb_from_mpz(v);
    mpz_clear(v);
    return out;
}

/* ---- IntegerReverse ------------------------------------------------------- */

/* IntegerReverse[n, b, len] is FromDigits[Reverse[IntegerDigits[n, b, len]], b]
 * with the sign of n: the last len base-b digits of |n| (zero-padded on the
 * left) read backwards.  b defaults to 10 and len to the digit count. */
Expr* builtin_integerreverse(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    if (argc < 1 || argc > 3) {
        mth_message("IntegerReverse", "argb",
                    "IntegerReverse called with %zu arguments; between 1 and 3 arguments are expected.",
                    argc);
        return NULL;
    }
    if (!expr_is_integer_like(A[0])) return NULL;
    int64_t b = 10, len = -1;
    if (argc >= 2 && (!cb_int64(A[1], &b) || b < 2)) return NULL;
    if (argc == 3 && (!cb_int64(A[2], &len) || len < 0)) return NULL;
    int64_t n, r;
    if (len < 0 && cb_int64(A[0], &n) && ndint_integer_reverse_i64(n, b, &r))
        return expr_new_integer(r);

    mpz_t m, acc, d, bz;
    expr_to_mpz(A[0], m);
    int sign = mpz_sgn(m);
    mpz_abs(m, m);
    mpz_inits(acc, d, NULL);
    if (argc >= 2) expr_to_mpz(A[1], bz);   /* inits bz */
    else mpz_init_set_ui(bz, 10);
    int64_t ndig = 0;
    while (mpz_sgn(m) > 0 && (len < 0 || ndig < len)) {
        mpz_fdiv_qr(m, d, m, bz);
        mpz_mul(acc, acc, bz);
        mpz_add(acc, acc, d);
        ndig++;
    }
    /* Leading zeros of the padded digit list become trailing zeros. */
    for (; len >= 0 && ndig < len; ndig++) mpz_mul(acc, acc, bz);
    if (sign < 0) mpz_neg(acc, acc);
    Expr* out = cb_from_mpz(acc);
    mpz_clears(m, acc, d, bz, NULL);
    return out;
}

/* ---- CarmichaelLambda ----------------------------------------------------- */

/* CarmichaelLambda[n]: the smallest m with a^m == 1 (mod n) for every a
 * coprime to n -- the lcm of lambda(p^k) over p^k || n, with lambda(p^k) =
 * p^(k-1)(p - 1) and lambda(2^k) = 2^(k-2) for k >= 3.  lambda(-n) =
 * lambda(n), lambda(1) = 1 and lambda(0) = 0 (as EulerPhi[0] = 0). */
Expr* builtin_carmichaellambda(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* x = res->data.function.args[0];
    int64_t n, r;
    if (cb_int64(x, &n) && ndint_carmichael_lambda_i64(n, &r)) return expr_new_integer(r);
    if (!expr_is_integer_like(x)) return NULL;

    mpz_t m;
    expr_to_mpz(x, m);
    mpz_abs(m, m);
    mpz_t* primes; unsigned long* exps; size_t np;
    bool ok = df_factor_mpz(m, &primes, &exps, &np);
    mpz_clear(m);
    if (!ok) return NULL;
    mpz_t lam, t;
    mpz_init_set_ui(lam, 1);
    mpz_init(t);
    for (size_t i = 0; i < np; i++) {
        if (mpz_cmp_ui(primes[i], 2) == 0) {
            mpz_set_ui(t, 1);
            if (exps[i] == 2) mpz_set_ui(t, 2);
            else if (exps[i] >= 3) mpz_mul_2exp(t, t, exps[i] - 2);
        } else {
            mpz_pow_ui(t, primes[i], exps[i] - 1);
            mpz_t pm1; mpz_init(pm1);
            mpz_sub_ui(pm1, primes[i], 1);
            mpz_mul(t, t, pm1);
            mpz_clear(pm1);
        }
        mpz_lcm(lam, lam, t);
        mpz_clear(primes[i]);
    }
    free(primes); free(exps);
    Expr* out = cb_from_mpz(lam);
    mpz_clears(lam, t, NULL);
    return out;
}

/* ---- CatalanNumber -------------------------------------------------------- */

/* CatalanNumber[n] = Binomial[2n, n]/(n + 1) for an integer n >= 0.  Every
 * other number goes through the continuation 4^n Gamma[n + 1/2]/(Sqrt[Pi]
 * Gamma[n + 2]) (= Gamma[2n + 1]/(Gamma[n + 1] Gamma[n + 2])), which is 0 at a
 * negative integer n <= -2 and -1/2 at n = -1 (the limit). */
Expr* builtin_catalannumber(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* x = res->data.function.args[0];
    int64_t n, r;
    if (cb_int64(x, &n)) {
        if (ndint_catalan_i64(n, &r)) return expr_new_integer(r);
        if (n == -1) return make_rational(-1, 2);
        if (n > 0 && n <= INT64_C(0x3fffffff)) {
            mpz_t c;
            mpz_init(c);
            mpz_bin_uiui(c, (unsigned long)(2 * n), (unsigned long)n);
            mpz_divexact_ui(c, c, (unsigned long)(n + 1));
            Expr* out = cb_from_mpz(c);
            mpz_clear(c);
            return out;
        }
        return NULL;
    }
    if (expr_is_integer_like(x)) return NULL;      /* astronomically large */
    if (!cb_is_number(x)) return NULL;
    return cb_apply_template(
        "Function[{n}, 4^n Gamma[n + 1/2]/(Sqrt[Pi] Gamma[n + 2])]", x);
}

/* ---- Subfactorial --------------------------------------------------------- */

/* Subfactorial[n] = !n, the number of permutations of n objects with no fixed
 * point: !n = n !(n-1) + (-1)^n, !0 = 1 (equivalently round(n!/E) for n >= 1).
 * Defined for nonnegative integers; anything else stays unevaluated. */
Expr* builtin_subfactorial(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* x = res->data.function.args[0];
    int64_t n, r;
    if (!cb_int64(x, &n) || n < 0) return NULL;
    if (ndint_subfactorial_i64(n, &r)) return expr_new_integer(r);
    if (n > INT64_C(0x3fffffff)) return NULL;
    mpz_t d;
    mpz_init_set_ui(d, 1);
    for (int64_t k = 1; k <= n; k++) {
        mpz_mul_ui(d, d, (unsigned long)k);
        if (k & 1) mpz_sub_ui(d, d, 1); else mpz_add_ui(d, d, 1);
    }
    Expr* out = cb_from_mpz(d);
    mpz_clear(d);
    return out;
}

/* ---- StirlingS1 / StirlingS2 ---------------------------------------------- */

/* Stirling numbers past int64.  The second kind by the explicit alternating
 * sum S(n,k) = (1/k!) Sum_{j=0..k} (-1)^j Binomial[k, j] (k - j)^n; the first
 * kind by the banded triangle recurrence |s(i,j)| = (i-1)|s(i-1,j)| +
 * |s(i-1,j-1)| over j in [k - (n - i), k], with sign (-1)^(n-k). */
static Expr* stirling_mpz(int64_t n, int64_t k, bool first_kind) {
    if (n > INT64_C(1000000) || k > n) return NULL;
    mpz_t r;
    mpz_init(r);
    if (!first_kind) {
        mpz_t term, binom, pw;
        mpz_inits(term, binom, pw, NULL);
        mpz_set_ui(binom, 1);
        for (int64_t j = 0; j <= k; j++) {
            if (j > 0) {                      /* Binomial[k, j] from Binomial[k, j-1] */
                mpz_mul_ui(binom, binom, (unsigned long)(k - j + 1));
                mpz_divexact_ui(binom, binom, (unsigned long)j);
            }
            mpz_ui_pow_ui(pw, (unsigned long)(k - j), (unsigned long)n);
            mpz_mul(term, binom, pw);
            if (j & 1) mpz_sub(r, r, term); else mpz_add(r, r, term);
        }
        mpz_fac_ui(term, (unsigned long)k);
        mpz_divexact(r, r, term);
        mpz_clears(term, binom, pw, NULL);
    } else {
        int64_t w = n - k;
        mpz_t* prev = malloc(sizeof(mpz_t) * (size_t)(w + 1));
        mpz_t* cur = malloc(sizeof(mpz_t) * (size_t)(w + 1));
        if (!prev || !cur) { free(prev); free(cur); mpz_clear(r); return NULL; }
        for (int64_t t = 0; t <= w; t++) { mpz_init(prev[t]); mpz_init(cur[t]); }
        int64_t lo_prev = 0, hi_prev = 0;
        mpz_set_ui(prev[0], 1);
        mpz_t tmp; mpz_init(tmp);
        for (int64_t i = 1; i <= n; i++) {
            int64_t lo = k - (n - i); if (lo < 0) lo = 0;
            int64_t hi = i < k ? i : k;
            for (int64_t j = lo; j <= hi; j++) {
                mpz_set_ui(tmp, 0);
                if (j >= lo_prev && j <= hi_prev)
                    mpz_mul_ui(tmp, prev[j - lo_prev], (unsigned long)(i - 1));
                if (j - 1 >= lo_prev && j - 1 <= hi_prev)
                    mpz_add(tmp, tmp, prev[j - 1 - lo_prev]);
                mpz_set(cur[j - lo], tmp);
            }
            mpz_t* sw = prev; prev = cur; cur = sw;
            lo_prev = lo; hi_prev = hi;
        }
        mpz_set(r, prev[k - lo_prev]);
        if ((n - k) & 1) mpz_neg(r, r);
        for (int64_t t = 0; t <= w; t++) { mpz_clear(prev[t]); mpz_clear(cur[t]); }
        free(prev); free(cur);
        mpz_clear(tmp);
    }
    Expr* out = cb_from_mpz(r);
    mpz_clear(r);
    return out;
}

static Expr* stirling_builtin(Expr* res, bool first_kind) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    int64_t n, k, r;
    if (!cb_int64(res->data.function.args[0], &n) ||
        !cb_int64(res->data.function.args[1], &k) || n < 0 || k < 0) return NULL;
    bool ok = first_kind ? ndint_stirling1_i64(n, k, &r) : ndint_stirling2_i64(n, k, &r);
    if (ok) return expr_new_integer(r);
    return stirling_mpz(n, k, first_kind);
}

/* StirlingS1[n, k]: the signed Stirling number of the first kind s(n, k), the
 * coefficient of x^k in the falling factorial x (x-1) ... (x-n+1). */
Expr* builtin_stirlings1(Expr* res) { return stirling_builtin(res, true); }

/* StirlingS2[n, k]: the number of ways to partition n objects into k
 * nonempty subsets. */
Expr* builtin_stirlings2(Expr* res) { return stirling_builtin(res, false); }

/* ---- PerfectNumberQ / CompositeQ ------------------------------------------ */

/* PerfectNumberQ[n]: True when n is a positive integer equal to the sum of its
 * proper divisors (DivisorSigma[1, n] == 2n); False for anything else. */
Expr* builtin_perfectnumberq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1)
        return expr_new_symbol(SYM_False);
    Expr* x = res->data.function.args[0];
    int64_t n, s;
    if (cb_int64(x, &n)) {
        if (n <= 0) return expr_new_symbol(SYM_False);
        if (ndint_divisor_sigma_i64(1, n, &s))
            return expr_new_symbol(s / 2 == n && (s & 1) == 0 ? SYM_True : SYM_False);
    }
    if (!expr_is_integer_like(x)) return expr_new_symbol(SYM_False);
    mpz_t m;
    expr_to_mpz(x, m);
    if (mpz_sgn(m) <= 0) { mpz_clear(m); return expr_new_symbol(SYM_False); }
    /* Every even perfect number is 2^(p-1)(2^p - 1); no odd one is known below
     * 10^1500, so an odd n is decided by the divisor sum all the same. */
    mpz_t* primes; unsigned long* exps; size_t np;
    if (!df_factor_mpz(m, &primes, &exps, &np)) { mpz_clear(m); return NULL; }
    mpz_t sig, t;
    mpz_init_set_ui(sig, 1);
    mpz_init(t);
    for (size_t i = 0; i < np; i++) {     /* sigma(p^e) = (p^(e+1) - 1)/(p - 1) */
        mpz_t pm1; mpz_init(pm1);
        mpz_pow_ui(t, primes[i], exps[i] + 1);
        mpz_sub_ui(t, t, 1);
        mpz_sub_ui(pm1, primes[i], 1);
        mpz_divexact(t, t, pm1);
        mpz_mul(sig, sig, t);
        mpz_clear(pm1);
        mpz_clear(primes[i]);
    }
    free(primes); free(exps);
    mpz_mul_2exp(m, m, 1);
    bool perfect = mpz_cmp(sig, m) == 0;
    mpz_clears(m, sig, t, NULL);
    return expr_new_symbol(perfect ? SYM_True : SYM_False);
}

/* CompositeQ[n]: True when n is an integer with |n| > 1 that is not prime
 * (PrimeQ already treats -p as prime); False for anything else. */
Expr* builtin_compositeq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1)
        return expr_new_symbol(SYM_False);
    Expr* x = res->data.function.args[0];
    if (!expr_is_integer_like(x)) return expr_new_symbol(SYM_False);
    mpz_t m;
    expr_to_mpz(x, m);
    bool small = mpz_cmpabs_ui(m, 1) <= 0;
    mpz_clear(m);
    if (small) return expr_new_symbol(SYM_False);
    Expr* a[1] = { expr_copy(x) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_PrimeQ), a, 1);
    Expr* p = evaluate(call);
    expr_free(call);
    bool prime = p->type == EXPR_SYMBOL && p->data.symbol.name == SYM_True;
    bool decided = p->type == EXPR_SYMBOL &&
                   (p->data.symbol.name == SYM_True || p->data.symbol.name == SYM_False);
    expr_free(p);
    if (!decided) return NULL;
    return expr_new_symbol(prime ? SYM_False : SYM_True);
}

/* ---- DivisorSum ----------------------------------------------------------- */

/* DivisorSum[n, form] is Sum[form[d], {d, Divisors[n]}]; DivisorSum[n, form,
 * cond] keeps only the divisors d for which cond[d] is True.  n must be a
 * positive integer. */
Expr* builtin_divisorsum(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    if (argc < 2 || argc > 3) {
        mth_message("DivisorSum", "argt",
                    "DivisorSum called with %zu arguments; 2 or 3 arguments are expected.", argc);
        return NULL;
    }
    if (!expr_is_integer_like(A[0])) return NULL;
    mpz_t m;
    expr_to_mpz(A[0], m);
    if (mpz_sgn(m) <= 0) { mpz_clear(m); return NULL; }
    Expr* divs;
    if (mpz_cmp_ui(m, 1) == 0) {
        Expr* one[1] = { expr_new_integer(1) };
        divs = expr_new_function(expr_new_symbol(SYM_List), one, 1);
    } else {
        divs = divisors_ordinary(m);
    }
    mpz_clear(m);
    if (!divs) return NULL;
    size_t nd = divs->data.function.arg_count;
    Expr** terms = malloc(sizeof(Expr*) * (nd ? nd : 1));
    size_t nt = 0;
    for (size_t i = 0; i < nd; i++) {
        Expr* d = divs->data.function.args[i];
        if (argc == 3) {
            Expr* ca[1] = { expr_copy(d) };
            Expr* call = expr_new_function(expr_copy(A[2]), ca, 1);
            Expr* c = evaluate(call);
            expr_free(call);
            bool keep = c->type == EXPR_SYMBOL && c->data.symbol.name == SYM_True;
            expr_free(c);
            if (!keep) continue;
        }
        Expr* fa[1] = { expr_copy(d) };
        terms[nt++] = expr_new_function(expr_copy(A[1]), fa, 1);
    }
    expr_free(divs);
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, nt);
    free(terms);
    return sum;
}

/* ---- registration ---------------------------------------------------------- */

void combinatorial_init(void) {
    symtab_add_builtin("IntegerSqrt", builtin_integersqrt);
    symtab_add_builtin("IntegerReverse", builtin_integerreverse);
    symtab_add_builtin("CarmichaelLambda", builtin_carmichaellambda);
    symtab_add_builtin("CatalanNumber", builtin_catalannumber);
    symtab_add_builtin("Subfactorial", builtin_subfactorial);
    symtab_add_builtin("StirlingS1", builtin_stirlings1);
    symtab_add_builtin("StirlingS2", builtin_stirlings2);
    symtab_add_builtin("PerfectNumberQ", builtin_perfectnumberq);
    symtab_add_builtin("CompositeQ", builtin_compositeq);
    symtab_add_builtin("DivisorSum", builtin_divisorsum);

    const char* listable[] = { "IntegerSqrt", "IntegerReverse", "CarmichaelLambda",
                               "StirlingS1", "StirlingS2", "PerfectNumberQ",
                               "CompositeQ" };
    for (size_t i = 0; i < sizeof listable / sizeof listable[0]; i++)
        symtab_get_def(listable[i])->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_get_def("CatalanNumber")->attributes |=
        ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED;
    symtab_get_def("Subfactorial")->attributes |=
        ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED;
    symtab_get_def("DivisorSum")->attributes |= ATTR_PROTECTED;

    symtab_set_docstring("IntegerSqrt",
        "IntegerSqrt[n]\n\tgives Floor[Sqrt[n]] for a nonnegative number n, computed exactly\n"
        "\t(isqrt of Floor[n]). Listable; negative or symbolic n stays unevaluated.");
    symtab_set_docstring("IntegerReverse",
        "IntegerReverse[n]\n\tgives the integer whose decimal digits are those of n reversed.\n"
        "IntegerReverse[n, b]\n\treverses the base-b digits.\n"
        "IntegerReverse[n, b, len]\n\treverses the last len base-b digits of n, zero-padded on the left,\n"
        "\ti.e. FromDigits[Reverse[IntegerDigits[n, b, len]], b]. The sign of n is kept. Listable.");
    symtab_set_docstring("CarmichaelLambda",
        "CarmichaelLambda[n]\n\tgives Carmichael's function lambda(n): the smallest m with a^m == 1 (mod n)\n"
        "\tfor every a coprime to n. CarmichaelLambda[-n] = CarmichaelLambda[n];\n"
        "\tCarmichaelLambda[0] is 0. Listable.");
    symtab_set_docstring("CatalanNumber",
        "CatalanNumber[n]\n\tgives the nth Catalan number Binomial[2n, n]/(n + 1). Other numbers use\n"
        "\tthe continuation 4^n Gamma[n + 1/2]/(Sqrt[Pi] Gamma[n + 2]); CatalanNumber[-1] is -1/2\n"
        "\tand it is 0 at the other negative integers. Listable, NumericFunction.");
    symtab_set_docstring("Subfactorial",
        "Subfactorial[n]\n\tgives the number of permutations of n objects that leave no object fixed,\n"
        "\t!n = n !(n - 1) + (-1)^n with !0 = 1, for a nonnegative integer n. Listable.");
    symtab_set_docstring("StirlingS1",
        "StirlingS1[n, k]\n\tgives the signed Stirling number of the first kind s(n, k): the coefficient of\n"
        "\tx^k in x (x - 1) ... (x - n + 1). Nonnegative integers n, k. Listable.");
    symtab_set_docstring("StirlingS2",
        "StirlingS2[n, k]\n\tgives the Stirling number of the second kind: the number of partitions of a\n"
        "\tset of n elements into k nonempty subsets. Nonnegative integers n, k. Listable.");
    symtab_set_docstring("PerfectNumberQ",
        "PerfectNumberQ[n]\n\tgives True if n is a perfect number (a positive integer equal to the sum of\n"
        "\tits proper divisors, DivisorSigma[1, n] == 2 n), and False otherwise. Listable.");
    symtab_set_docstring("CompositeQ",
        "CompositeQ[n]\n\tgives True if n is a composite integer (|n| > 1 and not prime), and False\n"
        "\totherwise. Listable.");
    symtab_set_docstring("DivisorSum",
        "DivisorSum[n, form]\n\tgives the sum of form[d] over the positive divisors d of the positive integer n.\n"
        "DivisorSum[n, form, cond]\n\tincludes only the divisors d for which cond[d] gives True.");
}
