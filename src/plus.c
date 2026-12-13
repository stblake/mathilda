
#include "plus.h"
#include "attr.h"       /* call_head_attributes — a cleared Orderless */
#include "sort.h"       /* expr_orderless_sort — memoized Orderless canonicalisation */
#include "arithmetic.h"
#include "complex.h"
#include "interval.h"
#include "eval.h"
#include "symtab.h"     /* symtab_up_value_count, Plus rule lists */
#include "numeric.h"
#include "sym_names.h"
#include "series.h"
#include "ndarray.h"
#include "checked_int.h"
#include "flint_qqbar.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>    /* isfinite, fabs */
#include <float.h>   /* DBL_MIN */
#include <stdint.h>
#include <stdbool.h>
#include <gmp.h>

/* Classify a single Plus term for Infinity/Indeterminate handling.
 * Returns:
 *    0 = ordinary finite term
 *    1 = +Infinity (Infinity itself, or Times[c, Infinity, ...] with c > 0)
 *   -1 = -Infinity (Times[c, Infinity, ...] with c < 0)
 *    2 = ComplexInfinity (or any Times factor that contains it)
 *    3 = Indeterminate (or any Times factor that contains it)
 *    4 = an infinity in a non-real direction (I Infinity, (1 + I) Infinity)
 */
/* True iff `e` is a Complex[re, im] with a NONZERO imaginary part -- a non-real
 * numeric coefficient.  Times[Complex[0,b], Infinity] is then a complex-DIRECTED
 * infinity (e.g. the imaginary unit times Infinity), not a real +/-Infinity. */
static bool is_nonreal_complex(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    if (e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Complex) return false;
    Expr* im = e->data.function.args[1];
    return !(im->type == EXPR_INTEGER && im->data.integer == 0);
}

static int classify_plus_term(Expr* e) {
    if (is_indeterminate_sym(e)) return 3;
    if (is_complex_infinity_sym(e)) return 2;
    if (is_infinity_sym(e)) return 1;
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Times) {
        size_t ac = e->data.function.arg_count;
        bool has_inf = false, has_cinf = false, has_indet = false;
        for (size_t i = 0; i < ac; i++) {
            Expr* f = e->data.function.args[i];
            if (is_indeterminate_sym(f)) has_indet = true;
            else if (is_complex_infinity_sym(f)) has_cinf = true;
            else if (is_infinity_sym(f)) has_inf = true;
        }
        if (has_indet) return 3;
        if (has_cinf) return 2;
        if (has_inf) {
            /* Canonical Times has the numeric coefficient first.  A NON-REAL
             * coefficient (I*Infinity, (c+di)*Infinity) is a directed infinity
             * in a complex direction, NOT a real +/-Infinity (class 4): beside
             * finite terms Plus leaves `c + I Infinity` structurally intact
             * (the direction is preserved, e.g. for a Mellin-Barnes vertical
             * line `s = c +/- I Infinity`), but beside an infinity of another
             * direction the sum is Indeterminate. */
            Expr* f0 = e->data.function.args[0];
            if (is_nonreal_complex(f0)) return 4;
            if (expr_numeric_sign(f0) < 0) return -1;
            return 1;
        }
    }
    return 0;
}

static bool is_overflow(Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Overflow;
}

/* Helper: extract numeric coefficient and base expression from a term. 
   Always returns an OWNED coefficient. Base is NOT owned by default, unless *allocated_base is set to true. */
static void get_coeff_base(Expr* e, Expr** coeff, Expr** base, bool* allocated_base) {
    *allocated_base = false;
    /* Overflow[] (and a product led by it, Overflow[] x) is an ordinary
     * symbolic term: numeric_overflow_plus has already absorbed every numeric
     * term, so a coefficient of Overflow[] would only swallow the base. */
    if (is_overflow(e)) {
        *coeff = expr_new_integer(1);
        *base = e;
        return;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Times &&
        e->data.function.arg_count >= 1 && is_overflow(e->data.function.args[0])) {
        *coeff = expr_new_integer(1);
        *base = e;
        return;
    }

    if (is_interval(e)) {
        /* Route intervals through the numeric fold (add_numbers handles them). */
        *coeff = expr_copy(e);
        *base = NULL;
        return;
    }

    if (expr_is_numeric_like(e) || is_complex(e, NULL, NULL)) {
        *coeff = expr_copy(e);
        *base = NULL;
        return;
    }

    if (e->type == EXPR_FUNCTION && e->data.function.head->data.symbol.name == SYM_Times) {
        if (e->data.function.arg_count >= 2) {
            Expr* first = e->data.function.args[0];
            if (expr_is_numeric_like(first) || is_complex(first, NULL, NULL)) {
                *coeff = expr_copy(first);
                if (e->data.function.arg_count == 2) {
                    *base = e->data.function.args[1];
                } else {
                    Expr** rest_args = malloc(sizeof(Expr*) * (e->data.function.arg_count - 1));
                    for (size_t i = 1; i < e->data.function.arg_count; i++) {
                        rest_args[i-1] = expr_copy(e->data.function.args[i]);
                    }
                    *base = expr_new_function(expr_new_symbol(SYM_Times), rest_args, e->data.function.arg_count - 1);
                    *allocated_base = true;
                    free(rest_args);
                }
                return;
            }
        }
    }
    
    *coeff = expr_new_integer(1);
    *base = e;
}

static Expr* add_numbers(Expr* a, Expr* b) {
    if (is_overflow(a) || is_overflow(b)) return expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);

    /* Interval arithmetic: [a1,a2] + [b1,b2] = [a1+b1, a2+b2], threaded over
     * unions. A scalar number is promoted to a point interval; a Complex or
     * non-numeric partner leaves the sum symbolic (return NULL). */
    if (is_interval(a) || is_interval(b)) {
        Expr* ia = NULL; Expr* ib = NULL; bool own_a = false, own_b = false;
        if (is_interval(a)) ia = a;
        else {
            if (is_complex(a, NULL, NULL) || !expr_is_numeric_like(a)) return NULL;
            ia = interval_from_scalar(a); own_a = true;
        }
        if (is_interval(b)) ib = b;
        else {
            if (is_complex(b, NULL, NULL) || !expr_is_numeric_like(b)) {
                if (own_a) expr_free(ia);
                return NULL;
            }
            ib = interval_from_scalar(b); own_b = true;
        }
        Expr* r = interval_add(ia, ib);
        if (own_a) expr_free(ia);
        if (own_b) expr_free(ib);
        return r;
    }

#ifdef USE_MPFR
    /* MPFR path: if either operand carries arbitrary precision, fold
     * through MPFR so precision is preserved (and, for Complex-of-MPFR,
     * the Complex case below handles real/imag separately). */
    if (numeric_any_mpfr(a, b) && !is_complex(a, NULL, NULL) && !is_complex(b, NULL, NULL)) {
        Expr* r = numeric_mpfr_add(a, b, 0);
        if (r) return r;
        /* Fall through if the operand structure wasn't purely real. */
    }
#endif

    Expr *re1 = NULL, *im1 = NULL, *re2 = NULL, *im2 = NULL;
    bool a_comp = is_complex(a, &re1, &im1);
    bool b_comp = is_complex(b, &re2, &im2);
    
    if (a_comp || b_comp) {
        if (!a_comp) re1 = a;
        if (!b_comp) re2 = b;
        Expr* p1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){expr_copy(re1), expr_copy(re2)}, 2));
        
        Expr* zero = expr_new_integer(0);
        Expr* i1 = a_comp ? expr_copy(im1) : expr_copy(zero);
        Expr* i2 = b_comp ? expr_copy(im2) : expr_copy(zero);
        Expr* p2 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){i1, i2}, 2));
        expr_free(zero);
        
        if (is_overflow(p1) || is_overflow(p2)) {
            expr_free(p1); expr_free(p2);
            return expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);
        }

        Expr* res = make_complex(p1, p2);
        return res;
    }

    if (a->type == EXPR_REAL || b->type == EXPR_REAL) {
        /* Correctly rounded operand values: an exact BigInt or Rational of
         * any width (mpz_get_d truncated, and a Rational[BigInt, BigInt]
         * read as 0). Anything else is not this branch's to fold. */
        double va, vb;
        if (!numeric_machine_value(a, &va) || !numeric_machine_value(b, &vb))
            return NULL;
        /* Overflow (1.*^308 + 1.*^308), or an exact operand past DBL_MAX
         * (1.5 + 10^400): recompute at machine precision in MPFR, whose
         * exponent range is far wider -- the policy Power/Exp already follow
         * (Exp[1000.]). A subnormal sum (exact in IEEE, but below
         * $MinMachineNumber) is re-represented the same way; an exact zero
         * (1. - 1.) stays a machine zero. */
        double r = va + vb;
        if (!isfinite(r) || numeric_machine_subnormal(r)) {
            Expr* p = numeric_machine_binop_promote(a, b, false);
            if (p) return p;
        }
        return expr_new_real(r);
    }

    /* Mixed BigInt fast path: both sides must be plain integer-like
     * (Integer or BigInt) — Rational[BigInt, BigInt] would fail
     * is_rational() above and then crash expr_to_mpz here, so it has
     * to fall through to the generic GMP block at the bottom. */
    if ((a->type == EXPR_BIGINT || b->type == EXPR_BIGINT) &&
        expr_is_integer_like(a) && expr_is_integer_like(b)) {
        /* Borrow the operands' limbs and move the sum into the node: one
         * pass over the digits instead of four copies (two operands, the
         * result, and its node). */
        mpz_t as, bs, r;
        mpz_srcptr av = expr_mpz_borrow(a, as);
        mpz_srcptr bv = expr_mpz_borrow(b, bs);
        mpz_init(r);
        mpz_add(r, av, bv);
        expr_mpz_release(a, as); expr_mpz_release(b, bs);
        return expr_bigint_normalize(expr_new_bigint_take(r));
    }

    if (a->type == EXPR_INTEGER && b->type == EXPR_INTEGER) {
        int64_t res;
        if (ci_add_i64(a->data.integer, b->data.integer, &res)) {
            mpz_t av, bv, r;
            expr_to_mpz(a, av);
            expr_to_mpz(b, bv);
            mpz_init(r);
            mpz_add(r, av, bv);
            mpz_clear(av); mpz_clear(bv);
            Expr* result = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
            mpz_clear(r);
            return result;
        }
        return expr_new_integer(res);
    }

    int64_t n1, d1, n2, d2;
    if (is_rational(a, &n1, &d1) && is_rational(b, &n2, &d2)) {
        /* Checked int64 arithmetic (portable C99; no 128-bit extension): any
         * overflow in n1*d2 + n2*d1 or d1*d2 takes the exact GMP path, which
         * reduces and demotes, so the answer is the same either way. */
        int64_t t1, t2, num = 0, den = 0;
        bool ovf = ci_mul_i64(n1, d2, &t1) || ci_mul_i64(n2, d1, &t2)
                || ci_add_i64(t1, t2, &num) || ci_mul_i64(d1, d2, &den);
        if (ovf) {
            /* Promote to a BigInt-backed Rational rather than flagging
             * overflow: this keeps symbolic series/polynomial computations
             * exact when intermediate numerators or denominators exceed
             * 64 bits. */
            mpz_t mn1, md1, mn2, md2, t1, t2, mnum, mden, g;
            mth_mpz_init_set_i64(mn1, n1); mth_mpz_init_set_i64(md1, d1);
            mth_mpz_init_set_i64(mn2, n2); mth_mpz_init_set_i64(md2, d2);
            mpz_inits(t1, t2, mnum, mden, g, NULL);
            mpz_mul(t1, mn1, md2);
            mpz_mul(t2, mn2, md1);
            mpz_add(mnum, t1, t2);
            mpz_mul(mden, md1, md2);
            if (mpz_sgn(mden) < 0) { mpz_neg(mden, mden); mpz_neg(mnum, mnum); }
            mpz_gcd(g, mnum, mden);
            if (mpz_sgn(g) != 0) { mpz_divexact(mnum, mnum, g); mpz_divexact(mden, mden, g); }
            Expr* r_num = expr_bigint_normalize(expr_new_bigint_from_mpz(mnum));
            Expr* r_den = expr_bigint_normalize(expr_new_bigint_from_mpz(mden));
            mpz_clears(mn1, md1, mn2, md2, t1, t2, mnum, mden, g, NULL);
            if (r_den->type == EXPR_INTEGER && r_den->data.integer == 1) {
                expr_free(r_den);
                return r_num;
            }
            Expr* r_args[2] = { r_num, r_den };
            return expr_new_function(expr_new_symbol(SYM_Rational), r_args, 2);
        }
        return make_rational(num, den);
    }

    /* Generic GMP rational fallback: handle any combination of
     * Integer / BigInt / Rational[Integer-or-BigInt, Integer-or-BigInt].
     * Without this, a Rational with BigInt components (produced by the
     * overflow branch above, or by intermediate polynomial arithmetic)
     * cannot be added to an Integer or another such Rational, and we
     * would return NULL — which the callers in builtin_plus dereference
     * via is_overflow(). */
    {
        bool a_ok = false, b_ok = false;
        mpz_t an, ad, bn, bd;
        if (expr_is_integer_like(a)) {
            expr_to_mpz(a, an);
            mpz_init_set_si(ad, 1);
            a_ok = true;
        } else if (a->type == EXPR_FUNCTION &&
                   a->data.function.head->type == EXPR_SYMBOL &&
                   a->data.function.head->data.symbol.name == SYM_Rational &&
                   a->data.function.arg_count == 2 &&
                   expr_is_integer_like(a->data.function.args[0]) &&
                   expr_is_integer_like(a->data.function.args[1])) {
            expr_to_mpz(a->data.function.args[0], an);
            expr_to_mpz(a->data.function.args[1], ad);
            a_ok = true;
        }
        if (a_ok) {
            if (expr_is_integer_like(b)) {
                expr_to_mpz(b, bn);
                mpz_init_set_si(bd, 1);
                b_ok = true;
            } else if (b->type == EXPR_FUNCTION &&
                       b->data.function.head->type == EXPR_SYMBOL &&
                       b->data.function.head->data.symbol.name == SYM_Rational &&
                       b->data.function.arg_count == 2 &&
                       expr_is_integer_like(b->data.function.args[0]) &&
                       expr_is_integer_like(b->data.function.args[1])) {
                expr_to_mpz(b->data.function.args[0], bn);
                expr_to_mpz(b->data.function.args[1], bd);
                b_ok = true;
            }
        }
        if (a_ok && b_ok) {
            mpz_t t1, t2, mnum, mden, g;
            mpz_inits(t1, t2, mnum, mden, g, NULL);
            mpz_mul(t1, an, bd);
            mpz_mul(t2, bn, ad);
            mpz_add(mnum, t1, t2);
            mpz_mul(mden, ad, bd);
            if (mpz_sgn(mden) < 0) { mpz_neg(mden, mden); mpz_neg(mnum, mnum); }
            mpz_gcd(g, mnum, mden);
            if (mpz_sgn(g) != 0) {
                mpz_divexact(mnum, mnum, g);
                mpz_divexact(mden, mden, g);
            }
            Expr* r_num = expr_bigint_normalize(expr_new_bigint_from_mpz(mnum));
            Expr* r_den = expr_bigint_normalize(expr_new_bigint_from_mpz(mden));
            mpz_clears(an, ad, bn, bd, t1, t2, mnum, mden, g, NULL);
            if (r_den->type == EXPR_INTEGER && r_den->data.integer == 1) {
                expr_free(r_den);
                return r_num;
            }
            Expr* r_args[2] = { r_num, r_den };
            return expr_new_function(expr_new_symbol(SYM_Rational), r_args, 2);
        }
        if (a_ok) { mpz_clear(an); mpz_clear(ad); }
        if (b_ok) { mpz_clear(bn); mpz_clear(bd); }
    }

    return NULL;
}

/* A term the evaluator could not change on a second pass over the sum: a
 * machine integer, a rule-free non-System symbol, or an evaluated (reusable)
 * call whose head is Times, Power or a rule-free non-System symbol.  Anything
 * else -- a List or Association (Listable threading), a nested Plus (Flat), a
 * SparseArray, Infinity, an inexact or series term, a raw unevaluated call --
 * keeps the evaluator's confirming pass. */
static bool plus_user_symbol(Expr* s) {
    SymbolDef* d = s->data.symbol.def;
    if (!d) { d = symtab_get_def(s->data.symbol.name); s->data.symbol.def = d; }
    return d && !d->is_system && !d->builtin_func && !d->own_values &&
           !d->down_values && !d->sub_values;
}
static bool plus_certifiable_term(Expr* t) {
    if (t->type == EXPR_INTEGER) return true;
    if (t->type == EXPR_SYMBOL) return plus_user_symbol(t);
    if (t->type != EXPR_FUNCTION || t->data.function.head->type != EXPR_SYMBOL) return false;
    Expr* h = t->data.function.head;
    if (h->data.symbol.name != SYM_Times && h->data.symbol.name != SYM_Power &&
        !plus_user_symbol(h))
        return false;
    return eval_node_reusable(t);
}

Expr* make_plus(Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(SYM_Plus), args, 2);
}

/* Detect Times[-1, Plus[...]] (canonical form for `-(a+b+...)`).
 * Any other Times shape (more than 2 args, non-Plus second factor,
 * or a coefficient other than -1) returns false. Limiting to -1
 * matches Mathematica's Plus normalisation: `a - (b+c)` distributes
 * to `a - b - c`, while `a + 2(b+c)` stays unexpanded. */
static bool is_neg_of_plus(Expr* e, Expr** inner_plus_out) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (!e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Times)
        return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* c = e->data.function.args[0];
    Expr* p = e->data.function.args[1];
    if (!(c->type == EXPR_INTEGER && c->data.integer == -1)) return false;
    if (p->type != EXPR_FUNCTION ||
        !p->data.function.head ||
        p->data.function.head->type != EXPR_SYMBOL ||
        p->data.function.head->data.symbol.name != SYM_Plus)
        return false;
    *inner_plus_out = p;
    return true;
}

/* ---- AlgebraicNumber field addition ------------------------------------- */

static int plus_is_algnum(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_AlgebraicNumber &&
           e->data.function.arg_count == 2;
}

static int plus_is_rational_number(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
                 (e->type == EXPR_FUNCTION && e->data.function.head &&
                  e->data.function.head->type == EXPR_SYMBOL &&
                  e->data.function.head->data.symbol.name == SYM_Rational));
}

/* Combine same-generator AlgebraicNumber terms of a sum via number-field
 * addition; when the sum has exactly one AlgebraicNumber generator, loose
 * rational terms are folded into it.  Returns the rebuilt (evaluated) result, or
 * NULL when there is nothing to combine (leaving the generic path untouched). */
static Expr* algnum_plus_combine(Expr** args, size_t n) {
    int any = 0;
    for (size_t i = 0; i < n; i++) if (plus_is_algnum(args[i])) { any = 1; break; }
    if (!any) return NULL;

    Expr**       gens   = malloc(sizeof(Expr*) * n);   /* borrowed generators   */
    Expr**       accs   = malloc(sizeof(Expr*) * n);   /* OWNED combined AN/grp  */
    const Expr** rats   = malloc(sizeof(Expr*) * n);   /* borrowed rationals     */
    const Expr** others = malloc(sizeof(Expr*) * n);   /* borrowed remaining     */
    size_t ng = 0, nrat = 0, no = 0;
    int changed = 0;

    for (size_t i = 0; i < n; i++) {
        Expr* a = args[i];
        if (plus_is_algnum(a)) {
            size_t gi; int found = 0;
            for (gi = 0; gi < ng; gi++)
                if (expr_eq(gens[gi], a->data.function.args[0])) { found = 1; break; }
            if (!found) { gens[ng] = a->data.function.args[0]; accs[ng] = expr_copy(a); ng++; }
            else {
                Expr* s = flint_qqbar_algnum_add(accs[gi], a);
                if (s) { expr_free(accs[gi]); accs[gi] = s; changed = 1; }
                else others[no++] = a;
            }
        } else if (plus_is_rational_number(a)) {
            rats[nrat++] = a;
        } else {
            others[no++] = a;
        }
    }

    int foldable = 0;
    if (ng == 1 && nrat > 0 && plus_is_algnum(accs[0])) {
        /* Fold the rational terms (their sum) into the single generator's c0. */
        Expr* rsum;
        if (nrat == 1) rsum = expr_copy((Expr*)rats[0]);
        else {
            Expr** rc = malloc(sizeof(Expr*) * nrat);
            for (size_t k = 0; k < nrat; k++) rc[k] = expr_copy((Expr*)rats[k]);
            rsum = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), rc, nrat));
            free(rc);
        }
        Expr* s = flint_qqbar_algnum_add_rational(accs[0], rsum);
        expr_free(rsum);
        if (s) { expr_free(accs[0]); accs[0] = s; foldable = 1; changed = 1; }
    }

    if (!changed) {
        for (size_t gi = 0; gi < ng; gi++) expr_free(accs[gi]);
        free(gens); free(accs); free(rats); free(others);
        return NULL;
    }

    size_t total = ng + no + (foldable ? 0 : nrat);
    Expr** terms = malloc(sizeof(Expr*) * (total ? total : 1));
    size_t t = 0;
    for (size_t gi = 0; gi < ng; gi++)  terms[t++] = accs[gi];              /* owned */
    for (size_t k = 0; k < no; k++)     terms[t++] = expr_copy((Expr*)others[k]);
    if (!foldable)
        for (size_t k = 0; k < nrat; k++) terms[t++] = expr_copy((Expr*)rats[k]);
    free(gens); free(accs); free(rats); free(others);

    Expr* result;
    if (t == 0)      result = expr_new_integer(0);
    else if (t == 1) result = terms[0];
    else             result = expr_new_function(expr_new_symbol(SYM_Plus), terms, t);
    free(terms);
    return eval_and_free(result);
}

/* ------------------------------------------------------------------ */
/*  Product-tree summation of many exact rationals                     */
/* ------------------------------------------------------------------ */

/* Below this many exact rational (Integer / BigInt / Rational) summands the
 * left-to-right accumulation in the grouping loop is cheapest. */
#define PLUS_RATIONAL_TREE_MIN 64

static void plus_set_mpz(const Expr* e, mpz_ptr out) {
    if (e->type == EXPR_INTEGER) { mth_mpz_set_i64(out, e->data.integer); return; }
    mpz_set(out, e->data.bigint);
}

/* Load an exact rational Expr (plus_is_rational_number) into an initialised
 * mpq. */
static void plus_rational_to_mpq(const Expr* e, mpq_t out) {
    if (e->type == EXPR_FUNCTION) {          /* Rational[n, d], canonical */
        plus_set_mpz(e->data.function.args[0], mpq_numref(out));
        plus_set_mpz(e->data.function.args[1], mpq_denref(out));
    } else {
        plus_set_mpz(e, mpq_numref(out));
        mpz_set_ui(mpq_denref(out), 1);
    }
}

/* out = sum of terms[lo..hi), summed as a balanced binary tree.
 *
 * Left-to-right accumulation of n rationals costs O(n * S) word operations
 * where S is the size of the running total, which for distinct denominators
 * (1/k, 1/(k + 3/7), ...) grows linearly in n: the whole sum is O(n^2) in bit
 * cost, and an enumerated Sum of 3*10^6 such terms never finishes.  Pairing the
 * terms instead keeps the operands of each level balanced, so every level
 * costs about one multiplication of the full-size result and the sum is
 * O(M(S) log n) -- with GMP's FFT multiply, seconds rather than hours.
 * mpq_add reduces at every node (Henrici), which keeps the intermediate
 * denominators near the lcm rather than the product of the denominators. */
static void plus_rational_tree(Expr** terms, size_t lo, size_t hi, mpq_t out) {
    if (hi - lo == 1) { plus_rational_to_mpq(terms[lo], out); return; }
    size_t mid = lo + (hi - lo) / 2;
    mpq_t right;
    mpq_init(right);
    plus_rational_tree(terms, lo, mid, out);
    plus_rational_tree(terms, mid, hi, right);
    mpq_add(out, out, right);
    mpq_clear(right);
}

/* When a Plus carries at least PLUS_RATIONAL_TREE_MIN exact rational terms,
 * return a fresh Plus whose first term is their single exact sum (computed by
 * plus_rational_tree), followed by the other terms in their original order --
 * or that sum alone when every term was rational.  NULL when there are too
 * few rationals.  `args` is only read (res may be shared).  The arithmetic is
 * the grouping loop's own -- exact rationals add exactly -- so the value is
 * identical; only the order of the additions, which exact arithmetic cannot
 * see, changes. */
static Expr* plus_collapse_rationals(Expr** args, size_t n) {
    size_t count = 0;
    for (size_t i = 0; i < n; i++)
        if (plus_is_rational_number(args[i])) count++;
    if (count < PLUS_RATIONAL_TREE_MIN) return NULL;

    Expr** rats = malloc(sizeof(Expr*) * count);
    Expr** rest = malloc(sizeof(Expr*) * (n - count + 1));
    size_t r = 0, w = 1;
    for (size_t i = 0; i < n; i++) {
        if (plus_is_rational_number(args[i])) rats[r++] = args[i];
        else rest[w++] = expr_copy(args[i]);
    }
    mpq_t total;
    mpq_init(total);
    plus_rational_tree(rats, 0, count, total);
    free(rats);
    /* mpq_add keeps `total` canonical: build the node without a second gcd. */
    Expr* num = expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_numref(total)));
    if (mpz_cmp_ui(mpq_denref(total), 1) == 0) {
        rest[0] = num;
    } else {
        Expr* den = expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_denref(total)));
        rest[0] = expr_new_function(expr_new_symbol(SYM_Rational),
                                    (Expr*[]){ num, den }, 2);
    }
    mpq_clear(total);
    if (w == 1) { Expr* only = rest[0]; free(rest); return only; }
    Expr* out = expr_new_function(expr_new_symbol(SYM_Plus), rest, w);
    free(rest);
    return out;
}

Expr* builtin_plus(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;

    size_t n = res->data.function.arg_count;
    if (n == 0) return expr_new_integer(0);
    if (n == 1) return expr_copy(res->data.function.args[0]);

    /* Machine-integer fast path: Plus of all int64 args is just their sum, with
     * no symbolic terms to collect. Skips the NDArray / neg-plus / SeriesData /
     * inexact-contagion / (coeff,base) grouping scans below -- this is the hot
     * case in recursive integer code (fib[n-1]+fib[n-2]) and integer loop
     * accumulators. On overflow we fall through to the generic path, which
     * promotes to bigint; correctness is therefore unchanged. */
    {
        bool all_int = true;
        for (size_t i = 0; i < n; i++)
            if (res->data.function.args[i]->type != EXPR_INTEGER) { all_int = false; break; }
        if (all_int) {
            int64_t acc = 0;
            bool overflow = false;
            for (size_t i = 0; i < n; i++)
                if (ci_add_i64(acc, res->data.function.args[i]->data.integer, &acc)) {
                    overflow = true; break;
                }
            if (!overflow) return expr_new_integer(acc);
        }
    }

    /* AlgebraicNumber field addition: combine same-generator terms (and fold
     * loose rationals into a single generator). Placed after the int64 fast path
     * so the hot integer accumulator case never pays for the scan. */
    {
        Expr* combined = algnum_plus_combine(res->data.function.args, n);
        if (combined) return combined;
    }

    /* Underflow[] terms (numeric.c): 1. + Underflow[] = 1.; they collapse among
     * themselves. NULL unless one is here. */
    {
        Expr* u = numeric_underflow_plus(res);
        if (u) return u;
        /* Overflow[] terms: numeric ones absorbed, symbolic ones kept
         * (Overflow[] + x). NULL once reduced; Overflow[] is then an
         * ordinary term below (get_coeff_base). */
        Expr* o = numeric_overflow_plus(res);
        if (o) return o;
    }

    /* Fused special-case guard. Each of the five pre-scans below (NDArray,
     * neg-Plus distribution, SeriesData, inexact contagion, Infinity/
     * Indeterminate) traverses the whole arg list, and for an ordinary symbolic
     * or rational sum -- the dominant case -- every one finds nothing. A single
     * detection pass replaces those five traversals (and the size-n contagion
     * malloc) with one: if no arg could trip any pre-scan we jump straight to
     * term grouping. The predicate is a provably-correct superset of "some pass
     * would act" -- the NDArray block needs is_ndarray, neg-Plus needs
     * is_neg_of_plus, series needs is_series_data, contagion mutates only when
     * arg_is_inexact holds (numeric_contagion_args's own trigger), and the
     * Infinity block returns only when classify_plus_term != 0 -- so skipping
     * the passes when it is false is exactly equivalent. The wrapped passes are
     * otherwise unchanged; on any special arg we run them verbatim. */
    {
        bool needs_prescan = false;
        for (size_t i = 0; i < n; i++) {
            Expr* a = res->data.function.args[i];
            Expr* inner_tmp;
            if (is_ndarray(a) || is_neg_of_plus(a, &inner_tmp) || is_series_data(a) ||
                arg_is_inexact(a) || classify_plus_term(a) != 0) {
                needs_prescan = true;
                break;
            }
        }
        if (!needs_prescan) goto plus_grouping;
    }

    /* NDArray fast path: same-shape NDArray operands add elementwise over raw
     * buffers, with numpy-style broadcasting of numeric scalars (1 + NDArray).
     * If the array operands disagree in shape, warn (NDArray::shape) and leave
     * the sum unevaluated, like Dot::dotsh. A NULL (a symbolic operand, or no
     * NDArray at all) falls through to the generic grouping, which treats any
     * NDArrays as opaque non-numeric terms. */
    {
        /* Cheap guard: only walk the NDArray machinery (three arg scans) when
         * an NDArray operand is actually present. Pure-scalar Plus — the
         * dominant case — skips it with a single pass. */
        bool any_nd = false;
        for (size_t i = 0; i < n; i++)
            if (is_ndarray(res->data.function.args[i])) { any_nd = true; break; }
        if (any_nd) {
            bool degenerate = false;
            Expr* fast = ndarray_elementwise(res->data.function.args, n, true, &degenerate);
            if (fast) return fast;
            /* A lane or scalar outside the machine range: the element path
             * keeps it at machine precision in MPFR (numeric-tower review C3). */
            if (degenerate) {
                Expr* r = ndarray_delist_and_reeval(res);
                if (r) return r;
            }
            Expr* retry = ndarray_int64_delist_retry(res);
            if (retry) return retry;
            if (ndarray_warn_shape_mismatch(res->data.function.args, n, "added"))
                return NULL;
            /* NDArray combined with a symbolic term (NDArray + a): purely
             * numeric, so it can't be added elementwise.
             *
             * An INVISIBLE packed List is a different case and is handled
             * first: it is an ordinary List, the List path threads it to
             * {1. + x, 2. + x, ...}, and leaving it unevaluated made the same
             * expression answer two ways either side of the packing threshold.
             * A VISIBLE NDArray[...] still warns and falls through to leave
             * the sum unevaluated, which is its contract. */
            Expr* symretry = ndarray_symbolic_delist_retry(res);
            if (symretry) return symretry;
            Expr* cretry = ndarray_numeric_constant_retry(res);   /* NDArray + Pi */
            if (cretry) return cretry;
            ndarray_warn_symbolic(res->data.function.args, n, "added");
        }
    }

    /* Distribute Times[-1, Plus[...]] over the outer Plus. This is
     * the cancellation-enabling step that lets `Plus[A, -A]` evaluate
     * to 0 even when A is a Plus. Without it,
     *
     *     Plus[x, x^2, Times[-1, Plus[x, x^2]]]
     *
     * has bases {x, x^2, Plus[x,x^2]} -- three distinct -- and never
     * collects, leaving the input unchanged. Distributing the -1
     * gives `Plus[x, x^2, Times[-1, x], Times[-1, x^2]]`, whose
     * grouping by (coeff, base) collapses to 0.
     *
     * Mathematica-equivalent: matches the user-visible behaviour of
     * `a + b - (a+b) -> 0` without distributing arbitrary `c·Plus[..]`
     * (those stay unexpanded, just like in Mathematica). */
    bool any_neg_plus = false;
    size_t expanded_count = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* inner = NULL;
        if (is_neg_of_plus(res->data.function.args[i], &inner)) {
            any_neg_plus = true;
            expanded_count += inner->data.function.arg_count;
        } else {
            expanded_count++;
        }
    }
    if (any_neg_plus) {
        Expr** new_args = malloc(sizeof(Expr*) * expanded_count);
        size_t k = 0;
        for (size_t i = 0; i < n; i++) {
            Expr* inner = NULL;
            if (is_neg_of_plus(res->data.function.args[i], &inner)) {
                /* Replace the Times[-1, Plus[t_1, ..., t_m]] arg with
                 * m fresh Times[-1, t_i] args. */
                for (size_t j = 0; j < inner->data.function.arg_count; j++) {
                    Expr* tj = inner->data.function.args[j];
                    new_args[k++] = eval_and_free(expr_new_function(
                        expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1), expr_copy(tj) }, 2));
                }
                expr_free(res->data.function.args[i]);
                res->data.function.args[i] = NULL;
            } else {
                new_args[k++] = res->data.function.args[i];
                res->data.function.args[i] = NULL;
            }
        }
        free(res->data.function.args);
        res->data.function.args = new_args;
        res->data.function.arg_count = expanded_count;
        n = expanded_count;
        if (n == 0) return expr_new_integer(0);
        if (n == 1) {
            Expr* sole = expr_copy(res->data.function.args[0]);
            return sole;
        }
    }

    /* SeriesData arithmetic: if any summand is a power series, fold the whole
     * Plus through the series algebra. Runs before inexact contagion, which
     * would otherwise apply N to the whole SeriesData (turning its integer
     * nmin/nmax/den into reals and defeating recognition); mixed-precision
     * coefficients still combine correctly because so_add evaluates each sum.
     * A NULL result means the operands are incompatible (e.g. different
     * expansion points); fall through and keep them as a symbolic Plus. */
    for (size_t i = 0; i < n; i++) {
        if (is_series_data(res->data.function.args[i])) {
            Expr* r = series_combine_plus(res->data.function.args, n);
            if (r) return r;
            break;
        }
    }

    /* Inexact contagion: if any summand is an inexact Real/MPFR,
     * numericalize exact numeric parts in-place so `1. + Pi` collapses to
     * `4.14159` instead of staying as a frozen `1. + Pi` Plus. */
    {
        enum { CONTAGION_SMALL = 8 };
        Expr* numed_stack[CONTAGION_SMALL];
        Expr** numed = (n <= CONTAGION_SMALL) ? numed_stack
                                              : malloc(sizeof(Expr*) * n);
        if (numeric_contagion_args(res->data.function.args, n, numed)) {
            for (size_t i = 0; i < n; i++) {
                expr_free(res->data.function.args[i]);
                res->data.function.args[i] = numed[i];
            }
        }
        if (n > CONTAGION_SMALL) free(numed);
    }

    /* Infinity / Indeterminate preprocessing.
     *
     * Mathematica semantics for Plus:
     *   Indeterminate + anything                      -> Indeterminate
     *   Infinity + (-Infinity)                        -> Indeterminate (with msg)
     *   ComplexInfinity + ComplexInfinity             -> Indeterminate (with msg)
     *   ComplexInfinity + (any other infinity)        -> Indeterminate (with msg)
     *   ComplexInfinity + finite                      -> ComplexInfinity
     *   Infinity + finite (and no -Infinity)          -> Infinity
     *   -Infinity + finite (and no +Infinity)         -> -Infinity
     */
    {
        bool has_indet = false;
        int pos_inf = 0, neg_inf = 0, cinf = 0, cdir = 0;
        for (size_t i = 0; i < n; i++) {
            int c = classify_plus_term(res->data.function.args[i]);
            if (c == 3) has_indet = true;
            else if (c == 1) pos_inf++;
            else if (c == -1) neg_inf++;
            else if (c == 2) cinf++;
            else if (c == 4) cdir++;
        }
        if (has_indet) return expr_new_symbol(SYM_Indeterminate);
        /* Infinity + I Infinity: two infinities in different directions have
         * no sum (Plus#1 of the 2026-11 audit -- the complex-directed term
         * used to be absorbed as if finite, giving Infinity).  Terms in
         * complex directions alone are left to the ordinary collection. */
        if (cdir > 0 && (pos_inf > 0 || neg_inf > 0)) {
            mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                    "Indeterminate expression involving infinities in different directions encountered.");
            return expr_new_symbol(SYM_Indeterminate);
        }
        /* Two infinities in different complex directions have no sum
         * either: I Infinity - I Infinity is Indeterminate (the collector
         * would cancel the coefficients to 0, audit Subtract#1). Directions
         * are unit numbers (Times normalises them), so equal directions are
         * equal terms, which the collector merges (I Infinity + I Infinity
         * is 2 I Infinity, normalised back to I Infinity). */
        if (cdir > 1 && pos_inf == 0 && neg_inf == 0 && cinf == 0) {
            Expr* first = NULL;
            for (size_t i = 0; i < n; i++) {
                Expr* t = res->data.function.args[i];
                if (classify_plus_term(t) != 4) continue;
                if (!first) { first = t; continue; }
                if (!expr_eq(first, t)) {
                    mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                            "Indeterminate expression involving infinities in different directions encountered.");
                    return expr_new_symbol(SYM_Indeterminate);
                }
            }
        }
        if (cinf > 0 && cdir > 0) {
            mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                    "Indeterminate expression involving ComplexInfinity encountered.");
            return expr_new_symbol(SYM_Indeterminate);
        }
        if (pos_inf > 0 && neg_inf > 0) {
            mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                    "Indeterminate expression -Infinity + Infinity encountered.");
            return expr_new_symbol(SYM_Indeterminate);
        }
        if (cinf > 1 || (cinf > 0 && (pos_inf > 0 || neg_inf > 0))) {
            mth_message_gated(g_arith_warnings_muted, "Infinity", "indet",
                    "Indeterminate expression involving ComplexInfinity encountered.");
            return expr_new_symbol(SYM_Indeterminate);
        }
        if (cinf == 1) return expr_new_symbol(SYM_ComplexInfinity);
        if (pos_inf > 0) return expr_new_symbol(SYM_Infinity);
        if (neg_inf > 0) {
            return expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(-1), expr_new_symbol(SYM_Infinity) }, 2);
        }
    }

    plus_grouping:;   /* fused special-case guard jumps here for an ordinary sum */
    /* Many exact rationals: one product-tree sum instead of n sequential
     * additions (see plus_rational_tree).  After the contagion pass, so an
     * inexact term has already numericalised them and this finds none. */
    if (n >= PLUS_RATIONAL_TREE_MIN) {
        Expr* collapsed = plus_collapse_rationals(res->data.function.args, n);
        if (collapsed) return collapsed;   /* re-evaluated: < MIN rationals now */
    }
    /* Plus is Orderless by default, but a user may ClearAttributes it. Then
     * the reference keeps the terms in order: numbers still collect into one
     * leading term, but like terms combine only with their immediate
     * predecessor (b + a + b stays; b + a + a is b + 2 a), and the result is
     * not sorted. One attribute load; the default path is unchanged. */
    const bool orderless = (call_head_attributes(res) & ATTR_ORDERLESS) != 0;
    Expr* num_sum = expr_new_integer(0);
    
    typedef struct {
        Expr* base;
        Expr* coeff;
        bool temp_base;
        /* The input term itself (borrowed from res) while it is the group's
         * ONLY term; NULL once a like term merges in.  Emitted unchanged, so a
         * term that collects with nothing keeps its evaluated node instead of
         * being rebuilt as coeff * base -- an unevaluated copy the evaluator
         * then re-evaluates (issue #112: 135135 Times terms per Plus). */
        Expr* orig;
    } TermGroup;
    
    /* Collector buffers: for the overwhelmingly common small Plus (a handful
     * of terms) allocate the group array and the open-addressing hash table on
     * the stack, avoiding three malloc/free pairs per Plus in tight numeric
     * loops. Larger sums fall back to the heap. n <= PLUS_SMALL_N bounds
     * ht_cap <= PLUS_SMALL_HT below. */
    enum { PLUS_SMALL_N = 8, PLUS_SMALL_HT = 16 };
    bool heap_bufs = (n > PLUS_SMALL_N);
    TermGroup groups_stack[PLUS_SMALL_N];
    TermGroup* groups = heap_bufs ? malloc(sizeof(TermGroup) * n) : groups_stack;
    size_t group_count = 0;

    /* Open-addressing hash table mapping base-hash -> group index, so that
     * collecting like terms is O(1) expected per term rather than a linear
     * scan of every existing group. Without it, a Plus of many distinct
     * monomials (e.g. Total of 10^5 terms over ~10^3 powers) is O(n*groups),
     * i.e. quadratic. Capacity is a power of two >= 2n for a low load factor;
     * slot_group holds the group index (-1 = empty), slot_hash the base hash
     * so most probes reject without touching expr_eq. */
    size_t ht_cap = 8;
    while (ht_cap < n * 2) ht_cap <<= 1;
    size_t ht_mask = ht_cap - 1;
    int64_t  slot_group_stack[PLUS_SMALL_HT];
    uint64_t slot_hash_stack[PLUS_SMALL_HT];
    int64_t* slot_group = heap_bufs ? malloc(sizeof(int64_t) * ht_cap) : slot_group_stack;
    uint64_t* slot_hash = heap_bufs ? malloc(sizeof(uint64_t) * ht_cap) : slot_hash_stack;
    for (size_t s = 0; s < ht_cap; s++) slot_group[s] = -1;

    for (size_t i = 0; i < n; i++) {
        Expr* arg = res->data.function.args[i];
        Expr* c = NULL;
        Expr* b = NULL;
        bool is_temp_base = false;
        get_coeff_base(arg, &c, &b, &is_temp_base);
        
        if (b == NULL) {
            Expr* next_sum = add_numbers(num_sum, c);
            if (next_sum == NULL) {
                /* Unrecognised coefficient form — leave the sum
                 * symbolic by treating `c` as its own group with a
                 * unit base, and keep `num_sum` unchanged. */
                groups[group_count].base = expr_copy(c);
                groups[group_count].coeff = expr_new_integer(1);
                groups[group_count].temp_base = true;
                groups[group_count].orig = NULL;
                group_count++;
                expr_free(c);
                if (is_temp_base && b != arg) expr_free(b);
                continue;
            }
            expr_free(num_sum);
            num_sum = next_sum;
            expr_free(c);
            if (is_temp_base && b != arg) expr_free(b);
            /* A numeric sum past MPFR's range is the term Overflow[] (add_numbers
             * keeps it so); the symbolic terms survive beside it. */
        } else {
            uint64_t hb = 0;
            size_t slot = 0;
            int found = -1;
            if (orderless) {
                hb = expr_hash(b);
                slot = (size_t)hb & ht_mask;
                while (slot_group[slot] != -1) {
                    if (slot_hash[slot] == hb &&
                        expr_eq(groups[slot_group[slot]].base, b)) {
                        found = (int)slot_group[slot];
                        break;
                    }
                    slot = (slot + 1) & ht_mask;
                }
            } else if (group_count > 0 && expr_eq(groups[group_count - 1].base, b)) {
                found = (int)(group_count - 1);    /* adjacent like term only */
            }

            if (found >= 0) {
                Expr* next_c = add_numbers(groups[found].coeff, c);
                if (next_c == NULL) {
                    /* Unrecognised coefficient combination — keep the
                     * existing group and add a fresh group for c*b,
                     * preserving the input rather than crashing. */
                    Expr* base_copy = is_temp_base ? b : expr_copy(b);
                    groups[group_count].base = base_copy;
                    groups[group_count].coeff = c;  /* take ownership */
                    groups[group_count].temp_base = is_temp_base;
                    groups[group_count].orig = NULL;
                    group_count++;
                    continue;
                }
                expr_free(groups[found].coeff);
                groups[found].coeff = next_c;
                groups[found].orig = NULL;          /* merged: rebuild */
                expr_free(c);
                if (is_temp_base) expr_free(b);
                /* A coefficient past MPFR's range stays as Overflow[] base:
                 * the rebuilt Times[Overflow[], base] keeps the base. */
            } else {
                /* `slot` is the empty slot the probe stopped on. */
                if (orderless) {
                    slot_group[slot] = (int64_t)group_count;
                    slot_hash[slot] = hb;
                }
                groups[group_count].base = b;
                groups[group_count].coeff = c; // Already owned
                groups[group_count].temp_base = is_temp_base;
                groups[group_count].orig = arg;
                group_count++;
            }
        }
    }
    if (heap_bufs) free(slot_group);
    if (heap_bufs) free(slot_hash);
    
    size_t final_count = group_count;
    bool has_num = !(num_sum->type == EXPR_INTEGER && num_sum->data.integer == 0);
    if (has_num) final_count++;
    
    if (final_count == 0) {
        expr_free(num_sum);
        if (heap_bufs) free(groups);
        return expr_new_integer(0);
    }
    
    /* final_count <= 1 + group_count <= 1 + n; when !heap_bufs, n <= PLUS_SMALL_N,
     * so the result vector fits a stack buffer (expr_new_function memcpys it, so
     * the buffer need not outlive this call). Saves a malloc/free per small Plus. */
    Expr* final_args_stack[PLUS_SMALL_N + 1];
    Expr** final_args = heap_bufs ? malloc(sizeof(Expr*) * final_count)
                                  : final_args_stack;
    size_t idx = 0;
    if (has_num) {
        Expr* re = NULL, *im = NULL;
        if (is_complex(num_sum, &re, &im) && im->type == EXPR_INTEGER && im->data.integer == 0) {
            final_args[idx++] = expr_copy(re);
        } else {
            final_args[idx++] = expr_copy(num_sum);
        }
    }

    for (size_t j = 0; j < group_count; j++) {
        if (groups[j].coeff->type == EXPR_INTEGER && groups[j].coeff->data.integer == 0) {
            continue;
        }
        if (groups[j].orig) {
            final_args[idx++] = expr_copy(groups[j].orig);
            continue;
        }
        if (groups[j].coeff->type == EXPR_INTEGER && groups[j].coeff->data.integer == 1) {
            final_args[idx++] = expr_copy(groups[j].base);
        } else {
            /* coeff * base. get_coeff_base split `2 a b` into 2 and Times[a, b],
             * so the base is very often itself a Times: splice its factors in
             * rather than nest, or the result is the non-canonical
             * Times[2, Times[a, b]] under a Flat head. The base's factors are
             * already canonically ordered and the numeric coefficient sorts
             * first, so prepending keeps the canonical order. */
            const Expr* base = groups[j].base;
            if (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL
                && base->data.function.head->data.symbol.name == SYM_Times) {
                size_t nb = base->data.function.arg_count;
                Expr** t_args = malloc(sizeof(Expr*) * (nb + 1));
                t_args[0] = expr_copy(groups[j].coeff);
                for (size_t k = 0; k < nb; k++)
                    t_args[k + 1] = expr_copy(base->data.function.args[k]);
                final_args[idx++] = expr_new_function(expr_new_symbol(SYM_Times), t_args, nb + 1);
                free(t_args);
            } else {
                Expr* t_args[] = {expr_copy(groups[j].coeff), expr_copy(groups[j].base)};
                final_args[idx++] = expr_new_function(expr_new_symbol(SYM_Times), t_args, 2);
            }
        }
    }

    Expr* final_res = NULL;
    if (idx == 0) {
        final_res = expr_new_integer(0);
    } else if (idx == 1) {
        final_res = final_args[0];
    } else {
        /* Canonically order the collapsed terms here (group count is small)
         * so the evaluator need not sort the raw input. The leading numeric
         * term still sorts first (numbers precede symbols/powers).
         *
         * Skip the O(n log n) qsort when the terms are ALREADY canonically
         * ordered -- an O(n) scan of expr_compare instead. This is the common
         * case and the one that dominated a large symbolic sum: `Plus @@
         * Table[c[k] x, {k, n}]` arrives in order (c[1] x < c[2] x < ...), and
         * every re-evaluation of an already-sorted sum re-sorts terms that
         * never moved. Profiling `Plus @@ Table[c[k] x, {k, 2000}]` put ~50%
         * of the time in qsort/expr_compare; the pre-check turns ~n log n
         * comparisons into n. When the scan finds a descent it falls straight
         * through to qsort (with at most one wasted O(n) partial pass).
         * Mirrors the Orderless already-sorted fast path in evaluate_step. */
        /* expr_orderless_sort is adaptive: an already-sorted input costs it
         * n - 1 comparisons, and k sorted runs merge in O(n log k). */
        if (orderless)
            expr_orderless_sort(final_args, idx);
        final_res = expr_new_function(expr_new_symbol(SYM_Plus), final_args, idx);
        /* Certify the result as a fixed point when a second evaluation could
         * only re-derive it: every term is an atom or an evaluated fixed point
         * (no group merged into a fresh coeff * base node), the terms are
         * collected and canonically sorted, and no rule can fire -- Plus has no
         * DownValues/SubValues and no UpValues exist anywhere.  Otherwise the
         * evaluator's fixed-point loop re-ran this whole builtin on the result
         * just to see it unchanged: a second grouping and order scan of every
         * term (135135 of them per merge in issue #112). */
        if (orderless && symtab_up_value_count == 0) {
            SymbolDef* pd = symtab_get_def(SYM_Plus);
            bool ok = pd && !pd->down_values && !pd->sub_values && !pd->own_values;
            for (size_t j = 0; ok && j < idx; j++)
                ok = plus_certifiable_term(final_args[j]);
            if (ok) eval_mark_fixed_point(final_res);
        }
    }
    if (heap_bufs) free(final_args);
    
    expr_free(num_sum);
    for(size_t j=0; j<group_count; j++) {
        expr_free(groups[j].coeff);
        if (groups[j].temp_base) expr_free(groups[j].base);
    }
    if (heap_bufs) free(groups);
    
    return final_res;
}
