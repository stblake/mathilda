#include "pvec.h"
#include "stack_guard.h"
#include "sort.h"
#include "linkedlist_seq.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "arithmetic.h"
#include "assoc.h"
#include "assoc_struct.h"   /* OrderedQ compares an association's values */
#include "ndarray.h"   /* ndt_get for NDArray canonical ordering */
#include "ndstruct.h"  /* ndstruct_sort / ndstruct_ordering NDArray fast paths */
#include "pack.h"      /* pack_offer — a sorted machine list packs */
#include "common.h"    /* builtin_arg_error */
#include "take_drop.h" /* get_seq_spec_indices — Ordering[list, seq] reuses Take's spec */
#include "list/list_common.h" /* is_real_numeric / is_infinity / is_minus_infinity / is_listq */
#include "ndarray_internal.h" /* nd_sort_i64_asc / nd_sort_ascending / nd_argsort_* -- typed LinkedLists */
#include "ndreduce.h"  /* ndred_ranked_min / ndred_ranked_max — NDArray order-statistic path */
#include "numeric.h"   /* numericalize / numeric_machine_spec — key for symbolic reals */
#include "sparse/sparse.h" /* EXPR_SPARSE (SparseArray raw objects) */
#include "numeric_order.h" /* numord_key / numord_cmp: TakeLargest, RankedMin numeric order */
#include <ctype.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* ====================================================================
 * Canonical comparison of expressions (Mathematica-compatible `Order`).
 *
 * `expr_compare` lives here -- rather than in expr.c -- so the canonical
 * order policy is co-located with the user-facing Sort/OrderedQ builtins
 * that surface it.  The Orderless-attribute argument-sorting pipeline in
 * eval.c calls into this same comparator via expr.h.
 *
 * The order is the reference's, rule by rule (numbers first by value; then
 * products, powers and sums compared as polynomial terms from the last factor;
 * atoms before compound expressions; strings before symbols; symbols by the
 * string collation; other expressions by head, length, arguments).  The rules,
 * with examples, sit with their helpers in the "Canonical order" block below,
 * just above expr_compare.
 * ==================================================================== */

/* True for numeric atom kinds with an extractable double value. */
static bool is_atomic_numeric(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    /* is_rational_like, not is_rational: a Rational with a bignum numerator or
     * denominator (e.g. Rational[1, 10^25]) must still sort as the number it
     * is.  With the int64-only predicate it fell out of the numeric tier and
     * was misordered by the polynomial-degree machinery below. */
    if (is_rational_like(e)) return true;
    return false;
}

/* Extract the numerator and denominator of a rational-like atom (Integer,
 * BigInt, or Rational[int-like, int-like]) as GMP integers, initialising both
 * (caller mpz_clears).  Integer/BigInt yield den = 1.  The denominator keeps
 * its stored sign; canonical rationals are positive. */
static void rat_to_mpz_parts(const Expr* e, mpz_t num, mpz_t den) {
    if (expr_is_integer_like(e)) {
        expr_to_mpz(e, num);
        mpz_init_set_ui(den, 1);
    } else { /* Rational[num, den] */
        expr_to_mpz(e->data.function.args[0], num);
        expr_to_mpz(e->data.function.args[1], den);
    }
}

/* True for a literal complex number Complex[re, im] whose real and imaginary
 * parts are both real numeric atoms (Integer / Rational / Real / BigInt /
 * MPFR). Such a node is a NUMBER, not a polynomial expression -- it must not
 * be routed through the polynomial-degree machinery, whose symbol collector
 * would otherwise mistake the wrapper heads `Complex` (and `Rational`, when a
 * component is rational) for polynomial variables. That misroute made
 * `I/2 * Pi` canonicalize as `Pi * I/2` while `I * Pi` (integer imaginary
 * part, no `Rational` head) canonicalized correctly -- an inconsistency. */
static bool is_complex_number(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_Complex) return false;
    return is_atomic_numeric(e->data.function.args[0]) &&
           is_atomic_numeric(e->data.function.args[1]);
}

/* A real number atom as a double: correctly rounded for exact values of any
 * width (numeric_machine_value -- mpz_get_d(num)/mpz_get_d(den) was inf/inf =
 * NaN for a rational with huge parts), +-inf past the double range (sign
 * kept). Used only where a double is enough: the sign of a value, and the
 * machine key of a Complex part. Ordering of two real values is exact
 * (real_value_cmp). */
static double get_numeric_value(const Expr* e) {
    double v;
    if (numeric_machine_value(e, &v)) return v;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_get_d(e->data.mpfr, MPFR_RNDN);
#endif
    return 0;
}

#ifdef USE_MPFR
/* The value s*e of a real number atom other than a non-dyadic rational, set
 * EXACTLY into a freshly initialised `out`: every double, int64, BigInt and
 * MPFR is a dyadic rational that an MPFR of its own width holds exactly. */
static bool real_atom_exact_mpfr(const Expr* e, int s, mpfr_t out) {
    switch (e->type) {
        case EXPR_REAL:
            mpfr_init2(out, DBL_MANT_DIG);
            mpfr_set_d(out, e->data.real, MPFR_RNDN);
            break;
        case EXPR_INTEGER: {
            mpz_t z;
            expr_to_mpz(e, z);
            mpfr_init2(out, 64);
            mpfr_set_z(out, z, MPFR_RNDN);
            mpz_clear(z);
            break;
        }
        case EXPR_BIGINT: {
            size_t bits = mpz_sizeinbase(e->data.bigint, 2);
            mpfr_init2(out, (mpfr_prec_t)(bits < 2 ? 2 : bits));
            mpfr_set_z(out, e->data.bigint, MPFR_RNDN);
            break;
        }
        case EXPR_MPFR:
            mpfr_init2(out, mpfr_get_prec(e->data.mpfr));
            mpfr_set(out, e->data.mpfr, MPFR_RNDN);
            break;
        default:
            return false;
    }
    if (s < 0) mpfr_neg(out, out, MPFR_RNDN);
    return true;
}

/* s*e for a rational-like atom, as an mpq (initialised here). */
static void real_atom_mpq(const Expr* e, int s, mpq_t out) {
    mpz_t n, d;
    rat_to_mpz_parts(e, n, d);
    mpq_init(out);
    mpq_set_num(out, n);
    mpq_set_den(out, d);
    mpq_canonicalize(out);
    if (s < 0) mpq_neg(out, out);
    mpz_clear(n); mpz_clear(d);
}
#endif

/* ------------------------------------------------------------------ */
/* Canonical string order (WL collation)                              */
/* ------------------------------------------------------------------ */
/*
 * Strings compare on three levels, each lexicographic with the shorter
 * sequence first; a later level is consulted only on a tie:
 *
 *   L1  the PRIMARY characters alone, by collation group: digits < Latin
 *       letters (case and accents folded: a = A = \u00e4 = \u00c5) < script /
 *       Gothic / double-struck letters < Greek < Hebrew-letter symbols < `$` <
 *       the named symbol characters, the latter ordered by their long name
 *       (\[ClubSuit] < \[DiamondSuit] < \[HeartSuit] < \[SpadeSuit]).  Every
 *       other character -- ASCII punctuation, space, controls and most of
 *       Unicode -- is IGNORABLE at this level.
 *   L2  the per-character mask ignorable = 0 / primary = 1, so leading
 *       punctuation sorts first: "!-0" < "!0" < "0", and "" < "!" < "!@".
 *   L3  per character: an ignorable character's rank, or a primary
 *       character's place in its group (a < \u00e1 < ... < A < \u00c1); the
 *       first differing position wins.
 *
 * So "a" < "A" < "a!" < "a1", "a_b" < "a-b" < "ab" < "aB" < "Ab" < "ab.",
 * and ".hid" sorts beside "hid".  The weights are measured, not designed:
 * src/sort_collation_table.h records, for every BMP code point, its group
 * and rank, read off the reference's Sort of all 63,487 one-character
 * strings (two characters share a group when c2<>"a" sorts before c1<>"b").
 * The model reproduces the reference's Ordering on random strings drawn from
 * ASCII, accented Latin, Greek, CJK and the named symbols.  Code points
 * above the BMP are ignorable and rank after every BMP character.  Equal
 * keys mean equal strings; a final byte comparison guarantees that for
 * malformed UTF-8.
 */

#include "sort_collation_table.h"

/* Collation weights of one character. */
typedef struct {
    uint32_t prim;   /* 0 = ignorable at L1, else the collation group */
    uint32_t tert;   /* L3 weight: ignorable rank, or place within the group */
} CollChar;

/* Weights of a non-ASCII code point (binary searches over the tables). */
static void coll_lookup(uint32_t cp, CollChar* out) {
    if (cp <= 0xFFFF) {
        size_t lo = 0, hi = sizeof COLL_PRIM / sizeof COLL_PRIM[0];
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if (COLL_PRIM[mid].cp < cp) lo = mid + 1; else hi = mid;
        }
        if (lo < sizeof COLL_PRIM / sizeof COLL_PRIM[0] && COLL_PRIM[lo].cp == cp) {
            out->prim = COLL_PRIM[lo].group;
            out->tert = COLL_PRIM[lo].sub;
            return;
        }
        /* Last ignorable run starting at or below cp. */
        lo = 0; hi = sizeof COLL_IGN / sizeof COLL_IGN[0];
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if (COLL_IGN[mid].lo <= cp) lo = mid + 1; else hi = mid;
        }
        if (lo > 0 && cp <= COLL_IGN[lo - 1].hi) {
            out->prim = 0;
            out->tert = COLL_IGN[lo - 1].rank0 + (cp - COLL_IGN[lo - 1].lo);
            return;
        }
    }
    /* Astral plane, a surrogate, or an invalid byte: ignorable, after every
     * BMP character, in code-point order. */
    out->prim = 0;
    out->tert = COLL_NIGNORABLE + cp;
}

/* Read the character at *p (UTF-8 decoded; an invalid byte stands for
 * itself), advance *p, and fill `out`.  Returns 0 at end of string. */
static int coll_next(const unsigned char** p, CollChar* out) {
    const unsigned char* s = *p;
    unsigned c = *s;
    if (c == 0) return 0;
    if (c < 0x80) {
        *p = s + 1;
        out->prim = COLL_ASCII_PRIM[c];
        out->tert = COLL_ASCII_TERT[c];
        return 1;
    }
    /* Multi-byte UTF-8 sequence -> code point. */
    int n = (c >= 0xF0) ? 3 : (c >= 0xE0) ? 2 : (c >= 0xC0) ? 1 : 0;
    uint32_t cp = n ? (c & (0x3Fu >> n)) : c;
    int i = 1;
    for (; i <= n && (s[i] & 0xC0) == 0x80; i++) cp = (cp << 6) | (s[i] & 0x3Fu);
    if (i <= n) { cp = c; i = 1; }      /* truncated sequence: the byte alone */
    *p = s + i;
    if (n == 0) {                       /* stray continuation byte */
        out->prim = 0;
        out->tert = COLL_NIGNORABLE + 0x110000u + c;
        return 1;
    }
    coll_lookup(cp, out);
    return 1;
}

static int string_compare_canonical(const char* s1, const char* s2) {
    const unsigned char* a;
    const unsigned char* b;
    CollChar ca, cb;
    int ha, hb;

    /* L1: primary characters only (the common, early-exit case). */
    a = (const unsigned char*)s1; b = (const unsigned char*)s2;
    for (;;) {
        while ((ha = coll_next(&a, &ca)) && ca.prim == 0) {}
        while ((hb = coll_next(&b, &cb)) && cb.prim == 0) {}
        if (!ha || !hb) {
            if (ha != hb) return ha ? 1 : -1;
            break;
        }
        if (ca.prim != cb.prim) return ca.prim < cb.prim ? -1 : 1;
    }

    /* L2: punctuation/primary mask, position by position. */
    a = (const unsigned char*)s1; b = (const unsigned char*)s2;
    for (;;) {
        ha = coll_next(&a, &ca);
        hb = coll_next(&b, &cb);
        if (!ha || !hb) {
            if (ha != hb) return ha ? 1 : -1;
            break;
        }
        int ma = ca.prim != 0, mb = cb.prim != 0;
        if (ma != mb) return ma < mb ? -1 : 1;
    }

    /* L3: punctuation rank / letter case.  The masks are equal, so each
     * position pairs like with like. */
    a = (const unsigned char*)s1; b = (const unsigned char*)s2;
    while (coll_next(&a, &ca) && coll_next(&b, &cb)) {
        if (ca.tert != cb.tert) return ca.tert < cb.tert ? -1 : 1;
    }

    int c = strcmp(s1, s2);
    return (c > 0) - (c < 0);
}

/* Compare two packed lists straight off their buffers. Valid ONLY when the
 * shapes match exactly and the elements materialise to the same head class,
 * because the List order is elementwise while a buffer scan would otherwise
 * order by dims first: {{2.,0.},{1.,9.}} vs {{1.,9.,9.},{2.,0.,0.}} is +1
 * elementwise (2. > 1.) but -1 by dims (2 < 3). Sets *ok false when it cannot
 * decide, and the caller materialises instead. */
static int nd_packed_compare_fast(const Expr* a, const Expr* b, bool* ok) {
    const NDArrayData* x = &a->data.ndarray;
    const NDArrayData* y = &b->data.ndarray;
    *ok = false;
    if (x->rank != y->rank) return 0;
    size_t n = 1;
    for (int i = 0; i < x->rank; i++) {
        if (x->dims[i] != y->dims[i]) return 0;
        n *= (size_t)x->dims[i];
    }
    bool xi = (x->dtype == NDT_INT64), yi = (y->dtype == NDT_INT64);
    if (xi != yi) return 0;                                    /* Integer vs Real */
    if (!xi && ndt_is_complex(x->dtype) != ndt_is_complex(y->dtype))
        return 0;                                              /* Complex vs Real */
    *ok = true;
    if (xi) {
        for (size_t i = 0; i < n; i++) {
            int64_t va = ndt_get_i(x->data, i, x->dtype);
            int64_t vb = ndt_get_i(y->data, i, y->dtype);
            if (va != vb) return (va < vb) ? -1 : 1;
        }
        return 0;
    }
    for (size_t i = 0; i < n; i++) {
        double are, aim, bre, bim;
        ndt_get(x->data, i, x->dtype, &are, &aim);
        ndt_get(y->data, i, y->dtype, &bre, &bim);
        if (are < bre) return -1;
        if (are > bre) return 1;
        if (aim < bim) return -1;
        if (aim > bim) return 1;
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* Numbers                                                            */
/* ------------------------------------------------------------------ */

/* Rank of a real number's representation, for two equal values:
 * Integer < Real < Rational (1 < 1., 0.5 < 1/2). */
static int num_rank(const Expr* e) {
    if (expr_is_integer_like(e)) return 0;
    if (e->type == EXPR_REAL) return 1;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return 1;
#endif
    return 2;
}

/* Compare sa*a with sb*b, a and b real numeric atoms, sa/sb = +1 or -1.
 * Exact for two rational-likes; through doubles otherwise.  Value only. */
static int real_value_cmp(const Expr* a, int sa, const Expr* b, int sb) {
    /* Machine integers (the common case: coefficients, exponents). */
    if (a->type == EXPR_INTEGER && b->type == EXPR_INTEGER &&
        a->data.integer != INT64_MIN && b->data.integer != INT64_MIN) {
        int64_t va = sa < 0 ? -a->data.integer : a->data.integer;
        int64_t vb = sb < 0 ? -b->data.integer : b->data.integer;
        return (va > vb) - (va < vb);
    }
    if (a->type == EXPR_REAL && b->type == EXPR_REAL) {
        double va = sa * a->data.real, vb = sb * b->data.real;
        return (va > vb) - (va < vb);
    }
    if (is_rational_like(a) && is_rational_like(b)) {
        mpz_t an, ad, bn, bd;
        rat_to_mpz_parts(a, an, ad);
        rat_to_mpz_parts(b, bn, bd);
        if (sa < 0) mpz_neg(an, an);
        if (sb < 0) mpz_neg(bn, bn);
        mpz_mul(an, an, bd);           /* denominators are positive */
        mpz_mul(bn, bn, ad);
        int c = mpz_cmp(an, bn);
        mpz_clear(an); mpz_clear(ad); mpz_clear(bn); mpz_clear(bd);
        return (c > 0) - (c < 0);
    }
#ifdef USE_MPFR
    /* Mixed kinds (a double, an MPFR, an exact number) compare EXACTLY by
     * value, as "numbers first by value" requires: through doubles,
     * 2^53 + 1 tied 2.^53 (and sorted after it), and every MPFR past the
     * double range tied at inf, so Sort[{N[10^500], N[10^400]}] was out of
     * order. At most one side is a non-dyadic rational (two rationals were
     * compared above), and it is compared with mpfr_cmp_q. */
    {
        mpfr_t xa, xb;
        bool ea = real_atom_exact_mpfr(a, sa, xa);
        bool eb = real_atom_exact_mpfr(b, sb, xb);
        int c = 0;
        if (ea && eb) {
            c = mpfr_cmp(xa, xb);
        } else if (ea && is_rational_like(b)) {
            mpq_t q; real_atom_mpq(b, sb, q);
            c = mpfr_cmp_q(xa, q);
            mpq_clear(q);
        } else if (eb && is_rational_like(a)) {
            mpq_t q; real_atom_mpq(a, sa, q);
            c = -mpfr_cmp_q(xb, q);
            mpq_clear(q);
        } else {
            if (ea) mpfr_clear(xa);
            if (eb) mpfr_clear(xb);
            goto via_double;
        }
        if (ea) mpfr_clear(xa);
        if (eb) mpfr_clear(xb);
        return (c > 0) - (c < 0);
    }
via_double:
#endif
    {
        double va = sa * get_numeric_value(a);
        double vb = sb * get_numeric_value(b);
        return (va > vb) - (va < vb);
    }
}

static int real_sign(const Expr* e) {
    if (e->type == EXPR_INTEGER) return (e->data.integer > 0) - (e->data.integer < 0);
    if (is_rational_like(e)) {
        mpz_t n, d;
        rat_to_mpz_parts(e, n, d);
        int s = mpz_sgn(n);
        mpz_clear(n); mpz_clear(d);
        return s;
    }
    double v = get_numeric_value(e);
    return (v > 0) - (v < 0);
}

static int real_cmp(const Expr* a, const Expr* b) {
    int c = real_value_cmp(a, 1, b, 1);
    if (c) return c;
    int ra = num_rank(a), rb = num_rank(b);
    return (ra > rb) - (ra < rb);
}

/* A number: a real numeric atom or a literal Complex.  Order by real part,
 * then by the magnitude of the imaginary part (a real number has none), then
 * negative imaginary part first:
 *   -1 < -1 - I < 0 < -I < I < 1 < 1 - I < 1 + I < 1 - 2 I < 1. */
/* 0 for a number, 1 for Underflow[], -1 for -Underflow[] (Times[-1,
 * Underflow[]]), 2 for Overflow[]. */
static int surrogate_kind(const Expr* e) {
    if (numeric_is_range_surrogate(e))
        return e->data.function.head->data.symbol.name == SYM_Overflow ? 2 : 1;
    if (e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Times
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer == -1
        && numeric_is_underflow_expr(e->data.function.args[1]))
        return -1;
    return 0;
}

/* Overflow[] and +-Underflow[] in the number tier, as the reference orders
 * them: Underflow[] is a positive number smaller than every positive number
 * (after 0 and the negatives), -Underflow[] the negative one just below 0,
 * Overflow[] follows every finite number. A Complex is placed by its real
 * part. */
static int surrogate_cmp(const Expr* a, const Expr* b, int ka, int kb) {
    if (ka && kb) return (ka > kb) - (ka < kb);
    if (ka == 2) return 1;
    if (kb == 2) return -1;
    int k = ka ? ka : kb;
    const Expr* x = ka ? b : a;
    const Expr* rx = is_complex_number(x) ? x->data.function.args[0] : x;
    int sx = real_sign(rx);
    /* +Underflow[] is above x unless x > 0; -Underflow[] below x unless x < 0 */
    int c = k > 0 ? (sx > 0 ? -1 : 1) : (sx < 0 ? 1 : -1);
    return ka ? c : -c;
}

static int number_cmp(const Expr* a, const Expr* b) {
    int ka = surrogate_kind(a), kb = surrogate_kind(b);
    if (ka || kb) return surrogate_cmp(a, b, ka, kb);
    const Expr* ra = is_complex_number(a) ? a->data.function.args[0] : a;
    const Expr* rb = is_complex_number(b) ? b->data.function.args[0] : b;
    const Expr* ia = is_complex_number(a) ? a->data.function.args[1] : NULL;
    const Expr* ib = is_complex_number(b) ? b->data.function.args[1] : NULL;
    int c = real_cmp(ra, rb);
    if (c) return c;
    if (!ia || !ib) return ia ? 1 : ib ? -1 : 0;
    int sa = real_sign(ia), sb = real_sign(ib);
    c = real_value_cmp(ia, sa < 0 ? -1 : 1, ib, sb < 0 ? -1 : 1);   /* |im| */
    if (c) return c;
    if (sa != sb) return sa < sb ? -1 : 1;
    int qa = num_rank(ia), qb = num_rank(ib);
    return (qa > qb) - (qa < qb);
}

static bool is_number(const Expr* e) {
    return is_atomic_numeric(e) || is_complex_number(e) || surrogate_kind(e) != 0;
}

/* ------------------------------------------------------------------ */
/* Products, sums, powers                                             */
/* ------------------------------------------------------------------ */

static bool has_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

/* View e as `coef * f1 * ... * fn` (Times) or `num + t1 + ... + tn` (Plus):
 * a leading number is split off; a non-`head` expression is one item. */
static void split_items(const Expr* const* self, const char* head,
                        const Expr** num, const Expr* const** items, size_t* n) {
    const Expr* e = *self;
    *num = NULL;
    if (has_head(e, head) && e->data.function.arg_count > 0) {
        const Expr* const* args = (const Expr* const*)e->data.function.args;
        size_t k = e->data.function.arg_count;
        if (k > 1 && is_number(args[0])) { *num = args[0]; args++; k--; }
        *items = args;
        *n = k;
    } else {
        *items = self;
        *n = 1;
    }
}

/* Compare two item lists from the LAST item backwards; the shorter list wins
 * a tie. */
static int items_cmp_rev(const Expr* const* ia, size_t na,
                         const Expr* const* ib, size_t nb) {
    size_t m = na < nb ? na : nb;
    for (size_t i = 1; i <= m; i++) {
        int c = expr_compare(ia[na - i], ib[nb - i]);
        if (c) return c;
    }
    return (na > nb) - (na < nb);
}

/* Times / Plus rule.  `unit` is the value an absent number stands for (1 for
 * a coefficient, 0 for a numeric term). */
static int assoc_cmp(const Expr* a, const Expr* b, const char* head, const Expr* unit) {
    const Expr *na, *nb;
    const Expr* const* ia;
    const Expr* const* ib;
    size_t ka, kb;
    split_items(&a, head, &na, &ia, &ka);
    split_items(&b, head, &nb, &ib, &kb);
    int c = items_cmp_rev(ia, ka, ib, kb);
    if (c) return c;
    if (na || nb) {
        c = number_cmp(na ? na : unit, nb ? nb : unit);
        if (c) return c;
    }
    bool ha = has_head(a, head), hb = has_head(b, head);
    return ha == hb ? 0 : ha ? 1 : -1;
}

/* Power rule: bases, then exponents; a non-power is base^1. */
static int power_cmp(const Expr* a, const Expr* b, const Expr* one) {
    bool pa = has_head(a, SYM_Power) && a->data.function.arg_count == 2;
    bool pb = has_head(b, SYM_Power) && b->data.function.arg_count == 2;
    const Expr* ba = pa ? a->data.function.args[0] : a;
    const Expr* bb = pb ? b->data.function.args[0] : b;
    int c = expr_compare(ba, bb);
    if (c) return c;
    c = expr_compare(pa ? a->data.function.args[1] : one,
                     pb ? b->data.function.args[1] : one);
    if (c) return c;
    return pa == pb ? 0 : pa ? 1 : -1;
}

/* Symbols by the string collation of their names without context, then by
 * full name. */
static const char* short_name(const char* s) {
    const char* p = strrchr(s, '`');
    return p ? p + 1 : s;
}

static int symbol_cmp(const Expr* a, const Expr* b) {
    const char* x = a->data.symbol.name;
    const char* y = b->data.symbol.name;
    if (x == y) return 0;
    int c = string_compare_canonical(short_name(x), short_name(y));
    if (c) return c;
    c = strcmp(x, y);
    return (c > 0) - (c < 0);
}

static int opaque_cmp(const Expr* a, const Expr* b);

static const Expr* infinity_alias(const Expr* e) {
    static Expr* k_inf = NULL;
    static Expr* k_cinf = NULL;
    if (e->type != EXPR_SYMBOL) return e;
    const char* n = e->data.symbol.name;
    if (n != SYM_Infinity && n != SYM_ComplexInfinity) return e;
    if (!k_inf) {
        Expr* one[1];
        one[0] = expr_new_integer(1);
        k_inf = expr_new_function(expr_new_symbol(SYM_DirectedInfinity), one, 1);
        k_cinf = expr_new_function(expr_new_symbol(SYM_DirectedInfinity), NULL, 0);
    }
    return n == SYM_Infinity ? k_inf : k_cinf;
}

int expr_compare(const Expr* a, const Expr* b) {
    if (a == b) return 0;
    if (!a) return -1;
    if (!b) return 1;

    /* Fast paths for the two commonest shapes, each the exact outcome of the
     * general rules below:
     *   - two machine integers: the numeric tier, by value;
     *   - two calls with the SAME symbolic head that is not an arithmetic or
     *     number head (Times, Plus, Power, Complex, Rational): no packed,
     *     sparse, infinity or number tier applies, so it is step 6 directly
     *     -- equal heads, then length, then the arguments in order.
     * Sorting a large sum compares g[x[i], x[j]] kernels millions of times;
     * each nested level used to walk the whole tier preamble. */
    if (a->type == EXPR_INTEGER && b->type == EXPR_INTEGER)
        return (a->data.integer > b->data.integer) - (a->data.integer < b->data.integer);
    MTH_STACK_CHECK();   /* recursive on both trees: the shared depth guard */
    if (a->type == EXPR_FUNCTION && b->type == EXPR_FUNCTION) {
        const Expr* ha = a->data.function.head;
        const Expr* hb = b->data.function.head;
        if (ha && hb && ha->type == EXPR_SYMBOL && hb->type == EXPR_SYMBOL) {
            const char* h = ha->data.symbol.name;
            const char* g = hb->data.symbol.name;
            /* Two calls whose (symbolic) heads are both outside the number,
             * product, power and sum tiers -- and are not the infinity
             * symbols, which alias -- reach step 6 with nothing in between:
             * heads, then length, then arguments.  Cos[t] against Sin[t]
             * (every trig product sorts it) used to walk the whole preamble
             * once for the calls and once more for their heads. */
            bool plain_h = h != SYM_Times && h != SYM_Plus && h != SYM_Power &&
                           h != SYM_Complex && h != SYM_Rational &&
                           h != SYM_Infinity && h != SYM_ComplexInfinity &&
                           h != SYM_Overflow && h != SYM_Underflow;
            bool plain_g = g == h ? plain_h
                         : g != SYM_Times && g != SYM_Plus && g != SYM_Power &&
                           g != SYM_Complex && g != SYM_Rational &&
                           g != SYM_Infinity && g != SYM_ComplexInfinity &&
                           g != SYM_Overflow && g != SYM_Underflow;
            if (plain_h && plain_g && h != g) {
                int c = symbol_cmp(ha, hb);
                if (c) return c;
                /* equal collation of different names cannot happen
                 * (symbol_cmp falls back to strcmp), but stay exact */
            }
            if (plain_h && plain_g && h == g) {
                size_t ac = a->data.function.arg_count;
                size_t bc = b->data.function.arg_count;
                if (ac != bc) return (ac < bc) ? -1 : 1;
                for (size_t i = 0; i < ac; i++) {
                    int c = expr_compare(a->data.function.args[i], b->data.function.args[i]);
                    if (c != 0) return c;
                }
                return 0;
            }
        }
    }

    /* 0. Packed lists order as the Lists they are, NOT in the NDArray tier at
     * step 5 below (which sorts after everything and treats dtype as identity).
     * Two packed lists of matching shape and element class compare straight off
     * their buffers -- the case that costs, since Orderless sorting of an
     * arithmetic head hits it. Everything else materialises: correct by
     * construction, and only paid when a packed list is genuinely being ordered
     * against structural material. */
    if (is_packed_list(a) || is_packed_list(b)) {
        if (is_packed_list(a) && is_packed_list(b)) {
            bool ok;
            int c = nd_packed_compare_fast(a, b, &ok);
            if (ok) return c;
        }
        /* ONE packed list against a NUMBER, a literal Complex or a String.
         *
         * Steps 1, 1b and 2 below settle those three tiers on membership
         * alone: whichever side is the number/complex/string wins, and the
         * other side's CONTENTS are never read. Materialising to discover that
         * is pure waste, and it is not a rare shape -- it is what `Orderless`
         * does on every call. The evaluator sorts `GCD[1234, cv]` before
         * dispatching, that comparison is packed-against-scalar, and 200000
         * Expr nodes were being built and thrown away per sort. Measured at
         * 10^6/200000 elements: GCD 38.6 ms packed against 16.7 ms visible and
         * LCM 29.4 against 8.3, purely from this -- `Mod` and `Quotient`, the
         * same kernels without ATTR_ORDERLESS, showed no gap at all.
         *
         * The stand-in is an EMPTY List rather than a hardcoded verdict. A
         * packed list IS a List, so `List[]` lands in exactly the same tier and
         * the existing code computes the answer; writing `return 1` here would
         * restate an ordering rule in a second place and let the two drift.
         * Restricted to the three tiers where the result provably cannot depend
         * on the elements -- a Symbol or a general expression on the other side
         * reaches step 3's polynomial-degree walk, which does read them, and
         * still materialises. */
        const Expr* other = is_packed_list(a) ? b : a;
        if (is_atomic_numeric(other) || is_complex_number(other) ||
            other->type == EXPR_STRING) {
            Expr* stub = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
            int c = is_packed_list(a) ? expr_compare(stub, b)
                                      : expr_compare(a, stub);
            expr_free(stub);
            return c;
        }

        Expr* ma = is_packed_list(a) ? ndarray_to_nested_list(a) : NULL;
        Expr* mb = is_packed_list(b) ? ndarray_to_nested_list(b) : NULL;
        int c = expr_compare(ma ? ma : a, mb ? mb : b);
        if (ma) expr_free(ma);
        if (mb) expr_free(mb);
        return c;
    }

    /* 0b. SparseArray raw objects sort after numbers and before everything
     * else; two arrays order by dims, then size, then contents (sp_compare). */
    if (a->type == EXPR_SPARSE || b->type == EXPR_SPARSE) {
        if (a->type == EXPR_SPARSE && b->type == EXPR_SPARSE)
            return sp_compare(a->data.sparse, b->data.sparse);
        const Expr* other = a->type == EXPR_SPARSE ? b : a;
        int sign = a->type == EXPR_SPARSE ? 1 : -1;
        if (is_atomic_numeric(other) || is_complex_number(other)) return sign;
        return -sign;
    }

    /* Infinity and ComplexInfinity are symbols here; they order as the
     * DirectedInfinity[1] and DirectedInfinity[] they stand for. */
    a = infinity_alias(a);
    b = infinity_alias(b);
    if (a == b) return 0;

    /* NDArray and CompiledFunction objects sort after everything. */
    if (a->type == EXPR_NDARRAY || a->type == EXPR_COMPILED ||
        a->type == EXPR_LINKEDLIST || a->type == EXPR_PVEC ||
        b->type == EXPR_PVEC ||
        b->type == EXPR_NDARRAY || b->type == EXPR_COMPILED ||
        b->type == EXPR_LINKEDLIST)
        return opaque_cmp(a, b);

    /* 1. Numbers first, by value. */
    bool a_num = is_number(a), b_num = is_number(b);
    if (a_num && b_num) return number_cmp(a, b);
    if (a_num) return -1;
    if (b_num) return 1;

    /* 2-4. Products, then powers, then sums, as polynomial terms: a power
     * is compared before a sum, so x^2 < a + x ((a + x)^1 against x^2). */
    static Expr* k_zero = NULL;
    static Expr* k_one = NULL;
    if (!k_one) { k_zero = expr_new_integer(0); k_one = expr_new_integer(1); }
    if (has_head(a, SYM_Times) || has_head(b, SYM_Times))
        return assoc_cmp(a, b, SYM_Times, k_one);
    if (has_head(a, SYM_Power) || has_head(b, SYM_Power))
        return power_cmp(a, b, k_one);
    if (has_head(a, SYM_Plus) || has_head(b, SYM_Plus))
        return assoc_cmp(a, b, SYM_Plus, k_zero);

    /* 5. Atoms before compound expressions; strings before symbols. */
    if (a->type == EXPR_STRING && b->type == EXPR_STRING)
        return string_compare_canonical(a->data.string, b->data.string);
    if (a->type == EXPR_STRING) return -1;
    if (b->type == EXPR_STRING) return 1;
    if (a->type == EXPR_SYMBOL && b->type == EXPR_SYMBOL) return symbol_cmp(a, b);
    if (a->type == EXPR_SYMBOL) return -1;
    if (b->type == EXPR_SYMBOL) return 1;

    /* 6. Head, then length, then the arguments left to right. */
    if (a->type == EXPR_FUNCTION && b->type == EXPR_FUNCTION) {
        int head_cmp = expr_compare(a->data.function.head, b->data.function.head);
        if (head_cmp != 0) return head_cmp;
        size_t ac = a->data.function.arg_count;
        size_t bc = b->data.function.arg_count;
        if (ac != bc) return (ac < bc) ? -1 : 1;
        for (size_t i = 0; i < ac; i++) {
            int c = expr_compare(a->data.function.args[i], b->data.function.args[i]);
            if (c != 0) return c;
        }
        return 0;
    }
    return 0;
}

/* NDArray / CompiledFunction ordering: after every other expression. */
static int opaque_cmp(const Expr* a, const Expr* b) {
    /* 5. NDArrays: dtype, then rank, then dims, then row-major data (re then
     * im), lexicographic — a stable total order across dtypes. */
    if (a->type == EXPR_NDARRAY && b->type == EXPR_NDARRAY) {
        NDType dta = a->data.ndarray.dtype, dtb = b->data.ndarray.dtype;
        if (dta != dtb) return (dta < dtb) ? -1 : 1;
        if (a->data.ndarray.rank != b->data.ndarray.rank) {
            return (a->data.ndarray.rank < b->data.ndarray.rank) ? -1 : 1;
        }
        size_t n = 1;
        for (int i = 0; i < a->data.ndarray.rank; i++) {
            int64_t da = a->data.ndarray.dims[i], db = b->data.ndarray.dims[i];
            if (da != db) return (da < db) ? -1 : 1;
            n *= (size_t)da;
        }
        for (size_t i = 0; i < n; i++) {
            double are, aim, bre, bim;
            ndt_get(a->data.ndarray.data, i, dta, &are, &aim);
            ndt_get(b->data.ndarray.data, i, dtb, &bre, &bim);
            if (are < bre) return -1;
            if (are > bre) return 1;
            if (aim < bim) return -1;
            if (aim > bim) return 1;
        }
        return 0;
    }
    if (a->type == EXPR_NDARRAY) return 1;
    if (b->type == EXPR_NDARRAY) return -1;

    /* 6. CompiledFunction objects: order by their structural hash; equal
     * ones (compiled_function_same) are 0, a hash collision by payload. */
    if (a->type == EXPR_COMPILED && b->type == EXPR_COMPILED) {
        uint64_t ia = compiled_function_identity(a->data.compiled);
        uint64_t ib = compiled_function_identity(b->data.compiled);
        if (ia != ib) return (ia < ib) ? -1 : 1;
        if (compiled_function_same(a->data.compiled, b->data.compiled)) return 0;
        return (uintptr_t)a->data.compiled < (uintptr_t)b->data.compiled ? -1 : 1;
    }
    if (a->type == EXPR_COMPILED) return 1;
    if (b->type == EXPR_COMPILED) return -1;

    /* 7. LinkedList objects, last: order by the payload's stable id (creation
     * order), never by contents, which may change under a sort. */
    if (a->type == EXPR_LINKEDLIST && b->type == EXPR_LINKEDLIST) {
        uint64_t ia = ll_id(a->data.llist), ib = ll_id(b->data.llist);
        if (ia != ib) return (ia < ib) ? -1 : 1;
        return 0;
    }
    if (a->type == EXPR_LINKEDLIST) return 1;
    if (b->type == EXPR_LINKEDLIST) return -1;

    /* 8. PVector values, after everything: length, then elementwise. */
    if (a->type == EXPR_PVEC && b->type == EXPR_PVEC)
        return pv_compare(a->data.pvec, b->data.pvec);
    if (a->type == EXPR_PVEC) return 1;
    if (b->type == EXPR_PVEC) return -1;

    return 0;
}

/* qsort adaptor over Expr* slots, using the canonical order. */
static int sort_cmp_expr_ptrs(const void* a, const void* b) {
    return expr_compare(*(Expr* const*)a, *(Expr* const*)b);
}

/* Canonically sort args[0..n) in place (the Orderless canonicalisation).
 *
 * Adaptive: one pass finds the maximal ascending runs, which are then merged
 * pairwise, bottom-up -- O(n log r) comparisons for r runs instead of
 * O(n log n).  Orderless input is very often a concatenation of sorted pieces:
 * Plus of k canonical sums flattens to k sorted runs (13 runs of 10395 terms
 * in the issue #112 Dirac trace), where a full qsort re-compared every term
 * log2(135135) ~ 17 times.  A sorted input costs n - 1 comparisons; input with
 * many short runs (r > n/8, i.e. effectively unordered) goes to qsort, whose
 * constant factor is lower there.  Equal elements are expr_eq-equivalent under
 * the canonical order, so stability is immaterial. */
void expr_orderless_sort(Expr** args, size_t n) {
    if (!args || n < 2) return;
    /* The run starts and the merge buffer live on the stack for the small
     * argument lists every Plus/Times call sorts (the common case is n = 2 or
     * 3, usually already in order): two malloc/free pairs per product were a
     * visible share of exact arithmetic in a Table body. */
    enum { SORT_SMALL = 16 };
    size_t runs_stack[SORT_SMALL];
    Expr* tmp_stack[SORT_SMALL];
    size_t cap = SORT_SMALL, nr = 0;
    size_t* runs = runs_stack;
    runs[nr++] = 0;
    bool unordered = false;                 /* too many runs: plain qsort */
    for (size_t i = 1; i < n; i++) {
        if (expr_compare(args[i - 1], args[i]) > 0) {
            if (nr >= 2 && nr > n / 8) { unordered = true; break; }
            if (nr == cap) {
                size_t* r2 = malloc(sizeof(size_t) * cap * 2);
                if (!r2) { unordered = true; break; }
                memcpy(r2, runs, sizeof(size_t) * nr);
                if (runs != runs_stack) free(runs);
                runs = r2; cap *= 2;
            }
            runs[nr++] = i;
        }
    }
    if (!unordered && nr == 1) { if (runs != runs_stack) free(runs); return; }
    Expr** tmp = unordered ? NULL
               : (n <= SORT_SMALL ? tmp_stack : malloc(sizeof(Expr*) * n));
    if (!tmp) {
        if (runs != runs_stack) free(runs);
        qsort(args, n, sizeof(Expr*), sort_cmp_expr_ptrs);
        return;
    }
    Expr** src = args;
    Expr** dst = tmp;
    while (nr > 1) {
        size_t out = 0;
        for (size_t k = 0; k < nr; k += 2) {
            size_t lo = runs[k];
            size_t mid = (k + 1 < nr) ? runs[k + 1] : n;
            size_t hi = (k + 2 < nr) ? runs[k + 2] : n;
            size_t i = lo, j = mid, o = lo;
            while (i < mid && j < hi)
                dst[o++] = (expr_compare(src[j], src[i]) < 0) ? src[j++] : src[i++];
            while (i < mid) dst[o++] = src[i++];
            while (j < hi)  dst[o++] = src[j++];
            runs[out++] = lo;
        }
        nr = out;
        Expr** t = src; src = dst; dst = t;
    }
    if (src != args) memcpy(args, src, sizeof(Expr*) * n);
    if (tmp != tmp_stack) free(tmp);
    if (runs != runs_stack) free(runs);
}

/* ==================================================================== */

static Expr* current_sort_p = NULL;

/* Compare ea against eb the way the sort family does: canonical order when p is
 * NULL, else the user ordering function p invoked as p[ea, eb]. Returns a
 * qsort-style sign — negative when ea sorts before eb, positive after, 0 equal.
 * "In order" for a custom p means it returns True or 1 (the Order/OrderedQ
 * surface convention); anything unrecognised defaults to "in order". Shared by
 * Sort's custom_compare and Ordering's index comparator so the two never drift. */
static int cmp_with_p(Expr* ea, Expr* eb, Expr* p) {
    if (p == NULL) {
        return expr_compare(ea, eb);
    }

    /* Call p[ea, eb]. */
    Expr* args[2] = { expr_copy(ea), expr_copy(eb) };
    Expr* call = expr_new_function(expr_copy(p), args, 2);
    Expr* result = eval_callback(call);
    expr_free(call);

    int cmp = -1; /* default to "in order" (ea before eb) */
    if (result->type == EXPR_INTEGER) {
        /* 1: ea before eb; 0: same; -1: ea after eb. */
        if (result->data.integer == 1) cmp = -1;
        else if (result->data.integer == 0) cmp = 0;
        else if (result->data.integer == -1) cmp = 1;
    } else if (result->type == EXPR_SYMBOL) {
        if (result->data.symbol.name == SYM_True) cmp = -1;
        else if (result->data.symbol.name == SYM_False) cmp = 1;
    }

    expr_free(result);
    return cmp;
}

static int custom_compare(const void* a, const void* b) {
    return cmp_with_p(*(Expr**)a, *(Expr**)b, current_sort_p);
}

/*
 * Mathematica's merge sort for a user ordering function p, over a permutation.
 *
 * Sort[list, p] is not "any sort consistent with p": a strict p such as Greater
 * says False for equal elements, so ties come out in an order fixed by the
 * algorithm -- Sort[<|a -> 2, b -> 2, c -> 1|>, Greater] is <|b -> 2, a -> 2,
 * c -> 1|>. Mathematica 15 uses a top-down merge sort (left half floor(n/2))
 * whose merge keeps the LEFT element unless p[left, right] is False or -1;
 * this reproduces its output exactly, including Sort[list, -1 &] reversing the
 * list and Order-style p (0 on ties) being stable. It is O(n log n) calls of p.
 *
 * subj[i] is what p compares for element i; idx is the permutation, sorted in
 * place, tmp scratch of the same length. With p == NULL the canonical order is
 * used (stable; `desc` flips it). `swap` calls p[right, left] instead, which is
 * how ReverseSortBy[list, f, p] orders.
 */
/* What an ordering compares for element i of a collection: keys[i] (computed
 * f-values) when keys is set, else the element of q (an association entry's
 * value). Borrowed; a LinkedList's typed slot is a ring box (llq_peek), so a
 * comparison takes its own references first. */
typedef struct { Expr** keys; LLSeq* q; bool assoc; } SortSubj;

static Expr* sort_subject(Expr* elem, bool assoc);

static Expr* subj_at(const SortSubj* s, size_t i) {
    if (s->keys) return s->keys[i];
    return sort_subject(llq_peek(s->q, i), s->assoc);
}

static void p_merge_sort(size_t* idx, size_t* tmp, size_t n, const SortSubj* subj,
                         Expr* p, bool swap, bool desc) {
    if (n < 2) return;
    size_t m = n / 2;
    p_merge_sort(idx, tmp, m, subj, p, swap, desc);
    p_merge_sort(idx + m, tmp, n - m, subj, p, swap, desc);
    size_t i = 0, j = m, k = 0;
    while (i < m && j < n) {
        Expr* l = expr_copy(subj_at(subj, idx[i]));
        Expr* r = expr_copy(subj_at(subj, idx[j]));
        bool left_first;
        if (p) left_first = (swap ? cmp_with_p(r, l, p) : cmp_with_p(l, r, p)) <= 0;
        else   left_first = desc ? expr_compare(l, r) >= 0 : expr_compare(l, r) <= 0;
        expr_free(l); expr_free(r);
        tmp[k++] = left_first ? idx[i++] : idx[j++];
    }
    while (i < m) tmp[k++] = idx[i++];
    while (j < n) tmp[k++] = idx[j++];
    memcpy(idx, tmp, n * sizeof(size_t));
}

/* A fresh identity permutation of n sorted by p_merge_sort. Caller frees. */
static size_t* p_sort_perm(const SortSubj* subj, size_t n, Expr* p, bool swap, bool desc) {
    size_t* idx = malloc(sizeof(size_t) * (n ? n : 1));
    size_t* tmp = malloc(sizeof(size_t) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) idx[i] = i;
    p_merge_sort(idx, tmp, n, subj, p, swap, desc);
    free(tmp);
    return idx;
}

/* The thing an ordering compares for element `elem` of a collection: the value
 * of an association entry, else the element itself. Borrowed. */
static Expr* sort_subject(Expr* elem, bool assoc) {
    if (assoc && elem->type == EXPR_FUNCTION && elem->data.function.arg_count == 2)
        return elem->data.function.args[1];
    return elem;
}

/* Sort a collection's elements (an association's entries by value; a
 * LinkedList's from its slots) with the merge sort above, into a collection of
 * the same kind. Caller owns the result. */
static Expr* sort_collection_p(const Expr* coll, Expr* p, bool swap, bool desc) {
    LLSeq q;
    llq_open(coll, &q);
    SortSubj subj = { NULL, &q, is_association(coll) };
    size_t* perm = p_sort_perm(&subj, q.n, p, swap, desc);
    Expr* r = llq_emit(&q, perm, q.n);
    free(perm);
    llq_close(&q);
    return r;
}

/* Sort / Ordering of a typed (machine-number) LinkedList: the raw slots
 * gathered into one scratch buffer and ordered by the very kernels the packed
 * List's Sort and Ordering run (ndstruct_sort / ndstruct_ordering), so the
 * answers agree to the bit. NULL for a boxed, complex or empty list (the
 * element path answers). */
static Expr* sort_ll_machine(const LinkedList* ll, bool desc) {
    LLKind k = ll_kind(ll);
    int64_t n = ll_length(ll);
    if (n == 0 || (k != LL_I64 && k != LL_REAL)) return NULL;
    void* buf = malloc(sizeof(double) * (size_t)n);
    if (!buf) return NULL;
    ll_gather(ll, 0, n, buf);
    if (k == LL_I64) nd_sort_i64_asc((int64_t*)buf, (size_t)n);
    else             nd_sort_ascending((double*)buf, (size_t)n);
    LinkedList* out = ll_from_buffer(k, buf, n);
    free(buf);
    Expr* r = expr_new_linkedlist(out);
    if (!desc) return r;
    LinkedList* rv = ll_new();
    ll_append_range_rev(rv, out, 0, n);
    expr_free(r);
    return expr_new_linkedlist(rv);
}

/* 0-based argsort of a typed LinkedList's slots (ndstruct_ordering's kernel),
 * or NULL. Caller frees. */
static int64_t* ordering_ll_machine(const LinkedList* ll) {
    LLKind k = ll_kind(ll);
    int64_t n = ll_length(ll);
    if (n == 0 || (k != LL_I64 && k != LL_REAL)) return NULL;
    void* buf = malloc(sizeof(double) * (size_t)n);
    int64_t* idx = malloc(sizeof(int64_t) * (size_t)n);
    if (!buf || !idx) { free(buf); free(idx); return NULL; }
    ll_gather(ll, 0, n, buf);
    bool ok = (k == LL_I64) ? nd_argsort_i64((const int64_t*)buf, (size_t)n, idx)
                            : nd_argsort_real((const double*)buf, (size_t)n, idx);
    free(buf);
    if (!ok) { free(idx); return NULL; }
    return idx;
}

Expr* builtin_sort(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1 || res->data.function.arg_count > 2) {
        return NULL;
    }
    
    Expr* list = res->data.function.args[0];

    /* Sort[ndarray]: sort the flat buffer directly (see ndstruct.c). */
    if (is_ndarray(list)) return ndstruct_sort(res);

    if (list->type == EXPR_LINKEDLIST && res->data.function.arg_count == 1) {
        Expr* fast = sort_ll_machine(list->data.llist, false);
        if (fast) return fast;
    }

    /* a Rational/Complex number is an atom: Sort[3/4] is not 3/4 sorted as {3, 4} */
    if ((list->type != EXPR_FUNCTION && list->type != EXPR_LINKEDLIST) || expr_is_number_atom(list))
        return builtin_normal_error("Sort", res, 1);

    /* Sort[assoc] orders the entries by their values (keys follow). */
    if (res->data.function.arg_count == 1 && is_association(list))
        return assoc_sort_by_value(list);

    Expr* p = (res->data.function.arg_count == 2) ? res->data.function.args[1] : NULL;

    /* Sort[list, p] / Sort[assoc, p]: Mathematica's merge sort, so ties under a
     * strict p land where Mathematica puts them (an association compares its
     * values; the entries move with them). */
    if (p) return pack_offer(sort_collection_p(list, p, false, false));

    /* A (boxed or complex) LinkedList: its indices, sorted by the canonical
     * order of the elements read from the slots (stable by position), and
     * the answer copied slot to slot. */
    if (list->type == EXPR_LINKEDLIST) {
        LLSeq q;
        llq_open(list, &q);
        SortSubj subj = { NULL, &q, false };
        size_t* perm = p_sort_perm(&subj, q.n, NULL, false, false);
        Expr* r = llq_emit(&q, perm, q.n);
        free(perm);
        llq_close(&q);
        return r;
    }

    size_t count = list->data.function.arg_count;
    if (count == 0) return expr_copy(list);

    Expr** sorted_args = malloc(sizeof(Expr*) * count);
    for (size_t i = 0; i < count; i++) {
        sorted_args[i] = expr_copy(list->data.function.args[i]);
    }
    
    // Set global context for comparison
    Expr* old_p = current_sort_p;
    current_sort_p = p;
    
    qsort(sorted_args, count, sizeof(Expr*), custom_compare);
    
    current_sort_p = old_p;
    
    Expr* result = expr_new_function(expr_copy(list->data.function.head), sorted_args, count);
    free(sorted_args);

    /* A sorted machine-number list is worth packing: it is the shape most
     * likely to be reduced or indexed next. Declines when the head is not List
     * (Sort[g[3., 1.]] stays g[...]) or the elements are not uniform. */
    return pack_offer(result);
}

/* ------------------- SortBy ------------------- */

/* A payload paired with the sort key f[payload], for a key-once qsort
 * (avoids re-evaluating f during every comparison). */
/* An element (by index into the sequence being sorted, g_sb_q) paired with its
 * sort key: f[element] computed once (owned), or NULL when the key is the
 * element's own subject (TakeLargest without f). */
typedef struct { size_t pos; Expr* key; bool multi; } SortByPair;

static LLSeq* g_sb_q = NULL;          /* the sequence the SortByPair comparators read */
static bool   g_sb_assoc = false;

/* New references (a ring box of a typed slot would not survive the next peeks). */
static Expr* sb_payload(const SortByPair* p) { return expr_copy(llq_peek(g_sb_q, p->pos)); }
static Expr* sb_key(const SortByPair* p) {
    return p->key ? expr_copy(p->key) : expr_copy(sort_subject(llq_peek(g_sb_q, p->pos), g_sb_assoc));
}

/* qsort over pairs with the comparators below reading `q`. */
static void sb_sort(SortByPair* pairs, size_t n, LLSeq* q, bool assoc, int (*cmp)(const void*, const void*)) {
    LLSeq* sq = g_sb_q; bool sa = g_sb_assoc;
    g_sb_q = q; g_sb_assoc = assoc;
    qsort(pairs, n, sizeof(SortByPair), cmp);
    g_sb_q = sq; g_sb_assoc = sa;
}

/* SortBy order: by the key; ties by the canonical order of the element itself
 * (for an association, of the whole entry, i.e. by key) when sorting by a
 * single f, and by input position for a list {f1, f2, ...} -- both as in
 * Mathematica 15: SortBy[{{1, "b"}, {1, "a"}}, First] puts {1, "a"} first,
 * SortBy[{{1, "b"}, {1, "a"}}, {First}] leaves the order alone. */
static int sortby_pair_cmp(const void* a, const void* b) {
    const SortByPair* pa = (const SortByPair*)a;
    const SortByPair* pb = (const SortByPair*)b;
    int c = expr_compare(pa->key, pb->key);
    if (c) return c;
    if (!pa->multi) {
        Expr* x = sb_payload(pa);
        Expr* y = sb_payload(pb);
        c = expr_compare(x, y);
        expr_free(x); expr_free(y);
        if (c) return c;
    }
    return (pa->pos < pb->pos) ? -1 : (pa->pos > pb->pos);
}

/* Canonical order of sort subjects, ties by the element: the pre-order
 * SortBy[coll, f, p] merges from. Stable by position last. */
static int subject_pair_cmp(const void* a, const void* b) {
    const SortByPair* pa = (const SortByPair*)a;
    const SortByPair* pb = (const SortByPair*)b;
    Expr* ka = sb_key(pa);                             /* key = the subject here */
    Expr* kb = sb_key(pb);
    int c = expr_compare(ka, kb);
    expr_free(ka); expr_free(kb);
    if (c) return c;
    Expr* x = sb_payload(pa);
    Expr* y = sb_payload(pb);
    c = expr_compare(x, y);
    expr_free(x); expr_free(y);
    if (c) return c;
    return (pa->pos < pb->pos) ? -1 : (pa->pos > pb->pos);
}

/* SortBy[coll, f, p] (swap = false) and ReverseSortBy[coll, f, p] (swap = true).
 *
 * Mathematica first puts the elements in canonical order of their subjects
 * (values, for an association), then merge-sorts them by p applied to the
 * f-values (p[b, a] for ReverseSortBy) -- see p_merge_sort. Reproduces e.g.
 * SortBy[<|a -> {1, z}, b -> {1, y}|>, First, Greater] = <|a -> .., b -> ..|>. */
static Expr* sort_by_with_p(const Expr* coll, Expr* f, Expr* p, bool swap) {
    LLSeq q;
    llq_open(coll, &q);
    size_t n = q.n;
    bool assoc = is_association(coll);
    SortByPair* pre = malloc(sizeof(SortByPair) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) { pre[i].pos = i; pre[i].key = NULL; pre[i].multi = false; }
    sb_sort(pre, n, &q, assoc, subject_pair_cmp);

    Expr** fv = malloc(sizeof(Expr*) * (n ? n : 1));     /* owned f-values: keys */
    for (size_t i = 0; i < n; i++) {
        Expr* ca[1] = { expr_copy(sort_subject(llq_peek(&q, pre[i].pos), assoc)) };
        Expr* call = expr_new_function(expr_copy(f), ca, 1);
        fv[i] = eval_callback(call);
        expr_free(call);
    }
    SortSubj subj = { fv, NULL, false };
    size_t* perm = p_sort_perm(&subj, n, p, swap, false);

    size_t* idx = malloc(sizeof(size_t) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) idx[i] = pre[perm[i]].pos;
    Expr* result = llq_emit(&q, idx, n);
    for (size_t i = 0; i < n; i++) expr_free(fv[i]);
    free(idx); free(perm); free(fv); free(pre);
    llq_close(&q);
    return result;
}

/* SortBy[list, f]  — sort list elements by canonical order of f[element].
 * SortBy[assoc, f] — sort association entries by f[value] (keys follow).
 * SortBy[f]        — operator form: SortBy[f][expr] == SortBy[expr, f].
 * The key f[...] is evaluated once per element. */
Expr* builtin_sort_by(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;

    if (argc == 1) {
        /* Operator form: SortBy[f] -> Function[SortBy[#, f]]. */
        Expr* slot_args[1] = { expr_new_integer(1) };
        Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot), slot_args, 1);
        Expr* inner_args[2] = { slot, expr_copy(res->data.function.args[0]) };
        Expr* inner = expr_new_function(expr_new_symbol(SYM_SortBy), inner_args, 2);
        Expr* func_args[1] = { inner };
        return expr_new_function(expr_new_symbol(SYM_Function), func_args, 1);
    }
    if (argc != 2 && argc != 3) return NULL;

    /* Without this a visible NDArray fell into the atom branch below and came
     * back UNSORTED. A visible NDArray is an atom here; see ndarray_visible_delist_retry. */
    { Expr* nd_ = ndarray_visible_delist_retry(res, 0, false); if (nd_) return nd_; }

    Expr* coll = res->data.function.args[0];
    Expr* f    = res->data.function.args[1];
    if ((coll->type != EXPR_FUNCTION && coll->type != EXPR_LINKEDLIST) || expr_is_number_atom(coll))
        return builtin_normal_error("SortBy", res, 1);

    /* SortBy[coll, f, p]: compare the f-values with the ordering function p. */
    if (argc == 3) return sort_by_with_p(coll, f, res->data.function.args[2], false);

    bool assoc = is_association(coll);
    LLSeq q;
    llq_open(coll, &q);
    size_t n = q.n;
    if (n == 0) {
        Expr* r = llq_linked(&q) ? llq_emit(&q, NULL, 0) : expr_copy(coll);
        llq_close(&q);
        return r;
    }

    SortByPair* pairs = malloc(sizeof(SortByPair) * n);
    /* SortBy[list, {f1, f2, ...}] sorts by f1, breaking ties with f2, ... .
     * The per-element key becomes the tuple {f1[e], ...}; expr_compare orders
     * equal-length lists lexicographically, giving exactly that behaviour. */
    bool multi = (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                  f->data.function.head->data.symbol.name == SYM_List);

    for (size_t i = 0; i < n; i++) {
        /* For an association, sort by f applied to the value; else by f[elem]. */
        Expr* subject = expr_copy(sort_subject(llq_peek(&q, i), assoc));
        pairs[i].pos = i;
        pairs[i].multi = multi;
        if (multi) {
            size_t nc = f->data.function.arg_count;
            Expr** keyparts = malloc(sizeof(Expr*) * (nc ? nc : 1));
            for (size_t c = 0; c < nc; c++) {
                Expr* ca[1] = { expr_copy(subject) };
                Expr* call = expr_new_function(expr_copy(f->data.function.args[c]), ca, 1);
                keyparts[c] = eval_callback(call);
                expr_free(call);
            }
            pairs[i].key = expr_new_function(expr_new_symbol(SYM_List), keyparts, nc);
            free(keyparts);
        } else {
            Expr* call_args[1] = { expr_copy(subject) };
            Expr* call = expr_new_function(expr_copy(f), call_args, 1);
            pairs[i].key = eval_callback(call);
            expr_free(call);
        }
        expr_free(subject);
    }

    sb_sort(pairs, n, &q, assoc, sortby_pair_cmp);

    size_t* idx = malloc(sizeof(size_t) * n);
    for (size_t i = 0; i < n; i++) { idx[i] = pairs[i].pos; expr_free(pairs[i].key); }
    free(pairs);

    Expr* result = llq_emit(&q, idx, n);
    free(idx);
    llq_close(&q);
    return result;
}


/* ------------------- MaximalBy / MinimalBy ------------------- */

/* mode 0 = MaximalBy, mode 1 = MinimalBy.
 * MaximalBy[list, f]  -> the element(s) e maximising f[e] (all ties, in order).
 * MaximalBy[assoc, f] -> the entries whose value maximises f[value] (an assoc).
 * MaximalBy[f]        -> operator form. */
static Expr* take_extreme(Expr* coll, Expr* f, int64_t nreq, bool largest);

/* A count spec n or UpTo[n] (n a non-negative machine integer) -> *out.
 * UpTo[n] takes at most n, which take_extreme already does for any n. */
static bool take_count_spec(const Expr* e, int64_t* out) {
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_UpTo && e->data.function.arg_count == 1)
        e = e->data.function.args[0];
    if (e->type != EXPR_INTEGER || e->data.integer < 0) return false;
    *out = e->data.integer;
    return true;
}

static Expr* maximal_minimal_by(Expr* res, int mode) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;

    if (argc == 1) {
        const char* head = (mode == 0) ? SYM_MaximalBy : SYM_MinimalBy;
        Expr* slot_args[1] = { expr_new_integer(1) };
        Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot), slot_args, 1);
        Expr* inner_args[2] = { slot, expr_copy(res->data.function.args[0]) };
        Expr* inner = expr_new_function(expr_new_symbol(head), inner_args, 2);
        Expr* func_args[1] = { inner };
        return expr_new_function(expr_new_symbol(SYM_Function), func_args, 1);
    }
    /* MaximalBy[list, f, n] / MinimalBy[list, f, n] (n or UpTo[n]): the n
     * elements with the largest (smallest) f-values, best first, ties by
     * position -- exactly TakeLargestBy / TakeSmallestBy (audit MaximalBy#1,
     * MinimalBy#1). */
    if (argc == 3) {
        { Expr* nd_ = ndarray_visible_delist_retry(res, 0, false); if (nd_) return nd_; }
        int64_t nreq;
        if (!take_count_spec(res->data.function.args[2], &nreq)) return NULL;
        return take_extreme(res->data.function.args[0], res->data.function.args[1],
                            nreq, mode == 0);
    }
    if (argc != 2) return NULL;
    /* A visible NDArray is an atom here; see ndarray_visible_delist_retry. */
    { Expr* nd_ = ndarray_visible_delist_retry(res, 0, false); if (nd_) return nd_; }

    Expr* coll = res->data.function.args[0];
    Expr* f    = res->data.function.args[1];
    LLSeq q;
    if (!llq_open(coll, &q)) return NULL;

    bool assoc = is_association(coll);
    size_t n = q.n;
    if (n == 0) {                           /* empty in, empty out */
        Expr* r = llq_linked(&q) ? llq_emit(&q, NULL, 0) : expr_copy(coll);
        llq_close(&q);
        return r;
    }

    Expr** keys = malloc(sizeof(Expr*) * n);   /* f-value per element (owned) */
    for (size_t i = 0; i < n; i++) {
        Expr* elem = llq_peek(&q, i);
        Expr* subject = elem;
        if (assoc && elem->type == EXPR_FUNCTION && elem->data.function.arg_count == 2)
            subject = elem->data.function.args[1];
        Expr* call_args[1] = { expr_copy(subject) };
        Expr* call = expr_new_function(expr_copy(f), call_args, 1);
        keys[i] = eval_callback(call);
        expr_free(call);
    }

    /* f-values rank in NUMERIC order (numeric_order.h), as TakeLargestBy's
     * do: canonical order put every explicit number before Pi, so
     * MaximalBy[{Pi, 4}, Identity] was {Pi} (audit MaximalBy#2). */
    NumOrdKey* nk = malloc(sizeof(NumOrdKey) * n);
    for (size_t i = 0; i < n; i++) numord_key(keys[i], &nk[i]);
    size_t best = 0;
    for (size_t i = 1; i < n; i++) {
        int c = numord_cmp(keys[i], &nk[i], keys[best], &nk[best]);
        if ((mode == 0 && c > 0) || (mode == 1 && c < 0)) best = i;
    }

    size_t* out = malloc(sizeof(size_t) * n);
    size_t nout = 0;
    for (size_t i = 0; i < n; i++)
        if (i == best || numord_cmp(keys[i], &nk[i], keys[best], &nk[best]) == 0)
            out[nout++] = i;

    for (size_t i = 0; i < n; i++) expr_free(keys[i]);
    free(keys);
    free(nk);

    Expr* result = llq_emit(&q, out, nout);
    free(out);
    llq_close(&q);
    return result;
}

Expr* builtin_maximal_by(Expr* res) { return maximal_minimal_by(res, 0); }
Expr* builtin_minimal_by(Expr* res) { return maximal_minimal_by(res, 1); }

/* ------------------- ReverseSort / ReverseSortBy ------------------- */

/* Reverse the top-level elements of a freshly-built (owned) expression, in
 * place. Handles both representations of a list.
 *
 * The NDArray arm is not an optimisation, it is the correctness fix: an NDArray
 * is EXPR_NDARRAY, not EXPR_FUNCTION, so the early return silently did nothing
 * and ReverseSort[NDArray[{3.,1.,4.,1.,5.}]] answered {1.,1.,3.,4.,5.} --
 * builtin_sort's ascending result, unreversed and indistinguishable from Sort.
 * A live wrong answer on the visible NDArray surface, and it would have become
 * one on ordinary lists the moment ReverseSort was marked packed-aware.
 * ReverseSortBy shares this helper and had the same bug. */
static Expr* reverse_top_level(Expr* e) {
    if (!e) return e;

    if (is_ndarray(e)) {
        int rank = e->data.ndarray.rank;
        const int64_t* dims = e->data.ndarray.dims;
        size_t blocks = (size_t)dims[0];
        if (blocks < 2) return e;
        size_t rowelts = 1;
        for (int i = 1; i < rank; i++) rowelts *= (size_t)dims[i];
        size_t rowbytes = rowelts * ndt_elem_size(e->data.ndarray.dtype);
        char* data = (char*)e->data.ndarray.data;
        char* tmp = malloc(rowbytes);
        if (!tmp) return e;                 /* cannot reverse: leave as built */
        for (size_t i = 0; i < blocks / 2; i++) {
            char* lo = data + i * rowbytes;
            char* hi = data + (blocks - 1 - i) * rowbytes;
            memcpy(tmp, lo, rowbytes);
            memcpy(lo, hi, rowbytes);
            memcpy(hi, tmp, rowbytes);
        }
        free(tmp);
        return e;
    }

    if (e->type == EXPR_LINKEDLIST) {        /* a fresh list: its reverse */
        LinkedList* rv = ll_new();
        ll_append_range_rev(rv, e->data.llist, 0, ll_length(e->data.llist));
        expr_free(e);
        return expr_new_linkedlist(rv);
    }
    if (e->type != EXPR_FUNCTION) return e;
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    for (size_t i = 0; i < n / 2; i++) { Expr* t = a[i]; a[i] = a[n - 1 - i]; a[n - 1 - i] = t; }
    return e;
}

/* Re-head an owned call node's arguments onto `head` for delegation.
 *
 * builtin_reverse_sort used to hand its own `res` -- head ReverseSort -- straight
 * to builtin_sort. That is fine while the ascending routine only looks at the
 * arguments, and WRONG the moment it degrades: ndarray_delist_and_reeval rebuilds
 * the call from `res`'s head, so a rank-2 NDArray made it evaluate
 * ReverseSort[plainList], which is already descending, and the outer
 * reverse_top_level then flipped it back to ascending.
 *
 * Delegating under the correct head removes the whole class: whatever the
 * ascending routine does internally, including re-evaluating itself, it does as
 * Sort. Caller owns the returned node. */
static Expr* sort_call_as(const Expr* res, const char* head) {
    size_t n = res->data.function.arg_count;
    Expr** args = (n > 0) ? malloc(sizeof(Expr*) * n) : NULL;
    for (size_t i = 0; i < n; i++) args[i] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(expr_new_symbol(head), args, n);
    free(args);
    return call;
}

/* ReverseSort[list] / ReverseSort[assoc] — descending order (by value for an
 * association), i.e. Reverse of Sort. */
Expr* builtin_reverse_sort(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* ReverseSort[assoc]: descending by value with equal values kept in input
     * order -- not Reverse[Sort[assoc]], which would flip the ties (Mathematica
     * 15: ReverseSort[<|a -> 2, b -> 2, c -> 1|>] is <|a -> 2, b -> 2, c -> 1|>).
     * With an ordering function it is Reverse[Sort[assoc, p]], below. */
    if (res->data.function.arg_count == 1 && is_association(res->data.function.args[0]))
        return sort_collection_p(res->data.function.args[0], NULL, false, true);
    if (res->data.function.arg_count == 1 && res->data.function.args[0]->type == EXPR_LINKEDLIST) {
        Expr* fast = sort_ll_machine(res->data.function.args[0]->data.llist, true);
        if (fast) return fast;
    }
    /* An atom is ReverseSort::normal, naming the ReverseSort call (audit
     * ReverseSort#1: the delegated Sort reported Sort::normal for Sort[x]). */
    if (res->data.function.arg_count >= 1) {
        Expr* l = res->data.function.args[0];
        if (expr_is_plain_atom(l))
            return builtin_normal_error("ReverseSort", res, 1);
    }
    Expr* call = sort_call_as(res, "Sort");
    Expr* asc = builtin_sort(call);   /* borrows call, returns a new expr */
    expr_free(call);
    return reverse_top_level(asc);
}

/* ReverseSortBy[coll, f] — descending by f (of each value for an association). */
Expr* builtin_reverse_sort_by(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    /* ReverseSortBy[coll, f, p] is SortBy[coll, f, p[#2, #1] &] (Mathematica
     * 15), which differs from Reverse[SortBy[coll, f, p]] on ties. */
    if (res->data.function.arg_count == 3) {
        Expr* coll = res->data.function.args[0];
        if (coll->type == EXPR_LINKEDLIST)
            return sort_by_with_p(coll, res->data.function.args[1], res->data.function.args[2], true);
        if (coll->type != EXPR_FUNCTION || is_ndarray(coll)) return NULL;
        if (coll->data.function.arg_count == 0) return expr_copy(coll);
        return sort_by_with_p(coll, res->data.function.args[1], res->data.function.args[2], true);
    }
    if (res->data.function.arg_count != 2) return NULL;
    {
        /* ReverseSortBy::normal for an atom (audit ReverseSortBy#2). */
        Expr* l = res->data.function.args[0];
        if (expr_is_plain_atom(l))
            return builtin_normal_error("ReverseSortBy", res, 1);
    }
    Expr* call = sort_call_as(res, "SortBy");
    Expr* asc = builtin_sort_by(call);
    expr_free(call);
    return reverse_top_level(asc);
}

/* ------------------- TakeLargest / TakeSmallest (+By) ------------------- */

/* Take the `nreq` extreme elements of `coll` ranked by a key.
 *   largest = true  -> the largest, returned in descending order
 *   largest = false -> the smallest, returned in ascending order
 * The key is `f[subject]` when f != NULL, else `subject` itself, where
 * `subject` is each list element, or each value for an association. For an
 * association the result is an association of the corresponding entries. */
/* Rank two TakeLargest/TakeSmallest keys in NUMERIC order (numeric_order.h):
 * real numbers by value -- Pi below 4, E below 3, -Infinity below every real,
 * which canonical order (every explicit number before Pi, E and -Infinity) got
 * wrong -- and anything else after them, canonically. Equal values (3 and 3.)
 * tie, so that a tie is settled by position, as for any other tie. The
 * numeric keys are computed once per element (g_take_nk, indexed by pos). */
static const NumOrdKey* g_take_nk = NULL;

static int take_key_cmp(const SortByPair* pa, const SortByPair* pb) {
    const NumOrdKey* ka = &g_take_nk[pa->pos];
    const NumOrdKey* kb = &g_take_nk[pb->pos];
    if (ka->exact && kb->exact) return (ka->v > kb->v) - (ka->v < kb->v);
    Expr* ea = sb_key(pa);
    Expr* eb = sb_key(pb);
    int c = numord_cmp(ea, ka, eb, kb);
    expr_free(ea); expr_free(eb);
    return c;
}

/* Ties are STABLE: the element that comes first in the collection wins it and
 * is listed first. Each comparator is a total order (position last), so the
 * result does not depend on qsort, which is not stable. */
static int take_smallest_cmp(const void* a, const void* b) {
    const SortByPair* pa = (const SortByPair*)a;
    const SortByPair* pb = (const SortByPair*)b;
    int c = take_key_cmp(pa, pb);
    if (c) return c;
    return (pa->pos < pb->pos) ? -1 : (pa->pos > pb->pos);
}

static int take_largest_cmp(const void* a, const void* b) {
    const SortByPair* pa = (const SortByPair*)a;
    const SortByPair* pb = (const SortByPair*)b;
    int c = take_key_cmp(pb, pa);                 /* descending */
    if (c) return c;
    return (pa->pos < pb->pos) ? -1 : (pa->pos > pb->pos);
}

static Expr* take_extreme(Expr* coll, Expr* f, int64_t nreq, bool largest) {
    LLSeq q;
    if (nreq < 0 || !llq_open(coll, &q)) return NULL;
    bool assoc = is_association(coll);
    size_t n = q.n;

    /* The key is f[subject] (computed once), or the subject itself, read on
     * demand; the subject is each element, or each value of an association. */
    SortByPair* pairs = malloc(sizeof(SortByPair) * (n ? n : 1));
    NumOrdKey* nk = malloc(sizeof(NumOrdKey) * (n ? n : 1));
    if (!pairs || !nk) { free(pairs); free(nk); llq_close(&q); return NULL; }
    /* Missing[...] and Indeterminate keys are excluded, as the reference's
     * default ExcludedForms does: TakeLargest[{1, Missing[], 5}, 2] is
     * {5, 1} (audit TakeLargest#4).  pairs[] is compacted; nk[] stays
     * indexed by position. */
    size_t m = 0;
    for (size_t i = 0; i < n; i++) {
        SortByPair* pr = &pairs[m];
        pr->pos = i;
        pr->multi = false;
        pr->key = NULL;
        const Expr* kx;
        Expr* subj = NULL;
        if (f) {
            Expr* call_args[1] = { expr_copy(sort_subject(llq_peek(&q, i), assoc)) };
            Expr* call = expr_new_function(expr_copy(f), call_args, 1);
            pr->key = eval_callback(call);
            expr_free(call);
            kx = pr->key;
        } else {
            subj = expr_copy(sort_subject(llq_peek(&q, i), assoc));
            kx = subj;
        }
        bool excluded =
            (kx->type == EXPR_SYMBOL && kx->data.symbol.name == SYM_Indeterminate) ||
            (kx->type == EXPR_FUNCTION && kx->data.function.head->type == EXPR_SYMBOL &&
             kx->data.function.head->data.symbol.name == SYM_Missing);
        if (excluded) {
            if (pr->key) { expr_free(pr->key); pr->key = NULL; }
        } else {
            numord_key((Expr*)kx, &nk[i]);
            m++;
        }
        if (subj) expr_free(subj);
    }
    n = m;

    /* Best first: descending for largest, ascending for smallest. */
    const NumOrdKey* saved_nk = g_take_nk;
    g_take_nk = nk;
    sb_sort(pairs, n, &q, assoc, largest ? take_largest_cmp : take_smallest_cmp);
    g_take_nk = saved_nk;
    free(nk);

    size_t k = ((int64_t)n < nreq) ? n : (size_t)nreq;
    size_t* idx = malloc(sizeof(size_t) * (k ? k : 1));
    for (size_t j = 0; j < k; j++) idx[j] = pairs[j].pos;
    for (size_t i = 0; i < n; i++) if (pairs[i].key) expr_free(pairs[i].key);
    free(pairs);

    Expr* result = llq_emit(&q, idx, k);
    free(idx);
    llq_close(&q);
    return result;
}

Expr* builtin_take_largest(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    /* O(n log k) through a bounded heap rather than the full O(n log n) sort
     * take_extreme does below -- and without one Expr per element to sort. */
    if (is_ndarray(res->data.function.args[0])) {
        Expr* nd = ndstruct_take_extreme(res, true);
        return nd ? nd : ndarray_delist_and_reeval(res);
    }
    int64_t nreq;
    if (!take_count_spec(res->data.function.args[1], &nreq)) return NULL;
    return take_extreme(res->data.function.args[0], NULL, nreq, true);
}

Expr* builtin_take_smallest(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    if (is_ndarray(res->data.function.args[0])) {   /* see builtin_take_largest */
        Expr* nd = ndstruct_take_extreme(res, false);
        return nd ? nd : ndarray_delist_and_reeval(res);
    }
    int64_t nreq;
    if (!take_count_spec(res->data.function.args[1], &nreq)) return NULL;
    return take_extreme(res->data.function.args[0], NULL, nreq, false);
}

Expr* builtin_take_largest_by(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    /* A visible NDArray is an atom here; see ndarray_visible_delist_retry. */
    { Expr* nd_ = ndarray_visible_delist_retry(res, 0, false); if (nd_) return nd_; }
    int64_t nreq;
    if (!take_count_spec(res->data.function.args[2], &nreq)) return NULL;
    return take_extreme(res->data.function.args[0], res->data.function.args[1], nreq, true);
}

Expr* builtin_take_smallest_by(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    /* A visible NDArray is an atom here; see ndarray_visible_delist_retry. */
    { Expr* nd_ = ndarray_visible_delist_retry(res, 0, false); if (nd_) return nd_; }
    int64_t nreq;
    if (!take_count_spec(res->data.function.args[2], &nreq)) return NULL;
    return take_extreme(res->data.function.args[0], res->data.function.args[1], nreq, false);
}

/* ------------------- RankedMin / RankedMax ------------------- */

/* Context + comparator for the index quickselect: NUMERIC order
 * (numeric_order.h) on keys computed once per element -- certified, so Pi and
 * 314159265358979/10^14 are not confused through their doubles -- with the
 * original index as the stable tiebreak, so the result is a strict total order
 * over distinct indices. cmp(i, i) == 0 so the Hoare partition treats an
 * element as equal to itself. */
typedef struct { LLSeq* q; const NumOrdKey* keys; } RankedCtx;

static int ranked_cmp(const RankedCtx* c, size_t i, size_t j) {
    if (i == j) return 0;
    const NumOrdKey* ki = &c->keys[i];
    const NumOrdKey* kj = &c->keys[j];
    int r;
    if (ki->exact && kj->exact) {
        r = (ki->v > kj->v) - (ki->v < kj->v);
    } else {
        Expr* a = expr_copy(llq_peek(c->q, i));
        Expr* b = expr_copy(llq_peek(c->q, j));
        r = numord_cmp(a, ki, b, kj);
        expr_free(a); expr_free(b);
    }
    if (r != 0) return r;
    return (i < j) ? -1 : 1;   /* stable: original position breaks value ties */
}

/* Quickselect the k-th (0-based) position of idx[0..m) under ranked_cmp, so that
 * idx[k] names the k-th smallest element. O(m) average; middle pivot as in
 * nd_select_kth (ndreduce.c). Only idx[k] is guaranteed settled on return. */
static void ranked_select_idx(size_t* idx, size_t m, size_t k, const RankedCtx* c) {
    size_t lo = 0, hi = m - 1;
    while (lo < hi) {
        size_t pivot = idx[lo + (hi - lo) / 2];
        size_t i = lo, j = hi;
        while (i <= j) {                                  /* Hoare partition */
            while (ranked_cmp(c, idx[i], pivot) < 0) i++;
            while (ranked_cmp(c, idx[j], pivot) > 0) j--;
            if (i <= j) {
                size_t t = idx[i]; idx[i] = idx[j]; idx[j] = t;
                i++;
                if (j == 0) break;                        /* size_t underflow guard */
                j--;
            }
        }
        if (k <= j) hi = j;
        else if (k >= i) lo = i;
        else break;                                       /* j < k < i: idx[k] settled */
    }
}

/* RankedMin[list, n] core (RankedMax delegates with is_max = true, which negates
 * n). Selects and returns the EXACT r-th ascending element, or NULL to leave the
 * call unevaluated (empty list, |n| out of range, or a non-real element -- a
 * definite result needs every element to be a real number). */
static Expr* ranked_select(LLSeq* q, int64_t n0, bool is_max) {
    size_t m = q->n;
    if (m == 0) return NULL;

    int64_t n = is_max ? -n0 : n0;
    int64_t r = (n > 0) ? n : ((int64_t)m + n + 1);       /* ascending rank, 1-based */
    if (r < 1 || r > (int64_t)m) return NULL;             /* |n| out of range */

    /* One key per element; it also validates that every element is a real
     * number (+/-Infinity included) -- otherwise there is no definite result. */
    NumOrdKey* keys = malloc(sizeof(NumOrdKey) * m);
    if (!keys) return NULL;
    for (size_t i = 0; i < m; i++) {
        Expr* el = expr_copy(llq_peek(q, i));
        numord_key(el, &keys[i]);
        expr_free(el);
        if (keys[i].cls != NUMORD_REAL) { free(keys); return NULL; }
    }

    size_t* idx = malloc(sizeof(size_t) * m);
    if (!idx) { free(keys); return NULL; }
    for (size_t i = 0; i < m; i++) idx[i] = i;

    RankedCtx ctx = { q, keys };
    ranked_select_idx(idx, m, (size_t)(r - 1), &ctx);
    Expr* out = expr_copy(llq_peek(q, idx[r - 1]));

    free(idx);
    free(keys);
    return out;
}

/* ranked_select over a List's arguments or a LinkedList's elements. */
static Expr* ranked_select_coll(Expr* list, int64_t n, bool is_max) {
    if (!is_listq(list) && list->type != EXPR_LINKEDLIST) return NULL;
    if (list->type == EXPR_LINKEDLIST) {
        /* A typed list: the packed order statistic on its gathered slots
         * (ndred_ranked: an exact int64 sort, or nd_select_kth). */
        const LinkedList* ll = list->data.llist;
        LLKind k = ll_kind(ll);
        int64_t m = ll_length(ll);
        int64_t nn = is_max ? -n : n;
        int64_t r = (nn > 0) ? nn : (m + nn + 1);
        if (m > 0 && (k == LL_I64 || k == LL_REAL)) {
            if (r < 1 || r > m) return NULL;
            void* buf = malloc(sizeof(double) * (size_t)m);
            if (!buf) return NULL;
            ll_gather(ll, 0, m, buf);
            Expr* out;
            if (k == LL_I64) {
                nd_sort_i64_asc((int64_t*)buf, (size_t)m);
                out = expr_new_integer(((int64_t*)buf)[r - 1]);
            } else {
                out = expr_new_real(nd_select_kth((double*)buf, (size_t)m, (size_t)(r - 1)));
            }
            free(buf);
            return out;
        }
    }
    LLSeq q;
    llq_open(list, &q);
    Expr* out = ranked_select(&q, n, is_max);
    llq_close(&q);
    return out;
}

/* RankedMin[list, n] -- the n-th smallest element (n<0: the n-th largest).
 * RankedMin[list, 1] == Min[list], RankedMin[list, -1] == Max[list]. Yields a
 * definite result iff every element is a real number; +/-Infinity rank as
 * +/-inf. An NDArray argument takes the buffer fast path (ndreduce.c). Returns
 * NULL (unevaluated) for a non-integer / out-of-range n or a symbolic element. */
Expr* builtin_ranked_min(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2)
        return builtin_arg_error("RankedMin",
            res->type == EXPR_FUNCTION ? res->data.function.arg_count : 0, 2, 2);
    Expr* list  = res->data.function.args[0];
    Expr* nexpr = res->data.function.args[1];
    if (nexpr->type != EXPR_INTEGER || nexpr->data.integer == 0) return NULL;
    if (is_ndarray(list)) return ndred_ranked_min(res);
    return ranked_select_coll(list, nexpr->data.integer, false);
}

/* RankedMax[list, n] -- the n-th largest element (n<0: the n-th smallest);
 * RankedMax[list, n] == RankedMin[list, -n]. See builtin_ranked_min. */
Expr* builtin_ranked_max(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2)
        return builtin_arg_error("RankedMax",
            res->type == EXPR_FUNCTION ? res->data.function.arg_count : 0, 2, 2);
    Expr* list  = res->data.function.args[0];
    Expr* nexpr = res->data.function.args[1];
    if (nexpr->type != EXPR_INTEGER || nexpr->data.integer == 0) return NULL;
    if (is_ndarray(list)) return ndred_ranked_max(res);
    return ranked_select_coll(list, nexpr->data.integer, true);
}

Expr* builtin_orderedq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1 || res->data.function.arg_count > 2) {
        return NULL;
    }
    
    Expr* list = res->data.function.args[0];
    if (list->type != EXPR_FUNCTION) {
        return expr_new_symbol(SYM_True);
    }
    
    Expr* p = (res->data.function.arg_count == 2) ? res->data.function.args[1] : NULL;
    size_t count = list->data.function.arg_count;
    
    if (count <= 1) {
        return expr_new_symbol(SYM_True);
    }
    
    Expr* old_p = current_sort_p;
    current_sort_p = p;

    bool assoc = assoc_is_wellformed(list);
    bool ordered = true;
    for (size_t i = 0; i < count - 1; i++) {
        /* An association is ordered by its values, never its keys:
         * OrderedQ[<|a -> 2, b -> 1|>] is False (assoc_struct.h). */
        Expr* ea = struct_part(list, i, assoc);
        Expr* eb = struct_part(list, i + 1, assoc);
        
        int cmp = 0;
        if (current_sort_p == NULL) {
            cmp = expr_compare(ea, eb);
        } else {
            Expr* args[2] = { expr_copy(ea), expr_copy(eb) };
            Expr* call = expr_new_function(expr_copy(current_sort_p), args, 2);
            Expr* result = eval_callback(call);
            expr_free(call);
            
            cmp = -1; // Default to "in order" (ea <= eb)
            if (result->type == EXPR_INTEGER) {
                if (result->data.integer == 1) cmp = -1;
                else if (result->data.integer == 0) cmp = 0;
                else if (result->data.integer == -1) cmp = 1;
            } else if (result->type == EXPR_SYMBOL) {
                if (result->data.symbol.name == SYM_True) cmp = -1;
                else if (result->data.symbol.name == SYM_False) cmp = 1;
            }
            expr_free(result);
        }
        
        if (cmp > 0) {
            ordered = false;
            break;
        }
    }
    
    current_sort_p = old_p;
    
    return expr_new_symbol(ordered ? "True" : "False");
}

/* Order[e1, e2] -- the user-facing surface of the canonical comparator that
 * every sorting routine (Sort, SortBy, OrderedQ, ...) is built on. Returns 1 if
 * e1 is before e2 in canonical order, -1 if after, 0 if identical. Compares
 * structurally, not by numerical value: Order[6, Pi] is 1 (Integer before the
 * symbol Pi) whereas Order[6, N[Pi]] is -1 (two numeric atoms, by value).
 *
 * expr_compare returns negative when e1 sorts before e2; Order's convention is
 * +1 in that case, so the sign is inverted. */
Expr* builtin_order(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) {
        return builtin_arg_error("Order",
            res->type == EXPR_FUNCTION ? res->data.function.arg_count : 0, 2, 2);
    }
    int cmp = expr_compare(res->data.function.args[0],
                           res->data.function.args[1]);
    return expr_new_integer(cmp < 0 ? 1 : (cmp > 0 ? -1 : 0));
}

/* ------------------- Ordering ------------------- */

/* File-static context for the index comparator, saved/restored around each sort
 * so a custom ordering function that itself calls Ordering nests correctly. */
static const SortSubj* ordering_subjects = NULL;
static Expr*  ordering_p        = NULL;

/* qsort over 0-based indices: order by the subject each points at, ties broken by
 * the original index ascending. That tie-break is what turns libc's unstable
 * qsort into a STABLE argsort, so equal elements keep their input order --
 * Ordering[{2,2,1}] is {3,1,2}, and Ordering[list, 1] names the first minimum. */
static int ordering_index_compare(const void* a, const void* b) {
    int64_t ia = *(const int64_t*)a;
    int64_t ib = *(const int64_t*)b;
    Expr* sa = expr_copy(subj_at(ordering_subjects, (size_t)ia));
    Expr* sb = expr_copy(subj_at(ordering_subjects, (size_t)ib));
    int c = cmp_with_p(sa, sb, ordering_p);
    expr_free(sa); expr_free(sb);
    if (c != 0) return c;
    return (ia < ib) ? -1 : 1;
}

/* Ordering[list] -- the permutation of 1-based positions that sorts list, so that
 * list[[Ordering[list]]] === Sort[list]. Ordering[list, seq] == Take[Ordering[list],
 * seq] (seq an Integer n / -n, a {m,n[,s]} span, UpTo[k], or All). Ordering[list,
 * seq, p] orders by the function p as in Sort[list, p]. The result is always a
 * List of integers, regardless of list's head; for an Association the ordering is
 * of the VALUES. */
Expr* builtin_ordering(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3)
        return builtin_arg_error("Ordering", argc, 1, 3);

    Expr* list = res->data.function.args[0];

    /* Packed/visible NDArray fast path: argsort straight off the buffer. It
     * declines (rank >= 2, complex dtype, or a custom comparator) by
     * materialising and re-evaluating, which re-enters this builtin on a plain
     * List, so a NULL return can only mean "genuinely unevaluated". */
    if (is_ndarray(list)) {
        Expr* nd = ndstruct_ordering(res);
        if (nd) return nd;
    }

    LLSeq v;
    if (!llq_open(list, &v)) return NULL;  /* Ordering[atom]: leave unevaluated */
    bool linked = llq_linked(&v);

    Expr* seq = (argc >= 2) ? res->data.function.args[1] : NULL;
    Expr* p   = (argc == 3) ? res->data.function.args[2] : NULL;

    size_t n = v.n;
    bool assoc = is_association(list);

    /* What is compared, read on demand: each entry's VALUE for an
     * Association, otherwise the element itself. */
    SortSubj subj = { NULL, &v, assoc };
    const SortSubj* subjects = &subj;

    int64_t* idx = (linked && !p) ? ordering_ll_machine(list->data.llist) : NULL;
    if (idx) {
        /* a typed LinkedList: the packed Ordering's argsort, above */
    } else if ((idx = malloc(sizeof(int64_t) * (n ? n : 1))) && p) {
        /* A user ordering function: Mathematica's merge sort, so a strict p
         * places ties exactly as Sort[list, p] does (Ordering[{1, 1, 0, 1},
         * All, Greater] is {4, 2, 1, 3}). */
        size_t* perm = p_sort_perm(subjects, n, p, false, false);
        for (size_t i = 0; i < n; i++) idx[i] = (int64_t)perm[i];
        free(perm);
    } else {
        for (size_t i = 0; i < n; i++) idx[i] = (int64_t)i;
        const SortSubj* old_subjects = ordering_subjects;
        Expr*  old_p        = ordering_p;
        ordering_subjects = subjects;
        ordering_p = NULL;
        qsort(idx, n, sizeof(int64_t), ordering_index_compare);
        ordering_subjects = old_subjects;
        ordering_p = old_p;
    }

    /* Which ranks of the permutation to emit: all of it, or a Take-style slice. */
    int64_t* sel = NULL;      /* 1-based ranks into the permutation */
    size_t sel_count = n;
    if (seq != NULL) {
        if (!get_seq_spec_indices(seq, (int64_t)n, &sel, &sel_count)) {
            free(idx);
            llq_close(&v);
            return NULL;      /* malformed / out-of-range spec: leave unevaluated */
        }
    }

    if (linked) {             /* the positions, as a LinkedList of machine integers */
        LinkedList* ol = ll_new();
        for (size_t i = 0; i < sel_count; i++)
            ll_push_back_i64(ol, idx[(sel ? sel[i] : (int64_t)(i + 1)) - 1] + 1);
        free(sel);
        free(idx);
        llq_close(&v);
        return expr_new_linkedlist(ol);
    }

    Expr** out = (sel_count > 0) ? malloc(sizeof(Expr*) * sel_count) : NULL;
    for (size_t i = 0; i < sel_count; i++) {
        int64_t rank = sel ? sel[i] : (int64_t)(i + 1);   /* 1-based rank */
        out[i] = expr_new_integer(idx[rank - 1] + 1);      /* 1-based position */
    }

    free(sel);
    free(idx);
    llq_close(&v);

    Expr* result = expr_new_function(expr_new_symbol(SYM_List), out, sel_count);
    if (out) free(out);
    return pack_offer(result);   /* a list of positions packs; often used as Part indices next */
}
