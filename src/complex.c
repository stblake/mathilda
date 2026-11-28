#include "comparisons.h"   /* comparisons_real_constant_sign */
#include "complex.h"
#include "symtab.h"
#include "eval.h"
#include "arithmetic.h"
#include "interval.h"
#include "numeric.h"
#include "common.h"
#include "sym_names.h"
#include "flint_qqbar.h"
#include "flint_num_bridge.h"   /* flint_cert_parts_sign */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "infinity_rules.h"   /* DirectedInfinity */
#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* True iff `e` reduces to a real machine number under N[]. Used to gate
 * complex decomposition so the structural Re/Im split is only applied
 * when the resulting real and imaginary parts are concretely numeric
 * (Mathematica's behaviour: symbolic args like `Abs[1 + I x]` stay
 * unevaluated rather than guess the reality of x). */
static bool is_numeric_real(Expr* e) {
    if (!e) return false;
    int64_t n, d;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL) return true;
    if (is_rational(e, &n, &d)) return true;
    Expr* approx = numericalize(e, numeric_machine_spec());
    bool ok = false;
    if (approx) {
        if (approx->type == EXPR_INTEGER || approx->type == EXPR_REAL) ok = true;
        else if (is_rational(approx, &n, &d)) ok = true;
        expr_free(approx);
    }
    return ok;
}

/* True for a concrete real-number leaf: Integer, BigInt, Real, MPFR, or a
 * Rational whose components are integer-like (int64 OR bignum).  This is the
 * bignum-safe replacement for the recurring
 *   arg->type == EXPR_INTEGER || arg->type == EXPR_REAL || is_rational(arg,..)
 * idiom below, which silently declined on a BigInt like 10^30 and on any
 * Rational past int64 (e.g. Rational[1, 10^25]) — leaving Re/Im/Sign/Abs/Arg
 * unevaluated on perfectly ordinary exact numbers. */
static bool is_real_number_leaf(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return is_rational_like(e); /* Integer, BigInt, Rational[int-like, int-like] */
}

/* Structurally decompose an expression into real and imaginary parts.
 *
 * Returns true when at least one Complex[a, b] literal is found nested
 * inside Plus or Times factors. The returned re_out/im_out are freshly
 * evaluated expressions owned by the caller.
 *
 * Subexpressions that are not Complex literals (symbols, Sqrt[..], Sin[..],
 * arbitrary user functions, etc.) are assumed to be real-valued. This is
 * the same assumption Mathematica makes when ComplexExpand is not in play
 * and matches Mathilda's existing handling of `1 + I` (which already
 * folds into Complex[1, 1]); the gap was purely the Plus/Times of Complex
 * literals with non-numeric (symbolic) coefficients.
 *
 * Relies on the evaluator's existing folding so Times has at most one
 * Complex factor by the time we see it.
 */
static bool complex_decompose(Expr* e, Expr** re_out, Expr** im_out) {
    if (!e) return false;

    Expr *cre, *cim;
    if (is_complex(e, &cre, &cim)) {
        *re_out = expr_copy(cre);
        *im_out = expr_copy(cim);
        return true;
    }

    if (head_is(e, SYM_Plus)) {
        size_t n = e->data.function.arg_count;
        Expr** re_terms = malloc(sizeof(Expr*) * n);
        Expr** im_terms = malloc(sizeof(Expr*) * n);
        size_t nr = 0, ni = 0;
        bool any_complex = false;
        for (size_t k = 0; k < n; k++) {
            Expr* term = e->data.function.args[k];
            Expr *tre, *tim;
            if (complex_decompose(term, &tre, &tim)) {
                any_complex = true;
                re_terms[nr++] = tre;
                im_terms[ni++] = tim;
            } else {
                re_terms[nr++] = expr_copy(term);
            }
        }
        if (!any_complex) {
            for (size_t k = 0; k < nr; k++) expr_free(re_terms[k]);
            free(re_terms);
            free(im_terms);
            return false;
        }
        Expr* re_sum;
        if (nr == 1) { re_sum = re_terms[0]; }
        else { re_sum = expr_new_function(expr_new_symbol(SYM_Plus), re_terms, nr); }
        free(re_terms);
        Expr* im_sum;
        if (ni == 0) { im_sum = expr_new_integer(0); }
        else if (ni == 1) { im_sum = im_terms[0]; }
        else { im_sum = expr_new_function(expr_new_symbol(SYM_Plus), im_terms, ni); }
        free(im_terms);
        *re_out = eval_and_free(re_sum);
        *im_out = eval_and_free(im_sum);
        return true;
    }

    if (head_is(e, SYM_Times)) {
        /* Walk factors left-to-right, maintaining a running complex product
         * (acc_re + acc_im*I). A factor that itself decomposes into a
         * non-trivial complex form contributes via complex multiplication
         * (ac - bd) + (ad + bc)*I; otherwise we treat the factor as real
         * and scale both parts by it. */
        Expr* acc_re = expr_new_integer(1);
        Expr* acc_im = expr_new_integer(0);
        bool any_complex = false;
        for (size_t k = 0; k < e->data.function.arg_count; k++) {
            Expr* fac = e->data.function.args[k];
            Expr* fre = NULL;
            Expr* fim = NULL;
            if (complex_decompose(fac, &fre, &fim)) {
                any_complex = true;
                Expr* ac_args[2] = { expr_copy(acc_re), expr_copy(fre) };
                Expr* ac = expr_new_function(expr_new_symbol(SYM_Times), ac_args, 2);
                Expr* bd_args[2] = { expr_copy(acc_im), expr_copy(fim) };
                Expr* bd = expr_new_function(expr_new_symbol(SYM_Times), bd_args, 2);
                Expr* neg_bd_args[2] = { expr_new_integer(-1), bd };
                Expr* neg_bd = expr_new_function(expr_new_symbol(SYM_Times), neg_bd_args, 2);
                Expr* re_sum_args[2] = { ac, neg_bd };
                Expr* re_new = expr_new_function(expr_new_symbol(SYM_Plus), re_sum_args, 2);

                Expr* ad_args[2] = { expr_copy(acc_re), expr_copy(fim) };
                Expr* ad = expr_new_function(expr_new_symbol(SYM_Times), ad_args, 2);
                Expr* bc_args[2] = { expr_copy(acc_im), expr_copy(fre) };
                Expr* bc = expr_new_function(expr_new_symbol(SYM_Times), bc_args, 2);
                Expr* im_sum_args[2] = { ad, bc };
                Expr* im_new = expr_new_function(expr_new_symbol(SYM_Plus), im_sum_args, 2);

                expr_free(acc_re);
                expr_free(acc_im);
                expr_free(fre);
                expr_free(fim);
                acc_re = eval_and_free(re_new);
                acc_im = eval_and_free(im_new);
            } else {
                Expr* re_args[2] = { acc_re, expr_copy(fac) };
                Expr* re_new = expr_new_function(expr_new_symbol(SYM_Times), re_args, 2);
                Expr* im_args[2] = { acc_im, expr_copy(fac) };
                Expr* im_new = expr_new_function(expr_new_symbol(SYM_Times), im_args, 2);
                acc_re = eval_and_free(re_new);
                acc_im = eval_and_free(im_new);
            }
        }
        if (!any_complex) {
            expr_free(acc_re);
            expr_free(acc_im);
            return false;
        }
        *re_out = acc_re;
        *im_out = acc_im;
        return true;
    }

    return false;
}

void complex_init(void) {
    symtab_add_builtin("Re", builtin_re);
    symtab_add_builtin("Im", builtin_im);
    symtab_add_builtin("ReIm", builtin_reim);
    symtab_add_builtin("Abs", builtin_abs);
    symtab_add_builtin("Sign", builtin_sign);
    symtab_add_builtin("Conjugate", builtin_conjugate);
    symtab_add_builtin("Arg", builtin_arg);
    symtab_add_builtin("DirectedInfinity", builtin_directedinfinity);
    symtab_get_def("DirectedInfinity")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DirectedInfinity",
        "DirectedInfinity[z] represents an infinite quantity in the direction of "
        "the complex number z; it evaluates to the canonical Infinity, -Infinity "
        "or c Infinity with c = z/Abs[z], and DirectedInfinity[] (or [0]) to "
        "ComplexInfinity.");

    symtab_get_def("Re")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Im")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("ReIm")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Abs")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Sign")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Conjugate")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Arg")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);

    symtab_set_docstring("Sign",
        "Sign[x] gives -1, 0, or 1 for real numeric x according to its sign, "
        "and z/Abs[z] for a nonzero numeric complex z; exact constants such "
        "as Pi - 3 or I Pi use a certified sign test.");
    symtab_set_docstring("Re",
        "Re[z] gives the real part of numeric z; Re[Re[z]], Re[Im[z]], "
        "Re[Abs[z]], Re[Arg[z]] fold since those heads are real-valued.");
    symtab_set_docstring("Im",
        "Im[z] gives the imaginary part of numeric z, and 0 for real or "
        "real-valued (Re/Im/Abs/Arg) arguments.");
    symtab_set_docstring("Abs",
        "Abs[z] gives the absolute value (modulus) of numeric z, "
        "Sqrt[Re[z]^2 + Im[z]^2] for complex z; exact constants evaluate "
        "by a certified sign test (Abs[Pi - 4] = 4 - Pi).");
    symtab_set_docstring("Arg",
        "Arg[z] gives the argument (phase angle in (-Pi, Pi]) of numeric z; "
        "0 for nonnegative reals, Pi for negative reals.");
    symtab_set_docstring("Conjugate",
        "Conjugate[z] gives the complex conjugate Re[z] - I Im[z] of numeric z; "
        "real and real-valued (Re/Im/Abs/Arg) arguments are returned unchanged.");
    symtab_set_docstring("ReIm",
        "ReIm[z] gives {Re[z], Im[z]}, the real and imaginary parts of numeric z "
        "as a list; real-valued arguments give {z, 0}.");
}

/* ------------------------------------------------------------------------
 * Certified real/imaginary split of an EXACT numeric constant.
 *
 * Abs / Sign / Re / Im / ReIm / Arg of a closed-form constant such as
 * Sqrt[2], Pi - 4, E + I Pi or Sin[10] must evaluate (Abs[Pi - 4] -> 4 - Pi,
 * Sign[Pi - 3] -> 1, Re[E + I Pi] -> E), which needs the SIGN of the real and
 * imaginary parts.  Those signs come from flint_cert_parts_sign — a rigorous
 * acb ball evaluation — never from a rounded N[]: an expression that is
 * exactly zero without autosimplifying, e.g. (1 + Sqrt[2])^2 - 3 - 2 Sqrt[2],
 * gives a ball straddling 0 at every precision, and the head is left
 * unevaluated rather than guessing a sign.
 *
 * The whole argument is certified first; that call doubles as the cheap
 * prefilter (a purely structural walk rejects any free symbol / inexact leaf /
 * unsupported head before any arithmetic), so symbolic Abs[x] etc. pay only a
 * short pointer walk.  When the argument is certified real (imaginary part
 * exactly zero) re = arg, im = 0.  Otherwise the symbolic parts come from
 * complex_decompose, and each part is itself certified real with a known sign
 * — which also proves the decomposition (whose non-Complex factors it assumes
 * real) correct.  On success *re_out / *im_out are owned by the caller and
 * *rs / *is are certified signs in {-1, 0, 1}.
 * ------------------------------------------------------------------------ */
static bool certified_real_sign(Expr* e, int* s) {
    if (is_rational_like(e)) { *s = expr_numeric_sign(e); return true; }
    int r, i;
    if (!flint_cert_parts_sign(e, &r, &i)) return false;
    if (i != 0 || r == 2) return false;
    *s = r;
    return true;
}

/* True iff e = Sum c_i Log[a_i] (+ a rational c_0 == 0 is not allowed) with
 * rational c_i and positive real algebraic a_i is EXACTLY zero: then
 * Product a_i^c_i == 1 as algebraic numbers (qqbar), and since the real
 * logarithm is injective on (0, oo) the sum of real logs is 0.  This is the
 * zero the ball certifier cannot see: the real part of Log[-1/2] + Log[2]
 * after ComplexExpand is Log[2] - Log[4]/2, a ball around 0 at any precision,
 * so Re[Log[-1/2] + Log[2]] stayed unevaluated. */
static bool log_combination_is_zero(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    size_t nt = head_is((Expr*)e, SYM_Plus) ? e->data.function.arg_count : 1;
    Expr* const* t = head_is((Expr*)e, SYM_Plus) ? e->data.function.args : (Expr* const*)&e;
    Expr** fac = malloc(sizeof(Expr*) * (nt ? nt : 1));
    size_t nf = 0;
    bool ok = nt > 0;
    for (size_t i = 0; i < nt && ok; i++) {
        const Expr* ti = t[i];
        Expr* c = NULL;
        const Expr* lg = ti;
        if (head_is((Expr*)ti, SYM_Times) && ti->data.function.arg_count == 2 &&
            is_rational_like(ti->data.function.args[0])) {
            c = ti->data.function.args[0];
            lg = ti->data.function.args[1];
        }
        if (!head_is((Expr*)lg, SYM_Log) || lg->data.function.arg_count != 1) { ok = false; break; }
        const Expr* a = lg->data.function.args[0];
        int r, im;
        if (!flint_qqbar_is_constant_algebraic(a) ||
            !flint_cert_parts_sign(a, &r, &im) || im != 0 || r != 1) { ok = false; break; }
        fac[nf++] = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_copy((Expr*)a), c ? expr_copy(c) : expr_new_integer(1) }, 2);
    }
    bool zero = false;
    if (ok) {
        Expr* W = expr_new_function(expr_new_symbol(SYM_Times), fac, nf);
        nf = 0;
        Expr* Wc = flint_qqbar_canonical(W, QQBAR_METHOD_AUTOMATIC);
        expr_free(W);
        zero = Wc && Wc->type == EXPR_INTEGER && Wc->data.integer == 1;
        if (Wc) expr_free(Wc);
    }
    for (size_t i = 0; i < nf; i++) expr_free(fac[i]);
    free(fac);
    return zero;
}

/* certified_real_sign, and when that fails an exact-zero certificate; on a
 * proven zero *e is replaced by the literal 0 (owned; the old value freed). */
static bool certified_real_sign_or_zero(Expr** e, int* s) {
    if (certified_real_sign(*e, s)) return true;
    if (log_combination_is_zero(*e)) {
        expr_free(*e);
        *e = expr_new_integer(0);
        *s = 0;
        return true;
    }
    return false;
}

static bool exact_constant_parts(Expr* arg, Expr** re_out, Expr** im_out,
                                 int* rs, int* is) {
    if (!arg || (arg->type != EXPR_FUNCTION && arg->type != EXPR_SYMBOL)) return false;
    int r, i;
    if (!flint_cert_parts_sign(arg, &r, &i)) return false;
    if (i == 0) {                                  /* certified real */
        if (r == 2) return false;                  /* sign undecided: decline */
        *re_out = expr_copy(arg);
        *im_out = expr_new_integer(0);
        *rs = r; *is = 0;
        return true;
    }
    Expr *re = NULL, *im = NULL;
    if (!complex_decompose(arg, &re, &im)) {
        /* No Complex literal to split on: a root of unity (-1)^(1/3), an
         * exponential E^(1 + I), a reciprocal 1/(1 + I Sqrt[3]).  The
         * argument is a free-of-symbols constant, so ComplexExpand's
         * "variables are real" premise is vacuous and its a + b I form is
         * exact; the signs of both parts are then certified below, which
         * also checks the expansion.  Guarded: ComplexExpand may itself ask
         * Re / Im of a subterm. */
        static int in_expand = 0;
        if (in_expand) return false;
        in_expand = 1;
        Expr* ce = eval_and_free(expr_new_function(expr_new_symbol(SYM_ComplexExpand),
                                                   (Expr*[]){ expr_copy(arg) }, 1));
        bool ok = !head_is(ce, SYM_ComplexExpand) && !expr_eq(ce, arg) &&
                  complex_decompose(ce, &re, &im);
        in_expand = 0;
        expr_free(ce);
        if (!ok) return false;
    }
    if (!certified_real_sign_or_zero(&re, rs) || !certified_real_sign_or_zero(&im, is)) {
        expr_free(re); expr_free(im);
        return false;
    }
    *re_out = re;
    *im_out = im;
    return true;
}

/* -x, evaluated, with the sign distributed over a sum (Pi - 4 -> 4 - Pi, as
 * Mathematica prints Abs[Pi - 4]); Mathilda's Times does not distribute a
 * numeric factor over Plus itself.  Consumes x.
 *
 * x is usually a refcount-shared copy of the caller's argument (an
 * exact_constant_parts real part is expr_copy(arg)), so its terms are taken
 * by reference, never moved out: stealing them in place emptied the shared
 * node, and after d = Pi - 22/7; Abs[d] the OwnValue of d read
 * Plus[Null, Null] (and Abs[d] == -d segfaulted). */
static Expr* cx_negate(Expr* x) {
    if (head_is(x, SYM_Plus)) {
        size_t n = x->data.function.arg_count;
        Expr** terms = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t k = 0; k < n; k++) {
            Expr* a[2] = { expr_new_integer(-1), expr_copy(x->data.function.args[k]) };
            terms[k] = expr_new_function(expr_new_symbol(SYM_Times), a, 2);
        }
        expr_free(x);
        Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, n);
        free(terms);
        return eval_and_free(sum);
    }
    Expr* a[2] = { expr_new_integer(-1), x };
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), a, 2));
}

static Expr* cx_list2(Expr* a, Expr* b) {
    Expr* v[2] = { a, b };
    return expr_new_function(expr_new_symbol(SYM_List), v, 2);
}

/* +/- Pi/2 */
static Expr* cx_half_pi(int sgn) {
    Expr* a[2] = { make_rational(sgn, 2), expr_new_symbol(SYM_Pi) };
    return expr_new_function(expr_new_symbol(SYM_Times), a, 2);
}

/* Shared tail of Re / Im / ReIm / Abs / Sign / Arg for an exact numeric
 * constant the literal paths declined on.  `which` selects the head. */
typedef enum { CX_RE, CX_IM, CX_REIM, CX_ABS, CX_SIGN, CX_ARG } CxHead;

static Expr* exact_constant_head(Expr* arg, CxHead which) {
    Expr *re, *im;
    int rs, is;
    if (!exact_constant_parts(arg, &re, &im, &rs, &is)) return NULL;
    switch (which) {
        case CX_RE:   expr_free(im); return re;
        case CX_IM:   expr_free(re); return im;
        case CX_REIM: return cx_list2(re, im);
        case CX_ABS:
            if (is == 0) {
                expr_free(im);
                if (rs >= 0) return re;
                return cx_negate(re);
            }
            if (rs == 0) {
                expr_free(re);
                return is > 0 ? im : cx_negate(im);
            } else {
                Expr* p1[2] = { re, expr_new_integer(2) };
                Expr* p2[2] = { im, expr_new_integer(2) };
                Expr* sum[2] = { expr_new_function(expr_new_symbol(SYM_Power), p1, 2),
                                 expr_new_function(expr_new_symbol(SYM_Power), p2, 2) };
                Expr* sq[1] = { expr_new_function(expr_new_symbol(SYM_Plus), sum, 2) };
                return eval_and_free(expr_new_function(expr_new_symbol(SYM_Sqrt), sq, 1));
            }
        case CX_SIGN:
            expr_free(re); expr_free(im);
            if (is == 0) return expr_new_integer(rs);
            if (rs == 0) return make_complex(expr_new_integer(0), expr_new_integer(is));
            {
                /* z / Abs[z]; Abs takes the certified path above. */
                Expr* ab[1] = { expr_copy(arg) };
                Expr* absz = eval_and_free(expr_new_function(expr_new_symbol(SYM_Abs), ab, 1));
                Expr* inv[2] = { absz, expr_new_integer(-1) };
                Expr* t[2] = { expr_copy(arg),
                               expr_new_function(expr_new_symbol(SYM_Power), inv, 2) };
                return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), t, 2));
            }
        case CX_ARG:
            if (is == 0) {
                expr_free(re); expr_free(im);
                return rs < 0 ? expr_new_symbol(SYM_Pi) : expr_new_integer(0);
            }
            if (rs == 0) {
                expr_free(re); expr_free(im);
                return cx_half_pi(is);
            }
            {
                /* Arg = ArcTan[im/re] + (re < 0 ? sgn(im) Pi : 0).  Built
                 * explicitly (not ArcTan[re, im]) so the quadrant shift comes
                 * from the certified signs. */
                Expr* inv[2] = { re, expr_new_integer(-1) };
                Expr* q[2] = { im, expr_new_function(expr_new_symbol(SYM_Power), inv, 2) };
                Expr* at[1] = { expr_new_function(expr_new_symbol(SYM_Times), q, 2) };
                Expr* atan = expr_new_function(expr_new_symbol(SYM_ArcTan), at, 1);
                if (rs > 0) return eval_and_free(atan);
                Expr* shift[2] = { expr_new_integer(is), expr_new_symbol(SYM_Pi) };
                Expr* pl[2] = { atan, expr_new_function(expr_new_symbol(SYM_Times), shift, 2) };
                return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), pl, 2));
            }
    }
    expr_free(re); expr_free(im);
    return NULL;
}

/* True when `e` is `f[x]` for one of the real-valued-by-construction heads
 * Re, Im, Abs, Arg. Used by Re/Im to fold Re[Re[z]] -> Re[z], Im[Abs[z]] -> 0,
 * etc. Mirrors the same set Conjugate treats as fixed points. */
static bool is_real_valued_head_call(Expr* e) {
    return (head_is(e, SYM_Re) || head_is(e, SYM_Im) ||
            head_is(e, SYM_Abs) || head_is(e, SYM_Arg)) &&
           e->data.function.arg_count == 1;
}

/* A real AlgebraicNumber / Root object: Re returns it unchanged, Im returns 0.
 * A non-real one stays wrapped (matching WL: Re/Im do not auto-reduce there). */
static int is_real_algebraic_object(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION ||
        e->data.function.head->type != EXPR_SYMBOL)
        return 0;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_AlgebraicNumber && h != SYM_Root) return 0;
    return flint_qqbar_is_real(e) == 1;
}

static Expr* cx_reim_split(const Expr* arg, bool want_im);
static Expr* cx_eval1(const char* h, const Expr* a);

Expr* builtin_re(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    /* Re[f[z]] -> f[z] when f is real-valued by construction (Re, Im, Abs, Arg). */
    if (is_real_valued_head_call(arg)) {
        res->data.function.args[0] = NULL;
        return arg;
    }
    if (is_real_algebraic_object(arg)) {
        res->data.function.args[0] = NULL;   /* Re[real AlgebraicNumber/Root] -> itself */
        return arg;
    }
    Expr *re, *im;
    if (is_complex(arg, &re, &im)) {
        return expr_copy(re);
    }
    {
        Expr* split = cx_reim_split(arg, false);
        if (split) return split;
    }
    if (is_real_number_leaf(arg)) {
        return expr_copy(arg);
    }
    if (complex_decompose(arg, &re, &im)) {
        if (is_numeric_real(re) && is_numeric_real(im)) {
            expr_free(im);
            return re;
        }
        expr_free(re);
        expr_free(im);
    }
    return exact_constant_head(arg, CX_RE);
}

Expr* builtin_im(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    /* Im[f[z]] -> 0 when f is real-valued by construction (Re, Im, Abs, Arg). */
    if (is_real_valued_head_call(arg)) {
        return expr_new_integer(0);
    }
    if (is_real_algebraic_object(arg)) {
        return expr_new_integer(0);          /* Im[real AlgebraicNumber/Root] -> 0 */
    }
    Expr *re, *im;
    if (is_complex(arg, &re, &im)) {
        return expr_copy(im);
    }
    {
        Expr* split = cx_reim_split(arg, true);
        if (split) return split;
    }
    if (is_real_number_leaf(arg)) {
        return expr_new_integer(0);
    }
    if (complex_decompose(arg, &re, &im)) {
        if (is_numeric_real(re) && is_numeric_real(im)) {
            expr_free(re);
            return im;
        }
        expr_free(re);
        expr_free(im);
    }
    return exact_constant_head(arg, CX_IM);
}

Expr* builtin_reim(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    /* ReIm[f[z]] -> {f[z], 0} when f is real-valued by construction. */
    if (is_real_valued_head_call(arg)) {
        Expr** results = malloc(sizeof(Expr*) * 2);
        res->data.function.args[0] = NULL;
        results[0] = arg;
        results[1] = expr_new_integer(0);
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, 2);
        free(results);
        return list;
    }
    Expr *re, *im;
    if (is_complex(arg, &re, &im)) {
        Expr** results = malloc(sizeof(Expr*) * 2);
        results[0] = expr_copy(re);
        results[1] = expr_copy(im);
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, 2);
        free(results); /* expr_new_function copies the pointers; we own the array */
        return list;
    }
    if (is_real_number_leaf(arg)) {
        Expr** results = malloc(sizeof(Expr*) * 2);
        results[0] = expr_copy(arg);
        results[1] = expr_new_integer(0);
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, 2);
        free(results);
        return list;
    }
    if (complex_decompose(arg, &re, &im)) {
        if (is_numeric_real(re) && is_numeric_real(im)) {
            Expr** results = malloc(sizeof(Expr*) * 2);
            results[0] = re;
            results[1] = im;
            Expr* list = expr_new_function(expr_new_symbol(SYM_List), results, 2);
            free(results);
            return list;
        }
        expr_free(re);
        expr_free(im);
    }
    {
        Expr* r = exact_constant_head(arg, CX_REIM);
        if (r) return r;
    }
    /* Anything else is {Re[z], Im[z]}, each head simplifying what it can
     * (ReIm[x] is {Re[x], Im[x]}). */
    return cx_list2(cx_eval1(SYM_Re, arg), cx_eval1(SYM_Im, arg));
}

/* A factor of a product that Abs / Conjugate may pull out as its own
 * f[c]: a finite numeric quantity (NumericQ: numbers, Pi, Sqrt[2], Log[2],
 * E^I, ...). The infinity symbols stay inside (NumericQ admits them here,
 * but they are not quantities the identity is about). */
static bool cx_pullable_factor(const Expr* f) {
    if (f->type == EXPR_SYMBOL
        && (f->data.symbol.name == SYM_Infinity || f->data.symbol.name == SYM_ComplexInfinity
            || f->data.symbol.name == SYM_Indeterminate))
        return false;
    if (head_is(f, SYM_DirectedInfinity)) return false;
    return expr_is_numeric_quantity(f);
}

/* ---- Abs, Conjugate, Re and Im of powers, products and sums -------------
 *
 * All four heads are evaluated through identities that hold for every
 * complex value of the symbols, so none of them needs an assumption.
 *
 * Powers.  On the principal branch z^w = Exp[w Log[z]] with
 * Log[z] = Log[|z|] + I Arg[z], so
 *     |z^w| = Exp[Re[w Log[z]]] = |z|^Re[w] Exp[-Im[w] Arg[z]].
 * The Arg term vanishes, and the rewrite is a simplification, in exactly
 * four cases:
 *   (A) w real:                  |z^w| = |z|^w          (Abs[x^2] = Abs[x]^2)
 *   (B) z > 0, so Arg[z] = 0:    |z^w| = z^Re[w]        (Abs[E^y] = E^Re[y])
 *   (C) z numeric with |z| = 1:  |z^w| = Exp[-Arg[z] Im[w]]
 *                                                       (Abs[I^y] = E^(-Pi Im[y]/2))
 *   (D) w = I c, c real:         |z^w| = Exp[-c Im[Log[z]]]
 * For any other w = a + I c the result keeps an Arg (or Im[Log]) factor
 * and is longer than the input, so Abs[x^(1 + I)] and Abs[(-2)^y] stay.
 * Conjugate[z^w] = Exp[Conjugate[w] Conjugate[Log[z]]], and
 * Conjugate[Log[z]] = Log[Conjugate[z]] holds off the negative real axis
 * only, so the power rule is restricted to
 *   (E) w an integer:  Conjugate[z]^w   (z^n is a product, and conjugation
 *                                        is multiplicative)
 *   (F) z > 0:         z^Conjugate[w]   (Log[z] is real)
 * and Conjugate[Sqrt[x]] stays: it differs from Sqrt[Conjugate[x]] for x < 0.
 *
 * Products and sums.  |a b| = |a| |b|, and Conjugate is additive and
 * multiplicative, so any grouping of the factors (terms) is correct; the
 * one chosen pulls out exactly the parts the head simplifies and keeps the
 * rest together, as the reference does:
 *   Abs:        a factor whose Abs has no Abs left in it (a number, E^y,
 *               I^y) comes out; Abs[x^2 E^y] = E^Re[y] Abs[x]^2, while
 *               Abs[x^2 y] stays (pulling x^2 alone would only give
 *               Abs[x]^2 Abs[y]).
 *   Conjugate:  a factor or term whose Conjugate changes comes out;
 *               Conjugate[x^2 y z] = Conjugate[x]^2 Conjugate[y z],
 *               Conjugate[1 + x] = 1 + Conjugate[x].
 *   Re, Im:     a real numeric factor c comes out (Re[c u] = c Re[u]), and
 *               a purely imaginary one I k turns Re into -k Im (Re[I k u] =
 *               -k Im[u], Im[I k u] = k Re[u]); a general complex factor
 *               stays inside (Re[(1 + I) x] needs both Re[x] and Im[x]).
 *               Over a sum, the real terms and the terms with an imaginary
 *               coefficient come out: Re[a + I b] = Re[a] - Im[b],
 *               Re[x + y + 1] = 1 + Re[x + y]; Re[2 x + 3 y] stays.
 * Every rewrite produces the head only on a strictly smaller argument, or
 * on an argument with no part left to pull out, so none can recur. */

static Expr* cx_call1(const char* h, Expr* a) {      /* h[a], unevaluated; consumes a */
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}

static Expr* cx_eval1(const char* h, const Expr* a) { /* h[a], evaluated; borrows a */
    return eval_and_free(cx_call1(h, expr_copy((Expr*)a)));
}

static bool cx_is_exact_zero(const Expr* e) {
    return e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* A real numeric quantity: a real number, or a numeric constant whose
 * value is real (Pi, Sqrt[2], Log[3]). */
static bool cx_real_numeric(const Expr* e) {
    if (is_real_number_leaf(e)) return true;
    return cx_pullable_factor(e) && is_numeric_real((Expr*)e);
}

/* A positive real numeric quantity (2, 2/3, E, Pi, Sqrt[2]). */
static bool cx_positive_numeric(const Expr* e) {
    if (!cx_real_numeric(e)) return false;
    int sg;
    return comparisons_real_constant_sign((Expr*)e, &sg) && sg > 0;
}

/* f is the number I k with k real: *k = k (borrowed). */
static bool cx_pure_imaginary(const Expr* f, Expr** k) {
    Expr *re, *im;
    if (!is_complex((Expr*)f, &re, &im) || !cx_is_exact_zero(re)) return false;
    if (!is_real_number_leaf(im)) return false;
    *k = im;
    return true;
}

static bool cx_free_of(const Expr* e, const char* h) {
    if (e->type != EXPR_FUNCTION) return true;
    if (head_is(e, h)) return false;
    if (!cx_free_of(e->data.function.head, h)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!cx_free_of(e->data.function.args[i], h)) return false;
    return true;
}

/* E^x, evaluated; consumes x. */
static Expr* cx_exp(Expr* x) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ expr_new_symbol(SYM_E), x }, 2));
}

/* -a b, unevaluated; consumes a and b. */
static Expr* cx_neg_times(Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_new_integer(-1), a, b }, 3);
}

/* Abs[z^w] by (A)-(D) above, or NULL.  A fully numeric power takes the
 * same identities (Abs[(-2)^(1/3)] = 2^(1/3), Abs[Pi^(2 I)] = 1). */
static Expr* cx_abs_power(const Expr* arg) {
    if (!head_is(arg, SYM_Power) || arg->data.function.arg_count != 2) return NULL;
    const Expr* z = arg->data.function.args[0];
    const Expr* w = arg->data.function.args[1];
    bool z_num = cx_pullable_factor(z), w_num = cx_pullable_factor(w);
    if (w_num && cx_real_numeric(w))                                   /* (A) */
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ cx_eval1(SYM_Abs, z), expr_copy((Expr*)w) }, 2));
    if (z_num) {
        if (cx_positive_numeric(z))                                    /* (B) */
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_copy((Expr*)z), cx_call1(SYM_Re, expr_copy((Expr*)w)) }, 2));
        Expr* az = cx_eval1(SYM_Abs, z);                               /* (C) */
        bool unit = az->type == EXPR_INTEGER && az->data.integer == 1;
        expr_free(az);
        if (unit)
            return cx_exp(cx_neg_times(cx_eval1(SYM_Arg, z), cx_call1(SYM_Im, expr_copy((Expr*)w))));
        return NULL;
    }
    if (w_num) {                                                       /* (D) */
        Expr* re = cx_eval1(SYM_Re, w);
        bool imag = cx_is_exact_zero(re);
        expr_free(re);
        if (imag)
            return cx_exp(cx_neg_times(cx_eval1(SYM_Im, w),
                cx_call1(SYM_Im, cx_call1(SYM_Log, expr_copy((Expr*)z)))));
    }
    return NULL;
}

/* Conjugate[z^w] by (E)-(F) above, or NULL. */
static Expr* cx_conjugate_power(const Expr* arg) {
    if (!head_is(arg, SYM_Power) || arg->data.function.arg_count != 2) return NULL;
    const Expr* z = arg->data.function.args[0];
    const Expr* w = arg->data.function.args[1];
    if (expr_is_integer_like(w))                                       /* (E) */
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ cx_call1(SYM_Conjugate, expr_copy((Expr*)z)), expr_copy((Expr*)w) }, 2));
    if (cx_pullable_factor(z) && cx_positive_numeric(z))               /* (F) */
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_copy((Expr*)z), cx_call1(SYM_Conjugate, expr_copy((Expr*)w)) }, 2));
    /* (G) a root of unity (-1)^r, r rational: (-1)^r = E^(I Pi r) lies on the
     * unit circle, so its conjugate is (-1)^-r (Conjugate[(-1)^(1/3)] is
     * -(-1)^(2/3) once (-1)^(-1/3) canonicalises). */
    if (z->type == EXPR_INTEGER && z->data.integer == -1 && is_rational((Expr*)w, NULL, NULL))
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_new_integer(-1),
                       eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)w) }, 2)) }, 2));
    return NULL;
}

/* f[p1 ... pn] for f = Abs or Conjugate over a product (Times) or, for
 * Conjugate, a sum (Plus): f[pulled parts, each on its own] combined with
 * f[the rest, together].  NULL when no part comes out, or when every part
 * is numeric (the numeric paths own that).  Borrows arg. */
static Expr* cx_split_parts(const Expr* arg, const char* f) {
    const char* comb = head_is(arg, SYM_Times) ? SYM_Times
                     : (head_is(arg, SYM_Plus) && f == SYM_Conjugate) ? SYM_Plus : NULL;
    if (!comb) return NULL;
    size_t na = arg->data.function.arg_count, nnum = 0;
    for (size_t i = 0; i < na; i++)
        if (cx_pullable_factor(arg->data.function.args[i])) nnum++;
    /* A numeric product splits only into parts that all lose the head
     * (Abs[2 (-1)^(1/3)] = 2); otherwise the numeric paths own it. */
    bool all_numeric = nnum == na;
    Expr** out = malloc(sizeof(Expr*) * (na + 1));
    Expr** rest = malloc(sizeof(Expr*) * na);
    size_t no = 0, nr = 0;
    for (size_t i = 0; i < na; i++) {
        Expr* p = arg->data.function.args[i];
        Expr* v = NULL;
        if (cx_pullable_factor(p)) {
            v = cx_eval1(f, p);
        } else if (f == SYM_Abs) {
            if (head_is(p, SYM_Power)) {
                v = cx_abs_power(p);
                if (v && !cx_free_of(v, SYM_Abs)) { expr_free(v); v = NULL; }
            }
        } else {
            v = cx_eval1(f, p);
            if (head_is(v, f) && v->data.function.arg_count == 1 &&
                expr_eq(v->data.function.args[0], p)) { expr_free(v); v = NULL; }
        }
        if (v && all_numeric && !cx_free_of(v, f)) { expr_free(v); v = NULL; }
        if (v) out[no++] = v;
        else rest[nr++] = expr_copy(p);
    }
    if (no == 0 || (all_numeric && nr > 0)) {
        for (size_t i = 0; i < no; i++) expr_free(out[i]);
        for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
        free(out); free(rest);
        return NULL;
    }
    if (nr > 0) {
        Expr* r = nr == 1 ? rest[0] : expr_new_function(expr_new_symbol(comb), rest, nr);
        out[no++] = cx_call1(f, r);
    }
    free(rest);
    Expr* res = no == 1 ? out[0] : expr_new_function(expr_new_symbol(comb), out, no);
    free(out);
    return eval_and_free(res);
}

/* Re (want_im = false) or Im (true) of a non-numeric product or sum, by the
 * rules above, or NULL.  Borrows arg. */
static Expr* cx_reim_split(const Expr* arg, bool want_im) {
    const char* self = want_im ? SYM_Im : SYM_Re;
    const char* other = want_im ? SYM_Re : SYM_Im;
    if (cx_pullable_factor(arg)) return NULL;
    if (head_is(arg, SYM_Conjugate) && arg->data.function.arg_count == 1) {
        /* Re[Conjugate[u]] = Re[u], Im[Conjugate[u]] = -Im[u] */
        Expr* u = cx_call1(self, expr_copy(arg->data.function.args[0]));
        if (!want_im) return eval_and_free(u);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), u }, 2));
    }
    size_t na = head_is(arg, SYM_Times) || head_is(arg, SYM_Plus) ? arg->data.function.arg_count : 0;
    if (na == 0) return NULL;
    if (head_is(arg, SYM_Times)) {
        /* c (I k)^m u with c real, m in {0, 1}: Re = c Re[u] or -c k Im[u],
         * Im = c Im[u] or c k Re[u]. */
        Expr** coef = malloc(sizeof(Expr*) * (na + 1));
        Expr** rest = malloc(sizeof(Expr*) * na);
        size_t nc = 0, nr = 0, m = 0;
        bool ok = true;
        for (size_t i = 0; i < na && ok; i++) {
            Expr* p = arg->data.function.args[i];
            Expr* k;
            if (cx_pullable_factor(p)) {
                if (cx_real_numeric(p)) coef[nc++] = expr_copy(p);
                else if (cx_pure_imaginary(p, &k) && m == 0) { coef[nc++] = expr_copy(k); m++; }
                else ok = false;
            } else {
                rest[nr++] = expr_copy(p);
            }
        }
        Expr* r = NULL;
        if (ok && nc > 0 && nr > 0) {
            Expr* u = nr == 1 ? rest[0] : expr_new_function(expr_new_symbol(SYM_Times), rest, nr);
            nr = 0;
            const char* part = m == 0 ? self : other;
            if (m == 1 && !want_im) coef[nc++] = expr_new_integer(-1);
            coef[nc++] = cx_call1(part, u);
            r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), coef, nc));
            nc = 0;
        }
        for (size_t i = 0; i < nc; i++) expr_free(coef[i]);
        for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
        free(coef); free(rest);
        return r;
    }
    /* Plus: the real terms and the terms with a purely imaginary numeric
     * coefficient come out; the rest stays together. */
    Expr** out = malloc(sizeof(Expr*) * (na + 1));
    Expr** rest = malloc(sizeof(Expr*) * na);
    size_t no = 0, nr = 0;
    for (size_t i = 0; i < na; i++) {
        Expr* t = arg->data.function.args[i];
        bool pull = false;
        Expr* k;
        if (cx_pure_imaginary(t, &k)) pull = true;
        else if (head_is(t, SYM_Times)) {
            for (size_t j = 0; j < t->data.function.arg_count && !pull; j++)
                pull = cx_pure_imaginary(t->data.function.args[j], &k);
        }
        if (!pull) {
            Expr* im = cx_eval1(SYM_Im, t);
            pull = cx_is_exact_zero(im);
            expr_free(im);
        }
        if (pull) out[no++] = cx_eval1(self, t);
        else rest[nr++] = expr_copy(t);
    }
    if (no == 0) {
        for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
        free(out); free(rest);
        return NULL;
    }
    if (nr > 0)
        out[no++] = cx_call1(self, nr == 1 ? rest[0]
                                   : expr_new_function(expr_new_symbol(SYM_Plus), rest, nr));
    free(rest);
    Expr* r = no == 1 ? out[0] : expr_new_function(expr_new_symbol(SYM_Plus), out, no);
    free(out);
    return eval_and_free(r);
}

Expr* builtin_abs(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Abs", arg); if (r) return r; }

    /* |Overflow[]| is a magnitude past the range: Overflow[] (it has no sign
     * to drop). Abs[+-Underflow[]] is handled by the sign rules below. */
    if (numeric_is_range_surrogate(arg) && !numeric_is_underflow_expr(arg))
        return expr_copy(arg);

    /* Abs of a real AlgebraicNumber / Root object: the value itself when >= 0,
     * else its negation — kept as an exact algebraic object. */
    if (is_real_algebraic_object(arg)) {
        Expr* zero = expr_new_integer(0);
        int sgn = flint_qqbar_compare(arg, zero);   /* -1, 0, 1, or -2 */
        expr_free(zero);
        if (sgn == 0 || sgn == 1) {
            res->data.function.args[0] = NULL;
            return arg;
        }
        if (sgn == -1) {
            Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(-1), expr_copy(arg) }, 2);
            return eval_and_free(neg);
        }
    }

    /* |c u| = |c| |u|: a product's numeric factors come out of Abs, each as
     * its own |c| -- Abs[2 x] = 2 Abs[x], Abs[-x] = Abs[x], Abs[(1+I) x] =
     * Sqrt[2] Abs[x], Abs[Pi x y] = Pi Abs[x y] (see cx_split_numeric_factors). */
    {
        Expr* split = cx_split_parts(arg, SYM_Abs);
        if (split) return split;
        Expr* pw = cx_abs_power(arg);
        if (pw) return pw;
    }
    /* Abs[Abs[u]] = Abs[u] (so a split 2 Abs[Abs[x]] settles at 2 Abs[x]). */
    if (head_is(arg, SYM_Abs) && arg->data.function.arg_count == 1)
        return expr_copy(arg);

    Expr *re, *im;
    bool from_complex = is_complex(arg, &re, &im);
    Expr* re_owned = NULL;
    Expr* im_owned = NULL;
    if (from_complex) {
        re_owned = expr_copy(re);
        im_owned = expr_copy(im);
    } else if (complex_decompose(arg, &re_owned, &im_owned)) {
        if (is_numeric_real(re_owned) && is_numeric_real(im_owned)) {
            from_complex = true;
        } else {
            expr_free(re_owned);
            expr_free(im_owned);
            re_owned = NULL;
            im_owned = NULL;
        }
    }
    if (from_complex) {
#ifdef USE_MPFR
        /* MPFR fast path: when at least one component carries MPFR, fold
         * directly through mpfr_hypot rather than constructing the
         * symbolic Sqrt[Plus[Power[re,2], Power[im,2]]] tree. The
         * symbolic form would otherwise re-enter the MPFR Power /
         * Plus chain, allocating two squarings and a sum at each
         * intermediate step. mpfr_hypot is also stable when |re| and
         * |im| span very different magnitudes. */
        if (numeric_any_mpfr(re_owned, im_owned)) {
            long bits = numeric_combined_bits(re_owned, im_owned, 0);
            mpfr_t a_re, a_im, b_re, b_im;
            mpfr_init2(a_re, bits); mpfr_init2(a_im, bits);
            mpfr_init2(b_re, bits); mpfr_init2(b_im, bits);
            bool ok_r = get_approx_mpfr(re_owned, a_re, a_im, NULL);
            bool ok_i = get_approx_mpfr(im_owned, b_re, b_im, NULL);
            if (ok_r && ok_i && mpfr_zero_p(a_im) && mpfr_zero_p(b_im)) {
                Expr* result = expr_new_mpfr_bits(bits);
                mpfr_hypot(result->data.mpfr, a_re, b_re, MPFR_RNDN);
                mpfr_clear(a_re); mpfr_clear(a_im);
                mpfr_clear(b_re); mpfr_clear(b_im);
                expr_free(re_owned);
                expr_free(im_owned);
                return result;
            }
            mpfr_clear(a_re); mpfr_clear(a_im);
            mpfr_clear(b_re); mpfr_clear(b_im);
        }
#endif
        Expr* pow_re_args[2] = { re_owned, expr_new_integer(2) };
        Expr* pow_re = expr_new_function(expr_new_symbol(SYM_Power), pow_re_args, 2);

        Expr* pow_im_args[2] = { im_owned, expr_new_integer(2) };
        Expr* pow_im = expr_new_function(expr_new_symbol(SYM_Power), pow_im_args, 2);

        Expr* sum_args[2] = { pow_re, pow_im };
        Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), sum_args, 2);

        Expr* rat_args[2] = { expr_new_integer(1), expr_new_integer(2) };
        Expr* half = expr_new_function(expr_new_symbol(SYM_Rational), rat_args, 2);
        Expr* pow_args[2] = { sum, half };
        return expr_new_function(expr_new_symbol(SYM_Power), pow_args, 2);
    }
    int64_t n, d;
    if (arg->type == EXPR_BIGINT) {
        mpz_t r;
        mpz_init(r);
        mpz_abs(r, arg->data.bigint);
        Expr* result = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
        mpz_clear(r);
        return result;
    }
    if (arg->type == EXPR_INTEGER) {
        int64_t val = arg->data.integer;
        /* INT64_MIN is the one input whose magnitude does not fit back into an
         * int64: negating it wraps to itself, so Abs returned a NEGATIVE number.
         * Promote to a bigint instead, which is what every other arithmetic head
         * does when a machine integer runs out of range. */
        if (val == INT64_MIN) {
            mpz_t z;
            mpz_init_set_si(z, -1);
            mpz_mul_2exp(z, z, 63);       /* z = INT64_MIN, exactly */
            mpz_neg(z, z);
            Expr* r = expr_new_bigint_from_mpz(z);
            mpz_clear(z);
            return r;
        }
        return expr_new_integer(val < 0 ? -val : val);
    }
    if (arg->type == EXPR_REAL) {
        double val = arg->data.real;
        return expr_new_real(val < 0.0 ? -val : val);
    }
#ifdef USE_MPFR
    if (arg->type == EXPR_MPFR) {
        mpfr_prec_t prec = mpfr_get_prec(arg->data.mpfr);
        Expr* result = expr_new_mpfr_bits(prec);
        mpfr_abs(result->data.mpfr, arg->data.mpfr, MPFR_RNDN);
        return result;
    }
#endif
    if (is_rational(arg, &n, &d)) {
        return make_rational(n < 0 ? -n : n, d);
    }
    /* Bignum-component Rational (numerator or denominator past int64):
     * |Rational[num, den]| = Rational[|num|, |den|], re-normalised. */
    if (is_rational_like(arg) && arg->type == EXPR_FUNCTION) {
        mpz_t num, den;
        expr_to_mpz(arg->data.function.args[0], num);
        expr_to_mpz(arg->data.function.args[1], den);
        mpz_abs(num, num);
        mpz_abs(den, den);
        Expr* r = make_rational_mpz(num, den);
        mpz_clear(num); mpz_clear(den);
        return r;
    }
    Expr* r = exact_constant_head(arg, CX_ABS);
    if (r) return r;
    /* The algebraic certificate declines (Zeta[3] - 5/4): the sign as the
     * comparison heads decide it. */
    int sg;
    /* Only a NONZERO sign: a hidden zero (Sqrt[2] + Sqrt[3] - Sqrt[5 + 2
     * Sqrt[6]]) stays Abs[...], as in the reference. */
    if (comparisons_real_constant_sign(arg, &sg) && sg != 0) {
        if (sg > 0) { res->data.function.args[0] = NULL; return arg; }
        return cx_negate(expr_copy(arg));
    }
    return NULL;
}

/* Sign[x] returns -1, 0, or 1 for a real numeric x and z/Abs[z] for a
 * nonzero numeric complex z. Symbolic or partially-numeric inputs leave
 * the call unevaluated so the symbolic head flows through the evaluator.
 *
 * Real numeric inputs reduce to an exact Integer regardless of the input
 * type (Integer/BigInt/Real/MPFR/Rational), matching Mathematica: the
 * sign is an exact quantity even when the magnitude is inexact. */
Expr* builtin_sign(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Sign", arg); if (r) return r; }

    if (arg->type == EXPR_INTEGER) {
        int64_t v = arg->data.integer;
        return expr_new_integer(v < 0 ? -1 : v > 0 ? 1 : 0);
    }
    if (arg->type == EXPR_BIGINT) {
        return expr_new_integer(mpz_sgn(arg->data.bigint));
    }
    if (arg->type == EXPR_REAL) {
        double v = arg->data.real;
        return expr_new_integer(v < 0.0 ? -1 : v > 0.0 ? 1 : 0);
    }
#ifdef USE_MPFR
    if (arg->type == EXPR_MPFR) {
        if (mpfr_zero_p(arg->data.mpfr)) return expr_new_integer(0);
        return expr_new_integer(mpfr_sgn(arg->data.mpfr));
    }
#endif
    /* Rational[num, den], bignum components included.  expr_numeric_sign
     * recurses through the components, so a Rational whose numerator or
     * denominator overflows int64 (e.g. Rational[1, 10^25]) gets a correct
     * sign — the old is_rational() int64 path declined and left Sign
     * unevaluated.  Plain Integer/BigInt/Real/MPFR were handled above, so
     * this newly fires only on the Rational head. */
    if (is_rational_like(arg) && arg->type == EXPR_FUNCTION) {
        return expr_new_integer(expr_numeric_sign(arg));
    }

    /* Numeric Complex with real & imag parts: return z / Abs[z]. The
     * evaluator folds the resulting Times[..., Power[Plus[..], -1/2]] to a
     * Complex literal when both parts are concretely numeric. */
    Expr *re, *im;
    if (is_complex(arg, &re, &im) && is_numeric_real(re) && is_numeric_real(im)) {
        /* Zero short-circuit: Sign[0 + 0 I] = 0. */
        bool re_zero = (re->type == EXPR_INTEGER && re->data.integer == 0)
                    || (re->type == EXPR_REAL && re->data.real == 0.0);
        bool im_zero = (im->type == EXPR_INTEGER && im->data.integer == 0)
                    || (im->type == EXPR_REAL && im->data.real == 0.0);
#ifdef USE_MPFR
        if (re->type == EXPR_MPFR) re_zero = mpfr_zero_p(re->data.mpfr) != 0;
        if (im->type == EXPR_MPFR) im_zero = mpfr_zero_p(im->data.mpfr) != 0;
#endif
        if (re_zero && im_zero) return expr_new_integer(0);

#ifdef USE_MPFR
        /* MPFR fast path: avoid the symbolic z * Power[Abs[z], -1] tree
         * (which re-evaluates Abs and Power) and compute the unit-modulus
         * direction directly. */
        if (numeric_any_mpfr(re, im)) {
            long bits = numeric_combined_bits(re, im, 0);
            mpfr_t a_re, a_im, b_re, b_im, abs_v;
            mpfr_init2(a_re, bits); mpfr_init2(a_im, bits);
            mpfr_init2(b_re, bits); mpfr_init2(b_im, bits);
            mpfr_init2(abs_v, bits);
            bool ok_r = get_approx_mpfr(re, a_re, a_im, NULL);
            bool ok_i = get_approx_mpfr(im, b_re, b_im, NULL);
            if (ok_r && ok_i && mpfr_zero_p(a_im) && mpfr_zero_p(b_im)) {
                mpfr_hypot(abs_v, a_re, b_re, MPFR_RNDN);
                /* Above zero short-circuit already handled exact-zero
                 * inputs; abs_v here is strictly positive. */
                Expr* re_out = expr_new_mpfr_bits(bits);
                Expr* im_out = expr_new_mpfr_bits(bits);
                mpfr_div(re_out->data.mpfr, a_re, abs_v, MPFR_RNDN);
                mpfr_div(im_out->data.mpfr, b_re, abs_v, MPFR_RNDN);
                bool im_out_zero = mpfr_zero_p(im_out->data.mpfr);
                mpfr_clear(a_re); mpfr_clear(a_im);
                mpfr_clear(b_re); mpfr_clear(b_im);
                mpfr_clear(abs_v);
                if (im_out_zero) {
                    expr_free(im_out);
                    return re_out;
                }
                return make_complex(re_out, im_out);
            }
            mpfr_clear(a_re); mpfr_clear(a_im);
            mpfr_clear(b_re); mpfr_clear(b_im);
            mpfr_clear(abs_v);
        }
#endif

        Expr* abs_args[1] = { expr_copy(arg) };
        Expr* abs_call = eval_and_free(expr_new_function(expr_new_symbol(SYM_Abs), abs_args, 1));
        Expr* inv_args[2] = { abs_call, expr_new_integer(-1) };
        Expr* inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), inv_args, 2));
        Expr* times_args[2] = { expr_copy(arg), inv };
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), times_args, 2));
    }

    Expr* r = exact_constant_head(arg, CX_SIGN);
    if (r) return r;
    /* As in Abs: Sign[-1 + Zeta[3]] is 1; a hidden zero stays Sign[...]. */
    int sg;
    if (comparisons_real_constant_sign(arg, &sg) && sg != 0) return expr_new_integer(sg);
    /* Sign[c u] = Sign[c] Sign[u] for a nonzero REAL constant c: Sign[-x] is
     * -Sign[x], Sign[2 x] and Sign[Pi x] are Sign[x]. */
    if (head_is(arg, SYM_Times)) {
        size_t na = arg->data.function.arg_count, nr = 0;
        int prod = 1;
        bool pulled = false;
        Expr** rest = malloc(sizeof(Expr*) * (na ? na : 1));
        for (size_t i = 0; i < na; i++) {
            Expr* f = arg->data.function.args[i];
            int fs = 0;
            bool known = false;
            if (is_rational_like(f) || f->type == EXPR_REAL) {
                fs = expr_numeric_sign(f); known = true;
            } else if (comparisons_real_constant_sign(f, &fs)) {
                known = true;
            }
            if (known && fs != 0) { prod *= fs; pulled = true; }
            else rest[nr++] = expr_copy(f);
        }
        if (!pulled || nr == 0) {
            for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
            free(rest);
            return NULL;
        }
        Expr* u = nr == 1 ? rest[0] : expr_new_function(expr_new_symbol(SYM_Times), rest, nr);
        free(rest);
        Expr* su = cx_call1(SYM_Sign, u);
        if (prod > 0) return eval_and_free(su);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                               (Expr*[]){ expr_new_integer(-1), su }, 2));
    }
    return NULL;
}

Expr* builtin_conjugate(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1) {
        /* Mathematica-compatible argx message; the call is left unevaluated. */
        size_t n = res->data.function.arg_count;
        mth_message("Conjugate", "argx", "Conjugate called with %zu argument%s; 1 argument is expected.", n, n == 1 ? "" : "s");
        return NULL;
    }
    Expr* arg = res->data.function.args[0];
    /* Conjugate is an involution: Conjugate[Conjugate[z]] -> z. */
    if (head_is(arg, SYM_Conjugate) && arg->data.function.arg_count == 1) {
        /* Copy (a refcount bump), never steal: `arg` may be shared with a
         * live value (v = Conjugate[b]; Conjugate[v] used to leave v as
         * Conjugate[Null] and crash on its next use). */
        return expr_copy(arg->data.function.args[0]);
    }
    /* Re, Im, Abs, and Arg are real-valued by construction, so they are
     * Conjugate-fixed regardless of whether their argument numericalizes. */
    if ((head_is(arg, SYM_Re) || head_is(arg, SYM_Im) ||
         head_is(arg, SYM_Abs) || head_is(arg, SYM_Arg)) &&
        arg->data.function.arg_count == 1) {
        return expr_copy(arg);
    }
    /* Conjugate[c u] = Conjugate[c] Conjugate[u] for the numeric factors c
     * of a product: Conjugate[2 x] = 2 Conjugate[x], Conjugate[(1+I) x] =
     * (1-I) Conjugate[x], Conjugate[-x y] = -Conjugate[x y]. */
    {
        Expr* split = cx_split_parts(arg, SYM_Conjugate);
        if (split) return split;
        Expr* pw = cx_conjugate_power(arg);
        if (pw) return pw;
    }
    Expr *re, *im;
    if (is_complex(arg, &re, &im)) {
        Expr** args_times = malloc(sizeof(Expr*) * 2);
        args_times[0] = expr_new_integer(-1);
        args_times[1] = expr_copy(im);
        Expr* minus_im = expr_new_function(expr_new_symbol(SYM_Times), args_times, 2);
        /* expr_new_function copies the pointers out of args_times into its
         * own internal storage; the caller still owns the temporary array. */
        free(args_times);
        return make_complex(expr_copy(re), minus_im);
    }
    int64_t n, d;
    /* Every real number atom is Conjugate-fixed. BigInt and MPFR must be
     * answered here: the machine-real test below rounds to a double, so an
     * MPFR beyond 1.8e308 (Conjugate[N[10^400, 30]]) stayed unevaluated. */
    if (arg->type == EXPR_INTEGER || arg->type == EXPR_REAL || arg->type == EXPR_BIGINT ||
#ifdef USE_MPFR
        arg->type == EXPR_MPFR ||
#endif
        is_rational(arg, &n, &d)) {
        return expr_copy(arg);
    }
    /* Symbolic expressions that numericalize to a machine real are
     * Conjugate-fixed (e.g. Sqrt[11], 3/Sqrt[11], Pi, Sqrt[2]*Log[3]).
     * Matches the same reality test used inside complex_decompose. */
    if (is_numeric_real(arg)) {
        return expr_copy(arg);
    }
    Expr *cre, *cim;
    if (complex_decompose(arg, &cre, &cim)) {
        if (is_numeric_real(cre) && is_numeric_real(cim)) {
            Expr* neg_i = make_complex(expr_new_integer(0), expr_new_integer(-1));
            Expr* neg_args[2] = { neg_i, cim };
            Expr* neg_im_term = expr_new_function(expr_new_symbol(SYM_Times), neg_args, 2);
            Expr* plus_args[2] = { cre, neg_im_term };
            Expr* plus = expr_new_function(expr_new_symbol(SYM_Plus), plus_args, 2);
            return eval_and_free(plus);
        }
        expr_free(cre);
        expr_free(cim);
    }
    return NULL;
}

/* ------------------------------------------------------------------------
 * Exact Arg of a root-of-unity-like constant.
 *
 * Mathematica's `Arg` of an explicit algebraic constant such as (-1)^(1/6)
 * or -(-1)^(5/6) is a rational multiple of Pi, but the generic is_complex
 * re/im split below cannot recover it (there is no a + b I form), so it fell
 * through to an unevaluated `Arg[(-1)^(1/6)]`.  This happens for every pole of
 * 1 + x^n located off the Gaussian lattice -- exactly the poles the keyhole
 * residue families sum over -- leaving those integrals in an Arg-salad that no
 * simplifier can collapse.
 *
 * For a product of real-rational powers, arg adds mod 2Pi:
 *   arg( c * b1^e1 * b2^e2 * ... ) / Pi  =  [c<0] + Sum_i ei*[bi<0]   (mod 2),
 * since |bi|^ei is a positive real (0 turns) and (-|bi|)^ei = |bi|^ei (-1)^ei
 * contributes ei half-turns.  arg_turns_of accumulates that rational "turns in
 * units of Pi"; arg_from_turns reduces it into (-Pi, Pi].  Declines (false /
 * NULL) for anything outside this shape, so a free symbol or an a+bI sum falls
 * through untouched to the generic path. */
static int64_t arg_ru_gcd(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a ? a : 1;
}

#define ARG_TURNS_CAP ((int64_t)1 << 40)   /* refuse pathological denominators */

static bool arg_turns_of(Expr* z, int64_t* tn, int64_t* td) {
    int64_t n, d;
    if (is_rational_like(z)) {                 /* real rational leaf */
        *tn = (expr_numeric_sign(z) < 0) ? 1 : 0; *td = 1; return true;
    }
    /* Pure-imaginary Gaussian leaf Complex[0, b], b real rational nonzero:
     * arg = +/- Pi/2.  (A general Complex[a, b] is left to the a+bI path.) */
    if (head_is(z, SYM_Complex) && z->data.function.arg_count == 2) {
        Expr* zr = z->data.function.args[0];
        Expr* zi = z->data.function.args[1];
        if (is_rational_like(zr) && expr_numeric_sign(zr) == 0 &&
            is_rational_like(zi)) {
            int si = expr_numeric_sign(zi);
            if (si == 0) return false;
            *tn = (si > 0) ? 1 : -1; *td = 2; return true;   /* +/- Pi/2 */
        }
        return false;
    }
    if (head_is(z, SYM_Times)) {
        int64_t an = 0, ad = 1;
        for (size_t i = 0; i < z->data.function.arg_count; i++) {
            int64_t bn, bd;
            if (!arg_turns_of(z->data.function.args[i], &bn, &bd)) return false;
            int64_t nn = an * bd + bn * ad, ndd = ad * bd;      /* an/ad += bn/bd */
            if (ndd == 0) return false;
            int64_t g = arg_ru_gcd(nn, ndd); an = nn / g; ad = ndd / g;
            if (ad < 0) { an = -an; ad = -ad; }
            if (ad > ARG_TURNS_CAP || an > ARG_TURNS_CAP || an < -ARG_TURNS_CAP) return false;
        }
        *tn = an; *td = ad; return true;
    }
    if (head_is(z, SYM_Power) && z->data.function.arg_count == 2) {
        Expr* base = z->data.function.args[0];
        Expr* exp  = z->data.function.args[1];
        int64_t en, ed;
        /* E^(I k Pi), k rational: k turns in units of Pi (Arg[E^(I Pi/3)]). */
        if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E &&
            head_is(exp, SYM_Times) && exp->data.function.arg_count == 2 &&
            head_is(exp->data.function.args[0], SYM_Complex) &&
            exp->data.function.args[1]->type == EXPR_SYMBOL &&
            exp->data.function.args[1]->data.symbol.name == SYM_Pi) {
            Expr* c = exp->data.function.args[0];
            Expr* cr = c->data.function.args[0];
            Expr* ci = c->data.function.args[1];
            if (!(cr->type == EXPR_INTEGER && cr->data.integer == 0)) return false;
            if (ci->type == EXPR_INTEGER) { en = ci->data.integer; ed = 1; }
            else if (!is_rational(ci, &en, &ed)) return false;
            if (ed <= 0 || ed > ARG_TURNS_CAP || en > ARG_TURNS_CAP || en < -ARG_TURNS_CAP)
                return false;
            *tn = en; *td = ed;
            return true;
        }
        if (exp->type == EXPR_INTEGER) { en = exp->data.integer; ed = 1; }
        else if (!is_rational(exp, &en, &ed)) return false;
        if (!is_rational_like(base)) return false;
        int sgn = expr_numeric_sign(base);
        if (sgn == 0) return false;
        if (sgn > 0) { *tn = 0; *td = 1; return true; }   /* positive base: value > 0 */
        int64_t g = arg_ru_gcd(en, ed);                   /* negative base: ei turns */
        *tn = en / g; *td = ed / g;
        if (*td < 0) { *tn = -*tn; *td = -*td; }
        return *td <= ARG_TURNS_CAP;
    }
    (void)n; (void)d;
    return false;
}

static Expr* arg_from_turns(int64_t tn, int64_t td) {
    int64_t twod = 2 * td;
    int64_t mm = tn % twod; if (mm < 0) mm += twod;    /* [0, 2td) */
    int64_t pn = (mm > td) ? mm - twod : mm;           /* (-td, 0) or [0, td] -> (-1,1] */
    if (pn == 0) return expr_new_integer(0);
    Expr* coef = make_rational(pn, td);                /* = 1 when pn == td -> Arg[-1] = Pi */
    Expr* args[2]; args[0] = coef; args[1] = expr_new_symbol(SYM_Pi);
    return expr_new_function(expr_new_symbol(SYM_Times), args, 2);
}

Expr* builtin_arg(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    
    Expr* re = NULL;
    Expr* im = NULL;
    int64_t n, d;
    
#ifdef USE_MPFR
    /* Pure MPFR real: return symbolic 0 or Pi based on sign, preserving
     * exactness rather than coercing to a lossy double. */
    if (arg->type == EXPR_MPFR) {
        int sgn = mpfr_sgn(arg->data.mpfr);
        if (sgn > 0 || mpfr_zero_p(arg->data.mpfr)) return expr_new_integer(0);
        return expr_new_symbol(SYM_Pi);
    }
#endif

    /* Exact real leaf (Integer, BigInt, or Rational incl. bignum components):
     * Arg is exactly 0 for a nonnegative value and Pi for a negative one.
     * Read from the exact sign so a rational far below double resolution
     * (e.g. -1/10^400) still returns Pi rather than underflowing to 0.  The
     * old int64 is_rational path declined on bigints and bignum rationals and
     * fell through to `return NULL` below. */
    if (is_rational_like(arg)) {
        return expr_numeric_sign(arg) < 0 ? expr_new_symbol(SYM_Pi)
                                          : expr_new_integer(0);
    }

    /* Exact Arg of a root-of-unity-like constant, e.g. (-1)^(1/6) -> Pi/6,
     * -(-1)^(5/6) -> -Pi/6.  Only fires on products of real-rational powers
     * (a free symbol or an a+bI sum declines and falls through below). */
    { int64_t tn, td;
      if (arg_turns_of(arg, &tn, &td)) return arg_from_turns(tn, td); }

    if (is_complex(arg, &re, &im)) {
#ifdef USE_MPFR
        /* MPFR-aware Arg: when either component carries MPFR, evaluate
         * via mpfr_atan2 at the working precision rather than the double
         * atan2 fallback below. */
        if (numeric_any_mpfr(re, im)) {
            long bits = numeric_combined_bits(re, im, 0);
            mpfr_t a_re, a_im, b_re, b_im;
            mpfr_init2(a_re, bits); mpfr_init2(a_im, bits);
            mpfr_init2(b_re, bits); mpfr_init2(b_im, bits);
            bool ok_r = get_approx_mpfr(re, a_re, a_im, NULL);
            bool ok_i = get_approx_mpfr(im, b_re, b_im, NULL);
            if (ok_r && ok_i && mpfr_zero_p(a_im) && mpfr_zero_p(b_im)) {
                Expr* result = expr_new_mpfr_bits(bits);
                mpfr_atan2(result->data.mpfr, b_re, a_re, MPFR_RNDN);
                mpfr_clear(a_re); mpfr_clear(a_im);
                mpfr_clear(b_re); mpfr_clear(b_im);
                return result;
            }
            mpfr_clear(a_re); mpfr_clear(a_im);
            mpfr_clear(b_re); mpfr_clear(b_im);
        }
#endif
        // re and im are assigned
    } else if (arg->type == EXPR_REAL) {
        /* Inexact real; exact reals were handled by the rational-like block
         * above. */
        re = arg;
    } else {
        /* Exact numeric constant (Arg[Pi - 4] -> Pi, Arg[1 + I Sqrt[2]] ->
         * ArcTan[Sqrt[2]]), decided by certified signs. */
        return exact_constant_head(arg, CX_ARG);
    }

    double re_val = 0.0;
    double im_val = 0.0;
    bool inexact = false;

    if (re) {
        if (re->type == EXPR_INTEGER) re_val = (double)re->data.integer;
        else if (re->type == EXPR_REAL) { re_val = re->data.real; inexact = true; }
        else if (is_rational(re, &n, &d)) re_val = (double)n / d;
        else return NULL;
    }
    if (im) {
        if (im->type == EXPR_INTEGER) im_val = (double)im->data.integer;
        else if (im->type == EXPR_REAL) { im_val = im->data.real; inexact = true; }
        else if (is_rational(im, &n, &d)) im_val = (double)n / d;
        else return NULL;
    }
    
    /* An EXACT zero has Arg 0. An inexact one keeps its IEEE sign and goes to
     * atan2 below, as the packed / NDArray kernel (carg) and Compile[] do:
     * Arg[0.] is 0., Arg[-0.] is Pi (numeric-tower review G7: signed zero is
     * IEEE on every surface; this returned the exact 0 for -0.). */
    if (re_val == 0.0 && im_val == 0.0 && !inexact) {
        return expr_new_integer(0);
    }
    
    if (!inexact) {
        if (im_val == 0.0) {
            if (re_val > 0.0) return expr_new_integer(0);
            else return expr_new_symbol(SYM_Pi);
        }
        if (re_val == 0.0) {
            Expr* args[2];
            args[0] = make_rational(im_val > 0.0 ? 1 : -1, 2);
            args[1] = expr_new_symbol(SYM_Pi);
            return expr_new_function(expr_new_symbol(SYM_Times), args, 2);
        }
        if (re_val == im_val) {
            Expr* args[2];
            args[0] = make_rational(re_val > 0.0 ? 1 : -3, 4);
            args[1] = expr_new_symbol(SYM_Pi);
            return expr_new_function(expr_new_symbol(SYM_Times), args, 2);
        }
        if (re_val == -im_val) {
            Expr* args[2];
            args[0] = make_rational(re_val > 0.0 ? -1 : 3, 4);
            args[1] = expr_new_symbol(SYM_Pi);
            return expr_new_function(expr_new_symbol(SYM_Times), args, 2);
        }

        Expr* args[2];
        args[0] = expr_copy(re);
        args[1] = im ? expr_copy(im) : expr_new_integer(0);
        return expr_new_function(expr_new_symbol(SYM_ArcTan), args, 2);
    }
    
    return expr_new_real(atan2(im_val, re_val));
}
