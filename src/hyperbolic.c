#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <complex.h>
#include <stdint.h>
#include "hyperbolic.h"
#include "mth_machine_elem.h"   /* the one machine elementary function (scalar/ND/VM) */
#include "symtab.h"
#include "eval.h"
#include "arithmetic.h"
#include "interval.h"
#include "complex.h"
#include "times.h"
#include "common.h"
#include "numeric.h"
#include "numeric_complex.h"
#include "sym_intern.h"
#include "sym_names.h"

#ifdef USE_MPFR
/* Reciprocal-input helpers for ArcCoth, ArcSech, ArcCsch. Each computes
 * f(1/x) in MPFR. */
/* ArcCoth and ArcSech of a real x are evaluated without forming 1/x, whose
 * rounding atanh / acosh amplify without bound next to x = +-1 (ArcCoth[1 +
 * 10^-25] at 60 digits had 43):
 *   atanh(1/x) = sign(x) log1p(2 / (|x| - 1)) / 2           (|x| > 1)
 *   acosh(1/x) = log1p((1 - x + sqrt((1 - x)(1 + x))) / x)   (0 < x <= 1)
 * with x -+ 1 exact near the branch point and no sum that cancels.  Outside
 * the real domain both give NaN, the domain failure the complex fallback
 * expects. */
static int mpfr_atanh_recip_op(mpfr_t out, const mpfr_t in, mpfr_rnd_t rnd) {
    mpfr_prec_t wp = mpfr_get_prec(out) + 32;
    mpfr_t t;
    mpfr_init2(t, wp);
    mpfr_abs(t, in, MPFR_RNDN);
    mpfr_sub_ui(t, t, 1, MPFR_RNDN);
    mpfr_ui_div(t, 2, t, MPFR_RNDN);
    mpfr_log1p(t, t, MPFR_RNDN);
    mpfr_div_2ui(t, t, 1, MPFR_RNDN);
    if (mpfr_sgn(in) < 0) mpfr_neg(t, t, MPFR_RNDN);
    int r = mpfr_set(out, t, rnd);
    mpfr_clear(t);
    return r;
}
static int mpfr_acosh_recip_op(mpfr_t out, const mpfr_t in, mpfr_rnd_t rnd) {
    mpfr_prec_t wp = mpfr_get_prec(out) + 32;
    mpfr_t om, s;
    mpfr_inits2(wp, om, s, (mpfr_ptr)NULL);
    if (mpfr_sgn(in) <= 0) {   /* acosh(1/0) = acosh(inf); x < 0: complex */
        if (mpfr_zero_p(in)) mpfr_set_inf(out, 1); else mpfr_set_nan(out);
        mpfr_clears(om, s, (mpfr_ptr)NULL);
        return 0;
    }
    mpfr_ui_sub(om, 1, in, MPFR_RNDN);
    mpfr_add_ui(s, in, 1, MPFR_RNDN);
    mpfr_mul(s, s, om, MPFR_RNDN);
    mpfr_sqrt(s, s, MPFR_RNDN);
    mpfr_add(s, s, om, MPFR_RNDN);
    mpfr_div(s, s, in, MPFR_RNDN);
    int r = mpfr_log1p(out, s, rnd);
    mpfr_clears(om, s, (mpfr_ptr)NULL);
    return r;
}
static int mpfr_asinh_recip_op(mpfr_t out, const mpfr_t in, mpfr_rnd_t rnd) {
    mpfr_t tmp; mpfr_init2(tmp, mpfr_get_prec(in));
    mpfr_ui_div(tmp, 1, in, rnd);
    int r = mpfr_asinh(out, tmp, rnd);
    mpfr_clear(tmp);
    return r;
}
#endif

void hyperbolic_init(void) {
    symtab_add_builtin("Sinh", builtin_sinh);
    symtab_add_builtin("Cosh", builtin_cosh);
    symtab_add_builtin("Tanh", builtin_tanh);
    symtab_add_builtin("Coth", builtin_coth);
    symtab_add_builtin("Sech", builtin_sech);
    symtab_add_builtin("Csch", builtin_csch);
    
    symtab_add_builtin("ArcSinh", builtin_arcsinh);
    symtab_add_builtin("ArcCosh", builtin_arccosh);
    symtab_add_builtin("ArcTanh", builtin_arctanh);
    symtab_add_builtin("ArcCoth", builtin_arccoth);
    symtab_add_builtin("ArcSech", builtin_arcsech);
    symtab_add_builtin("ArcCsch", builtin_arccsch);

    const char* hypers[] = {"Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", 
                            "ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth", "ArcSech", "ArcCsch", NULL};
    for (int i = 0; hypers[i] != NULL; i++) {
        symtab_get_def(hypers[i])->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    }
}

static bool get_approx(Expr* e, double complex* out, bool* is_inexact) {
    if (is_inexact) *is_inexact = true;
    if (e->type == EXPR_REAL) {
        *out = mth_cmplx(e->data.real, 0.0);   /* keeps -0. (G7) */
        return true;
    }
    Expr* re; Expr* im;
    if (is_complex(e, &re, &im)) {
        bool has_real = false;
        double r = 0.0, i = 0.0;
        int64_t n, d;
        if (re->type == EXPR_REAL) { r = re->data.real; has_real = true; }
        else if (re->type == EXPR_INTEGER) r = (double)re->data.integer;
        else if (is_rational(re, &n, &d)) r = (double)n / d;
        else return false;
        
        if (im->type == EXPR_REAL) { i = im->data.real; has_real = true; }
        else if (im->type == EXPR_INTEGER) i = (double)im->data.integer;
        else if (is_rational(im, &n, &d)) i = (double)n / d;
        else return false;
        
        if (has_real) {
            *out = mth_cmplx(r, i);
            return true;
        }
    }
    return false;
}

static bool is_infinity(Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity;
}

/*
 * flip_sign:
 * Returns a newly allocated, evaluated expression equal to -e. Uses
 * the evaluator so nested Complex / Times structures canonicalise
 * (e.g. -1 * Complex[0, -2] -> Complex[0, 2]; -1 * Times[-k, x] -> k x).
 */
static Expr* flip_sign(Expr* e) {
    Expr* args[2] = { expr_new_integer(-1), expr_copy(e) };
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), args, 2));
}

/*
 * even_fold / odd_fold:
 * Rewrite f[arg] as f[|arg|] (even) or -f[|arg|] (odd) when `arg` is
 * superficially negative (see expr_is_superficially_negative). Return
 * NULL otherwise. The caller's `res` is freed by evaluate_step after a
 * non-NULL return -- do NOT free it here.
 */
static Expr* even_fold(Expr* arg, const char* head_name) {
    if (!expr_is_superficially_negative(arg) && !expr_is_negated_sum(arg)) return NULL;
    Expr* neg = flip_sign(arg);
    Expr* inner_args[1] = { neg };
    return expr_new_function(expr_new_symbol(head_name), inner_args, 1);
}

static Expr* odd_fold(Expr* arg, const char* head_name) {
    if (!expr_is_superficially_negative(arg) && !expr_is_negated_sum(arg)) return NULL;
    Expr* neg = flip_sign(arg);
    Expr* inner_args[1] = { neg };
    Expr* inner = expr_new_function(expr_new_symbol(head_name), inner_args, 1);
    return make_times(expr_new_integer(-1), inner);
}

/*
 * peel_imaginary_unit:
 * If `arg` is of the form I*y (Complex[0, k] or Times[Complex[0, k], ...])
 * with k > 0, return a new evaluated expression equal to arg / I. Otherwise
 * NULL. Sign-extraction runs first, so k is always positive here.
 */
static Expr* peel_imaginary_unit(Expr* arg) {
    Expr* re; Expr* im;
    if (is_complex(arg, &re, &im)) {
        if (expr_numeric_sign(re) != 0) return NULL;
        if (expr_numeric_sign(im) <= 0) return NULL;
        return expr_copy(im);
    }
    if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_Times &&
        arg->data.function.arg_count > 0) {
        Expr* first = arg->data.function.args[0];
        Expr* fre; Expr* fim;
        if (!is_complex(first, &fre, &fim)) return NULL;
        if (expr_numeric_sign(fre) != 0) return NULL;
        if (expr_numeric_sign(fim) <= 0) return NULL;
        size_t n = arg->data.function.arg_count;
        if (n == 1) return expr_copy(fim);
        Expr** new_args = (Expr**)malloc(sizeof(Expr*) * n);
        new_args[0] = expr_copy(fim);
        for (size_t i = 1; i < n; i++) new_args[i] = expr_copy(arg->data.function.args[i]);
        Expr* t = expr_new_function(expr_new_symbol(SYM_Times), new_args, n);
        free(new_args);
        return eval_and_free(t);
    }
    return NULL;
}

/*
 * hyp_i_fold:
 * Rewrites hyperbolic-of-I*y using the bridge:
 *   Cosh[I y]  -> Cos[y]          Sech[I y]  -> Sec[y]
 *   Sinh[I y]  -> I Sin[y]        Csch[I y]  -> -I Csc[y]
 *   Tanh[I y]  -> I Tan[y]        Coth[I y]  -> -I Cot[y]
 * `counterpart` is the trig head to emit. `coeff_kind`: 0 = no prefix,
 * +1 = I, -1 = -I.
 */
static Expr* hyp_i_fold(Expr* arg, const char* counterpart, int coeff_kind) {
    Expr* y = peel_imaginary_unit(arg);
    if (!y) return NULL;
    Expr* a[1] = { y };
    Expr* inner = expr_new_function(expr_new_symbol(counterpart), a, 1);
    if (coeff_kind == 0) return inner;
    Expr* coeff = make_complex(expr_new_integer(0), expr_new_integer(coeff_kind));
    return make_times(coeff, inner);
}

/*
 * hyp_ipi_shift:
 * f[theta + k I Pi/2] for an integer k (a Plus argument whose one exact
 * I Pi-term is a multiple of I Pi/2) by the quarter-period identities, the
 * hyperbolic twin of trig_quarter_shift in trig.c:
 *   Sinh[x + I Pi/2] -> I Cosh[x]     Sinh[x + I Pi] -> -Sinh[x]
 *   Cosh[x + I Pi/2] -> I Sinh[x]     Cosh[x + I Pi] -> -Cosh[x]
 *   Tanh[x + I Pi/2] -> Coth[x]       Tanh[x + I Pi] -> Tanh[x]
 * (Sech, Csch, Coth as the reciprocals), and a period 2 I Pi drops out.
 * `head` is the calling head's name; NULL when no rewrite applies.  The
 * result is unevaluated: the evaluator finishes it.
 */
static Expr* hyp_ipi_shift(Expr* arg, const char* head) {
    if (arg->type != EXPR_FUNCTION || arg->data.function.head->type != EXPR_SYMBOL ||
        arg->data.function.head->data.symbol.name != SYM_Plus || arg->data.function.arg_count < 2)
        return NULL;
    size_t nargs = arg->data.function.arg_count;
    size_t pi_at = nargs;
    int64_t qn = 0, qd = 1;
    for (size_t i = 0; i < nargs; i++) {
        Expr* t = arg->data.function.args[i];
        if (t->type != EXPR_FUNCTION || t->data.function.head->type != EXPR_SYMBOL ||
            t->data.function.head->data.symbol.name != SYM_Times || t->data.function.arg_count != 2)
            continue;
        Expr* c = t->data.function.args[0];
        Expr* p = t->data.function.args[1];
        if (p->type != EXPR_SYMBOL || p->data.symbol.name != SYM_Pi) continue;
        Expr *re, *im;
        int64_t n, d;
        if (!is_complex(c, &re, &im) || !(re->type == EXPR_INTEGER && re->data.integer == 0) ||
            !is_rational(im, &n, &d))
            continue;
        if (pi_at != nargs) return NULL;          /* two I Pi terms: not canonical */
        pi_at = i; qn = n; qd = d;
    }
    if (pi_at == nargs || (qd != 1 && qd != 2)) return NULL;
    int64_t k = (qd == 1) ? (qn % 2) * 2 : (qn % 4);  /* shift = k I Pi/2 mod 2 I Pi */
    k = ((k % 4) + 4) % 4;

    /* Per head: result head and coefficient (re, im) for k = 0..3. */
    const char* to[4]; int cr[4], ci[4];
    const char* other;
    if (head == SYM_Sinh)      other = SYM_Cosh;
    else if (head == SYM_Cosh) other = SYM_Sinh;
    else if (head == SYM_Tanh) other = SYM_Coth;
    else if (head == SYM_Coth) other = SYM_Tanh;
    else if (head == SYM_Sech) other = SYM_Csch;
    else if (head == SYM_Csch) other = SYM_Sech;
    else return NULL;
    to[0] = head; to[1] = other; to[2] = head; to[3] = other;
    cr[0] = 1; ci[0] = 0;
    if (head == SYM_Sinh || head == SYM_Cosh) {
        cr[1] = 0; ci[1] = 1;  cr[2] = -1; ci[2] = 0;  cr[3] = 0; ci[3] = -1;
    } else if (head == SYM_Tanh || head == SYM_Coth) {
        cr[1] = 1; ci[1] = 0;  cr[2] = 1; ci[2] = 0;   cr[3] = 1; ci[3] = 0;
    } else {                                           /* Sech, Csch */
        cr[1] = 0; ci[1] = -1; cr[2] = -1; ci[2] = 0;  cr[3] = 0; ci[3] = 1;
    }

    Expr* theta;
    if (nargs == 2) {
        theta = expr_copy(arg->data.function.args[pi_at == 0 ? 1 : 0]);
    } else {
        Expr** rest = (Expr**)malloc((nargs - 1) * sizeof(Expr*));
        if (!rest) return NULL;
        size_t j = 0;
        for (size_t i = 0; i < nargs; i++)
            if (i != pi_at) rest[j++] = expr_copy(arg->data.function.args[i]);
        theta = expr_new_function(expr_new_symbol(SYM_Plus), rest, nargs - 1);
        free(rest);
    }
    Expr* inner_args[1] = { theta };
    Expr* out = expr_new_function(expr_new_symbol(to[k]), inner_args, 1);
    if (ci[k] != 0)
        out = make_times(make_complex(expr_new_integer(0), expr_new_integer(ci[k])), out);
    else if (cr[k] != 1)
        out = make_times(expr_new_integer(cr[k]), out);
    return out;
}

/*
 * try_simp_forward_of_inverse_hyp:
 * Universal forward-of-inverse identities for hyperbolic functions, mirroring
 * try_simp_forward_of_inverse in trig.c. `outer` is the forward head
 * ("Sinh","Cosh","Tanh",...), `arg` the body of that call. Returns the
 * rewritten Expr* on a hit, NULL otherwise. Identities follow the
 * principal-branch conventions:
 *   Sinh[ArcCosh[x]] -> Sqrt[x-1]*Sqrt[x+1]    (NB: not Sqrt[x^2-1])
 *   Cosh[ArcSinh[x]] -> Sqrt[1+x^2]
 *   Sinh[ArcTanh[x]] -> x/Sqrt[1-x^2]
 *   Cosh[ArcTanh[x]] -> 1/Sqrt[1-x^2]
 *   Tanh[ArcSinh[x]] -> x/Sqrt[1+x^2]
 *   Tanh[ArcCosh[x]] -> Sqrt[x-1]*Sqrt[x+1]/x
 *   Tanh[ArcCoth[x]] -> 1/x                    Coth[ArcTanh[x]] -> 1/x
 * The Sqrt[x-1]*Sqrt[x+1] form (rather than Sqrt[x^2-1]) is the
 * principal-branch identity Mathematica uses; the two forms differ on
 * the branch cut x in (-1,1) where Sqrt[x-1]*Sqrt[x+1] = i*Sqrt[1-x^2]
 * agrees with the Sinh[ArcCosh[x]] continuation but Sqrt[x^2-1] does not.
 */
static Expr* try_simp_forward_of_inverse_hyp(const char* outer, Expr* arg) {
    if (arg->type != EXPR_FUNCTION || arg->data.function.arg_count != 1) return NULL;
    if (!arg->data.function.head ||
        arg->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* inner = arg->data.function.head->data.symbol.name;
    Expr* x = arg->data.function.args[0];

    /* Coth, Sech, Csch of ArcSinh/ArcCosh/ArcTanh (Coth#4, Csch#5, Sech#3):
     * the reciprocal of Tanh, Cosh, Sinh of the same call, so the two
     * families agree on every branch.  Csch[ArcSinh[x]] = 1/x,
     * Sech[ArcSinh[x]] = 1/Sqrt[1 + x^2], Coth[ArcSinh[x]] = Sqrt[1 + x^2]/x. */
    if (inner == SYM_ArcSinh || inner == SYM_ArcCosh || inner == SYM_ArcTanh) {
        const char* fwd = strcmp(outer, "Coth") == 0 ? "Tanh"
                        : strcmp(outer, "Sech") == 0 ? "Cosh"
                        : strcmp(outer, "Csch") == 0 ? "Sinh" : NULL;
        if (fwd) {
            bool self = (inner == SYM_ArcSinh && fwd[0] == 'S') ||
                        (inner == SYM_ArcCosh && fwd[0] == 'C') ||
                        (inner == SYM_ArcTanh && fwd[0] == 'T');
            Expr* f = self ? expr_copy(x) : try_simp_forward_of_inverse_hyp(fwd, arg);
            if (!f) return NULL;
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ f, expr_new_integer(-1) }, 2));
        }
    }

    #define SQRT_OF(arg_e)                                                     \
        eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),              \
            (Expr*[]){ (arg_e), make_rational(1, 2) }, 2))
    #define X_SQ() \
        eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),              \
            (Expr*[]){ expr_copy(x), expr_new_integer(2) }, 2))
    #define ONE_PLUS_X_SQ() \
        eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),               \
            (Expr*[]){ expr_new_integer(1), X_SQ() }, 2))
    #define ONE_MINUS_X_SQ() \
        eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),               \
            (Expr*[]){ expr_new_integer(1),                                    \
                       eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), \
                           (Expr*[]){ expr_new_integer(-1), X_SQ() }, 2)) }, 2))
    #define X_PLUS_K(k) \
        eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),               \
            (Expr*[]){ expr_new_integer(k), expr_copy(x) }, 2))
    /* Sqrt[(x-1)(x+1)] expressed as Sqrt[x-1]*Sqrt[x+1] -- the principal-
     * branch form Mathematica returns for Sinh[ArcCosh[x]]. Storing it as
     * a product of two single-arg sqrts (rather than Sqrt[x^2-1]) preserves
     * the right branch cut and lets the assumption-aware rules in simp.c
     * collapse it cleanly when x > 1. */
    #define SQRT_X_MINUS_1_TIMES_SQRT_X_PLUS_1() \
        make_times(SQRT_OF(X_PLUS_K(-1)), SQRT_OF(X_PLUS_K(1)))

    if (strcmp(outer, "Sinh") == 0 && inner == SYM_ArcCosh) {
        return SQRT_X_MINUS_1_TIMES_SQRT_X_PLUS_1();
    }
    if (strcmp(outer, "Cosh") == 0 && inner == SYM_ArcSinh) {
        return SQRT_OF(ONE_PLUS_X_SQ());
    }
    if (strcmp(outer, "Sinh") == 0 && inner == SYM_ArcTanh) {
        Expr* den = SQRT_OF(ONE_MINUS_X_SQ());
        Expr* inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ den, expr_new_integer(-1) }, 2));
        return make_times(expr_copy(x), inv);
    }
    if (strcmp(outer, "Cosh") == 0 && inner == SYM_ArcTanh) {
        Expr* den = SQRT_OF(ONE_MINUS_X_SQ());
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ den, expr_new_integer(-1) }, 2));
    }
    if (strcmp(outer, "Tanh") == 0 && inner == SYM_ArcSinh) {
        Expr* den = SQRT_OF(ONE_PLUS_X_SQ());
        Expr* inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ den, expr_new_integer(-1) }, 2));
        return make_times(expr_copy(x), inv);
    }
    if (strcmp(outer, "Tanh") == 0 && inner == SYM_ArcCosh) {
        Expr* num = SQRT_X_MINUS_1_TIMES_SQRT_X_PLUS_1();
        Expr* inv_x = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_copy(x), expr_new_integer(-1) }, 2));
        return make_times(num, inv_x);
    }
    /* ArcCsch[x] = ArcSinh[1/x], ArcSech[x] = ArcCosh[1/x] on every sheet,
     * so Sinh[ArcCsch[x]] = Cosh[ArcSech[x]] = 1/x identically. */
    if ((strcmp(outer, "Tanh") == 0 && inner == SYM_ArcCoth) ||
        (strcmp(outer, "Coth") == 0 && inner == SYM_ArcTanh) ||
        (strcmp(outer, "Sinh") == 0 && inner == SYM_ArcCsch) ||
        (strcmp(outer, "Cosh") == 0 && inner == SYM_ArcSech)) {
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_copy(x), expr_new_integer(-1) }, 2));
    }

    #undef SQRT_OF
    #undef X_SQ
    #undef ONE_PLUS_X_SQ
    #undef ONE_MINUS_X_SQ
    #undef X_PLUS_K
    #undef SQRT_X_MINUS_1_TIMES_SQRT_X_PLUS_1
    return NULL;
}

/* Hyperbolic function of Log[a] (Tanh#4, Sech#4): with E^Log[a] = a,
 *   Sinh = (a - 1/a)/2      Cosh = (a + 1/a)/2      Tanh = (a^2 - 1)/(a^2 + 1)
 *   Csch = 2 a/(a^2 - 1)    Sech = 2 a/(a^2 + 1)    Coth = (a^2 + 1)/(a^2 - 1)
 * as in the reference (Tanh[Log[2]] = 3/5).  NULL unless arg is Log[a]. */
static Expr* hyp_of_log(const char* outer, Expr* arg) {
    if (!head_is(arg, SYM_Log) || arg->data.function.arg_count != 1) return NULL;
    Expr* a = arg->data.function.args[0];
    #define HPOW(b, k) expr_new_function(expr_new_symbol(SYM_Power), \
        (Expr*[]){ (b), expr_new_integer(k) }, 2)
    #define HPLUS(u, v) expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ (u), (v) }, 2)
    #define HTIMES(u, v) expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ (u), (v) }, 2)
    Expr* r = NULL;
    if (strcmp(outer, "Sinh") == 0 || strcmp(outer, "Cosh") == 0) {
        Expr* inv = HPOW(expr_copy(a), -1);
        if (outer[0] == 'S') inv = HTIMES(expr_new_integer(-1), inv);
        r = HTIMES(make_rational(1, 2), HPLUS(expr_copy(a), inv));
    } else {
        int top = 0, bot = 0;      /* numerator / denominator: a^2 + top, a^2 + bot; 0: 2 a */
        if (strcmp(outer, "Tanh") == 0) { top = -1; bot = 1; }
        else if (strcmp(outer, "Coth") == 0) { top = 1; bot = -1; }
        else if (strcmp(outer, "Sech") == 0) { top = 0; bot = 1; }
        else if (strcmp(outer, "Csch") == 0) { top = 0; bot = -1; }
        else return NULL;
        Expr* num = top ? HPLUS(expr_new_integer(top), HPOW(expr_copy(a), 2))
                        : HTIMES(expr_new_integer(2), expr_copy(a));
        Expr* den = HPLUS(expr_new_integer(bot), HPOW(expr_copy(a), 2));
        r = HTIMES(num, HPOW(den, -1));
    }
    #undef HPOW
    #undef HPLUS
    #undef HTIMES
    return eval_and_free(r);
}

/* If arg is a one-argument call whose head is `inverse_name`, return a deep
 * copy of its single argument; otherwise NULL. Folds the direct
 * hyperbolic forward/inverse identities (Sinh[ArcSinh[x]] -> x, etc.):
 * each ArcXh is a right inverse of Xh by construction, so the identity
 * holds over the complex numbers. The opposite direction is NOT folded
 * because those only reduce on each function's principal domain. */
static Expr* strip_inverse_call(Expr* arg, const char* inverse_name) {
    /* inverse_name is an interned SYM_* pointer: no string hash per call */
    if (head_is(arg, inverse_name) &&
        arg->data.function.arg_count == 1) {
        return expr_copy(arg->data.function.args[0]);
    }
    return NULL;
}

static bool is_minus_infinity(Expr* e) {
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 && 
        e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == SYM_Times) {
        Expr* a1 = e->data.function.args[0];
        Expr* a2 = e->data.function.args[1];
        if (a1->type == EXPR_INTEGER && a1->data.integer == -1 && is_infinity(a2)) return true;
        if (a2->type == EXPR_INTEGER && a2->data.integer == -1 && is_infinity(a1)) return true;
    }
    return false;
}

/* True for any flavour of infinite argument: Infinity, -Infinity,
 * ComplexInfinity, or DirectedInfinity[_]. The reciprocal inverse-hyperbolic
 * functions (ArcCoth, ArcSech, ArcCsch) all satisfy f[z] = g[1/z], and
 * 1/z -> 0 for every one of these, so f attains its value at 0 regardless of
 * the direction of approach. */
static bool is_any_infinity(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL &&
        (e->data.symbol.name == SYM_Infinity ||
         e->data.symbol.name == SYM_ComplexInfinity)) return true;
    if (is_minus_infinity(e)) return true;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_DirectedInfinity) return true;
    return false;
}

/* Builds the constant  s * I * Pi/2  (s = +1 or -1). Used for the
 * inverse-hyperbolic values at infinity that land on the imaginary axis:
 * ArcSech[oo] = I Pi/2, ArcTanh[Infinity] = -I Pi/2. */
static Expr* half_i_pi(int s) {
    return make_times(make_complex(expr_new_integer(0), expr_new_integer(s)),
                      make_times(make_rational(1, 2), expr_new_symbol(SYM_Pi)));
}

Expr* builtin_sinh(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Sinh", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Sinh", arg); if (r) return r; }
#ifdef USE_MPFR
    /* Sinh[I y] = I Sin[y]: the zero real part stays exact */
    { Expr* ax = numeric_mpfr_imag_axis(arg, "Sin"); if (ax) return ax; }
#endif

    { Expr* inv = strip_inverse_call(arg, SYM_ArcSinh); if (inv) return inv; }
    { Expr* f = hyp_of_log("Sinh", arg); if (f) return f; }

    // Sinh[ArcCosh[x]] -> Sqrt[x-1]*Sqrt[x+1], Sinh[ArcTanh[x]] -> x/Sqrt[1-x^2]
    { Expr* f = try_simp_forward_of_inverse_hyp("Sinh", arg); if (f) return f; }

    // Sinh is odd: Sinh[-x] -> -Sinh[x]
    { Expr* f = odd_fold(arg, "Sinh"); if (f) return f; }
    { Expr* f = hyp_ipi_shift(arg, SYM_Sinh); if (f) return f; }

    // Sinh[I y] -> I Sin[y]
    { Expr* f = hyp_i_fold(arg, "Sin", +1); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_integer(0);
    if (is_infinity(arg)) return expr_new_symbol(SYM_Infinity);
    if (is_minus_infinity(arg)) {
        Expr* args[2] = { expr_new_integer(-1), expr_new_symbol(SYM_Infinity) };
        return expr_new_function(expr_new_symbol(SYM_Times), args, 2);
    }

#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_sinh);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_sinh);
        if (r) return r;
    }
#endif
    double complex c;
    bool inexact = false;
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = mth_sinh_machine_z(c);
        if (cimag(c) == 0.0) return numeric_machine_real_or_promote(creal(s), creal(c), res);
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_cosh(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Cosh", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Cosh", arg); if (r) return r; }

    { Expr* inv = strip_inverse_call(arg, SYM_ArcCosh); if (inv) return inv; }
    { Expr* f = hyp_of_log("Cosh", arg); if (f) return f; }

    // Cosh[ArcSinh[x]] -> Sqrt[1+x^2], Cosh[ArcTanh[x]] -> 1/Sqrt[1-x^2]
    { Expr* f = try_simp_forward_of_inverse_hyp("Cosh", arg); if (f) return f; }

    // Cosh is even: Cosh[-x] -> Cosh[x]
    { Expr* f = even_fold(arg, "Cosh"); if (f) return f; }
    { Expr* f = hyp_ipi_shift(arg, SYM_Cosh); if (f) return f; }

    // Cosh[I y] -> Cos[y]
    { Expr* f = hyp_i_fold(arg, "Cos", 0); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_integer(1);
    if (is_infinity(arg) || is_minus_infinity(arg)) return expr_new_symbol(SYM_Infinity);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_cosh);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_cosh);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = mth_cosh_machine_z(c);
        if (cimag(c) == 0.0) return numeric_machine_real_or_promote(creal(s), creal(c), res);
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_tanh(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Tanh", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Tanh", arg); if (r) return r; }
#ifdef USE_MPFR
    /* Tanh[I y] = I Tan[y]: the zero real part stays exact */
    { Expr* ax = numeric_mpfr_imag_axis(arg, "Tan"); if (ax) return ax; }
#endif

    { Expr* inv = strip_inverse_call(arg, SYM_ArcTanh); if (inv) return inv; }
    { Expr* f = hyp_of_log("Tanh", arg); if (f) return f; }

    // Tanh[ArcSinh[x]] -> x/Sqrt[1+x^2], Tanh[ArcCosh[x]] -> Sqrt[x-1]*Sqrt[x+1]/x,
    // Tanh[ArcCoth[x]] -> 1/x.
    { Expr* f = try_simp_forward_of_inverse_hyp("Tanh", arg); if (f) return f; }

    // Tanh is odd: Tanh[-x] -> -Tanh[x]
    { Expr* f = odd_fold(arg, "Tanh"); if (f) return f; }
    { Expr* f = hyp_ipi_shift(arg, SYM_Tanh); if (f) return f; }

    // Tanh[I y] -> I Tan[y]
    { Expr* f = hyp_i_fold(arg, "Tan", +1); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_integer(0);
    if (is_infinity(arg)) return expr_new_integer(1);
    if (is_minus_infinity(arg)) return expr_new_integer(-1);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_tanh);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_tanh);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = mth_tanh_machine_z(c);
        if (cimag(c) == 0.0) return expr_new_real(creal(s));
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_coth(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Coth", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Coth", arg); if (r) return r; }

    { Expr* inv = strip_inverse_call(arg, SYM_ArcCoth); if (inv) return inv; }
    { Expr* f = hyp_of_log("Coth", arg); if (f) return f; }

    // Coth[ArcTanh[x]] -> 1/x
    { Expr* f = try_simp_forward_of_inverse_hyp("Coth", arg); if (f) return f; }

    // Coth is odd: Coth[-x] -> -Coth[x]
    { Expr* f = odd_fold(arg, "Coth"); if (f) return f; }
    { Expr* f = hyp_ipi_shift(arg, SYM_Coth); if (f) return f; }

    // Coth[I y] -> -I Cot[y]
    { Expr* f = hyp_i_fold(arg, "Cot", -1); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_symbol(SYM_ComplexInfinity);
    if (is_infinity(arg)) return expr_new_integer(1);
    if (is_minus_infinity(arg)) return expr_new_integer(-1);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_coth);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_coth);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = mth_coth_machine_z(c);
        if (cimag(c) == 0.0) return expr_new_real(creal(s));
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_sech(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Sech", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Sech", arg); if (r) return r; }

    { Expr* inv = strip_inverse_call(arg, SYM_ArcSech); if (inv) return inv; }
    { Expr* f = hyp_of_log("Sech", arg); if (f) return f; }

    { Expr* f = try_simp_forward_of_inverse_hyp("Sech", arg); if (f) return f; }

    // Sech is even: Sech[-x] -> Sech[x]
    { Expr* f = even_fold(arg, "Sech"); if (f) return f; }
    { Expr* f = hyp_ipi_shift(arg, SYM_Sech); if (f) return f; }

    // Sech[I y] -> Sec[y]
    { Expr* f = hyp_i_fold(arg, "Sec", 0); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_integer(1);
    if (is_infinity(arg) || is_minus_infinity(arg)) return expr_new_integer(0);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_sech);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_sech);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = mth_sech_machine_z(c);
        if (cimag(c) == 0.0) return numeric_machine_real_or_promote(creal(s), creal(c), res);
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_csch(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("Csch", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("Csch", arg); if (r) return r; }

    { Expr* inv = strip_inverse_call(arg, SYM_ArcCsch); if (inv) return inv; }
    { Expr* f = hyp_of_log("Csch", arg); if (f) return f; }

    { Expr* f = try_simp_forward_of_inverse_hyp("Csch", arg); if (f) return f; }

    // Csch is odd: Csch[-x] -> -Csch[x]
    { Expr* f = odd_fold(arg, "Csch"); if (f) return f; }
    { Expr* f = hyp_ipi_shift(arg, SYM_Csch); if (f) return f; }

    // Csch[I y] -> -I Csc[y]
    { Expr* f = hyp_i_fold(arg, "Csc", -1); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_symbol(SYM_ComplexInfinity);
    if (is_infinity(arg) || is_minus_infinity(arg)) return expr_new_integer(0);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_csch);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_csch);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = mth_csch_machine_z(c);
        if (cimag(c) == 0.0) return numeric_machine_real_or_promote(creal(s), creal(c), res);
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_arcsinh(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("ArcSinh", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("ArcSinh", arg); if (r) return r; }

    // ArcSinh is odd: ArcSinh[-x] -> -ArcSinh[x]
    { Expr* f = odd_fold(arg, "ArcSinh"); if (f) return f; }

    // ArcSinh[I y] -> I ArcSin[y]  (principal-branch identity)
    { Expr* f = hyp_i_fold(arg, "ArcSin", +1); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_integer(0);
    if (is_infinity(arg)) return expr_new_symbol(SYM_Infinity);
    // ArcSinh grows without bound; a directionless infinite argument maps to
    // ComplexInfinity (magnitude infinite, direction undefined).
    if (arg->type == EXPR_SYMBOL && arg->data.symbol.name == SYM_ComplexInfinity)
        return expr_new_symbol(SYM_ComplexInfinity);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_asinh);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_asinh);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = mth_asinh_machine_z(c);   /* asinh for real c (G4) */
        if (cimag(c) == 0.0) return expr_new_real(creal(s));
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_arccosh(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("ArcCosh", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("ArcCosh", arg); if (r) return r; }
    
    if (arg->type == EXPR_INTEGER && arg->data.integer == 1) return expr_new_integer(0);
    /* ArcCosh[x] = I ArcCos[x] on -1 <= x < 1 (principal branches): an exact
     * x there with an exact ArcCos value folds -- ArcCosh[0] = I Pi/2,
     * ArcCosh[-1] = I Pi, ArcCosh[1/2] = I Pi/3 (audit ArcCosh#1). */
    {
        double xv = 0.0;
        bool exact_real = false;
        if (!arg_is_inexact(arg) && expr_is_numeric_quantity(arg)) {
            if (numeric_machine_value(arg, &xv)) exact_real = true;
            else {
                Expr* nv = numericalize_machine_unplanned(arg);
                if (nv && nv->type == EXPR_REAL) { xv = nv->data.real; exact_real = true; }
                if (nv) expr_free(nv);
            }
        }
        if (exact_real && xv >= -1.0 && xv < 1.0 - 1e-12) {
            Expr* ac = eval_and_free(expr_new_function(expr_new_symbol(SYM_ArcCos),
                                                       (Expr*[]){ expr_copy(arg) }, 1));
            if (ac && !head_is(ac, SYM_ArcCos))
                return make_times(make_complex(expr_new_integer(0), expr_new_integer(1)), ac);
            if (ac) expr_free(ac);
        }
    }
    if (is_infinity(arg)) return expr_new_symbol(SYM_Infinity);
    // ArcCosh grows without bound; a directionless infinite argument maps to
    // ComplexInfinity.
    if (arg->type == EXPR_SYMBOL && arg->data.symbol.name == SYM_ComplexInfinity)
        return expr_new_symbol(SYM_ComplexInfinity);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    /* ArcCosh[x] = I ArcCos[x] for a real -1 <= x < 1: the real part is an
     * exact 0 (the complex kernel left an inexact one, and at 70 digits a
     * stray -3.9*10^-90 for ArcCosh[1/2]) */
    if (arg->type == EXPR_MPFR && mpfr_cmp_si(arg->data.mpfr, -1) >= 0
        && mpfr_cmp_ui(arg->data.mpfr, 1) < 0) {
        Expr* v = expr_new_mpfr_bits(mpfr_get_prec(arg->data.mpfr));
        mpfr_acos(v->data.mpfr, arg->data.mpfr, MPFR_RNDN);
        return make_complex(expr_new_integer(0), v);
    }
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_acosh);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_acosh);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = cacosh(c);
        if (cimag(c) == 0.0 && creal(c) >= 1.0) return expr_new_real(creal(s));
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_arctanh(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("ArcTanh", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("ArcTanh", arg); if (r) return r; }

    // ArcTanh is odd: ArcTanh[-x] -> -ArcTanh[x]
    { Expr* f = odd_fold(arg, "ArcTanh"); if (f) return f; }

    // ArcTanh[I y] -> I ArcTan[y]
    { Expr* f = hyp_i_fold(arg, "ArcTan", +1); if (f) return f; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_integer(0);
    /* ArcTanh[1] = Infinity (a genuine pole).  ArcTanh[-1] is reached as
     * -ArcTanh[1] via the odd fold above, giving -Infinity. */
    if (arg->type == EXPR_INTEGER && arg->data.integer == 1)
        return expr_new_symbol(SYM_Infinity);
    /* ArcTanh[Infinity] = -I Pi/2 (real part vanishes, imaginary -> -Pi/2).
     * ArcTanh[-Infinity] = +I Pi/2 is reached via the odd fold above.
     * ComplexInfinity / DirectedInfinity are left unevaluated: the value
     * (+/- I Pi/2) depends on the direction of approach. */
    if (is_infinity(arg)) return half_i_pi(-1);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_atanh);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_atanh);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = catanh(c);
        if (cimag(c) == 0.0 && creal(c) > -1.0 && creal(c) < 1.0) return expr_new_real(creal(s));
        double im = cimag(s);
        /* C99 catanh(x+0i) for x>1 lands on the +iPi/2 side of the branch cut;
         * Mathematica uses -iPi/2. The x<-1 cut already agrees. */
        if (cimag(c) == 0.0 && creal(c) > 1.0) im = -im;
        return make_complex(expr_new_real(creal(s)), expr_new_real(im));
    }
    return NULL;
}

Expr* builtin_arccoth(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("ArcCoth", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("ArcCoth", arg); if (r) return r; }

    // ArcCoth is odd: ArcCoth[-x] -> -ArcCoth[x]
    { Expr* f = odd_fold(arg, "ArcCoth"); if (f) return f; }

    // ArcCoth[I y] -> -I ArcCot[y]
    { Expr* f = hyp_i_fold(arg, "ArcCot", -1); if (f) return f; }

    /* ArcCoth[z] = ArcTanh[1/z] -> ArcTanh[0] = 0 for every infinite z. */
    if (is_any_infinity(arg)) return expr_new_integer(0);
    /* ArcCoth[1] = Infinity (a genuine pole).  ArcCoth[-1] is reached as
     * -ArcCoth[1] via the odd fold above, giving -Infinity. */
    if (arg->type == EXPR_INTEGER && arg->data.integer == 1)
        return expr_new_symbol(SYM_Infinity);
    /* ArcCoth[0] = ArcTanh[1/0]: the principal value I Pi/2, the limit the
     * machine ArcCoth[0.] = 0. + 1.5708 I takes (audit ArcCoth#1). */
    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return half_i_pi(+1);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_atanh_recip_op);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_acoth);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        double complex s = catanh(1.0 / c);
        if (cimag(c) == 0.0 && (creal(c) > 1.0 || creal(c) < -1.0)) return expr_new_real(creal(s));
        double im = cimag(s);
        /* The same branch-cut correction ArcTanh carries: for real
         * 0 < x < 1 the reciprocal lands on the (1, inf) cut, where C99
         * catanh takes the +iPi/2 side and Mathematica the -iPi/2 side.
         * Without this the machine path contradicted the MPFR path. */
        if (cimag(c) == 0.0 && creal(c) != 0.0 && fabs(creal(c)) < 1.0) im = -im;
        return make_complex(expr_new_real(creal(s)), expr_new_real(im));
    }
    return NULL;
}

static bool hyp_mentions_head(const Expr* e, const char* h) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hyp_mentions_head(e->data.function.args[i], h)) return true;
    return false;
}

Expr* builtin_arcsech(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("ArcSech", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("ArcSech", arg); if (r) return r; }

    if (arg->type == EXPR_INTEGER && arg->data.integer == 1) return expr_new_integer(0);
    /* ArcSech[0]: ArcCosh[1/z] ~ Log[2/z], whose real part grows without
     * bound while the imaginary part stays bounded -- Infinity (ArcSech#2). */
    if (arg->type == EXPR_INTEGER && arg->data.integer == 0) return expr_new_symbol(SYM_Infinity);
    /* ArcSech[z] = ArcCosh[1/z] -> ArcCosh[0] = I Pi/2 for every infinite z. */
    if (is_any_infinity(arg)) return half_i_pi(+1);
    /* ArcSech#3: an exact rational z at which ArcCosh[1/z] has an exact value
     * (ArcSech[-1] = I Pi, ArcSech[2] = I Pi/3, ArcSech[-2] = 2 I Pi/3), and
     * likewise an exact algebraic z, as the reference does (ArcSech[Sqrt[2]] =
     * I Pi/4, ArcSech[2/Sqrt[3]] = I Pi/6, ArcSech[-Sqrt[2]] = 3 I Pi/4). */
    if (arg->type == EXPR_INTEGER || head_is(arg, SYM_Rational) ||
        (arg->type == EXPR_FUNCTION && !arg_is_inexact(arg) && expr_is_numeric_quantity(arg))) {
        Expr* ac = eval_and_free(expr_new_function(expr_new_symbol(SYM_ArcCosh),
                       (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power),
                                      (Expr*[]){ expr_copy(arg), expr_new_integer(-1) }, 2) }, 1));
        if (ac && !hyp_mentions_head(ac, SYM_ArcCosh)) return ac;
        if (ac) expr_free(ac);
    }

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_acosh_recip_op);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_asech);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        /* for real c take 1/c REAL (+0 i): complex 1/(c + 0 i) with c < 0 carries
         * a negative-zero imaginary part and cacosh then lands on the lower side
         * of its cut, contradicting ArcCosh[1/c] and the MPFR path (G-core-5) */
        double complex s = cimag(c) == 0.0 ? cacosh((1.0 / creal(c)) + 0.0 * I) : cacosh(1.0 / c);
        if (cimag(c) == 0.0 && creal(c) > 0.0 && creal(c) <= 1.0) return expr_new_real(creal(s));
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}

Expr* builtin_arccsch(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1)
        return builtin_arg_error("ArcCsch", res->data.function.arg_count, 1, 1);
    Expr* arg = res->data.function.args[0];

    if (is_interval(arg)) { Expr* r = interval_apply_function("ArcCsch", arg); if (r) return r; }

    // ArcCsch is odd: ArcCsch[-x] -> -ArcCsch[x]
    { Expr* f = odd_fold(arg, "ArcCsch"); if (f) return f; }

    // ArcCsch[I y] -> -I ArcCsc[y]
    { Expr* f = hyp_i_fold(arg, "ArcCsc", -1); if (f) return f; }

    /* ArcCsch[z] = ArcSinh[1/z] -> ArcSinh[0] = 0 for every infinite z. */
    if (is_any_infinity(arg)) return expr_new_integer(0);
    /* ArcCsch[0]: ArcSinh of an infinity of every direction (ArcCsch#1). */
    if (arg->type == EXPR_INTEGER && arg->data.integer == 0)
        return expr_new_symbol(SYM_ComplexInfinity);

    double complex c;
    bool inexact = false;
#ifdef USE_MPFR
    if (numeric_expr_is_mpfr(arg)) {
        Expr* r = numeric_mpfr_apply_unary(arg, 0, mpfr_asinh_recip_op);
        if (r) return r;
        r = numeric_mpfr_apply_complex_unary(arg, 0, mpfr_complex_acsch);
        if (r) return r;
    }
#endif
    if (get_approx(arg, &c, &inexact) && inexact) {
        /* asinh(1/x) for real x != 0, as the kernel (mth_machine_elem.h) */
        double complex s = (cimag(c) == 0.0 && creal(c) == 0.0) ? casinh(1.0 / c)
                                                                : mth_acsch_machine_z(c);
        if (cimag(c) == 0.0 && creal(c) != 0.0) return expr_new_real(creal(s));
        return make_complex(expr_new_real(creal(s)), expr_new_real(cimag(s)));
    }
    return NULL;
}
