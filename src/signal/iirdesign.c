/* iirdesign.c — analog IIR filter design (WL heads) and its digital uses.
 *
 *   ButterworthFilterModel[spec(, s)]   Chebyshev1FilterModel   Chebyshev2FilterModel
 *   EllipticFilterModel[spec(, s)]      BesselFilterModel
 *       spec = n | {n, wc} | {"Lowpass" | "Highpass", n, wc}
 *            | {"Bandpass" | "Bandstop", n, {w1, w2}}
 *            | {"Lowpass", {wp, ws}, {ap, as}}  | {"Highpass", {ws, wp}, {as, ap}}
 *            | {"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}}
 *            | {"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}}      (attenuations in dB)
 *     gives an analog TransferFunctionModel. As in WL, wc is the -3 dB
 *     frequency of every family: Chebyshev I and elliptic designs have a
 *     3.0103 dB (epsilon = 1) passband ripple, Chebyshev II and elliptic a
 *     stopband gain of 1 - 1/Sqrt[2] (20 Log10[2 + Sqrt[2]] dB), the Chebyshev
 *     II stopband edge sits where the response is -3 dB at wc, and the Bessel
 *     design is normalised in magnitude (scipy norm='mag'). The specification
 *     forms choose the least order that meets the attenuations (scipy buttord,
 *     cheb1ord, cheb2ord, ellipord: passband met exactly; WL's bandstop forms
 *     centre the band on the stopband edges). Results are factored into real
 *     linear and quadratic factors, machine numbers; WL's own answers have
 *     complex linear factors and, for odd orders of the ripple families, a DC
 *     gain of -1 where these have +1.
 *
 *   NotchFilterModel[{w0, Q}(, z)], PeakFilterModel[{w0, Q}(, z)]   (new; iirnotch, iirpeak)
 *   CombFilterModel[{w0, Q}(, z)], CombFilterModel[{"Peak", w0, Q}(, z)]   (new; iircomb)
 *       second-order (comb: order 2 Pi/w0) digital designs, w0 in radians per
 *       sample, SamplingPeriod -> 1.
 *   ToSecondOrderSections[sys]   (new; tf2sos / zpk2sos)  a discrete model as
 *       SecondOrderSections[m, SamplingPeriod -> tau], scipy's pairing.
 *   Decimate[x, q(, n), Method -> "IIR" | "FIR"]   (new; scipy decimate)
 *       zero-phase anti-alias filtering (Chebyshev I order 8, 0.05 dB, cutoff
 *       0.8/q by default; or a Hamming FIR of order 20 q) and every q-th sample.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_design.h"
#include "sig_iirdesign.h"
#include "sig_poly.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "symtab.h"
#include "message.h"
#include "options.h"
#include "parse.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef enum { F_BUTTER, F_CHEBY1, F_CHEBY2, F_ELLIP, F_BESSEL } Fam;
typedef enum { T_LOW, T_HIGH, T_BP, T_BS } FType;

static const char* fam_head(Fam f) {
    static const char* h[] = { "ButterworthFilterModel", "Chebyshev1FilterModel",
        "Chebyshev2FilterModel", "EllipticFilterModel", "BesselFilterModel" };
    return h[f];
}

typedef struct {
    FType  t;
    bool   by_order;
    int    n;
    double w[2];          /* wc, or {w1, w2} */
    double f[4];          /* specification frequencies in WL's order */
    double att[2];        /* WL's order */
} Spec;

static bool head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, h) == 0;
}
static bool is_list(const Expr* e) { return head_is(e, SYM_List); }

static bool get_order(const Expr* e, int* n) {
    double d;
    if (!sig_scalar_real(e, &d) || d < 1.0 || d > 200.0 || d != floor(d)) return false;
    *n = (int)d;
    return true;
}

static bool pos_real(const Expr* e, double* v) { return sig_scalar_real(e, v) && *v > 0.0; }

static bool parse_spec(const Expr* e, Spec* sp) {
    memset(sp, 0, sizeof *sp);
    sp->by_order = true;
    sp->w[0] = 1.0;
    if (!is_list(e)) return get_order(e, &sp->n);
    size_t na = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if (na == 2 && a[0]->type != EXPR_STRING)
        return get_order(a[0], &sp->n) && pos_real(a[1], &sp->w[0]);
    if (na != 3 || a[0]->type != EXPR_STRING) return false;
    const char* ty = a[0]->data.string;
    if (strcmp(ty, "Lowpass") == 0) sp->t = T_LOW;
    else if (strcmp(ty, "Highpass") == 0) sp->t = T_HIGH;
    else if (strcmp(ty, "Bandpass") == 0) sp->t = T_BP;
    else if (strcmp(ty, "Bandstop") == 0) sp->t = T_BS;
    else return false;
    bool band = sp->t == T_BP || sp->t == T_BS;
    if (!is_list(a[1])) {
        if (!get_order(a[1], &sp->n)) return false;
        if (!band) return pos_real(a[2], &sp->w[0]);
        return is_list(a[2]) && a[2]->data.function.arg_count == 2
            && pos_real(a[2]->data.function.args[0], &sp->w[0])
            && pos_real(a[2]->data.function.args[1], &sp->w[1]) && sp->w[0] < sp->w[1];
    }
    /* specification form */
    sp->by_order = false;
    size_t nf = band ? 4 : 2;
    if (a[1]->data.function.arg_count != nf || !is_list(a[2]) || a[2]->data.function.arg_count != 2)
        return false;
    for (size_t j = 0; j < nf; j++) {
        if (!pos_real(a[1]->data.function.args[j], &sp->f[j])) return false;
        if (j > 0 && !(sp->f[j] > sp->f[j - 1])) return false;
    }
    for (int j = 0; j < 2; j++)
        if (!pos_real(a[2]->data.function.args[j], &sp->att[j])) return false;
    return true;
}

/* ---- design ------------------------------------------------------------------ */

static const double RP_DEF = 3.010299956639812;   /* 10 Log10[2] */
#define RS_DEF (20.0 * log10(2.0 + sqrt(2.0)))          /* stopband gain 1 - 1/Sqrt[2] */

static double gfac(double db) { return pow(10.0, 0.1 * db); }

/* the prototype of order n with its natural cutoff, rp / rs in dB */
static bool proto(Fam fam, int n, double rp, double rs, SigZPK* f) {
    switch (fam) {
        case F_BUTTER: return sig_buttap(n, f);
        case F_CHEBY1: return sig_cheb1ap(n, rp, f);
        case F_CHEBY2: return sig_cheb2ap(n, rs, f);
        case F_ELLIP:  return sig_ellipap(n, rp, rs, f);
        case F_BESSEL: return sig_besselap(n, f);
    }
    return false;
}

static bool band(SigZPK* f, FType t, double w0, double w1) {
    switch (t) {
        case T_LOW:  return sig_lp2lp(f, w0);
        case T_HIGH: return sig_lp2hp(f, w0);
        case T_BP:   return sig_lp2bp(f, sqrt(w0 * w1), w1 - w0);
        case T_BS:   return sig_lp2bs(f, sqrt(w0 * w1), w1 - w0);
    }
    return false;
}

static bool design_order(Fam fam, const Spec* sp, SigZPK* f) {
    if (!proto(fam, sp->n, RP_DEF, RS_DEF, f)) return false;
    if (fam == F_CHEBY2) {
        /* move the -3 dB point to 1: T_n(ws) = 1/eps_s */
        double ie = sqrt(gfac(RS_DEF) - 1.0);
        sig_lp2lp(f, cosh(acosh(ie) / sp->n));
    }
    double w0 = sp->w[0], w1 = sp->w[1];
    return band(f, sp->t, w0, w1);
}

static bool design_spec(Fam fam, const Spec* sp, SigZPK* f, int* order) {
    double wp[2] = { 0.0, 0.0 }, ws[2] = { 0.0, 0.0 }, ap, as;
    switch (sp->t) {
        case T_LOW:  wp[0] = sp->f[0]; ws[0] = sp->f[1]; ap = sp->att[0]; as = sp->att[1]; break;
        case T_HIGH: ws[0] = sp->f[0]; wp[0] = sp->f[1]; as = sp->att[0]; ap = sp->att[1]; break;
        case T_BP:   ws[0] = sp->f[0]; wp[0] = sp->f[1]; wp[1] = sp->f[2]; ws[1] = sp->f[3];
                     as = sp->att[0]; ap = sp->att[1]; break;
        default:     wp[0] = sp->f[0]; ws[0] = sp->f[1]; ws[1] = sp->f[2]; wp[1] = sp->f[3];
                     ap = sp->att[0]; as = sp->att[1]; break;
    }
    if (!(as > ap)) return false;
    double GS = gfac(as), GP = gfac(ap);
    double nat, bsw0 = 0.0, bsbw = 0.0;
    switch (sp->t) {
        case T_LOW:  nat = ws[0] / wp[0]; break;
        case T_HIGH: nat = wp[0] / ws[0]; break;
        case T_BP: {
            double pp = wp[0] * wp[1], d = wp[0] - wp[1];
            double n1 = fabs((ws[0] * ws[0] - pp) / (ws[0] * d));
            double n2 = fabs((ws[1] * ws[1] - pp) / (ws[1] * d));
            nat = n1 < n2 ? n1 : n2;
            break;
        }
        default: {
            bsw0 = ws[0] * ws[1];
            double b1 = fabs((bsw0 - wp[0] * wp[0]) / wp[0]);
            double b2 = fabs((bsw0 - wp[1] * wp[1]) / wp[1]);
            bsbw = b1 < b2 ? b1 : b2;
            nat = bsbw / (ws[1] - ws[0]);
            bsw0 = sqrt(bsw0);
            break;
        }
    }
    if (!(nat > 1.0)) return false;
    int ord;
    if (fam == F_BUTTER) {
        ord = (int)ceil(log10((GS - 1.0) / (GP - 1.0)) / (2.0 * log10(nat)));
    } else if (fam == F_CHEBY1 || fam == F_CHEBY2) {
        ord = (int)ceil(acosh(sqrt((GS - 1.0) / (GP - 1.0))) / acosh(nat));
    } else if (fam == F_ELLIP) {
        double arg1 = sqrt((GP - 1.0) / (GS - 1.0)), arg0 = 1.0 / nat;
        double d0 = sig_ellipk(arg0 * arg0), d0p = sig_ellipk(1.0 - arg0 * arg0);
        double d1 = sig_ellipk(arg1 * arg1), d1p = sig_ellipk(1.0 - arg1 * arg1);
        ord = (int)ceil(d0 * d1p / (d0p * d1));
    } else {
        return false;
    }
    if (ord < 1) ord = 1;
    if (ord > 200) return false;
    *order = ord;
    if (!proto(fam, ord, ap, as, f)) return false;
    if (fam == F_BUTTER) {
        double W0 = pow(GP - 1.0, -1.0 / (2.0 * ord));
        switch (sp->t) {
            case T_LOW:  return sig_lp2lp(f, W0 * wp[0]);
            case T_HIGH: return sig_lp2hp(f, wp[0] / W0);
            case T_BP: {
                /* scipy buttord, filter_type 4 (pass) */
                double d = wp[1] - wp[0], pp = wp[0] * wp[1];
                double a = fabs(W0 * d / 2.0 + sqrt(W0 * W0 / 4.0 * d * d + pp));
                double b = fabs(-W0 * d / 2.0 + sqrt(W0 * W0 / 4.0 * d * d + pp));
                double lo = a < b ? a : b, hi = a < b ? b : a;
                return band(f, T_BP, lo, hi);
            }
            default: {
                double Ws = nat / pow(GS - 1.0, 1.0 / (2.0 * ord));
                return sig_lp2bs(f, bsw0, bsbw / Ws);
            }
        }
    }
    if (fam == F_CHEBY2) {
        double nf = 1.0 / cosh(1.0 / ord * acosh(sqrt((GS - 1.0) / (GP - 1.0))));
        switch (sp->t) {
            case T_LOW:  return sig_lp2lp(f, wp[0] / nf);
            case T_HIGH: return sig_lp2hp(f, wp[0] * nf);
            case T_BP: {
                /* scipy cheb2ord, filter_type 4 (pass) */
                double n0 = 1.0 / (2.0 * nf) * (wp[0] - wp[1])
                          + sqrt((wp[1] - wp[0]) * (wp[1] - wp[0]) / (4.0 * nf * nf) + wp[1] * wp[0]);
                double n1 = wp[1] * wp[0] / n0;
                double lo = n0 < n1 ? n0 : n1, hi = n0 < n1 ? n1 : n0;
                return band(f, T_BP, lo, hi);
            }
            default: return sig_lp2bs(f, bsw0, bsbw / nat);
        }
    }
    /* Chebyshev I and elliptic: the passband edge is the prototype's 1 */
    switch (sp->t) {
        case T_LOW:  return sig_lp2lp(f, wp[0]);
        case T_HIGH: return sig_lp2hp(f, wp[0]);
        case T_BP:   return band(f, T_BP, wp[0], wp[1]);
        default:     return sig_lp2bs(f, bsw0, bsbw);
    }
}

/* ---- model expressions ---------------------------------------------------------- */

/* prod of real factors of the roots v (n complex values) in var, or NULL for none */
static Expr* factors(const double* v, int64_t n, const Expr* var, size_t* count, Expr*** out) {
    (void)count; (void)out;
    bool* used = calloc((size_t)(n > 0 ? n : 1), sizeof(bool));
    Expr** fs = malloc((size_t)(n > 0 ? n : 1) * sizeof(Expr*));
    size_t nf = 0;
    for (int64_t j = 0; j < n; j++) {
        if (used[j]) continue;
        double re = v[2*j], im = v[2*j+1], mag = hypot(re, im);
        used[j] = true;
        if (fabs(im) <= 1e-12 * mag || mag == 0.0) {
            if (re == 0.0) fs[nf++] = expr_copy((Expr*)var);
            else fs[nf++] = expr_new_function(expr_new_symbol(SYM_Plus),
                                (Expr*[]){ expr_new_real(-re), expr_copy((Expr*)var) }, 2);
            continue;
        }
        /* the partner: the nearest unused root to the conjugate */
        int64_t best = -1;
        double bd = INFINITY;
        for (int64_t k = j + 1; k < n; k++) {
            if (used[k]) continue;
            double d = hypot(v[2*k] - re, v[2*k+1] + im);
            if (d < bd) { bd = d; best = k; }
        }
        double pr = re, pi_ = im;
        if (best >= 0 && bd <= 1e-8 * mag) {
            used[best] = true;
            pr = (re + v[2*best]) / 2.0;
            pi_ = (im - v[2*best+1]) / 2.0;
        }
        Expr* sq = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy((Expr*)var), expr_new_integer(2) }, 2);
        Expr* lin = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(-2.0 * pr), expr_copy((Expr*)var) }, 2);
        fs[nf++] = expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ expr_new_real(pr * pr + pi_ * pi_), lin, sq }, 3);
    }
    free(used);
    Expr* r = expr_new_function(expr_new_symbol(SYM_Times), fs, nf);
    free(fs);
    return r;
}

static Expr* wrap2(Expr* e) {
    Expr* inner = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ e }, 1);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ inner }, 1);
}

static Expr* model(Expr* num, Expr* den, Expr* var, double tau) {
    num = eval_and_free(num);
    den = eval_and_free(den);
    Expr* pair = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ wrap2(num), wrap2(den) }, 2);
    if (tau > 0.0) {
        Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
            expr_new_symbol("SamplingPeriod"), tau == 1.0 ? expr_new_integer(1) : expr_new_real(tau) }, 2);
        return expr_new_function(expr_new_symbol("TransferFunctionModel"), (Expr*[]){ pair, var, rule }, 3);
    }
    return expr_new_function(expr_new_symbol("TransferFunctionModel"), (Expr*[]){ pair, var }, 2);
}

static Expr* model_from_zpk(const SigZPK* f, Expr* var) {
    Expr* nz = factors(f->z, f->nz, var, NULL, NULL);
    Expr* num = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(f->k), nz }, 2);
    Expr* den = factors(f->p, f->np, var, NULL, NULL);
    return model(num, den, var, 0.0);
}

/* The variable argument (default \[FormalS]); NULL for a bad one. */
static Expr* var_arg(Expr* res, size_t i, const char* formal) {
    if (res->data.function.arg_count > i) {
        const Expr* v = res->data.function.args[i];
        return v->type == EXPR_SYMBOL ? expr_copy((Expr*)v) : NULL;
    }
    return parse_expression(formal);
}

static void msg_spec(const char* head, const Expr* spec) {
    if (!sig_is_concrete(spec)) return;
    char* s = sig_str(spec);
    mth_message(head, "spec", "%s is not a valid filter specification.", s);
    free(s);
}

static Expr* design_head(Expr* res, Fam fam) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Spec sp;
    if (!parse_spec(res->data.function.args[0], &sp)) {
        msg_spec(fam_head(fam), res->data.function.args[0]);
        return NULL;
    }
    Expr* var = var_arg(res, 1, "\\[FormalS]");
    if (!var) return NULL;
    /* WL's Bessel lowpass is c0 / theta_n(w s / wc), expanded */
    if (fam == F_BESSEL && sp.by_order && sp.t == T_LOW) {
        double c[26], w;
        if (!sig_bessel_poly(sp.n, c, &w)) { expr_free(var); msg_spec(fam_head(fam), res->data.function.args[0]); return NULL; }
        Expr** terms = malloc((size_t)(sp.n + 1) * sizeof(Expr*));
        double sc = 1.0;
        for (int k = 0; k <= sp.n; k++) {
            terms[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(c[k] * sc),
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(var), expr_new_integer(k) }, 2) }, 2);
            sc *= w / sp.w[0];
        }
        Expr* den = expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)(sp.n + 1));
        free(terms);
        return model(expr_new_real(c[0]), den, var, 0.0);
    }
    SigZPK f;
    memset(&f, 0, sizeof f);
    int ord = 0;
    bool ok = sp.by_order ? design_order(fam, &sp, &f) : design_spec(fam, &sp, &f, &ord);
    if (!ok) {
        sig_zpk_free(&f);
        expr_free(var);
        msg_spec(fam_head(fam), res->data.function.args[0]);
        return NULL;
    }
    Expr* r = model_from_zpk(&f, var);
    sig_zpk_free(&f);
    expr_free(var);
    return r;
}

Expr* builtin_butterworth_filter_model(Expr* res) { return design_head(res, F_BUTTER); }
Expr* builtin_chebyshev1_filter_model(Expr* res)  { return design_head(res, F_CHEBY1); }
Expr* builtin_chebyshev2_filter_model(Expr* res)  { return design_head(res, F_CHEBY2); }
Expr* builtin_elliptic_filter_model(Expr* res)    { return design_head(res, F_ELLIP); }
Expr* builtin_bessel_filter_model(Expr* res)      { return design_head(res, F_BESSEL); }

/* ---- notch, peak, comb ---------------------------------------------------------------- */

/* sum c[k] z^(N - k), k = 0 .. N */
/* sum c[k] z^(N-k) built directly in the evaluator's canonical form --
 * ascending powers, the constant first, c 1.0 kept (as Plus and Times leave
 * them) -- and stamped as a fixed point when z has no value, so neither this
 * head nor the evaluator re-canonicalises it (that evaluation was 95% of
 * NotchFilterModel: 10 us a call, scipy's iirnotch 5 us). The test suite
 * checks it against the evaluated form. */
static Expr* zpoly_canon(const double* c, int64_t N, const Expr* z) {
    bool stamp = z->type == EXPR_SYMBOL && !symtab_get_own_values(z->data.symbol.name);
    Expr** t = malloc((size_t)(N + 1) * sizeof(Expr*));
    size_t nt = 0;
    for (int64_t p = 0; p <= N; p++) {
        double v = c[N - p];
        if (v == 0.0) continue;
        Expr* term;
        if (p == 0) term = expr_new_real(v);
        else {
            Expr* zp = (p == 1) ? expr_copy((Expr*)z)
                     : expr_new_function(expr_new_symbol(SYM_Power),
                                         (Expr*[]){ expr_copy((Expr*)z), expr_new_integer(p) }, 2);
            if (stamp && p > 1) eval_mark_fixed_point(zp);
            term = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(v), zp }, 2);
            if (stamp) eval_mark_fixed_point(term);
        }
        t[nt++] = term;
    }
    Expr* r;
    if (nt == 0) r = expr_new_integer(0);
    else if (nt == 1) r = t[0];
    else {
        r = expr_new_function(expr_new_symbol(SYM_Plus), t, nt);
        if (stamp) eval_mark_fixed_point(r);
    }
    free(t);
    return r;
}

/* model() without evaluating the two polynomials (built canonical above). */
static Expr* model_canon(Expr* num, Expr* den, Expr* var, double tau) {
    Expr* pair = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ wrap2(num), wrap2(den) }, 2);
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
        expr_new_symbol("SamplingPeriod"), tau == 1.0 ? expr_new_integer(1) : expr_new_real(tau) }, 2);
    return expr_new_function(expr_new_symbol("TransferFunctionModel"), (Expr*[]){ pair, var, rule }, 3);
}

static bool w0q(const Expr* e, double* w0, double* q) {
    return is_list(e) && e->data.function.arg_count == 2
        && sig_scalar_real(e->data.function.args[0], w0) && sig_scalar_real(e->data.function.args[1], q)
        && *w0 > 0.0 && *w0 < M_PI && *q > 0.0;
}

static Expr* notch_peak(Expr* res, bool peak) {
    const char* head = peak ? "PeakFilterModel" : "NotchFilterModel";
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    double w0, Q;
    if (!w0q(res->data.function.args[0], &w0, &Q)) { msg_spec(head, res->data.function.args[0]); return NULL; }
    Expr* z = var_arg(res, 1, "\\[FormalZ]");
    if (!z) return NULL;
    /* scipy iirnotch / iirpeak with w0 = Pi w0n: bw = w0 / Q, beta = tan(bw / 2) */
    double beta = tan(w0 / Q / 2.0), gain = 1.0 / (1.0 + beta);
    double b[3], a[3] = { 1.0, -2.0 * gain * cos(w0), 2.0 * gain - 1.0 };
    if (peak) { b[0] = 1.0 - gain; b[1] = 0.0; b[2] = -(1.0 - gain); }
    else      { b[0] = gain; b[1] = -2.0 * cos(w0) * gain; b[2] = gain; }
    Expr* r = model_canon(zpoly_canon(b, 2, z), zpoly_canon(a, 2, z), z, 1.0);
    return r;
}

Expr* builtin_notch_filter_model(Expr* res) { return notch_peak(res, false); }
Expr* builtin_peak_filter_model(Expr* res)  { return notch_peak(res, true); }

Expr* builtin_comb_filter_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    const Expr* s = res->data.function.args[0];
    bool peak = false;
    double w0, Q;
    if (is_list(s) && s->data.function.arg_count == 3 && s->data.function.args[0]->type == EXPR_STRING) {
        const char* ty = s->data.function.args[0]->data.string;
        if (strcmp(ty, "Peak") == 0) peak = true;
        else if (strcmp(ty, "Notch") != 0) { msg_spec("CombFilterModel", s); return NULL; }
        Expr* tmp = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
            expr_copy(s->data.function.args[1]), expr_copy(s->data.function.args[2]) }, 2);
        bool ok = w0q(tmp, &w0, &Q);
        expr_free(tmp);
        if (!ok) { msg_spec("CombFilterModel", s); return NULL; }
    } else if (!w0q(s, &w0, &Q)) {
        msg_spec("CombFilterModel", s);
        return NULL;
    }
    double Nd = 2.0 * M_PI / w0;
    int64_t N = (int64_t)nearbyint(Nd);
    if (N < 2 || fabs(Nd - (double)N) > 1e-9 * Nd || N > 100000) {
        mth_message("CombFilterModel", "frac",
                    "The fundamental frequency must divide 2 Pi: 2 Pi/w0 must be an integer.");
        return NULL;
    }
    Expr* z = var_arg(res, 1, "\\[FormalZ]");
    if (!z) return NULL;
    /* scipy iircomb(pass_zero=False) */
    double G0 = peak ? 0.0 : 1.0, G = peak ? 1.0 : 0.0;
    double beta = tan((double)N * (w0 / Q) / 4.0);
    double ax = (1.0 - beta) / (1.0 + beta);
    double bx = (G0 + G * beta) / (1.0 + beta);
    double cxv = (G0 - G * beta) / (1.0 + beta);
    bool neg = !peak;
    double* b = calloc((size_t)N + 1, sizeof(double));
    double* a = calloc((size_t)N + 1, sizeof(double));
    b[0] = bx; b[N] = neg ? -cxv : cxv;
    a[0] = 1.0; a[N] = neg ? -ax : ax;
    Expr* r = model_canon(zpoly_canon(b, N, z), zpoly_canon(a, N, z), z, 1.0);
    free(b); free(a);
    return r;
}

/* ---- ToSecondOrderSections -------------------------------------------------------------- */

static Expr* sos_expr(double* sos, int64_t ns, double tau) {
    int64_t dims[2] = { ns, 6 };
    Expr* m = sig_emit(NULL, 2, dims, sos, false);
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
        expr_new_symbol("SamplingPeriod"), tau == 1.0 ? expr_new_integer(1) : expr_new_real(tau) }, 2);
    return expr_new_function(expr_new_symbol("SecondOrderSections"), (Expr*[]){ m, rule }, 2);
}

Expr* builtin_to_second_order_sections(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    const Expr* sys = res->data.function.args[0];
    if (sig_is_sos(sys)) return expr_copy((Expr*)sys);
    {
        /* a machine model's own factors: a repeated zero stays exact */
        double* sos = NULL;
        int64_t ns = 0;
        double t = 0.0;
        if (sig_lti_num_sos(sys, &sos, &ns, &t)) return sos_expr(sos, ns, t);
    }
    double *b = NULL, *a = NULL, tau = 0.0;
    int64_t nb = 0, na = 0;
    if (!sig_lti_coefficients(sys, &b, &nb, &a, &na, &tau)) return NULL;
    Expr* r = NULL;
    if (tau > 0.0) {
        /* scipy tf2zpk then zpk2sos */
        int64_t lb = 0;
        while (lb < nb - 1 && b[lb] == 0.0) lb++;
        SigZPK f;
        memset(&f, 0, sizeof f);
        int64_t db = nb - 1 - lb, da = na - 1;
        f.z = malloc((size_t)(db > 0 ? db : 1) * 2 * sizeof(double));
        f.p = malloc((size_t)(da > 0 ? da : 1) * 2 * sizeof(double));
        f.nz = db > 0 ? sig_poly_roots(b + lb, db, f.z) : 0;
        f.np = da > 0 ? sig_poly_roots(a, da, f.p) : 0;
        f.k = b[lb] / a[0];
        double* sos = NULL;
        int64_t ns = 0;
        if (f.nz >= 0 && f.np >= 0 && sig_zpk2sos(&f, &sos, &ns)) r = sos_expr(sos, ns, tau);
        sig_zpk_free(&f);
    }
    free(b); free(a);
    return r;
}

/* ---- Decimate ------------------------------------------------------------------------------ */

Expr* builtin_decimate(Expr* res) {
    const Expr* meth = NULL;
    const OptEntry ents[1] = { { "Method", &meth, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "Decimate", ents, 1, &argc)) return NULL;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    int64_t q, n = -1;
    if (!sig_scalar_int(A[1], &q) || q < 1) {
        if (sig_is_concrete(A[1]))
            mth_message("Decimate", "fac", "The decimation factor must be a positive integer.");
        return NULL;
    }
    if (argc == 3 && (!sig_scalar_int(A[2], &n) || n < 1)) return NULL;
    bool fir = false;
    if (meth && !(meth->type == EXPR_SYMBOL && meth->data.symbol.name == SYM_Automatic)) {
        if (meth->type == EXPR_STRING && strcmp(meth->data.string, "FIR") == 0) fir = true;
        else if (!(meth->type == EXPR_STRING && strcmp(meth->data.string, "IIR") == 0)) {
            mth_message("Decimate", "optx", "Invalid setting for the option Method.");
            return NULL;
        }
    }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    Expr* r = NULL;
    if (fir) {
        /* firwin(n + 1, 1/q, window='hamming'), then resample_poly(x, 1, q, window=b) */
        if (n < 0) n = 20 * q;          /* scipy: half_len 10 q */
        int64_t nh = n + 1;
        double* win = malloc((size_t)nh * sizeof(double));
        double* h = malloc((size_t)nh * sizeof(double));
        for (int64_t k = 0; k < nh; k++)
            win[k] = nh == 1 ? 1.0 : 0.54 - 0.46 * cos(2.0 * M_PI * (double)k / (double)(nh - 1));
        double bandv[2] = { 0.0, 1.0 / (double)q };
        sig_firwin_core(nh, bandv, 1, win, true, h);
        r = sig_resample_poly_h(&xb, 1, q, h, nh);
        free(win); free(h);
        sig_buf_free(&xb);
        return r;
    }
    if (n < 0) n = 8;
    /* cheby1(n, 0.05, 0.8/q, output='sos'), digital */
    SigZPK f;
    memset(&f, 0, sizeof f);
    double* sos = NULL;
    int64_t ns = 0;
    double wn = 0.8 / (double)q;
    bool ok = wn < 1.0 && sig_cheb1ap((int)n, 0.05, &f)
           && sig_lp2lp(&f, 4.0 * tan(M_PI * wn / 2.0)) && sig_bilinear_zpk(&f, 2.0)
           && sig_zpk2sos(&f, &sos, &ns);
    sig_zpk_free(&f);
    double* zi = ok ? malloc((size_t)ns * 2 * sizeof(double)) : NULL;
    ok = ok && zi && sig_sosfilt_zi(sos, ns, zi);
    int64_t edge = 0;
    if (ok) {
        int64_t zb = 0, za = 0;
        for (int64_t s = 0; s < ns; s++) { zb += sos[6*s + 2] == 0.0; za += sos[6*s + 5] == 0.0; }
        edge = 3 * (2 * ns + 1 - (zb < za ? zb : za));
        if (edge >= xb.n) {
            mth_message("Decimate", "len", "The signal must be longer than the padding size %lld.", (long long)edge);
            ok = false;
        }
    }
    if (ok) {
        size_t w = xb.cplx ? 2 : 1;
        size_t tot = (size_t)xb.total * w;
        double* y = malloc(tot * sizeof(double));
        memcpy(y, xb.data, tot * sizeof(double));
        for (int64_t c = 0; ok && c < xb.nch; c++)
            for (size_t part = 0; ok && part < w; part++)
                ok = sig_sosfiltfilt_line(sos, ns, zi, edge, y + (size_t)c * w + part, xb.n,
                                          (ptrdiff_t)(xb.nch * (int64_t)w));
        int64_t m = (xb.n + q - 1) / q;
        size_t row = (size_t)xb.nch * w;
        double* out = malloc((size_t)m * row * sizeof(double) + 1);
        for (int64_t k = 0; k < m; k++) memcpy(out + (size_t)k * row, y + (size_t)(k * q) * row, row * sizeof(double));
        free(y);
        int64_t dims[2] = { m, xb.rank == 2 ? xb.dims[1] : 1 };
        if (ok) r = sig_emit(xb.like, xb.rank, dims, out, xb.cplx);
        else free(out);
    }
    free(sos); free(zi);
    sig_buf_free(&xb);
    return r;
}
