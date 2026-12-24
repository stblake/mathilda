/* lti.c — linear time-invariant system models (WL heads).
 *
 *   TransferFunctionModel[expr | {num, den} | matrix, s, opts]
 *   TransferFunctionModel[{z, p, k}, s, "ZeroPoleGain", opts]
 *   TransferFunctionModel[ssm]
 *   StateSpaceModel[{a, b, c(, d)}, opts] , StateSpaceModel[tfm]
 *   TransferFunctionPoles[sys], TransferFunctionZeros[sys]
 *   ZeroPoleGain[sys]                            {zeros, poles, gain} (new; tf2zpk)
 *   ToDiscreteTimeModel[sys, tau(, z), Method -> m]
 *   ToContinuousTimeModel[sys(, s), Method -> m]
 *   FrequencyResponse[sys, omega | n]            H(I omega) / H(E^(I omega tau)) (new; freqs/freqz)
 *   GroupDelay[sys, omega | n]                   -d arg H / d omega (new; group_delay)
 *   OutputResponse[sys, u]                       a discrete model driven by a sequence
 *   sys[x]                                       the transfer-function matrix at x
 *
 * Models are containers (symbolic coefficients are allowed); their algebra --
 * normal forms, realisations, poles, discretisation -- lives in the package
 * src/internal/SignalLTI.m, read on the first call of a model head. The
 * numerical heads take a SISO model's machine coefficients from that package
 * once per call and run in C (Horner in complex arithmetic; the IIR engine for
 * OutputResponse and for RecurrenceFilter / ZeroPhaseFilter given a model).
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iir.h"
#include "sig_poly.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "loadmodule.h"
#include "message.h"
#include "options.h"
#include "parse.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- the package ---------------------------------------------------------- */

static MthLazyLoad lti_load;
static bool lti_ok = false;

static bool lti_ensure(void) {
    if (mathilda_lazy_due(&lti_load)) {
        mth_msg_suppress_push();
        lti_ok = mathilda_lazy_load_module(&lti_load, "SignalLTI.m") != 0;
        mth_msg_suppress_pop();
        if (!lti_ok)
            mth_message("TransferFunctionModel", "nofile", "cannot locate src/internal/SignalLTI.m on disk.");
    }
    return lti_ok;
}

static bool head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, h) == 0;
}

static bool is_model(const Expr* e) {
    return head_is(e, "TransferFunctionModel") || head_is(e, "StateSpaceModel");
}


/* SignalLTI`prog[args (copied)]; NULL for $Failed or a call left unevaluated. */
static Expr* lti_call(const char* prog, Expr* const* args, size_t n) {
    if (!lti_ensure()) return NULL;
    char head[64];
    snprintf(head, sizeof head, "SignalLTI`%s", prog);
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(args[i]);
    Expr* call = expr_new_function(expr_new_symbol(head), a, n);
    free(a);
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    expr_free(call);
    if ((r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) || head_is(r, head)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* ---- the model heads -------------------------------------------------------- */

static bool is_list_n(const Expr* e, size_t n) {
    return head_is(e, SYM_List) && e->data.function.arg_count == n;
}

/* {num matrix, den}: the normal form a rational input is put in. */
static bool tf_is_normal(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return false;
    const Expr* f = res->data.function.args[0];
    if (argc >= 3 && res->data.function.args[2]->type == EXPR_STRING) return true;   /* "ZeroPoleGain" */
    if (!is_list_n(f, 2)) return false;
    const Expr* num = f->data.function.args[0];
    if (!head_is(num, SYM_List) || num->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < num->data.function.arg_count; i++)
        if (!head_is(num->data.function.args[i], SYM_List)) return false;
    return true;
}

static Expr* normalise(Expr* res, const char* prog) {
    Expr* r = lti_call(prog, res->data.function.args, res->data.function.arg_count);
    if (r && expr_eq(r, res)) { expr_free(r); return NULL; }
    return r;
}

Expr* builtin_transfer_function_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || !lti_ensure()) return NULL;
    if (argc == 1) {
        if (sig_is_sos(res->data.function.args[0])) return sig_sos_to_tf(res->data.function.args[0]);
        return head_is(res->data.function.args[0], "StateSpaceModel") ? normalise(res, "TFNormal") : NULL;
    }
    if (tf_is_normal(res)) return NULL;
    if (res->data.function.args[1]->type != EXPR_SYMBOL) return NULL;
    return normalise(res, "TFNormal");
}

Expr* builtin_state_space_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || !lti_ensure()) return NULL;
    const Expr* f = res->data.function.args[0];
    if (is_list_n(f, 4)) return NULL;
    if (!is_list_n(f, 3) && !head_is(f, "TransferFunctionModel")) return NULL;
    return normalise(res, "SSNormal");
}

static Expr* model_query(Expr* res, const char* prog) {
    if (res->data.function.arg_count != 1 || !is_model(res->data.function.args[0])) return NULL;
    return lti_call(prog, res->data.function.args, 1);
}

Expr* builtin_transfer_function_poles(Expr* res) { return model_query(res, "Poles"); }
Expr* builtin_transfer_function_zeros(Expr* res) { return model_query(res, "Zeros"); }
Expr* builtin_zero_pole_gain(Expr* res)          { return model_query(res, "ZeroPoleGain"); }

/* The Method option's value (Automatic when absent); false on a bad option. */
static bool method_of(Expr* res, const char* head, size_t* argc, Expr** out) {
    const Expr* m = NULL;
    const OptEntry ents[1] = { { "Method", &m, NULL } };
    if (!options_extract(res, head, ents, 1, argc)) return false;
    *out = m ? expr_copy((Expr*)m) : expr_new_symbol(SYM_Automatic);
    return true;
}

static Expr* formal(const char* spelling) {
    return parse_expression(spelling);
}

Expr* builtin_to_discrete_time_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* method = NULL;
    if (!method_of(res, "ToDiscreteTimeModel", &argc, &method)) return NULL;
    if ((argc != 2 && argc != 3) || !is_model(res->data.function.args[0])
        || (argc == 3 && res->data.function.args[2]->type != EXPR_SYMBOL)) {
        expr_free(method);
        return NULL;
    }
    Expr* z = argc == 3 ? expr_copy(res->data.function.args[2]) : formal("\\[FormalZ]");
    Expr* a[4] = { res->data.function.args[0], res->data.function.args[1], z, method };
    Expr* r = lti_call("ToDiscrete", a, 4);
    expr_free(z);
    expr_free(method);
    return r;
}

Expr* builtin_to_continuous_time_model(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* method = NULL;
    if (!method_of(res, "ToContinuousTimeModel", &argc, &method)) return NULL;
    if ((argc != 1 && argc != 2) || !is_model(res->data.function.args[0])
        || (argc == 2 && res->data.function.args[1]->type != EXPR_SYMBOL)) {
        expr_free(method);
        return NULL;
    }
    Expr* s = argc == 2 ? expr_copy(res->data.function.args[1]) : formal("\\[FormalS]");
    Expr* a[3] = { res->data.function.args[0], s, method };
    Expr* r = lti_call("ToContinuous", a, 3);
    expr_free(s);
    expr_free(method);
    return r;
}

/* ---- machine coefficients ------------------------------------------------------ */

/* A SISO model's numerator and denominator coefficients (descending powers,
 * real) and its sampling period (0 for continuous time). False when the model
 * is MIMO, symbolic or complex. */
typedef struct { double* b; int64_t nb; double* a; int64_t na; double tau; } LtiCoef;

static void lti_coef_free(LtiCoef* c) { free(c->b); free(c->a); c->b = c->a = NULL; }

static bool lti_coef(const Expr* sys, LtiCoef* c) {
    memset(c, 0, sizeof *c);
    if (!is_model(sys)) return false;
    Expr* arg = (Expr*)sys;
    Expr* r = lti_call("Coefficients", &arg, 1);
    if (!r) return false;
    /* two equal-length lists arrive packed as one 2 x n array */
    Expr* owned = NULL;
    const Expr* v = sig_list_view(r, &owned);
    bool ok = is_list_n(v, 2)
        && sig_vector_real(v->data.function.args[0], &c->b, &c->nb)
        && sig_vector_real(v->data.function.args[1], &c->a, &c->na)
        && c->na > 0 && c->nb > 0 && c->a[0] != 0.0;
    expr_free(owned);
    expr_free(r);
    if (!ok) { lti_coef_free(c); return false; }
    Expr* t = lti_call("IsDiscrete", &arg, 1);
    if (!t) { lti_coef_free(c); return false; }
    if (t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_None) c->tau = 0.0;
    else if (!sig_scalar_real(t, &c->tau) || !(c->tau > 0.0)) ok = false;
    expr_free(t);
    if (!ok) lti_coef_free(c);
    return ok;
}

bool sig_lti_coefficients(const Expr* sys, double** b, int64_t* nb, double** a, int64_t* na, double* tau) {
    LtiCoef c;
    if (!lti_coef(sys, &c)) return false;
    *b = c.b; *nb = c.nb; *a = c.a; *na = c.na; *tau = c.tau;
    return true;
}

/* The coefficient pair {a, b} that RecurrenceFilter takes, in powers of
 * z^-1: both descending lists left-padded to one length. NULL (no message)
 * for a model that is not a SISO discrete-time model with machine
 * coefficients. */
Expr* sig_lti_filter_pair(const Expr* model) {
    LtiCoef c;
    if (!lti_coef(model, &c)) return NULL;
    if (c.tau == 0.0) { lti_coef_free(&c); return NULL; }
    int64_t L = c.na > c.nb ? c.na : c.nb;
    double* a = calloc((size_t)L, sizeof(double));
    double* b = calloc((size_t)L, sizeof(double));
    memcpy(a + (L - c.na), c.a, (size_t)c.na * sizeof(double));
    memcpy(b + (L - c.nb), c.b, (size_t)c.nb * sizeof(double));
    lti_coef_free(&c);
    /* a leading run of zeros in a (an improper model) has no causal filter */
    if (a[0] == 0.0) { free(a); free(b); return NULL; }
    Expr* ea = sig_emit_vec(NULL, L, a, false);
    Expr* eb = sig_emit_vec(NULL, L, b, false);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ ea, eb }, 2);
}

/* ---- FrequencyResponse, GroupDelay ------------------------------------------------- */

/* The frequencies: a list, or n points on [0, pi/tau) for a discrete model. */
static bool lti_freqs(const Expr* w, const LtiCoef* c, double** om, int64_t* n) {
    int64_t k;
    if (sig_scalar_int(w, &k)) {
        if (k < 1 || c->tau == 0.0) return false;
        *om = malloc((size_t)k * sizeof(double));
        for (int64_t i = 0; i < k; i++) (*om)[i] = M_PI * (double)i / ((double)k * c->tau);
        *n = k;
        return true;
    }
    SigBuf wb;
    if (!sig_buf_ingest(w, SIG_RANK1, &wb)) return false;
    *n = wb.n;
    *om = malloc((size_t)(wb.n ? wb.n : 1) * sizeof(double));
    memcpy(*om, wb.data, (size_t)wb.n * sizeof(double));
    sig_buf_free(&wb);
    return true;
}

/* The evaluation point for frequency w: I w, or E^(I w tau). */
static void lti_point(const LtiCoef* c, double w, double* zr, double* zi) {
    if (c->tau == 0.0) { *zr = 0.0; *zi = w; }
    else { *zr = cos(w * c->tau); *zi = sin(w * c->tau); }
}

static void cdiv(double ar, double ai, double br, double bi, double* r, double* i) {
    double d = br * br + bi * bi;
    *r = (ar * br + ai * bi) / d;
    *i = (ai * br - ar * bi) / d;
}

/* P'(z)/P(z) for descending coefficients. */
static void log_deriv(const double* p, int64_t n, double zr, double zi, double* r, double* i) {
    double vr, vi, dr = 0.0, di = 0.0;
    sig_poly_eval(p, n - 1, zr, zi, &vr, &vi);
    if (n > 1) {
        double* d = malloc((size_t)(n - 1) * sizeof(double));
        for (int64_t k = 0; k < n - 1; k++) d[k] = p[k] * (double)(n - 1 - k);
        sig_poly_eval(d, n - 2, zr, zi, &dr, &di);
        free(d);
    }
    cdiv(dr, di, vr, vi, r, i);
}

static Expr* freq_head(Expr* res, bool delay) {
    if (res->data.function.arg_count != 2) return NULL;
    const Expr* sys = res->data.function.args[0];
    /* the response as a product of sections: one for a transfer function, one
     * per biquad for SecondOrderSections (scipy sosfreqz: no expansion) */
    LtiCoef c;
    double* sos = NULL;
    int64_t nsec = 0;
    if (sig_is_sos(sys)) {
        if (!sig_sos_parse(sys, &sos, &nsec, &c.tau)) return NULL;
        if (c.tau <= 0.0) c.tau = 1.0;
        c.b = c.a = NULL;
    } else {
        if (!is_model(sys) || !lti_coef(sys, &c)) return NULL;
        nsec = 1;
    }
    double* om = NULL;
    int64_t n = 0;
    const Expr* w = res->data.function.args[1];
    if (!lti_freqs(w, &c, &om, &n)) { lti_coef_free(&c); free(sos); return NULL; }
    double* out = malloc((size_t)(n ? n : 1) * (delay ? 1 : 2) * sizeof(double));
    for (int64_t k = 0; k < n; k++) {
        double zr, zi;
        lti_point(&c, om[k], &zr, &zi);
        double hr = 1.0, hi = 0.0, gr = 0.0, gi = 0.0;
        for (int64_t s = 0; s < nsec; s++) {
            const double* b = sos ? sos + 6 * s : c.b;
            const double* a = sos ? sos + 6 * s + 3 : c.a;
            int64_t nb = sos ? 3 : c.nb, na = sos ? 3 : c.na;
            if (!delay) {
                double br, bi, ar, ai, qr, qi;
                sig_poly_eval(b, nb - 1, zr, zi, &br, &bi);
                sig_poly_eval(a, na - 1, zr, zi, &ar, &ai);
                cdiv(br, bi, ar, ai, &qr, &qi);
                double t = hr * qr - hi * qi;
                hi = hr * qi + hi * qr;
                hr = t;
            } else {
                /* d/dw log H = (B'/B - A'/A) dz/dw */
                double lbr, lbi, lar, lai;
                log_deriv(b, nb, zr, zi, &lbr, &lbi);
                log_deriv(a, na, zr, zi, &lar, &lai);
                gr += lbr - lar;
                gi += lbi - lai;
            }
        }
        if (!delay) {
            out[2*k] = hr;
            out[2*k+1] = hi;
        } else {
            /* dz/dw = I (continuous) or I tau z (discrete); the group delay is
             * -Im(I g dz/dw / I) = -Re(g dz/dw / I) */
            if (c.tau != 0.0) {
                double tr = gr * zr - gi * zi, ti = gr * zi + gi * zr;
                gr = c.tau * tr; gi = c.tau * ti;
            }
            out[k] = -gr;
        }
    }
    free(om);
    free(sos);
    lti_coef_free(&c);
    const Expr* like = (w->type == EXPR_INTEGER) ? NULL : w;
    return sig_emit_vec(like, n, out, !delay);
}

Expr* builtin_frequency_response(Expr* res) { return freq_head(res, false); }
Expr* builtin_group_delay(Expr* res)        { return freq_head(res, true); }

/* ---- OutputResponse ------------------------------------------------------------------- */

Expr* builtin_output_response(Expr* res) {
    if (res->data.function.arg_count != 2 || !is_model(res->data.function.args[0])) return NULL;
    Expr* pair = sig_lti_filter_pair(res->data.function.args[0]);
    if (!pair) return NULL;
    SigBuf u;
    if (!sig_buf_ingest(res->data.function.args[1], SIG_RANK1 | SIG_COMPLEX, &u)) {
        expr_free(pair);
        return NULL;
    }
    double *a = NULL, *b = NULL;
    int64_t na = 0, nb = 0;
    SigLFilter f;
    bool ok = sig_vector_real(pair->data.function.args[0], &a, &na)
           && sig_vector_real(pair->data.function.args[1], &b, &nb)
           && sig_lfilter_init(&f, b, nb, a, na, false);
    free(a); free(b);
    expr_free(pair);
    if (!ok) { sig_buf_free(&u); return NULL; }
    bool cx = u.cplx;
    int64_t n = u.n;
    double* y = malloc((size_t)(n ? n : 1) * (cx ? 2 : 1) * sizeof(double));
    double* z = calloc((size_t)(f.m + 1) * 2, sizeof(double));
    sig_lfilter_run(&f, u.data, y, n, 1, cx, z);
    free(z);
    sig_lfilter_free(&f);
    sig_buf_free(&u);
    int64_t dims[2] = { 1, n };
    return sig_emit(NULL, 2, dims, y, cx);
}

/* ---- application ------------------------------------------------------------------------ */

void sig_lti_init(void) {
    /* sys[x]: the transfer-function matrix at x (computed by the package, which
     * every model head has loaded before a model can exist in normal form). */
    const char* defs =
        "Unprotect[TransferFunctionModel, StateSpaceModel];"
        "TransferFunctionModel[a__][x_] := With[{r = SignalLTI`ApplyModel[TransferFunctionModel[a], x]}, "
        "  r /; r =!= $Failed && Head[r] =!= SignalLTI`ApplyModel];"
        "StateSpaceModel[a__][x_] := With[{r = SignalLTI`ApplyModel[StateSpaceModel[a], x]}, "
        "  r /; r =!= $Failed && Head[r] =!= SignalLTI`ApplyModel];"
        "Protect[TransferFunctionModel, StateSpaceModel]";
    Expr* e = parse_expression(defs);
    if (e) expr_free(eval_and_free(e));
}
