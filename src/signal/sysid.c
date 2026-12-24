/* sysid.c — partial fractions and system identification.
 *
 *   TransferFunctionResidues[sys]   (new; scipy residue / residuez, MATLAB
 *       residue / residuez) {r, p, k} of a SISO model: residues, poles (sorted
 *       by magnitude, repeated poles adjacent, multiplicity within 1e-3,
 *       averaged) and the direct polynomial term. A continuous model expands
 *       in powers of 1/(s - p); a discrete one in powers of 1/(1 - p z^-1)
 *       with k in powers of z^-1.
 *   LevinsonDurbin[r, p]   (new; MATLAB levinson) {a, e, k}: the order-p
 *       linear predictor of the autocorrelation r (a[0] = 1), the prediction
 *       error and the reflection coefficients.
 *   LinearPredictionCoefficients[x, p, Method -> m]   (new; MATLAB lpc /
 *       aryule, arburg, arcov) {a, e}: "Autocorrelation" (default; the biased
 *       autocorrelation through LevinsonDurbin), "Burg", "Covariance".
 *   PronyFit[h, {nb, na}, Method -> "Prony" | "SteiglitzMcBride"]   (new;
 *       MATLAB prony / stmcb) the discrete-time TransferFunctionModel whose
 *       impulse response matches h.
 *   FrequencyResponseFit[{w, h}, {nb, na}, SamplingPeriod -> tau]   (new;
 *       MATLAB invfreqz; invfreqs with SamplingPeriod -> None) the model whose
 *       frequency response fits h at the frequencies w (equation error).
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iir.h"
#include "sig_poly.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "message.h"
#include "options.h"
#include "parse.h"
#include "sym_names.h"

typedef struct { double r, i; } Cx;
static Cx cx(double r, double i) { Cx z; z.r = r; z.i = i; return z; }
static Cx cadd(Cx a, Cx b) { return cx(a.r + b.r, a.i + b.i); }
static Cx csub(Cx a, Cx b) { return cx(a.r - b.r, a.i - b.i); }
static Cx cmul(Cx a, Cx b) { return cx(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r); }
static Cx cdiv(Cx a, Cx b) {
    if (fabs(b.r) >= fabs(b.i)) {
        double t = b.i / b.r, d = b.r + b.i * t;
        return cx((a.r + a.i * t) / d, (a.i - a.r * t) / d);
    }
    double t = b.r / b.i, d = b.r * t + b.i;
    return cx((a.r * t + a.i) / d, (a.i * t - a.r) / d);
}
static double cabs_(Cx a) { return hypot(a.r, a.i); }

/* ---- numpy-compatible complex polynomial arithmetic (descending) ------------- */

typedef struct { Cx* c; int64_t n; } CPoly;

static CPoly cp_new(int64_t n) { CPoly p; p.n = n; p.c = calloc((size_t)(n > 0 ? n : 1), sizeof(Cx)); return p; }
static void cp_free(CPoly* p) { free(p->c); p->c = NULL; p->n = 0; }

static CPoly cp_mul(CPoly a, CPoly b) {
    CPoly r = cp_new(a.n + b.n - 1);
    for (int64_t i = 0; i < a.n; i++)
        for (int64_t j = 0; j < b.n; j++) r.c[i + j] = cadd(r.c[i + j], cmul(a.c[i], b.c[j]));
    return r;
}

/* numpy polydiv: quotient and remainder, the remainder's leading values
 * within 1e-8 of zero stripped (allclose(r[0], 0, rtol=1e-14)) */
static void cp_div(CPoly u, CPoly v, CPoly* q, CPoly* r) {
    int64_t m = u.n - 1, n = v.n - 1;
    int64_t nq = m - n + 1 > 1 ? m - n + 1 : 1;
    *q = cp_new(nq);
    *r = cp_new(u.n);
    memcpy(r->c, u.c, (size_t)u.n * sizeof(Cx));
    Cx scale = cdiv(cx(1.0, 0.0), v.c[0]);
    for (int64_t k = 0; k < m - n + 1; k++) {
        Cx d = cmul(scale, r->c[k]);
        q->c[k] = d;
        for (int64_t j = 0; j <= n; j++) r->c[k + j] = csub(r->c[k + j], cmul(d, v.c[j]));
    }
    int64_t s = 0;
    while (s < r->n - 1 && cabs_(r->c[s]) <= 1e-8) s++;
    if (s > 0) {
        memmove(r->c, r->c + s, (size_t)(r->n - s) * sizeof(Cx));
        r->n -= s;
    }
}

static Cx cp_val(CPoly p, Cx x) {
    Cx acc = cx(0.0, 0.0);
    for (int64_t i = 0; i < p.n; i++) acc = cadd(cmul(acc, x), p.c[i]);
    return acc;
}

/* numpy polysub: right-aligned difference */
static CPoly cp_sub(CPoly a, CPoly b) {
    int64_t n = a.n > b.n ? a.n : b.n;
    CPoly r = cp_new(n);
    for (int64_t i = 0; i < a.n; i++) r.c[n - a.n + i] = cadd(r.c[n - a.n + i], a.c[i]);
    for (int64_t i = 0; i < b.n; i++) r.c[n - b.n + i] = csub(r.c[n - b.n + i], b.c[i]);
    return r;
}

/* ---- residue machinery (scipy) ------------------------------------------------- */

typedef struct { Cx p; int64_t m; } PoleM;

static int cmp_abs(const void* a, const void* b) {
    double x = cabs_(((const PoleM*)a)->p), y = cabs_(((const PoleM*)b)->p);
    return (x > y) - (x < y);
}

/* insertion sort by |p| (stable, as numpy's argsort on short arrays) */
static void sort_poles(PoleM* u, int64_t n) {
    for (int64_t i = 1; i < n; i++) {
        PoleM t = u[i];
        int64_t j = i - 1;
        while (j >= 0 && cmp_abs(&u[j], &t) > 0) { u[j + 1] = u[j]; j--; }
        u[j + 1] = t;
    }
}

/* scipy unique_roots(tol, 'avg') */
static int64_t unique_roots(const Cx* p, int64_t n, double tol, PoleM* out) {
    bool* used = calloc((size_t)(n > 0 ? n : 1), sizeof(bool));
    int64_t nu = 0;
    for (int64_t i = 0; i < n; i++) {
        if (used[i]) continue;
        Cx sum = cx(0.0, 0.0);
        int64_t cnt = 0;
        for (int64_t j = 0; j < n; j++) {
            if (used[j]) continue;
            if (cabs_(csub(p[j], p[i])) <= tol) { sum = cadd(sum, p[j]); cnt++; used[j] = true; }
        }
        out[nu].p = cx(sum.r / (double)cnt, sum.i / (double)cnt);
        out[nu].m = cnt;
        nu++;
    }
    free(used);
    return nu;
}

/* scipy _compute_factors (include_powers false): for each pole the product of
 * all the other factors, and for the repeated ones the right powers */
static void compute_factors(const PoleM* u, int64_t nu, CPoly* factors /* sum m */) {
    CPoly* suffixes = malloc((size_t)(nu + 1) * sizeof(CPoly));
    CPoly cur = cp_new(1);
    cur.c[0] = cx(1.0, 0.0);
    int64_t ns = 0;
    CPoly t0 = cp_new(1); t0.c[0] = cx(1.0, 0.0);
    suffixes[ns++] = t0;
    for (int64_t q = nu - 1; q >= 1; q--) {
        CPoly mono = cp_new(2);
        mono.c[0] = cx(1.0, 0.0); mono.c[1] = cx(-u[q].p.r, -u[q].p.i);
        for (int64_t k = 0; k < u[q].m; k++) {
            CPoly t = cp_mul(cur, mono);
            cp_free(&cur);
            cur = t;
        }
        cp_free(&mono);
        CPoly cpy = cp_new(cur.n);
        memcpy(cpy.c, cur.c, (size_t)cur.n * sizeof(Cx));
        suffixes[ns++] = cpy;
    }
    cp_free(&cur);
    /* reverse */
    for (int64_t i = 0; i < ns / 2; i++) { CPoly t = suffixes[i]; suffixes[i] = suffixes[ns - 1 - i]; suffixes[ns - 1 - i] = t; }
    cur = cp_new(1);
    cur.c[0] = cx(1.0, 0.0);
    int64_t fi = 0;
    for (int64_t q = 0; q < nu; q++) {
        CPoly mono = cp_new(2);
        mono.c[0] = cx(1.0, 0.0); mono.c[1] = cx(-u[q].p.r, -u[q].p.i);
        CPoly block0 = cp_mul(cur, suffixes[q]);
        for (int64_t i = 0; i < u[q].m; i++) {
            CPoly t = cp_mul(cur, mono);
            cp_free(&cur);
            cur = t;
        }
        /* only i == 0 contributes (include_powers false); reversed block of one */
        factors[fi++] = block0;
        cp_free(&mono);
    }
    cp_free(&cur);
    for (int64_t i = 0; i < ns; i++) cp_free(&suffixes[i]);
    free(suffixes);
}

/* scipy _compute_residues: residues (sum m of them) for numerator num */
static void compute_residues(const PoleM* u, int64_t nu, CPoly num, Cx* res) {
    CPoly* factors = malloc((size_t)nu * sizeof(CPoly));
    compute_factors(u, nu, factors);
    int64_t ri = 0;
    for (int64_t q = 0; q < nu; q++) {
        if (u[q].m == 1) {
            res[ri++] = cdiv(cp_val(num, u[q].p), cp_val(factors[q], u[q].p));
        } else {
            CPoly numer = cp_new(num.n);
            memcpy(numer.c, num.c, (size_t)num.n * sizeof(Cx));
            CPoly mono = cp_new(2);
            mono.c[0] = cx(1.0, 0.0); mono.c[1] = cx(-u[q].p.r, -u[q].p.i);
            CPoly factor, d;
            cp_div(factors[q], mono, &factor, &d);
            Cx* block = malloc((size_t)u[q].m * sizeof(Cx));
            for (int64_t k = 0; k < u[q].m; k++) {
                CPoly qq, nn;
                cp_div(numer, mono, &qq, &nn);
                cp_free(&numer);
                Cx rr = cdiv(nn.c[0], d.c[0]);
                CPoly sc = cp_new(factor.n);
                for (int64_t j = 0; j < factor.n; j++) sc.c[j] = cmul(rr, factor.c[j]);
                numer = cp_sub(qq, sc);
                cp_free(&qq); cp_free(&nn); cp_free(&sc);
                block[k] = rr;
            }
            for (int64_t k = u[q].m - 1; k >= 0; k--) res[ri++] = block[k];
            free(block);
            cp_free(&numer); cp_free(&mono); cp_free(&factor); cp_free(&d);
        }
    }
    for (int64_t q = 0; q < nu; q++) cp_free(&factors[q]);
    free(factors);
}

/* roots of the real polynomial (descending), positive-imaginary member of a
 * conjugate pair first (LAPACK's order, as np.roots) */
static int64_t real_roots(const double* a, int64_t n, Cx* out) {
    if (n < 2) return 0;
    double* r = malloc((size_t)(2 * (n - 1)) * sizeof(double));
    int64_t nr = sig_poly_roots(a, n - 1, r);
    for (int64_t i = 0; i < nr; i++) out[i] = cx(r[2*i], r[2*i+1]);
    for (int64_t i = 0; i + 1 < nr; i++)
        if (out[i].i < 0 && out[i + 1].r == out[i].r && out[i + 1].i == -out[i].i) {
            Cx t = out[i]; out[i] = out[i + 1]; out[i + 1] = t;
            i++;
        }
    free(r);
    return nr;
}

static Expr* cvec(const Cx* v, int64_t n) {
    bool cplx = false;
    for (int64_t i = 0; i < n; i++) if (v[i].i != 0.0) cplx = true;
    double* b = malloc((size_t)(n > 0 ? n : 1) * (cplx ? 2 : 1) * sizeof(double));
    for (int64_t i = 0; i < n; i++) {
        if (cplx) { b[2*i] = v[i].r; b[2*i+1] = v[i].i; } else b[i] = v[i].r;
    }
    return sig_emit_vec(NULL, n, b, cplx);
}

Expr* builtin_transfer_function_residues(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    double *b = NULL, *a = NULL, tau = 0.0;
    int64_t nb = 0, na = 0;
    if (!sig_lti_coefficients(res->data.function.args[0], &b, &nb, &a, &na, &tau)) return NULL;
    bool discrete = tau > 0.0;
    if (discrete) {
        /* residuez: b, a in powers of z^-1 (the descending z lists padded to one
         * length), trailing zeros trimmed */
        int64_t L = na > nb ? na : nb;
        double* bb = calloc((size_t)L, sizeof(double));
        double* aa = calloc((size_t)L, sizeof(double));
        memcpy(bb + (L - nb), b, (size_t)nb * sizeof(double));
        memcpy(aa + (L - na), a, (size_t)na * sizeof(double));
        free(b); free(a);
        b = bb; a = aa; nb = na = L;
        while (nb > 0 && b[nb - 1] == 0.0) nb--;
        while (na > 0 && a[na - 1] == 0.0) na--;
        if (na == 0 || a[0] == 0.0) { free(b); free(a); return NULL; }
    } else {
        int64_t s = 0;
        while (s < nb && b[s] == 0.0) s++;
        memmove(b, b + s, (size_t)(nb - s) * sizeof(double));
        nb -= s;
    }
    Cx* poles = malloc((size_t)(na > 1 ? na - 1 : 1) * sizeof(Cx));
    int64_t np = real_roots(a, na, poles);
    if (np < 0) { free(b); free(a); free(poles); return NULL; }
    Expr* result = NULL;
    if (nb == 0) {
        PoleM* u = malloc((size_t)(np > 0 ? np : 1) * sizeof(PoleM));
        for (int64_t i = 0; i < np; i++) { u[i].p = poles[i]; u[i].m = 1; }
        sort_poles(u, np);
        Cx* r = calloc((size_t)(np > 0 ? np : 1), sizeof(Cx));
        for (int64_t i = 0; i < np; i++) poles[i] = u[i].p;
        result = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ cvec(r, np), cvec(poles, np),
            expr_new_function(expr_new_symbol(SYM_List), NULL, 0) }, 3);
        free(u); free(r);
    } else {
        /* numerator for the residues, and the direct term k */
        CPoly num, den, kq;
        kq.c = NULL; kq.n = 0;
        if (!discrete) {
            num = cp_new(nb); den = cp_new(na);
            for (int64_t i = 0; i < nb; i++) num.c[i] = cx(b[i], 0.0);
            for (int64_t i = 0; i < na; i++) den.c[i] = cx(a[i], 0.0);
        } else {
            /* reversed: polynomials in z^-1 read descending */
            num = cp_new(nb); den = cp_new(na);
            for (int64_t i = 0; i < nb; i++) num.c[i] = cx(b[nb - 1 - i], 0.0);
            for (int64_t i = 0; i < na; i++) den.c[i] = cx(a[na - 1 - i], 0.0);
        }
        if (num.n >= den.n) {
            CPoly rr;
            cp_div(num, den, &kq, &rr);
            cp_free(&num);
            num = rr;
        }
        PoleM* u = malloc((size_t)(np > 0 ? np : 1) * sizeof(PoleM));
        int64_t nu = unique_roots(poles, np, 1e-3, u);
        sort_poles(u, nu);
        Cx* r = calloc((size_t)(np > 0 ? np : 1), sizeof(Cx));
        if (!discrete) {
            compute_residues(u, nu, num, r);
        } else {
            PoleM* inv = malloc((size_t)(nu > 0 ? nu : 1) * sizeof(PoleM));
            for (int64_t q = 0; q < nu; q++) { inv[q].p = cdiv(cx(1.0, 0.0), u[q].p); inv[q].m = u[q].m; }
            compute_residues(inv, nu, num, r);
            free(inv);
        }
        int64_t idx = 0;
        for (int64_t q = 0; q < nu; q++)
            for (int64_t k = 0; k < u[q].m; k++) {
                poles[idx] = u[q].p;
                if (discrete) {
                    /* residues *= (-p)^power / a_rev[0] */
                    Cx pw = cx(1.0, 0.0), mp = cx(-u[q].p.r, -u[q].p.i);
                    for (int64_t e = 0; e <= k; e++) pw = cmul(pw, mp);
                    r[idx] = cdiv(cmul(r[idx], pw), cx(a[na - 1], 0.0));
                } else {
                    r[idx] = cdiv(r[idx], cx(a[0], 0.0));
                }
                idx++;
            }
        Cx* kk = malloc((size_t)(kq.n > 0 ? kq.n : 1) * sizeof(Cx));
        for (int64_t i = 0; i < kq.n; i++) kk[i] = discrete ? kq.c[kq.n - 1 - i] : kq.c[i];
        result = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ cvec(r, np), cvec(poles, np), cvec(kk, kq.n) }, 3);
        free(kk); free(u); free(r);
        cp_free(&num); cp_free(&den); cp_free(&kq);
    }
    free(b); free(a); free(poles);
    return result;
}

/* ---- Levinson-Durbin, linear prediction ------------------------------------------- */

/* MATLAB levinson on a real autocorrelation r[0..p]: a[0..p], e, k[1..p] */
static bool levinson(const double* r, int64_t p, double* a, double* e, double* k) {
    if (r[0] == 0.0) return false;
    a[0] = 1.0;
    for (int64_t i = 1; i <= p; i++) a[i] = 0.0;
    double err = r[0];
    double* tmp = malloc((size_t)(p + 1) * sizeof(double));
    for (int64_t m = 1; m <= p; m++) {
        double acc = r[m];
        for (int64_t j = 1; j < m; j++) acc += a[j] * r[m - j];
        double km = -acc / err;
        for (int64_t j = 1; j < m; j++) tmp[j] = a[j] + km * a[m - j];
        for (int64_t j = 1; j < m; j++) a[j] = tmp[j];
        a[m] = km;
        err *= (1.0 - km * km);
        k[m - 1] = km;
    }
    free(tmp);
    *e = err;
    return true;
}

static Expr* triple(double* a, int64_t na, double e, double* k, int64_t nk) {
    Expr* ea = sig_emit_vec(NULL, na, a, false);
    Expr* ek = sig_emit_vec(NULL, nk, k, false);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ ea, expr_new_real(e), ek }, 3);
}

Expr* builtin_levinson_durbin(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    int64_t p;
    if (!sig_scalar_int(res->data.function.args[1], &p) || p < 1) return NULL;
    SigBuf rb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &rb)) return NULL;
    if (rb.n < p + 1) {
        mth_message("LevinsonDurbin", "len", "The autocorrelation needs at least %lld values.", (long long)(p + 1));
        sig_buf_free(&rb);
        return NULL;
    }
    double* a = malloc((size_t)(p + 1) * sizeof(double));
    double* k = malloc((size_t)p * sizeof(double));
    double e;
    bool ok = levinson(rb.data, p, a, &e, k);
    sig_buf_free(&rb);
    if (!ok) { free(a); free(k); return NULL; }
    return triple(a, p + 1, e, k, p);
}

Expr* builtin_linear_prediction_coefficients(Expr* res) {
    const Expr* meth = NULL;
    const OptEntry ents[1] = { { "Method", &meth, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "LinearPredictionCoefficients", ents, 1, &argc)) return NULL;
    if (argc != 2) return NULL;
    int64_t p;
    if (!sig_scalar_int(res->data.function.args[1], &p) || p < 1) return NULL;
    int m = 0;                              /* 0 autocorrelation, 1 Burg, 2 covariance */
    if (meth && !(meth->type == EXPR_SYMBOL && meth->data.symbol.name == SYM_Automatic)) {
        if (meth->type == EXPR_STRING && strcmp(meth->data.string, "Autocorrelation") == 0) m = 0;
        else if (meth->type == EXPR_STRING && strcmp(meth->data.string, "Burg") == 0) m = 1;
        else if (meth->type == EXPR_STRING && strcmp(meth->data.string, "Covariance") == 0) m = 2;
        else { mth_message("LinearPredictionCoefficients", "optx", "Invalid setting for the option Method."); return NULL; }
    }
    SigBuf xb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &xb)) return NULL;
    int64_t N = xb.n;
    if (N <= p + (m == 2 ? p : 0)) {
        mth_message("LinearPredictionCoefficients", "len", "The signal is too short for order %lld.", (long long)p);
        sig_buf_free(&xb);
        return NULL;
    }
    const double* x = xb.data;
    double* a = calloc((size_t)(p + 1), sizeof(double));
    double e = 0.0;
    bool ok = true;
    if (m == 0) {
        double* r = malloc((size_t)(p + 1) * sizeof(double));
        for (int64_t l = 0; l <= p; l++) {
            double s = 0.0;
            for (int64_t i = 0; i + l < N; i++) s += x[i] * x[i + l];
            r[l] = s / (double)N;
        }
        double* k = malloc((size_t)p * sizeof(double));
        ok = levinson(r, p, a, &e, k);
        free(r); free(k);
    } else if (m == 1) {
        /* MATLAB arburg */
        double* ef = malloc((size_t)N * sizeof(double));
        double* eb = malloc((size_t)N * sizeof(double));
        double* an = malloc((size_t)(p + 1) * sizeof(double));
        memcpy(ef, x, (size_t)N * sizeof(double));
        memcpy(eb, x, (size_t)N * sizeof(double));
        double E = 0.0;
        for (int64_t i = 0; i < N; i++) E += x[i] * x[i];
        E /= (double)N;
        a[0] = 1.0;
        int64_t len = N;
        for (int64_t mm = 1; mm <= p; mm++) {
            /* efp = ef[1..len), ebp = eb[0..len-1) */
            double num = 0.0, den = 0.0;
            for (int64_t i = 0; i < len - 1; i++) {
                num += eb[i] * ef[i + 1];
                den += ef[i + 1] * ef[i + 1] + eb[i] * eb[i];
            }
            double km = -2.0 * num / den;
            for (int64_t i = 0; i < len - 1; i++) {
                double f = ef[i + 1], bk = eb[i];
                ef[i] = f + km * bk;
                eb[i] = bk + km * f;
            }
            len--;
            for (int64_t j = 0; j <= mm; j++) an[j] = (j < mm ? a[j] : 0.0) + km * (j >= 1 ? a[mm - j] : 0.0);
            memcpy(a, an, (size_t)(mm + 1) * sizeof(double));
            E *= (1.0 - km * km);
        }
        e = E;
        free(ef); free(eb); free(an);
    } else {
        /* MATLAB arcov: X = toeplitz(x[p..N), x[p..0]) / sqrt(N - p) */
        int64_t R = N - p;
        double sc = 1.0 / sqrt((double)R);
        double* M = malloc((size_t)(R * p) * sizeof(double));
        double* d = malloc((size_t)R * sizeof(double));
        for (int64_t i = 0; i < R; i++) {
            d[i] = x[p + i] * sc;
            for (int64_t j = 0; j < p; j++) M[i * p + j] = x[p + i - 1 - j] * sc;
        }
        double* sol = malloc((size_t)R * sizeof(double));
        memcpy(sol, d, (size_t)R * sizeof(double));
        double* Mc = malloc((size_t)(R * p) * sizeof(double));
        memcpy(Mc, M, (size_t)(R * p) * sizeof(double));
        ok = sig_lstsq(R, p, Mc, sol);
        if (ok) {
            a[0] = 1.0;
            for (int64_t j = 0; j < p; j++) a[j + 1] = -sol[j];
            /* e = |X1' X a| */
            double acc = 0.0;
            for (int64_t i = 0; i < R; i++) {
                double xa = d[i];
                for (int64_t j = 0; j < p; j++) xa += M[i * p + j] * a[j + 1];
                acc += d[i] * xa;
            }
            e = fabs(acc);
        }
        free(M); free(d); free(sol); free(Mc);
    }
    sig_buf_free(&xb);
    if (!ok) { free(a); return NULL; }
    Expr* ea = sig_emit_vec(NULL, p + 1, a, false);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ ea, expr_new_real(e) }, 2);
}

/* ---- PronyFit ------------------------------------------------------------------------ */

/* the discrete model sum b_k z^(L-1-k) / sum a_k z^(L-1-k) */
static Expr* zmodel(const double* b, int64_t nb, const double* a, int64_t na, double tau) {
    int64_t L = nb > na ? nb : na;
    Expr* z = parse_expression("\\[FormalZ]");
    Expr** tn = malloc((size_t)L * sizeof(Expr*));
    Expr** td = malloc((size_t)L * sizeof(Expr*));
    for (int64_t k = 0; k < L; k++) {
        Expr* pw = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(z), expr_new_integer(L - 1 - k) }, 2);
        Expr* pw2 = expr_copy(pw);
        tn[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(k < nb ? b[k] : 0.0), pw }, 2);
        td[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(k < na ? a[k] : 0.0), pw2 }, 2);
    }
    Expr* num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), tn, (size_t)L));
    Expr* den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), td, (size_t)L));
    free(tn); free(td);
    Expr* pair = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ num }, 1) }, 1), den }, 2);
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
        expr_new_symbol("SamplingPeriod"), tau == 1.0 ? expr_new_integer(1) : expr_new_real(tau) }, 2);
    return expr_new_function(expr_new_symbol("TransferFunctionModel"), (Expr*[]){ pair, z, rule }, 3);
}

/* MATLAB prony: b (nb+1), a (na+1) */
static bool prony(const double* h, int64_t K1, int64_t M, int64_t N, double* b, double* a) {
    int64_t K = K1 - 1;
    if (K <= (M > N ? M : N)) return false;
    /* H(i, j) = h[i - j] (i >= j), the (K+1) x (K+1) lower-triangular Toeplitz */
    #define H(i, j) ((i) >= (j) ? h[(i) - (j)] : 0.0)
    int64_t R = K - M;                  /* rows M+1 .. K */
    double* A = malloc((size_t)(R * (N > 0 ? N : 1)) * sizeof(double));
    double* rhs = malloc((size_t)R * sizeof(double));
    for (int64_t i = 0; i < R; i++) {
        rhs[i] = H(M + 1 + i, 0);
        for (int64_t j = 0; j < N; j++) A[i * N + j] = H(M + 1 + i, 1 + j);
    }
    bool ok = N == 0 || sig_lstsq(R, N, A, rhs);
    if (ok) {
        a[0] = 1.0;
        for (int64_t j = 0; j < N; j++) a[j + 1] = -rhs[j];
        /* b = a H1', H1 = H(0..M, 0..N) */
        for (int64_t i = 0; i <= M; i++) {
            double s = 0.0;
            for (int64_t j = 0; j <= N; j++) s += a[j] * H(i, j);
            b[i] = s;
        }
    }
    #undef H
    free(A); free(rhs);
    return ok;
}

/* filter(1, a, x) */
static void allpole(const double* a, int64_t na, const double* x, int64_t n, double* y) {
    for (int64_t i = 0; i < n; i++) {
        double s = x[i];
        for (int64_t j = 1; j < na && j <= i; j++) s -= a[j] * y[i - j];
        y[i] = s / a[0];
    }
}

Expr* builtin_prony_fit(Expr* res) {
    const Expr* meth = NULL;
    const OptEntry ents[1] = { { "Method", &meth, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "PronyFit", ents, 1, &argc)) return NULL;
    if (argc != 2) return NULL;
    const Expr* o = res->data.function.args[1];
    int64_t nb, na;
    if (o->type != EXPR_FUNCTION || o->data.function.arg_count != 2
        || !sig_scalar_int(o->data.function.args[0], &nb) || !sig_scalar_int(o->data.function.args[1], &na)
        || nb < 0 || na < 0) return NULL;
    bool stmcb = false;
    if (meth && !(meth->type == EXPR_SYMBOL && meth->data.symbol.name == SYM_Automatic)) {
        if (meth->type == EXPR_STRING && strcmp(meth->data.string, "SteiglitzMcBride") == 0) stmcb = true;
        else if (!(meth->type == EXPR_STRING && strcmp(meth->data.string, "Prony") == 0)) {
            mth_message("PronyFit", "optx", "Invalid setting for the option Method.");
            return NULL;
        }
    }
    SigBuf hb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &hb)) return NULL;
    int64_t L = hb.n;
    double* b = calloc((size_t)(nb + 1), sizeof(double));
    double* a = calloc((size_t)(na + 1), sizeof(double));
    bool ok = prony(hb.data, L, nb, na, b, a);
    if (!ok) mth_message("PronyFit", "len", "The response needs more than Max[nb, na] + 1 samples.");
    if (ok && stmcb) {
        /* MATLAB stmcb with an impulse input, 5 iterations from Prony's a */
        int64_t P = na, Q = nb;
        double* u = malloc((size_t)L * sizeof(double));
        double* v = malloc((size_t)L * sizeof(double));
        double* imp = calloc((size_t)L, sizeof(double));
        imp[0] = 1.0;
        int64_t cols = P + Q + 1;
        double* T = malloc((size_t)(L * cols) * sizeof(double));
        double* rhs = malloc((size_t)L * sizeof(double));
        for (int it = 0; ok && it < 5; it++) {
            allpole(a, na + 1, hb.data, L, u);
            allpole(a, na + 1, imp, L, v);
            /* T = [-C1 C2], C1 = convmtx(u, p+1), C2 = convmtx(v, q+1) (first L rows);
             * c = T(:, 2:end) \ (-T(:, 1)) */
            for (int64_t i = 0; i < L; i++) {
                rhs[i] = u[i];                               /* -(-C1(i, 1)) */
                for (int64_t j = 1; j <= P; j++) T[i * cols + (j - 1)] = -(i - j >= 0 ? u[i - j] : 0.0);
                for (int64_t j = 0; j <= Q; j++) T[i * cols + P + j] = i - j >= 0 ? v[i - j] : 0.0;
            }
            ok = sig_lstsq(L, cols, T, rhs);
            if (ok) {
                a[0] = 1.0;
                for (int64_t j = 0; j < P; j++) a[j + 1] = rhs[j];
                for (int64_t j = 0; j <= Q; j++) b[j] = rhs[P + j];
            }
        }
        free(u); free(v); free(imp); free(T); free(rhs);
    }
    sig_buf_free(&hb);
    Expr* r = ok ? zmodel(b, nb + 1, a, na + 1, 1.0) : NULL;
    free(b); free(a);
    return r;
}

/* ---- FrequencyResponseFit (invfreqz / invfreqs, equation error) -------------------- */

Expr* builtin_frequency_response_fit(Expr* res) {
    const Expr* tauo = NULL;
    const OptEntry ents[1] = { { "SamplingPeriod", &tauo, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "FrequencyResponseFit", ents, 1, &argc)) return NULL;
    if (argc != 2) return NULL;
    double tau = 1.0;
    bool discrete = true;
    if (tauo) {
        if (tauo->type == EXPR_SYMBOL && tauo->data.symbol.name == SYM_None) discrete = false;
        else if (!sig_scalar_real(tauo, &tau) || !(tau > 0.0)) return NULL;
    }
    const Expr* o = res->data.function.args[1];
    int64_t nb, na;
    if (o->type != EXPR_FUNCTION || o->data.function.arg_count != 2
        || !sig_scalar_int(o->data.function.args[0], &nb) || !sig_scalar_int(o->data.function.args[1], &na)
        || nb < 0 || na < 0) return NULL;
    Expr* owned = NULL;
    const Expr* d = sig_list_view(res->data.function.args[0], &owned);
    double *w = NULL, *h = NULL;
    int64_t nw = 0, nh = 0;
    bool hc = false;
    bool ok = d->type == EXPR_FUNCTION && d->data.function.arg_count == 2
        && sig_vector_real(d->data.function.args[0], &w, &nw)
        && sig_vector_cplx(d->data.function.args[1], &h, &nh, &hc) && nw == nh && nw > 0;
    expr_free(owned);
    if (!ok) { free(w); free(h); return NULL; }
    int64_t nt = na + nb + 1;
    /* D[f][j]: complex; the normal equations R th = Vd (real parts) */
    double* D = malloc((size_t)(nw * nt) * 2 * sizeof(double));
    double* Vrhs = malloc((size_t)nw * 2 * sizeof(double));
    for (int64_t f = 0; f < nw; f++) {
        double wf = discrete ? w[f] * tau : w[f];
        Cx hf = cx(h[2*f], h[2*f+1]);
        for (int64_t j = 0; j < na; j++) {
            Cx om;
            if (discrete) om = cx(cos(-(double)(j + 1) * wf), sin(-(double)(j + 1) * wf));   /* e^{-i (j+1) w} */
            else {
                /* (i w)^(na - 1 - j)... OM(na:-1:1) = s^(na-1), ..., s^0 */
                int64_t pw = na - 1 - j;
                Cx s = cx(0.0, wf), acc = cx(1.0, 0.0);
                for (int64_t q = 0; q < pw; q++) acc = cmul(acc, s);
                om = acc;
            }
            Cx v = cmul(om, hf);
            D[2*(f * nt + j)] = v.r; D[2*(f * nt + j) + 1] = v.i;
        }
        for (int64_t j = 0; j <= nb; j++) {
            Cx om;
            if (discrete) om = cx(cos(-(double)j * wf), sin(-(double)j * wf));
            else {
                int64_t pw = nb - j;
                Cx s = cx(0.0, wf), acc = cx(1.0, 0.0);
                for (int64_t q = 0; q < pw; q++) acc = cmul(acc, s);
                om = acc;
            }
            D[2*(f * nt + na + j)] = -om.r; D[2*(f * nt + na + j) + 1] = -om.i;
        }
        Cx rh;
        if (discrete) rh = cx(-hf.r, -hf.i);
        else {
            Cx s = cx(0.0, wf), acc = cx(1.0, 0.0);
            for (int64_t q = 0; q < na; q++) acc = cmul(acc, s);
            Cx t = cmul(hf, acc);
            rh = cx(-t.r, -t.i);
        }
        Vrhs[2*f] = rh.r; Vrhs[2*f+1] = rh.i;
    }
    double* R = calloc((size_t)(nt * nt), sizeof(double));
    double* Vd = calloc((size_t)nt, sizeof(double));
    for (int64_t i = 0; i < nt; i++) {
        for (int64_t j = 0; j < nt; j++) {
            double s = 0.0;
            for (int64_t f = 0; f < nw; f++)   /* Re(conj(D_fi) D_fj) */
                s += D[2*(f*nt+i)] * D[2*(f*nt+j)] + D[2*(f*nt+i)+1] * D[2*(f*nt+j)+1];
            R[i * nt + j] = s;
        }
        double s = 0.0;
        for (int64_t f = 0; f < nw; f++) s += D[2*(f*nt+i)] * Vrhs[2*f] + D[2*(f*nt+i)+1] * Vrhs[2*f+1];
        Vd[i] = s;
    }
    free(D); free(Vrhs); free(w); free(h);
    /* R th = Vd by LU with partial pivoting (MATLAB's R\Vd): R's columns span
     * powers of w, so a rank-revealing least-squares solve would misjudge it */
    double* Rc = malloc((size_t)(nt * nt) * 2 * sizeof(double));
    double* vc = malloc((size_t)nt * 2 * sizeof(double));
    for (int64_t i = 0; i < nt * nt; i++) { Rc[2*i] = R[i]; Rc[2*i+1] = 0.0; }
    for (int64_t i = 0; i < nt; i++) { vc[2*i] = Vd[i]; vc[2*i+1] = 0.0; }
    ok = sig_solve_cplx(nt, Rc, vc);
    for (int64_t i = 0; ok && i < nt; i++) Vd[i] = vc[2*i];
    free(Rc); free(vc);
    free(R);
    if (!ok) { free(Vd); return NULL; }
    double* a = malloc((size_t)(na + 1) * sizeof(double));
    double* b = malloc((size_t)(nb + 1) * sizeof(double));
    a[0] = 1.0;
    for (int64_t j = 0; j < na; j++) a[j + 1] = Vd[j];
    for (int64_t j = 0; j <= nb; j++) b[j] = Vd[na + j];
    free(Vd);
    Expr* r;
    if (discrete) {
        r = zmodel(b, nb + 1, a, na + 1, tau);
    } else {
        /* descending powers of s */
        Expr* s = parse_expression("\\[FormalS]");
        Expr** tn = malloc((size_t)(nb + 1) * sizeof(Expr*));
        Expr** td = malloc((size_t)(na + 1) * sizeof(Expr*));
        for (int64_t k = 0; k <= nb; k++)
            tn[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(b[k]),
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(s), expr_new_integer(nb - k) }, 2) }, 2);
        for (int64_t k = 0; k <= na; k++)
            td[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(a[k]),
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(s), expr_new_integer(na - k) }, 2) }, 2);
        Expr* num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), tn, (size_t)(nb + 1)));
        Expr* den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), td, (size_t)(na + 1)));
        free(tn); free(td);
        Expr* pair = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ num }, 1) }, 1), den }, 2);
        r = expr_new_function(expr_new_symbol("TransferFunctionModel"), (Expr*[]){ pair, s }, 2);
    }
    free(a); free(b);
    return r;
}
