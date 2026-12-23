/* fit_convex.c — convex fitting objectives with non-smooth terms: IRLS with
 * kink smoothing, and an exact active-set polish.  See fit_convex.h.
 *
 * Why not FindMinimum: an L1 / deadzone / LASSO / TV objective has kinks, and a
 * gradient method on a badly scaled basis (x^4 up to 8e5 next to 1) stopped far
 * from the optimum -- a Huber fit came back as 3.5e-11 + 5.4e-10 x + ... with
 * an objective of 6.76 against 0.0030, a LASSO coordinate descent at 2.8x the
 * optimum, a max-norm+TV fit at 0.2288 against the LP optimum 0.2170.  IRLS
 * solves a sequence of weighted least-squares problems by QR on equilibrated
 * columns, which is insensitive to the basis scaling, and the polish lands on
 * the exact optimum of the piecewise-quadratic objective.
 */
#include "fit_convex.h"
#include "fit.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---- the objective ---- */

static size_t fc_rows(FitRegKind kd, size_t k) {
    switch (kd) {
        case FIT_REG_TIKHONOV: case FIT_REG_LASSO:           return k;
        case FIT_REG_VARIATION: case FIT_REG_TOTALVARIATION: return k >= 2 ? k - 1 : 0;
        case FIT_REG_CURVATURE:                              return k >= 3 ? k - 2 : 0;
        default:                                             return 0;
    }
}

static void fc_row(FitRegKind kd, size_t i, size_t k, double* row) {
    memset(row, 0, sizeof(double) * k);
    switch (kd) {
        case FIT_REG_TIKHONOV: case FIT_REG_LASSO:
            row[i] = 1.0; break;
        case FIT_REG_VARIATION: case FIT_REG_TOTALVARIATION:
            row[i] = -1.0; row[i + 1] = 1.0; break;
        case FIT_REG_CURVATURE:
            row[i] = 1.0; row[i + 1] = -2.0; row[i + 2] = 1.0; break;
        default: break;
    }
}

bool fit_convex_init(FitConvex* cv, const FitOpts* opts, size_t k) {
    memset(cv, 0, sizeof(*cv));
    cv->k = k;
    cv->dlam = 1.0;
    switch (opts->norm_kind) {
        case FIT_NORM_L2: cv->dkind = FC_SQ;  break;
        case FIT_NORM_L1: cv->dkind = FC_ABS; break;
        case FIT_NORM_HUBER:
        case FIT_NORM_DEADZONE:
            cv->dkind = opts->norm_kind == FIT_NORM_HUBER ? FC_HUBER : FC_DEAD;
            if (!fit_value_to_double(opts->norm_alpha, &cv->dalpha) || !(cv->dalpha >= 0.0))
                return false;
            break;
        default: return false;            /* max-norm, user norm, penalty */
    }
    size_t m = 0;
    for (size_t t = 0; t < opts->nreg; t++) {
        FitRegKind kd = opts->reg[t].kind;
        double lam;
        if (kd == FIT_REG_FUNCTION) return false;
        if (!fit_value_to_double(opts->reg[t].param, &lam) || !(lam >= 0.0)) return false;
        m += fc_rows(kd, k);
    }
    cv->m = m;
    if (m) {
        cv->G = calloc(m * k, sizeof(double));
        cv->rkind = malloc(sizeof(FcKind) * m);
        cv->rlam = malloc(sizeof(double) * m);
    }
    size_t q = 0;
    for (size_t t = 0; t < opts->nreg; t++) {
        FitRegKind kd = opts->reg[t].kind;
        double lam = 0.0;
        fit_value_to_double(opts->reg[t].param, &lam);
        size_t rows = fc_rows(kd, k);
        FcKind fk = (kd == FIT_REG_LASSO || kd == FIT_REG_TOTALVARIATION) ? FC_ABS : FC_SQ;
        for (size_t i = 0; i < rows; i++, q++) {
            fc_row(kd, i, k, cv->G + q * k);
            cv->rkind[q] = fk;
            cv->rlam[q] = lam;
        }
    }
    return true;
}

void fit_convex_free(FitConvex* cv) {
    free(cv->G); free(cv->rkind); free(cv->rlam);
    memset(cv, 0, sizeof(*cv));
}

bool fit_convex_nonsmooth(const FitConvex* cv) {
    if (cv->dkind == FC_ABS || cv->dkind == FC_DEAD) return true;
    for (size_t q = 0; q < cv->m; q++) if (cv->rkind[q] == FC_ABS) return true;
    return false;
}

static double fc_phi(FcKind kd, double lam, double alpha, double t) {
    double a = fabs(t);
    switch (kd) {
        case FC_SQ:    return lam * t * t;
        case FC_ABS:   return lam * a;
        case FC_HUBER: return a <= alpha ? t * t : alpha * (2.0 * a - alpha);
        case FC_DEAD:  return a > alpha ? lam * (a - alpha) : 0.0;
    }
    return 0.0;
}

static double fc_gc(const FitConvex* cv, size_t q, const double* c) {
    double s = 0.0;
    for (size_t j = 0; j < cv->k; j++) s += cv->G[q * cv->k + j] * c[j];
    return s;
}

double fit_convex_value(const FitConvex* cv, const double* r, size_t n, const double* c) {
    double v = 0.0;
    for (size_t i = 0; i < n; i++) v += fc_phi(cv->dkind, cv->dlam, cv->dalpha, r[i]);
    for (size_t q = 0; q < cv->m; q++) v += fc_phi(cv->rkind[q], cv->rlam[q], 0.0, fc_gc(cv, q, c));
    return v;
}

/* Weight phi'(t) / (2t) of one term, the kink smoothed by eps. */
static double fc_w(FcKind kd, double lam, double alpha, double t, double eps) {
    double a = fabs(t);
    switch (kd) {
        case FC_SQ:    return lam;
        case FC_ABS:   return lam / (2.0 * sqrt(t * t + eps * eps));
        case FC_HUBER: return a <= alpha ? 1.0 : alpha / a;
        case FC_DEAD: {
            double ae = sqrt(t * t + eps * eps), u = ae - alpha;
            double step = 0.5 * (1.0 + u / sqrt(u * u + eps * eps));
            return lam * step / (2.0 * ae);
        }
    }
    return 0.0;
}

void fit_convex_weights(const FitConvex* cv, const double* r, size_t n, const double* c,
                        double eps, double* w, double* wr) {
    for (size_t i = 0; i < n; i++) w[i] = fc_w(cv->dkind, cv->dlam, cv->dalpha, r[i], eps);
    for (size_t q = 0; q < cv->m; q++)
        wr[q] = fc_w(cv->rkind[q], cv->rlam[q], 0.0, fc_gc(cv, q, c), eps);
}

void fit_convex_eps_range(const FitConvex* cv, const double* r, size_t n, const double* c,
                          double* eps0, double* eps_min) {
    double rs = 0.0, gs = 0.0;
    for (size_t i = 0; i < n; i++) if (fabs(r[i]) > rs) rs = fabs(r[i]);
    for (size_t q = 0; q < cv->m; q++) { double g = fabs(fc_gc(cv, q, c)); if (g > gs) gs = g; }
    double s = rs > gs ? rs : gs;
    if (!(s > 0.0)) s = 1.0;
    *eps0 = s;
    *eps_min = 1e-14 * s;
}

/* ---- dense helpers ---- */

/* Weighted least squares min || [sqrt(w) A; sqrt(wr) G] c - [sqrt(w) b; 0] ||
 * by Householder QR on unit-norm columns (scaled back afterwards). */
static bool fc_wls(const double* A, const double* b, size_t n, size_t k,
                   const double* w, const FitConvex* cv, const double* wr, double* c) {
    size_t m = n + cv->m;
    double* M = malloc(sizeof(double) * (m ? m : 1) * (k ? k : 1));   /* column-major */
    double* y = malloc(sizeof(double) * (m ? m : 1));
    double* sc = malloc(sizeof(double) * (k ? k : 1));
    if (!M || !y || !sc) { free(M); free(y); free(sc); return false; }
    for (size_t i = 0; i < n; i++) {
        double s = sqrt(w[i] > 0.0 ? w[i] : 0.0);
        for (size_t j = 0; j < k; j++) M[j * m + i] = s * A[i * k + j];
        y[i] = s * b[i];
    }
    for (size_t q = 0; q < cv->m; q++) {
        double s = sqrt(wr[q] > 0.0 ? wr[q] : 0.0);
        for (size_t j = 0; j < k; j++) M[j * m + n + q] = s * cv->G[q * k + j];
        y[n + q] = 0.0;
    }
    double cmax = 0.0;
    for (size_t j = 0; j < k; j++) {
        double s2 = 0.0;
        for (size_t i = 0; i < m; i++) s2 += M[j * m + i] * M[j * m + i];
        sc[j] = sqrt(s2);
        if (sc[j] > cmax) cmax = sc[j];
    }
    for (size_t j = 0; j < k; j++) {
        if (!(sc[j] > 1e-300 * (cmax > 0.0 ? cmax : 1.0))) sc[j] = 1.0;
        for (size_t i = 0; i < m; i++) M[j * m + i] /= sc[j];
    }
    /* Householder QR, then back substitution; a column that vanishes in the
     * reduction gets coefficient 0 (minimum-norm in that direction). */
    double* rdiag = malloc(sizeof(double) * (k ? k : 1));
    for (size_t j = 0; j < k; j++) {
        double* a = M + j * m;
        double nrm = 0.0;
        for (size_t i = j; i < m; i++) nrm += a[i] * a[i];
        nrm = sqrt(nrm);
        if (nrm < 1e-14) { rdiag[j] = 0.0; continue; }
        double alpha = a[j] > 0.0 ? -nrm : nrm;
        a[j] -= alpha;
        double vtv = 0.0;
        for (size_t i = j; i < m; i++) vtv += a[i] * a[i];
        double beta = 2.0 / vtv;
        for (size_t t = j + 1; t < k; t++) {
            double* at = M + t * m;
            double s = 0.0;
            for (size_t i = j; i < m; i++) s += a[i] * at[i];
            s *= beta;
            for (size_t i = j; i < m; i++) at[i] -= s * a[i];
        }
        double s = 0.0;
        for (size_t i = j; i < m; i++) s += a[i] * y[i];
        s *= beta;
        for (size_t i = j; i < m; i++) y[i] -= s * a[i];
        rdiag[j] = alpha;
    }
    for (size_t jj = k; jj-- > 0; ) {
        if (rdiag[jj] == 0.0) { c[jj] = 0.0; continue; }
        double s = y[jj];
        for (size_t t = jj + 1; t < k; t++) s -= M[t * m + jj] * c[t];
        c[jj] = s / rdiag[jj];
    }
    for (size_t j = 0; j < k; j++) c[j] /= sc[j];
    free(M); free(y); free(sc); free(rdiag);
    return true;
}

/* LU with partial pivoting: solve the d x d system K x = rhs (both destroyed). */
static bool fc_lu_solve(double* K, double* rhs, size_t d, double* x) {
    double amax = 0.0;
    for (size_t i = 0; i < d * d; i++) if (fabs(K[i]) > amax) amax = fabs(K[i]);
    double tol = 1e-13 * (amax > 0.0 ? amax : 1.0);
    for (size_t col = 0; col < d; col++) {
        size_t piv = col; double best = fabs(K[col * d + col]);
        for (size_t r = col + 1; r < d; r++)
            if (fabs(K[r * d + col]) > best) { best = fabs(K[r * d + col]); piv = r; }
        if (best <= tol) return false;
        if (piv != col) {
            for (size_t t = 0; t < d; t++) {
                double tmp = K[col * d + t]; K[col * d + t] = K[piv * d + t]; K[piv * d + t] = tmp;
            }
            double tmp = rhs[col]; rhs[col] = rhs[piv]; rhs[piv] = tmp;
        }
        for (size_t r = col + 1; r < d; r++) {
            double f = K[r * d + col] / K[col * d + col];
            if (f == 0.0) continue;
            for (size_t t = col; t < d; t++) K[r * d + t] -= f * K[col * d + t];
            rhs[r] -= f * rhs[col];
        }
    }
    for (size_t i = d; i-- > 0; ) {
        double s = rhs[i];
        for (size_t t = i + 1; t < d; t++) s -= K[i * d + t] * x[t];
        x[i] = s / K[i * d + i];
    }
    return true;
}

/* ---- the active-set polish ---- */

typedef struct { size_t q; double dist; double target; double g; } FcCand;

static int fc_cand_cmp(const void* a, const void* b) {
    double x = ((const FcCand*)a)->dist, y = ((const FcCand*)b)->dist;
    return x < y ? -1 : (x > y ? 1 : 0);
}

static bool fc_polish(const FitConvex* cv, const double* A, const double* r,
                      size_t n, const double* c, double* c_out, bool force_k, size_t extra);

bool fit_convex_polish_step(const FitConvex* cv, const double* A, const double* r,
                            size_t n, const double* c, double* c_out) {
    return fc_polish(cv, A, r, n, c, c_out, false, 0);
}

/* force_k: take the k kink terms NEAREST their kinks whatever their distance
 * (an LP vertex has exactly k active terms -- IRLS approaches it only
 * linearly, so a fixed tolerance can leave too few and the KKT singular);
 * otherwise the terms within 1e-6 of a kink. */
static bool fc_polish(const FitConvex* cv, const double* A, const double* r,
                      size_t n, const double* c, double* c_out, bool force_k, size_t extra) {
    size_t k = cv->k, nt = n + cv->m;
    double cnorm = 0.0;
    for (size_t j = 0; j < k; j++) cnorm += c[j] * c[j];
    cnorm = sqrt(cnorm);
    double* H = calloc(k * k, sizeof(double));
    double* g = calloc(k, sizeof(double));
    FcCand* cand = malloc(sizeof(FcCand) * (nt ? nt : 1));
    size_t nc = 0;
    for (size_t q = 0; q < nt; q++) {
        bool data = q < n;
        const double* a = data ? A + q * k : cv->G + (q - n) * k;
        FcKind kd = data ? cv->dkind : cv->rkind[q - n];
        double lam = data ? cv->dlam : cv->rlam[q - n];
        double alpha = data ? cv->dalpha : 0.0;
        double t = data ? r[q] : fc_gc(cv, q - n, c);
        double an = 0.0;
        for (size_t j = 0; j < k; j++) an += a[j] * a[j];
        an = sqrt(an);
        double scale = an * cnorm + fabs(t) + 1e-300;
        double coef_g = 0.0, coef_h = 0.0;           /* gradient / curvature multipliers */
        double s = t > 0.0 ? 1.0 : (t < 0.0 ? -1.0 : 0.0);
        switch (kd) {
            case FC_SQ:    coef_h = 2.0 * lam; coef_g = 2.0 * lam * t; break;
            case FC_HUBER:
                if (fabs(t) <= alpha) { coef_h = 2.0; coef_g = 2.0 * t; }
                else coef_g = 2.0 * alpha * s;
                break;
            case FC_ABS: {
                double dist = fabs(t) / scale;
                cand[nc].q = q; cand[nc].dist = dist; cand[nc].target = 0.0;
                cand[nc].g = lam * s; nc++;
                break;
            }
            case FC_DEAD: {
                double dist = fabs(fabs(t) - alpha) / scale;
                cand[nc].q = q; cand[nc].dist = dist; cand[nc].target = s * alpha;
                cand[nc].g = fabs(t) > alpha ? lam * s : 0.0; nc++;
                break;
            }
        }
        if (coef_g != 0.0) for (size_t j = 0; j < k; j++) g[j] += coef_g * a[j];
        if (coef_h != 0.0)
            for (size_t p = 0; p < k; p++)
                for (size_t u = 0; u < k; u++) H[p * k + u] += coef_h * a[p] * a[u];
    }
    qsort(cand, nc, sizeof(FcCand), fc_cand_cmp);
    /* the kink terms that are not taken active contribute their one-sided
     * gradient; decide which are active first */
    size_t limit = nc;
    if (!force_k) {
        limit = 0;
        while (limit < nc && cand[limit].dist <= 1e-6) limit++;
        /* extra: also take the next `extra` nearest kink terms active (the
         * greedy activation of fc_finish) */
        limit = limit + extra < nc ? limit + extra : nc;
    }
    /* Keep at most k linearly independent active rows (Gram-Schmidt). */
    double* basis = malloc(sizeof(double) * k * k);
    size_t* act = malloc(sizeof(size_t) * (k ? k : 1));
    double* tgt = malloc(sizeof(double) * (k ? k : 1));
    size_t na = 0;
    bool* taken = calloc(nc ? nc : 1, sizeof(bool));
    for (size_t i = 0; i < limit && na < k; i++) {
        size_t q = cand[i].q;
        const double* a = q < n ? A + q * k : cv->G + (q - n) * k;
        double* v = basis + na * k;
        memcpy(v, a, sizeof(double) * k);
        double n0 = 0.0;
        for (size_t j = 0; j < k; j++) n0 += v[j] * v[j];
        for (size_t b = 0; b < na; b++) {
            double d = 0.0;
            for (size_t j = 0; j < k; j++) d += v[j] * basis[b * k + j];
            for (size_t j = 0; j < k; j++) v[j] -= d * basis[b * k + j];
        }
        double n1 = 0.0;
        for (size_t j = 0; j < k; j++) n1 += v[j] * v[j];
        if (!(n1 > 1e-20 * n0)) continue;              /* dependent */
        n1 = sqrt(n1);
        for (size_t j = 0; j < k; j++) v[j] /= n1;
        act[na] = q;
        tgt[na] = cand[i].target;
        taken[i] = true;
        na++;
    }
    for (size_t i = 0; i < nc; i++) {             /* the inactive kink terms */
        if (taken[i] || cand[i].g == 0.0) continue;
        size_t q = cand[i].q;
        const double* a = q < n ? A + q * k : cv->G + (q - n) * k;
        for (size_t j = 0; j < k; j++) g[j] += cand[i].g * a[j];
    }
    free(taken);
    /* KKT for the step d:  [H  Aa'; Aa 0] [d; mu] = [-g; target - t_act] */
    size_t dsz = k + na;
    double* K = calloc(dsz * dsz, sizeof(double));
    double* rhs = calloc(dsz, sizeof(double));
    double* x = calloc(dsz, sizeof(double));
    for (size_t p = 0; p < k; p++) {
        for (size_t u = 0; u < k; u++) K[p * dsz + u] = H[p * k + u];
        rhs[p] = -g[p];
    }
    for (size_t i = 0; i < na; i++) {
        size_t q = act[i];
        const double* a = q < n ? A + q * k : cv->G + (q - n) * k;
        double t = q < n ? r[q] : fc_gc(cv, q - n, c);
        for (size_t j = 0; j < k; j++) {
            K[(k + i) * dsz + j] = a[j];
            K[j * dsz + k + i] = a[j];
        }
        rhs[k + i] = tgt[i] - t;
    }
    bool ok = fc_lu_solve(K, rhs, dsz, x);
    if (ok) for (size_t j = 0; j < k; j++) c_out[j] = c[j] + x[j];
    free(H); free(g); free(cand); free(basis); free(act); free(tgt); free(K); free(rhs); free(x);
    return ok;
}

/* ---- local vertex search (piecewise-linear objectives) ---- */

/* True when every term is |.|-type: the objective is piecewise linear, its
 * optimum a vertex where k independent terms sit on their kinks. */
static bool fc_kinked_data(const FitConvex* cv) {
    return cv->dkind == FC_ABS;
}

/* From c, try the vertex of every k-subset of the 2k kink terms nearest
 * their kinks (a combinatorial simplex step), move to the best one while it
 * lowers the objective.  An LP's flat directions (points inside a deadzone
 * carry no gradient) leave IRLS ~1e-3 from the vertex, where "the k nearest"
 * is the wrong set; among the nearest 2k the right one is. */
static void fc_vertex_search(const double* A, const double* b, size_t n, size_t k,
                             const FitConvex* cv, double* c, double* fbest,
                             void (*resid)(const double*, const double*, size_t, size_t,
                                           const double*, double*)) {
    if (k == 0 || k > 8) return;
    size_t nt = n + cv->m;
    double* r = malloc(sizeof(double) * (n ? n : 1));
    FcCand* cand = malloc(sizeof(FcCand) * (nt ? nt : 1));
    double* K = malloc(sizeof(double) * k * k);
    double* rhs = malloc(sizeof(double) * k);
    double* cn = malloc(sizeof(double) * k);
    double* cbest = malloc(sizeof(double) * k);
    double* rr = malloc(sizeof(double) * (n ? n : 1));
    for (int round = 0; round < 50; round++) {
        resid(A, b, n, k, c, r);
        double cnorm = 0.0;
        for (size_t j = 0; j < k; j++) cnorm += c[j] * c[j];
        cnorm = sqrt(cnorm);
        size_t nk = 0;                    /* the terms with a kink at 0 */
        for (size_t q = 0; q < nt; q++) {
            if ((q < n ? cv->dkind : cv->rkind[q - n]) != FC_ABS) continue;
            const double* a = q < n ? A + q * k : cv->G + (q - n) * k;
            double t = q < n ? r[q] : fc_gc(cv, q - n, c), an = 0.0;
            for (size_t j = 0; j < k; j++) an += a[j] * a[j];
            cand[nk].q = q;
            cand[nk].dist = fabs(t) / (sqrt(an) * cnorm + fabs(t) + 1e-300);
            cand[nk].target = 0.0;
            nk++;
        }
        qsort(cand, nk, sizeof(FcCand), fc_cand_cmp);
        size_t pool = 2 * k < nk ? 2 * k : nk;
        if (pool < k) break;
        double fround = *fbest;
        bool moved = false;
        /* enumerate k-subsets of [0, pool) by a bitmask (pool <= 16) */
        for (unsigned mask = 0; mask < (1u << pool); mask++) {
            size_t bits = 0;
            for (unsigned mm = mask; mm; mm &= mm - 1u) bits++;
            if (bits != k) continue;
            size_t row = 0;
            for (size_t i = 0; i < pool; i++) {
                if (!(mask & (1u << i))) continue;
                size_t q = cand[i].q;
                const double* a = q < n ? A + q * k : cv->G + (q - n) * k;
                for (size_t j = 0; j < k; j++) K[row * k + j] = a[j];
                rhs[row] = q < n ? b[q] : 0.0;      /* a . c = beta at the kink */
                row++;
            }
            if (!fc_lu_solve(K, rhs, k, cn)) continue;
            resid(A, b, n, k, cn, rr);
            double f = fit_convex_value(cv, rr, n, cn);
            if (f < fround * (1.0 - 8.0 * DBL_EPSILON)) {
                fround = f;
                memcpy(cbest, cn, sizeof(double) * k);
                moved = true;
            }
        }
        if (!moved) break;
        memcpy(c, cbest, sizeof(double) * k);
        *fbest = fround;
    }
    free(r); free(cand); free(K); free(rhs); free(cn); free(cbest); free(rr);
}

static void fc_resid(const double* A, const double* b, size_t n, size_t k, const double* c, double* r);

/* ---- the exact active-set method (piecewise linear + quadratic) ----
 *
 * For an objective of FC_SQ and FC_ABS terms only -- the 1-norm, the
 * deadzone (split into two 1-norm terms), LASSO, TotalVariation, with or
 * without the 2-norm and quadratic regularizers -- the minimum is found
 * exactly by a primal active-set method.  The state is a set S of ABS terms
 * held on their kink (a_q . c = beta_q) and a sign for every other ABS term;
 * the objective is then a quadratic on the affine set {K c = beta_S}:
 *   - a step to that quadratic's minimum in the null space Z of K (Newton on
 *     the reduced Hessian Z'HZ), or, where Z'HZ is singular and the reduced
 *     gradient has a component in its null space, along that linear descent
 *     direction (a ray: a simplex edge), walked over the breakpoints while the
 *     directional slope stays negative;
 *   - a term whose kink the step reaches joins S;
 *   - at the face's minimum, the multipliers mu of S (grad + K' mu = 0) are
 *     checked against the subgradient bound |mu_q| <= lambda_q, and the most
 *     violating term leaves S, on the side sign(mu_q).
 * Convex, so the first point that passes the check is the global minimum.
 * IRLS's vertex heuristics (the k nearest kinks, a local exchange over the 2k
 * nearest) missed a deadzone + LASSO optimum by 2.5x: its vertex was not among
 * the 2k nearest kinks of the IRLS point. */

/* Every term, data rows then regularization rows, in column-equilibrated
 * coordinates c = D c' (D_j = 1 / the norm of column j over all rows): a
 * monomial basis at x ~ 30 has columns 1 .. 8e5 apart, and a tolerance on
 * the gradient in the user's coordinates stopped short of the optimum. */
typedef struct {
    double* rows; size_t k;
    const double* b; size_t n;
    const FitConvex* cv;
} FcTerms;

static const double* fct_row(const FcTerms* T, size_t q) { return T->rows + q * T->k; }
static double fct_beta(const FcTerms* T, size_t q) { return q < T->n ? T->b[q] : 0.0; }
static FcKind fct_kind(const FcTerms* T, size_t q) { return q < T->n ? T->cv->dkind : T->cv->rkind[q - T->n]; }
static double fct_lam(const FcTerms* T, size_t q) { return q < T->n ? T->cv->dlam : T->cv->rlam[q - T->n]; }

/* Householder QR of the k x m matrix M (row-major, m <= k): Q (k x k,
 * row-major, orthogonal) and R (m x m upper, row-major).  False when a column
 * is dependent on the earlier ones. */
static bool fc_qr(const double* M, size_t k, size_t m, double* Q, double* R) {
    double* W = malloc(sizeof(double) * (k * m > 0 ? k * m : 1));
    memcpy(W, M, sizeof(double) * k * m);
    for (size_t i = 0; i < k; i++)
        for (size_t j = 0; j < k; j++) Q[i * k + j] = i == j ? 1.0 : 0.0;
    double* v = malloc(sizeof(double) * (k ? k : 1));
    double scale = 0.0;
    for (size_t i = 0; i < k * m; i++) scale = fmax(scale, fabs(M[i]));
    bool ok = true;
    for (size_t j = 0; j < m && ok; j++) {
        double nrm = 0.0;
        for (size_t i = j; i < k; i++) nrm += W[i * m + j] * W[i * m + j];
        nrm = sqrt(nrm);
        if (nrm <= 1e-12 * (scale > 0.0 ? scale : 1.0)) { ok = false; break; }
        double alpha = W[j * m + j] > 0.0 ? -nrm : nrm;
        for (size_t i = 0; i < k; i++) v[i] = i < j ? 0.0 : W[i * m + j];
        v[j] -= alpha;
        double vn = 0.0;
        for (size_t i = j; i < k; i++) vn += v[i] * v[i];
        if (vn == 0.0) continue;
        for (size_t c = 0; c < m; c++) {          /* W <- (I - 2vv'/v'v) W */
            double d = 0.0;
            for (size_t i = j; i < k; i++) d += v[i] * W[i * m + c];
            d *= 2.0 / vn;
            for (size_t i = j; i < k; i++) W[i * m + c] -= d * v[i];
        }
        for (size_t r = 0; r < k; r++) {          /* Q <- Q (I - 2vv'/v'v) */
            double d = 0.0;
            for (size_t i = j; i < k; i++) d += Q[r * k + i] * v[i];
            d *= 2.0 / vn;
            for (size_t i = j; i < k; i++) Q[r * k + i] -= d * v[i];
        }
    }
    if (ok)
        for (size_t i = 0; i < m; i++)
            for (size_t j = 0; j < m; j++) R[i * m + j] = j >= i ? W[i * m + j] : 0.0;
    free(W); free(v);
    return ok;
}

/* Cyclic Jacobi eigen-decomposition of the symmetric p x p matrix S (row-
 * major, destroyed): eigenvalues ev (p), eigenvectors the columns of V. */
static void fc_jacobi(double* S, size_t p, double* ev, double* V) {
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < p; j++) V[i * p + j] = i == j ? 1.0 : 0.0;
    for (int sweep = 0; sweep < 60; sweep++) {
        double off = 0.0, tot = 0.0;
        for (size_t i = 0; i < p; i++)
            for (size_t j = 0; j < p; j++) {
                tot += S[i * p + j] * S[i * p + j];
                if (i != j) off += S[i * p + j] * S[i * p + j];
            }
        if (off <= 1e-30 * (tot > 0.0 ? tot : 1.0)) break;
        for (size_t a = 0; a + 1 < p; a++)
            for (size_t b2 = a + 1; b2 < p; b2++) {
                double apq = S[a * p + b2];
                if (fabs(apq) < 1e-300) continue;
                double theta = (S[b2 * p + b2] - S[a * p + a]) / (2.0 * apq);
                double t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
                double cs = 1.0 / sqrt(t * t + 1.0), sn = t * cs;
                for (size_t r = 0; r < p; r++) {      /* columns a, b2 */
                    double x = S[r * p + a], y = S[r * p + b2];
                    S[r * p + a] = cs * x - sn * y; S[r * p + b2] = sn * x + cs * y;
                }
                for (size_t r = 0; r < p; r++) {      /* rows a, b2 */
                    double x = S[a * p + r], y = S[b2 * p + r];
                    S[a * p + r] = cs * x - sn * y; S[b2 * p + r] = sn * x + cs * y;
                }
                for (size_t r = 0; r < p; r++) {
                    double x = V[r * p + a], y = V[r * p + b2];
                    V[r * p + a] = cs * x - sn * y; V[r * p + b2] = sn * x + cs * y;
                }
            }
    }
    for (size_t i = 0; i < p; i++) ev[i] = S[i * p + i];
}

typedef struct { double s; size_t q; double jump; } FcBreak;
static int fc_break_cmp(const void* a, const void* b) {
    double x = ((const FcBreak*)a)->s, y = ((const FcBreak*)b)->s;
    return x < y ? -1 : x > y;
}

static bool fc_pl_quadratic(const FitConvex* cv) {
    bool kink = false;
    if (cv->dkind != FC_SQ && cv->dkind != FC_ABS) return false;
    kink |= cv->dkind == FC_ABS;
    for (size_t q = 0; q < cv->m; q++) {
        if (cv->rkind[q] != FC_SQ && cv->rkind[q] != FC_ABS) return false;
        kink |= cv->rkind[q] == FC_ABS;
    }
    return kink;
}

static void fc_active_set(const double* A, const double* b, size_t n, size_t k,
                          const FitConvex* cv, double* c, double* fbest,
                          void (*resid)(const double*, const double*, size_t, size_t,
                                        const double*, double*)) {
    if (k == 0 || k > 60 || !fc_pl_quadratic(cv)) return;
    size_t nt = n + cv->m;
    if ((double)nt * (double)k * (double)k > 4e8) return;     /* H's cost */
    double* Dsc = malloc(sizeof(double) * k);
    double* rows = malloc(sizeof(double) * nt * k);
    for (size_t j = 0; j < k; j++) {
        double cn = 0.0;
        for (size_t i = 0; i < n; i++) cn += A[i * k + j] * A[i * k + j];
        for (size_t q = 0; q < cv->m; q++) cn += cv->G[q * k + j] * cv->G[q * k + j];
        Dsc[j] = cn > 0.0 ? 1.0 / sqrt(cn) : 1.0;
    }
    for (size_t q = 0; q < nt; q++) {
        const double* a = q < n ? A + q * k : cv->G + (q - n) * k;
        for (size_t j = 0; j < k; j++) rows[q * k + j] = a[j] * Dsc[j];
    }
    FcTerms T = { rows, k, b, n, cv };
    double* x   = malloc(sizeof(double) * k);
    double* t   = malloc(sizeof(double) * (nt ? nt : 1));
    signed char* sg = calloc(nt ? nt : 1, 1);   /* 0: in S; +-1: the side of an ABS term */
    size_t* S   = malloc(sizeof(size_t) * k);
    double* H   = calloc(k * k, sizeof(double));
    double* g   = malloc(sizeof(double) * k);
    double* Kt  = malloc(sizeof(double) * k * k);
    double* Q   = malloc(sizeof(double) * k * k);
    double* R   = malloc(sizeof(double) * k * k);
    double* Hr  = malloc(sizeof(double) * k * k);
    double* Vr  = malloc(sizeof(double) * k * k);
    double* ev  = malloc(sizeof(double) * k);
    double* rg  = malloc(sizeof(double) * k);
    double* dz  = malloc(sizeof(double) * k);
    double* d   = malloc(sizeof(double) * k);
    double* mu  = malloc(sizeof(double) * k);
    double* rr  = malloc(sizeof(double) * (n ? n : 1));
    FcBreak* br = malloc(sizeof(FcBreak) * (nt ? nt : 1));
    for (size_t j = 0; j < k; j++) x[j] = c[j] / Dsc[j];
    size_t m = 0;
    double gscale = 0.0;                        /* the gradients' scale */
    for (size_t q = 0; q < nt; q++) {
        const double* a = fct_row(&T, q);
        double an = 0.0;
        for (size_t j = 0; j < k; j++) an += a[j] * a[j];
        an = sqrt(an);
        if (fct_kind(&T, q) == FC_SQ) {
            double l2 = 2.0 * fct_lam(&T, q);
            for (size_t i = 0; i < k; i++)
                for (size_t j = 0; j < k; j++) H[i * k + j] += l2 * a[i] * a[j];
        } else gscale = fmax(gscale, fct_lam(&T, q) * an);
    }
    bool done = false, fail = false;
    size_t maxit = 20 * k + 4 * nt + 100;
    if (maxit > 20000) maxit = 20000;
    for (size_t it = 0; it < maxit && !done && !fail; it++) {
        /* residuals and the gradient of the current face's objective */
        for (size_t q = 0; q < nt; q++) {
            const double* a = fct_row(&T, q);
            double v = -fct_beta(&T, q);
            for (size_t j = 0; j < k; j++) v += a[j] * x[j];
            t[q] = v;
        }
        for (size_t j = 0; j < k; j++) g[j] = 0.0;
        double hx = 0.0;
        for (size_t q = 0; q < nt; q++) {
            const double* a = fct_row(&T, q);
            double coef;
            if (fct_kind(&T, q) == FC_SQ) coef = 2.0 * fct_lam(&T, q) * t[q];
            else {
                bool inS = false;
                for (size_t i = 0; i < m; i++) if (S[i] == q) { inS = true; break; }
                if (inS) continue;
                if (sg[q] == 0 || (t[q] != 0.0 && (t[q] > 0.0) != (sg[q] > 0)))
                    sg[q] = t[q] >= 0.0 ? 1 : -1;
                coef = fct_lam(&T, q) * sg[q];
            }
            for (size_t j = 0; j < k; j++) g[j] += coef * a[j];
            hx = fmax(hx, fabs(coef));
        }
        double gtol = 1e-11 * (gscale + hx + 1e-300);
        /* null space of K (the rows of S): Q's last k - m columns */
        for (size_t i = 0; i < k; i++)
            for (size_t j = 0; j < m; j++) Kt[i * m + j] = fct_row(&T, S[j])[i];
        if (!fc_qr(Kt, k, m, Q, R)) { fail = true; break; }
        size_t pdim = k - m;
        double rgn = 0.0;
        for (size_t a2 = 0; a2 < pdim; a2++) {
            double v = 0.0;
            for (size_t i = 0; i < k; i++) v += Q[i * k + m + a2] * g[i];
            rg[a2] = v; rgn += v * v;
        }
        rgn = sqrt(rgn);
        /* reduced Hessian Z'HZ */
        for (size_t a2 = 0; a2 < pdim; a2++)
            for (size_t b2 = 0; b2 < pdim; b2++) {
                double v = 0.0;
                for (size_t i = 0; i < k; i++) {
                    double hz = 0.0;
                    for (size_t j = 0; j < k; j++) hz += H[i * k + j] * Q[j * k + m + b2];
                    v += Q[i * k + m + a2] * hz;
                }
                Hr[a2 * pdim + b2] = v;
            }
        if (rgn <= gtol) {
            /* the face's minimum: multipliers, grad + K' mu = 0, from
             * Q1' grad = -R mu */
            for (size_t i = m; i-- > 0; ) {
                double v = 0.0;
                for (size_t r = 0; r < k; r++) v -= Q[r * k + i] * g[r];
                for (size_t j = i + 1; j < m; j++) v -= R[i * m + j] * mu[j];
                mu[i] = v / R[i * m + i];
            }
            size_t worst = m; double wv = 0.0;
            for (size_t i = 0; i < m; i++) {
                double lam = fct_lam(&T, S[i]);
                double viol = fabs(mu[i]) - lam * (1.0 + 1e-9);
                if (viol > wv) { wv = viol; worst = i; }
            }
            if (worst == m) { done = true; break; }
            sg[S[worst]] = mu[worst] > 0.0 ? 1 : -1;
            S[worst] = S[--m];
            continue;
        }
        /* the step: Newton on the range of Z'HZ, or a ray in its null space */
        double* Hc = malloc(sizeof(double) * (pdim > 0 ? pdim * pdim : 1));
        memcpy(Hc, Hr, sizeof(double) * pdim * pdim);
        fc_jacobi(Hc, pdim, ev, Vr);
        free(Hc);
        double evmax = 0.0;
        for (size_t i = 0; i < pdim; i++) evmax = fmax(evmax, fabs(ev[i]));
        double evtol = 1e-10 * (evmax > 0.0 ? evmax : 1.0);
        double g0 = 0.0;
        for (size_t i = 0; i < pdim; i++) if (ev[i] <= evtol) {
            double pr = 0.0;
            for (size_t a2 = 0; a2 < pdim; a2++) pr += Vr[a2 * pdim + i] * rg[a2];
            g0 += pr * pr;
        }
        bool ray = sqrt(g0) > gtol;
        for (size_t a2 = 0; a2 < pdim; a2++) dz[a2] = 0.0;
        for (size_t i = 0; i < pdim; i++) {
            double pr = 0.0;
            for (size_t a2 = 0; a2 < pdim; a2++) pr += Vr[a2 * pdim + i] * rg[a2];
            double coef = ray ? (ev[i] <= evtol ? -pr : 0.0) : (ev[i] > evtol ? -pr / ev[i] : 0.0);
            for (size_t a2 = 0; a2 < pdim; a2++) dz[a2] += coef * Vr[a2 * pdim + i];
        }
        for (size_t i = 0; i < k; i++) {
            double v = 0.0;
            for (size_t a2 = 0; a2 < pdim; a2++) v += Q[i * k + m + a2] * dz[a2];
            d[i] = v;
        }
        double slope = 0.0, dn = 0.0, xn = 0.0;
        for (size_t i = 0; i < k; i++) { slope += g[i] * d[i]; dn += d[i] * d[i]; xn += x[i] * x[i]; }
        if (!(slope < 0.0) || dn == 0.0) { fail = true; break; }
        /* the breakpoints along d */
        size_t nb = 0;
        for (size_t q = 0; q < nt; q++) {
            if (fct_kind(&T, q) != FC_ABS) continue;
            bool inS = false;
            for (size_t i = 0; i < m; i++) if (S[i] == q) { inS = true; break; }
            if (inS) continue;
            const double* a = fct_row(&T, q);
            double ad = 0.0;
            for (size_t j = 0; j < k; j++) ad += a[j] * d[j];
            if (ad == 0.0 || (ad > 0.0) == (sg[q] > 0)) continue;   /* moves away from its kink */
            double sq = -t[q] / ad;
            br[nb].s = sq > 0.0 ? sq : 0.0;
            br[nb].q = q;
            br[nb].jump = 2.0 * fct_lam(&T, q) * fabs(ad);
            nb++;
        }
        qsort(br, nb, sizeof(FcBreak), fc_break_cmp);
        double step; size_t hit = nt;
        if (ray) {
            /* walk the breakpoints while the slope stays negative */
            double sl = slope;
            step = INFINITY;
            for (size_t i = 0; i < nb; i++) {
                sl += br[i].jump;
                if (sl >= 0.0) { step = br[i].s; hit = br[i].q; break; }
            }
            if (!isfinite(step)) { fail = true; break; }   /* unbounded: not ours */
        } else {
            step = 1.0;
            if (nb && br[0].s < 1.0) { step = br[0].s; hit = br[0].q; }
        }
        for (size_t i = 0; i < k; i++) x[i] += step * d[i];
        if (hit < nt) {
            if (m >= k) { fail = true; break; }
            S[m++] = hit;
            sg[hit] = 0;
        }
        (void)xn;
    }
    for (size_t j = 0; j < k; j++) x[j] *= Dsc[j];        /* back to c */
    if (done || !fail) {
        resid(A, b, n, k, x, rr);
        double f = fit_convex_value(cv, rr, n, x);
        if (f < *fbest * (1.0 + 4.0 * DBL_EPSILON) && isfinite(f)) {
            memcpy(c, x, sizeof(double) * k);
            if (f < *fbest) *fbest = f;
        }
    }
    free(Dsc); free(rows);
    free(x); free(t); free(sg); free(S); free(H); free(g); free(Kt); free(Q); free(R);
    free(Hr); free(Vr); free(ev); free(rg); free(dz); free(d); free(mu); free(rr); free(br);
}

/* The exact finish from c: polish (both active-set guesses) and, for a
 * piecewise-linear objective, the local vertex search.  fbest in/out. */
static void fc_finish(const double* A, const double* b, size_t n, size_t k,
                      const FitConvex* cv, double* c, double* fbest_io) {
    double* r  = calloc(n ? n : 1, sizeof(double));
    double* cn = malloc(sizeof(double) * (k ? k : 1));
    double fbest = *fbest_io;
    /* exact finish: the active-set KKT -- the terms at their kinks, and
     * the k nearest kinks (an LP vertex) -- kept only when it lowers the
     * objective (or leaves it within rounding) */
    for (int pol = 0; pol < 6; pol++) {
        bool improved = false;
        for (int mode = 0; mode < 2; mode++) {
            fc_resid(A, b, n, k, c, r);
            if (!fc_polish(cv, A, r, n, c, cn, mode == 1, 0)) continue;
            fc_resid(A, b, n, k, cn, r);
            double f = fit_convex_value(cv, r, n, cn);
            if (f < fbest * (1.0 - 4.0 * DBL_EPSILON) ||
                (f <= fbest * (1.0 + 4.0 * DBL_EPSILON) && mode == 0)) {
                if (f < fbest * (1.0 - 4.0 * DBL_EPSILON)) improved = true;
                memcpy(c, cn, sizeof(double) * k);
                if (f < fbest) fbest = f;
            }
        }
        /* greedy activation: one more kink term at a time, beyond the
         * tolerance set -- a LASSO coefficient at the edge of its threshold
         * (|2 A_j' r| = 0.9999 lambda) is left ~1e-4 off zero by IRLS, whose
         * convergence there is arbitrarily slow, and neither the tolerance
         * set nor "the k nearest" zeroes it */
        for (size_t extra = 1; extra <= 2 * k; extra++) {
            fc_resid(A, b, n, k, c, r);
            if (!fc_polish(cv, A, r, n, c, cn, false, extra)) continue;
            fc_resid(A, b, n, k, cn, r);
            double f = fit_convex_value(cv, r, n, cn);
            if (f < fbest * (1.0 - 4.0 * DBL_EPSILON)) {
                fbest = f; memcpy(c, cn, sizeof(double) * k); improved = true;
                break;
            }
        }
        if (!improved) break;
    }
    /* a vertex (k terms at their kinks) is a candidate optimum whenever the
     * data term is the 1-norm -- also with a quadratic regularizer, where it
     * need not be optimal (a vertex is kept only if it lowers the objective):
     * an L1 + Tikhonov fit stopped with two of the optimum's three residuals
     * at zero, 1e-5 above it */
    if (fc_kinked_data(cv)) fc_vertex_search(A, b, n, k, cv, c, &fbest, fc_resid);
    /* the exact finish for a piecewise-linear + quadratic objective */
    fc_active_set(A, b, n, k, cv, c, &fbest, fc_resid);
    *fbest_io = fbest;
    free(r); free(cn);
}

void fit_convex_refine(const double* A, const double* b, size_t n, size_t k,
                       const FitConvex* cv, double* c) {
    double* r = calloc(n ? n : 1, sizeof(double));
    fc_resid(A, b, n, k, c, r);
    double f = fit_convex_value(cv, r, n, c);
    free(r);
    if (cv->dkind == FC_DEAD) {                 /* the 1-norm split, as fit_convex_linear */
        double* A2 = malloc(sizeof(double) * 2 * n * (k ? k : 1));
        double* b2 = malloc(sizeof(double) * 2 * (n ? n : 1));
        for (size_t i = 0; i < n; i++) {
            memcpy(A2 + i * k, A + i * k, sizeof(double) * k);
            memcpy(A2 + (n + i) * k, A + i * k, sizeof(double) * k);
            b2[i] = b[i] + cv->dalpha; b2[n + i] = b[i] - cv->dalpha;
        }
        FitConvex c2 = *cv;
        c2.dkind = FC_ABS; c2.dlam = 0.5 * cv->dlam; c2.dalpha = 0.0;
        double* r2 = calloc(n ? 2 * n : 1, sizeof(double));
        fc_resid(A2, b2, 2 * n, k, c, r2);
        double f2 = fit_convex_value(&c2, r2, 2 * n, c);
        free(r2);
        fc_finish(A2, b2, 2 * n, k, &c2, c, &f2);
        free(A2); free(b2);
        return;
    }
    fc_finish(A, b, n, k, cv, c, &f);
}

/* ---- the linear driver ---- */

static void fc_resid(const double* A, const double* b, size_t n, size_t k, const double* c, double* r) {
    for (size_t i = 0; i < n; i++) {
        double s = -b[i];
        for (size_t j = 0; j < k; j++) s += A[i * k + j] * c[j];
        r[i] = s;
    }
}

static bool fc_linear(const double* A, const double* b, size_t n, size_t k,
                      const FitConvex* cv, double* c);

/* The deadzone penalty is a 1-norm in disguise:
 *     Max[0, |t| - a] = |t - a|/2 + |t + a|/2 - a,
 * so a deadzone fit IS a 1-norm fit over the data rows twice, with targets
 * b + a and b - a and weight 1/2.  IRLS is a majorize-minimize method for |t|
 * (each reweighted quadratic touches |t| from above) but not for the deadzone
 * itself, whose majorizer breaks at the zone edge -- it stalled 0.25% above
 * the optimum -- and the 1-norm form also hands the polish its exact vertices. */
bool fit_convex_linear(const double* A, const double* b, size_t n, size_t k,
                       const FitConvex* cv, double* c) {
    if (cv->dkind != FC_DEAD) return fc_linear(A, b, n, k, cv, c);
    double* A2 = malloc(sizeof(double) * 2 * n * (k ? k : 1));
    double* b2 = malloc(sizeof(double) * 2 * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        memcpy(A2 + i * k, A + i * k, sizeof(double) * k);
        memcpy(A2 + (n + i) * k, A + i * k, sizeof(double) * k);
        b2[i] = b[i] + cv->dalpha;
        b2[n + i] = b[i] - cv->dalpha;
    }
    FitConvex c2 = *cv;
    c2.dkind = FC_ABS;
    c2.dlam = 0.5 * cv->dlam;
    c2.dalpha = 0.0;
    bool ok = fc_linear(A2, b2, 2 * n, k, &c2, c);
    free(A2); free(b2);
    return ok;
}

static bool fc_linear(const double* A, const double* b, size_t n, size_t k,
                      const FitConvex* cv, double* c) {
    double* w  = malloc(sizeof(double) * (n ? n : 1));
    double* wr = malloc(sizeof(double) * (cv->m ? cv->m : 1));
    double* r  = calloc(n ? n : 1, sizeof(double));
    double* cn = malloc(sizeof(double) * (k ? k : 1));
    double* best = malloc(sizeof(double) * (k ? k : 1));
    bool ok = true;
    /* start: ordinary least squares with the quadratic regularizers */
    for (size_t i = 0; i < n; i++) w[i] = 1.0;
    for (size_t q = 0; q < cv->m; q++) wr[q] = cv->rkind[q] == FC_SQ ? cv->rlam[q] : 0.0;
    if (!fc_wls(A, b, n, k, w, cv, wr, c)) ok = false;
    double fbest = INFINITY;
    if (ok) {
        fc_resid(A, b, n, k, c, r);
        fbest = fit_convex_value(cv, r, n, c);
        memcpy(best, c, sizeof(double) * k);
        double eps, eps_min;
        fit_convex_eps_range(cv, r, n, c, &eps, &eps_min);
        bool smooth_kinks = fit_convex_nonsmooth(cv);
        int at_eps = 0;
        for (int it = 0; it < 600; it++) {
            fit_convex_weights(cv, r, n, c, eps, w, wr);
            if (!fc_wls(A, b, n, k, w, cv, wr, cn)) break;
            double dn = 0.0, cnn = 0.0;
            for (size_t j = 0; j < k; j++) { dn += (cn[j] - c[j]) * (cn[j] - c[j]); cnn += cn[j] * cn[j]; }
            memcpy(c, cn, sizeof(double) * k);
            fc_resid(A, b, n, k, c, r);
            double f = fit_convex_value(cv, r, n, c);
            if (f < fbest) { fbest = f; memcpy(best, c, sizeof(double) * k); }
            /* settle at each smoothing level before tightening it (IRLS for
             * |t| converges linearly; shrinking eps every round left the
             * residuals at ~1e-6 of the vertex) */
            bool settled = sqrt(dn) <= 1e-9 * (sqrt(cnn) + 1e-300);
            at_eps++;
            if (smooth_kinks) {
                if (settled || at_eps >= 60) {
                    if (eps <= eps_min && settled) break;
                    eps = eps * 0.1 > eps_min ? eps * 0.1 : eps_min;
                    at_eps = 0;
                }
            } else if (sqrt(dn) <= 1e-14 * (sqrt(cnn) + 1e-300)) break;
        }
        memcpy(c, best, sizeof(double) * k);
        fc_finish(A, b, n, k, cv, c, &fbest);
    }
    free(w); free(wr); free(r); free(cn); free(best);
    return ok;
}
