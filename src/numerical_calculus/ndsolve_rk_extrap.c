/* Mathilda — NDSolve "Extrapolation": Gragg-Bulirsch-Stoer extrapolation with
 * order and step-size control (HNW I, II.9, the ODEX strategy).
 *
 * A step H of the base method is taken with n_1 < n_2 < ... substeps (the
 * ExtrapolationSequence); the results T_{j,1} are combined by the
 * Aitken-Neville scheme into the extrapolation tableau T_{j,k}, eliminating
 * the error expansion term by term.  The base methods:
 *
 *   "ExplicitModifiedMidpoint"  Gragg's rule (n even), error in powers of h^2:
 *                               T_{j,k+1} = T_{j,k} + (T_{j,k} - T_{j-1,k}) / ((n_j/n_{j-k})^2 - 1);
 *                               T_{k,k} has order 2k.  The default.
 *   "ExplicitEuler", "ExplicitMidpoint", any fixed-step map:
 *                               polynomial extrapolation in h ((n_j/n_{j-k}) - 1).
 *
 * The subdiagonal difference ||T_{k,k} - T_{k,k-1}|| estimates the error of
 * T_{k,k-1}; each column k gives an optimal step H_k and a work per unit step
 * A_k / H_k (A_k the evaluations of k columns), and the next order is the one
 * of least work, as in ODEX; convergence is tested in the window k-1, k, k+1.
 */
#include "ndsolve_rk.h"
#include "../sym_names.h"
#include "../common.h"
#include "../print.h"
#include "message.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define EX_KMAX 12

typedef struct {
    NdOsm   base;
    size_t  d;
    NdOsm*  sub;          /* the base method (owned); NULL = built-in Gragg */
    bool    gragg;        /* Gragg's rule (symmetric)                        */
    int     nseq;
    int     seq[EX_KMAX + 1];
    int     kmax;         /* largest column used                             */
    int     kmin;
    int     k;            /* current target column                           */
    int     k_pending;
    double  A[EX_KMAX + 1];   /* cumulative work                            */
    double* T;            /* (kmax+1) * d tableau rows (row j = column k)    */
    double  *s0, *s1, *s2, *ysub, *fsub, *Yscale;
    double  facmin, facmax, safe1, safe2;   /* ODEX: 0.02, 4, 0.94, 0.65    */
    bool    last_reject;
} NdExtrap;

/* T_{j,1}: the base method over H with n substeps. */
static bool ex_base(NdExtrap* M, NdProblem* P, double t, const double* Y, const double* f0,
                    double H, int n, double* out) {
    size_t d = M->d;
    if (M->gragg) return nd_gragg(&M->base, P, t, Y, f0, H, n, false, out, M->s0, M->s1, M->s2);
    double h = H / n;
    memcpy(M->ysub, Y, sizeof(double) * d);
    memcpy(M->fsub, f0, sizeof(double) * d);
    for (int i = 0; i < n; i++) {
        double err = 0.0, hn = 0.0;
        if (i > 0 && !nd_osm_rhs(&M->base, P, t + i * h, M->ysub, M->fsub)) return false;
        long before = M->sub->nfev;
        if (!M->sub->step(M->sub, P, t + i * h, M->ysub, M->fsub, h, out, NULL, &err, &hn)) return false;
        M->base.nfev += M->sub->nfev - before;
        M->sub->nfev = before;
        memcpy(M->ysub, out, sizeof(double) * d);
    }
    return true;
}

static double ex_err(NdExtrap* M, NdProblem* P, const double* Y, const double* a, const double* b) {
    size_t d = M->d;
    double sum = 0.0;
    for (size_t i = 0; i < d; i++) {
        double ay = fabs(Y[i]), an = fabs(a[i]);
        double sc = P->tol.atol + P->tol.rtol * (ay > an ? ay : an);
        if (sc <= 0.0) sc = 1e-300;
        double r = (a[i] - b[i]) / sc;
        sum += r * r;
    }
    return sqrt(sum / (double)d);
}

static bool ex_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                    double H, double* Ynew, double* fnew, double* err_out, double* h_next) {
    (void)fnew;
    NdExtrap* M = (NdExtrap*)Mb;
    size_t d = M->d;
    int k = M->k;
    double hopt[EX_KMAX + 1] = { 0 }, work[EX_KMAX + 1] = { 0 }, errj[EX_KMAX + 1] = { 0 };
    int jmax = k + 1 <= M->kmax ? k + 1 : M->kmax;
    int accepted_at = 0;
    for (int j = 1; j <= jmax; j++) {
        /* In-place Aitken-Neville (ODEX): before row j, slot l (1..j-1) holds
         * T_{j-1, j-l}; slot j receives T_{j,1}, then slot l-1 := slot l +
         * (slot l - slot l-1) / ((n_j / n_{l-1})^g - 1) for l = j..2, leaving
         * slot 1 = T_{j,j} and slot 2 = T_{j,j-1}. */
        double* Tj = M->T + (size_t)j * d;
        if (!ex_base(M, P, t, Y, f0, H, M->seq[j], Tj)) return false;
        for (int c = j - 1; c >= 1; c--) {
            double r = (double)M->seq[j] / (double)M->seq[c];
            double den = M->gragg ? r * r - 1.0 : r - 1.0;
            double* Tc = M->T + (size_t)c * d;
            const double* Tc1 = M->T + (size_t)(c + 1) * d;
            for (size_t i = 0; i < d; i++) Tc[i] = Tc1[i] + (Tc1[i] - Tc[i]) / den;
        }
        if (j >= 2) {
            double e = ex_err(M, P, Y, M->T + d, M->T + 2 * d);
            errj[j] = e;
            double expo = M->gragg ? 1.0 / (2 * j - 1) : 1.0 / j;
            double fac = (e == 0.0) ? 1.0 / M->facmax : pow(e / M->safe2, expo) / M->safe1;
            if (fac < 1.0 / M->facmax) fac = 1.0 / M->facmax;
            if (fac > 1.0 / M->facmin) fac = 1.0 / M->facmin;
            hopt[j] = fabs(H) / fac;
            work[j] = M->A[j] / hopt[j];
            if (e <= 1.0 && (j >= k - 1 || j == jmax) && j >= M->kmin) { accepted_at = j; break; }
            /* early rejection (ODEX): the error cannot converge by column k+1 */
            if (j == k - 1 && j >= 2) {
                double rr = (double)M->seq[k + 1 <= M->kmax ? k + 1 : M->kmax] * M->seq[k] / ((double)M->seq[1] * M->seq[1]);
                if (e > rr * rr) break;
            }
            if (j == k) {
                double rr = (double)M->seq[k + 1 <= M->kmax ? k + 1 : M->kmax] / M->seq[1];
                if (e > rr * rr) break;
            }
        }
    }
    double dir = H > 0 ? 1.0 : -1.0;
    if (accepted_at) {
        int j = accepted_at;
        memcpy(Ynew, M->T + d, sizeof(double) * d);
        *err_out = errj[j];
        /* next order: least work among j-1, j (, j+1) */
        int kn = j;
        if (j >= 3 && work[j - 1] < 0.8 * work[j]) kn = j - 1;
        else if (j >= 2 && (j < 3 || work[j] < 0.9 * work[j - 1]) && j + 1 < M->kmax && !M->last_reject) kn = j + 1;
        if (kn < M->kmin) kn = M->kmin;
        double hn;
        if (kn > j) hn = hopt[j] * M->A[j + 1] / M->A[j];
        else hn = hopt[kn >= 2 ? kn : 2];
        if (M->last_reject && hn > fabs(H)) hn = fabs(H);
        M->k_pending = kn;
        M->last_reject = false;
        *h_next = dir * hn;
        return true;
    }
    /* rejected: pick the order of least work among the columns computed */
    int jl = 2;
    for (int j = 2; j <= jmax && j <= k + 1; j++) if (hopt[j] > 0 && j < EX_KMAX + 1 && errj[j] > 0) jl = j;
    int kn = k;
    if (jl >= 3 && work[jl - 1] < 0.8 * work[jl]) kn = jl - 1;
    if (kn > jl) kn = jl;
    if (kn < 2) kn = 2;
    if (kn < M->kmin) kn = M->kmin;
    M->k = kn;
    M->last_reject = true;
    *err_out = 2.0;
    double hn = hopt[kn <= jl ? kn : jl];
    if (!(hn > 0.0) || hn >= fabs(H)) hn = 0.5 * fabs(H);
    *h_next = dir * hn;
    return true;
}

static bool ex_post(NdOsm* Mb, NdProblem* P, double t, double* Y) {
    (void)P; (void)t; (void)Y;
    NdExtrap* M = (NdExtrap*)Mb;
    M->k = M->k_pending;
    return false;
}

static void ex_free(NdOsm* Mb) {
    NdExtrap* M = (NdExtrap*)Mb;
    nd_osm_free(M->sub);
    free(M->T); free(M->s0); free(M->s1); free(M->s2); free(M->ysub); free(M->fsub); free(M->Yscale);
    free(M);
}

static bool ex_parse_seq(const Expr* v, int* seq, int* n, bool symmetric) {
    const char* nm = v && v->type == EXPR_STRING ? v->data.string : NULL;
    if (nd_is_automatic(v)) nm = symmetric ? "Harmonic2" : "Harmonic";
    if (nm) {
        int cnt = 0;
        if (strcmp(nm, "Harmonic") == 0) for (int j = 1; j <= EX_KMAX; j++) seq[cnt++] = j;
        else if (strcmp(nm, "Harmonic2") == 0) for (int j = 1; j <= EX_KMAX; j++) seq[cnt++] = 2 * j;
        else if (strcmp(nm, "Romberg") == 0) for (int j = 0; j < EX_KMAX; j++) seq[cnt++] = 1 << (j + (symmetric ? 1 : 0));
        else if (strcmp(nm, "Bulirsch") == 0) {
            static const int b[EX_KMAX] = { 2, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128 };
            for (int j = 0; j < EX_KMAX; j++) seq[cnt++] = symmetric ? b[j] : b[j] / 2;
        } else return false;
        *n = cnt;
        return true;
    }
    if (!head_is(v, SYM_List)) return false;
    size_t m = v->data.function.arg_count;
    if (m < 2) return false;
    if (m > EX_KMAX) m = EX_KMAX;
    for (size_t j = 0; j < m; j++) {
        int x;
        if (!nd_expr_int(v->data.function.args[j], &x) || x < 1 || (j > 0 && x <= seq[j - 1])) return false;
        if (symmetric && x % 2) return false;
        seq[j] = x;
    }
    *n = (int)m;
    return true;
}

NdOsm* nd_osm_extrapolation_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts) {
    static const char* const allowed[] = { "ExtrapolationSequence", "MaxDifferenceOrder", "Method",
        "MinDifferenceOrder", "OrderSafetyFactors", "StartingDifferenceOrder", "StepSizeRatioBounds",
        "StepSizeSafetyFactors", "StiffnessTest", NULL };
    if (!nd_subopts_check(subopts, "Extrapolation", allowed)) return NULL;
    NdExtrap* M = calloc(1, sizeof(NdExtrap));
    if (!M) return NULL;
    nd_osm_defaults(&M->base);
    size_t d = P->d;
    M->d = d;
    M->base.name = "Extrapolation";
    M->base.step = ex_step;
    M->base.post = ex_post;
    M->base.free_fn = ex_free;
    /* base method */
    const Expr* mv = nd_subopt(subopts, "Method");
    const char* mname = NULL;
    if (mv && mv->type == EXPR_STRING) mname = mv->data.string;
    else if (mv && head_is(mv, SYM_List) && mv->data.function.arg_count >= 1
             && mv->data.function.args[0]->type == EXPR_STRING)
        mname = mv->data.function.args[0]->data.string;
    if (!mv || nd_is_automatic(mv) || (mname && strcmp(mname, "ExplicitModifiedMidpoint") == 0)) {
        M->gragg = true;
    } else {
        if (mname && strncmp(mname, "LinearlyImplicit", 16) == 0) {
            mth_message(nd_rk_head(), "exsub", "The linearly implicit Extrapolation sub-method %s is "
                        "provided by the stiff integrators; it is not available here.", mname);
            ex_free(&M->base);
            return NULL;
        }
        M->sub = nd_osm_build(P, o, mv, NULL);
        if (!M->sub) { ex_free(&M->base); return NULL; }
        if (M->sub->q != 0) {
            mth_message(nd_rk_head(), "exsub", "The Extrapolation sub-method must be a fixed-step "
                        "method such as ExplicitEuler or ExplicitModifiedMidpoint.");
            ex_free(&M->base);
            return NULL;
        }
        M->gragg = false;
    }
    if (!ex_parse_seq(nd_subopt(subopts, "ExtrapolationSequence"), M->seq + 1, &M->nseq, M->gragg)) {
        char* s = nd_rk_str(nd_subopt(subopts, "ExtrapolationSequence"));
        mth_message(nd_rk_head(), "exseq", "The value of ExtrapolationSequence -> %s for the method "
                    "Extrapolation should be either Automatic, \"Harmonic\", \"Romberg\", \"Bulirsch\", "
                    "or a strictly increasing list of at least 2 positive machine integers%s.",
                    s ? s : "?", M->gragg ? " (even for the modified midpoint method)" : "");
        free(s);
        ex_free(&M->base);
        return NULL;
    }
    int ord_per_col = M->gragg ? 2 : 1;
    M->kmax = M->nseq < 9 ? M->nseq : 9;
    const Expr* v;
    int x;
    if ((v = nd_subopt(subopts, "MaxDifferenceOrder")) && !nd_is_automatic(v) && nd_expr_int(v, &x) && x >= 2) {
        int km = x / ord_per_col;
        if (km < 2) km = 2;
        if (km < M->kmax) M->kmax = km;
    }
    M->kmin = 2;
    if ((v = nd_subopt(subopts, "MinDifferenceOrder")) && !nd_is_automatic(v) && nd_expr_int(v, &x) && x >= 2) {
        int kn = (x + ord_per_col - 1) / ord_per_col;
        if (kn > M->kmax) kn = M->kmax;
        if (kn > 2) M->kmin = kn;
    }
    /* starting order (ODEX): from the tolerance */
    double rtol = P->tol.rtol > 0 ? P->tol.rtol : 1e-8;
    int k0 = (int)floor(-log10(rtol + 1e-40) * 0.6 + 1.5);
    if (!M->gragg) k0 = 2 * k0;
    if ((v = nd_subopt(subopts, "StartingDifferenceOrder")) && !nd_is_automatic(v) && nd_expr_int(v, &x))
        k0 = (x + ord_per_col - 1) / ord_per_col;
    if (k0 > M->kmax - 1) k0 = M->kmax - 1;
    if (k0 < 2) k0 = 2;
    if (k0 < M->kmin) k0 = M->kmin;
    M->k = M->k_pending = k0;
    M->facmin = 0.02; M->facmax = 4.0; M->safe1 = 0.94; M->safe2 = 0.65;
    double pr[2];
    if ((v = nd_subopt(subopts, "StepSizeRatioBounds")) && nd_expr_pair(v, pr) && pr[0] > 0 && pr[1] > 1) {
        M->facmin = pr[0]; M->facmax = pr[1];
    }
    if ((v = nd_subopt(subopts, "StepSizeSafetyFactors")) && nd_expr_pair(v, pr) && pr[0] > 0 && pr[1] > 0) {
        M->safe1 = pr[0]; M->safe2 = pr[1];
    }
    /* work: evaluations through column j */
    M->A[0] = 1.0;
    for (int j = 1; j <= M->nseq && j <= EX_KMAX; j++)
        M->A[j] = M->A[j - 1] + (double)M->seq[j] * (M->gragg ? 1.0 : (double)(M->sub->order > 1 ? M->sub->order : 1));
    M->base.order = 2 * M->kmax;
    M->base.q = 2 * M->k - 1;          /* nominal; the method proposes its own step */
    if (!M->gragg) { M->base.order = M->kmax; M->base.q = M->k; }
    M->T = malloc(sizeof(double) * d * (size_t)(EX_KMAX + 2));
    M->s0 = malloc(sizeof(double) * d); M->s1 = malloc(sizeof(double) * d);
    M->s2 = malloc(sizeof(double) * d); M->ysub = malloc(sizeof(double) * d);
    M->fsub = malloc(sizeof(double) * d); M->Yscale = malloc(sizeof(double) * d);
    if (!M->T || !M->s0 || !M->s1 || !M->s2 || !M->ysub || !M->fsub || !M->Yscale) { ex_free(&M->base); return NULL; }
    return &M->base;
}
