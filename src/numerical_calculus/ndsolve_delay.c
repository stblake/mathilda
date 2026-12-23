/* Mathilda — NDSolve delay-differential equations (see ndsolve_delay.h). */
#include "ndsolve_delay.h"
#include "../compile/compile.h"
#include "../eval.h"
#include "../sym_names.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

#define ND_DELAY_MAX_BREAKS 4096

struct NdDelay {
    size_t       n;
    NdDelayTerm* term;
    CompiledProgram** hprog;   /* [n] compiled history (in t), entries may be NULL */
    const char*  tvar;
    double       t0, tmax, tau_min;
    const NdSolution* sol;
    double*      breaks;       /* sorted breakpoints in (t0, tmax]             */
    size_t       nbreaks;
};

static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return x < y ? -1 : (x > y ? 1 : 0);
}

NdDelay* nd_delay_new(NdDelayTerm* terms, size_t nterms, const char* tvar,
                      double t0, double tmax) {
    NdDelay* D = calloc(1, sizeof(*D));
    D->n = nterms; D->term = terms; D->tvar = tvar; D->t0 = t0; D->tmax = tmax;
    D->tau_min = HUGE_VAL;
    for (size_t i = 0; i < nterms; i++) D->tau_min = fmin(D->tau_min, terms[i].tau);
    D->hprog = calloc(nterms ? nterms : 1, sizeof(CompiledProgram*));
    const char* names[1] = { tvar };
    CompileType types[1] = { CT_REAL };
    for (size_t i = 0; i < nterms; i++) {
        CompiledProgram* p = compile_expr(terms[i].hist, names, types, 1);
        if (p && compiled_result_type(p) != CT_REAL) { compiled_free(p); p = NULL; }
        D->hprog[i] = p;
    }
    /* breakpoints t0 + sum n_i tau_i in (t0, tmax]: the distinct delays,
     * combined breadth-first, deduplicated */
    double taus[64]; size_t nt = 0;
    for (size_t i = 0; i < nterms && nt < 64; i++) {
        bool seen = false;
        for (size_t j = 0; j < nt; j++) if (fabs(taus[j] - terms[i].tau) <= 1e-14 * taus[j]) seen = true;
        if (!seen) taus[nt++] = terms[i].tau;
    }
    D->breaks = malloc(sizeof(double) * ND_DELAY_MAX_BREAKS);
    double* q = malloc(sizeof(double) * ND_DELAY_MAX_BREAKS);
    size_t nq = 0, head = 0;
    q[nq++] = t0;
    while (head < nq && D->nbreaks < ND_DELAY_MAX_BREAKS) {
        double b = q[head++];
        for (size_t j = 0; j < nt; j++) {
            double c = b + taus[j];
            if (c > tmax) continue;
            bool seen = false;
            for (size_t k = 0; k < D->nbreaks && !seen; k++)
                if (fabs(D->breaks[k] - c) <= 1e-12 * fmax(1.0, fabs(c))) seen = true;
            if (seen || D->nbreaks >= ND_DELAY_MAX_BREAKS || nq >= ND_DELAY_MAX_BREAKS) continue;
            D->breaks[D->nbreaks++] = c;
            q[nq++] = c;
        }
    }
    free(q);
    qsort(D->breaks, D->nbreaks, sizeof(double), cmp_double);
    return D;
}

void nd_delay_free(NdDelay* D) {
    if (!D) return;
    for (size_t i = 0; i < D->n; i++) {
        expr_free(D->term[i].hist);
        if (D->hprog[i]) compiled_free(D->hprog[i]);
    }
    free(D->term); free(D->hprog); free(D->breaks);
    free(D);
}

double nd_delay_min_tau(const NdDelay* D) { return D ? D->tau_min : HUGE_VAL; }
void nd_delay_set_solution(NdDelay* D, const NdSolution* sol) { if (D) D->sol = sol; }

double nd_delay_next_breakpoint(const NdDelay* D, double t) {
    if (!D) return HUGE_VAL;
    double lim = t + 1e-13 * fmax(1.0, fabs(t));   /* a breakpoint just reached is past */
    size_t lo = 0, hi = D->nbreaks;
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (D->breaks[mid] <= lim) lo = mid + 1; else hi = mid;
    }
    return lo < D->nbreaks ? D->breaks[lo] : HUGE_VAL;
}

/* The history value of term i at s <= t0. */
static bool delay_history(NdDelay* D, size_t i, double s, double* out) {
    if (D->hprog[i]) return compiled_eval_real(D->hprog[i], &s, out) && isfinite(*out);
    Expr* h = D->term[i].hist;
    Expr* r = nd_call2(SYM_ReplaceAll, expr_copy(h),
                       nd_call2(SYM_Rule, expr_new_symbol(D->tvar), expr_new_real(s)));
    return nd_eval_to_double(r, numeric_machine_spec(), out) ? (expr_free(r), true) : (expr_free(r), false);
}

/* The computed solution's component c (or its slope) at s, by the cubic
 * Hermite interpolant of the bracketing nodes. */
static bool delay_solution(const NdDelay* D, size_t c, bool slope, double s, double* out) {
    const NdSolution* S = D->sol;
    if (!S || S->n == 0) return false;
    size_t d = S->d, n = S->n;
    /* the table is appended in time order (forward integration) */
    size_t lo = 0, hi = n - 1;
    if (s >= S->ts[hi]) lo = n >= 2 ? n - 2 : 0;
    else {
        while (hi - lo > 1) { size_t m = (lo + hi) / 2; if (S->ts[m] <= s) lo = m; else hi = m; }
    }
    if (n == 1) { *out = slope ? S->dYs[c] : S->Ys[c]; return true; }
    size_t a = lo, b = lo + 1;
    /* a repeated abscissa (an event reset): use the right-hand node */
    double ta = S->ts[a], tb = S->ts[b], h = tb - ta;
    if (h == 0.0) { *out = slope ? S->dYs[b * d + c] : S->Ys[b * d + c]; return true; }
    double y0 = S->Ys[a * d + c], y1 = S->Ys[b * d + c];
    double f0 = S->dYs[a * d + c], f1 = S->dYs[b * d + c];
    double th = (s - ta) / h;
    if (!slope) {
        double h00 = (1 + 2 * th) * (1 - th) * (1 - th), h10 = th * (1 - th) * (1 - th);
        double h01 = th * th * (3 - 2 * th), h11 = th * th * (th - 1);
        *out = h00 * y0 + h10 * h * f0 + h01 * y1 + h11 * h * f1;
    } else {
        double d00 = 6 * th * th - 6 * th, d10 = 3 * th * th - 4 * th + 1;
        double d01 = -6 * th * th + 6 * th, d11 = 3 * th * th - 2 * th;
        *out = (d00 * y0 + d01 * y1) / h + d10 * f0 + d11 * f1;
    }
    return isfinite(*out);
}

bool nd_delay_values(NdDelay* D, double t, double* vals) {
    for (size_t i = 0; i < D->n; i++) {
        double s = t - D->term[i].tau;
        /* at or before the initial point: the history (the breakpoint t0 itself
         * reads the history, the left value, as the reference does) */
        if (s <= D->t0 + 1e-14 * fmax(1.0, fabs(D->t0))) {
            if (!delay_history(D, i, s, &vals[i])) return false;
        } else if (!delay_solution(D, D->term[i].comp, D->term[i].slope, s, &vals[i])) return false;
    }
    return true;
}
