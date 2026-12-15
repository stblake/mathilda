/* eigen_defect.c -- zero the numerically dependent eigenvectors of a
 * defective inexact matrix.
 *
 * A defective matrix (geometric multiplicity < algebraic multiplicity of
 * some eigenvalue) has fewer independent eigenvectors than eigenvalues.
 * the reference pads the missing ones with zero vectors, and the exact path of
 * Eigenvectors does the same.  The machine-precision kernels (LAPACK dgeev /
 * zgeev, the Schur back-substitution) instead return, for each copy of the
 * repeated eigenvalue, an eigenvector of the *perturbed* matrix: for the
 * Jordan block {{2.,1.},{0.,2.}} that is {1,0} and, up to sign and rounding,
 * {1,0} again -- a list that looks like a basis and is not one.
 *
 * This module post-processes a computed (eigenvalues, eigenvectors) pair.
 * Eigenvalues are grouped (single linkage) when they are indistinguishable
 * at their own computed accuracy, |l_j - l_k| <= u_j + u_k with
 * u = 4 (r kappa + eps |l|): r the componentwise backward error eps ||
 * |A||v| || of the kernel and kappa the eigenvalue condition number from the
 * inverse of the eigenvector matrix.  Well separated eigenvalues are never
 * grouped, however parallel their eigenvectors; inside a group of m values the vectors
 * are run through a re-orthogonalised Gram-Schmidt and a vector whose
 * component outside the span of the earlier ones is below 10 eps^(1/m) is
 * numerically dependent -- an m-fold Jordan chain perturbs eigenvectors by
 * O(eps^(1/m)), and a genuinely distinct near-defective pair such as
 * {{2.,1.},{0.,2.000001}} stays above the threshold.  Dependent vectors
 * become zero vectors and move to the end of the cluster's slots; the
 * eigenvalue list is untouched.
 *
 * The numerical core (eigen_defect_zero_rows) works on row-major double
 * arrays so the packed-array (NDArray) LAPACK paths can call it directly;
 * eigen_zero_dependent_vectors is the List-of-Expr wrapper.
 *
 * Only machine-precision data is handled (arbitrary-precision kernels do
 * their own defectiveness test); any entry that is not a machine number
 * leaves the result unchanged. */

#include "eigen_internal.h"
#include "sym_names.h"
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* Machine real/complex value of a numeric leaf; false for anything else
 * (symbols, MPFR, DirectedInfinity, ...). */
static bool defect_leaf(const Expr* e, double* re, double* im) {
    *im = 0.0;
    if (e->type == EXPR_REAL)    { *re = e->data.real; return true; }
    if (e->type == EXPR_INTEGER) { *re = (double)e->data.integer; return true; }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.arg_count != 2) return false;
    const char* h = e->data.function.head->data.symbol.name;
    const Expr* a = e->data.function.args[0];
    const Expr* b = e->data.function.args[1];
    double ar, ai, br, bi;
    if (h == SYM_Complex) {
        if (!defect_leaf(a, &ar, &ai) || ai != 0.0) return false;
        if (!defect_leaf(b, &br, &bi) || bi != 0.0) return false;
        *re = ar; *im = br;
        return true;
    }
    if (h == SYM_Rational) {
        if (!defect_leaf(a, &ar, &ai) || !defect_leaf(b, &br, &bi) || br == 0.0) return false;
        *re = ar / br;
        return true;
    }
    return false;
}

static bool defect_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Largest |entry| of a (nested List) matrix; false if any entry is not a
 * machine number. */
static bool defect_matrix_scale(const Expr* m, double* scale) {
    if (!defect_is_list(m)) return false;
    for (size_t i = 0; i < m->data.function.arg_count; i++) {
        const Expr* row = m->data.function.args[i];
        if (!defect_is_list(row)) return false;
        for (size_t j = 0; j < row->data.function.arg_count; j++) {
            double re, im;
            if (!defect_leaf(row->data.function.args[j], &re, &im)) return false;
            double a = hypot(re, im);
            if (a > *scale) *scale = a;
        }
    }
    return true;
}

/* Complex Gram-Schmidt helper data for the conditioning analysis. */

/* Per-vector eigenvalue uncertainty u[k] = C (r_k kappa_k + eps |lambda_k|):
 * r_k is the componentwise backward-error scale eps * || |A| |v_k| || of the
 * machine kernels (eps*scale when |A| is unavailable) and kappa_k the
 * eigenvalue condition number, the norm of the k-th row of V^{-1} for the
 * unit-column eigenvector matrix V (a duplicate vector gets kappa = 1: it is
 * parallel to a kept one to rounding, so its eigenvalue differs from that
 * one's by no more than O(r_k)).  Returns false on allocation failure. */
static bool defect_uncertainty(size_t n, const double* lr, const double* li,
                               const double* vr, const double* vi,
                               const double* absA, double scale, double* u) {
    const double C = 4.0;
    size_t* sidx = (size_t*)malloc(sizeof(size_t) * n);
    double* qr = (double*)malloc(sizeof(double) * n * n);
    double* qi = (double*)malloc(sizeof(double) * n * n);
    double* Rr = (double*)calloc(n * n, sizeof(double));
    double* Ri = (double*)calloc(n * n, sizeof(double));
    double* Xr = (double*)calloc(n * n, sizeof(double));
    double* Xi = (double*)calloc(n * n, sizeof(double));
    double* rk = (double*)malloc(sizeof(double) * n);
    double* kap = (double*)malloc(sizeof(double) * n);
    double* tv = (double*)malloc(sizeof(double) * n);
    bool ok = sidx && qr && qi && Rr && Ri && Xr && Xi && rk && kap && tv;
    if (ok) {
        size_t ns = 0;
        for (size_t k = 0; k < n; k++) {
            double nrm = 0.0;
            for (size_t i = 0; i < n; i++)
                nrm += vr[k * n + i] * vr[k * n + i] + (vi ? vi[k * n + i] * vi[k * n + i] : 0.0);
            nrm = sqrt(nrm);
            kap[k] = 1.0;
            /* componentwise residual scale of the unit vector */
            if (absA && nrm > 0.0) {
                double acc = 0.0;
                for (size_t i = 0; i < n; i++)
                    tv[i] = hypot(vr[k * n + i], vi ? vi[k * n + i] : 0.0) / nrm;
                for (size_t i = 0; i < n; i++) {
                    double t = 0.0;
                    for (size_t j = 0; j < n; j++) t += absA[i * n + j] * tv[j];
                    acc += t * t;
                }
                rk[k] = DBL_EPSILON * sqrt(acc);
            } else rk[k] = DBL_EPSILON * scale;
            if (!(nrm > 0.0)) { sidx[k] = (size_t)-1; continue; }
            double* wr = &qr[ns * n];
            double* wi = &qi[ns * n];
            for (size_t i = 0; i < n; i++) {
                wr[i] = vr[k * n + i] / nrm; wi[i] = (vi ? vi[k * n + i] : 0.0) / nrm;
            }
            for (int pass = 0; pass < 2; pass++)
                for (size_t q = 0; q < ns; q++) {
                    const double* ur = &qr[q * n];
                    const double* ui = &qi[q * n];
                    double dr = 0.0, di = 0.0;
                    for (size_t i = 0; i < n; i++) {
                        dr += ur[i] * wr[i] + ui[i] * wi[i];
                        di += ur[i] * wi[i] - ui[i] * wr[i];
                    }
                    for (size_t i = 0; i < n; i++) {
                        wr[i] -= dr * ur[i] - di * ui[i];
                        wi[i] -= dr * ui[i] + di * ur[i];
                    }
                    Rr[q * n + ns] += dr; Ri[q * n + ns] += di;
                }
            double res = 0.0;
            for (size_t i = 0; i < n; i++) res += wr[i] * wr[i] + wi[i] * wi[i];
            res = sqrt(res);
            if (res < 8.0 * DBL_EPSILON) { sidx[k] = (size_t)-1; continue; }
            for (size_t i = 0; i < n; i++) { wr[i] /= res; wi[i] /= res; }
            Rr[ns * n + ns] = res;
            sidx[k] = ns++;
        }
        /* X = R^{-1} (upper triangular, ns x ns, leading dimension n). */
        for (size_t c = 0; c < ns; c++) {
            for (size_t r = c + 1; r-- > 0;) {
                double sr = (r == c) ? 1.0 : 0.0, si = 0.0;
                for (size_t j = r + 1; j <= c; j++) {
                    double ar_ = Rr[r * n + j], ai_ = Ri[r * n + j];
                    double xr = Xr[j * n + c], xi = Xi[j * n + c];
                    sr -= ar_ * xr - ai_ * xi; si -= ar_ * xi + ai_ * xr;
                }
                double d = Rr[r * n + r];          /* real positive */
                Xr[r * n + c] = sr / d; Xi[r * n + c] = si / d;
            }
        }
        for (size_t k = 0; k < n; k++) {
            if (sidx[k] != (size_t)-1) {
                double acc = 0.0;
                for (size_t j = sidx[k]; j < ns; j++)
                    acc += Xr[sidx[k] * n + j] * Xr[sidx[k] * n + j]
                         + Xi[sidx[k] * n + j] * Xi[sidx[k] * n + j];
                kap[k] = sqrt(acc);
            }
            u[k] = C * (rk[k] * kap[k] + DBL_EPSILON * hypot(lr[k], li[k]));
        }
    }
    free(sidx); free(qr); free(qi); free(Rr); free(Ri); free(Xr); free(Xi);
    free(rk); free(kap); free(tv);
    return ok;
}

size_t eigen_defect_zero_rows(size_t n, const double* lr, const double* li,
                              double* vr, double* vi, const double* absA,
                              double scale) {
    if (n < 2) return 0;
    size_t zeroed = 0;
    int* mark = (int*)calloc(n, sizeof(int));      /* cluster visited flag */
    size_t* cl = (size_t*)malloc(sizeof(size_t) * n);
    size_t* stk = (size_t*)malloc(sizeof(size_t) * n);
    double* basis_r = (double*)malloc(sizeof(double) * n * n);
    double* basis_i = (double*)malloc(sizeof(double) * n * n);
    double* tmp = (double*)malloc(sizeof(double) * 2 * n * n);
    char* dep = (char*)calloc(n, 1);
    double* unc = (double*)malloc(sizeof(double) * n);
    if (mark && cl && stk && basis_r && basis_i && tmp && dep && unc) {
        if (absA)
            for (size_t q = 0; q < n * n; q++) if (absA[q] > scale) scale = absA[q];
        for (size_t k = 0; k < n; k++) {
            double a = hypot(lr[k], li[k]);
            if (a > scale) scale = a;
        }
        if (!(scale > 0.0)) scale = 1.0;
        if (!defect_uncertainty(n, lr, li, vr, vi, absA, scale, unc)) {
            for (size_t k = 0; k < n; k++) unc[k] = 1e-4 * scale;
        }

        for (size_t s = 0; s < n; s++) {
            if (mark[s]) continue;
            /* Group eigenvalues that are indistinguishable at their own
             * computed accuracy (|dl| <= u_j + u_k, single linkage). */
            size_t m_cl = 0, sp = 0;
            stk[sp++] = s; mark[s] = 1;
            while (sp) {
                size_t u = stk[--sp];
                cl[m_cl++] = u;
                for (size_t w = 0; w < n; w++)
                    if (!mark[w] && hypot(lr[u] - lr[w], li[u] - li[w]) <= unc[u] + unc[w]) {
                        mark[w] = 1; stk[sp++] = w;
                    }
            }
            if (m_cl < 2) continue;
            /* Process in output (sorted) order. */
            for (size_t i = 1; i < m_cl; i++) {
                size_t key = cl[i], j = i;
                while (j > 0 && cl[j - 1] > key) { cl[j] = cl[j - 1]; j--; }
                cl[j] = key;
            }
            double rtol = 10.0 * pow(DBL_EPSILON, 1.0 / (double)m_cl);
            if (rtol > 0.5) rtol = 0.5;
            size_t nb = 0;
            bool any_dep = false;
            for (size_t t = 0; t < m_cl; t++) {
                size_t k = cl[t];
                double nrm = 0.0;
                for (size_t i = 0; i < n; i++)
                    nrm += vr[k * n + i] * vr[k * n + i]
                         + (vi ? vi[k * n + i] * vi[k * n + i] : 0.0);
                nrm = sqrt(nrm);
                if (!(nrm > 0.0)) { dep[k] = 1; any_dep = true; continue; }  /* already zero */
                double* wr = &basis_r[nb * n];
                double* wi = &basis_i[nb * n];
                for (size_t i = 0; i < n; i++) {
                    wr[i] = vr[k * n + i] / nrm; wi[i] = (vi ? vi[k * n + i] : 0.0) / nrm;
                }
                for (int pass = 0; pass < 2; pass++)
                    for (size_t q = 0; q < nb; q++) {
                        const double* qr = &basis_r[q * n];
                        const double* qi = &basis_i[q * n];
                        double dr = 0.0, di = 0.0;       /* <q, w> = sum conj(q) w */
                        for (size_t i = 0; i < n; i++) {
                            dr += qr[i] * wr[i] + qi[i] * wi[i];
                            di += qr[i] * wi[i] - qi[i] * wr[i];
                        }
                        for (size_t i = 0; i < n; i++) {
                            wr[i] -= dr * qr[i] - di * qi[i];
                            wi[i] -= dr * qi[i] + di * qr[i];
                        }
                    }
                double res = 0.0;
                for (size_t i = 0; i < n; i++) res += wr[i] * wr[i] + wi[i] * wi[i];
                res = sqrt(res);
                if (res < rtol) { dep[k] = 1; any_dep = true; continue; }
                for (size_t i = 0; i < n; i++) { wr[i] /= res; wi[i] /= res; }
                nb++;
            }
            if (!any_dep) continue;
            /* Kept rows first, zero rows after, in the cluster's slots. */
            size_t nk = 0;
            for (size_t t = 0; t < m_cl; t++) {
                size_t k = cl[t];
                if (dep[k]) continue;
                memcpy(&tmp[nk * 2 * n], &vr[k * n], sizeof(double) * n);
                if (vi) memcpy(&tmp[nk * 2 * n + n], &vi[k * n], sizeof(double) * n);
                else memset(&tmp[nk * 2 * n + n], 0, sizeof(double) * n);
                nk++;
            }
            for (size_t t = 0; t < m_cl; t++) {
                size_t k = cl[t];
                if (t < nk) {
                    memcpy(&vr[k * n], &tmp[t * 2 * n], sizeof(double) * n);
                    if (vi) memcpy(&vi[k * n], &tmp[t * 2 * n + n], sizeof(double) * n);
                } else {
                    memset(&vr[k * n], 0, sizeof(double) * n);
                    if (vi) memset(&vi[k * n], 0, sizeof(double) * n);
                }
            }
            zeroed += m_cl - nk;
        }
    }
    free(mark); free(cl); free(stk); free(basis_r); free(basis_i); free(tmp); free(dep); free(unc);
    return zeroed;
}

bool eigen_zero_dependent_vectors(const Expr* m, const Expr* a_or_null,
                                  Expr* vals, Expr* vecs) {
    if (!defect_is_list(vals) || !defect_is_list(vecs)) return false;
    size_t n = vals->data.function.arg_count;
    if (n < 2 || vecs->data.function.arg_count != n) return false;

    double scale = 0.0;
    if (!defect_matrix_scale(m, &scale)) return false;
    if (a_or_null && !defect_matrix_scale(a_or_null, &scale)) return false;

    double* lr = (double*)malloc(sizeof(double) * n);
    double* li = (double*)malloc(sizeof(double) * n);
    double* vr = (double*)malloc(sizeof(double) * n * n);
    double* vi = (double*)malloc(sizeof(double) * n * n);
    double* absA = NULL;      /* |m| row-major (standard problems only) */
    bool ok = lr && li && vr && vi;
    bool changed = false;
    if (ok && !a_or_null && m->data.function.arg_count == n) {
        absA = (double*)malloc(sizeof(double) * n * n);
        for (size_t i = 0; absA && i < n; i++) {
            const Expr* row = m->data.function.args[i];
            if (row->data.function.arg_count != n) { free(absA); absA = NULL; break; }
            for (size_t j = 0; j < n; j++) {
                double re, im;
                defect_leaf(row->data.function.args[j], &re, &im);
                absA[i * n + j] = hypot(re, im);
            }
        }
    }
    for (size_t k = 0; ok && k < n; k++) {
        if (!defect_leaf(vals->data.function.args[k], &lr[k], &li[k])) ok = false;
        const Expr* v = vecs->data.function.args[k];
        if (ok && (!defect_is_list(v) || v->data.function.arg_count != n)) ok = false;
        for (size_t i = 0; ok && i < n; i++)
            if (!defect_leaf(v->data.function.args[i], &vr[k * n + i], &vi[k * n + i]))
                ok = false;
    }
    if (ok && eigen_defect_zero_rows(n, lr, li, vr, vi, absA, scale) > 0) {
        /* Rebuild the vector list from the arrays (Real, or Complex when
         * the imaginary part is nonzero), as the kernels' builders do. */
        for (size_t k = 0; k < n; k++) {
            Expr** comps = (Expr**)malloc(sizeof(Expr*) * n);
            for (size_t i = 0; i < n; i++) {
                if (vi[k * n + i] == 0.0) comps[i] = expr_new_real(vr[k * n + i]);
                else {
                    Expr* ca[2] = { expr_new_real(vr[k * n + i]), expr_new_real(vi[k * n + i]) };
                    comps[i] = expr_new_function(expr_new_symbol(SYM_Complex), ca, 2);
                }
            }
            expr_free(vecs->data.function.args[k]);
            vecs->data.function.args[k] = expr_new_function(expr_new_symbol(SYM_List), comps, n);
            free(comps);
        }
        changed = true;
    }
    free(lr); free(li); free(vr); free(vi); free(absA);
    return changed;
}
