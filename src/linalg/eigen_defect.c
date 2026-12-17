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
 * This module post-processes a computed (eigenvalues, eigenvectors) pair
 * under the default ZeroTest -> Automatic.  Eigenvalues are grouped only when
 * they are IDENTICAL as machine numbers (issue #190): computed eigenvalues
 * that differ, by however little, are distinct eigenvalues of the computed
 * problem and each keeps its own eigenvector, as the reference does for
 * {{2., 1.}, {0., 2. + 10.^-15}} or {{3., 1.}, {-1., 1.}} (rounding splits
 * the exactly defective eigenvalue 2 into 2 +- 2*^-8).  The v0.7294 rule
 * (issue #175) grouped values within an estimated computed accuracy and so
 * zeroed one vector of such pairs; it also cost an O(n^3) condition-number
 * estimate on every call.  A user ZeroTest -> f decides eigenvalue equality
 * with f instead; that path is eigen_zerotest_fixup in eigen.c.
 *
 * Inside a group of m identical values the vectors are run through a
 * re-orthogonalised Gram-Schmidt and a vector whose component outside the
 * span of the earlier ones is below 10 eps^(1/m) is dependent -- an m-fold
 * Jordan chain perturbs eigenvectors by O(eps^(1/m)).  Dependent vectors
 * become zero vectors and move to the end of the group's slots; the
 * eigenvalue list is untouched.  {{2., 1.}, {0., 2.}} (eigenvalues 2., 2.)
 * keeps {{1., 0.}, {0., 0.}}; 2. IdentityMatrix[2] keeps its two vectors.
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

/* Group id of each eigenvalue: grp[k] is the smallest index holding a value
 * identical to (lr[k], li[k]) as a machine number.  Exact equality is
 * transitive, so no linkage is needed.  O(n^2) comparisons, no arithmetic --
 * negligible beside the O(n^3) eigen solve.  Returns the size of the largest
 * group (1 when every value is distinct). */
static size_t defect_identical_groups(size_t n, const double* lr, const double* li,
                                      size_t* grp) {
    size_t gmax = 1;
    for (size_t k = 0; k < n; k++) grp[k] = k;
    for (size_t s = 0; s < n; s++) {
        if (grp[s] != s) continue;
        size_t cnt = 1;
        for (size_t w = s + 1; w < n; w++)
            if (grp[w] == w && lr[w] == lr[s] && li[w] == li[s]) { grp[w] = s; cnt++; }
        if (cnt > gmax) gmax = cnt;
    }
    return gmax;
}

size_t eigen_defect_zero_rows(size_t n, const double* lr, const double* li,
                              double* vr, double* vi) {
    if (n < 2) return 0;
    size_t* grp = (size_t*)malloc(sizeof(size_t) * n);
    if (!grp) return 0;
    size_t gmax = defect_identical_groups(n, lr, li, grp);
    if (gmax < 2) { free(grp); return 0; }       /* all distinct: nothing to do */

    size_t zeroed = 0;
    size_t* cl = (size_t*)malloc(sizeof(size_t) * gmax);
    double* basis_r = (double*)malloc(sizeof(double) * gmax * n);
    double* basis_i = (double*)malloc(sizeof(double) * gmax * n);
    double* tmp = (double*)malloc(sizeof(double) * 2 * gmax * n);
    char* dep = (char*)calloc(n, 1);
    if (cl && basis_r && basis_i && tmp && dep) {
        for (size_t s = 0; s < n; s++) {
            if (grp[s] != s) continue;
            /* The group of s, in output (sorted) order. */
            size_t m_cl = 0;
            for (size_t w = s; w < n; w++) if (grp[w] == s) cl[m_cl++] = w;
            if (m_cl < 2) continue;
            /* An m-fold Jordan chain perturbs its computed eigenvectors by
             * O(eps^(1/m)); a component outside the span of the earlier
             * vectors below 10 eps^(1/m) is dependent. */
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
                /* re-orthogonalised (two-pass) complex Gram-Schmidt */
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
            /* Kept rows first, zero rows after, in the group's slots. */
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
    free(grp); free(cl); free(basis_r); free(basis_i); free(tmp); free(dep);
    return zeroed;
}

bool eigen_zero_dependent_vectors(Expr* vals, Expr* vecs) {
    if (!defect_is_list(vals) || !defect_is_list(vecs)) return false;
    size_t n = vals->data.function.arg_count;
    if (n < 2 || vecs->data.function.arg_count != n) return false;

    /* Eigenvalues first: when no two are identical (the common case) the
     * O(n^2) vector components are never read. */
    double* lr = (double*)malloc(sizeof(double) * n);
    double* li = (double*)malloc(sizeof(double) * n);
    size_t* grp = (size_t*)malloc(sizeof(size_t) * n);
    bool ok = lr && li && grp;
    for (size_t k = 0; ok && k < n; k++)
        if (!defect_leaf(vals->data.function.args[k], &lr[k], &li[k])) ok = false;
    ok = ok && defect_identical_groups(n, lr, li, grp) >= 2;
    free(grp);

    double* vr = ok ? (double*)malloc(sizeof(double) * n * n) : NULL;
    double* vi = ok ? (double*)malloc(sizeof(double) * n * n) : NULL;
    ok = ok && vr && vi;
    bool changed = false;
    for (size_t k = 0; ok && k < n; k++) {
        const Expr* v = vecs->data.function.args[k];
        if (!defect_is_list(v) || v->data.function.arg_count != n) { ok = false; break; }
        for (size_t i = 0; ok && i < n; i++)
            if (!defect_leaf(v->data.function.args[i], &vr[k * n + i], &vi[k * n + i]))
                ok = false;
    }
    if (ok && eigen_defect_zero_rows(n, lr, li, vr, vi) > 0) {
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
    free(lr); free(li); free(vr); free(vi);
    return changed;
}
