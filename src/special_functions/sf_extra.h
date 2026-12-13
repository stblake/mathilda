/* sf_extra.h -- Haversine, Gudermannian (and inverses), DawsonF,
 * GammaRegularized, Hypergeometric2F1Regularized, EllipticNomeQ,
 * InverseEllipticNomeQ, KleinInvariantJ, DedekindEta, ClebschGordan,
 * SphericalHarmonicY (src/special_functions/sf_extra.c). */
#ifndef SF_EXTRA_H
#define SF_EXTRA_H

#include <stdbool.h>
#include <stddef.h>

/* Machine helpers: the element kernels, Compile lowerings and scalar paths. */
bool sfx_haversine_r(double x, double* o);
bool sfx_haversine_c(double x, double y, double* re, double* im);
bool sfx_inverse_haversine_r(double x, double* o);
bool sfx_gudermannian_r(double x, double* o);
bool sfx_inverse_gudermannian_r(double x, double* o);
bool sfx_dawson_r(double x, double* o);
bool sfx_dawson_c(double x, double y, double* re, double* im);
bool sfx_gamma_regularized_c(double ar, double ai, double zr, double zi, double* rr, double* ri);
bool sfx_hyper2f1reg_n(const double* re, const double* im, size_t n, double* rr, double* ri);
bool sfx_nome_r(double m, double* o);
bool sfx_nome_c(double mr, double mi, double* re, double* im);
bool sfx_inverse_nome_r(double q, double* o);
bool sfx_inverse_nome_c(double qr, double qi, double* re, double* im);
bool sfx_klein_j_c(double tr, double ti, double* re, double* im);
bool sfx_dedekind_eta_c(double tr, double ti, double* re, double* im);

/* Registration, attributes, docstrings and kernels; called from core_init(). */
void sf_extra_init(void);

#endif /* SF_EXTRA_H */
