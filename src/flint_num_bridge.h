/*
 * flint_num_bridge.h
 * ------------------
 * Boundary between Mathilda's numeric Expr scalars and FLINT's arbitrary-
 * precision complex ball arithmetic (arb/acb), for the transcendental special
 * functions. FLINT's acb_hypgeom / acb_dirichlet kernels are rigorous (correct
 * rounding, full complex plane, standard branch cuts), so they back the FLINT`
 * context wrappers exposed at the REPL and, over time, transparent numeric
 * fast paths for the hand-rolled MPFR kernels.
 *
 * Each entry point takes numeric Expr arguments (Integer / BigInt / Rational /
 * Real / MPFR / Complex of those) and returns a freshly-owned numeric Expr
 * (EXPR_MPFR, or Complex[...] when the imaginary part is non-zero), using the
 * working precision implied by the arguments (machine 53-bit floor). It returns
 * NULL — leaving the caller's FLINT`f[...] unevaluated — when an argument is
 * non-numeric / symbolic, or the result is a pole / non-finite, or FLINT is
 * absent (USE_FLINT undefined). No argument is mutated.
 */
#ifndef FLINT_NUM_BRIDGE_H
#define FLINT_NUM_BRIDGE_H

#include "expr.h"

#ifdef __cplusplus
extern "C" {
#endif

Expr* flint_num_zeta(const Expr* s);                       /* Zeta[s]            */
Expr* flint_num_hurwitz_zeta(const Expr* s, const Expr* a);/* HurwitzZeta[s, a]  */
Expr* flint_num_zeta_deriv(long n, const Expr* s);         /* Derivative[n][Zeta][s] */
#ifdef USE_MPFR
#include <mpfr.h>
/* The Taylor jet of zeta at a real x != 1: out[j] = zeta^(j)(x)/j!, j < len
 * (1 <= len <= 64), each to the precision of out[j] (arb's rigorous ball, the
 * working precision raised until it is that tight).  False without FLINT, at
 * the pole, or when the ball does not tighten. */
bool flint_zeta_jet_mpfr(mpfr_t* out, long len, const mpfr_t x);
/* BesselJ/Y/I/K (kind 'J', 'Y', 'I', 'K') of a complex order nu and argument z,
 * each given as an (re, im) MPFR pair, by arb's acb_hypgeom_bessel_*: the
 * working precision is raised until the ball's relative accuracy reaches
 * `bits`, then the midpoint is written to (out_re, out_im) (initialised by the
 * caller).  False without FLINT, for a non-finite value, or when `bits` is not
 * reached within a bounded ladder. */
bool flint_bessel_mpfr(char kind, const mpfr_t nu_re, const mpfr_t nu_im,
                       const mpfr_t z_re, const mpfr_t z_im,
                       mpfr_t out_re, mpfr_t out_im, long bits);
#endif
Expr* flint_num_polygamma(const Expr* n, const Expr* z);   /* PolyGamma[n, z]    */
Expr* flint_num_polygamma_frac(const Expr* nu, const Expr* z); /* non-integer order */
Expr* flint_num_polylog(const Expr* s, const Expr* z);     /* PolyLog[s, z]      */
/* PolyLog[s, z] at 53 bits for machine arguments (the machine kernels' last
 * resort; sf_machine_zeta.c). */
bool flint_polylog_d(double sr, double si, double zr, double zi, double* rr, double* ri);
Expr* flint_num_airy_ai(const Expr* z);                    /* AiryAi[z]          */
Expr* flint_num_erf(const Expr* z);                        /* Erf[z]  (entire)   */
Expr* flint_num_erfc(const Expr* z);                       /* Erfc[z] (entire)   */
Expr* flint_num_barnesg(const Expr* z);                    /* BarnesG[z] (entire) */
Expr* flint_num_erfi(const Expr* z);                       /* Erfi[z] (entire)   */
Expr* flint_num_airy_ai_prime(const Expr* z);              /* AiryAiPrime[z]     */
Expr* flint_num_airy_bi(const Expr* z);                    /* AiryBi[z]          */
Expr* flint_num_airy_bi_prime(const Expr* z);              /* AiryBiPrime[z]     */
Expr* flint_num_lerchphi(const Expr* z, const Expr* s, const Expr* a); /* LerchPhi[z,s,a] */
Expr* flint_num_stieltjes(const Expr* n, const Expr* a);   /* StieltjesGamma[n,a]*/
Expr* flint_num_expint(const Expr* s, const Expr* z);      /* ExpIntegralE[s, z] */
Expr* flint_num_gamma_upper(const Expr* a, const Expr* z);  /* Gamma[a, z] (upper incomplete) */
/* Its machine twin at a = ar + i ai, z = zr + i zi, rounded from a certified
 * 53-bit ball: the last resort of gamma_upper_machine, so the scalar, packed,
 * NDArray and Compile surfaces agree where the double routes decline. False
 * without FLINT, at a pole, or when the value is not a finite double. */
bool flint_gamma_upper_d(double ar, double ai, double zr, double zi, double* rr, double* ri);
/* PolyLog[n, p, z], Nielsen's S_{n,p}(z), numerically: the Stirling-number
 * series (positive integer p, small |z|), the generalized-power series
 * (any p, |z| < 1) or tanh-sinh quadrature of
 * 1/(Gamma(n) Gamma(p+1)) Int_0^1 (-Log t)^(n-1) (-Log(1 - z t))^p dt/t (Re n > 0,
 * any z; principal logarithms). The caller decides which calls evaluate. NULL
 * when no method applies or the value is not finite. */
Expr* flint_num_nielsen_polylog(const Expr* n, const Expr* p, const Expr* z);
/* BesselJZero at arbitrary precision: the zero of BesselJ[nu, x] nearest the
 * machine zero `seed`, by Newton in arb, returned at `bits` bits. */
Expr* flint_num_bessel_j_zero(const Expr* nu, double seed, long bits);
/* The same for BesselY[nu, x] (BesselYZero). */
Expr* flint_num_bessel_y_zero(const Expr* nu, double seed, long bits);
/* ZetaZero[n]: 1/2 + I t_n, t_n the n-th positive zero of RiemannSiegelZ
 * (certified index; n < 0 the conjugate), at `bits` bits. n an exact nonzero
 * integer, |n| < 2^56. NULL otherwise or without FLINT. */
Expr* flint_num_zeta_zero(const Expr* n, long bits);
/* The n-th zero (n >= 1, exact) of AiryAi (which 0), AiryAiPrime (1),
 * AiryBi (2) or AiryBiPrime (3), a negative real, at `bits` bits. */
Expr* flint_num_airy_zero(int which, const Expr* n, long bits);
/* QPochhammer[a, q] (n == NULL) and QPochhammer[a, q, n] for any n, |q| < 1:
 * (a; q)_n = (a; q)_inf / (a q^n; q)_inf. */
Expr* flint_num_qpochhammer(const Expr* a, const Expr* q, const Expr* n);

/* Legendre functions of a general degree n and order m. `type` follows arb:
 * 0 is the Ferrers form (the reference's types 1 and 2, cut on (-inf, -1] and
 * [1, inf)), 1 the form analytic off (-inf, 1] (the reference's type 3). */
Expr* flint_num_legendre_p(const Expr* n, const Expr* m, const Expr* z, int type);
Expr* flint_num_legendre_q(const Expr* n, const Expr* m, const Expr* z, int type);

/* The numeric tail of a special-function builtin. flint_num_call_inexact is
 * true iff every argument of `call` is a number (Integer, Rational, Real,
 * arbitrary-precision Real, or a Complex of those) and at least one of them
 * is inexact: the case where the arb value is the answer. flint_num_for_call
 * takes an arb result (consumed; NULL passes through) and lowers it to
 * machine Reals when a machine-precision argument governs, so a machine call
 * answers with a machine number. Both always compiled. */
bool  flint_num_call_inexact(const Expr* call);
Expr* flint_num_for_call(Expr* r, const Expr* call);

/* The Legendre elliptic integrals, in the PARAMETER convention m = k^2 that
 * Mathematica uses (not the modulus k) -- which is also Arb's, so no argument
 * translation happens here:
 *
 *   EllipticK[m]           = F(Pi/2 | m)
 *   EllipticE[m]           = E(Pi/2 | m)
 *   EllipticF[phi, m]      = Int_0^phi dt / Sqrt(1 - m Sin[t]^2)
 *   EllipticE[phi, m]      = Int_0^phi Sqrt(1 - m Sin[t]^2) dt
 *   EllipticPi[n, m]       = Pi(n; Pi/2 | m)
 *   EllipticPi[n, phi, m]  = Int_0^phi dt / ((1 - n Sin[t]^2) Sqrt(1 - m Sin[t]^2))
 *
 * Arb defines the incomplete forms on -Pi/2 <= Re phi <= Pi/2 and extends them
 * by the quasi-period (F(phi + k Pi | m) = F(phi | m) + 2 k K(m), and likewise
 * for E and Pi), so a phi of any size or complexity is handled here rather than
 * by the caller. EllipticPi with n > 1 crosses the pole at Sin[t]^2 = 1/n: the
 * value is complex, the limit n -> n - i0 (Cauchy principal value plus half the
 * residue; see flint_num_elliptic_inc_sided for the convention on a cut). */
Expr* flint_num_elliptic_k(const Expr* m);                              /* EllipticK[m]        */
Expr* flint_num_elliptic_e(const Expr* m);                              /* EllipticE[m]        */
Expr* flint_num_elliptic_f(const Expr* phi, const Expr* m);             /* EllipticF[phi, m]   */
Expr* flint_num_elliptic_e_inc(const Expr* phi, const Expr* m);         /* EllipticE[phi, m]   */
Expr* flint_num_elliptic_pi(const Expr* n, const Expr* m);              /* EllipticPi[n, m]    */
Expr* flint_num_elliptic_pi_inc(const Expr* n, const Expr* phi,
                                const Expr* m);                          /* EllipticPi[n,phi,m] */

/* The incomplete integrals with the side of a cut given: side_x for
 * x = Cos[phi]^2 (on its cut where Re phi is an odd multiple of Pi/2),
 * side_y for y = 1 - m Sin[phi]^2, side_p for p = 1 - n Sin[phi]^2 (PI
 * only); each is
 * 0 (as the numerical arguments fall), +1 or -1 (the quantity is ON its cut
 * (-oo, 0], or within the noise of it: the limit from Im > 0, resp. < 0).
 * src/numeric.c decides the side exactly for an exact argument; +1 is also
 * the value at an argument exactly on the cut (the convention: continuous
 * from above, like the principal Sqrt and Log; for real phi, m -> m - i0 and
 * n -> n - i0). See nb_ell_* in flint_num_bridge.c. */
enum { FLINT_ELL_F = 0, FLINT_ELL_E = 1, FLINT_ELL_PI = 2 };
Expr* flint_num_elliptic_inc_sided(int kind, const Expr* n, const Expr* phi, const Expr* m,
                                   int side_x, int side_y, int side_p);

/* HypergeometricU[a, b, z] -- the Tricomi confluent hypergeometric U, via FLINT's
 * rigorous acb_hypgeom_u (correct rounding, full complex plane, standard branch
 * cut on z from -infinity to 0, integer b handled natively). Used for the MPFR /
 * complex / z<=0 numerics of HypergeometricU and (through the confluent template)
 * WhittakerW. */
/* RiemannSiegelZ[t] (theta = 0) / RiemannSiegelTheta[t] (theta = 1), real or
 * complex t, through acb_dirichlet_hardy_z / _theta. */
Expr* flint_num_hardy(const Expr* t, int theta);
/* Their machine twin at t = tr + i ti: false when FLINT is absent or the value
 * is not finite. */
bool  flint_hardy_d(int theta, double tr, double ti, double* rr, double* ri);
Expr* flint_num_hypergeometric_u(const Expr* a, const Expr* b, const Expr* z);

/* ParabolicCylinderD[nu, z], D_nu(z), through acb_hypgeom_u (Re z > 0) or the
 * two-term acb_hypgeom_m / acb_rgamma form (Re z <= 0); entire in nu and z. */
Expr* flint_num_pcfd(const Expr* nu, const Expr* z);
/* Its machine twin at nu = nr + i ni, z = zr + i zi, correctly rounded from a
 * certified 53-bit ball: the last resort of the machine kernel
 * (sf_machine_pcfd*), so the scalar, packed, NDArray and Compile surfaces all
 * answer -- and agree -- where the double algorithms decline. False without
 * FLINT or when the value is not a finite double. */
bool flint_pcfd_d(double nr, double ni, double zr, double zi, double* rr, double* ri);

/* GegenbauerC[n, lambda, z]: the three-term recurrence for a non-negative
 * integer n (<= 10^5; the explicit-polynomial convention, finite for every
 * lambda), acb_hypgeom_gegenbauer_c otherwise; 0 at lambda = 0. And its machine
 * twin (parts of n, lambda, z), correctly rounded from a 53-bit ball. */
Expr* flint_num_gegenbauer(const Expr* n, const Expr* lam, const Expr* z);
bool flint_gegenbauer_d(double nr, double ni, double lr, double li, double zr, double zi,
                        double* rr, double* ri);

/* The Jacobi elliptic family at (u, m): which = 0..11 the ratios pq in the
 * JAC_* order of special_functions/jacobi_elliptic.h, 12 the amplitude. Theta
 * quotients at tau = i K(1-m)/K(m) after the real-m transformations. And its
 * machine twin. */
Expr* flint_num_jacobi(int which, const Expr* u, const Expr* m);
bool flint_jacobi_d(int which, double ur, double ui, double mr, double mi,
                    double* rr, double* ri);

/* HankelH1/H2 and the spherical Bessel family at (order, z): code in the HS_*
 * order of special_functions/hankel_spherical.h (0 H1, 1 H2, 2 j, 3 y, 4 h1,
 * 5 h2); the Hankel forms through K where J +- i Y would cancel. And its
 * machine twin. */
Expr* flint_num_hankel_sph(int code, const Expr* n, const Expr* z);
bool flint_hankel_sph_d(int code, double nr, double ni, double zr, double zi,
                        double* rr, double* ri);

/* EllipticTheta (prime = 0) / EllipticThetaPrime (prime = 1) [a, u, q] of nome
 * q: arb's theta at tau = log(q)/(i pi), z = u/pi (modular reduction near
 * |q| = 1). And its machine twin. */
Expr* flint_num_theta(int a, int prime, const Expr* u, const Expr* q);
bool flint_theta_d(int a, int prime, double ur, double ui, double qr, double qi,
                   double* rr, double* ri);

/* The Weierstrass functions (kind = WP_P / WP_PPRIME / WP_ZETA / WP_SIGMA of
 * special_functions/weierstrass.h) at u over invariants (g2, g3): arb's
 * acb_elliptic_* on the lattice (1, tau) of the normalised half-periods; the
 * machine twin; the half-periods {w1, w3}; the invariants {g2, g3}. */
Expr* flint_num_weierstrass(int kind, const Expr* u, const Expr* g2, const Expr* g3);
bool flint_weierstrass_d(int kind, double ur, double ui, double g2r, double g2i,
                         double g3r, double g3i, double* rr, double* ri);
Expr* flint_num_wp_halfperiods(const Expr* g2, const Expr* g3);
/* the function of the lattice (1, tau) at z, both double-double {re hi, re lo,
 * im hi, im lo}: the machine kernel's second chance near a zero */
bool flint_wp_unit_d(int kind, const double z[4], const double tau[4], double* rr, double* ri);
Expr* flint_num_wp_invariants(const Expr* w1, const Expr* w3);

/* BetaRegularized[z, a, b] / [z0, z1, a, b]: arb's regularized lower
 * incomplete beta (acb_hypgeom_beta_lower) on the precision ladder; and the
 * machine twins. */
Expr* flint_num_betareg(const Expr* z, const Expr* a, const Expr* b);
bool flint_betareg_d(double zr, double zi, double ar, double ai, double br, double bi,
                     double* rr, double* ri);
/* GammaRegularized[a, z] (z1 == NULL) and [a, z0, z1] on the precision
 * ladder: arb's real regularized P/Q for a > 0 and z >= 0 (the three-argument
 * form through the small pair), acb's regularized upper function otherwise. */
Expr* flint_num_gammareg(const Expr* a, const Expr* z0, const Expr* z1);
/* InverseGammaRegularized[a, s] (z0 == NULL) and [a, z0, s]; and
 * InverseBetaRegularized[s, a, b] (z0 == NULL) and [z0, s, a, b]: Newton's
 * method in ln x on arb's regularized functions, the working precision doubled
 * at each step from the machine solution.  Real arguments only; NULL when an
 * argument is not a real number, a parameter is not positive, or the target
 * is outside [0, 1].  The result has the arguments' precision (MPFR). */
Expr* flint_num_inverse_gammareg(const Expr* a, const Expr* z0, const Expr* s);
Expr* flint_num_inverse_betareg(const Expr* z0, const Expr* s, const Expr* a, const Expr* b);
/* CarlsonRF[x, y, z] and JacobiZeta[phi, m] on the precision ladder; the
 * R_F machine twin at 53 bits (complex or negative arguments). */
Expr* flint_num_carlson_rf(const Expr* x, const Expr* y, const Expr* z);
Expr* flint_num_jacobi_zeta(const Expr* phi, const Expr* m);
bool flint_carlson_rf_d(double xr, double xi, double yr, double yi, double zr, double zi,
                        double* rr, double* ri);
/* Beta[z, a, b], the unregularized lower incomplete beta, at 53 bits. */
bool flint_betainc_d(double zr, double zi, double ar, double ai, double br, double bi,
                     double* rr, double* ri);
Expr* flint_num_betareg4(const Expr* z0, const Expr* z1, const Expr* a, const Expr* b);
bool flint_betareg4_d(double z0r, double z0i, double z1r, double z1i, double ar, double ai,
                      double br, double bi, double* rr, double* ri);

/* AppellF1..F4 (kind 1..4, n = 6 or 7 arguments in the head's order): appell_acb
 * on the precision ladder; and the 53-bit twin behind the machine kernel. */
Expr* flint_num_appell(int kind, const Expr* const* args, int n);
bool flint_appell_d(int kind, const double* re, const double* im, double* rr, double* ri);

/* StruveH[nu, z] -- the Struve function H_nu(z). FLINT/arb ships no Struve
 * kernel, so this is composed from the rigorous regularized generalized
 * hypergeometric: H_nu(z) = (z/2)^(nu+1) * 1F2~(1; 3/2, nu+3/2; -z^2/4). The
 * regularized form folds the 1/Gamma factors into the sum, so it is entire in
 * nu (no poles) and valid over the whole complex plane. A cancellation
 * allowance (~1.44*|z| bits) is pre-added to the working precision so a large
 * |z| gets its bits up front rather than by blind doubling. */
/* Derivative[1, 0][BesselJ|Y|I|K][nu, z]: d/dnu, kind 'J', 'Y', 'I' or 'K'
 * (Y, K: non-integer nu only). */
Expr* flint_num_bessel_order_deriv(char kind, const Expr* nu, const Expr* z);
Expr* flint_num_struveh(const Expr* nu, const Expr* z);     /* StruveH[nu, z]    */
/* StruveL[nu, z] -- the modified Struve function, the same regularized 1F2
 * with +z^2/4: L_nu(z) = (z/2)^(nu+1) * 1F2~(1; 3/2, nu+3/2; z^2/4). */
Expr* flint_num_struvel(const Expr* nu, const Expr* z);     /* StruveL[nu, z]    */
/* AngerJ[nu, z] (weber == 0) / WeberE[nu, z] (weber == 1) through the two
 * regularized 1F2 series of DLMF 11.10.8-11; whole complex plane. */
Expr* flint_num_anger_weber(const Expr* nu, const Expr* z, int weber);
/* AngerJ[nu, mu, z] / WeberE[nu, mu, z] -- the associated functions, through
 * two regularized 2F3 series; unevaluated (NULL) at a negative-integer mu. */
Expr* flint_num_anger_weber3(const Expr* nu, const Expr* mu, const Expr* z, int weber);
/* KelvinBer / KelvinBei / KelvinKer / KelvinKei [nu, z] (which = 0..3): ber/bei
 * from two 0F1~ at +-i z^2/4, ker/kei from K_nu at z e^(+-pi i/4) with the
 * DLMF 10.34.2 continuation, so the only cut is the negative real axis. */
Expr* flint_num_kelvin(const Expr* nu, const Expr* z, int which);

/* MathieuC[a, q, z] (odd == 0) / MathieuS[a, q, z] (odd == 1), or the
 * z-derivative MathieuCPrime / MathieuSPrime (deriv == 1), at arbitrary
 * precision: the ball-arithmetic Floquet kernel of
 * special_functions/mathieu_arb.c, run inside the precision ladder. NULL when
 * the kernel cannot answer (no machine plan, degenerate normalization). */
Expr* flint_num_mathieu(const Expr* a, const Expr* q, const Expr* z, int odd, int deriv);
/* MathieuCharacteristicExponent[a, q] at arbitrary precision (the Taylor
 * monodromy of special_functions/mathieu_exponent.c in arb, in the ladder). */
Expr* flint_num_mathieu_exponent(const Expr* a, const Expr* q);

/* Hypergeometric2F1[a, b, c, z] at arbitrary precision (acb_hypgeom_2f1, with
 * its transformations near z = 1). Used by HypergeometricPFQ's MPFR path. */
Expr* flint_num_hyp2f1(const Expr* a, const Expr* b, const Expr* c, const Expr* z);
/* Hypergeometric0F1[b, z] at arbitrary precision (acb_hypgeom_0f1, with the
 * Bessel asymptotics at large |z|). Used by HypergeometricPFQ's numeric path. */
Expr* flint_num_hyp0f1(const Expr* b, const Expr* z);
/* HypergeometricPFQ[{a..}, {b..}, z] at `outb` bits (acb_hypgeom_pfq, a
 * doubling ladder from `wp0` working bits). For the heavily cancelling direct
 * series HypergeometricPFQ's MPFR path hands over; NULL when it cannot. */
Expr* flint_num_pfq(const Expr* const* a, size_t p, const Expr* const* b, size_t q,
                    const Expr* z, long outb, long wp0);

/* P F_{P-1}(a_1..a_P; b_1..b_{P-1}; z), P >= 2, on the whole principal sheet
 * (cut [1, Infinity) taken from below): the series for |z| <= 3/4, the 1/z
 * connection formula (Slater, log case by certified perturbation) for
 * |z| >= 5/4, Taylor continuation of the hypergeometric ODE in between, and
 * at z = 1 (Re(sum b - sum a) > 0) the series with its Hurwitz-zeta tail.
 * The output precision is the minimum inexact precision of the arguments
 * (floor 53). NULL for a lower-parameter pole, z = 1 with no value, or
 * non-numeric input. */
Expr* flint_num_pfq_continued(const Expr* const* a, size_t P, const Expr* const* b,
                              const Expr* z);
/* The same at machine precision for double (re, im) inputs (ai / bi may be
 * NULL): the helper behind the scalar, buffer and Compile[] surfaces of
 * HypergeometricPFQ for p = q + 1 where the machine series declines. */
bool flint_pfq_continued_d(const double* ar, const double* ai, size_t P,
                           const double* br, const double* bi,
                           double zr, double zi, double* rr, double* ri);

/* The certified hypergeometric evaluator (issue #195): kind FLINT_HYP_PFQ is
 * pFq(a; b; z) for every p, q (0F1, 1F1, 2F1 and the p+1Fp continuation by
 * their own arb kernels; terminating series of any p), kind FLINT_HYP_U is
 * HypergeometricU (p = q = 1); `reg` divides by prod Gamma(b_j), the limit at
 * a pole of Gamma(b_j) included. The result carries the minimum inexact
 * precision of the arguments (floor 53, lowered to machine numbers when that
 * is 53 and the value is a normal double), and is CERTIFIED: arb's ball has at
 * least that many correct bits, the working precision climbing as the
 * cancellation demands (up to 65536 bits). NULL when that cannot be reached,
 * for non-numeric input, or a value that does not exist. */
enum { FLINT_HYP_PFQ = 0, FLINT_HYP_U = 1 };
Expr* flint_num_hyp_certified(int kind, int reg, const Expr* const* a, size_t p,
                              const Expr* const* b, size_t q, const Expr* z);
/* The same for double (re, im) inputs (ai / bi may be NULL; zi = -0. on a cut
 * is the limit from below), answering a correctly rounded-from-certified double
 * pair: the fallback behind every machine surface of the hypergeometric heads
 * (scalar, packed / NDArray, Compile[]). False when the value is not a normal
 * double (|v| < DBL_MIN or overflow) -- the Expr form then answers in MPFR. */
bool flint_hyp_certified_d(int kind, int reg, const double* ar, const double* ai, size_t p,
                           const double* br, const double* bi, size_t q,
                           double zr, double zi, double* rr, double* ri);

/* MeijerG[{{a_1..a_n},{a_n+1..a_p}}, {{b_1..b_m},{b_m+1..b_q}}, z, r] via
 * Slater's theorem over arb's regularized pFq (the dual expansion in 1/w for
 * p > q or p == q, |w| > 1; w = z^(1/r)), with the log case (integer-differing
 * b's) handled by perturbation. `a` holds a_1..a_p, `b` b_1..b_q; `r` may be
 * NULL (r = 1). The output precision is the minimum inexact precision of the
 * arguments (machine floor). NULL for non-numeric input, z = 0, a value that
 * does not exist, or p == q >= 3 with |w| = 1 (no continuation implemented). */
Expr* flint_num_meijerg(const Expr* const* a, size_t n, size_t p,
                        const Expr* const* b, size_t m, size_t q,
                        const Expr* z, const Expr* r);

/* The same engine on machine inputs, rounded to double: the fallback behind
 * src/special_functions/sf_machine_meijerg.c when the machine Slater sum
 * declines (log case, cancellation), so every machine surface still answers.
 * ai / bi may be NULL. *is_c is false when the imaginary part is exactly zero.
 * Returns false without FLINT or when the value does not exist. */
bool flint_mg_eval_d(const double* ar, const double* ai, size_t n, size_t p,
                     const double* br, const double* bi, size_t m, size_t q,
                     double r, double zr, double zi,
                     double* rr, double* ri, bool* is_c);

/* Laurent expansion about eps = 0 of
 *
 *   F(eps) = prod_{i < nf} Gamma(x_i + s_i eps)^{e_i},   s_i, e_i in {+1, -1},
 *
 * as F = eps^v (f_0 + f_1 eps + ... + f_{T-1} eps^{T-1} + O(eps^T)). x_i is
 * read EXACTLY from x[4i .. 4i+3] = (re.hi, re.lo, im.hi, im.lo); an x_i with
 * lo parts and imaginary part zero and an integer hi <= 0 is a pole of Gamma
 * (a zero of 1/Gamma) and moves v by -e_i. The coefficients come back as
 * double-doubles, out[4k .. 4k+3] = (re.hi, re.lo, im.hi, im.lo) of f_k,
 * computed in arb to >= 110 certified bits. This is the z-independent start of
 * sf_machine_meijerg.c's log-case residue table. False without FLINT, or when
 * the accuracy is not reached (the caller then has no table and declines). */
bool flint_mg_laurent(size_t nf, const double* x, const int* s, const int* e,
                      size_t T, long* v, double* out);

/* Dirichlet L-function L(s, chi) for a character given as a PRIMITIVE
 * character chi* mod q (conductor q) plus Euler factors: the value is
 * L(s, chi*) * prod_i (1 - chi*(eul_p[i]) eul_p[i]^-s). chi* is described by a
 * callback: fn(ctx, n, &num) sets chi*(n) = exp(2 Pi I num/den) and returns
 * false when gcd(n, q) > 1; chi*(eul_p[i]) = exp(2 Pi I eul_num[i]/den).
 * Precision follows s (floored at 53 bits), with the usual doubling ladder.
 * NULL at a pole or without FLINT. */
typedef bool (*flint_chi_exp_fn)(const void* ctx, uint64_t n, uint64_t* num);
Expr* flint_num_dirichlet_l(const Expr* s, uint64_t q, uint64_t den,
                            flint_chi_exp_fn fn, const void* ctx,
                            int neul, const uint64_t* eul_p, const uint64_t* eul_num);

/* Rigorous real enclosure [*out_lo, *out_hi] of L(s, chi) for s in [lo, hi]
 * (a REAL character, so the value is real). Monotone pieces are certified by
 * the sign of L'(s) on the ball and bounded by their endpoint values; the rest
 * is bisected and bounded by value balls. Outward rounded. False without FLINT
 * or when the range meets a pole. */
bool flint_dirichlet_l_interval(double lo, double hi, uint64_t q, uint64_t den,
                                flint_chi_exp_fn fn, const void* ctx,
                                int neul, const uint64_t* eul_p, const uint64_t* eul_num,
                                double* out_lo, double* out_hi);

/* Certified signs of the real and imaginary parts of an EXACT numeric
 * constant, by rigorous acb ball evaluation (precision ladder 64 -> 256 ->
 * 1024 bits). This is the sign oracle behind Abs / Sign / Re / Im / ReIm /
 * Arg of closed-form constants (Abs[Pi - 4] -> 4 - Pi).
 *
 * Supported language: Integer / BigInt / Rational / Complex of those; the
 * constants Pi, E, EulerGamma, Catalan, GoldenRatio, Degree, Khinchin,
 * Glaisher; Plus, Times, Power, Sqrt, Exp, Log (1 and 2 args), the six trig
 * and six hyperbolic functions, ArcSin/ArcCos/ArcTan/ArcSinh/ArcCosh/ArcTanh,
 * Gamma, Erf, Erfc, Abs, Re, Im, Conjugate. Multi-valued functions are
 * evaluated only where the input ball provably avoids the branch cut (or lies
 * exactly on the negative real axis for Log/Power, where the principal value
 * is unambiguous), so the ball always encloses the value Mathematica means.
 *
 * Returns false when `e` lies outside that language (a free symbol, an
 * inexact number, an unsupported head) or does not evaluate to a finite ball.
 * Otherwise sets *re_sgn and *im_sgn each to -1 / 0 / +1 when certified, or 2
 * when the ball still contains zero at the top precision. 0 is reported only
 * for a ball that is EXACTLY zero (exact cancellation, e.g. the imaginary part
 * of a real expression); an expression that is zero only symbolically, e.g.
 * (1 + Sqrt[2])^2 - 3 - 2 Sqrt[2], reports 2 (undecided) and callers decline.
 * Read-only; false without FLINT. */
bool flint_cert_parts_sign(const Expr* e, int* re_sgn, int* im_sgn);
/* The certified sign of an exact real numeric constant: -1, 0 or +1, proved
 * (the ball evaluator above; a ball still containing zero at its top
 * precision is decided exactly by the minimal polynomial when e is a constant
 * algebraic number, so an unsimplified radical zero such as
 * (1 + Sqrt[2])^2 - 3 - 2 Sqrt[2] reports 0).  2 when undecided or non-real;
 * -2 when e is outside the ball evaluator's language (or FLINT is off), where
 * a caller may fall back to a heuristic of its own.  A quadrant or a branch
 * side read off a machine value of such a constant is a coin toss
 * (TRAGER_ADVERSARIAL_R3 D01/D02). */
int flint_cert_real_sign(const Expr* e);
/* Drop flint_cert_eval_real's variable binding.  It never calls the evaluator,
 * so no TimeConstrained body starts inside it: a timeout that jumps out of it
 * leaves a binding nothing owns, which tc_run_guarded clears. */
void flint_cert_binding_clear(void);

/* Registers the FLINT` context numeric builtins (Zeta / HurwitzZeta /
 * PolyGamma / StieltjesGamma). Called from core_init(). No-op without FLINT. */
void flint_num_bridge_init(void);

#ifdef __cplusplus
}
#endif

#endif /* FLINT_NUM_BRIDGE_H */
