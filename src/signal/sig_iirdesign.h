/* sig_iirdesign.h — IIR filter design on machine numbers: the classical
 * analog prototypes, their frequency transformations, order selection,
 * the bilinear transform, and second-order sections.
 *
 * Every routine follows scipy.signal's algorithm (buttap, cheb1ap, cheb2ap,
 * ellipap, besselap(norm='mag'), lp2lp_zpk ... lp2bs_zpk, buttord ...
 * ellipord, bilinear_zpk, zpk2sos, sosfilt, sosfilt_zi), so a design matches
 * scipy's to rounding. Zeros and poles are interleaved complex (re, im).
 */
#ifndef MATHILDA_SIG_IIRDESIGN_H
#define MATHILDA_SIG_IIRDESIGN_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

typedef struct {
    int64_t nz, np;   /* numbers of zeros and poles */
    double* z;        /* 2 nz doubles */
    double* p;        /* 2 np doubles */
    double  k;        /* real gain */
} SigZPK;

void sig_zpk_free(SigZPK* f);

/* The analog lowpass prototypes (cutoff 1 rad/s in each family's sense:
 * Butterworth -3 dB, Chebyshev I / elliptic passband edge, Chebyshev II
 * stopband edge, Bessel -3 dB). rp, rs in dB. False on a bad argument. */
bool sig_buttap(int n, SigZPK* f);
bool sig_cheb1ap(int n, double rp, SigZPK* f);
bool sig_cheb2ap(int n, double rs, SigZPK* f);
bool sig_ellipap(int n, double rp, double rs, SigZPK* f);
bool sig_besselap(int n, SigZPK* f);

/* The integer coefficients of the reverse Bessel polynomial theta_n, c[k] of
 * s^k (k = 0 .. n), and the factor w that scales it to a -3 dB frequency of 1:
 * the 'mag' prototype is c[0] / theta_n(w s). False for n < 1 or n > 25. */
bool sig_bessel_poly(int n, double* c, double* w);

/* Frequency transformations of an analog prototype (in place). */
bool sig_lp2lp(SigZPK* f, double wo);
bool sig_lp2hp(SigZPK* f, double wo);
bool sig_lp2bp(SigZPK* f, double wo, double bw);
bool sig_lp2bs(SigZPK* f, double wo, double bw);

/* The bilinear transform s = 2 fs (z - 1)/(z + 1) (in place). */
bool sig_bilinear_zpk(SigZPK* f, double fs);

/* Jacobi elliptic functions and the complete elliptic integral (parameter m). */
double sig_ellipk(double m);
void   sig_ellipj(double u, double m, double* sn, double* cn, double* dn);

/* Second-order sections: n_sections x 6 rows {b0, b1, b2, 1, a1, a2}, as
 * scipy zpk2sos(pairing='nearest') for a digital filter. *sos is malloc'd. */
bool sig_zpk2sos(const SigZPK* f, double** sos, int64_t* nsec);

/* Run the cascade over n samples (stride in doubles) in place; zi holds
 * 2 nsec state values (read and left as the final state). scipy sosfilt's
 * order of operations. */
void sig_sosfilt(const double* sos, int64_t nsec, double* x, int64_t n, ptrdiff_t stride, double* zi);

/* The steady state of a unit step (scipy sosfilt_zi): 2 nsec values.
 * False when a section has a pole at z = 1. */
bool sig_sosfilt_zi(const double* sos, int64_t nsec, double* zi);

#endif /* MATHILDA_SIG_IIRDESIGN_H */
