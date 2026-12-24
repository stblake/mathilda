/* sig_design.c — machine filter-design primitives (see sig_design.h). */
#include "sig_design.h"

#include <math.h>
#include <stdlib.h>

#include "special_functions/sf_machine_bessel.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double sig_sinc(double x) {
    if (x == 0.0) return 1.0;
    double y = M_PI * x;
    return sin(y) / y;
}

double sig_i0(double x) {
    double v;
    if (sf_bessel_i_r(0.0, fabs(x), &v)) return v;
    /* Series fallback (converges for every x; only reached if the shared
     * kernel declined). */
    double t = 0.25 * x * x, term = 1.0, s = 1.0;
    for (int k = 1; k < 500; k++) {
        term *= t / ((double)k * (double)k);
        s += term;
        if (term < 1e-17 * s) break;
    }
    return s;
}

void sig_kaiser(int64_t n, double beta, bool symmetric, double* w) {
    if (n <= 0) return;
    if (n == 1) { w[0] = 1.0; return; }
    /* scipy: a periodic window is the symmetric one of n+1 points, truncated. */
    int64_t M = symmetric ? n : n + 1;
    double alpha = 0.5 * (double)(M - 1), den = sig_i0(beta);
    for (int64_t k = 0; k < n; k++) {
        double r = ((double)k - alpha) / alpha;
        double a = 1.0 - r * r;
        w[k] = sig_i0(beta * sqrt(a > 0.0 ? a : 0.0)) / den;
    }
}

void sig_firwin_core(int64_t n, const double* bands, int nbands, const double* win,
                     bool scale, double* h) {
    double alpha = 0.5 * (double)(n - 1);
    for (int64_t k = 0; k < n; k++) {
        double m = (double)k - alpha, v = 0.0;
        for (int b = 0; b < nbands; b++) {
            double lo = bands[2*b], hi = bands[2*b+1];
            v += hi * sig_sinc(hi * m);
            v -= lo * sig_sinc(lo * m);
        }
        h[k] = v * win[k];
    }
    if (!scale) return;
    double lo = bands[0], hi = bands[1], f;
    if (lo == 0.0) f = 0.0;
    else if (hi == 1.0) f = 1.0;
    else f = 0.5 * (lo + hi);
    double s = 0.0;
    for (int64_t k = 0; k < n; k++) s += h[k] * cos(M_PI * ((double)k - alpha) * f);
    for (int64_t k = 0; k < n; k++) h[k] /= s;
}
