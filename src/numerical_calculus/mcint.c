/*
 * mcint.c — Monte-Carlo / quasi-Monte-Carlo box cubature.  See mcint.h.
 */

#include "mcint.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* SplitMix64 — a small, fast, deterministic PRNG (fixed seeds for reproducible
 * Monte-Carlo results). */
static uint64_t sm_next(uint64_t* s) {
    uint64_t z = (*s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}
static double sm_unit(uint64_t* s) {
    return (double)(sm_next(s) >> 11) * (1.0 / 9007199254740992.0);  /* [0,1) */
}

/* Radical-inverse (van der Corput) in the given base — the Halton coordinate. */
static double halton(long i, int base) {
    double f = 1.0, r = 0.0;
    while (i > 0) { f /= base; r += f * (double)(i % base); i /= base; }
    return r;
}

static const int MC_PRIMES[24] = {
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
    41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89
};

bool mc_integrate_machine(McSampleMachine f, void* ctx,
                          const double* a, const double* b, size_t d,
                          bool quasi, double abstol, double reltol,
                          long max_points, double _Complex* result,
                          double* abserr) {
    *result = 0.0; *abserr = INFINITY;
    if (d == 0 || d > MC_MAX_DIM || (quasi && d > 24)) return false;
    double vol = 1.0;
    for (size_t j = 0; j < d; j++) vol *= (b[j] - a[j]);
    if (max_points <= 0) max_points = 2000000;
    if (reltol <= 0.0) reltol = 1e-2;

    uint64_t rng = UINT64_C(0x123456789ABCDEF);
    long halton_i = 1;
    double x[MC_MAX_DIM];

    double _Complex sum = 0.0;
    double sum2 = 0.0;        /* sum of |f|^2, for the variance estimate */
    long n = 0, tried = 0;
    const long batch = 2048;
    double _Complex est = 0.0;
    double err = INFINITY;
    bool converged = false;

    /* `tried` bounds the loop: a stream whose samples all fail ends too (it
     * used to spin forever) */
    while (n < max_points && tried < max_points) {
        for (long k = 0; k < batch; k++) {
            for (size_t j = 0; j < d; j++) {
                double u = quasi ? halton(halton_i, MC_PRIMES[j]) : sm_unit(&rng);
                x[j] = a[j] + u * (b[j] - a[j]);
            }
            halton_i++;
            tried++;
            double _Complex fv;
            if (!f(ctx, x, d, &fv)) continue;
            if (!isfinite(creal(fv)) || !isfinite(cimag(fv))) continue;
            sum += fv;
            sum2 += creal(fv) * creal(fv) + cimag(fv) * cimag(fv);
            n++;
        }
        if (n < 2) continue;
        double _Complex mean = sum / (double)n;
        est = vol * mean;
        /* standard error of the mean, scaled by the volume */
        double var = sum2 / (double)n - (creal(mean) * creal(mean) + cimag(mean) * cimag(mean));
        if (var < 0.0) var = 0.0;
        err = vol * sqrt(var / (double)n);
        if (err <= fmax(abstol, reltol * cabs(est))) { converged = true; break; }
    }

    *result = est;
    *abserr = err;
    return converged;
}

/* ------------------------------------------------------------------ *
 *  Sobol' points                                                      *
 * ------------------------------------------------------------------ */

/* Joe & Kuo's direction numbers (new-joe-kuo-6.21201, the table the usual
 * generators ship) for the first MC_MAX_DIM dimensions: the primitive
 * polynomial of each dimension with its leading and trailing bits, and its
 * initial direction integers m_1 .. m_s. */
static const uint16_t SOBOL_POLY[MC_MAX_DIM] = {
    1, 3, 7, 11, 13, 19, 25, 37, 41, 47, 55, 59, 61, 67, 91, 97, 103, 109, 115,
    131, 137, 143, 145, 157, 167, 171, 185, 191, 193, 203, 211, 213, 229, 239,
    241, 247, 253, 285, 299, 301, 333, 351, 355, 357, 361, 369, 391, 397, 425,
    451, 463, 487, 501, 529, 539, 545, 557, 563, 601, 607, 617, 623, 631, 637
};
static const uint16_t SOBOL_VINIT[MC_MAX_DIM][9] = {
    {1, 0, 0, 0, 0, 0, 0, 0, 0},
    {1, 0, 0, 0, 0, 0, 0, 0, 0},
    {1, 3, 0, 0, 0, 0, 0, 0, 0},
    {1, 3, 1, 0, 0, 0, 0, 0, 0},
    {1, 1, 1, 0, 0, 0, 0, 0, 0},
    {1, 1, 3, 3, 0, 0, 0, 0, 0},
    {1, 3, 5, 13, 0, 0, 0, 0, 0},
    {1, 1, 5, 5, 17, 0, 0, 0, 0},
    {1, 1, 5, 5, 5, 0, 0, 0, 0},
    {1, 1, 7, 11, 19, 0, 0, 0, 0},
    {1, 1, 5, 1, 1, 0, 0, 0, 0},
    {1, 1, 1, 3, 11, 0, 0, 0, 0},
    {1, 3, 5, 5, 31, 0, 0, 0, 0},
    {1, 3, 3, 9, 7, 49, 0, 0, 0},
    {1, 1, 1, 15, 21, 21, 0, 0, 0},
    {1, 3, 1, 13, 27, 49, 0, 0, 0},
    {1, 1, 1, 15, 7, 5, 0, 0, 0},
    {1, 3, 1, 15, 13, 25, 0, 0, 0},
    {1, 1, 5, 5, 19, 61, 0, 0, 0},
    {1, 3, 7, 11, 23, 15, 103, 0, 0},
    {1, 3, 7, 13, 13, 15, 69, 0, 0},
    {1, 1, 3, 13, 7, 35, 63, 0, 0},
    {1, 3, 5, 9, 1, 25, 53, 0, 0},
    {1, 3, 1, 13, 9, 35, 107, 0, 0},
    {1, 3, 1, 5, 27, 61, 31, 0, 0},
    {1, 1, 5, 11, 19, 41, 61, 0, 0},
    {1, 3, 5, 3, 3, 13, 69, 0, 0},
    {1, 1, 7, 13, 1, 19, 1, 0, 0},
    {1, 3, 7, 5, 13, 19, 59, 0, 0},
    {1, 1, 3, 9, 25, 29, 41, 0, 0},
    {1, 3, 5, 13, 23, 1, 55, 0, 0},
    {1, 3, 7, 3, 13, 59, 17, 0, 0},
    {1, 3, 1, 3, 5, 53, 69, 0, 0},
    {1, 1, 5, 5, 23, 33, 13, 0, 0},
    {1, 1, 7, 7, 1, 61, 123, 0, 0},
    {1, 1, 7, 9, 13, 61, 49, 0, 0},
    {1, 3, 3, 5, 3, 55, 33, 0, 0},
    {1, 3, 1, 15, 31, 13, 49, 245, 0},
    {1, 3, 5, 15, 31, 59, 63, 97, 0},
    {1, 3, 1, 11, 11, 11, 77, 249, 0},
    {1, 3, 1, 11, 27, 43, 71, 9, 0},
    {1, 1, 7, 15, 21, 11, 81, 45, 0},
    {1, 3, 7, 3, 25, 31, 65, 79, 0},
    {1, 3, 1, 1, 19, 11, 3, 205, 0},
    {1, 1, 5, 9, 19, 21, 29, 157, 0},
    {1, 3, 7, 11, 1, 33, 89, 185, 0},
    {1, 3, 3, 3, 15, 9, 79, 71, 0},
    {1, 3, 7, 11, 15, 39, 119, 27, 0},
    {1, 1, 3, 1, 11, 31, 97, 225, 0},
    {1, 1, 1, 3, 23, 43, 57, 177, 0},
    {1, 3, 7, 7, 17, 17, 37, 71, 0},
    {1, 3, 1, 5, 27, 63, 123, 213, 0},
    {1, 1, 3, 5, 11, 43, 53, 133, 0},
    {1, 3, 5, 5, 29, 17, 47, 173, 479},
    {1, 3, 3, 11, 3, 1, 109, 9, 69},
    {1, 1, 1, 5, 17, 39, 23, 5, 343},
    {1, 3, 1, 5, 25, 15, 31, 103, 499},
    {1, 1, 1, 11, 11, 17, 63, 105, 183},
    {1, 1, 5, 11, 9, 29, 97, 231, 363},
    {1, 1, 5, 15, 19, 45, 41, 7, 383},
    {1, 3, 7, 7, 31, 19, 83, 137, 221},
    {1, 1, 1, 3, 23, 15, 111, 223, 83},
    {1, 1, 5, 13, 31, 15, 55, 25, 161},
    {1, 1, 3, 13, 25, 47, 39, 87, 257},
};

#define SOBOL_BITS 32

typedef struct {
    size_t   d;
    uint32_t v[MC_MAX_DIM][SOBOL_BITS];   /* direction numbers, left-aligned  */
    uint32_t x[MC_MAX_DIM];               /* the current point (Gray-code order) */
    long     n;                           /* points generated so far          */
} Sobol;

/* Bratley & Fox's recurrence for the direction numbers. */
static void sobol_init(Sobol* s, size_t d) {
    s->d = d;
    s->n = 0;
    for (int k = 0; k < SOBOL_BITS; k++) s->v[0][k] = (uint32_t)1 << (SOBOL_BITS - 1 - k);
    for (size_t j = 1; j < d; j++) {
        unsigned p = SOBOL_POLY[j];
        int m = 0;
        while ((p >> (m + 1)) != 0) m++;            /* degree of the polynomial */
        uint64_t vv[SOBOL_BITS];
        for (int k = 0; k < m && k < SOBOL_BITS; k++) vv[k] = SOBOL_VINIT[j][k];
        for (int k = m; k < SOBOL_BITS; k++) {
            uint64_t nv = vv[k - m];
            uint64_t pow2 = 1;
            for (int q = 0; q < m; q++) {
                pow2 <<= 1;
                if ((p >> (m - 1 - q)) & 1u) nv ^= pow2 * vv[k - q - 1];
            }
            vv[k] = nv;
        }
        for (int k = 0; k < SOBOL_BITS; k++)
            s->v[j][k] = (uint32_t)(vv[k] << (SOBOL_BITS - 1 - k));
    }
    memset(s->x, 0, sizeof s->x);
}

/* The next point (the first is the origin), as integers in [0, 2^32). */
static const uint32_t* sobol_next(Sobol* s) {
    if (s->n > 0) {
        long i = s->n - 1;
        int c = 0;
        while (i & 1) { i >>= 1; c++; }               /* lowest zero bit of n-1 */
        for (size_t j = 0; j < s->d; j++) s->x[j] ^= s->v[j][c];
    }
    s->n++;
    return s->x;
}

bool mc_sobol_points(size_t d, long n, double* out) {
    if (d == 0 || d > MC_MAX_DIM || n < 0) return false;
    Sobol* s = malloc(sizeof *s);
    if (!s) return false;
    sobol_init(s, d);
    for (long i = 0; i < n; i++) {
        const uint32_t* x = sobol_next(s);
        for (size_t j = 0; j < d; j++)
            out[i * (long)d + (long)j] = ldexp((double)x[j], -SOBOL_BITS);
    }
    free(s);
    return true;
}

/* A digitally shifted Sobol' coordinate in (0, 1): the centre of its cell, so
 * no sample lies on a face of the box (where an integrable singularity sits). */
static double sobol_unit(uint32_t x, uint32_t shift) {
    return ((double)(x ^ shift) + 0.5) * (1.0 / 4294967296.0);
}

/* ------------------------------------------------------------------ *
 *  Rank-1 Korobov lattices                                            *
 * ------------------------------------------------------------------ */

/* Korobov generator of an N-point lattice in d dimensions: the a minimising
 * the worst-case error P_2 for periodic integrands of smoothness 2 (the mean
 * over the points of prod_j (1 + 2 pi^2 B_2({k z_j / N})), z_j = a^j mod N).
 * Every a up to N/2 is tried while N <= KOROBOV_FULL, a random sample of
 * KOROBOV_SAMPLE of them above (the best of a few dozen is close to the best,
 * and the search would otherwise cost far more than the rule). */
#define KOROBOV_FULL   4096
#define KOROBOV_SAMPLE 48
static long korobov_generator(long N, size_t d, uint64_t* rng) {
    if (N <= 3 || d == 1) return 1;
    long best = 1; double best_p = INFINITY;
    long ncand = (N <= KOROBOV_FULL) ? N / 2 : KOROBOV_SAMPLE;
    long z[MC_MAX_DIM];
    for (long c = 0; c < ncand; c++) {
        long a = (N <= KOROBOV_FULL) ? c + 1 : 1 + (long)(sm_next(rng) % (uint64_t)(N / 2));
        if (a < 2) continue;
        long g = a, h = N;
        while (h) { long t = g % h; g = h; h = t; }
        if (g != 1) continue;
        z[0] = 1;
        for (size_t j = 1; j < d; j++) z[j] = (long)(((int64_t)z[j - 1] * a) % N);
        double p = 0.0, cut = best_p * (double)N;
        for (long k = 0; k < N && p < cut; k++) {
            double prod = 1.0;
            for (size_t j = 0; j < d; j++) {
                double x = (double)(((int64_t)k * z[j]) % N) / (double)N;
                prod *= 1.0 + 2.0 * M_PI * M_PI * (x * x - x + 1.0 / 6.0);
            }
            p += prod;
        }
        p /= (double)N;
        if (p < best_p) { best_p = p; best = a; }
    }
    return best;
}

/* ------------------------------------------------------------------ *
 *  Randomised QMC                                                     *
 * ------------------------------------------------------------------ */

/* Replica estimates -> their mean and MC_ERR_SIGMAS standard errors of it. */
static void rqmc_combine(const double _Complex* est, int R, double _Complex* mean,
                         double* err) {
    double _Complex m = 0.0;
    for (int r = 0; r < R; r++) m += est[r];
    m /= (double)R;
    double s2 = 0.0;
    for (int r = 0; r < R; r++) {
        double _Complex e = est[r] - m;
        s2 += creal(e) * creal(e) + cimag(e) * cimag(e);
    }
    *mean = m;
    *err = MC_ERR_SIGMAS * sqrt(s2 / ((double)R * (double)(R - 1)));
}

/* Points per replica of the first randomised-QMC pass. */
#define RQMC_FIRST_POINTS 256

McResult mc_rqmc_machine(McSampleMachine f, void* ctx,
                         const double* a, const double* b, size_t d,
                         McRqmcKind kind, int nrep, uint64_t seed,
                         double abstol, double reltol, long max_points) {
    McResult res;
    res.value = 0.0; res.abserr = INFINITY; res.n_eval = 0;
    res.converged = false; res.nonnumeric = false;
    if (d == 0 || d > MC_MAX_DIM) { res.nonnumeric = true; return res; }
    int R = nrep > 1 ? nrep : MC_RQMC_REPLICAS;
    if (max_points <= 0) max_points = 2000000;
    if (abstol < 0.0) abstol = 0.0;
    if (reltol < 0.0) reltol = 0.0;
    double vol = 1.0;
    for (size_t j = 0; j < d; j++) vol *= (b[j] - a[j]);

    uint64_t rng = seed ^ UINT64_C(0x5DEECE66D2F1A3B7);
    uint32_t* dsh = malloc((size_t)R * d * sizeof(uint32_t));
    double* csh = malloc((size_t)R * d * sizeof(double));
    double _Complex* sum = calloc((size_t)R, sizeof(double _Complex));
    double _Complex* est = malloc((size_t)R * sizeof(double _Complex));
    Sobol* sob = (kind == MC_RQMC_SOBOL) ? malloc(sizeof *sob) : NULL;
    if (!dsh || !csh || !sum || !est || (kind == MC_RQMC_SOBOL && !sob)) {
        free(dsh); free(csh); free(sum); free(est); free(sob);
        res.nonnumeric = true;
        return res;
    }
    for (size_t q = 0; q < (size_t)R * d; q++) {
        dsh[q] = (uint32_t)(sm_next(&rng) >> 32);
        csh[q] = sm_unit(&rng);
    }
    if (sob) sobol_init(sob, d);

    double x[MC_MAX_DIM];
    long n = 0;                 /* points per replica summed so far */
    long target = RQMC_FIRST_POINTS;
    long nfail = 0;
    for (;;) {
        if (kind == MC_RQMC_SOBOL) {
            for (; n < target; n++) {
                const uint32_t* p = sobol_next(sob);
                for (int r = 0; r < R; r++) {
                    for (size_t j = 0; j < d; j++)
                        x[j] = a[j] + sobol_unit(p[j], dsh[(size_t)r * d + j]) * (b[j] - a[j]);
                    double _Complex fv;
                    if (!f(ctx, x, d, &fv) || !isfinite(creal(fv)) || !isfinite(cimag(fv))) {
                        nfail++;
                        continue;
                    }
                    sum[r] += fv;
                }
                res.n_eval += R;
            }
        } else {
            /* a lattice is not extensible: each size is a fresh rule */
            long N = target;
            long ag = korobov_generator(N, d, &rng);
            long z[MC_MAX_DIM];
            z[0] = 1;
            for (size_t j = 1; j < d; j++) z[j] = (long)(((int64_t)z[j - 1] * ag) % N);
            for (int r = 0; r < R; r++) sum[r] = 0.0;
            for (long k = 0; k < N; k++) {
                for (int r = 0; r < R; r++) {
                    for (size_t j = 0; j < d; j++) {
                        double u = (double)(((int64_t)k * z[j]) % N) / (double)N
                                   + csh[(size_t)r * d + j];
                        u -= floor(u);
                        x[j] = a[j] + u * (b[j] - a[j]);
                    }
                    double _Complex fv;
                    if (!f(ctx, x, d, &fv) || !isfinite(creal(fv)) || !isfinite(cimag(fv))) {
                        nfail++;
                        continue;
                    }
                    sum[r] += fv;
                }
                res.n_eval += R;
            }
            n = N;
        }
        if (nfail * 100 > res.n_eval) { res.nonnumeric = true; break; }
        for (int r = 0; r < R; r++) est[r] = vol * sum[r] / (double)n;
        rqmc_combine(est, R, &res.value, &res.abserr);
        if (res.abserr <= fmax(abstol, reltol * cabs(res.value))) { res.converged = true; break; }
        /* the next doubling must fit the budget (a lattice re-samples all of it) */
        long next = 2 * target;
        long cost = (kind == MC_RQMC_SOBOL) ? (next - n) * R : next * R;
        if (next > (1L << 30) || res.n_eval + cost > max_points) break;
        target = next;
    }
    free(dsh); free(csh); free(sum); free(est); free(sob);
    return res;
}

/* ------------------------------------------------------------------ *
 *  Globally adaptive Monte Carlo                                      *
 * ------------------------------------------------------------------ */

/* One region of the adaptive rule: its box, estimate, standard error (one
 * sigma) and the axis its bisection takes. */
typedef struct {
    double*         lo;
    double*         hi;
    double _Complex est;
    double          err;
    int             axis;
} AmRegion;

typedef struct { AmRegion* v; long n, cap; } AmHeap;

static bool am_push(AmHeap* h, AmRegion r) {
    if (h->n == h->cap) {
        long nc = h->cap ? 2 * h->cap : 64;
        AmRegion* nv = realloc(h->v, (size_t)nc * sizeof *nv);
        if (!nv) return false;
        h->v = nv; h->cap = nc;
    }
    long i = h->n++;
    h->v[i] = r;
    while (i > 0) {
        long p = (i - 1) / 2;
        if (h->v[p].err >= h->v[i].err) break;
        AmRegion t = h->v[p]; h->v[p] = h->v[i]; h->v[i] = t; i = p;
    }
    return true;
}

static AmRegion am_pop(AmHeap* h) {
    AmRegion top = h->v[0];
    h->v[0] = h->v[--h->n];
    long i = 0;
    for (;;) {
        long l = 2 * i + 1, r = l + 1, m = i;
        if (l < h->n && h->v[l].err > h->v[m].err) m = l;
        if (r < h->n && h->v[r].err > h->v[m].err) m = r;
        if (m == i) break;
        AmRegion t = h->v[m]; h->v[m] = h->v[i]; h->v[i] = t; i = m;
    }
    return top;
}

/* Samples per region of the adaptive rule, and the replicas of its QMC
 * variant (the samples are split evenly among them). */
#define AM_REGION_POINTS 512
#define AM_QMC_REPLICAS  8

/* Sample region r: AM_REGION_POINTS pseudo-random points (or AM_QMC_REPLICAS
 * digitally shifted Sobol' replicas of the same total), giving its estimate,
 * its one-sigma error, and its split axis: the one whose two halves have the
 * smallest summed standard deviation (the MISER criterion), read off the same
 * samples.  False when more than 1% of the samples failed. */
static bool am_eval(McSampleMachine f, void* ctx, size_t d, bool quasi, uint64_t* rng,
                    Sobol* sob, AmRegion* r, long* n_eval) {
    double x[MC_MAX_DIM];
    /* per axis and half: the sums of Re f and |f|^2, and the count */
    double s1[2 * MC_MAX_DIM], s2[2 * MC_MAX_DIM];
    long cnt[2 * MC_MAX_DIM];
    memset(s1, 0, sizeof s1); memset(s2, 0, sizeof s2); memset(cnt, 0, sizeof cnt);
    double vol = 1.0;
    for (size_t j = 0; j < d; j++) vol *= r->hi[j] - r->lo[j];
    int R = quasi ? AM_QMC_REPLICAS : 1;
    long per = AM_REGION_POINTS / R;
    double _Complex rep[AM_QMC_REPLICAS];
    double _Complex tot = 0.0; double tot2 = 0.0;
    long nok = 0, nfail = 0;
    for (int q = 0; q < R; q++) {
        uint32_t shift[MC_MAX_DIM];
        if (quasi) {
            for (size_t j = 0; j < d; j++) shift[j] = (uint32_t)(sm_next(rng) >> 32);
            sobol_init(sob, d);
        }
        double _Complex rs = 0.0;
        for (long k = 0; k < per; k++) {
            const uint32_t* p = quasi ? sobol_next(sob) : NULL;
            for (size_t j = 0; j < d; j++) {
                double u = quasi ? sobol_unit(p[j], shift[j]) : sm_unit(rng);
                x[j] = r->lo[j] + u * (r->hi[j] - r->lo[j]);
            }
            double _Complex fv;
            (*n_eval)++;
            if (!f(ctx, x, d, &fv) || !isfinite(creal(fv)) || !isfinite(cimag(fv))) {
                nfail++;
                continue;
            }
            double m2 = creal(fv) * creal(fv) + cimag(fv) * cimag(fv);
            rs += fv; tot += fv; tot2 += m2; nok++;
            for (size_t j = 0; j < d; j++) {
                int side = (x[j] >= 0.5 * (r->lo[j] + r->hi[j])) ? 1 : 0;
                s1[2 * j + side] += creal(fv);
                s2[2 * j + side] += m2;
                cnt[2 * j + side]++;
            }
        }
        if (quasi) rep[q] = vol * rs / (double)per;
    }
    if (nok < 2 || nfail * 100 > nok) return false;
    if (quasi) {
        double e;
        rqmc_combine(rep, R, &r->est, &e);
        r->err = e / MC_ERR_SIGMAS;
    } else {
        double _Complex mean = tot / (double)nok;
        double var = tot2 / (double)nok - (creal(mean) * creal(mean) + cimag(mean) * cimag(mean));
        r->est = vol * mean;
        r->err = vol * sqrt(fmax(var, 0.0) / (double)nok);
    }
    r->axis = 0;
    double best = INFINITY;
    for (size_t j = 0; j < d; j++) {
        double sd = 0.0;
        for (int side = 0; side < 2; side++) {
            long c = cnt[2 * j + side];
            if (c < 2) { sd = INFINITY; break; }
            double m = s1[2 * j + side] / (double)c;
            sd += sqrt(fmax(s2[2 * j + side] / (double)c - m * m, 0.0));
        }
        /* a tie (a region where f is flat) goes to the widest axis */
        double key = sd - 1e-12 * (r->hi[j] - r->lo[j]);
        if (key < best) { best = key; r->axis = (int)j; }
    }
    return true;
}

McResult mc_adaptive_machine(McSampleMachine f, void* ctx,
                             const double* a, const double* b, size_t d,
                             bool quasi, uint64_t seed,
                             double abstol, double reltol, long max_points) {
    McResult res;
    res.value = 0.0; res.abserr = INFINITY; res.n_eval = 0;
    res.converged = false; res.nonnumeric = false;
    if (d == 0 || d > MC_MAX_DIM) { res.nonnumeric = true; return res; }
    if (max_points <= 0) max_points = 2000000;
    if (abstol < 0.0) abstol = 0.0;
    if (reltol < 0.0) reltol = 0.0;
    uint64_t rng = seed ^ UINT64_C(0x2545F4914F6CDD1D);
    Sobol* sob = quasi ? malloc(sizeof *sob) : NULL;
    if (quasi && !sob) { res.nonnumeric = true; return res; }

    AmHeap h = { NULL, 0, 0 };
    AmRegion r0;
    r0.lo = malloc(d * sizeof(double));
    r0.hi = malloc(d * sizeof(double));
    if (!r0.lo || !r0.hi) {
        free(r0.lo); free(r0.hi); free(sob);
        res.nonnumeric = true;
        return res;
    }
    memcpy(r0.lo, a, d * sizeof(double));
    memcpy(r0.hi, b, d * sizeof(double));
    if (!am_eval(f, ctx, d, quasi, &rng, sob, &r0, &res.n_eval) || !am_push(&h, r0)) {
        free(r0.lo); free(r0.hi); free(sob);
        res.nonnumeric = true;
        return res;
    }
    double _Complex total = r0.est;
    double var = r0.err * r0.err;      /* the sum of the regions' variances */
    for (;;) {
        double err = MC_ERR_SIGMAS * sqrt(fmax(var, 0.0));
        if (err <= fmax(abstol, reltol * cabs(total))) break;
        if (res.n_eval + 2 * AM_REGION_POINTS > max_points) break;
        AmRegion w = am_pop(&h);
        AmRegion c[2];
        c[0].lo = c[0].hi = c[1].lo = c[1].hi = NULL;
        bool ok = true;
        for (int s = 0; s < 2 && ok; s++) {
            c[s].lo = malloc(d * sizeof(double));
            c[s].hi = malloc(d * sizeof(double));
            if (!c[s].lo || !c[s].hi) { ok = false; break; }
            memcpy(c[s].lo, w.lo, d * sizeof(double));
            memcpy(c[s].hi, w.hi, d * sizeof(double));
            double mid = 0.5 * (w.lo[w.axis] + w.hi[w.axis]);
            if (s == 0) c[s].hi[w.axis] = mid; else c[s].lo[w.axis] = mid;
            ok = am_eval(f, ctx, d, quasi, &rng, sob, &c[s], &res.n_eval);
        }
        if (!ok) {
            /* keep the unsplit region; the result is what the others give */
            for (int s = 0; s < 2; s++) { free(c[s].lo); free(c[s].hi); }
            am_push(&h, w);
            break;
        }
        total += c[0].est + c[1].est - w.est;
        var += c[0].err * c[0].err + c[1].err * c[1].err - w.err * w.err;
        free(w.lo); free(w.hi);
        if (!am_push(&h, c[0])) { free(c[0].lo); free(c[0].hi); free(c[1].lo); free(c[1].hi); break; }
        if (!am_push(&h, c[1])) { free(c[1].lo); free(c[1].hi); break; }
    }
    /* the totals from the regions themselves (no drift of the running sums) */
    total = 0.0; var = 0.0;
    for (long i = 0; i < h.n; i++) {
        total += h.v[i].est;
        var += h.v[i].err * h.v[i].err;
        free(h.v[i].lo); free(h.v[i].hi);
    }
    free(h.v);
    free(sob);
    res.value = total;
    res.abserr = MC_ERR_SIGMAS * sqrt(var);
    res.converged = res.abserr <= fmax(abstol, reltol * cabs(total));
    return res;
}
