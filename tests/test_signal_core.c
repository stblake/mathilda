/* Signal-processing substrate (src/signal/ Phase 0): the FFT service, the
 * polynomial kernels, buffer ingest/emit, and the A_NDFNV Compile[] opcode.
 *
 * The FFT checks compare against a direct O(n^2) DFT evaluated in long double,
 * for every length 1..64 plus a few large and awkward ones (primes, 2*prime,
 * powers of two), through both the FFTW path (when built with it) and the
 * portable radix-2/Bluestein fallback that no-FFTW builds use. */
#include "test_signal_util.h"
#include "signal/sig_buf.h"
#include "signal/sig_fft.h"
#include "signal/sig_poly.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Reference DFT in long double: X_k = sum_j x_j e^{sign 2 pi i jk/n}. */
static void ref_dft(const double* x, int64_t n, int sign, double* out) {
    for (int64_t k = 0; k < n; k++) {
        long double ar = 0, ai = 0;
        for (int64_t j = 0; j < n; j++) {
            long double ang = (long double)sign * 2.0L * (long double)M_PI
                            * (long double)((j * k) % n) / (long double)n;
            long double c = cosl(ang), s = sinl(ang);
            ar += x[2*j] * c - x[2*j+1] * s;
            ai += x[2*j] * s + x[2*j+1] * c;
        }
        out[2*k] = (double)ar; out[2*k+1] = (double)ai;
    }
}

static double max_err(const double* a, const double* b, int64_t n) {
    double m = 0.0, scale = 1e-300;
    for (int64_t k = 0; k < 2 * n; k++) {
        double d = fabs(a[k] - b[k]);
        if (d > m) m = d;
        if (fabs(b[k]) > scale) scale = fabs(b[k]);
    }
    return m / scale;
}

static void fill(double* x, int64_t n, unsigned seed) {
    unsigned s = seed * 2654435761u + 1u;
    for (int64_t k = 0; k < 2 * n; k++) {
        s = s * 1103515245u + 12345u;
        x[k] = ((double)(s >> 8) / 16777216.0) - 0.5;
    }
}

static void test_fft_c2c(void) {
    int64_t lens[80]; int nl = 0;
    for (int64_t n = 1; n <= 64; n++) lens[nl++] = n;
    lens[nl++] = 97; lens[nl++] = 128; lens[nl++] = 194; lens[nl++] = 210;
    lens[nl++] = 256; lens[nl++] = 997; lens[nl++] = 1000; lens[nl++] = 1024;
    for (int i = 0; i < nl; i++) {
        int64_t n = lens[i];
        double* x = malloc((size_t)n * 2 * sizeof(double));
        double* r = malloc((size_t)n * 2 * sizeof(double));
        double* y = malloc((size_t)n * 2 * sizeof(double));
        fill(x, n, (unsigned)n);
        for (int sign = -1; sign <= 1; sign += 2) {
            ref_dft(x, n, sign, r);
            memcpy(y, x, (size_t)n * 2 * sizeof(double));
            sig_fft_c2c(y, n, sign);
            double e1 = max_err(y, r, n);
            ASSERT_MSG(e1 < 1e-13, "sig_fft_c2c n=%lld sign=%d rel err %g", (long long)n, sign, e1);
            memcpy(y, x, (size_t)n * 2 * sizeof(double));
            sig_fft_fallback_c2c(y, n, sign);
            double e2 = max_err(y, r, n);
            ASSERT_MSG(e2 < 1e-13, "fallback n=%lld sign=%d rel err %g", (long long)n, sign, e2);
        }
        free(x); free(r); free(y);
    }
}

static void test_fft_real(void) {
    int64_t lens[] = { 1, 2, 3, 4, 5, 7, 8, 16, 17, 30, 64, 100, 101, 1024, 1025 };
    for (size_t i = 0; i < sizeof lens / sizeof lens[0]; i++) {
        int64_t n = lens[i], nb = n / 2 + 1;
        double* xr = malloc((size_t)n * sizeof(double));
        double* xc = malloc((size_t)n * 2 * sizeof(double));
        double* rf = malloc((size_t)n * 2 * sizeof(double));
        double* bins = sig_fft_alloc((size_t)nb * 2);
        double* back = sig_fft_alloc((size_t)n);
        fill(xc, n, 7u + (unsigned)n);
        for (int64_t k = 0; k < n; k++) { xr[k] = xc[2*k]; xc[2*k+1] = 0.0; }
        ref_dft(xc, n, -1, rf);
        sig_fft_r2c(xr, bins, n);
        ASSERT_MSG(max_err(bins, rf, nb) < 1e-13, "r2c n=%lld", (long long)n);
        sig_fft_c2r(bins, back, n);
        double m = 0.0;
        for (int64_t k = 0; k < n; k++) {
            double d = fabs(back[k] / (double)n - xr[k]);
            if (d > m) m = d;
        }
        ASSERT_MSG(m < 1e-14, "c2r round trip n=%lld err %g", (long long)n, m);
        /* batched r2c: 3 consecutive segments */
        double* x3 = malloc((size_t)(3 * n) * sizeof(double));
        double* b3 = sig_fft_alloc((size_t)(3 * nb) * 2);
        for (int j = 0; j < 3; j++)
            for (int64_t k = 0; k < n; k++) x3[j * n + k] = xr[k] * (double)(j + 1);
        sig_fft_r2c_many(x3, n, 3, n, b3, nb);
        for (int j = 0; j < 3; j++)
            for (int64_t k = 0; k < nb; k++) {
                double er = fabs(b3[2*(j*nb + k)] - (double)(j + 1) * bins[2*k]);
                double ei = fabs(b3[2*(j*nb + k)+1] - (double)(j + 1) * bins[2*k+1]);
                ASSERT_MSG(er < 1e-12 && ei < 1e-12, "r2c_many n=%lld seg %d bin %lld",
                           (long long)n, j, (long long)k);
            }
        free(x3); sig_fft_free(b3);
        free(xr); free(xc); free(rf); sig_fft_free(bins); sig_fft_free(back);
    }
    ASSERT(sig_fft_good_size(1) == 1);
    ASSERT(sig_fft_good_size(11) == 12);
    ASSERT(sig_fft_good_size(97) == 98);
    ASSERT(sig_fft_good_size(1025) == 1029);
}

/* Roots of polynomials with known roots, and the round trip through
 * sig_poly_from_roots. */
static void test_poly(void) {
    /* (z-1)(z-2)(z-3) = z^3 - 6z^2 + 11z - 6 */
    double c1[] = { 1, -6, 11, -6 };
    double r[64];
    int64_t n = sig_poly_roots(c1, 3, r);
    ASSERT(n == 3);
    double want[] = { 1, 2, 3 };
    for (int i = 0; i < 3; i++) {
        bool found = false;
        for (int j = 0; j < 3; j++)
            if (fabs(r[2*j] - want[i]) < 1e-12 && r[2*j+1] == 0.0) found = true;
        ASSERT_MSG(found, "root %g of z^3-6z^2+11z-6 missing", want[i]);
    }
    /* z^4 + 1: two conjugate pairs, exactly conjugate-closed */
    double c2[] = { 1, 0, 0, 0, 1 };
    n = sig_poly_roots(c2, 4, r);
    ASSERT(n == 4);
    for (int j = 0; j < 4; j += 2) {
        ASSERT(r[2*j] == r[2*(j+1)] && r[2*j+1] == -r[2*(j+1)+1]);
        ASSERT(fabs(fabs(r[2*j]) - sqrt(0.5)) < 1e-14);
    }
    double back[5];
    ASSERT(sig_poly_from_roots(r, 4, back));
    for (int k = 0; k < 5; k++) ASSERT(fabs(back[k] - c2[k]) < 1e-14);
    /* leading zeros drop the degree; trailing zeros are exact roots at 0 */
    double c3[] = { 0, 0, 1, -1, 0, 0 };      /* z^3 - z^2 = z^2 (z - 1) */
    n = sig_poly_roots(c3, 5, r);
    ASSERT(n == 3);
    int zeros = 0, ones = 0;
    for (int j = 0; j < 3; j++) {
        if (r[2*j] == 0.0 && r[2*j+1] == 0.0) zeros++;
        if (fabs(r[2*j] - 1.0) < 1e-15 && r[2*j+1] == 0.0) ones++;
    }
    ASSERT(zeros == 2 && ones == 1);
    /* a degree-20 Butterworth-like polynomial: roots on the unit circle */
    double c4[21] = { 0 };
    c4[0] = 1; c4[20] = 1;
    n = sig_poly_roots(c4, 20, r);
    ASSERT(n == 20);
    for (int j = 0; j < 20; j++) ASSERT(fabs(hypot(r[2*j], r[2*j+1]) - 1.0) < 1e-13);
    /* not conjugate-closed -> no real expansion */
    double rc[] = { 0.0, 1.0 };
    ASSERT(!sig_poly_from_roots(rc, 1, back));
    /* evaluation */
    double vr, vi;
    sig_poly_eval(c1, 3, 0.0, 1.0, &vr, &vi);      /* i^3 - 6 i^2 + 11 i - 6 = 0 + 10 i */
    ASSERT(fabs(vr - 0.0) < 1e-15 && fabs(vi - 10.0) < 1e-15);
    /* product */
    double pa[] = { 1, 2 }, pb[] = { 1, -2, 3 }, pc[4];
    sig_poly_mul(pa, 2, pb, 3, pc);
    ASSERT(pc[0] == 1 && pc[1] == 0 && pc[2] == -1 && pc[3] == 6);
    /* the zero polynomial has no roots */
    double cz[] = { 0, 0, 0 };
    ASSERT(sig_poly_roots(cz, 2, r) == -1);
}

static void test_buf(void) {
    SigBuf b;
    Expr* e = sig_test_eval("{1, 1/2, 0.25, Pi}");
    ASSERT(sig_buf_ingest(e, SIG_RANK1, &b));
    ASSERT(b.n == 4 && b.nch == 1 && !b.cplx && b.owned);
    ASSERT(b.data[0] == 1.0 && b.data[1] == 0.5 && b.data[2] == 0.25 && b.data[3] == M_PI);
    sig_buf_free(&b);
    expr_free(e);

    e = sig_test_eval("{1, I, 2.}");
    ASSERT(!sig_buf_ingest(e, SIG_RANK1, &b));             /* complex refused */
    ASSERT(sig_buf_ingest(e, SIG_RANK1 | SIG_COMPLEX, &b));
    ASSERT(b.cplx && b.data[2] == 0.0 && b.data[3] == 1.0);
    sig_buf_free(&b);
    expr_free(e);

    e = sig_test_eval("{1., x, 2.}");
    ASSERT(!sig_buf_ingest(e, SIG_RANK1, &b));             /* symbolic: unevaluated */
    expr_free(e);

    e = sig_test_eval("{{1, 2}, {3, 4}, {5, 6}}");
    ASSERT(!sig_buf_ingest(e, SIG_RANK1, &b));
    ASSERT(sig_buf_ingest(e, SIG_RANK1 | SIG_RANK2, &b));
    ASSERT(b.rank == 2 && b.n == 3 && b.nch == 2 && b.data[3] == 4.0);
    sig_buf_free(&b);
    expr_free(e);

    e = sig_test_eval("{{1, 2}, {3}}");
    ASSERT(!sig_buf_ingest(e, SIG_RANK1 | SIG_RANK2, &b));  /* ragged */
    expr_free(e);

    /* a float64 NDArray is borrowed, not copied */
    e = sig_test_eval("NDArray[{1., 2., 3.}]");
    ASSERT(sig_buf_ingest(e, SIG_RANK1, &b));
    ASSERT(!b.owned && b.like == e && b.data == (double*)e->data.ndarray.data);
    sig_buf_free(&b);
    expr_free(e);

    /* an int64 NDArray is widened */
    e = sig_test_eval("NDArray[{1, 2, 3}, DataType -> \"int64\"]");
    ASSERT(sig_buf_ingest(e, SIG_RANK1, &b));
    ASSERT(b.owned && b.data[2] == 3.0);
    sig_buf_free(&b);
    expr_free(e);

    /* emit: a short result is a plain List of Reals, a long one packed */
    double* d = malloc(2 * sizeof(double));
    d[0] = 1.5; d[1] = 2.5;
    Expr* out = sig_emit_vec(NULL, 2, d, false);
    char* s = expr_to_string(out);
    ASSERT_STR_EQ(s, "{1.5, 2.5}");
    free(s); expr_free(out);
    /* a complex result stays complex even when the imaginary parts are zero */
    d = calloc(4, sizeof(double));
    d[0] = 1.0; d[2] = 2.0;
    out = sig_emit_vec(NULL, 2, d, true);
    double re, im;
    ASSERT(sig_elem(out, 1, &re, &im) && re == 2.0 && im == 0.0);
    ASSERT(out->type == EXPR_NDARRAY ? ndt_is_complex(out->data.ndarray.dtype)
                                     : out->data.function.args[1]->type == EXPR_FUNCTION);
    expr_free(out);
}

/* A_NDFNV: ListConvolve / ListCorrelate with an overhang and a padding compile,
 * run on the compiled path, and agree bit for bit with the interpreter. */
static void test_ndfnv(void) {
    const char* a2[] = { "{1., 2., -1.}", "{1., 2., 3., 4., 5., 6.}" };
    sig_chk_surfaces("ListConvolve[#1, #2, 2] &", a2, 2,
                     "{k, _Real, 1}, {v, _Real, 1}", "ListConvolve[k, v, 2]");
    sig_chk_surfaces("ListConvolve[#1, #2, {1, -1}, 0.] &", a2, 2,
                     "{k, _Real, 1}, {v, _Real, 1}", "ListConvolve[k, v, {1, -1}, 0.]");
    sig_chk_surfaces("ListCorrelate[#1, #2, 1] &", a2, 2,
                     "{k, _Real, 1}, {v, _Real, 1}", "ListCorrelate[k, v, 1]");
    sig_chk_surfaces("ListCorrelate[#1, #2, {-1, 1}, {}] &", a2, 2,
                     "{k, _Real, 1}, {v, _Real, 1}", "ListCorrelate[k, v, {-1, 1}, {}]");
    /* a scalar register overhang inside a larger body (the cliff case) */
    uint64_t before = compiled_function_fallback_count();
    sig_assert_true("Compile[{{k, _Real, 1}, {v, _Real, 1}, {n, _Integer}}, "
                    "Total[ListCorrelate[k, v + 1., n]]][{1., 2.}, {1., 2., 3., 4.}, 1] === "
                    "Total[ListCorrelate[{1., 2.}, {1., 2., 3., 4.} + 1., 1]]");
    ASSERT(compiled_function_fallback_count() == before);
    /* an exact int64 pair stays exact */
    sig_assert_true("Compile[{{k, _Integer, 1}, {v, _Integer, 1}}, ListConvolve[k, v, 1]]"
                    "[{1, 2}, {3, 4, 5}] === ListConvolve[{1, 2}, {3, 4, 5}, 1]");
    /* a literal that depends on an argument is not a literal: the shape
     * declines to compile, and the interpreter still answers */
    sig_assert_true("Lookup[CompileDiagnostics[{{k, _Real, 1}, {v, _Real, 1}, {j, _Integer}}, "
                    "ListConvolve[k, v, {j, j}]], \"Compiled\"] === False");
    /* the program and its site literals are freed without a leak */
    int64_t leak = test_eval_live_delta(
        "Compile[{{k, _Real, 1}, {v, _Real, 1}}, ListConvolve[k, v, {1, -1}, 0.]]"
        "[{1., 2.}, {3., 4., 5.}]", 20);
    ASSERT_MSG(leak == 0, "A_NDFNV program leaked %lld bytes", (long long)leak);
}

/* Fourier is unchanged by the fallback re-route (the FFTW build does not use
 * it; this pins the machine path). */
static void test_fourier_unchanged(void) {
    double want[] = { 6.7082039324993694, 0.0, -1.1180339887498947, -1.5388417685876268,
                      -1.1180339887498947, -0.36327126400268039, -1.1180339887498947,
                      0.36327126400268039, -1.1180339887498947, 1.5388417685876268 };
    sig_chk_cvec("Fourier[{1., 2., 3., 4., 5.}]", want, 5, 1e-15);
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_fft_c2c);
    TEST(test_fft_real);
    TEST(test_poly);
    TEST(test_buf);
    TEST(test_ndfnv);
    TEST(test_fourier_unchanged);
    printf("All signal core tests passed.\n");
    return 0;
}
