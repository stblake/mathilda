/*
 * gb_dense.c -- the dense row update of the GF(p) Groebner engines' D block
 * (gb_f4.c): acc[j] -= x * piv[j] for j in [0, n), with acc in [0, p^2)
 * (64-bit lazy residues) and piv 32-bit residues, p < 2^31 -- msolve's
 * layout.  A product x piv[j] < p^2 < 2^62 is subtracted and p^2 added back
 * when the difference is negative, so every entry stays in [0, p^2) and is
 * reduced only when its column is reached.
 *
 * Two kernels with bit-identical results: the scalar one, and an AVX2 one
 * (four lanes: _mm256_mul_epu32 on zero-extended residues, a signed compare
 * for the borrow) compiled with __attribute__((target("avx2"))) so the rest
 * of the build stays baseline x86-64.  gb_dense_axpy is chosen once, at the
 * first call: AVX2 when the compiler can build it (GCC or Clang on x86-64,
 * not Windows) and the CPU reports it (__builtin_cpu_supports), else scalar.
 * MATHILDA_GB_KERNEL=scalar forces the scalar kernel, =avx2 the AVX2 one
 * where it exists (tests compare them).
 */
#include "gb_dense.h"

#include <stdlib.h>
#include <string.h>

#if defined(__GNUC__) && defined(__x86_64__) && !defined(_WIN32) && !defined(MATHILDA_NO_AVX2)
#define GB_HAVE_AVX2 1
#include <immintrin.h>
#endif

static void gb_dense_axpy_scalar(uint64_t* acc, const uint32_t* piv, int64_t n, uint64_t x, uint64_t p2) {
    int64_t j = 0;
    for (; j + 3 < n; j += 4) {
        uint64_t o0 = acc[j], o1 = acc[j + 1], o2 = acc[j + 2], o3 = acc[j + 3];
        uint64_t d0 = o0 - x * piv[j], d1 = o1 - x * piv[j + 1];
        uint64_t d2 = o2 - x * piv[j + 2], d3 = o3 - x * piv[j + 3];
        acc[j] = d0 + (d0 > o0 ? p2 : 0);
        acc[j + 1] = d1 + (d1 > o1 ? p2 : 0);
        acc[j + 2] = d2 + (d2 > o2 ? p2 : 0);
        acc[j + 3] = d3 + (d3 > o3 ? p2 : 0);
    }
    for (; j < n; j++) {
        uint64_t o = acc[j], d = o - x * piv[j];
        acc[j] = d + (d > o ? p2 : 0);
    }
}

#ifdef GB_HAVE_AVX2
__attribute__((target("avx2")))
static void gb_dense_axpy_avx2(uint64_t* acc, const uint32_t* piv, int64_t n, uint64_t x, uint64_t p2) {
    const __m256i xv = _mm256_set1_epi64x((long long)x);
    const __m256i p2v = _mm256_set1_epi64x((long long)p2);
    const __m256i zero = _mm256_setzero_si256();
    int64_t j = 0;
    for (; j + 7 < n; j += 8) {
        __m256i c0 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i*)(piv + j)));
        __m256i c1 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i*)(piv + j + 4)));
        __m256i a0 = _mm256_loadu_si256((const __m256i*)(acc + j));
        __m256i a1 = _mm256_loadu_si256((const __m256i*)(acc + j + 4));
        __m256i d0 = _mm256_sub_epi64(a0, _mm256_mul_epu32(c0, xv));
        __m256i d1 = _mm256_sub_epi64(a1, _mm256_mul_epu32(c1, xv));
        d0 = _mm256_add_epi64(d0, _mm256_and_si256(_mm256_cmpgt_epi64(zero, d0), p2v));
        d1 = _mm256_add_epi64(d1, _mm256_and_si256(_mm256_cmpgt_epi64(zero, d1), p2v));
        _mm256_storeu_si256((__m256i*)(acc + j), d0);
        _mm256_storeu_si256((__m256i*)(acc + j + 4), d1);
    }
    for (; j < n; j++) {
        uint64_t o = acc[j], d = o - x * piv[j];
        acc[j] = d + (d > o ? p2 : 0);
    }
}
#endif

/* 0: not chosen yet; 1 scalar; 2 AVX2.  Set once (a benign race: every
 * thread computes the same value). */
static volatile int gb_dense_kind = 0;

static int gb_dense_choose(void) {
    const char* e = getenv("MATHILDA_GB_KERNEL");
    int want_scalar = e && strcmp(e, "scalar") == 0;
#ifdef GB_HAVE_AVX2
    if (!want_scalar) {
        __builtin_cpu_init();
        if (__builtin_cpu_supports("avx2")) return 2;
    }
#else
    (void)want_scalar;
#endif
    return 1;
}

void gb_dense_axpy(uint64_t* acc, const uint32_t* piv, int64_t n, uint64_t x, uint64_t p2) {
    int k = gb_dense_kind;
    if (!k) gb_dense_kind = k = gb_dense_choose();
#ifdef GB_HAVE_AVX2
    if (k == 2) { gb_dense_axpy_avx2(acc, piv, n, x, p2); return; }
#endif
    gb_dense_axpy_scalar(acc, piv, n, x, p2);
}

const char* gb_dense_kernel_name(void) {
    int k = gb_dense_kind;
    if (!k) gb_dense_kind = k = gb_dense_choose();
    return k == 2 ? "avx2" : "scalar";
}

void gb_dense_kernel_reset(void) { gb_dense_kind = 0; }
