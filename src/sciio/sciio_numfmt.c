/* sciio_numfmt.c -- exact decimal <-> double conversion. See sciio_numfmt.h.
 *
 * Parsing follows Lemire, "Number Parsing at a Gigabyte per Second"
 * (Software: Practice and Experience 51(8), 2021) and Mushtak & Lemire, "Fast
 * number parsing without fallback" (2023): with w the exact decimal
 * significand (at most 19 digits) and q its power of ten, the 128-bit
 * truncated product of w and 5^q determines the correctly rounded double
 * without any fallback. A literal with more digits is truncated to 19; the
 * truncated significand w and w + 1 bound the true value, and when both round
 * to the same double that is the answer -- otherwise (vanishingly rare) strtod
 * decides.
 *
 * Printing is Grisu2 (Loitsch, "Printing Floating-Point Numbers Quickly and
 * Accurately with Integers", PLDI 2010), in the formulation of the widely used
 * public-domain implementations: the boundaries of the double's rounding
 * interval are scaled by a cached power of ten into [2^-60, 2^-32) and digits
 * are generated until the interval, shrunk by one unit on each side to absorb
 * the scaling error, is reached. The result always lies strictly inside the
 * rounding interval, so it reads back to the same double.
 *
 * Both tables (651 128-bit powers of five, 87 64-bit powers of ten) are
 * computed exactly with GMP on first use instead of being carried as literals.
 */
#include <errno.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <gmp.h>

#include "mth_int128.h"
#include "sciio/sciio_numfmt.h"

/* ------------------------------------------------------------ 128-bit ops */

typedef struct { uint64_t hi, lo; } u128;

static inline u128 mul64(uint64_t a, uint64_t b)
{
    u128 r;
#if MTH_HAVE_INT128
    mth_u128 p = (mth_u128)a * b;
    r.hi = (uint64_t)(p >> 64);
    r.lo = (uint64_t)p;
#else
    uint64_t a0 = a & 0xFFFFFFFFu, a1 = a >> 32;
    uint64_t b0 = b & 0xFFFFFFFFu, b1 = b >> 32;
    uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFu) + (p10 & 0xFFFFFFFFu);
    r.lo = (mid << 32) | (p00 & 0xFFFFFFFFu);
    r.hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
#endif
    return r;
}

static inline int clz64(uint64_t x)
{
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_clzll(x);
#else
    int n = 0;
    if (!(x & UINT64_C(0xFFFFFFFF00000000))) { n += 32; x <<= 32; }
    if (!(x & UINT64_C(0xFFFF000000000000))) { n += 16; x <<= 16; }
    if (!(x & UINT64_C(0xFF00000000000000))) { n += 8;  x <<= 8; }
    if (!(x & UINT64_C(0xF000000000000000))) { n += 4;  x <<= 4; }
    if (!(x & UINT64_C(0xC000000000000000))) { n += 2;  x <<= 2; }
    if (!(x & UINT64_C(0x8000000000000000))) { n += 1; }
    return n;
#endif
}

/* ----------------------------------------------------------------- tables */

#define POW5_MIN (-342)
#define POW5_MAX 308
#define POW5_N   (POW5_MAX - POW5_MIN + 1)

static uint64_t g_pow5[2 * POW5_N];      /* hi, lo per q */

#define CP_N 87                            /* 10^-348 .. 10^340 step 8 */
static uint64_t g_cp_f[CP_N];
static int      g_cp_e[CP_N];

static volatile int g_numfmt_ready = 0;

/* The top 64 bits of the nonnegative mpz z (which has >= 64 bits), rounded to
 * nearest; *shift receives how many low bits were dropped. */
static uint64_t mpz_top64_round(mpz_t z, int* shift)
{
    size_t bits = mpz_sizeinbase(z, 2);
    mpz_t t;
    mpz_init(t);
    int s = (int)bits - 64;
    uint64_t f;
    if (s <= 0) {
        mpz_mul_2exp(t, z, (mp_bitcnt_t)(-s));
    } else {
        /* round half up: add 2^(s-1) before truncating */
        mpz_set_ui(t, 1);
        mpz_mul_2exp(t, t, (mp_bitcnt_t)(s - 1));
        mpz_add(t, t, z);
        mpz_fdiv_q_2exp(t, t, (mp_bitcnt_t)s);
        if (mpz_sizeinbase(t, 2) > 64) { mpz_fdiv_q_2exp(t, t, 1); s++; }
    }
    {
        mpz_t lo;
        mpz_init(lo);
        mpz_fdiv_r_2exp(lo, t, 32);
        f = (uint64_t)mpz_get_ui(lo) & 0xFFFFFFFFu;
        mpz_fdiv_q_2exp(lo, t, 32);
        f |= ((uint64_t)mpz_get_ui(lo) & 0xFFFFFFFFu) << 32;
        mpz_clear(lo);
    }
    mpz_clear(t);
    *shift = s;
    return f;
}

static void mpz_to_u128(mpz_t z, uint64_t* hi, uint64_t* lo)
{
    mpz_t t;
    mpz_init(t);
    uint64_t w[4];
    for (int i = 0; i < 4; i++) {
        mpz_fdiv_q_2exp(t, z, (mp_bitcnt_t)(32 * i));
        mpz_fdiv_r_2exp(t, t, 32);
        w[i] = (uint64_t)mpz_get_ui(t) & 0xFFFFFFFFu;
    }
    mpz_clear(t);
    *lo = w[0] | (w[1] << 32);
    *hi = w[2] | (w[3] << 32);
}

void sio_numfmt_init(void)
{
    if (g_numfmt_ready) return;
    mpz_t p, c, two128;
    mpz_init(p); mpz_init(c); mpz_init(two128);
    mpz_set_ui(two128, 1);
    mpz_mul_2exp(two128, two128, 128);

    /* Powers of five: for q < 0, floor(2^b / 5^-q) + 1 (truncated to 128
     * bits); for q >= 0, 5^q normalised to 128 bits and truncated. */
    for (int q = POW5_MIN; q <= POW5_MAX; q++) {
        int i = q - POW5_MIN;
        if (q < 0) {
            mpz_ui_pow_ui(p, 5, (unsigned long)(-q));
            int z = 0;
            {   /* smallest z with 2^z >= p */
                size_t nb = mpz_sizeinbase(p, 2);
                z = (int)nb;
                mpz_set_ui(c, 1);
                mpz_mul_2exp(c, c, (mp_bitcnt_t)(nb - 1));
                if (mpz_cmp(c, p) >= 0) z = (int)nb - 1;
            }
            int b = (q >= -27) ? z + 127 : 2 * z + 128;
            mpz_set_ui(c, 1);
            mpz_mul_2exp(c, c, (mp_bitcnt_t)b);
            mpz_fdiv_q(c, c, p);
            mpz_add_ui(c, c, 1);
            while (mpz_cmp(c, two128) >= 0) mpz_fdiv_q_2exp(c, c, 1);
        } else {
            mpz_ui_pow_ui(c, 5, (unsigned long)q);
            size_t nb = mpz_sizeinbase(c, 2);
            if (nb < 128) mpz_mul_2exp(c, c, (mp_bitcnt_t)(128 - nb));
            else if (nb > 128) mpz_fdiv_q_2exp(c, c, (mp_bitcnt_t)(nb - 128));
        }
        mpz_to_u128(c, &g_pow5[2 * i], &g_pow5[2 * i + 1]);
    }

    /* Cached powers of ten for Grisu: 10^k = f * 2^e, f in [2^63, 2^64),
     * rounded to nearest. */
    for (int i = 0; i < CP_N; i++) {
        int k = -348 + 8 * i;
        int s;
        if (k >= 0) {
            mpz_ui_pow_ui(c, 10, (unsigned long)k);
            mpz_mul_2exp(c, c, 64);         /* ensure >= 64 bits */
            g_cp_f[i] = mpz_top64_round(c, &s);
            g_cp_e[i] = s - 64;
        } else {
            /* 2^B / 10^-k with B large enough for 64 significant bits + guard */
            mpz_ui_pow_ui(p, 10, (unsigned long)(-k));
            int B = (int)mpz_sizeinbase(p, 2) + 64 + 8;
            mpz_set_ui(c, 1);
            mpz_mul_2exp(c, c, (mp_bitcnt_t)B);
            /* round-to-nearest of the quotient's top 64 bits needs the exact
             * quotient: compute floor and use the remainder as a sticky bit */
            mpz_t r;
            mpz_init(r);
            mpz_fdiv_qr(c, r, c, p);
            mpz_mul_2exp(c, c, 1);
            if (mpz_sgn(r) != 0) mpz_add_ui(c, c, 1);   /* sticky */
            g_cp_f[i] = mpz_top64_round(c, &s);
            g_cp_e[i] = s - B - 1;
            mpz_clear(r);
        }
    }
    mpz_clear(p); mpz_clear(c); mpz_clear(two128);
    g_numfmt_ready = 1;
}

/* ---------------------------------------------------------------- parsing */

static const double kExactPow10[23] = {
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11,
    1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22
};

/* floor(x / 65536) for possibly negative x, without relying on the
 * implementation-defined right shift of a negative value. */
static inline int floor_div_65536(int32_t x)
{
    return x >= 0 ? (int)(x >> 16) : -(int)(((uint32_t)(-x) + 65535u) >> 16);
}

/* Eisel-Lemire for binary64: the IEEE bits of w * 10^q (w != 0, sign
 * excluded). */
static uint64_t eisel_lemire(uint64_t w, int q)
{
    if (q < POW5_MIN) return 0;
    if (q > POW5_MAX) return UINT64_C(0x7FF) << 52;
    int lz = clz64(w);
    w <<= lz;
    int idx = 2 * (q - POW5_MIN);
    u128 first = mul64(w, g_pow5[idx]);
    const uint64_t precision_mask = UINT64_C(0xFFFFFFFFFFFFFFFF) >> 55;
    if ((first.hi & precision_mask) == precision_mask) {
        u128 second = mul64(w, g_pow5[idx + 1]);
        first.lo += second.hi;
        if (second.hi > first.lo) first.hi++;
    }
    int upperbit = (int)(first.hi >> 63);
    int shift = upperbit + 64 - 52 - 3;
    uint64_t mant = first.hi >> shift;
    int power2 = floor_div_65536((152170 + 65536) * q) + 63 + upperbit - lz - (-1023);
    if (power2 <= 0) {
        if (-power2 + 1 >= 64) return 0;
        mant >>= -power2 + 1;
        mant += (mant & 1);
        mant >>= 1;
        power2 = (mant < (UINT64_C(1) << 52)) ? 0 : 1;
        return (mant & ((UINT64_C(1) << 52) - 1)) | ((uint64_t)power2 << 52);
    }
    if (first.lo <= 1 && q >= -4 && q <= 23 && (mant & 3) == 1) {
        if ((mant << shift) == first.hi) mant &= ~(uint64_t)1;
    }
    mant += (mant & 1);
    mant >>= 1;
    if (mant >= (UINT64_C(2) << 52)) {
        mant = UINT64_C(1) << 52;
        power2++;
    }
    mant &= ~(UINT64_C(1) << 52);
    if (power2 >= 0x7FF) return UINT64_C(0x7FF) << 52;
    return mant | ((uint64_t)power2 << 52);
}

static inline double bits_to_double(uint64_t b)
{
    double d;
    memcpy(&d, &b, sizeof d);
    return d;
}

static inline int lower(int c) { return (c >= 'A' && c <= 'Z') ? c + 32 : c; }

/* Case-insensitive match of the word `w` at p. */
static bool match_word(const char* p, const char* end, const char* w, size_t n)
{
    if ((size_t)(end - p) < n) return false;
    for (size_t i = 0; i < n; i++)
        if (lower((unsigned char)p[i]) != w[i]) return false;
    return true;
}

/* strtod on a bounded token (copied so the buffer need not be NUL-terminated). */
static double strtod_token(const char* p, const char* e)
{
    char small[128];
    size_t n = (size_t)(e - p);
    char* buf = n < sizeof small ? small : malloc(n + 1);
    if (!buf) return NAN;
    memcpy(buf, p, n);
    buf[n] = '\0';
    for (size_t i = 0; i < n; i++)
        if (buf[i] == 'd' || buf[i] == 'D') buf[i] = 'e';
    double d = strtod(buf, NULL);
    if (buf != small) free(buf);
    return d;
}

const char* sio_parse_double(const char* p, const char* end, double* out)
{
    const char* start = p;
    bool neg = false;
    if (p < end && (*p == '-' || *p == '+')) { neg = (*p == '-'); p++; }
    if (p >= end) return NULL;

    uint64_t w = 0;
    int ndig = 0;                 /* significant digits accumulated in w */
    int64_t exp10 = 0;
    bool truncated = false;
    bool any = false;

    /* integer part */
    const char* ip = p;
    while (p < end && *p == '0') p++;
    while (p < end && (unsigned)(*p - '0') < 10) {
        if (ndig < 19) { w = w * 10 + (uint64_t)(*p - '0'); ndig++; }
        else { exp10++; if (*p != '0') truncated = true; }
        p++;
    }
    any = p > ip;
    if (p < end && *p == '.') {
        p++;
        const char* fp = p;
        if (ndig == 0) {             /* leading zeros of the fraction */
            while (p < end && *p == '0') { p++; exp10--; }
        }
        while (p < end && (unsigned)(*p - '0') < 10) {
            if (ndig < 19) { w = w * 10 + (uint64_t)(*p - '0'); ndig++; exp10--; }
            else if (*p != '0') truncated = true;
            p++;
        }
        if (p > fp) any = true;
    }
    if (!any) {
        /* inf / infinity / nan */
        if (match_word(p, end, "infinity", 8)) { *out = neg ? -HUGE_VAL : HUGE_VAL; return p + 8; }
        if (match_word(p, end, "inf", 3))      { *out = neg ? -HUGE_VAL : HUGE_VAL; return p + 3; }
        if (match_word(p, end, "nan", 3)) {
            p += 3;
            if (p < end && *p == '(') {          /* nan(chars) */
                const char* q = p + 1;
                while (q < end && *q != ')' && *q != '\n') q++;
                if (q < end && *q == ')') p = q + 1;
            }
            *out = neg ? -NAN : NAN;
            return p;
        }
        return NULL;
    }
    if (p < end && (*p == 'e' || *p == 'E' || *p == 'd' || *p == 'D')) {
        const char* ep = p + 1;
        bool eneg = false;
        if (ep < end && (*ep == '-' || *ep == '+')) { eneg = (*ep == '-'); ep++; }
        if (ep < end && (unsigned)(*ep - '0') < 10) {
            int64_t e = 0;
            while (ep < end && (unsigned)(*ep - '0') < 10) {
                if (e < 100000000) e = e * 10 + (*ep - '0');
                ep++;
            }
            exp10 += eneg ? -e : e;
            p = ep;
        }
        /* "1e" with no digits: the literal ends before the 'e' (as strtod) */
    }

    if (w == 0) { *out = neg ? -0.0 : 0.0; return p; }

    if (!truncated && w <= (UINT64_C(1) << 53) && exp10 >= -22 && exp10 <= 22) {
        double d = (double)w;
        if (exp10 < 0) d /= kExactPow10[-exp10];
        else d *= kExactPow10[exp10];
        *out = neg ? -d : d;
        return p;
    }
    if (!g_numfmt_ready) sio_numfmt_init();
    int q = exp10 < -100000 ? -100000 : exp10 > 100000 ? 100000 : (int)exp10;
    uint64_t bits = eisel_lemire(w, q);
    if (truncated) {
        uint64_t bits2 = eisel_lemire(w + 1, q);   /* w < 10^19 so w + 1 fits */
        if (bits2 != bits) {
            double d = strtod_token(start, p);
            *out = d;
            return p;
        }
    }
    double d = bits_to_double(bits);
    *out = neg ? -d : d;
    return p;
}

const char* sio_parse_int64(const char* p, const char* end, int64_t* out)
{
    bool neg = false;
    if (p < end && (*p == '-' || *p == '+')) { neg = (*p == '-'); p++; }
    const char* d0 = p;
    uint64_t v = 0;
    while (p < end && (unsigned)(*p - '0') < 10) {
        unsigned dig = (unsigned)(*p - '0');
        if (v > (UINT64_C(9223372036854775808) - dig) / 10) return NULL;
        v = v * 10 + dig;
        p++;
    }
    if (p == d0) return NULL;
    if (!neg && v > (uint64_t)INT64_MAX) return NULL;
    *out = neg ? (int64_t)(0 - v) : (int64_t)v;
    if (neg && v == UINT64_C(9223372036854775808)) *out = INT64_MIN;
    return p;
}

/* --------------------------------------------------------------- printing */

static const char kDigits2[201] =
    "00010203040506070809101112131415161718192021222324252627282930313233343536373839"
    "40414243444546474849505152535455565758596061626364656667686970717273747576777879"
    "8081828384858687888990919293949596979899";

/* Digits of v (nonzero or zero) into buf without sign; returns length. */
static int format_u64(uint64_t v, char* buf)
{
    char tmp[24];
    int n = 0;
    while (v >= 100) {
        unsigned r = (unsigned)(v % 100);
        v /= 100;
        tmp[n++] = kDigits2[2 * r + 1];
        tmp[n++] = kDigits2[2 * r];
    }
    if (v >= 10) {
        tmp[n++] = kDigits2[2 * v + 1];
        tmp[n++] = kDigits2[2 * v];
    } else {
        tmp[n++] = (char)('0' + v);
    }
    for (int i = 0; i < n; i++) buf[i] = tmp[n - 1 - i];
    return n;
}

int sio_format_int64(int64_t v, char* buf)
{
    int n = 0;
    uint64_t u;
    if (v < 0) { buf[n++] = '-'; u = (uint64_t)0 - (uint64_t)v; }
    else u = (uint64_t)v;
    n += format_u64(u, buf + n);
    buf[n] = '\0';
    return n;
}

typedef struct { uint64_t f; int e; } DiyFp;

static inline DiyFp diy_mul(DiyFp a, DiyFp b)
{
    u128 p = mul64(a.f, b.f);
    DiyFp r;
    /* round the 128-bit product to its top 64 bits */
    r.f = p.hi + (p.lo >> 63);
    r.e = a.e + b.e + 64;
    return r;
}

static inline DiyFp diy_normalize(DiyFp x)
{
    int s = clz64(x.f);
    x.f <<= s;
    x.e -= s;
    return x;
}

static const uint64_t kPow10u64[20] = {
    UINT64_C(1), UINT64_C(10), UINT64_C(100), UINT64_C(1000), UINT64_C(10000),
    UINT64_C(100000), UINT64_C(1000000), UINT64_C(10000000), UINT64_C(100000000),
    UINT64_C(1000000000), UINT64_C(10000000000), UINT64_C(100000000000),
    UINT64_C(1000000000000), UINT64_C(10000000000000), UINT64_C(100000000000000),
    UINT64_C(1000000000000000), UINT64_C(10000000000000000),
    UINT64_C(100000000000000000), UINT64_C(1000000000000000000),
    UINT64_C(10000000000000000000)
};

static inline int count_digits32(uint32_t n)
{
    if (n < 10) return 1;
    if (n < 100) return 2;
    if (n < 1000) return 3;
    if (n < 10000) return 4;
    if (n < 100000) return 5;
    if (n < 1000000) return 6;
    if (n < 10000000) return 7;
    if (n < 100000000) return 8;
    return 9;
}

static inline void grisu_round(char* buf, int len, uint64_t delta, uint64_t rest,
                               uint64_t ten_kappa, uint64_t wp_w)
{
    while (rest < wp_w && delta - rest >= ten_kappa &&
           (rest + ten_kappa < wp_w || wp_w - rest > rest + ten_kappa - wp_w)) {
        buf[len - 1]--;
        rest += ten_kappa;
    }
}

static void digit_gen(DiyFp W, DiyFp Mp, uint64_t delta, char* buf, int* len, int* K)
{
    int sh = -Mp.e;
    uint64_t one_f = UINT64_C(1) << sh;
    uint64_t wp_w = Mp.f - W.f;
    uint32_t p1 = (uint32_t)(Mp.f >> sh);
    uint64_t p2 = Mp.f & (one_f - 1);
    int kappa = count_digits32(p1);
    *len = 0;
    while (kappa > 0) {
        uint32_t d;
        switch (kappa) {
            case 9: d = p1 / 100000000u; p1 %= 100000000u; break;
            case 8: d = p1 / 10000000u;  p1 %= 10000000u;  break;
            case 7: d = p1 / 1000000u;   p1 %= 1000000u;   break;
            case 6: d = p1 / 100000u;    p1 %= 100000u;    break;
            case 5: d = p1 / 10000u;     p1 %= 10000u;     break;
            case 4: d = p1 / 1000u;      p1 %= 1000u;      break;
            case 3: d = p1 / 100u;       p1 %= 100u;       break;
            case 2: d = p1 / 10u;        p1 %= 10u;        break;
            default: d = p1; p1 = 0; break;
        }
        if (d || *len) buf[(*len)++] = (char)('0' + d);
        kappa--;
        uint64_t tmp = ((uint64_t)p1 << sh) + p2;
        if (tmp <= delta) {
            *K += kappa;
            grisu_round(buf, *len, delta, tmp, kPow10u64[kappa] << sh, wp_w);
            return;
        }
    }
    for (;;) {
        p2 *= 10;
        delta *= 10;
        char d = (char)(p2 >> sh);
        if (d || *len) buf[(*len)++] = (char)('0' + d);
        p2 &= one_f - 1;
        kappa--;
        if (p2 < delta) {
            *K += kappa;
            int index = -kappa;
            grisu_round(buf, *len, delta, p2, one_f, wp_w * (index < 20 ? kPow10u64[index] : 0));
            return;
        }
    }
}

/* Grisu2: digits of the positive finite double v in buf, value = digits * 10^K. */
static void grisu2(double v, char* buf, int* len, int* K)
{
    uint64_t bits;
    memcpy(&bits, &v, sizeof bits);
    int be = (int)((bits >> 52) & 0x7FF);
    uint64_t sig = bits & ((UINT64_C(1) << 52) - 1);
    DiyFp x;
    if (be != 0) { x.f = sig + (UINT64_C(1) << 52); x.e = be - 1075; }
    else         { x.f = sig; x.e = 1 - 1075; }

    /* boundaries m+ and m- */
    DiyFp pl, mi;
    pl.f = (x.f << 1) + 1; pl.e = x.e - 1;
    while (!(pl.f & (UINT64_C(1) << 53))) { pl.f <<= 1; pl.e--; }
    pl.f <<= 64 - 52 - 2;
    pl.e -= 64 - 52 - 2;
    if (x.f == (UINT64_C(1) << 52)) { mi.f = (x.f << 2) - 1; mi.e = x.e - 2; }
    else                            { mi.f = (x.f << 1) - 1; mi.e = x.e - 1; }
    mi.f <<= mi.e - pl.e;
    mi.e = pl.e;

    /* cached power c_mk with the product's exponent in [-60, -32] */
    double dk = (-61 - pl.e) * 0.30102999566398114 + 347;
    int k = (int)dk;
    if (dk - k > 0.0) k++;
    int index = (k >> 3) + 1;
    *K = -(-348 + index * 8);
    DiyFp c;
    c.f = g_cp_f[index];
    c.e = g_cp_e[index];

    DiyFp W = diy_mul(diy_normalize(x), c);
    DiyFp Wp = diy_mul(pl, c);
    DiyFp Wm = diy_mul(mi, c);
    Wm.f++;
    Wp.f--;
    digit_gen(W, Wp, Wp.f - Wm.f, buf, len, K);
}

int sio_format_double(double d, char* out)
{
    char* o = out;
    if (d != d) { memcpy(out, "nan", 4); return 3; }
    if (signbit(d)) { *o++ = '-'; d = -d; }
    if (d == 0.0) { *o++ = '0'; *o = '\0'; return (int)(o - out); }
    if (isinf(d)) { memcpy(o, "inf", 4); return (int)(o - out) + 3; }
    if (!g_numfmt_ready) sio_numfmt_init();

    char dig[24];
    int n, K;
    grisu2(d, dig, &n, &K);
    int kk = n + K;                   /* position of the decimal point */
    if (K >= 0 && kk <= 17) {         /* integer: digits then K zeros */
        memcpy(o, dig, (size_t)n); o += n;
        for (int i = 0; i < K; i++) *o++ = '0';
    } else if (kk > 0 && kk <= 17) {  /* 123.45 */
        memcpy(o, dig, (size_t)kk); o += kk;
        *o++ = '.';
        memcpy(o, dig + kk, (size_t)(n - kk)); o += n - kk;
    } else if (kk > -5 && kk <= 0) {  /* 0.00123 */
        *o++ = '0'; *o++ = '.';
        for (int i = 0; i < -kk; i++) *o++ = '0';
        memcpy(o, dig, (size_t)n); o += n;
    } else {                          /* 1.2345e-30 */
        *o++ = dig[0];
        if (n > 1) {
            *o++ = '.';
            memcpy(o, dig + 1, (size_t)(n - 1)); o += n - 1;
        }
        *o++ = 'e';
        int e = kk - 1;
        if (e < 0) { *o++ = '-'; e = -e; }
        if (e >= 100) { *o++ = (char)('0' + e / 100); e %= 100; *o++ = kDigits2[2 * e]; *o++ = kDigits2[2 * e + 1]; }
        else if (e >= 10) { *o++ = kDigits2[2 * e]; *o++ = kDigits2[2 * e + 1]; }
        else *o++ = (char)('0' + e);
    }
    *o = '\0';
    return (int)(o - out);
}
