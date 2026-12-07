/* gb_prof.c -- the GroebnerBasis phase profile (MATHILDA_GB_PROFILE); see
 * gb_prof.h.  A developer diagnostic in the family of MATHILDA_DISPATCH_STATS
 * and MATHILDA_PACK_DIAG: a table on stderr, not a message (it is not about
 * the user's input and must not reach Check[]). */
#include "gb_prof.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "mtime.h"
#include "mp_parallel.h"   /* mp_parallel_width: off when threads may run */

int gbp_on = 0;
int64_t gbp_cnt[GBC_N];

/* gb_mons.h: the lane format a new monomial table starts in (0: 8-bit
 * lanes).  Tests only. */
int gbm_start_fmt = 0;

static int gbp_level = -1;          /* MATHILDA_GB_PROFILE, read once */
static int gbp_depth = 0;           /* nested GroebnerBasis calls */
int* gbp_depth_counter(void) { return &gbp_depth; }
static int gbp_cur = GBP_OTHER;
static double gbp_last = 0.0, gbp_start = 0.0;
static double gbp_acc[GBP_N];

static const char* const gbp_names[GBP_N] = {
    "builtin (options, dispatch)",
    "Expr -> polynomials",
    "polynomials -> Expr",
    "convert: FLINT polys <-> engine",
    "convert: GBPoly <-> FLINT polys",
    "pairs (select, update, criteria)",
    "symbolic: monomial products",
    "symbolic: reducer search",
    "symbolic: other",
    "matrix assembly (sorts, columns)",
    "sparse reduction (F4 phase 1; F5)",
    "D block echelon (F4 phase 2)",
    "round echelon (back-substitution)",
    "basis add",
    "round cleanup (free)",
    "final minimise + interreduce",
    "FGLM",
    "Q: direct fraction-free attempt",
    "Q: CRT",
    "Q: rational reconstruction",
    "Q: candidate vs next prime",
    "Q: verify (inputs / certificates)",
    "Q: Hilbert certificate",
    "Q: shape route quotients",
    "Q: other",
    "(profiler: row census)",
};

int64_t gbp_now_ns(void) { return (int64_t)(mth_mono_seconds() * 1e9); }



static GbpList* gbp_lists = NULL;
static int64_t gbp_nlists = 0;

GbpList* gbp_census_list(int64_t g) {
    if (g >= gbp_nlists) {
        int64_t nc = 2 * g + 64;
        gbp_lists = realloc(gbp_lists, (size_t)nc * sizeof(GbpList));
        memset(gbp_lists + gbp_nlists, 0, (size_t)(nc - gbp_nlists) * sizeof(GbpList));
        gbp_nlists = nc;
    }
    return gbp_lists + g;
}

void gbp_census_reset(void) {
    for (int64_t k = 0; k < gbp_nlists; k++) free(gbp_lists[k].m);
    free(gbp_lists);
    gbp_lists = NULL;
    gbp_nlists = 0;
}



int gbp_switch_slow(int ph) {
    double t = mth_mono_seconds();
    gbp_acc[gbp_cur] += t - gbp_last;
    gbp_last = t;
    int prev = gbp_cur;
    gbp_cur = ph;
    return prev;
}

void gbp_begin(void) {
    if (gbp_depth++ > 0) return;
    if (gbp_level < 0) {
        const char* e = getenv("MATHILDA_GB_PROFILE");
        gbp_level = e && *e ? atoi(e) : 0;
        if (gbp_level > 0 && mp_parallel_width() > 1) {
            fprintf(stderr, "GroebnerBasis profile: off -- the counters are not thread-safe; "
                            "set MATHILDA_MP_THREADS=1\n");
            gbp_level = 0;
        }
    }
    if (gbp_level <= 0) return;
    memset(gbp_acc, 0, sizeof gbp_acc);
    memset(gbp_cnt, 0, sizeof gbp_cnt);
    gbp_cnt[GBC_IMAGE_MIN_NS] = INT64_MAX;
    gbp_cur = GBP_OTHER;
    gbp_start = gbp_last = mth_mono_seconds();
    gbp_on = gbp_level;
}

static double gbp_ms(double s) { return 1000.0 * s; }

void gbp_end(void) {
    if (--gbp_depth > 0 || !gbp_on) return;
    gbp_switch_slow(GBP_OTHER);
    gbp_on = 0;
    double tot = gbp_last - gbp_start;
    const int64_t* c = gbp_cnt;
    fprintf(stderr, "GroebnerBasis profile: %.3f ms\n", gbp_ms(tot));
    for (int k = 0; k < GBP_N; k++) {
        if (gbp_acc[k] <= 0.0) continue;
        fprintf(stderr, "  %-40s %10.3f ms %6.1f%%\n", gbp_names[k], gbp_ms(gbp_acc[k]),
                tot > 0 ? 100.0 * gbp_acc[k] / tot : 0.0);
    }
    if (c[GBC_OUT_ELEMS])
        fprintf(stderr, "  output: %lld elements, %lld terms\n",
                (long long)c[GBC_OUT_ELEMS], (long long)c[GBC_OUT_TERMS]);
    if (c[GBC_ROUNDS] || c[GBC_BATCHES]) {
        fprintf(stderr, "  matrices: %lld F4 rounds, %lld F5 batches; rows: %lld reducer, %lld to reduce "
                "(%lld zero, %lld left for D, %lld dense D runs); new elements %lld\n",
                (long long)c[GBC_ROUNDS], (long long)c[GBC_BATCHES], (long long)c[GBC_RROWS],
                (long long)c[GBC_SROWS], (long long)c[GBC_ZERO], (long long)c[GBC_DROWS],
                (long long)c[GBC_DENSE_RUNS], (long long)c[GBC_NEW]);
        fprintf(stderr, "  columns %lld (largest matrix %lld rows x %lld cols), entries %lld, "
                "monomial products %lld\n",
                (long long)c[GBC_COLS], (long long)c[GBC_MAXROWS], (long long)c[GBC_MAXCOLS],
                (long long)c[GBC_NNZ], (long long)c[GBC_PRODUCTS]);
        fprintf(stderr, "  sparse reduction: %lld pivot rows applied, %lld multiply-adds; row reuse: "
                "%lld rows read back, %lld kept (%.1f MB)\n",
                (long long)c[GBC_APPLY], (long long)c[GBC_MADD], (long long)c[GBC_REUSE_HITS],
                (long long)c[GBC_REUSE_KEPT], (double)c[GBC_REUSE_BYTES] / 1048576.0);
    }
    if (c[GBC_TABLE])
        fprintf(stderr, "  monomial table: %lld entries x %lld variables in %lld-bit lanes, %lld words each "
                "(%lld bytes of exponents), mean probe %.2f slots; %lld widenings\n",
                (long long)c[GBC_TABLE], (long long)c[GBC_TABLE_NV], (long long)c[GBC_TABLE_BITS],
                (long long)c[GBC_TABLE_WORDS], (long long)(c[GBC_TABLE] * c[GBC_TABLE_WORDS] * 8),
                (double)c[GBC_PROBE_SUM] / (double)c[GBC_TABLE], (long long)c[GBC_WIDEN]);
    if (c[GBC_CENSUS_ROWS]) {
        fprintf(stderr, "  row census: %lld rows u g (u != 1), %lld terms; (g, u) built before: %lld rows, "
                "%lld terms; (g, t) with t | u built before: %lld rows, %lld terms\n",
                (long long)c[GBC_CENSUS_ROWS], (long long)c[GBC_CENSUS_TERMS],
                (long long)c[GBC_CENSUS_EXACT], (long long)c[GBC_CENSUS_EXACT_TERMS],
                (long long)c[GBC_CENSUS_DIV], (long long)c[GBC_CENSUS_DIV_TERMS]);
        gbp_census_reset();
    }
    if (c[GBC_IMAGES]) {
        double need = c[GBC_PRIME_BITS] ? (double)c[GBC_RR_NEED_BITS] / (double)c[GBC_PRIME_BITS] : 0.0;
        fprintf(stderr, "  Q images: %lld (%.3f ms, %.3f ms each, cheapest %.3f ms); "
                "%lld merged by CRT, modulus %lld bits\n",
                (long long)c[GBC_IMAGES], 1e-6 * (double)c[GBC_IMAGE_NS],
                1e-6 * (double)c[GBC_IMAGE_NS] / (double)c[GBC_IMAGES],
                1e-6 * (double)c[GBC_IMAGE_MIN_NS], (long long)c[GBC_PRIMES_CRT], (long long)c[GBC_M_BITS]);
        if (c[GBC_IMG_LEARNED])
            fprintf(stderr, "  F4 trace: %lld learned (%.3f ms, %.1f MB), %lld replayed (%.3f ms), %lld missed; "
                    "RR attempts %lld, skipped by the sample %lld\n",
                    (long long)c[GBC_IMG_LEARNED], 1e-6 * (double)c[GBC_IMG_LEARN_NS],
                    (double)c[GBC_TRACE_BYTES] / 1048576.0,
                    (long long)c[GBC_IMG_REPLAYED], 1e-6 * (double)c[GBC_IMG_REPLAY_NS],
                    (long long)c[GBC_IMG_MISSED], (long long)c[GBC_RR_TRIES], (long long)c[GBC_RR_SKIPS]);
        if (c[GBC_LIFT_ELEMS])
            fprintf(stderr, "  lifted basis: %lld elements, %lld terms, largest coefficient %lld bits; "
                    "reconstruction needs %lld bits = %.2f primes of %lld bits\n",
                    (long long)c[GBC_LIFT_ELEMS], (long long)c[GBC_LIFT_TERMS],
                    (long long)c[GBC_COEF_BITS], (long long)c[GBC_RR_NEED_BITS], need,
                    (long long)c[GBC_PRIME_BITS]);
    }
}
