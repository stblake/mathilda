/* Unit tests for the GF(2) Groebner engine (G3.6, src/poly/gb_gf2.c):
 *
 *   - the bit-matrix kernel (gb_gf2_matrix) against a plain Gaussian
 *     elimination on random matrices: widths across word boundaries, every
 *     table size, the normal-form mode, the size cap;
 *   - GroebnerBasis[..., Modulus -> 2] with MATHILDA_GB_GF2 = on (boolean
 *     engine where it applies), matrix (bit rows, general monomials) and off
 *     (the word kernels): identical bases, and each path really ran;
 *   - the boolean engine's soundness gate: it runs only when every used
 *     variable's field equation is an input (any spelling mod 2), up to 64
 *     variables;
 *   - 1 and 4 worker threads; every monomial order; Method -> "F4";
 *   - TimeConstrained aborts mid-run hold nothing.
 *
 * Run directly: ./groebner_gf2_tests */

#define _POSIX_C_SOURCE 200809L     /* setenv / unsetenv: the engine switches */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "gb_gf2.h"
#include "mp_parallel.h"

static char* eval_str(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    char* s = expr_to_string(r);
    expr_free(e);
    expr_free(r);
    return s;
}

static void run_quiet(const char* input) { char* s = eval_str(input); free(s); }

static void check_true(const char* input) {
    char* got = eval_str(input);
    if (strcmp(got, "True") != 0) {
        fprintf(stdout, "FAIL: %s\n  got: %s\n", input, got);
        ASSERT_STR_EQ(got, "True");
    }
    free(got);
}

/* ------------------------------------------------------------------ */
/*  The kernel against a plain elimination                             */
/* ------------------------------------------------------------------ */

static uint64_t rng_state = 88172645463325252ULL;
static uint64_t rnd(void) {
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return rng_state;
}

/* Reference: the S-rows reduced by the pivot rows (dense bytes), then (echelon)
 * the reduced echelon form of the remainders by textbook elimination. */
static void ref_reduce(slong ncols, slong na, const slong* prow, uint32_t* const* pcol, const slong* plen,
                       slong nred, uint32_t* const* rcol, const slong* rlen, int echelon,
                       unsigned char** out, slong* nout) {
    unsigned char* A = calloc((size_t)(na ? na : 1) * (size_t)ncols, 1);
    for (slong c = 0; c < na; c++)
        for (slong t = 0; t < plen[prow[c]]; t++) A[c * ncols + pcol[prow[c]][t]] ^= 1;
    unsigned char* R = calloc((size_t)(nred ? nred : 1) * (size_t)ncols, 1);
    for (slong k = 0; k < nred; k++) {
        unsigned char* r = R + k * ncols;
        for (slong t = 0; t < rlen[k]; t++) r[rcol[k][t]] ^= 1;
        for (slong c = 0; c < na; c++)
            if (r[c]) for (slong j = c; j < ncols; j++) r[j] ^= A[c * ncols + j];
    }
    *nout = 0;
    if (!echelon) { *out = R; *nout = nred; free(A); return; }
    slong rank = 0;
    for (slong c = na; c < ncols && rank < nred; c++) {
        slong piv = -1;
        for (slong i = rank; i < nred; i++) if (R[i * ncols + c]) { piv = i; break; }
        if (piv < 0) continue;
        for (slong j = 0; j < ncols; j++) {
            unsigned char t = R[piv * ncols + j]; R[piv * ncols + j] = R[rank * ncols + j]; R[rank * ncols + j] = t;
        }
        for (slong i = 0; i < nred; i++)
            if (i != rank && R[i * ncols + c])
                for (slong j = 0; j < ncols; j++) R[i * ncols + j] ^= R[rank * ncols + j];
        rank++;
    }
    *out = R; *nout = rank;
    free(A);
}

static void kernel_case(slong ncols, slong na, slong nred, int dens, int echelon) {
    slong* prow = malloc((size_t)(na ? na : 1) * sizeof(slong));
    uint32_t** pcol = malloc((size_t)(na ? na : 1) * sizeof(uint32_t*));
    slong* plen = malloc((size_t)(na ? na : 1) * sizeof(slong));
    /* pivot row r leads at column perm: rows stored in a shuffled order */
    for (slong c = 0; c < na; c++) prow[c] = c;
    for (slong c = na - 1; c > 0; c--) {
        slong j = (slong)(rnd() % (uint64_t)(c + 1));
        slong t = prow[c]; prow[c] = prow[j]; prow[j] = t;
    }
    for (slong c = 0; c < na; c++) {
        slong r = prow[c];
        pcol[r] = malloc((size_t)ncols * sizeof(uint32_t));
        slong q = 0;
        pcol[r][q++] = (uint32_t)c;
        for (slong j = ncols - 1; j > c; j--)          /* descending: any order is allowed */
            if ((int)(rnd() % 100) < dens) pcol[r][q++] = (uint32_t)j;
        plen[r] = q;
    }
    uint32_t** rcol = malloc((size_t)(nred ? nred : 1) * sizeof(uint32_t*));
    slong* rlen = malloc((size_t)(nred ? nred : 1) * sizeof(slong));
    for (slong k = 0; k < nred; k++) {
        rcol[k] = malloc((size_t)(2 * ncols + 2) * sizeof(uint32_t));
        slong q = 0;
        for (slong j = 0; j < ncols; j++) if ((int)(rnd() % 100) < dens) rcol[k][q++] = (uint32_t)j;
        if (q && rnd() % 4 == 0) { rcol[k][q] = rcol[k][0]; q++; }  /* a repeated column cancels */
        if (k > 0 && rnd() % 5 == 0) {                              /* a dependent row */
            slong o = (slong)(rnd() % (uint64_t)k);
            for (slong t = 0; t < rlen[o] && q < 2 * ncols; t++) rcol[k][q++] = rcol[o][t];
        }
        rlen[k] = q;
    }
    slong nnew = 0; uint32_t** ncol = NULL; slong* nlen = NULL;
    int r = gb_gf2_matrix(ncols, na, prow, pcol, plen, nred, rcol, rlen, echelon, &nnew, &ncol, &nlen);
    ASSERT(r == 1);
    unsigned char* R; slong nout;
    ref_reduce(ncols, na, prow, pcol, plen, nred, rcol, rlen, echelon, &R, &nout);
    ASSERT(nnew == nout);
    for (slong i = 0; i < nnew; i++) {
        slong cnt = 0;
        for (slong j = 0; j < ncols; j++) cnt += R[i * ncols + j];
        ASSERT(cnt == nlen[i]);
        for (slong t = 0; t < nlen[i]; t++) {
            ASSERT(ncol[i][t] >= (uint32_t)na && R[i * ncols + ncol[i][t]]);
            if (t) ASSERT(ncol[i][t] > ncol[i][t - 1]);
        }
        flint_free(ncol[i]);
    }
    flint_free(ncol); flint_free(nlen); free(R);
    for (slong c = 0; c < na; c++) free(pcol[c]);
    for (slong k = 0; k < nred; k++) free(rcol[k]);
    free(prow); free(pcol); free(plen); free(rcol); free(rlen);
}

static void test_kernel_random(void) {
    printf("  xor kernel: %s\n", gb_gf2_kernel_name());
    const slong widths[] = { 1, 7, 63, 64, 65, 127, 129, 300, 700 };
    int cases = 0;
    for (int w = 0; w < 9; w++)
        for (int dens = 3; dens <= 60; dens += 19)
            for (int e = 0; e < 2; e++) {
                slong nc = widths[w];
                slong na = (slong)(rnd() % (uint64_t)(nc + 1));
                slong nred[] = { 0, 1, 5, 40, 300 };
                for (int q = 0; q < 5; q++) { kernel_case(nc, na, nred[q], dens, e); cases++; }
            }
    printf("  %d random matrices\n", cases);
}

static void test_kernel_cap(void) {
    uint32_t c0[] = { 0, 1 }; uint32_t* pc[] = { c0 }; slong pl[] = { 2 }; slong pr[] = { 0 };
    uint32_t r0[] = { 0, 2 }; uint32_t* rc[] = { r0 }; slong rl[] = { 2 };
    slong nn; uint32_t** nc; slong* nl;
    setenv("MATHILDA_GB_GF2_MB", "0", 1);
    ASSERT(gb_gf2_matrix(3, 1, pr, pc, pl, 1, rc, rl, 1, &nn, &nc, &nl) == -1);
    unsetenv("MATHILDA_GB_GF2_MB");
    ASSERT(gb_gf2_matrix(3, 1, pr, pc, pl, 1, rc, rl, 1, &nn, &nc, &nl) == 1);
    /* (x0 + x2) - (x0 + x1) = x1 + x2 */
    ASSERT(nn == 1 && nl[0] == 2 && nc[0][0] == 1 && nc[0][1] == 2);
    flint_free(nc[0]); flint_free(nc); flint_free(nl);
}

/* ------------------------------------------------------------------ */
/*  GroebnerBasis: the three paths agree                               */
/* ------------------------------------------------------------------ */

static void set_mode(const char* m) {
    if (m) setenv("MATHILDA_GB_GF2", m, 1); else unsetenv("MATHILDA_GB_GF2");
}

/* The basis of `call` under the three switches: identical; and the boolean
 * engine ran iff want_bool. */
static void three_paths(const char* call, int want_bool) {
    set_mode("off");
    long m0 = gb_gf2_matrix_runs(), b0 = gb_gf2_boolean_runs();
    char* off = eval_str(call);
    ASSERT(gb_gf2_matrix_runs() == m0 && gb_gf2_boolean_runs() == b0);
    set_mode("matrix");
    char* mat = eval_str(call);
    ASSERT(gb_gf2_boolean_runs() == b0);
    set_mode(NULL);
    char* on = eval_str(call);
    if (strcmp(off, mat) != 0 || strcmp(off, on) != 0) {
        fprintf(stdout, "FAIL: %s\n  off:    %s\n  matrix: %s\n  on:     %s\n", call, off, mat, on);
        ASSERT(0);
    }
    if ((gb_gf2_boolean_runs() > b0) != want_bool) {
        fprintf(stdout, "FAIL: %s\n  boolean engine ran: %d, expected %d\n", call, gb_gf2_boolean_runs() > b0, want_bool);
        ASSERT(0);
    }
    free(off); free(mat); free(on);
}

static void define_systems(void) {
    const char* defs[] = {
        /* boolean MQ: 2n random quadratics with a planted zero, then the
         * field equations (benchmark 272's mq family) */
        "mqSys[n_, s_] := Module[{x = Table[Symbol[\"x\" <> ToString[i]], {i, n}], sol, fs},"
        "  SeedRandom[s]; sol = RandomInteger[1, n];"
        "  fs = Table[Total[Select[Flatten[Table[x[[i]] x[[j]], {i, n}, {j, i + 1, n}]], RandomInteger[1] == 1 &]]"
        "     + Total[Select[x, RandomInteger[1] == 1 &]], {2 n}];"
        "  fs = fs + Mod[fs /. Thread[x -> sol], 2];"
        "  {Join[fs, x^2 + x], x}]",
        "gbRand[nv_, ng_, s_] := Module[{x = Table[Symbol[\"y\" <> ToString[i]], {i, nv}]}, SeedRandom[s];"
        "  {Table[Total[Table[RandomInteger[{-3, 3}] Times @@ (x^RandomInteger[{0, 3}, nv]), {RandomInteger[{2, 6}]}]], {ng}], x}]",
        NULL
    };
    for (int i = 0; defs[i]; i++) run_quiet(defs[i]);
}

static void test_three_paths_boolean(void) {
    const char* orders[] = { "DegreeReverseLexicographic", "Lexicographic", "DegreeLexicographic" };
    const char* meths[] = { "Automatic", "\"F4\"" };
    char buf[512];
    for (int n = 4; n <= 12; n += 4)
        for (int o = 0; o < 3; o++)
            for (int m = 0; m < 2; m++) {
                snprintf(buf, sizeof buf,
                         "With[{s = mqSys[%d, %d]}, GroebnerBasis[s[[1]], s[[2]], MonomialOrder -> %s, Modulus -> 2, Method -> %s]]",
                         n, n + o, orders[o], meths[m]);
                three_paths(buf, 1);
            }
    /* the unit ideal, and an inconsistent planted system */
    three_paths("GroebnerBasis[{x y + 1, x + y + 1, x^2 + x, y^2 + y}, {x, y}, Modulus -> 2]", 1);
    check_true("GroebnerBasis[{x y + 1, x + y + 1, x^2 + x, y^2 + y}, {x, y}, Modulus -> 2] === {1}");
    /* only the field equations: they are the basis */
    three_paths("GroebnerBasis[{x^2 + x, y^2 - y, 3 z^2 + z}, {x, y, z}, Modulus -> 2, Method -> \"F4\"]", 1);
    three_paths("GroebnerBasis[{x^2 + x, y^2 - y, 3 z^2 + z}, {x, y, z}, Modulus -> 2]", 0);   /* m <= n: the F5 hybrid */
    check_true("GroebnerBasis[{x^2 + x, y^2 - y, 3 z^2 + z}, {x, y, z}, Modulus -> 2] === {z + z^2, y + y^2, x + x^2}");
    /* powers in the other inputs fold (x^3 = x on the variety) */
    three_paths("GroebnerBasis[{x^3 y + z, y^2 z^4 + x + 1, x^2 + x, y^2 + y, z^2 + z}, {x, y, z}, Modulus -> 2]", 1);
    /* a variable the inputs do not use needs no field equation */
    three_paths("GroebnerBasis[{x y + 1, x^2 + x, y^2 + y}, {x, y, w}, Modulus -> 2, Method -> \"F4\"]", 1);
}

static void test_three_paths_general(void) {
    const char* orders[] = { "DegreeReverseLexicographic", "Lexicographic", "DegreeLexicographic" };
    char buf[512];
    for (int s = 1; s <= 24; s++) {
        snprintf(buf, sizeof buf,
                 "With[{s = gbRand[%d, %d, %d]}, GroebnerBasis[s[[1]], s[[2]], MonomialOrder -> %s, Modulus -> 2, Method -> %s]]",
                 2 + s % 4, 1 + s % 5, s, orders[s % 3], s % 2 ? "Automatic" : "\"F4\"");
        three_paths(buf, 0);
    }
    /* a missing field equation: the general path */
    three_paths("With[{s = mqSys[8, 3]}, GroebnerBasis[Drop[s[[1]], -1], s[[2]], Modulus -> 2]]", 0);
    /* a field equation of the wrong variable shape */
    three_paths("GroebnerBasis[{x y + 1, x^2 + y, y^2 + y}, {x, y}, Modulus -> 2]", 0);
    /* the benchmark families mod 2 (F5 hybrid, F4 hand-over) */
    three_paths("GroebnerBasis[{a+b+c+d+e+f, a b+b c+c d+d e+e f+f a, a b c+b c d+c d e+d e f+e f a+f a b,"
                " a b c d+b c d e+c d e f+d e f a+e f a b+f a b c, a b c d e+b c d e f+c d e f a+d e f a b+e f a b c+f a b c d,"
                " a b c d e f - 1}, {a, b, c, d, e, f}, Modulus -> 2, Method -> \"F4\"]", 0);
    three_paths("GroebnerBasis[{x0^2+2 x1^2+2 x2^2+2 x3^2+2 x4^2+2 x5^2-x0, 2 x0 x1+2 x1 x2+2 x2 x3+2 x3 x4+2 x4 x5-x1,"
                " 2 x0 x2+x1^2+2 x1 x3+2 x2 x4+2 x3 x5-x2, 2 x0 x3+2 x1 x2+2 x1 x4+2 x2 x5-x3,"
                " 2 x0 x4+2 x1 x3+2 x1 x5+x2^2-x4, x0+2 x1+2 x2+2 x3+2 x4+2 x5-1, x0 x1 x2 + x3 x4 x5 + 1},"
                " {x0, x1, x2, x3, x4, x5}, Modulus -> 2]", 0);
}

/* 64 variables run the boolean engine; 65 do not (one 64-bit word). */
static void test_wide_boolean(void) {
    run_quiet("wv = Table[Symbol[\"w\" <> ToString[i]], {i, 65}]");
    three_paths("GroebnerBasis[Join[{w1 w64 + w2, w3 w63 + w1 + 1, w32 w33 + w64}, Take[wv, 64]^2 + Take[wv, 64]],"
                " Take[wv, 64], Modulus -> 2]", 1);
    three_paths("GroebnerBasis[Join[{w1 w65 + w2, w3 w63 + w1 + 1, w32 w33 + w65}, wv^2 + wv], wv, Modulus -> 2]", 0);
    /* the bases agree with the "Buchberger" engine */
    check_true("GroebnerBasis[Join[{w1 w64 + w2, w3 w63 + w1 + 1, w32 w33 + w64}, Take[wv, 64]^2 + Take[wv, 64]], Take[wv, 64],"
               " Modulus -> 2] === GroebnerBasis[Join[{w1 w64 + w2, w3 w63 + w1 + 1, w32 w33 + w64}, Take[wv, 64]^2 + Take[wv, 64]],"
               " Take[wv, 64], Modulus -> 2, Method -> \"Buchberger\"]");
}

/* Against the independent Buchberger engine, every order. */
static void test_against_buchberger(void) {
    const char* orders[] = { "DegreeReverseLexicographic", "Lexicographic", "DegreeLexicographic" };
    char buf[768];
    for (int s = 1; s <= 6; s++)
        for (int o = 0; o < 3; o++) {
            snprintf(buf, sizeof buf,
                     "With[{s = mqSys[%d, %d]}, GroebnerBasis[s[[1]], s[[2]], MonomialOrder -> %s, Modulus -> 2] ==="
                     " GroebnerBasis[s[[1]], s[[2]], MonomialOrder -> %s, Modulus -> 2, Method -> \"Buchberger\"]]",
                     3 + s, 100 + s, orders[o], orders[o]);
            check_true(buf);
            if (o == 1) continue;       /* Lex: gbRand[4, 3, 205] takes > 20 s in every engine */
            snprintf(buf, sizeof buf,
                     "With[{s = gbRand[4, 3, %d]}, GroebnerBasis[s[[1]], s[[2]], MonomialOrder -> %s, Modulus -> 2] ==="
                     " GroebnerBasis[s[[1]], s[[2]], MonomialOrder -> %s, Modulus -> 2, Method -> \"Buchberger\"]]",
                     200 + s, orders[o], orders[o]);
            check_true(buf);
        }
}

/* One and four worker threads give the same bases on every path. */
static void test_threads(void) {
    const char* calls[] = {
        "With[{s = mqSys[14, 5]}, GroebnerBasis[s[[1]], s[[2]], Modulus -> 2]]",
        "With[{s = mqSys[14, 5]}, GroebnerBasis[Drop[s[[1]], -2], s[[2]], Modulus -> 2]]",
        "With[{s = gbRand[5, 4, 77]}, GroebnerBasis[s[[1]], s[[2]], Modulus -> 2, Method -> \"F4\"]]",
        NULL
    };
    for (int i = 0; calls[i]; i++) {
        mp_parallel_set_cap(1);
        char* a = eval_str(calls[i]);
        mp_parallel_set_cap(4);
        char* b = eval_str(calls[i]);
        set_mode("off");
        char* c = eval_str(calls[i]);
        set_mode(NULL);
        mp_parallel_set_cap(1);
        char* d = eval_str(calls[i]);
        ASSERT_STR_EQ(a, b);
        ASSERT_STR_EQ(a, c);
        ASSERT_STR_EQ(a, d);
        free(a); free(b); free(c); free(d);
    }
    mp_parallel_set_cap(0);
}

/* An abort inside either layer frees everything. */
static void assert_aborts_hold_nothing(const char* input) {
    char buf[1024];
    snprintf(buf, sizeof buf, "%s === $Aborted", input);
    check_true(buf);
    int64_t d = test_eval_live_delta(input, 16);
    if (d > 16384) {
        fprintf(stderr, "FAIL: %s holds %lld bytes after 16 aborts\n", input, (long long)d);
        abort();
    }
    assert_symbols_stable(input, 8);
}

static void test_abort(void) {
    run_quiet("abMQ = mqSys[18, 1]; abG = Drop[abMQ[[1]], -1]");
    run_quiet("Do[TimeConstrained[GroebnerBasis[abMQ[[1]], abMQ[[2]], Modulus -> 2], 0.01], {2}]");
    /* the boolean engine (mq18: tens of ms) */
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abMQ[[1]], abMQ[[2]], Modulus -> 2], 0.005]");
    /* the bit-matrix path inside F4 (a field equation missing) */
    assert_aborts_hold_nothing("TimeConstrained[GroebnerBasis[abG, abMQ[[2]], Modulus -> 2, Method -> \"F4\"], 0.01]");
    /* and a finished call still agrees after the aborts */
    three_paths("GroebnerBasis[abMQ[[1]], abMQ[[2]], Modulus -> 2]", 1);
}

int main(void) {
    symtab_init();
    core_init();
    alarm(900);
    test_mute_messages();
    define_systems();

    TEST(test_kernel_random);
    TEST(test_kernel_cap);
    TEST(test_three_paths_boolean);
    TEST(test_three_paths_general);
    TEST(test_wide_boolean);
    TEST(test_against_buchberger);
    TEST(test_threads);
    TEST(test_abort);

    printf("All GroebnerBasis GF(2) tests passed!\n");
    return 0;
}
