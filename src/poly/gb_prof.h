/* gb_prof.h -- the GroebnerBasis phase profile (MATHILDA_GB_PROFILE).
 *
 * MATHILDA_GB_PROFILE=1 prints, on stderr after each outermost GroebnerBasis
 * call, where the call's wall time went: an EXCLUSIVE phase table (every
 * instant of the call is charged to exactly one phase), the matrix and
 * monomial-table counts of the GF(p) engines, and for the multimodular lift
 * over Q the primes it used against the number the final coefficients need.
 * MATHILDA_GB_PROFILE=2 also prints one line per F4 round / F5 batch.
 *
 * Phases are switched, not nested: gbp_switch(ph) charges the time since the
 * last switch to the current phase, makes ph current and returns the phase it
 * replaced, which the caller restores with a second gbp_switch.  So a phase
 * entered inside another (the input conversion inside a Q image inside the
 * lift) is subtracted from the outer one automatically.
 *
 * Cost when off: one load and one predictable branch per switch (the
 * switches sit at phase boundaries, at most one per matrix row).  When on,
 * each switch reads the monotonic clock (~25 ns).  The counters are plain
 * globals, so the profile turns itself off (with a note) when the call could
 * use worker threads: run it with MATHILDA_MP_THREADS=1. */
#ifndef GB_PROF_H
#define GB_PROF_H

#include <stdint.h>

typedef enum {
    GBP_OTHER = 0,      /* the builtin's own work: options, variables, dispatch */
    GBP_EXPR_IN,        /* Expr -> GBPoly: normalise_polynomial + gb_from_expr */
    GBP_EXPR_OUT,       /* GBPoly -> Expr: the output list */
    GBP_CONV,           /* FLINT polynomials (nmod/fmpz_mpoly) <-> the engines' monomial table */
    GBP_CONV_GB,        /* GBPoly (mpq coefficients, int exponents) <-> FLINT polynomials */
    GBP_PAIRS,          /* pair selection, Gebauer-Moeller update, F5 criteria */
    GBP_SYM_PROD,       /* rows' monomials: multiplier x element, interned in the table */
    GBP_SYM_SEARCH,     /* reducer search (divisibility over the basis) */
    GBP_SYM_OTHER,      /* the rest of symbolic preprocessing (S-row halves, bookkeeping) */
    GBP_ASSEMBLY,       /* column sort, Faugere-Lachartre split, column indices; F5 row sort */
    GBP_RED_SPARSE,     /* sparse elimination: F4 phase 1 (S-rows by the known pivots, A/B); F5 batches */
    GBP_RED_DENSE,      /* F4 phase 2: the D rows echelonised (dense kernel, or sparse when it declines) */
    GBP_ECHELON,        /* F4: the round's reduced echelon form (back-substitution) */
    GBP_ADD,            /* new elements into the basis (pairs excluded) */
    GBP_CLEANUP,        /* freeing a round's matrix */
    GBP_FINISH,         /* minimal basis + final interreduction */
    GBP_FGLM,           /* FGLM over GF(p): staircase, multiplication matrices, change of order */
    GBP_Q_DIRECT,       /* the budgeted fraction-free run over Q before the lift */
    GBP_Q_CRT,          /* CRT merge of one image */
    GBP_Q_RR,           /* rational reconstruction of a candidate */
    GBP_Q_CHECK,        /* candidate mod the next prime == that prime's image */
    GBP_Q_VERIFY,       /* certificates (a)/(b) (unproven: (b), inputs reduce to 0 over Q) */
    GBP_Q_HILBERT,      /* certificate (c): Hilbert numerators */
    GBP_Q_SHAPEQ,       /* Lex shape route: the output quotients x_i = A_i / B mod H over Q */
    GBP_Q_OTHER,        /* the rest of the Q routes (lift bookkeeping, homogenised route) */
    GBP_CENSUS,         /* the profiler's own row census (MATHILDA_GB_PROFILE=3) */
    GBP_N
} GbpPhase;

/* Counters (summed over the call). */
typedef enum {
    GBC_ROUNDS = 0,     /* F4 rounds */
    GBC_BATCHES,        /* F5 matrices */
    GBC_SROWS,          /* rows to be reduced (F4 S-rows past the pivots; F5 S-rows) */
    GBC_RROWS,          /* reducer (pivot) rows */
    GBC_ZERO,           /* rows that reduced to zero */
    GBC_DROWS,          /* F4: S-rows left nonzero after phase 1 (the D block) */
    GBC_NEW,            /* new basis elements */
    GBC_COLS,           /* matrix columns (summed over matrices) */
    GBC_NNZ,            /* entries of all rows built (summed) */
    GBC_PRODUCTS,       /* monomial products interned (row terms built) */
    GBC_DENSE_RUNS,     /* rounds whose D block ran dense */
    GBC_TABLE,          /* largest monomial table seen (entries) */
    GBC_TABLE_NV,       /* its number of variables */
    GBC_PROBE_SUM,      /* sum over table entries of their displacement + 1 (largest table) */
    GBC_MAXCOLS,        /* largest matrix: columns */
    GBC_MAXROWS,        /* largest matrix: rows */
    GBC_IMAGES,         /* GF(p) images computed by the Q routes */
    GBC_IMAGE_NS,       /* their wall time, ns (inclusive) */
    GBC_IMAGE_MIN_NS,   /* the cheapest image, ns */
    GBC_PRIMES_CRT,     /* primes merged into the CRT */
    GBC_M_BITS,         /* bits of the CRT modulus when the lift finished */
    GBC_COEF_BITS,      /* largest coefficient of the lifted basis (primitive, bits) */
    GBC_RR_NEED_BITS,   /* modulus bits the reconstruction of that basis needs (2b + 2) */
    GBC_PRIME_BITS,     /* bits of the primes */
    GBC_LIFT_ELEMS,     /* elements of the lifted basis */
    GBC_LIFT_TERMS,     /* their terms */
    GBC_OUT_ELEMS,      /* elements of the returned basis */
    GBC_OUT_TERMS,      /* their terms */
    GBC_CENSUS_ROWS,    /* census (=3): rows built from a multiplier (u != 1) */
    GBC_CENSUS_TERMS,   /*   their terms */
    GBC_CENSUS_EXACT,   /*   rows whose (element, multiplier) was built before in the run */
    GBC_CENSUS_EXACT_TERMS,
    GBC_CENSUS_DIV,     /*   rows u g with an earlier row t g, t | u, t != u (Simplify candidates) */
    GBC_CENSUS_DIV_TERMS,
    GBC_IMG_LEARNED,    /* Q images that learned F4's trace */
    GBC_IMG_LEARN_NS,   /*   their wall time, ns */
    GBC_IMG_REPLAYED,   /* Q images replayed from it */
    GBC_IMG_REPLAY_NS,  /*   their wall time, ns */
    GBC_IMG_MISSED,     /* replays whose predictions failed (recomputed from scratch) */
    GBC_TRACE_BYTES,    /* the largest trace learned */
    GBC_RR_TRIES,       /* full rational reconstructions attempted */
    GBC_RR_SKIPS,       /* skipped because a sampled coefficient failed */
    GBC_TABLE_WORDS,    /* the largest table's words per monomial (gb_mons.h) */
    GBC_TABLE_BITS,     /*   and its lane width in bits */
    GBC_WIDEN,          /* monomial tables widened to a wider lane format */
    GBC_APPLY,          /* pivot rows applied to a row being reduced (gb_mat_reduce; not
                         * F4's dense D block) */
    GBC_MADD,           /*   their multiply-adds (entries past the leading one) */
    GBC_REUSE_HITS,     /* row reuse (G3.2): rows whose monomials were read back from the cache */
    GBC_REUSE_KEPT,     /*   rows kept in it */
    GBC_REUSE_BYTES,    /*   the most memory it held */
    GBC_N
} GbpCounter;

extern int gbp_on;                      /* the MATHILDA_GB_PROFILE level while a profiled call runs, else 0 */
extern int64_t gbp_cnt[GBC_N];

int gbp_switch_slow(int ph);
/* Make ph the current phase; the previous one is returned (restore it). */
static inline int gbp_switch(int ph) { return gbp_on ? gbp_switch_slow(ph) : 0; }
#define GBP_COUNT(c, x) do { if (gbp_on) gbp_cnt[(c)] += (int64_t)(x); } while (0)

/* The call's start and end (groebnerbasis.c: the outermost builtin call
 * only; nested calls are folded into it). */
void gbp_begin(void);
void gbp_end(void);
/* gbp_begin/gbp_end's nesting depth, for tc_register_unwind_counter: a
 * timeout's jump skips gbp_end and would leave it raised for the session. */
int* gbp_depth_counter(void);
/* The monotonic clock in ns (for inclusive spans). */
int64_t gbp_now_ns(void);
/* A per-round line (MATHILDA_GB_PROFILE=2). */
static inline int gbp_verbose(void) { return gbp_on >= 2; }

/* The row census (MATHILDA_GB_PROFILE=3; its cost is charged to GBP_CENSUS):
 * for each row u g an engine builds, were (g, u) or (g, t) with t | u built
 * earlier in the same engine run?  That sizes row reuse.  gbp_census_list(g)
 * is the list of multipliers (monomial ids) seen with element key g >= 0;
 * gbp_census_reset() starts a run (ids are per monomial table). */
static inline int gbp_census(void) { return gbp_on >= 3; }
typedef struct { int64_t* m; int64_t n, c; } GbpList;
GbpList* gbp_census_list(int64_t g);
void gbp_census_reset(void);

#endif /* GB_PROF_H */
