/* nsolve_polyhedral.h -- polyhedral (BKK) homotopy for square polynomial
 * systems: mixed volume by mixed-cell enumeration on a random lifting,
 * binomial start systems solved through a Hermite normal form, and
 * two-stage path tracking (the lifted homotopy to a random-coefficient
 * system with the same supports, then a gamma-trick coefficient homotopy to
 * the target).  See nsolve_polyhedral.c for the algorithm and the
 * completeness argument.
 *
 * Used by nsolve_polynomial_system() (nsolve_system.c) for square systems
 * with solutions at infinity, where the Bezout number overcounts and the
 * total-degree homotopy does not apply; the certified Groebner/eigenvalue
 * engine stays the fallback whenever this engine cannot prove its answer
 * complete.
 */
#ifndef MATHILDA_NSOLVE_POLYHEDRAL_H
#define MATHILDA_NSOLVE_POLYHEDRAL_H

#include <stdint.h>
#include "poly/groebner.h"

/* Outcome of nsph_solve. */
enum {
    NSPH_NONE = 0,        /* not run                                          */
    NSPH_COMPLETE,        /* every root found and proved complete             */
    NSPH_SHORT,           /* fewer distinct nonsingular endpoints than the
                             bound (deficient system, multiple roots, a
                             positive-dimensional set, or failed paths)       */
    NSPH_ZERO_BOUND,      /* the bound is 0: nothing can be concluded about
                             a possibly positive-dimensional solution set     */
    NSPH_TIMEOUT,         /* TimeConstrained / MemoryConstrained / abort      */
    NSPH_DECLINED,        /* outside the engine's envelope (non-finite
                             coefficients, a count past int64)                */
    NSPH_NO_GAIN          /* MV >= the given Bezout number: the total-degree
                             homotopy tracks no more paths (nothing tracked)  */
};

/* Statistics of the most recent nsph_solve on this thread (tests and the
 * engine-selection measurements read them). */
typedef struct {
    int64_t mixed_volume;  /* the root-count bound tracked (-1 when unknown) */
    int     affine;        /* 1: Li-Wang shift (count in C^n); 0: torus count */
    int64_t cells;         /* mixed cells of the final lifting                */
    int     relifts;       /* liftings discarded as degenerate                */
    int64_t lps;           /* feasibility LPs solved in the enumeration       */
    int64_t paths;         /* paths tracked (both stages, retracks included)  */
    int64_t distinct;      /* distinct verified endpoints                     */
    int     outcome;       /* NSPH_*                                          */
    double  t_cells;       /* seconds in the mixed-cell enumeration           */
    double  t_track;       /* seconds in start systems + tracking + polish    */
} NsphStats;

/* The mixed volume of the supports of F[0..n-1] (n polynomials in n
 * variables; only their exponents are used), with the origin added to every
 * support when `augment` is nonzero (the Li-Wang stable count in C^n).
 * Returns -1 on timeout or when the volume does not fit an int64. */
int64_t nsph_mixed_volume(GBPoly* const* F, int n, int augment, uint64_t seed);

/* Every isolated solution of the square system F (n polynomials in n
 * variables, rational coefficients), when this engine can prove the list
 * complete.  Returns 1 with *roots_out a malloc'd array of (*nroots_out) x n
 * complex coordinates stored as re/im pairs (root k, coordinate i at
 * 2 (k n + i)), each polished by Newton on F in double precision and
 * pairwise distinct at relative distance > same_tol; 0 when completeness is
 * not established (the caller falls back); -1 on timeout.  `st` is the
 * caller's random stream (lifting, coefficients, gamma).  When the mixed
 * volume is not below `bezout` nothing is tracked (outcome NSPH_NO_GAIN). */
int nsph_solve(GBPoly* const* F, int n, uint64_t* st, double same_tol, int64_t bezout,
               double** roots_out, int* nroots_out);

/* Statistics of the last nsph_solve. */
void nsph_last_stats(NsphStats* out);

#endif /* MATHILDA_NSOLVE_POLYHEDRAL_H */
