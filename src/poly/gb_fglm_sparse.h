/* gb_fglm_sparse.h -- sparse FGLM mod p for an ideal in shape position
 * (G3.7; gb_fglm_sparse.c).
 *
 * The change of order of gb_flint.c (gf_fglm_mod) is dense: every standard
 * monomial's normal form is a D-vector reduced against the accepted ones,
 * O(n D^3).  When the reduced Lex basis is in SHAPE POSITION,
 *
 *      h(w),  x_i - g_i(w)   (i < n - 1),   w the last variable, deg h = D,
 *
 * it follows from the sequence a_j = r . T^j e_1 alone (Faugere-Mou): T the
 * matrix of multiplication by w on the D standard monomials of the DRL basis,
 * e_1 the class of 1, r a pseudo-random vector.  h is the minimal polynomial
 * of the sequence (Berlekamp-Massey on 2D terms), and g_i = N_i / N_0 mod h
 * with N_0 and N_i the numerators of the generating series of a_j and of
 * b_ij = r . T^j NF(x_i).  T is mostly shifts -- NF(w b) is another standard
 * monomial for most b -- so only its dense columns are stored, and the 2D
 * products cost O(nd D) each (nd dense columns), against O(D^2) and an
 * elimination per step in the dense run.
 *
 * Exact, not probabilistic: the minimal polynomial of the sequence divides
 * that of e_1 under T, whose degree is at most D; when Berlekamp-Massey
 * returns degree D, it IS that minimal polynomial, 1, w, ..., w^(D-1) are a
 * basis of the quotient (shape position), and h, g_i are the unique reduced
 * Lex basis mod p -- what the dense run returns.  Anything else (an ideal not
 * in shape position, an unlucky r, which over a small field is common)
 * declines, and the caller runs the dense FGLM.  So the result never depends
 * on r, only whether the fast path was taken.
 *
 * MATHILDA_GB_SPARSEFGLM=off makes gb_fglm_sparse_enabled() 0 (A/B).
 */
#ifndef GB_FGLM_SPARSE_H
#define GB_FGLM_SPARSE_H

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/nmod.h>

/* The multiplication matrix by w, column c = NF(w b_c) on the D standard
 * monomials: src[c] >= 0 when NF(w b_c) is the standard monomial b_src[c]
 * (a shift), else src[c] = -1 - k and the column is dense + k D. */
typedef struct {
    slong D;
    slong* src;
    ulong* dense;
    slong nd;
} GbSparseMul;

/* 1 unless MATHILDA_GB_SPARSEFGLM=off (read once) or the tests turned the
 * path off (gb_fglm_sparse_set). */
int gb_fglm_sparse_enabled(void);
/* Tests: on = 0/1 forces the path off/on (-1: back to the environment);
 * returns the number of shape bases the path has produced so far. */
long gb_fglm_sparse_set(int on);
/* Tests: the number of calls that declined (not shape position, an unlucky
 * vector, or the early stop of the sequence). */
long gb_fglm_sparse_declines(void);

/* The shape-position Lex basis mod p (p = mod.n prime).  T: multiplication
 * by w; one_idx: the index of the standard monomial 1; nx = n - 1 other
 * variables, x_i's normal form either the standard monomial xs[i] >= 0 or
 * the dense vector xv + i D (xs[i] < 0).  seed varies the vector r.
 * Out on 1: hc[j] (j < D) with w^D = sum hc[j] w^j, gc[i D + j] with
 * x_i = sum gc[i D + j] w^j.  Returns 1, 0 to decline (not shape position
 * or an unlucky r: run the dense FGLM), -1 when the deadline passed. */
int gb_fglm_sparse_shape(const GbSparseMul* T, slong one_idx, slong nx, const slong* xs,
                         const ulong* xv, nmod_t mod, ulong seed, ulong* hc, ulong* gc);

#endif /* USE_FLINT */
#endif /* GB_FGLM_SPARSE_H */
