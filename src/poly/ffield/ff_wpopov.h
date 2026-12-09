/*
 * ff_wpopov.h -- shifted weak Popov forms of polynomial matrices over K[u]
 * (ffield library, src/poly/ffield/).
 *
 * Two kernels:
 *
 *  - ff_wpopov_gr: the reduction over any FLINT generic field K (gr_ctx), one
 *    pair of rows at a time.  It is the package's reducedRows /
 *    normalizeAtInfinity step sequence (src/internal/trager/Jacobian.m,
 *    Normalize.m) and the body of FLINT`PolynomialWeakPopovForm: while two
 *    rows share a leading column, take the FIRST such pair (i < j in
 *    lexicographic order) and cancel the leading term of the row of greater
 *    key by f u^s times the other.  The key of entry j is
 *    scale deg(e_j) + shift_j, the leading column the first column of
 *    greatest key.  The form is not unique; following one fixed sequence
 *    makes the result a function of the input.
 *
 *  - ff_wpopov_modular: the SAME form (the same step sequence) over
 *    K = Q[t]/(mu) or Q, from images over the finite fields F_p[t]/(f),
 *    combined by the certified multi-modular driver (ff_modular.h).  Over a
 *    number field the direct reduction is dominated by the heights of the
 *    input: the Hermite forms of the Trager general-curve ideals carry
 *    coefficients of 400-900 digits over Q(3^(1/3), ...) while their weak
 *    Popov forms have coefficients below 100 digits, and a 6 x 6 form of
 *    degree 16 took 148 s (nested_17-iv, normalizeAtInfinity).  The number of
 *    primes follows the height of the RESULT.
 *
 * Scope of the modular kernel: a square input that is upper triangular with
 * nonzero diagonal (a Hermite form, as every ideal basis of the Trager
 * package is), scale 1.  Anything else declines (the caller reduces
 * directly).
 *
 * The certificate.  Write L(X) for the K[u]-row module of X, M the input,
 * R the candidate, n the size, and key_i the shifted degree of row i of R.
 *   (a) R is in weak Popov form for the shift: its rows have pairwise distinct
 *       leading columns, with the keys and columns of the image profile.  The
 *       leading matrix of R x^shift is then a permuted triangular matrix with
 *       nonzero diagonal, so R is row reduced and
 *           deg det R = Sum_i key_i - Sum_j shift_j;
 *   (b) every row of R lies in L(M): back substitution through the triangular
 *       M leaves no remainder.  So R = U M with U polynomial;
 *   (c) deg det R = Sum_j deg M_jj = deg det M.
 * By (b) det R = det U det M, and by (c) det U is a nonzero constant: U is
 * unimodular and L(R) = L(M).  With (a), R is a weak Popov form of the input
 * module, which is all a caller may rely on (row degrees, leading vectors,
 * the module).  On good primes the images are the images of the direct
 * reduction's own result, so the reconstruction IS that result.  A candidate
 * failing a check is discarded; past the prime budget the kernel declines.
 *
 * Without FLINT nothing is declared; callers are compiled under USE_FLINT.
 */
#ifndef FF_WPOPOV_H
#define FF_WPOPOV_H

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/fmpq_poly.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>
#include "ff_modular.h"

/* The weak Popov form of the r x c matrix e (row-major gr_poly entries over
 * K), in place, by the fixed pair sequence above.  Returns 1, or 0 past `cap`
 * steps, on a key difference not divisible by scale, or on a FLINT failure
 * (e is then partly reduced). */
int ff_wpopov_gr(gr_poly_struct* e, slong r, slong c, slong scale, const slong* shift,
                 slong cap, gr_ctx_t K);

/* The leading column of row i of the r x c matrix e (-1 for a zero row), its
 * key in *key. */
slong ff_wpopov_lead(const gr_poly_struct* e, slong c, slong i, slong scale,
                     const slong* shift, slong* key);

/* The weak Popov form R (n*n entries, row-major, initialised by the caller) of
 * the n x n upper triangular matrix M (nonzero diagonal) over K = Q[t]/(mu),
 * mu monic irreducible over Q, or K = Q when mu is NULL; shift 1 scale.
 * Returns 1 with R certified (see above), 0 to decline.  stats may be NULL;
 * the prime budget is ff_mm_set_max_primes. */
int ff_wpopov_modular(ff_qtpoly_struct* R, const ff_qtpoly_struct* M, slong n,
                      const slong* shift, slong cap, const fmpq_poly_struct* mu,
                      ff_mm_stats* stats);

/* One row of that form: the first row v (index *index, from 0) whose key is
 * at most `bound`, as the images show it (v has n entries, initialised by the
 * caller).  Only that row is reconstructed, so the number of primes follows
 * ITS height: on nested_17-iv the regular row of a 6 x 6 form has 19-digit
 * coefficients while the other rows reach 24690 digits (988 s directly).
 * Certificate: v is nonzero, has the images' leading column and key, key <=
 * bound, and lies in L(M) (back substitution).  With M a Hermite basis of an
 * ideal I on an integral basis and bound = deg den, v/den is then an element
 * of I with no pole at infinity: the degree-0 divisor of I is principal and
 * v/den generates it (src/internal/trager/PrincipalGen.m).  Returns 1, or 0
 * to decline (also when the images show no such row). */
int ff_wpopov_row_modular(ff_qtpoly_struct* v, slong* index, const ff_qtpoly_struct* M, slong n,
                          const slong* shift, slong cap, slong bound,
                          const fmpq_poly_struct* mu, ff_mm_stats* stats);

/* The least power I^N, Nmin <= N <= Nmax (Nmin >= 2), of the ideal I with
 * Hermite basis M (inputs 0 .. n*n-1 of `in`, upper triangular, nonzero
 * diagonal) whose Hermite form has a row of key <= N degden in its weak Popov
 * form, and that row (v, n entries).  The algebra is given by structure
 * constants w_i w_j = Sum_q in[n*n + q] w_{tk[q]}, q over [off[i n + j],
 * off[i n + j + 1]).  Neither HNF(I^N) nor its form is computed over K: the
 * search runs over one residue field at each of two primes (they must agree),
 * and v is reconstructed from images of the chain I -> HNF(I^N) -> weak Popov
 * form -> row, which commutes with reduction at all but finitely many primes
 * (canonical Hermite forms, the fixed step sequence).  Returns 1 with
 * *Nout = N and v, or *Nout = 0 when neither prime shows such an N; 0 to
 * decline.
 *
 * NOT A CERTIFICATE.  v is checked only for being nonzero, regular (key <=
 * N degden) and in L(M) (I^N lies in I).  The caller must verify whatever
 * it builds from v (the Trager package checks the logarithmic part exactly,
 * and reruns without this shortcut when that check fails), and must not read
 * *Nout = 0 as a proof that no power is principal. */
int ff_wpopov_power_row(ff_qtpoly_struct* v, slong* Nout, const ff_qtpoly_struct* in,
                        slong n, slong nterms, const slong* off, const slong* tk,
                        slong Nmin, slong Nmax, const slong* shift, slong cap, slong degden,
                        const fmpq_poly_struct* mu, ff_mm_stats* stats);

/* The keys (shifted row degrees, scale 1) of a weak Popov form of M modulo
 * one prime P = (p, f) of K = Q[t]/(mu) (K = Q when mu is NULL): M is n x n
 * upper triangular, every entry and den P-integral, and the leading
 * coefficients of the diagonal of M and of den units at P.  The prime is
 * chosen here (*pout = p; f the factor of mu mod p of least degree).
 * Returns 0 when M is out of scope or no prime among the first 20 qualifies.
 *
 * What it certifies (principalGenerator, src/internal/trager/PrincipalGen.m):
 * if a nonzero v in L(M) has deg v_j + shift_j <= deg den for every j, then
 * so has some nonzero element of L(M mod P).  Scale v to be primitive at P
 * (O_P is a DVR, mu being squarefree mod p); c = v M^-1 satisfies
 * c det M = v adj M, integral at P, and det M has a unit leading coefficient,
 * so c is integral by Gauss's lemma; then v mod P = (c mod P)(M mod P) is
 * nonzero with no larger degrees, and den keeps its degree.  The keys of a
 * reduced basis decide that existence (predictable degrees): when every key
 * exceeds deg den over F_P, no such v exists over K. */
int ff_wpopov_keys_modp(slong* keys, ulong* pout, const ff_qtpoly_struct* M, slong n,
                        const slong* shift, slong cap, const ff_qtpoly_struct* den,
                        const fmpq_poly_struct* mu);

#endif /* USE_FLINT */
#endif /* FF_WPOPOV_H */
