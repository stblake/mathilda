/* linalg_mod.h - exact linear algebra over Z/p for the Modulus -> p option
 * of Det, Inverse, NullSpace, RowReduce and LinearSolve (see linalg_mod.c). */
#ifndef LINALG_MOD_H
#define LINALG_MOD_H

#include "expr.h"
#include <stdint.h>

/* Largest modulus handled. With FLINT, residue products go through
 * n_mulmod2 and any p below 2^63 works; without it the product of two residues
 * must fit an int64_t. */
#ifdef USE_FLINT
#define LINALG_MOD_MAX INT64_MAX
#else
#define LINALG_MOD_MAX INT64_C(2147483647)
#endif

/* Classify one option argument.
 *   0   opt is not a Modulus rule (the caller parses it as something else);
 *   1   opt is Modulus -> p with 0 <= p <= LINALG_MOD_MAX (*p set; p == 0 is
 *       the ordinary field, i.e. no modulus);
 *  -1   opt is Modulus -> v with any other v: the call stays unevaluated. */
int linalg_mod_parse_option(const Expr* opt, int64_t* p);

/* Each returns a fresh result, or NULL (call left unevaluated) when an entry
 * is not an integer or a rational with a denominator invertible mod p. p >= 2.
 * `m` is borrowed. */
Expr* linalg_mod_det(Expr* m, int64_t p);
Expr* linalg_mod_inverse(Expr* m, int64_t p);  /* Inverse::sing if singular  */
Expr* linalg_mod_nullspace(Expr* m, int64_t p);
Expr* linalg_mod_rowreduce(Expr* m, int64_t p, const char* head);
Expr* linalg_mod_linearsolve(Expr* m, Expr* b, int64_t p);  /* ::nosol if none */

#endif /* LINALG_MOD_H */
