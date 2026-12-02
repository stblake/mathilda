/* groebnerbasis.h
 *
 * Mathilda's `GroebnerBasis` builtin.  See groebner.h for the underlying
 * Buchberger machinery; this file owns only the user-facing entry point
 * and the symbol-table wiring.
 */
#ifndef GROEBNERBASIS_H
#define GROEBNERBASIS_H

#include <stdbool.h>

#include "expr.h"

/* The Groebner engine a call selects (Method -> ...), shared by
 * GroebnerBasis and Eliminate (one vocabulary, one meaning). */
typedef enum {
    GB_METHOD_AUTOMATIC = 0,        /* Automatic (default): F4 at each prime of
                                       the GF(p) and multi-modular routes,
                                       Buchberger elsewhere */
    GB_METHOD_BUCHBERGER,           /* "Buchberger": F4 switched off */
    GB_METHOD_F4,                   /* "F4": the modular routes forced */
    GB_METHOD_F5,                   /* "F5": the modular routes forced, the
                                       signature-based engine (gb_f5.c) at
                                       every prime */
    GB_METHOD_WALK                  /* "GroebnerWalk" */
} GBMethod;

/* Parse a Method value: Automatic, "Buchberger", "F4", "F5",
 * "GroebnerWalk" or the symbol GroebnerWalk.  false (out untouched) for any
 * other value. */
bool gb_method_parse(const Expr* val, GBMethod* out);

/* Bracket one basis computation with the engine selection of m: the nesting
 * counters gb_flint.c / gb_f4.c / gb_f5.c consult (all registered with the
 * TimeConstrained unwind).  gb_method_leave returns false when m is "F4" or
 * "F5" and that engine produced no basis during the bracket -- an order,
 * domain or form it does not cover, computed by Buchberger instead -- so the
 * caller can say so.  A token carries the state between the two. */
typedef struct { GBMethod m; long f4_hits0, f5_hits0; } GBMethodToken;
void gb_method_enter(GBMethod m, GBMethodToken* tok);
bool gb_method_leave(const GBMethodToken* tok);

/* `GroebnerBasis[polys, vars]` or `GroebnerBasis[polys, mainVars, elimVars]`
 * with optional trailing Rule[] options.  Returns a fresh `List[...]` of
 * polynomial Expr* on success, or NULL when the input does not satisfy
 * the polynomial-over-Q contract (non-polynomial substructure, bad
 * arity, ...).  Takes ownership of `res` per the standard builtin
 * contract. */
Expr* builtin_groebner_basis(Expr* res);

/* Register the builtin, attach the Protected attribute, and install
 * the docstring placeholder. */
void groebner_init(void);

#endif /* GROEBNERBASIS_H */
