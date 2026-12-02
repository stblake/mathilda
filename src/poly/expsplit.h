#ifndef EXPSPLIT_H
#define EXPSPLIT_H

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>

/* Powers with a symbolic exponent as polynomial generators (expsplit.c):
 * b^(n + k t) reads as b^n (b^t)^k, as the reference reads it. */
typedef struct {
    Expr** base;   /* b */
    Expr** term;   /* t */
    Expr** sym;    /* the private symbol standing for b^t */
    size_t n, cap;
    unsigned level; /* nesting level of the generator names; 0 = not chosen */
    /* expsplit_abstract_field only (NULL / 0 otherwise): the common
     * denominators of the rational exponent coefficients, and the pass */
    struct ExpSplitDen* den;
    int den_mode;   /* 1 = record denominators, 2 = apply them */
} ExpSplitTab;

/* e with every splittable power rewritten over private generator symbols
 * (evaluated), or NULL when e has none.  Fills t. */
Expr* expsplit_abstract(const Expr* e, ExpSplitTab* t);

/* As expsplit_abstract, but only powers with a numeric base (2^t, (1/3)^t)
 * become generators; x^t and (la^2)^t stay whole. */
Expr* expsplit_abstract_numeric(const Expr* e, ExpSplitTab* t);
/* Every power with a symbolic exponent, a lone (c + d)^n included. */
Expr* expsplit_abstract_all(const Expr* e, ExpSplitTab* t);
/* As expsplit_abstract_all, but for a field engine that takes the generators
 * as INDEPENDENT indeterminates: the rational coefficients of one monomial m
 * of one base b share the generator b^(m/L), L the lcm of their
 * denominators, so E^x and E^(x/2) are g^2 and g (b^(k m/L) = (b^(m/L))^k
 * for every integer k), and a numeric coefficient is distributed over a sum
 * first (E^((1 + x)/2) is E^(1/2) g).  A pair that still shares a monomial
 * (an I-rational or irrational coefficient) is caught by expsplit_dependent. */
Expr* expsplit_abstract_field(const Expr* e, ExpSplitTab* t);

/* Map the generators back (K^k -> b^(k t)); consumes e, evaluates. */
Expr* expsplit_restore(Expr* e, const ExpSplitTab* t);

/* Are two of t's generators multiplicatively dependent: one base, exponent
 * terms sharing a monomial with a rational (or I-rational) ratio?  A rational
 * non-integer coefficient keeps its term whole, so E^x and E^(x/2) (or
 * E^((1 + x)/2)) become two generators g1, g2 with g2^2 = E^(..) g1 -- a
 * relation that an engine treating them as independent indeterminates
 * cannot see.  Such an engine must decline: over independent indeterminates
 * a nonzero element can be a hidden zero, and dividing by it (a dual form
 * 1/canonical(1/r), a rationalised denominator) proves a false 0.
 * Conservative: an irrational or mixed complex coefficient counts as
 * dependent on any term with the same monomial. */
bool  expsplit_dependent(const ExpSplitTab* t);

/* Index of generator symbol e in t, or -1; and the generator b^t itself. */
int   expsplit_index(const ExpSplitTab* t, const Expr* e);
Expr* expsplit_generator(const ExpSplitTab* t, size_t i);

void expsplit_free(ExpSplitTab* t);

#endif
