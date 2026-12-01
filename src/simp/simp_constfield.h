/* simp_constfield.h -- the number field of an expression's constant algebraic
 * numbers, built exactly as a tower, for Simplify.
 *
 * An antiderivative's constants are routinely large nested radicals,
 *
 *     Sqrt[A + 2 Sqrt[B]/C],  B = 571744627280328960 + ... + (23 + 17 Sqrt[2])^3,
 *
 * that all lie in a small field (here Q(Sqrt[2], Sqrt[1 + Sqrt[2]], 2^(1/4),
 * Sqrt[3]), degree 16).  The qqbar primitive-element search the rest of the
 * system builds such a field with composes a resultant per atom over the WHOLE
 * expression tree of the atom; on these it gives up after seconds.  This
 * module builds the field one atom at a time, inner atoms first, entirely in
 * exact arithmetic over the field built so far:
 *
 *   - an atom is a root of a polynomial F over the current field K = Q(theta):
 *     y^q - rho for a radical rho^(1/q) (rho the radicand's value in K, by
 *     field arithmetic -- never the radicand's tree), the polynomial of a Root
 *     object, y^2 + 1 for I;
 *   - F is factored over K by Trager's norm method: the characteristic
 *     polynomial of y + s theta on K[y]/(F) (squarefree for a small shift s)
 *     is factored over Z, and the factor that vanishes at the atom's value
 *     (decided on rigorous ball enclosures, the principal branch, never a
 *     float threshold) gives the irreducible factor h of F that the atom is a
 *     root of: gcd over K;
 *   - deg h = 1: the atom IS an element of K (a denesting, certified by the
 *     exact factorisation), its image read off h;
 *   - deg h > 1: the atom is a new generator, K(atom) = K[y]/(h), with the
 *     primitive element y + s theta (its minimal polynomial is the factor
 *     above) and theta, y written in it by one linear solve.
 *
 * Every constant of the expression is then an element of the final field, with
 * exact coordinates, and is written back over the tower basis of the
 * generators (products g1^e1 ... gk^ek, e_i below g_i's degree over the field
 * before it): radicals of rationals and the nested radicals that did not
 * denest, simplest first.
 *
 * All entries decline (NULL / false) when FLINT is compiled out. */
#ifndef SIMP_CONSTFIELD_H
#define SIMP_CONSTFIELD_H

#include <stdbool.h>
#include "expr.h"
#include "nfrat.h"

typedef struct CfField CfField;

/* The field of every constant algebraic atom of `e` (radicals of constants,
 * nested to any depth, I, Root objects, AlgebraicNumber), wherever it occurs.
 * NULL to decline: no atom, a constant the field arithmetic does not read
 * (Pi, Sqrt[Pi]), an atom whose principal branch the enclosures could not
 * decide, a field degree above the engines' cap (64), or FLINT compiled out.
 * Memoised by atom set. */
CfField* cf_field_build(const Expr* e);
void     cf_field_free(CfField* F);

/* The field as nfrat's caller-supplied field (nfrat.h).  Borrowed from F. */
const NfratField* cf_field_nfrat(CfField* F);

/* [K : Q]. */
long cf_field_degree(const CfField* F);

/* The value of the constant `c` in K, written over the tower basis (evaluated);
 * NULL when c is not an exact constant of the field. */
Expr* cf_field_render(CfField* F, const Expr* c);

/* `e` with every maximal constant subexpression that holds an algebraic atom
 * replaced by its rendering in the tower basis, where that scores strictly
 * lower under `complexity` (NULL: the default).  Evaluated; never NULL. */
Expr* cf_field_tidy(CfField* F, const Expr* e, const Expr* complexity);

/* `e` with the constants inside every radicand that has a symbol written over
 * the tower basis (all of them, whatever their size): equal radicands then
 * have equal spellings (the basis coordinates are unique), which is how the
 * radical function field identifies its generators.  Evaluated. */
Expr* cf_field_canon_radicands(CfField* F, const Expr* e);

/* AlgebraicNumber[g, {c0, ..}] -> c0 + c1 g + ... throughout `e` (unevaluated
 * spelling, evaluated by the caller): the engines downstream read radicals and
 * Root objects, not AlgebraicNumber. */
Expr* cf_expand_algebraic_numbers(const Expr* e);

/* Does `e` hold a constant radical whose radicand itself carries a radical, a
 * Root or an AlgebraicNumber (the class the tower is for)?  One linear walk. */
bool cf_has_nested_constant(const Expr* e);

/* Does `e` hold a constant Root object (Root[2 - 2 #1^3 + #1^6 &, 3])?  The
 * qqbar engines downstream treat each one as an opaque generator; the tower
 * reads its polynomial, and often finds it in the field of the radicals beside
 * it.  One linear walk. */
bool cf_has_constant_root(const Expr* e);

/* A proof that `e` is not identically zero: its value at one point (each
 * symbol a fixed complex rational), on arb balls and principal branches,
 * excludes 0.  false is no information (a pole, a branch cut, an operator the
 * evaluation does not read, or a zero value). */
bool cf_certified_nonzero(const Expr* e);

/* Registers Internal`ConstantField and Internal`ConstantFieldReduce. */
void cf_init(void);

#endif /* SIMP_CONSTFIELD_H */
