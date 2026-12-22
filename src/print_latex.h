#ifndef MATHILDA_PRINT_LATEX_H
#define MATHILDA_PRINT_LATEX_H

#include "expr.h"

/*
 * expr_to_latex(e)
 *
 * Convert an expression to a KaTeX-compatible LaTeX string in TraditionalForm
 * (textbook) style: fractions, roots, superscripts, Greek letters, trig
 * functions, etc. Equivalent to expr_to_latex_form(e, LATEX_FORM_TRADITIONAL).
 *
 * Returns a heap-allocated string — caller must free().
 * Returns NULL only on allocation failure.
 *
 * Returns the EMPTY string for an expression carrying a printer directive
 * (InputForm, FullForm, TeXForm, NumberForm anywhere in the tree): those ask
 * for a notation typesetting cannot express, and the plain-text form from
 * expr_to_string is already the answer. Every caller treats an empty result as
 * "no LaTeX" and falls back to that text, so a directive is honoured rather
 * than overridden by the typeset StandardForm the user asked not to see.
 *
 * Examples:
 *   Times[Pi, Power[E, -2]]  →  "\frac{\pi}{e^{2}}"
 *   Power[x, Rational[1,2]]  →  "\sqrt{x}"
 *   Rational[1,6]            →  "\frac{1}{6}"
 *   Sin[x]                   →  "\sin(x)"
 *   InputForm[Rational[1,6]] →  ""   (use expr_to_string's "1/6")
 */
char* expr_to_latex(const Expr* e);

/*
 * The two typeset notations (see print_latex.c):
 *   LATEX_FORM_TRADITIONAL  textbook: \sin(x), \ln(x), e^{x}, x = 1 — what
 *                           expr_to_latex produces.
 *   LATEX_FORM_STANDARD     Mathilda names, typeset: \mathrm{Sin}{\left[x\right]},
 *                           ⅇ^{x}, x == 1; fractions/powers/radicals stay 2D.
 * TraditionalForm[...] / StandardForm[...] wrappers inside the tree switch the
 * notation for their subtree in either mode.
 */
typedef enum { LATEX_FORM_TRADITIONAL = 0, LATEX_FORM_STANDARD = 1 } LatexForm;

/*
 * expr_to_latex_form(e, form)
 *
 * As expr_to_latex, in the given notation. Caller frees. Returns "" (no typeset
 * form) for a printer directive as above, and — for LATEX_FORM_STANDARD only —
 * when the OUTERMOST head is TraditionalForm: that expression asked for the
 * TraditionalForm rendering outright, so the consumer should show that one.
 *
 * Examples (StandardForm):
 *   Sin[x]                   →  "\mathrm{Sin}{\left[\mathrm{x}\right]}"
 *   Power[E, x]              →  "ⅇ^{\mathrm{x}}"
 *   TraditionalForm[Sin[x]]  →  ""   (use the TraditionalForm LaTeX)
 */
char* expr_to_latex_form(const Expr* e, LatexForm form);

/*
 * Selectable StandardForm — what the notebook displays.
 *
 * As expr_to_latex_form(e, LATEX_FORM_STANDARD), but every rendered
 * subexpression is wrapped in \htmlData{mp=K}{...} (KaTeX: a data-mp="K"
 * attribute; needs `trust` for \htmlData) and parts->text[K] is that
 * subexpression's InputForm text, so a reader can select part of a result and
 * reuse it as input. parts->text[0] is the whole expression.
 *
 * Past a size budget the result is the plain untagged StandardForm with
 * parts->count == 0. Caller frees the string and calls latex_parts_free.
 */
typedef struct { char** text; size_t count; } LatexParts;
char* expr_to_latex_selectable(const Expr* e, LatexParts* parts);
void  latex_parts_free(LatexParts* p);

/*
 * latex_derivative_mark(e, &fn)
 *
 * The one derivative-typesetting rule, shared by every LaTeX printer (the
 * notebook's `latex`/`slatex` fields here and TeXForm in print.c), so the two
 * cannot drift apart.
 *
 * When e is the pure derivative Derivative[n1, ..., nk][f] with every order a
 * non-negative machine integer, sets *fn to f (borrowed) and returns the
 * heap-allocated mark to write after f:
 *     Derivative[0][f]       ""            (f itself)
 *     Derivative[1][f]       "'"
 *     Derivative[2][f]       "''"
 *     Derivative[n][f]       "^{(n)}"      n >= 3
 *     Derivative[1, 0][f]    "^{(1,0)}"    any k >= 2
 * Otherwise (not a Derivative, symbolic or negative orders, no orders, not
 * exactly one function) returns NULL and leaves *fn alone: the caller prints
 * the expression generically. Caller frees the mark.
 *
 * The caller sets f itself (a symbol bare, anything else parenthesised, so a
 * prime on (#^2 &) or f[a] has an unambiguous operand) and then the call's
 * arguments, if any, in its own bracket style.
 */
char* latex_derivative_mark(const Expr* e, const Expr** fn);

/* Nonzero exactly when latex_derivative_mark(e, ...) would succeed: e is a
 * pure derivative Derivative[n1, ..., nk][f] it typesets. Allocates nothing. */
int latex_is_derivative(const Expr* e);

#endif /* MATHILDA_PRINT_LATEX_H */
