/* transforms_extra.c -- InverseLaplaceTransform, FourierTransform /
 * InverseFourierTransform and InverseSeries.
 *
 * Each is a short program over existing machinery, written in the language
 * itself (Apart / Solve / residues, Integrate, series coefficients) and run
 * through the evaluator, with Module locals so its names never meet the
 * caller's.  Coverage is deliberately narrow and stated in the docs: what a
 * program cannot do it leaves unevaluated, never approximates. */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "parse.h"
#include <stdlib.h>
#include <string.h>

/* Apply the parsed program to copies of args; $Failed (or a parse failure)
 * leaves the call unevaluated (NULL). */
static Expr* tx_run(const char* prog, Expr** args, size_t n) {
    Expr* f = parse_expression(prog);
    if (!f) return NULL;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(args[i]);
    Expr* call = expr_new_function(f, a, n);
    free(a);
    Expr* r = evaluate(call);
    expr_free(call);
    if (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) { expr_free(r); return NULL; }
    return r;
}

/* InverseLaplaceTransform[F, s, t] for F = E^(-a s) R(s), R a proper rational
 * function of s and a >= 0 free of s (a sum of such terms is done term by
 * term).  R's inverse is the sum of residues of R(s) E^(s t) at the roots of
 * its denominator (Solve, with multiplicity), restated in real form by
 * ComplexExpand when the coefficients are real (Simplify otherwise); the
 * shift E^(-a s) gives HeavisideTheta[t - a] f(t - a).  Anything else stays
 * unevaluated. */
static const char* ILT_PROGRAM =
    "Function[{F, s, t}, Catch[Module[{term, one},"
    " one[G_] := Module[{a = 0, R = G, num, den, roots, poles, res = 0, k, p, out},"
    "   If[!FreeQ[R, s] && !FreeQ[R, E^_],"
    "     With[{es = Union[Cases[{R}, E^e_ /; !FreeQ[e, s] :> e, Infinity]]},"
    "       If[Length[es] != 1 || !PolynomialQ[es[[1]], s] || Exponent[es[[1]], s] != 1 ||"
    "          !TrueQ[Simplify[es[[1]] - s Coefficient[es[[1]], s]] == 0], Throw[$Failed]];"
    "       a = -Coefficient[es[[1]], s];"
    "       R = R /. E^e_ /; !FreeQ[e, s] -> 1]];"
    "   If[!FreeQ[a, s] || !TrueQ[a >= 0 || a == 0], Throw[$Failed]];"
    "   R = Together[R]; num = Numerator[R]; den = Denominator[R];"
    "   If[!PolynomialQ[num, s] || !PolynomialQ[den, s] || FreeQ[den, s] ||"
    "      Exponent[num, s] >= Exponent[den, s], Throw[$Failed]];"
    "   roots = Quiet[s /. Solve[den == 0, s]];"
    "   If[!ListQ[roots] || Length[roots] != Exponent[den, s], Throw[$Failed]];"
    "   poles = Tally[roots];"
    "   Do[p = q[[1]]; k = q[[2]];"
    "     res += Limit[D[Cancel[(s - p)^k R] Exp[s t], {s, k - 1}], s -> p]/(k - 1)!,"
    "     {q, poles}];"
    "   out = res;"
    "   out = If[FreeQ[{num, den}, Complex] && !FreeQ[out, Complex],"
    "     ComplexExpand[out], Simplify[out]];"
    "   If[!FreeQ[out, Limit], Throw[$Failed]];"
    "   If[a === 0, out, HeavisideTheta[t - a] (out /. t -> t - a)]];"
    " term = Expand[F];"
    " If[Head[term] === Plus && !FreeQ[term, E^_], Total[one /@ List @@ term], one[F]]]]]";

/* FourierTransform[f, t, w] = 1/Sqrt[2 Pi] Integrate[f E^(I w t), {t, -Infinity,
 * Infinity}] -- the default FourierParameters {0, 1}; InverseFourierTransform
 * the same with E^(-I w t).  The integral is Integrate's (under w real); a
 * ConditionalExpression is kept only when its condition holds at the sample
 * frequencies w = 1/3, -7/5, 11/4, and an integral Integrate cannot close
 * leaves the transform unevaluated. */
static const char* FT_PROGRAM =
    "Function[{f, t, w, sgn}, Catch[Module[{r},"
    " r = Quiet[Integrate[f Exp[sgn I w t], {t, -Infinity, Infinity}, Assumptions -> Element[w, Reals]]];"
    " If[!FreeQ[r, Integrate], Throw[$Failed]];"
    " If[Head[r] === ConditionalExpression,"
    "   If[AllTrue[{1/3, -7/5, 11/4}, TrueQ[r[[2]] /. w -> #] &], r = r[[1]], Throw[$Failed]]];"
    " Simplify[r/Sqrt[2 Pi]]]]]";

/* InverseSeries[s] / InverseSeries[s, y]: the series of the inverse function
 * of a power series s = a0 + a1 (x - x0) + ... with a1 != 0, by reversion:
 * the coefficients b_n of x - x0 = Sum b_n (y - a0)^n solve the triangular
 * system a1 b_n = [n == 1] - [z^n] s~(g_(n-1)(z)), where s~ is s - a0 in powers
 * of (x - x0) and g_(n-1) the inverse to order n - 1. */
static const char* INVSER_PROGRAM =
    "Function[{S, y}, Catch[Module[{x, x0, cf, nmin, nmax, den, a0, a, N0, b, g, z, c, out},"
    " If[Head[S] =!= SeriesData || Length[S] != 6, Throw[$Failed]];"
    " {x, x0, cf, nmin, nmax, den} = List @@ S;"
    " If[den =!= 1 || !IntegerQ[nmin] || !(nmin == 0 || nmin == 1) || nmax <= 1, Throw[$Failed]];"
    " a = Table[If[1 <= k - nmin + 1 <= Length[cf], cf[[k - nmin + 1]], 0], {k, 0, nmax - 1}];"
    " a0 = a[[1]];"
    " If[TrueQ[a[[2]] == 0] || PossibleZeroQ[a[[2]]], Throw[$Failed]];"
    " N0 = nmax - 1; b = Table[0, {N0}];"
    " Do[g = Sum[b[[k]] z^k, {k, 1, n - 1}];"
    "   c = Coefficient[Expand[Sum[a[[k + 1]] g^k, {k, 1, n}]], z, n];"
    "   b[[n]] = Together[(If[n == 1, 1, 0] - c)/a[[2]]], {n, 1, N0}];"
    " If[TrueQ[x0 == 0],"
    "   SeriesData[y, a0, b, 1, nmax, 1],"
    "   SeriesData[y, a0, Prepend[b, x0], 0, nmax, 1]]]]]";

Expr* builtin_inverselaplacetransform(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    if (res->data.function.args[1]->type != EXPR_SYMBOL) return NULL;
    return tx_run(ILT_PROGRAM, res->data.function.args, 3);
}

static Expr* fourier(Expr* res, int sgn) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    if (res->data.function.args[1]->type != EXPR_SYMBOL) return NULL;
    Expr* a[4] = { res->data.function.args[0], res->data.function.args[1],
                   res->data.function.args[2], NULL };
    Expr* sg = expr_new_integer(sgn);
    a[3] = sg;
    Expr* r = tx_run(FT_PROGRAM, a, 4);
    expr_free(sg);
    return r;
}
Expr* builtin_fouriertransform(Expr* res)        { return fourier(res, 1); }
Expr* builtin_inversefouriertransform(Expr* res) { return fourier(res, -1); }

Expr* builtin_inverseseries(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n < 1 || n > 2) return NULL;
    Expr* S = res->data.function.args[0];
    if (S->type != EXPR_FUNCTION || S->data.function.arg_count != 6) return NULL;
    Expr* a[2] = { S, n == 2 ? res->data.function.args[1] : S->data.function.args[0] };
    return tx_run(INVSER_PROGRAM, a, 2);
}

void transforms_extra_init(void) {
    symtab_add_builtin("InverseLaplaceTransform", builtin_inverselaplacetransform);
    symtab_add_builtin("FourierTransform", builtin_fouriertransform);
    symtab_add_builtin("InverseFourierTransform", builtin_inversefouriertransform);
    symtab_add_builtin("InverseSeries", builtin_inverseseries);
    const char* p[] = { "InverseLaplaceTransform", "FourierTransform", "InverseFourierTransform",
                        "InverseSeries" };
    for (int i = 0; i < 4; i++) symtab_get_def(p[i])->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("InverseLaplaceTransform",
        "InverseLaplaceTransform[F, s, t]\n\tgives the inverse Laplace transform of F for F a proper rational\n"
        "\tfunction of s, optionally times E^(-a s) (a >= 0), and sums of such terms: the sum\n"
        "\tof residues of F E^(s t), in real form for real coefficients. Other F stay unevaluated.");
    symtab_set_docstring("FourierTransform",
        "FourierTransform[f, t, w]\n\tgives 1/Sqrt[2 Pi] Integrate[f E^(I w t), {t, -Infinity, Infinity}]\n"
        "\t(FourierParameters {0, 1}) when Integrate closes the integral.");
    symtab_set_docstring("InverseFourierTransform",
        "InverseFourierTransform[F, w, t]\n\tgives 1/Sqrt[2 Pi] Integrate[F E^(-I w t), {w, -Infinity, Infinity}].");
    symtab_set_docstring("InverseSeries",
        "InverseSeries[s]\n\tgives the series of the inverse function of the power series s\n"
        "\t(s = a0 + a1 (x - x0) + ..., a1 != 0), by series reversion, to the order of s.\n"
        "InverseSeries[s, y]\n\twrites the result in the variable y.");
}
