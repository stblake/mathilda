/* transforms_extra.c -- InverseLaplaceTransform, the Fourier integral
 * transforms (FourierTransform, InverseFourierTransform, FourierSinTransform,
 * FourierCosTransform, InverseFourierSinTransform, InverseFourierCosTransform)
 * and InverseSeries.
 *
 * The transforms are programs in the language itself, in
 * src/internal/Transforms.m (read on first use): a table of standard pairs,
 * reached through the shift / scaling / modulation / differentiation /
 * convolution rules, over Apart / Solve / residues and Integrate.  See that
 * file for the coverage.  What a program cannot do it leaves unevaluated,
 * never approximates; the Fourier family falls back to the defining integral
 * through Integrate when its table declines. */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "parse.h"
#include "message.h"
#include "loadmodule.h"
#include "series.h"   /* series_inverse_puiseux */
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

/* ---- the Transforms.m package ---------------------------------------------- */

static MthLazyLoad tx_load;          /* attempt state; see mathilda_lazy_due */
static bool tx_load_ok = false;

static bool tx_ensure_loaded(void) {
    if (mathilda_lazy_due(&tx_load)) {
        mth_msg_suppress_push();
        tx_load_ok = mathilda_lazy_load_module(&tx_load, "Transforms.m") != 0;
        mth_msg_suppress_pop();
        if (!tx_load_ok)
            mth_message("FourierTransform", "nofile", "cannot locate src/internal/Transforms.m on disk.");
    }
    return tx_load_ok;
}

/* evaluate head[args (copied)]; NULL for $Failed or a call that came back
 * unevaluated. */
static Expr* tx_call(const char* head, Expr** args, size_t n) {
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(args[i]);
    Expr* call = expr_new_function(expr_new_symbol(head), a, n);
    free(a);
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    expr_free(call);
    if ((r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) ||
        (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
         strcmp(r->data.function.head->data.symbol.name, head) == 0)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* head[args] for a program of the Transforms.m package, loading it on first
 * use; NULL when the package is missing, the program returns $Failed, or the
 * call stays unevaluated.  Used by src/calculus/laplace.c (Transforms`LTPeriodic). */
Expr* transforms_pkg_call(const char* head, Expr** args, size_t n);
Expr* transforms_pkg_call(const char* head, Expr** args, size_t n) {
    if (!tx_ensure_loaded()) return NULL;
    return tx_call(head, args, n);
}

static bool tx_head_is(const Expr* e, const char* name) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == name;
}

/* InverseLaplaceTransform[F, s, t, opts]: Transforms`ILT (see Transforms.m).
 * A list F is threaded over; s and t may be lists of variables (the
 * multivariate transform); opts are rules (Assumptions is honoured). */
Expr* builtin_inverselaplacetransform(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    Expr* s = res->data.function.args[1];
    if (s->type != EXPR_SYMBOL && !tx_head_is(s, SYM_List)) return NULL;
    for (size_t i = 3; i < res->data.function.arg_count; i++) {
        Expr* o = res->data.function.args[i];
        if (!tx_head_is(o, SYM_Rule) && !tx_head_is(o, SYM_RuleDelayed)) return NULL;
    }
    if (!tx_ensure_loaded()) return NULL;
    return tx_call("Transforms`ILT", res->data.function.args, res->data.function.arg_count);
}

/* The FourierParameters {a, b} of the options after the third argument
 * (default {0, 1}); false for a malformed option. */
static bool tx_fourier_params(Expr* res, Expr** out) {
    *out = NULL;
    for (size_t i = 3; i < res->data.function.arg_count; i++) {
        Expr* r = res->data.function.args[i];
        if (r->type != EXPR_FUNCTION || r->data.function.arg_count != 2 ||
            r->data.function.head->type != EXPR_SYMBOL ||
            (r->data.function.head->data.symbol.name != SYM_Rule &&
             r->data.function.head->data.symbol.name != SYM_RuleDelayed)) return false;
        Expr* k = r->data.function.args[0];
        if (k->type != EXPR_SYMBOL) return false;
        if (k->data.symbol.name != SYM_FourierParameters) continue;   /* other options: ignored */
        Expr* v = r->data.function.args[1];
        if (v->type != EXPR_FUNCTION || v->data.function.head->type != EXPR_SYMBOL ||
            v->data.function.head->data.symbol.name != SYM_List || v->data.function.arg_count != 2)
            return false;
        *out = v;
    }
    return true;
}

/* The defining integral, for a Fourier transform the table declined:
 * Integrate over the real line (or the half line, for the sine and cosine
 * transforms) under w real; a ConditionalExpression is kept only when its
 * condition holds at the sample frequencies w = 1/3, -7/5, 11/4 (for the half-line
 * transforms 1/3, 7/5, 11/4).  An integral Integrate cannot close leaves the
 * transform unevaluated.  Arguments: f, t, w, a, b, kind. */
static const char* FT_INTEGRAL =
    "Function[{f, t, w, a, b, kind}, Catch[Module[{r, ker, lo, fac, samples},"
    " ker = Switch[kind, 1, Exp[I b w t], -1, Exp[-I b w t], 2 | -2, 2 Cos[b w t], 3 | -3, 2 Sin[b w t]];"
    " lo = If[Abs[kind] == 1, -Infinity, 0];"
    " samples = If[Abs[kind] == 1, {1/3, -7/5, 11/4}, {1/3, 7/5, 11/4}];"
    " fac = Sqrt[Abs[b]/(2 Pi)^(1 - Sign[kind] a)];"
    " r = Quiet[Integrate[f ker, {t, lo, Infinity}, Assumptions -> Element[w, Reals]]];"
    " If[!FreeQ[r, Integrate], Throw[$Failed]];"
    " If[Head[r] === ConditionalExpression,"
    "   If[AllTrue[samples, TrueQ[r[[2]] /. w -> #] &], r = r[[1]], Throw[$Failed]]];"
    " Simplify[fac r]]]]";

static const int TX_KIND_FT = 1, TX_KIND_IFT = -1, TX_KIND_FCT = 2, TX_KIND_FST = 3;

/* Head[f, t, w, opts]: kind 1 forward, -1 inverse, 2 cosine, 3 sine, -2 / -3
 * their inverses.  The Transforms.m table first, the integral after. */
static Expr* fourier(Expr* res, int kind) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    if (res->data.function.args[1]->type != EXPR_SYMBOL) return NULL;
    Expr* params;
    if (!tx_fourier_params(res, &params)) return NULL;
    Expr* a = params ? expr_copy(params->data.function.args[0]) : expr_new_integer(0);
    Expr* b = params ? expr_copy(params->data.function.args[1]) : expr_new_integer(1);
    Expr* r = NULL;
    if (tx_ensure_loaded()) {
        Expr* pl[2] = { expr_copy(a), expr_copy(b) };
        Expr* plist = expr_new_function(expr_new_symbol(SYM_List), pl, 2);
        Expr* k = expr_new_integer(kind);
        Expr* args[5] = { res->data.function.args[0], res->data.function.args[1],
                          res->data.function.args[2], plist, k };
        r = tx_call("Transforms`FT", args, 5);
        expr_free(plist);
        expr_free(k);
    }
    if (!r) {
        Expr* k = expr_new_integer(kind);
        Expr* args[6] = { res->data.function.args[0], res->data.function.args[1],
                          res->data.function.args[2], a, b, k };
        r = tx_run(FT_INTEGRAL, args, 6);
        expr_free(k);
    }
    expr_free(a);
    expr_free(b);
    return r;
}
Expr* builtin_fouriertransform(Expr* res)           { return fourier(res, TX_KIND_FT); }
Expr* builtin_inversefouriertransform(Expr* res)    { return fourier(res, TX_KIND_IFT); }
Expr* builtin_fouriercostransform(Expr* res)        { return fourier(res, TX_KIND_FCT); }
Expr* builtin_fouriersintransform(Expr* res)        { return fourier(res, TX_KIND_FST); }
Expr* builtin_inversefouriercostransform(Expr* res) { return fourier(res, -TX_KIND_FCT); }
Expr* builtin_inversefouriersintransform(Expr* res) { return fourier(res, -TX_KIND_FST); }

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

Expr* builtin_inverseseries(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n < 1 || n > 2) return NULL;
    Expr* S = res->data.function.args[0];
    if (S->type != EXPR_FUNCTION || S->data.function.arg_count != 6) return NULL;
    Expr* a[2] = { S, n == 2 ? res->data.function.args[1] : S->data.function.args[0] };
    Expr* r = tx_run(INVSER_PROGRAM, a, 2);
    /* A leading exponent other than 1 (x^2 + x^3, Sqrt[x] + x): a Puiseux
     * inverse, built in series.c on top of this reversion. */
    if (!r && S->data.function.head->type == EXPR_SYMBOL &&
        S->data.function.head->data.symbol.name == SYM_SeriesData)
        r = series_inverse_puiseux(S, a[1]);
    return r;
}

void transforms_extra_init(void) {
    static const struct { const char* name; Expr* (*fn)(Expr*); } T[] = {
        { "InverseLaplaceTransform", builtin_inverselaplacetransform },
        { "FourierTransform", builtin_fouriertransform },
        { "InverseFourierTransform", builtin_inversefouriertransform },
        { "FourierSinTransform", builtin_fouriersintransform },
        { "FourierCosTransform", builtin_fouriercostransform },
        { "InverseFourierSinTransform", builtin_inversefouriersintransform },
        { "InverseFourierCosTransform", builtin_inversefouriercostransform },
        { "InverseSeries", builtin_inverseseries },
    };
    for (size_t i = 0; i < sizeof(T) / sizeof(T[0]); i++) {
        symtab_add_builtin(T[i].name, T[i].fn);
        symtab_get_def(T[i].name)->attributes |= ATTR_PROTECTED;
    }
    symtab_set_docstring("InverseLaplaceTransform",
        "InverseLaplaceTransform[F, s, t]\n\tgives the inverse Laplace transform f(t) of F(s): rational F by\n"
        "\tresidues; a table of standard pairs (s^-nu, Log[s]/s, E^(-k Sqrt[s]) forms, 1/Sqrt[s^2 + a^2],\n"
        "\t1/(Sqrt[s] + a), E^(-a/s)/s^(nu+1), ...) reached through shifts F(s - a), scalings F(c s), delays\n"
        "\tE^(-c s) and geometric series of delays (periodic F/(1 -+ E^(-T s)), written with Floor),\n"
        "\tdifferentiation and integration in s and convolution products. Other F stay unevaluated.\n"
        "InverseLaplaceTransform[F, {s1, s2, ...}, {t1, t2, ...}]\n\tgives the multivariate inverse transform.\n"
        "\tA list F is threaded over; the option Assumptions is honoured.");
    symtab_set_docstring("FourierTransform",
        "FourierTransform[f, t, w]\n\tgives the Fourier transform Sqrt[|b|/(2 Pi)^(1 - a)] Integrate[f E^(I b w t),\n"
        "\t{t, -Infinity, Infinity}] with FourierParameters -> {a, b} (default {0, 1}): a table of standard\n"
        "\tpairs with the shift, scaling, modulation and differentiation rules, else Integrate.");
    symtab_set_docstring("InverseFourierTransform",
        "InverseFourierTransform[F, w, t]\n\tgives Sqrt[|b|/(2 Pi)^(1 + a)] Integrate[F E^(-I b w t), {w, -Infinity,\n"
        "\tInfinity}] with FourierParameters -> {a, b} (default {0, 1}).");
    symtab_set_docstring("FourierCosTransform",
        "FourierCosTransform[f, t, w]\n\tgives Sqrt[|b|/(2 Pi)^(1 - a)] 2 Integrate[f Cos[b w t], {t, 0, Infinity}]\n"
        "\twith FourierParameters -> {a, b} (default {0, 1}).");
    symtab_set_docstring("FourierSinTransform",
        "FourierSinTransform[f, t, w]\n\tgives Sqrt[|b|/(2 Pi)^(1 - a)] 2 Integrate[f Sin[b w t], {t, 0, Infinity}]\n"
        "\twith FourierParameters -> {a, b} (default {0, 1}).");
    symtab_set_docstring("InverseFourierCosTransform",
        "InverseFourierCosTransform[F, w, t]\n\tgives Sqrt[|b|/(2 Pi)^(1 + a)] 2 Integrate[F Cos[b w t], {w, 0, Infinity}]\n"
        "\twith FourierParameters -> {a, b} (default {0, 1}).");
    symtab_set_docstring("InverseFourierSinTransform",
        "InverseFourierSinTransform[F, w, t]\n\tgives Sqrt[|b|/(2 Pi)^(1 + a)] 2 Integrate[F Sin[b w t], {w, 0, Infinity}]\n"
        "\twith FourierParameters -> {a, b} (default {0, 1}).");
    symtab_set_docstring("InverseSeries",
        "InverseSeries[s]\n\tgives the series of the inverse function of the power series s\n"
        "\t(s = a0 + a1 (x - x0) + ..., a1 != 0), by series reversion, to the order of s.\n"
        "InverseSeries[s, y]\n\twrites the result in the variable y.");
}
