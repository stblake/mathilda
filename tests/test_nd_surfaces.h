/* test_nd_surfaces.h -- the five numeric surfaces of a machine-number head,
 * compared BIT FOR BIT.
 *
 * CLAUDE.md requires a head with a machine helper to answer identically on the
 * scalar call, an unpacked List, a packed List, a visible NDArray and
 * Compile[] (rank-1 and scalar).  SameQ / Equal compare machine reals with a
 * tolerance, so they cannot see a last-bit disagreement; the shortest
 * round-trip InputForm string can, and is what these checks compare.
 *
 *   nd_surfaces_install()          define surfBits[f, xs] once per process;
 *   assert_nd_surfaces(f, xs)      f a pure function of ONE argument (the
 *                                  array slot), xs a List of machine reals:
 *                                  aborts unless f /@ xs, f[unpacked],
 *                                  f[packed], Normal[f[NDArray]], the rank-1
 *                                  CompiledFunction and the scalar
 *                                  CompiledFunction all print identically AND
 *                                  CompileDiagnostics reports Compiled -> True
 *                                  at both shapes.
 */
#ifndef MATHILDA_TEST_ND_SURFACES_H
#define MATHILDA_TEST_ND_SURFACES_H

#include <stdio.h>
#include <stdlib.h>
#include "test_utils.h"

static inline void nd_surfaces_install(void) {
    static const char* defs[] = {
        "surfStr[e_] := ToString[InputForm[e]]",
        /* the held body of f at a symbol: CompileDiagnostics does not
         * beta-reduce a pure function applied to its variable */
        "surfBody[f_, var_] := (Hold @@ {f} /. Function[b_] :> b) /. Slot[1] -> var",
        "surfBits[f_, xs_] := Module[{s = surfStr[f /@ xs], nd = f[NDArray[xs]]},"
        "  {s === surfStr[f[FromPackedArray[xs]]],"
        "   s === surfStr[f[ToPackedArray[xs]]],"
        "   s === surfStr[If[NDArrayQ[nd], Normal[nd], nd]],"
        "   s === surfStr[Compile[{{v, _Real, 1}}, f[v]][xs]],"
        "   s === surfStr[Compile[{{x, _Real}}, f[x]] /@ xs],"
        "   Lookup[CompileDiagnostics @@ Join[Hold[{{v, _Real, 1}}], surfBody[f, v]], \"Compiled\", False],"
        "   Lookup[CompileDiagnostics @@ Join[Hold[{{x, _Real}}], surfBody[f, x]], \"Compiled\", False]}]",
        NULL
    };
    for (int i = 0; defs[i]; i++) {
        struct Expr* p = parse_expression(defs[i]);
        struct Expr* r = evaluate(p);
        expr_free(p);
        expr_free(r);
    }
}

/* f: a pure function, e.g. "HarmonicNumber[#, 2.5] &"; xs: a List. */
static inline void assert_nd_surfaces(const char* f, const char* xs) {
    char buf[2048];
    snprintf(buf, sizeof buf, "surfBits[%s, %s]", f, xs);
    assert_eval_eq(buf, "{True, True, True, True, True, True, True}", 0);
}

#endif /* MATHILDA_TEST_ND_SURFACES_H */
