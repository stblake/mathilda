/*
 * dsolve_pde_firstint.c — polynomial first integrals of a vector field
 * a_1(x) d/dx_1 + ... + a_n(x) d/dx_n ("integrable combinations").
 *
 * A first-order linear PDE's characteristic system dx_1/a_1 = ... = dx_n/a_n
 * often couples its equations (x' = a z, z' = b y; the rotation-like systems of
 * Polyanin 6.6.1.10-20) so that the ODE system cascade cannot separate them, yet
 * it has POLYNOMIAL first integrals: linear ones sum lambda_k x_k with
 * sum lambda_k a_k == 0 (constant multipliers), quadratic ones x^T M x + l.x
 * with sum (M x + l)_k a_k == 0 (multipliers linear in x).  These are found by
 * an ansatz F = sum_m c_m x^m over the monomials of degree 1..deg with unknown
 * constant coefficients c_m: the condition sum a_k dF/dx_k == 0 is linear in
 * the c_m, so clearing denominators and matching the coefficients of every
 * monomial in x gives a homogeneous LINEAR system whose solution space is the
 * space of polynomial first integrals.  One integral per free parameter is
 * read off, and a functionally independent subset is kept (rank of the
 * gradients at a sample point; a rank deficiency there only discards).
 *
 * Built as a Module evaluated through the kernel (Together, CoefficientList,
 * Solve, MatrixRank); every working symbol is local to the Module and the
 * unknowns are DSolve`fiM[k], so no user symbol can be captured.
 */
#include "dsolve_common.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../sym_intern.h"
#include "../parse.h"
#include "../message.h"
#include "../common.h"
#include <stdlib.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

static const char* FI_TEMPLATE =
    "Function[{DSolve`fiA, DSolve`fiV, DSolve`fiDeg}, "
    " Module[{mons, cs, f, ex, eqs, sol, free, basis, params, allv, pt, keep, rows, gr, k, bb, v, out},"
    "  out = {};"
    "  mons = DeleteCases[Union[Flatten[Outer[Times, Sequence @@ Table[Prepend[DSolve`fiV, 1], {DSolve`fiDeg}]]]], 1];"
    "  cs = Array[DSolve`fiM, Length[mons]];"
    "  f = cs . mons;"
    "  ex = Expand[Numerator[Together[DSolve`fiA . Table[D[f, v], {v, DSolve`fiV}]]]];"
    "  If[PolynomialQ[ex, DSolve`fiV],"
    "   eqs = DeleteCases[Thread[Flatten[CoefficientList[ex, DSolve`fiV]] == 0], True];"
    "   sol = If[eqs === {}, {}, Quiet[Solve[eqs, cs]]];"
    "   If[Head[sol] === List && Length[sol] >= 1 && Head[First[sol]] === List,"
    "    f = Expand[f /. First[sol]];"
    "    free = Select[cs, !FreeQ[f, #] &];"
    "    basis = Table[Expand[f /. Thread[free -> UnitVector[Length[free], k]]], {k, Length[free]}];"
    "    basis = SortBy[Select[basis, !FreeQ[#, Alternatives @@ DSolve`fiV] &], LeafCount];"
    "    params = Complement[Variables[Join[DSolve`fiA, basis]], DSolve`fiV];"
    "    allv = Join[DSolve`fiV, params];"
    "    pt = Thread[allv -> Table[Prime[k + 4]/(k + 2), {k, Length[allv]}]];"
    "    keep = {}; rows = {};"
    "    Do[gr = Table[D[bb, v], {v, DSolve`fiV}] /. pt;"
    "       If[VectorQ[gr, NumberQ] && MatrixRank[Append[rows, gr]] == Length[rows] + 1,"
    "          rows = Append[rows, gr]; keep = Append[keep, bb]],"
    "       {bb, basis}];"
    "    out = keep]];"
    "  out]]";

int ds_poly_first_integrals(Expr* const* a, const char* const* vars, size_t n, int deg,
                            int secs, Expr** out, int maxout) {
    if (n < 2 || deg < 1 || maxout < 1) return 0;
    Expr* fn = parse_expression(FI_TEMPLATE);
    if (!fn) return 0;
    Expr** al = mth_xmalloc(n * sizeof(Expr*));
    Expr** vl = mth_xmalloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) { al[i] = expr_copy(a[i]); vl[i] = expr_new_symbol(vars[i]); }
    Expr* call = expr_new_function(fn, (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_List), al, n),
        expr_new_function(expr_new_symbol(SYM_List), vl, n),
        expr_new_integer(deg) }, 3);
    free(al); free(vl);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
                 (Expr*[]){ call, expr_new_integer(secs > 0 ? secs : 1),
                            expr_new_symbol(intern_symbol("$Aborted")) }, 3));
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    int cnt = 0;
    if (r && head_is(r, SYM_List))
        for (size_t i = 0; i < r->data.function.arg_count && cnt < maxout; i++)
            out[cnt++] = expr_copy(r->data.function.args[i]);
    if (r) expr_free(r);
    return cnt;
}
