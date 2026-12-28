(* tools/solve_form_invariance.m
 *
 * Metamorphic form-invariance audit for Solve and Reduce.
 *
 *   ./Mathilda -file tools/solve_form_invariance.m        (make check-solve-invariance)
 *
 * Every case of the corpus below is rewritten into a family of EQUIVALENT
 * spellings -- swap the sides, move everything to one side, Expand, Factor,
 * Together, Apart, Simplify, Collect, scale by a nonzero constant, nest the
 * difference in an affine layer ((d + 5)/2 == 5/2), reorder equations,
 * conjuncts and variables, replace a domain argument by an Element condition,
 * ... -- and the solver is run on each.  An equivalent spelling must get the
 * same answer SET.  The comparison is mathematical, never syntactic:
 *
 *   Solve   each answer is turned into a cloud of numeric points (free
 *           parameters and unbound variables at fixed rational samples,
 *           generated integer parameters C[k] over a small window, each
 *           ConditionalExpression decided at the point).  A point of one
 *           answer must be a point of the other (the other's C[k] searched
 *           over a WIDER window, so a shifted family parametrisation still
 *           matches), and every point must satisfy the original equations.
 *   Reduce  both formulas are evaluated at a common set of sample points: the
 *           boundary and isolated points of either formula (its x == v and
 *           x < v atoms), their neighbours, and fixed interior points.
 *
 * Discrepancy categories (one line per (case, variant, category)):
 *   UNEVAL     the base form is answered, the variant stays unevaluated;
 *   UNEVALBASE the variant is answered, the base form stays unevaluated;
 *   TIMEOUT    one form ran out of time where the other answered;
 *   MISSING    a point of the base answer is not in the variant's answer;
 *   EXTRA      a point of the variant's answer is not in the base answer;
 *   UNSOUND    an answer has a point that does not satisfy the equations;
 *   DIFFER     (Reduce) the two formulas disagree at a sample point.
 *
 * The run is a RATCHET: $sfiBaseline lists the known divergences, each with
 * a reason.  A divergence not in the baseline fails the run (exit 1); a
 * baseline entry that no longer diverges is reported so it can be deleted.
 *
 * No external oracle is consulted: every verdict is computed here from the
 * answers themselves and the input equations.
 *)

$sfiTimeout = 20;          (* seconds per solver call *)
$sfiTol = 10^-12;           (* relative point-match / residual tolerance *)
$sfiPrec = 40;

(* ------------------------------------------------------------------ *)
(* Corpus: {label, kind, relation(s), vars, domain}.                   *)
(*   kind = "S" (Solve) or "R" (Reduce).  domain = Automatic or a     *)
(*   domain symbol.                                                    *)
(* ------------------------------------------------------------------ *)

$sfiCorpus = {
  (* ---- polynomial ---- *)
  {"poly-quad",        "S", x^2 - 5 x + 6 == 0, x, Automatic},
  {"poly-quad-nested", "S", (x - 2) (x - 3) == 0, x, Automatic},
  {"poly-cubic",       "S", x^3 - 6 x^2 + 11 x - 6 == 0, x, Automatic},
  {"poly-shift-pow",   "S", (x + 1)^3 == 8, x, Automatic},
  {"poly-affine-pow",  "S", 2 (x - 1)^2 + 3 == 11, x, Automatic},
  {"poly-param",       "S", a x^2 + b x + c == 0, x, Automatic},
  {"poly-param-lin",   "S", a (x - b) == c, x, Automatic},
  {"poly-biquad",      "S", x^4 - 5 x^2 + 4 == 0, x, Automatic},
  {"poly-quintic",     "S", x^5 - x - 1 == 0, x, Automatic},
  {"poly-reals",       "S", x^3 - 2 x == 0, x, Reals},
  {"poly-int",         "S", x^2 - 5 x + 6 == 0, x, Integers},
  {"poly-diffsq",      "S", x^2 - 9 == 0, x, Automatic},
  {"poly-sqrt2",       "S", (x - Sqrt[2])^2 == 3, x, Automatic},
  (* ---- rational ---- *)
  {"rat-simple",       "S", 1/(x - 1) == 2, x, Automatic},
  {"rat-sum",          "S", 1/x + 1/(x + 1) == 1, x, Automatic},
  {"rat-param",        "S", a/x + b == 0, x, Automatic},
  {"rat-cancel",       "S", x/(x - 1) == 2/(x - 1), x, Automatic},
  {"rat-nested",       "S", 1/(1 + 1/x) == 1/3, x, Automatic},
  {"rat-recip",        "S", 1/(1/x + 2) == 5, x, Automatic},
  (* ---- radical ---- *)
  {"rad-sqrt",         "S", Sqrt[x + 5] == x - 1, x, Automatic},
  {"rad-affine",       "S", (Sqrt[x] + 1)/2 == 2, x, Automatic},
  {"rad-cbrt",         "S", 3 x^(1/3) - 1 == 5, x, Automatic},
  {"rad-sum",          "S", Sqrt[x] + x == 6, x, Automatic},
  {"rad-reals",        "S", Sqrt[x - 1] == 2, x, Reals},
  (* ---- exponential / logarithmic ---- *)
  {"exp-lin",          "S", E^x == 2, x, Automatic},
  {"exp-affine",       "S", (1 + E^x)/2 == 3, x, Automatic},
  {"exp-affine-deep",  "S", 3 (2 (E^x + 1) - 1) == 15, x, Automatic},
  {"exp-quad",         "S", E^(2 x) - 3 E^x + 2 == 0, x, Automatic},
  {"exp-quad-fact",    "S", (E^x - 1) (E^x - 2) == 0, x, Automatic},
  {"exp-base2",        "S", 2^x == 8, x, Automatic},
  {"exp-base2-affine", "S", (2^x + 1)/3 == 3, x, Reals},
  {"exp-reals",        "S", E^x == 5, x, Reals},
  {"exp-rat",          "S", E^x/(E^x + 1) == 1/3, x, Automatic},
  {"exp-param",        "S", a E^(b x) == c, x, Automatic},
  {"log-lin",          "S", Log[x] == 2, x, Automatic},
  {"log-affine",       "S", (Log[x] - 1)/2 == 1, x, Automatic},
  {"log-arg-affine",   "S", Log[2 (x + 1)] == 3, x, Automatic},
  {"log-quad",         "S", Log[x]^2 - 3 Log[x] + 2 == 0, x, Automatic},
  {"log-sum",          "S", Log[x] + Log[x + 1] == Log[6], x, Reals},
  {"log-param",        "S", a Log[x] + b == 0, x, Automatic},
  (* ---- trigonometric / hyperbolic ---- *)
  {"trig-sin",         "S", Sin[x] == 1/2, x, Automatic},
  {"trig-affine",      "S", (1 + Sin[x])/2 == 3/4, x, Automatic},
  {"trig-cos-scaled",  "S", 2 Cos[x] - 1 == 0, x, Automatic},
  {"trig-tan",         "S", Tan[x] == 1, x, Automatic},
  {"trig-arg-affine",  "S", Sin[2 (x + 1)] == 0, x, Automatic},
  {"trig-quad",        "S", 2 Sin[x]^2 - Sin[x] - 1 == 0, x, Automatic},
  {"trig-reals",       "S", Cos[x] == 1/2, x, Reals},
  {"trig-sincos",      "S", Sin[x] == Cos[x], x, Automatic},
  {"hyp-sinh",         "S", Sinh[x] == 1, x, Automatic},
  {"hyp-affine",       "S", (Cosh[x] + 1)/3 == 1, x, Reals},
  {"trig-arcsin",      "S", ArcSin[x]/2 == Pi/12, x, Automatic},
  {"trig-arctan-aff",  "S", 2 (ArcTan[x] + 1) == 2 + Pi/2, x, Automatic},
  (* ---- special functions ---- *)
  {"sf-erf",           "S", (1 + Erf[s])/2 == 1/4, s, Automatic},
  {"sf-erf-plain",     "S", Erf[s] == 1/2, s, Automatic},
  {"sf-erf-deep",      "S", 3 ((1 + Erf[s])/2 - 1) == -1, s, Automatic},
  {"sf-erfc",          "S", Erfc[s]/2 == 1/3, s, Automatic},
  {"sf-productlog",    "S", x E^x == 3, x, Automatic},
  {"sf-productlog-aff","S", (x E^x + 1)/2 == 2, x, Automatic},
  {"sf-lambert-lin",   "S", x == E^(-x), x, Automatic},
  {"sf-gamma-inv",     "S", 2 (InverseErf[x] + 1) == 3, x, Automatic},
  {"sf-erf-param",     "S", (a + Erf[s])/b == c, s, Automatic},
  {"sf-productlog-par","S", a x E^(b x) == c, x, Automatic},
  {"exp-imag",         "S", E^(I x) == I, x, Automatic},
  {"exp-recip",        "S", E^x + E^(-x) == 3, x, Automatic},
  {"exp-half",         "S", 2 E^(x/2) == E^x, x, Automatic},
  {"exp-cosh-reals",   "S", (E^x + E^(-x))/2 == 2, x, Reals},
  {"log-power",        "S", Log[x^2] == 2, x, Automatic},
  {"log-ratio",        "S", Log[x] - Log[x - 1] == 1, x, Automatic},
  {"rad-nested-aff",   "S", 2 (Sqrt[x + 1] - 1) == 2, x, Automatic},
  {"rad-poly-in-sqrt", "S", x - 3 Sqrt[x] + 2 == 0, x, Automatic},
  {"abs-lin",          "S", Abs[x - 1] == 2, x, Reals},
  {"trig-double",      "S", Sin[2 x] == Sin[x], x, Automatic},
  {"trig-cot",         "S", 1/Tan[x] == 1, x, Automatic},
  {"trig-param",       "S", a Sin[x] == b, x, Automatic},
  {"hyp-tanh-aff",     "S", (1 - Tanh[x])/2 == 1/4, x, Automatic},
  (* ---- documented examples (docs/spec/builtins/solutions-of-equations.md) ---- *)
  {"doc-exp-bases",    "S", 4^x == 8^(x + 1), x, Automatic},
  {"doc-exp-ratio",    "S", 2^x == 3^x, x, Automatic},
  {"doc-exp-ax-reals", "S", 2^(a x) == 8, x, Reals},
  {"doc-exp-a-reals",  "S", 2^x == a, x, Reals},
  {"doc-exp-int",      "S", 3^x == 81, x, Integers},
  {"doc-unity",        "S", z^2 + z + 1 == 0, z, Automatic},
  {"doc-prod-param",   "S", (1 - 4 x) (1 + 3 y) == 0, x, Automatic},
  {"doc-lin-param",    "S", 2 (1 + y) x == 1, x, Automatic},
  {"doc-cos1",         "S", Cos[x] == 1, x, Automatic},
  {"doc-lambert",      "S", x Exp[x] == 1, x, Automatic},
  {"doc-lambert-2x",   "S", x 2^x == 3, x, Reals},
  {"doc-sinh-sqrt",    "S", Sinh[x] == Sqrt[a], x, Reals},
  {"doc-cosh-pos",     "S", Cosh[x] == 2 && x > 0, x, Reals},
  {"doc-abs-quad",     "S", Abs[x^2 - 4] == 5, x, Automatic},
  {"doc-mixed-prod",   "S", (y^2 - 1) Cos[y] == 0, y, Automatic},
  {"doc-x-sin",        "S", x Sin[x] == 0, x, Automatic},
  {"doc-log-sys",      "S", {a == Log[k2], b == k1}, {k1, k2}, Automatic},
  {"doc-cbrt-sqrt",    "S", Sqrt[x] + 3 x^(1/3) == 5, x, Reals},
  {"doc-cond-pow",     "S", x^a (2 - 3 x) == 0, x, Automatic},
  {"doc-int-sin",      "S", Sin[x] == 0, x, Integers},
  {"doc-int-cos",      "S", Cos[x] == Cos[2], x, Integers},
  {"doc-sec-tan",      "S", Sec[x + y] - Tan[x + y] == 0, y, Automatic},
  {"doc-exp-pos",      "S", 2^x == 8 && x > 0, x, Automatic},
  {"doc-sos-reals",    "S", x^2 + y^2 == 0, {x, y}, Reals},
  {"doc-int-family",   "S", x + y == 10, {x, y}, Integers},
  {"doc-pythag",       "S", x^2 + y^2 == 25, {x, y}, Integers},
  {"int-brocard",      "S", Factorial[n] + 1 == m^2 && n > 0 && m > 0 && n < 30, {n, m}, Integers},
  {"int-parabola",     "S", x^2 - 4 x y + 4 y^2 - 3 x == 0, {x, y}, Integers},
  {"doc-hyperbola",    "S", x y == 1, {x, y}, Automatic},
  {"doc-root-pow",     "S", (x + c)^3 == y, x, Automatic},
  (* ---- parametric multi-symbol ---- *)
  {"par-two",          "S", a (x + b)^2 == c, x, Automatic},
  {"par-sqrt",         "S", Sqrt[x - a] == b, x, Automatic},
  (* ---- domains / Element ---- *)
  {"dom-reals-sinh",   "S", Sinh[x - 1] == 0, x, Reals},
  {"dom-int-sin",      "S", Sin[Pi x/2] == 1, x, Integers},
  {"dom-reals-quad",   "S", x^2 + 1 == 2 x, x, Reals},
  (* ---- systems ---- *)
  {"sys-lin2",         "S", {x + y == 3, x - y == 1}, {x, y}, Automatic},
  {"sys-lin3",         "S", {x + y + z == 6, x - y == 1, y - z == 1}, {x, y, z}, Automatic},
  {"sys-circle-line",  "S", {x^2 + y^2 == 25, x - y == 1}, {x, y}, Automatic},
  {"sys-two-circles",  "S", {x^2 + y^2 == 1, (x - 1)^2 + y^2 == 1}, {x, y}, Automatic},
  {"sys-sumprod",      "S", {x y == 6, x + y == 5}, {x, y}, Automatic},
  {"sys-rational",     "S", {1/x + 1/y == 1, x + y == 4}, {x, y}, Automatic},
  {"sys-param",        "S", {x + y == a, x y == b}, {x, y}, Automatic},
  {"sys-exp",          "S", {E^x == y, y == 2}, {x, y}, Automatic},
  {"sys-exp-affine",   "S", {(E^x + y)/2 == 2, y == 1}, {x, y}, Automatic},
  {"sys-log",          "S", {Log[x] + y == 1, y == 1 - Log[2]}, {x, y}, Automatic},
  {"sys-trans",        "S", {z == E^x + y, y == x + 1}, {x, y}, Automatic},
  {"sys-underdet",     "S", {x + 2 y == 3}, {x, y}, Automatic},
  {"sys-reals",        "S", {x^2 + y^2 == 2, x == y}, {x, y}, Reals},
  {"sys-ineq",         "S", x^2 == 1 && y^2 == 4 && x > 0 && y > 0, {x, y}, Automatic},
  {"sys-int",          "S", {x^2 + y^2 == 25, x - y == 1}, {x, y}, Integers},
  {"sys-cubic-shift",  "S", {(x + 1)^3 == y, y == x + 1}, {x, y}, Automatic},
  {"sys-sin",          "S", {Sin[x] == y, y == 1/2}, {x, y}, Automatic},
  {"sys-exp-sym",      "S", {E^x + E^y == 3, x - y == 0}, {x, y}, Automatic},
  {"sys-prod",         "S", {x^2 == y, (y - 1) (y - 4) == 0}, {x, y}, Automatic},
  {"sys-lin-param",    "S", {a x + y == 1, x - y == b}, {x, y}, Automatic},
  {"sys-lin-int",      "S", {2 x + 4 y == 6}, {x, y}, Integers},
  {"sys-scaled-lin",   "S", {(x + y)/2 == 3/2, 3 (x - y) == 3}, {x, y}, Automatic},
  {"sys-log-exp",      "S", {Log[x] == y, E^y == 2}, {x, y}, Automatic},
  (* ---- Reduce: equations ---- *)
  {"red-quad",         "R", x^2 - 5 x + 6 == 0, x, Reals},
  {"red-affine-exp",   "R", (1 + E^x)/2 == 3, x, Reals},
  {"red-erf",          "R", (1 + Erf[s])/2 == 1/4, s, Reals},
  {"red-rad",          "R", Sqrt[x + 5] == x - 1, x, Reals},
  {"red-param-lin",    "R", a x + b == 0, x, Automatic},
  {"red-cx-quad",      "R", x^2 + 1 == 0, x, Automatic},
  {"red-log",          "R", (Log[x] - 1)/2 == 1, x, Reals},
  {"red-cx-fact",      "R", (x - 1) (x + 2) == 0, x, Automatic},
  {"red-exp-quad",     "R", E^(2 x) - 3 E^x + 2 == 0, x, Reals},
  {"red-param-quad",   "R", x^2 == a, x, Reals},
  (* ---- Reduce: inequalities ---- *)
  {"ineq-lin",         "R", 2 x + 3 > 5, x, Reals},
  {"ineq-quad",        "R", x^2 - 3 x + 2 < 0, x, Reals},
  {"ineq-quad-fact",   "R", (x - 1) (x - 2) <= 0, x, Reals},
  {"ineq-rat",         "R", 1/(x - 1) > 2, x, Reals},
  {"ineq-rat-sum",     "R", x/(x + 1) >= 1/2, x, Reals},
  {"ineq-exp",         "R", (E^x + 1)/2 > 3, x, Reals},
  {"ineq-log",         "R", Log[x] < 1, x, Reals},
  {"ineq-log-affine",  "R", 2 (Log[x] + 1) < 4, x, Reals},
  {"ineq-sqrt",        "R", Sqrt[x] > x - 2, x, Reals},
  {"ineq-abs",         "R", Abs[x - 1] < 2, x, Reals},
  {"ineq-cubic",       "R", x^3 - x >= 0, x, Reals},
  {"ineq-conj",        "R", x^2 < 4 && x > -1, x, Reals},
  {"ineq-erf",         "R", (1 + Erf[x])/2 < 3/4, x, Reals},
  {"ineq-param",       "R", a x > 1 && a > 0, x, Reals},
  {"ineq-arctan",      "R", 3 ArcTan[x] - 1 > 0, x, Reals},
  {"ineq-scaled-quad", "R", 3 (x^2 - 1)/2 < 0, x, Reals},
  {"ineq-exp-quad",    "R", E^(2 x) - 3 E^x + 2 > 0, x, Reals},
  {"ineq-mult-root",   "R", (x - 1)^2 (x - 3) > 0, x, Reals},
  {"ineq-log-sq",      "R", Log[x]^2 < 1, x, Reals},
  {"ineq-rad-aff",     "R", 2 (Sqrt[x + 1] - 1) <= 2, x, Reals},
  {"ineq-recip",       "R", 1/(1/x + 1) < 1/2, x, Reals},
  {"ineq-param-quad",  "R", x^2 < a, x, Reals},
  {"red-excl",         "R", x^2 == 1 && x != 1, x, Automatic},
  {"red-uneq",         "R", x^2 != 1, x, Automatic},
  {"red-trig-box",     "R", Sin[x] == 0 && 0 < x < 10, x, Reals},
  {"ineq-quad-box",    "R", x^2 - 2 x - 3 >= 0 && x < 5, x, Reals},
  {"ineq-abs-sum",     "R", Abs[x] + Abs[x - 1] < 3, x, Reals},
  {"ineq-exp-scaled",  "R", 2 (E^x - 1) (E^x - 2) < 0, x, Reals},
  {"red-poly-cx-par",  "R", (x - a) (x + a) == 0, x, Automatic}
};

(* ------------------------------------------------------------------ *)
(* Baseline: known divergences, "label|variant|CATEGORY" -> reason.     *)
(* ------------------------------------------------------------------ *)

$sfiBaseline = {
  {"doc-exp-ax-reals|element|UNEVAL",
   "Element[x, Reals] leaves the parameter a complex, so the statement is not the Reals-domain one; the Complexes answer's reality depends on a, which neither path decides"},
  {"doc-sinh-sqrt|element|UNEVAL",
   "as doc-exp-ax-reals: the reality of the solution depends on the free parameter a"},
  {"red-param-quad|element|UNEVAL",
   "as doc-exp-ax-reals: x == +-Sqrt[a] is real only for a >= 0 with a complex"},
  {"doc-x-sin|trigtoexp|EXTRA",
   "principal values are a per-kernel convention of the zero-product split: Sin[x] == 0 keeps ArcSin's branch (x == 0), its exponential spelling keeps Log's branch of each root u = E^(I x) = +-1 (x == 0, Pi); both are generic subsets of the full family"},
  {"doc-int-cos|trigtoexp|UNEVAL",
   "the u-roots of u^2 - 2 Cos[2] u + 1 come out as radicals in E^(2 I), not as E^(+-2 I); their integer membership is then undecided (the polynomial solver does not factor over the transcendental coefficient field)"},
  {"ineq-param|base|BASE-UNEVAL",
   "a capability gap, not a form dependence: Reduce does not decide a parametric linear inequality a x > 1 && a > 0 in any spelling"},
  {"ineq-param-quad|base|BASE-UNEVAL",
   "a capability gap: Reduce does not decide x^2 < a over the Reals for a symbolic a in any spelling"}
};

(* ------------------------------------------------------------------ *)
(* Variants                                                            *)
(* ------------------------------------------------------------------ *)

sfiVarList[v_List] := v;
sfiVarList[v_] := {v};

sfiRelQ[e_] := MatchQ[e, (Equal | Less | Greater | LessEqual | GreaterEqual)[_, _]];

sfiFlip = {Equal -> Equal, Less -> Greater, Greater -> Less,
           LessEqual -> GreaterEqual, GreaterEqual -> LessEqual};

(* The equivalent spellings of one relation l op r. *)
sfiRelVariants[rel_, vl_] := Module[{op, l, r, d, fop, out, sc},
  op = Head[rel]; l = rel[[1]]; r = rel[[2]]; d = l - r;
  fop = op /. sfiFlip;
  sc = 2 + Sqrt[3];
  out = {
    {"swap",        fop[r, l]},
    {"oneside",     op[d, 0]},
    {"zero-left",   fop[0, d]},
    {"neg",         fop[Expand[-d], 0]},
    {"expand",      op[Expand[l], Expand[r]]},
    {"expand-diff", op[Expand[d], 0]},
    {"expandall",   op[ExpandAll[l], ExpandAll[r]]},
    {"factor-diff", op[Factor[d], 0]},
    {"together",    op[Together[d], 0]},
    {"simplify",    op[Simplify[l], Simplify[r]]},
    {"collect",     op[Collect[d, vl], 0]},
    {"scale3",      op[3 l, 3 r]},
    {"scale-frac",  op[l/7, r/7]},
    {"scale-sym",   op[sc l, sc r]},
    {"scale-neg",   fop[-2 l, -2 r]},
    {"nest-affine", op[(d + 5)/2, 5/2]},
    {"nest-deep",   op[3 (2 (d/6 + 1) - 1), 3]},
    {"shift",       op[l + 1, r + 1]},
    {"shift-sym",   op[l + Pi, r + Pi]}
  };
  If[Length[vl] == 1,
     AppendTo[out, {"apart", op[Apart[d, vl[[1]]], 0]}]];
  If[!FreeQ[{l, r}, Sin | Cos | Tan | Sinh | Cosh | Tanh],
     out = Join[out, {
       {"trigtoexp",  op[TrigToExp[l], TrigToExp[r]]},
       {"trigexpand", op[TrigExpand[l], TrigExpand[r]]}}]];
  If[op === Equal && FreeQ[r, Alternatives @@ vl] && NumericQ[r] && r =!= 0,
     AppendTo[out, {"ratio", l/r == 1}]];
  out
];

(* The equivalent spellings of a whole statement. *)
sfiVariants[stmt_, vars_] := Module[{vl = sfiVarList[vars], out = {}, eqs, n},
  Which[
    sfiRelQ[stmt],
      out = Map[{#[[1]], #[[2]], vars} &, sfiRelVariants[stmt, vl]],
    MatchQ[stmt, _List | _And],
      eqs = List @@ stmt; n = Length[eqs];
      out = {
        {"reverse",   Head[stmt] @@ Reverse[eqs], vars},
        {"rotate",    Head[stmt] @@ RotateLeft[eqs], vars},
        {"and-form",  If[Head[stmt] === List, And @@ eqs, List @@ eqs], vars},
        {"vars-rev",  stmt, If[ListQ[vars], Reverse[vars], vars]}};
      Do[
        With[{tag = sfiVTit},
          out = Append[out,
            {"each-" <> tag,
             Head[stmt] @@ Table[
               If[sfiRelQ[eqs[[sfiIit]]],
                  sfiPick[sfiRelVariants[eqs[[sfiIit]], vl], tag, eqs[[sfiIit]]],
                  eqs[[sfiIit]]], {sfiIit, n}],
             vars}]],
        {sfiVTit, {"swap", "oneside", "expand", "factor-diff", "scale3", "nest-affine",
              "together", "scale-sym"}}]
  ];
  (* keep only well-formed, non-trivial statements *)
  Select[out, FreeQ[#[[2]], True | False] || MatchQ[#[[2]], _And | _List] &]
];

sfiPick[vs_, tag_, dflt_] := Module[{c = Cases[vs, {tag, e_} :> e]},
  If[c === {}, dflt, First[c]]];

(* A domain argument and the matching Element condition. *)
sfiDomainVariant[stmt_, vars_, dom_] :=
  If[MemberQ[{Reals, Integers}, dom],
     {{"element", And[stmt /. List -> And, Element[vars, dom]], vars, Automatic}},
     {}];

(* ------------------------------------------------------------------ *)
(* Running the solver                                                  *)
(* ------------------------------------------------------------------ *)

$sfiSolveTime = 0;
SetAttributes[sfiTimed, HoldFirst];
sfiTimed[e_] := Module[{t0 = AbsoluteTime[], r},
  r = Quiet[TimeConstrained[e, $sfiTimeout, $Aborted]];
  $sfiSolveTime += AbsoluteTime[] - t0;
  r];

sfiRun["S", stmt_, vars_, dom_] := sfiTimed[
  If[dom === Automatic, Solve[stmt, vars], Solve[stmt, vars, dom]]];
sfiRun["R", stmt_, vars_, dom_] := sfiTimed[
  If[dom === Automatic, Reduce[stmt, vars], Reduce[stmt, vars, dom]]];

sfiStatus["S", r_] := Which[
  r === $Aborted, "timeout",
  !FreeQ[r, Solve], "uneval",
  ListQ[r], "ok",
  True, "uneval"];
sfiStatus["R", r_] := Which[
  r === $Aborted, "timeout",
  !FreeQ[r, Reduce], "uneval",
  True, "ok"];

(* ------------------------------------------------------------------ *)
(* Points of a Solve answer                                            *)
(* ------------------------------------------------------------------ *)

sfiParams[stmt_, vars_] := Select[
  Union[Cases[stmt, _Symbol, {0, Infinity}]],
  !NumericQ[#] && !MemberQ[sfiVarList[vars], #] &&
  !MemberQ[Attributes[#], Protected] &];

(* Two fixed parameter assignments: all positive, then mixed signs. *)
sfiParamSamples[ps_] := {
  Table[ps[[j]] -> (7 + 4 j)/(3 + j), {j, Length[ps]}],
  Table[ps[[j]] -> (-1)^j (5 + 3 j)/(2 + 2 j), {j, Length[ps]}]};

sfiUnboundSample = {5/7, -3/11, 9/13, -2/3};

sfiTruth[c_] := Module[{t = c},
  If[t === True || t === False, Return[t]];
  t = Quiet[Simplify[c]];
  If[t === True || t === False, Return[t]];
  t = Quiet[N[c, $sfiPrec]];
  If[t === True || t === False, t, Indeterminate]];

(* Decide every ConditionalExpression; Undefined when False. *)
sfiDecide[e_] := e /. ConditionalExpression[v_, c_] :>
  With[{t = sfiTruth[c]}, If[t === True, v, Undefined]];

(* NumberQ alone would accept Overflow[] (an overflowed MPFR value). *)
sfiNumQ[e_] := NumberQ[e] && FreeQ[e, Overflow | Underflow];

sfiNumVec[e_] := Module[{n = Quiet[N[e, $sfiPrec]]},
  If[VectorQ[n, sfiNumQ], n, $Failed]];

sfiCs[e_] := Union[Cases[e, C[_], {0, Infinity}]];

(* All numeric points of one rule list, with C[k] in -w..w. *)
sfiRulePoints[rl_, vl_, P_, w_] := Module[
  {keys, unb, vals, cs, tuples, pts = {}, v},
  keys = If[ListQ[rl], rl[[All, 1]], {}];
  unb = Select[vl, !MemberQ[keys, #] &];
  vals = (vl /. rl) /. Thread[unb -> Take[sfiUnboundSample, Length[unb]]] /. P;
  cs = sfiCs[vals];
  tuples = If[cs === {}, {{}}, Tuples[Range[-w, w], Length[cs]]];
  Do[
    v = sfiNumVec[sfiDecide[vals /. Thread[cs -> sfiTit]]];
    If[v =!= $Failed, AppendTo[pts, v]],
    {sfiTit, tuples}];
  pts
];

sfiPoints[sol_, vl_, P_, w_] :=
  Flatten[Map[sfiRulePoints[#, vl, P, w] &, sol], 1];

sfiClose[p_, q_] := Max[Abs[p - q]] <= $sfiTol (1 + Max[Abs[p]]);

(* Is the point p in answer sol?  Unbound variables are set from p. *)
sfiContains[sol_, vl_, P_, p_] := Module[{found = False, sfiRLit, keys, unb, vals, cs, w, tuples, v},
  Do[
    If[!found,
      keys = If[ListQ[sfiRLit], sfiRLit[[All, 1]], {}];
      unb = Select[vl, !MemberQ[keys, #] &];
      vals = (vl /. sfiRLit) /. Thread[unb -> (p[[Flatten[Position[vl, #] & /@ unb]]])] /. P;
      cs = sfiCs[vals];
      w = Switch[Length[cs], 0, 0, 1, 12, 2, 5, _, -1];
      If[w < 0, found = True,
        tuples = If[cs === {}, {{}}, Tuples[Range[-w, w], Length[cs]]];
        Do[
          If[!found,
            v = sfiNumVec[sfiDecide[vals /. Thread[cs -> sfiTit]]];
            If[v =!= $Failed && sfiClose[v, p], found = True]],
          {sfiTit, tuples}]]],
    {sfiRLit, sol}];
  found
];

(* Does the point satisfy the (original) statement at parameters P? *)
sfiSatisfies[stmt_, vl_, P_, p_] := Module[{sub, rels, ok = True, r, d, sc},
  (* the point must lie in the domain of the problem *)
  If[$sfiDom === Reals && Max[Abs[Im[p]]] > $sfiTol (1 + Max[Abs[p]]), Return[False]];
  If[$sfiDom === Integers && Max[Abs[p - Round[Re[p]]]] > $sfiTol (1 + Max[Abs[p]]), Return[False]];
  sub = Join[Thread[vl -> p], P];
  rels = Cases[{stmt /. And -> List}, _Equal | _Less | _Greater | _LessEqual | _GreaterEqual | _Unequal, Infinity];
  Do[
    If[ok,
      If[Head[sfiRELit] === Equal,
        d = Quiet[N[(sfiRELit[[1]] - sfiRELit[[2]]) /. sub, $sfiPrec]];
        sc = Quiet[N[Abs[sfiRELit[[1]] /. sub] + Abs[sfiRELit[[2]] /. sub], $sfiPrec]];
        (* a pole or an undefined value (ComplexInfinity, Indeterminate) is
         * not a solution *)
        If[!sfiNumQ[d] || !sfiNumQ[sc] || Abs[d] > 10^-15 (1 + sc), ok = False],
        r = sfiTruth[sfiRELit /. sub];
        If[r === False, ok = False]]],
    {sfiRELit, rels}];
  ok
];

(* ------------------------------------------------------------------ *)
(* Comparing two Solve answers                                         *)
(* ------------------------------------------------------------------ *)

(* Returns a list of {category, detail}. *)
sfiCompareSolve[stmt_, vars_, base_, var_] := Module[
  {vl = sfiVarList[vars], ps, Ps, out = {}, pb, pv, missing = 0, extra = 0, unsB = 0, unsV = 0},
  ps = sfiParams[stmt, vars];
  Ps = sfiParamSamples[ps];
  Do[
    pb = sfiPoints[base, vl, sfiPPit, 2];
    pv = sfiPoints[var, vl, sfiPPit, 2];
    Do[If[!sfiSatisfies[stmt, vl, sfiPPit, sfiPit], unsB++], {sfiPit, pb}];
    Do[If[!sfiSatisfies[stmt, vl, sfiPPit, sfiPit], unsV++], {sfiPit, pv}];
    Do[If[sfiSatisfies[stmt, vl, sfiPPit, sfiPit] && !sfiContains[var, vl, sfiPPit, sfiPit], missing++], {sfiPit, pb}];
    Do[If[sfiSatisfies[stmt, vl, sfiPPit, sfiPit] && !sfiContains[base, vl, sfiPPit, sfiPit], extra++], {sfiPit, pv}],
    {sfiPPit, Ps}];
  If[unsV > 0, AppendTo[out, {"UNSOUND", "variant has " <> ToString[unsV] <> " point(s) off the equations"}]];
  If[unsB > 0, AppendTo[out, {"UNSOUND-BASE", "base has " <> ToString[unsB] <> " point(s) off the equations"}]];
  If[missing > 0, AppendTo[out, {"MISSING", ToString[missing] <> " base point(s) not in the variant"}]];
  If[extra > 0, AppendTo[out, {"EXTRA", ToString[extra] <> " variant point(s) not in the base"}]];
  out
];

(* ------------------------------------------------------------------ *)
(* Comparing two Reduce answers                                        *)
(* ------------------------------------------------------------------ *)

sfiAtomValues[f_, x_] := Module[{atoms},
  atoms = Cases[f, (Equal | Less | Greater | LessEqual | GreaterEqual | Unequal | Inequality)[__],
                {0, Infinity}];
  Union[Select[Flatten[Map[List @@ # &, atoms]],
               FreeQ[#, x] && !MemberQ[{Less, Greater, LessEqual, GreaterEqual, Equal, Unequal}, #] &]]];

sfiEvalAt[f_, sub_] := Module[{t = f /. sub},
  If[t === True || t === False, Return[t]];
  sfiTruth[t]];

sfiCompareReduce[stmt_, vars_, base_, var_] := Module[
  {vl = sfiVarList[vars], ps, Ps, x, pts, out = {}, bad = 0, eps = 1/1000, b, v, sub, vals},
  If[Length[vl] != 1, Return[{}]];
  x = vl[[1]];
  ps = sfiParams[stmt, vars];
  Ps = sfiParamSamples[ps];
  Do[
    vals = Select[Quiet[sfiAtomValues[{base, var} /. sfiPPit, x]], NumericQ];
    vals = Select[vals, Quiet[Im[N[#]] == 0] &];
    pts = Union[Join[vals, vals + eps, vals - eps,
                     {-37/3, -5, -2, -1/2, 0, 1/3, 3/2, 7/3, 4, 11, 101/7}]];
    Do[
      sub = Join[{x -> sfiPTit}, sfiPPit];
      b = sfiEvalAt[base, sub];
      v = sfiEvalAt[var, sub];
      If[(b === True && v === False) || (b === False && v === True), bad++],
      {sfiPTit, pts}],
    {sfiPPit, Ps}];
  If[bad > 0, AppendTo[out, {"DIFFER", ToString[bad] <> " sample point(s) disagree"}]];
  out
];

(* ------------------------------------------------------------------ *)
(* Driver                                                              *)
(* ------------------------------------------------------------------ *)

$sfiFound = {};
$sfiDom = Automatic;      (* the domain of the case being compared *)
$sfiCalls = 0;
$sfiPairs = 0;
$sfiBothUneval = 0;

sfiShort[e_] := Module[{s = ToString[e, InputForm]},
  If[StringLength[s] > 160, StringTake[s, 160] <> "...", s]];

sfiRecord[label_, vtag_, cat_, detail_, stmt_] := (
  AppendTo[$sfiFound, {label <> "|" <> vtag <> "|" <> cat, detail, sfiShort[stmt]}]);

sfiCase[{label_, kind_, stmt_, vars_, dom_}] := Module[
  {base, bst, variants, vstmt, vvars, vdom, r, st, cmp},
  $sfiDom = dom;
  base = sfiRun[kind, stmt, vars, dom]; $sfiCalls++;
  bst = sfiStatus[kind, base];
  variants = Join[
    Map[Append[#, dom] &, sfiVariants[stmt, vars]],
    sfiDomainVariant[stmt, vars, dom]];
  (* distinct statements only *)
  variants = DeleteDuplicatesBy[variants, {#[[2]], #[[3]], #[[4]]} &];
  variants = Select[variants, !({#[[2]], #[[3]], #[[4]]} === {stmt, vars, dom}) &];
  Do[
    vstmt = sfiVTit[[2]]; vvars = sfiVTit[[3]]; vdom = sfiVTit[[4]];
    r = sfiRun[kind, vstmt, vvars, vdom]; $sfiCalls++; $sfiPairs++;
    st = sfiStatus[kind, r];
    Which[
      bst === "ok" && st === "uneval", sfiRecord[label, sfiVTit[[1]], "UNEVAL", "variant unevaluated", vstmt],
      bst === "uneval" && st === "ok", sfiRecord[label, sfiVTit[[1]], "UNEVALBASE", sfiShort[r], vstmt],
      bst === "ok" && st === "timeout", sfiRecord[label, sfiVTit[[1]], "TIMEOUT", "variant timed out", vstmt],
      bst === "timeout" && st === "ok", sfiRecord[label, sfiVTit[[1]], "TIMEOUT", "base timed out", vstmt],
      bst === "uneval" && st === "uneval", $sfiBothUneval++,
      bst === "ok" && st === "ok",
        cmp = If[kind === "S",
                 sfiCompareSolve[stmt, vars, base, r],
                 sfiCompareReduce[stmt, vars, base, r]];
        Do[sfiRecord[label, sfiVTit[[1]], sfiCit[[1]], sfiCit[[2]], vstmt], {sfiCit, cmp}]
    ],
    {sfiVTit, variants}];
  If[bst =!= "ok", sfiRecord[label, "base", "BASE-" <> ToUpperCase[bst], "base form not answered", stmt]];
];

$sfiT0 = AbsoluteTime[];
Do[sfiCase[sfiCit], {sfiCit, $sfiCorpus}];
$sfiElapsed = AbsoluteTime[] - $sfiT0;

(* ------------------------------------------------------------------ *)
(* Report + ratchet                                                    *)
(* ------------------------------------------------------------------ *)

$sfiKeys = $sfiFound[[All, 1]];
$sfiBaseKeys = If[$sfiBaseline === {}, {}, $sfiBaseline[[All, 1]]];
$sfiNew = Select[$sfiFound, !MemberQ[$sfiBaseKeys, #[[1]]] &];
$sfiFixed = Select[$sfiBaseKeys, !MemberQ[$sfiKeys, #] &];

Do[Print[StringJoin[sfiFit[[1]], "\t", sfiFit[[2]], "\t", sfiFit[[3]]]], {sfiFit, $sfiFound}];
Print["---"];
Print["cases: ", Length[$sfiCorpus], "  solver calls: ", $sfiCalls,
      "  variant pairs: ", $sfiPairs, "  both-unevaluated pairs: ", $sfiBothUneval];
Print["divergences: ", Length[$sfiFound], "  (baseline ", Length[$sfiBaseKeys],
      ", new ", Length[$sfiNew], ", fixed ", Length[$sfiFixed], ")"];
Print["by category: ", Map[{#[[1]], #[[2]]} &,
      Tally[Map[Last[StringSplit[#, "|"]] &, $sfiKeys]]]];
Print["elapsed: ", N[$sfiElapsed], " s  (in the solvers: ", N[$sfiSolveTime], " s)"];
If[$sfiFixed =!= {}, Print["no longer divergent (delete from $sfiBaseline): ", $sfiFixed]];
If[$sfiNew =!= {},
   Print["NEW divergences:"]; Do[Print["  ", sfiFit[[1]]], {sfiFit, $sfiNew}];
   Exit[1]];
Exit[0];
