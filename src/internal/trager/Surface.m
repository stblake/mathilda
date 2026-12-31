(* ::Package:: *)

(* ========================================================================== *)
(* Surface.m -- a radical tower or compositum as ONE plane curve, for the     *)
(*              general engine (GeneralPipeline.m).                           *)
(*                                                                            *)
(* Reached only after the simple-radical, Kummer and Unnest routes declined   *)
(* (Pipeline.m, tragerIntegrateBody).  The integrand's radicals are gathered  *)
(* into atoms rho_i = b_i^(1/q_i), one per radicand (q_i the lcm of the       *)
(* indices it carries), each b_i rational in x and the atoms inside it        *)
(* (nested radicals), ordered innermost first.  With symbols t_i the atoms    *)
(* satisfy                                                                    *)
(*     den(b_i) t_i^(q_i) - num(b_i)(x, t_1, ..., t_(i-1)) = 0,               *)
(* and a primitive element theta = Sum c_i t_i (small integers c_i) generates *)
(* the field.  A lexicographic Groebner basis of these relations and          *)
(* theta - Sum c_i t_i, t_1 > ... > t_k > theta > x, gives                    *)
(*   - the eliminant in (x, theta): its irreducible factor that vanishes at   *)
(*     the numerical value of the actual radicals (principal branches, at a   *)
(*     sample point) is the curve F(x, theta) = 0;                            *)
(*   - for each atom an element linear in it, h_i t_i - p_i (shape position), *)
(*     so t_i = p_i/h_i in Q(x)[theta]/(F), checked at the sample point.      *)
(* Coefficient vectors c are tried in a fixed order until every atom is in    *)
(* shape position and F has the full degree [Q(x)(rho) : Q(x)] (the product   *)
(* of the relative degrees found by the eliminants); otherwise None (the      *)
(* caller declines).  The integrand becomes a rational function of x and      *)
(* theta; an antiderivative comes back through theta -> Sum c_i rho_i and is   *)
(* returned only after the caller's verification by differentiation.         *)
(* ========================================================================== *)

radicalAtoms::usage = "radicalAtoms[f, x] is {{b_1, q_1}, ..., {b_k, q_k}}: one atom b^(1/q) per distinct radicand b (q the lcm of the denominators of the exponents it carries in f), ordered so that every radicand mentions only earlier atoms (innermost first); None when f has no radical.";
radicalAtoms[f_, x_Symbol] := Module[{pows, bases, atoms, depth},
  pows = radicalPowers[f, x];
  If[pows === {}, Return[None, Module]];
  bases = DeleteDuplicates[pows[[All, 1]]];
  (* atoms inside a radicand come first: order by nesting depth *)
  depth[b_] := 1 + Max[Join[{0}, depth /@ DeleteDuplicates[Cases[b, Power[bb_, _Rational] /; !FreeQ[bb, x] :> bb, {0, Infinity}]]]];
  atoms = Table[{b, LCM @@ (Denominator[#[[2]]] & /@ Select[pows, #[[1]] === b &])}, {b, bases}];
  SortBy[atoms, depth[#[[1]]] &]];

surfaceParamSample::usage = "surfaceParamSample[] is the numerical stand-in of the parameters (tragerParams) at which the branch of the radicals is read: {} without parameters. Over Q(params) the curve is the irreducible factor over Q[x, params] of an eliminant, and the principal branch of the radicals, an analytic function of (x, params) on an open set, lies on one factor there; reading it at (x0, p0) for one generic p0 is reading it on that open set (identity theorem). Uniqueness of the vanishing factor at the point is checked as over Q.";
surfaceParamSample[] := With[{ps = MapIndexed[#1 -> (23 + 6 First[#2])/(7 + 2 First[#2]) &, tragerParams]},
  If[tragerSampleValues === {}, ps,
    Function[r, With[{v = r[[1]] /. tragerSampleValues}, If[v === r[[1]], r, r[[1]] -> (v /. ps)]]] /@ ps]];

tragerSampleValues::usage = "tragerSampleValues is a list of rules symbol -> exact constant for parameters that stand for a constant (brHideConstants, Bronstein's general engine): their sample value is that constant.";
tragerSampleValues = {};

atomRules::usage = "atomRules[atoms, ts] is the replacement rules b_i^r -> t_i^(r q_i) taking every radical power of the atoms to integer powers of the symbols ts.";
atomRules[atoms_List, ts_List] := Table[
  With[{b = atoms[[i, 1]], q = atoms[[i, 2]], t = ts[[i]]}, Power[b, r_Rational] :> t^(r q)],
  {i, Length[atoms]}];

curveFromRadicals::usage = "curveFromRadicals[f, x, y] is <|\"F\" -> F(x, y), \"f\" -> f(x, y), \"theta\" -> Sum c_i rho_i|> -- the integrand f as a rational function on the curve F(x, y) = 0 (F over Q, irreducible), y standing for the primitive element theta of the field of f's radicals -- or None when the construction does not apply (no radical, a radicand outside Q(x)(atoms), no shape position, an approximate number).";
curveFromRadicals[f_, x_Symbol, y_Symbol] := Module[
  {atoms, k, ts, rules, rels, x0 = 37/17, vals, cs, res = None, K0},
  (* approximate numbers only: an exact complex (I, Q(i)) is a constant of the
     Gaussian field, which the engine supports (R6-D02: Sqrt[I + Sqrt[x^3 + 1]]
     was declined here in 0.01 s while the curve entry decided it) *)
  If[!FreeQ[f, _Real | Complex[_Real, _] | Complex[_, _Real]], Return[None, Module]];
  atoms = radicalAtoms[f, x];
  If[atoms === None || Length[atoms] === 0, Return[None, Module]];
  k = Length[atoms];
  ts = Table[Unique["ts"], {k}];
  rules = atomRules[atoms, ts];
  (* radical constants (tragerAlgConstants, the radical engine's convention):
     written in the primitive element g of constNF[], with mu(g) = 0 joined to
     the relations and g the lowest variable; the curve is then over
     Q(constants) *)
  K0 = If[tragerAlgConstants =!= {} && !FreeQ[f, (_Power | _Root)?tragerConstAtomQ], constNF[], None];
  (* relations t_i^q den(b_i) - num(b_i), b_i in the earlier atoms *)
  rels = Table[
    With[{bt = Together[atoms[[i, 1]] /. Take[rules, i - 1]]},
      With[{bk = If[K0 === None, bt, bt /. c : (_Power | _Root)?tragerConstAtomQ :> fieldConstRep[K0, c]]},
        If[!FreeQ[bk, x^_Rational | Power[_, _Rational] | Root], Return[None, Module]];
        Expand[ts[[i]]^atoms[[i, 2]] Denominator[bk] - Numerator[bk]]]],
    {i, k}];
  (* the actual radicals at the sample point, principal branches *)
  vals = N[Table[atoms[[i, 1]]^(1/atoms[[i, 2]]) /. Prepend[surfaceParamSample[], x -> x0], {i, k}], 100];
  (* the integrand's own field first, when it is a proper subfield (below) *)
  If[K0 === None && tragerAlgConstants === {} && TrueQ[tragerOption["IntegrandField"]],
    res = curveFromIntegrandField[f, x, y, atoms, ts, rules, rels, x0, vals]];
  (* the outermost atom alone, when every inner atom is a polynomial in it
     (below): no Groebner basis, and the smallest curve of the tower *)
  If[res === None && K0 === None && TrueQ[tragerOption["OuterAtomElement"]],
    res = curveFromOuterAtom[f, x, y, atoms, ts, rules, rels, x0, vals]];
  cs = Join[{ConstantArray[1, k]}, Table[Table[1 + Mod[j i, 5], {i, k}], {j, 1, 6}]];
  Do[
    If[res === None, res = curveFromAtoms[f, x, y, atoms, ts, rules, rels, c, x0, vals, K0]],
    {c, cs}];
  res];

(* -------------------------------------------------------------------------- *)
(* The integrand's own field.  By Liouville's theorem an elementary integral *)
(* of f lies in Kbar(x)(f) plus logarithms of elements of it, so the curve   *)
(* of f's minimal polynomial over Q(x) suffices (and a certificate on it is  *)
(* one for f).  When the atoms generate a larger field than f -- e.g.        *)
(* (2s - 1)^(2/3)/s^(2/3), s = Sqrt[x - 1]/Sqrt[x^2 + 1], has degree 6 while *)
(* its four atoms span degree 36 -- that curve is much smaller, and it needs *)
(* no Groebner basis: f = R(x) theta with theta the atom part of f, the      *)
(* minimal polynomial of theta is a factor of the resultant eliminant        *)
(*     Res_t1(... Res_tk(den(theta) y - num(theta), rel_k) ..., rel_1),      *)
(* (the characteristic polynomial of theta in the tower algebra, times       *)
(* factors from den(theta) = 0), picked as the unique factor vanishing at    *)
(* the numerical value of theta (principal branches, as curveFromAtoms), and *)
(* the integrand on the curve is R(x) y; nothing has to be solved for the    *)
(* atoms.  The route is taken only when deg theta is smaller than the degree *)
(* of the primitive element Sum t_i (the curve curveFromAtoms tries first),  *)
(* so integrands that generate the whole tower keep their former curve.      *)
(* -------------------------------------------------------------------------- *)

resultantEliminant::usage = "resultantEliminant[num, den, rels, ts, y] is Res_t1(... Res_tk(den y - num, rel_k) ..., rel_1) for the tower relations rels (rel_i in t_1, ..., t_i), a polynomial in y and x; 0 when an elimination degenerates.";
resultantEliminant[num_, den_, rels_List, ts_List, y_Symbol] := Module[{r = Expand[den y - num]},
  Do[If[r =!= 0, r = Resultant[r, rels[[i]], ts[[i]]]], {i, Length[ts], 1, -1}];
  Expand[r]];

eliminantFactorAt::usage = "eliminantFactorAt[r, x, y, x0, v] is the unique irreducible factor of r (positive degree in y) vanishing at {x0, v} (v to 100 digits) to 40 digits relative to the size of its terms there, or None.";
surfaceSmallAt::usage = "surfaceSmallAt[p, subs] is True when the expanded expression p vanishes at the point subs (numbers to 100 digits; the parameters at surfaceParamSample[]) to 40 digits relative to the size of its terms there: |Sum t_j| < 10^-40 (1 + Sum |t_j|), the terms t_j of p evaluated to 100 digits.";
surfaceSmallAt[p_, subs_List] := With[{e = Expand[p]},
  With[{ts = N[If[Head[e] === Plus, List @@ e, {e}] /. Join[subs, surfaceParamSample[]], 100]},
    Abs[Total[ts]] < 10^-40 (1 + Total[Abs[ts]])]];

eliminantFactorAt[r_, x_Symbol, y_Symbol, x0_, v_] := Module[{cands},
  If[r === 0 || FreeQ[r, y], Return[None, Module]];
  (* relative to the terms' size: a factor of degree 54 with 80-digit
     coefficients is not small in absolute terms at a 40-digit root *)
  cands = Select[First /@ tragerFactorList[r], !FreeQ[#, y] &];
  cands = Select[Expand /@ cands, surfaceSmallAt[#, {x -> x0, y -> v}] &];
  If[Length[cands] =!= 1, None, Expand[First[cands]]]];

curveFromIntegrandField::usage = "curveFromIntegrandField[f, x, y, atoms, ts, rules, rels, x0, vals] is the curve of the minimal polynomial of the atom part theta of f = R(x) theta (see the comment above), as curveFromAtoms' Association with \"f\" -> R(x) y; None when theta generates no smaller field than Sum t_i, or a factor is not identified.";
curveFromIntegrandField[f_, x_Symbol, y_Symbol, atoms_, ts_, rules_, rels_, x0_, vals_] := Module[
  {k = Length[ts], fy, fac, alg, rat, th, thn, thd, F, Fc, thExpr, vth, vals100},
  fy = Together[f /. rules];
  If[!FreeQ[fy, Power[b_, _Rational] /; !FreeQ[b, x]], Return[None, Module]];
  fac = If[Head[fy] === Times, List @@ fy, {fy}];
  alg = Select[fac, !FreeQ[#, Alternatives @@ ts] &];
  rat = Times @@ Select[fac, FreeQ[#, Alternatives @@ ts] &];
  (* exponents of atoms with a radicand in Q(x) reduced to 0 <= e < q *)
  alg = Function[a, Module[{i, b, e},
      If[MatchQ[a, Power[_Symbol, _Integer] | _Symbol] && MemberQ[ts, If[Head[a] === Power, a[[1]], a]],
        i = First[FirstPosition[ts, If[Head[a] === Power, a[[1]], a]]];
        e = If[Head[a] === Power, a[[2]], 1];
        If[FreeQ[atoms[[i, 1]], Power[_, _Rational]],
          b = atoms[[i, 1]];
          rat = rat b^Floor[e/atoms[[i, 2]]];
          ts[[i]]^Mod[e, atoms[[i, 2]]],
          a],
        a]]] /@ alg;
  th = Together[Times @@ alg];
  If[FreeQ[th, Alternatives @@ ts], Return[None, Module]];
  thn = Numerator[th]; thd = Denominator[th];
  vals100 = N[Table[atoms[[i, 1]]^(1/atoms[[i, 2]]) /. Prepend[surfaceParamSample[], x -> x0], {i, k}], 100];
  vth = N[th /. Thread[ts -> vals100] /. Prepend[surfaceParamSample[], x -> x0], 100];
  F = eliminantFactorAt[resultantEliminant[thn, thd, rels, ts, y], x, y, x0, vth];
  If[F === None || Exponent[F, y] >= Times @@ atoms[[All, 2]], Return[None, Module]];
  (* the degree of Sum t_i, the first primitive element curveFromAtoms tries *)
  Fc = eliminantFactorAt[resultantEliminant[Total[ts], 1, rels, ts, y], x, y, x0, Total[vals100]];
  If[Fc === None || Exponent[F, y] >= Exponent[Fc, y], Return[None, Module]];
  thExpr = th /. Thread[ts -> Table[atoms[[i, 1]]^(1/atoms[[i, 2]]), {i, k}]];
  With[{fc = Together[rat y]},
    <|"F" -> F, "f" -> fc, "theta" -> thExpr,
      "toCurve" -> Function[e, If[e === f, fc, throwDecline["general curve: an expression outside the integrand's field"]]]|>]];

(* -------------------------------------------------------------------------- *)
(* The outermost atom as the primitive element.  When each relation           *)
(* t_i^q_i den(b_i) - num(b_i) is linear in the atom t_(i-1) just inside it,  *)
(* with a coefficient free of the atoms, the inner atoms are read back from   *)
(* the outer one, t_(i-1) = phi_(i-1)(x, t_k), from the outside in, and the   *)
(* curve is the numerator of rel_1(phi_1) -- its factor through the actual   *)
(* radicals at the sample point, taken only when it has the full degree      *)
(* q_1 ... q_k in y (then t_k generates the field and every atom is a        *)
(* polynomial in it: shape position without a Groebner basis).               *)
(* 1/(x - (x^2 + 1)^(1/6))^(2/7): t_1 = x - t_2^7, the curve                 *)
(* (x - y^7)^6 = x^2 + 1 at once, where the lex Groebner basis of             *)
(* y - t_1 - t_2 with the tower ran past 100 s and 1.6 GB, its shape          *)
(* positions of degree 41 in y with huge coefficients (R6-C01).               *)
(* -------------------------------------------------------------------------- *)

tragerOption["OuterAtomElement"] = True;

curveFromOuterAtom::usage = "curveFromOuterAtom[f, x, y, atoms, ts, rules, rels, x0, vals] is the curve of the outermost atom t_k as primitive element (see above), as curveFromAtoms' Association; None when an inner atom is not read back linearly, or the curve factor has less than the full degree.";
curveFromOuterAtom[f_, x_Symbol, y_Symbol, atoms_, ts_, rules_, rels_, x0_, vals_] := Module[
  {k = Length[ts], phi, r, c, F0, F, deg, fy},
  If[k < 2, Return[None, Module]];
  phi = Table[None, {k}];
  phi[[k]] = y;
  Do[
    r = Expand[Together[rels[[i]] /. Thread[ts[[i ;; k]] -> phi[[i ;; k]]]]];
    r = Numerator[Together[r]];
    If[!FreeQ[r, Alternatives @@ Take[ts, i - 2]] || Exponent[r, ts[[i - 1]]] =!= 1, Return[None, Module]];
    c = Coefficient[r, ts[[i - 1]], 1];
    If[!FreeQ[c, Alternatives @@ ts] || c === 0, Return[None, Module]];
    phi[[i - 1]] = Together[-(r /. ts[[i - 1]] -> 0)/c],
    {i, k, 2, -1}];
  F0 = Numerator[Together[rels[[1]] /. ts[[1]] -> phi[[1]]]];
  deg = Times @@ atoms[[All, 2]];
  If[!PolynomialQ[F0, {x, y}] || Exponent[F0, y] < deg, Return[None, Module]];
  F = eliminantFactorAt[F0, x, y, x0, vals[[k]]];
  If[F === None || Exponent[F, y] =!= deg, Return[None, Module]];
  (* the read-back atoms are the actual radicals at the sample point *)
  If[!AllTrue[Range[k - 1], surfaceSmallAt[Numerator[phi[[#]]] - vals[[#]] Denominator[phi[[#]]], {x -> x0, y -> vals[[k]]}] &],
    Return[None, Module]];
  fy = tragerTogether[f /. rules /. Thread[ts -> phi]];
  If[!FreeQ[fy, Power[b_, _Rational] /; !FreeQ[b, x | y]], Return[None, Module]];
  <|"F" -> F, "f" -> fy, "theta" -> atoms[[k, 1]]^(1/atoms[[k, 2]]),
    "toCurve" -> With[{rl = rules, sub = Thread[ts -> phi]}, Function[e, tragerTogether[e /. rl /. sub]]]|>];

curveFromAtoms::usage = "curveFromAtoms[f, x, y, atoms, ts, rules, rels, c, x0, vals] tries the primitive element theta = c . ts (see curveFromRadicals); None when it fails.";
curveFromAtoms[f_, x_Symbol, y_Symbol, atoms_, ts_, rules_, rels_, c_List, x0_, vals_] :=
  curveFromAtoms[f, x, y, atoms, ts, rules, rels, c, x0, vals, None];
curveFromAtoms[f_, x_Symbol, y_Symbol, atoms_, ts_, rules_, rels_, c_List, x0_, vals_, K0_] := Module[
  {k = Length[ts], gb, elim, cands, F, th0, phi, lin, fy, num, den, g, back},
  (* over Q(constants): the generator g of K0 lowest, mu(g) among the
     relations; every element read back to explicit constants afterwards *)
  If[K0 === None,
    g = {}; back = Identity,
    g = {K0["t"]}; back = Function[e, Expand[constFieldReadback[K0, e]]]];
  gb = Quiet[GroebnerBasis[Join[rels, {y - c . ts}, If[K0 === None, {}, {K0["mu"]}]], Join[ts, {y, x}, g]]];
  If[!ListQ[gb] || gb === {}, Return[None, Module]];
  elim = Select[gb, FreeQ[#, Alternatives @@ ts] && !FreeQ[#, y] &];
  If[elim === {}, Return[None, Module]];
  th0 = c . vals;
  (* the irreducible factor of an eliminant vanishing at the actual value *)
  cands = Select[First /@ tragerFactorList[back[First[SortBy[elim, Exponent[#, y] &]]]], !FreeQ[#, y] &];
  (* relative to the size of the terms at the point (surfaceSmallAt), as in
     eliminantFactorAt: an absolute 10^-20 at 40 digits declined every curve
     whose eliminant has terms past 10^20 at x0 = 37/17 -- the tacnode of
     radicand x^k - 2 from k = 12 on (R6-C02, book E17) *)
  cands = Select[cands, surfaceSmallAt[#, {x -> x0, y -> th0}] &];
  If[Length[cands] =!= 1, Return[None, Module]];
  F = Expand[First[cands]];
  (* every atom linear in shape position, h t_i - p with p free of the
     earlier (higher) atoms: solved from the last atom up, the later atoms
     already expressed in (x, theta) *)
  phi = Table[None, {k}];
  Do[
    lin = Select[gb, Exponent[#, ts[[i]]] === 1 && FreeQ[#, Alternatives @@ Take[ts, i - 1]] &];
    If[lin === {}, Return[None, Module]];
    With[{g1 = Expand[back[First[SortBy[lin, LeafCount]]] /. Thread[Drop[ts, i] -> Drop[phi, i]]]},
      phi[[i]] = Together[-(g1 /. ts[[i]] -> 0)/Coefficient[g1, ts[[i]], 1]]],
    {i, k, 1, -1}];
  (* the shape values agree with the actual radicals at the sample point *)
  If[!AllTrue[Range[k], surfaceSmallAt[Numerator[phi[[#]]] - vals[[#]] Denominator[phi[[#]]], {x -> x0, y -> th0}] &],
    Return[None, Module]];
  (* the integrand on the curve *)
  fy = tragerTogether[f /. rules /. Thread[ts -> phi]];
  If[!FreeQ[fy, Power[b_, _Rational] /; !FreeQ[b, x | y]], Return[None, Module]];
  <|"F" -> F, "f" -> fy, "theta" -> c . Table[atoms[[i, 1]]^(1/atoms[[i, 2]]), {i, k}],
    "toCurve" -> With[{rl = rules, sub = Thread[ts -> phi]}, Function[e, tragerTogether[e /. rl /. sub]]]|>];

tragerIntegrateGeneralSurface::usage = "tragerIntegrateGeneralSurface[f, x, method] integrates f, whose radicals the simple-radical, Kummer and Unnest routes declined, as a function on one plane curve (curveFromRadicals, integrateGeneralCurve). The antiderivative is mapped back to the radicals and returned only when antiderivativeQ confirms it; a certificate on the curve is a certificate for f (the same field and differential). Throws a Decline when no curve is built.";
tragerIntegrateGeneralSurface[f_, x_Symbol, method_String] := Module[{y = Unique["yg"], cv, pieces, F, all = tragerAlgConstants},
  (* over Q(params): f a rational combination of the logarithmic derivatives
     of its own radical denominators, screened numerically and proved
     (kummerOwnLogand, TRAGER_PARAMETERS 33.5), before the engine over
     Q(params) -- whose residue data and divisor ideals over Q(params)[z]
     are its slow part.  An answer only: a failed screen decides nothing *)
  If[tragerParams =!= {},
    With[{own = kummerOwnLogand[f, None, x]}, If[own =!= None, Return[own, Module]]]];
  cv = curveFromRadicals[f, x, y];
  If[cv === None, throwDecline["general curve: the radicals do not give a plane curve (primitive element)"]];
  Trager`$LastEngine = "General";
  tragerVerbose[1, "general curve (curveFromRadicals, Surface.m)", "radical atoms {b, q}: b^(1/q)" -> radicalAtoms[f, x],
    "primitive element theta" -> cv["theta"], "curve F(x, y) = 0" -> cv["F"], "integrand f(x, y)" -> cv["f"]];
  pieces = constantSplit[f, cv["F"], x];
  If[Length[pieces] > 1, tragerVerbose[1, "constant split (constantSplit)", "{c_e, f_e, constants}" -> pieces]];
  F = Total[Function[pc, pc[[1]] Block[{tragerAlgConstants = pc[[3]]},
        generalAntiderivative[integrateGeneralCurve[
          If[pc[[1]] === 1 && pc[[3]] === all, cv["f"], cv["toCurve"][pc[[2]]]], cv["F"], y, x, method]]]] /@ pieces];
  F = F /. y -> cv["theta"];
  tragerVerbose[1, "back on the radicals (y -> theta)", "antiderivative" -> F];
  If[!tragerVerboseCheck[f, F, x, "the general-curve answer"], throwInternal["generalSurfaceVerification", <|"f" -> f|>]];
  (* the presentation pass, verified again (the algebraic part in the
     normal form of the radical tower, the logarithms combined) *)
  presentLogs[f, F, x]];

(* -------------------------------------------------------------------------- *)
(* Constants the curve does not need.  The integrand's constant field K may  *)
(* be larger than the field Kc of the curve's own coefficients (3^(1/3) x/w  *)
(* + w on a curve over Q(Sqrt[3])), and every basis, ideal and residue field *)
(* over K costs its degree (the van Hoeij basis: 1.5 s over Q(Sqrt[3]),      *)
(* 106 s over Q(3^(1/3), Sqrt[3])).  With K = Kc(a_1, ..., a_r), a_i = b_i^  *)
(* (1/q_i) radicals of rationals and Prod q_i = [K : Kc], the monomials a^e   *)
(* (e_i < q_i) are a basis of K over Kc, f = Sum_e a^e f_e with f_e over Kc,  *)
(* and Integrate[f] = Sum_e a^e Integrate[f_e], each on the curve over Kc.    *)
(* A certificate for one f_e is one for f: F is irreducible over K, so each   *)
(* embedding sigma of K over Kc maps an elementary integral of f to one of    *)
(* Sum_e sigma(a^e) f_e, and the matrix (sigma(a^e)) is invertible -- every   *)
(* f_e would be elementary.                                                   *)
(* -------------------------------------------------------------------------- *)

constantSplit::usage = "constantSplit[f, F, x] is {{c_e, f_e, gens_e}, ...}: f = Sum_e c_e f_e with c_e the monomials a^e (e_i < q_i) in the radical constants a_i = b_i^(1/q_i) of f that the curve F(x, y) = 0 does not mention, and f_e free of them, over the field Q(gens_e) of the other constants (see the comment above). {{1, f, tragerAlgConstants}} when there is nothing to split or the split does not apply (Root, nested or Gaussian constants; an extra constant in a denominator or under another power; [K : Kc] not Prod q_i, or F not over Kc).";
constantSplit[f_, F_, x_Symbol] := Module[
  {all = tragerAlgConstants, none, extra, rest, qs, bs, ss, deg, degc, fs, t, num, den, cl, mons, okF},
  none = {{1, f, all}};
  If[all === {} || TrueQ[tragerGeneralConstants] || TrueQ[tragerConstantI], Return[none, Module]];
  extra = Select[all, FreeQ[F, #] && MatchQ[#, Power[_?rationalNumberQ, _Rational]] &];
  If[extra === {}, Return[none, Module]];
  rest = Complement[all, extra];
  (* F over Kc = Q(rest), and [K : Kc] = Prod q_i: the monomials a^e are a
     basis of K over Kc *)
  okF = rest === {} && FreeQ[F, (_Power | _Root)?tragerConstAtomQ] ||
    rest =!= {} && !tragerFailQ[catchTrager[Block[{tragerAlgConstants = rest}, kc[constNF[], F]]]];
  If[!okF, Return[none, Module]];
  qs = Denominator[#[[2]]] & /@ extra; bs = #[[1]] & /@ extra;
  deg = Exponent[constNF[]["mu"], constNF[]["t"]];
  degc = If[rest === {}, 1, Block[{tragerAlgConstants = rest}, Exponent[constNF[]["mu"], constNF[]["t"]]]];
  If[degc Times @@ qs =!= deg, Return[none, Module]];
  (* a_i -> s_i: only exact powers b_i^(k/q_i) *)
  ss = Table[Unique["cs"], {Length[extra]}];
  fs = f /. Table[With[{b = bs[[i]], q = qs[[i]], s = ss[[i]]},
      Power[b, r_Rational /; IntegerQ[r q]] :> s^(r q)], {i, Length[extra]}];
  If[!FreeQ[fs, Alternatives @@ extra], Return[none, Module]];
  t = Together[fs];
  num = Numerator[t]; den = Denominator[t];
  If[!FreeQ[den, Alternatives @@ ss] || !PolynomialQ[num, ss], Return[none, Module]];
  (* reduce s_i^q_i -> b_i, then the coefficient of each monomial *)
  num = Expand[num];
  Do[num = Expand[num /. ss[[i]]^k_Integer /; k >= qs[[i]] :> bs[[i]]^Quotient[k, qs[[i]]] ss[[i]]^Mod[k, qs[[i]]]], {i, Length[ss]}];
  mons = Tuples[Range[0, # - 1] & /@ qs];
  cl = Table[{Times @@ (extra^e),
      Together[(If[Total[e] === 0, num, Coefficient[num, Times @@ (ss^e)]] /. Thread[ss -> 0])/den], rest}, {e, mons}];
  If[!FreeQ[cl[[All, 2]], Alternatives @@ ss], Return[none, Module]];
  Select[cl, #[[2]] =!= 0 &]];
