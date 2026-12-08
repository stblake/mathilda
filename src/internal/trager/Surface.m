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

atomRules::usage = "atomRules[atoms, ts] is the replacement rules b_i^r -> t_i^(r q_i) taking every radical power of the atoms to integer powers of the symbols ts.";
atomRules[atoms_List, ts_List] := Table[
  With[{b = atoms[[i, 1]], q = atoms[[i, 2]], t = ts[[i]]}, Power[b, r_Rational] :> t^(r q)],
  {i, Length[atoms]}];

curveFromRadicals::usage = "curveFromRadicals[f, x, y] is <|\"F\" -> F(x, y), \"f\" -> f(x, y), \"theta\" -> Sum c_i rho_i|> -- the integrand f as a rational function on the curve F(x, y) = 0 (F over Q, irreducible), y standing for the primitive element theta of the field of f's radicals -- or None when the construction does not apply (no radical, a radicand outside Q(x)(atoms), no shape position, an approximate number).";
curveFromRadicals[f_, x_Symbol, y_Symbol] := Module[
  {atoms, k, ts, rules, rels, x0 = 37/17, vals, cs, res = None},
  If[!FreeQ[f, _Real | _Complex], Return[None, Module]];
  atoms = radicalAtoms[f, x];
  If[atoms === None || Length[atoms] === 0, Return[None, Module]];
  k = Length[atoms];
  ts = Table[Unique["ts"], {k}];
  rules = atomRules[atoms, ts];
  (* relations t_i^q den(b_i) - num(b_i), b_i in the earlier atoms *)
  rels = Table[
    With[{bt = Together[atoms[[i, 1]] /. Take[rules, i - 1]]},
      If[!FreeQ[bt, x^_Rational | Power[_, _Rational]], Return[None, Module]];
      Expand[ts[[i]]^atoms[[i, 2]] Denominator[bt] - Numerator[bt]]],
    {i, k}];
  (* the actual radicals at the sample point, principal branches *)
  vals = N[Table[atoms[[i, 1]]^(1/atoms[[i, 2]]) /. x -> x0, {i, k}], 40];
  cs = Join[{ConstantArray[1, k]}, Table[Table[1 + Mod[j i, 5], {i, k}], {j, 1, 6}]];
  Do[
    If[res === None, res = curveFromAtoms[f, x, y, atoms, ts, rules, rels, c, x0, vals]],
    {c, cs}];
  res];

curveFromAtoms::usage = "curveFromAtoms[f, x, y, atoms, ts, rules, rels, c, x0, vals] tries the primitive element theta = c . ts (see curveFromRadicals); None when it fails.";
curveFromAtoms[f_, x_Symbol, y_Symbol, atoms_, ts_, rules_, rels_, c_List, x0_, vals_] := Module[
  {k = Length[ts], gb, elim, cands, F, th0, phi, lin, fy, num, den},
  gb = Quiet[GroebnerBasis[Append[rels, y - c . ts], Join[ts, {y, x}]]];
  If[!ListQ[gb] || gb === {}, Return[None, Module]];
  elim = Select[gb, FreeQ[#, Alternatives @@ ts] && !FreeQ[#, y] &];
  If[elim === {}, Return[None, Module]];
  th0 = c . vals;
  (* the irreducible factor of an eliminant vanishing at the actual value *)
  cands = Select[First /@ FactorList[First[SortBy[elim, Exponent[#, y] &]]], !FreeQ[#, y] &];
  cands = Select[cands, Abs[N[# /. {x -> x0, y -> th0}, 40]] < 10^-20 &];
  If[Length[cands] =!= 1, Return[None, Module]];
  F = Expand[First[cands]];
  (* every atom linear in shape position, h t_i - p with p free of the
     earlier (higher) atoms: solved from the last atom up, the later atoms
     already expressed in (x, theta) *)
  phi = Table[None, {k}];
  Do[
    lin = Select[gb, Exponent[#, ts[[i]]] === 1 && FreeQ[#, Alternatives @@ Take[ts, i - 1]] &];
    If[lin === {}, Return[None, Module]];
    With[{g1 = Expand[First[SortBy[lin, LeafCount]] /. Thread[Drop[ts, i] -> Drop[phi, i]]]},
      phi[[i]] = Together[-(g1 /. ts[[i]] -> 0)/Coefficient[g1, ts[[i]], 1]]],
    {i, k, 1, -1}];
  (* the shape values agree with the actual radicals at the sample point *)
  If[!AllTrue[Range[k], Abs[N[(phi[[#]] /. {x -> x0, y -> th0}) - vals[[#]], 40]] < 10^-20 &],
    Return[None, Module]];
  (* the integrand on the curve *)
  fy = Together[f /. rules /. Thread[ts -> phi]];
  If[!FreeQ[fy, Power[_, _Rational]], Return[None, Module]];
  <|"F" -> F, "f" -> fy, "theta" -> c . Table[atoms[[i, 1]]^(1/atoms[[i, 2]]), {i, k}]|>];

tragerIntegrateGeneralSurface::usage = "tragerIntegrateGeneralSurface[f, x, method] integrates f, whose radicals the simple-radical, Kummer and Unnest routes declined, as a function on one plane curve (curveFromRadicals, integrateGeneralCurve). The antiderivative is mapped back to the radicals and returned only when antiderivativeQ confirms it; a certificate on the curve is a certificate for f (the same field and differential). Throws a Decline when no curve is built.";
tragerIntegrateGeneralSurface[f_, x_Symbol, method_String] := Module[{y = Unique["yg"], cv, res, F},
  cv = curveFromRadicals[f, x, y];
  If[cv === None, throwDecline["general curve: the radicals do not give a plane curve (primitive element)"]];
  Trager`$LastEngine = "General";
  res = integrateGeneralCurve[cv["f"], cv["F"], y, x, method];
  F = generalAntiderivative[res] /. y -> cv["theta"];
  If[!antiderivativeQ[f, F, x], throwInternal["generalSurfaceVerification", <|"f" -> f|>]];
  F];
