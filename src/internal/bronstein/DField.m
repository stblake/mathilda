(* ::Package:: *)

(* ========================================================================== *)
(* DField.m -- the differential field of a tower with algebraic functions at  *)
(*             any level (the general Bronstein engine, General*.m).          *)
(*                                                                            *)
(* By the primitive element theorem every field met by the algorithm is       *)
(*     K = Q(params)(x, t_1, ..., t_r)[al]/(mu(al)),                          *)
(* one algebraic generator al over a purely transcendental field; al absorbs  *)
(* the algebraic functions of every level and the algebraic constants.  Its   *)
(* arithmetic is the package field fieldFn[vars, {al, mu, None}] (Field.m),   *)
(* native in src/poly/ffield/.  A DField record adds the derivation           *)
(*     D x = 1,  D t_i = D(u)/u (t_i = Log u) or t_i D(w) (t_i = E^w),        *)
(*     D al = -mu^D(al)/mu'(al)     (mu^D: D on the coefficients of mu),      *)
(* and the user's functions the generators stand for:                         *)
(*   "x"     the variable                 "vars"  {x, t_1, ..., t_r}          *)
(*   "F"     the field record             "der"   {v -> D v, ..., al -> D al} *)
(*   "monos" the monomials, x first (kind "Var": a primitive with eta = 1),   *)
(*           <|"sym", "kind", "arg", "eta", "kernel"|>, arg in the field,     *)
(*           eta = D(u)/u or D(w), kernel on the surface                      *)
(*   "lower" one entry {K_i, rule, eta} per monomial: the DField below it,    *)
(*           the rule taking the generator of K_i into K, eta in K_i.  The    *)
(*           constants are the bottom field: vars = {}, D = 0.                *)
(*   "surf"  {t_i -> kernel, ..., al -> expression}                           *)
(*   "num"   the values of the generators at the sample point x0, which       *)
(*           select the branch of an algebraic function: a relation between   *)
(*           analytic functions that holds near x0 holds on the component,    *)
(*           and two distinct irreducible factors have no common root there.  *)
(* ========================================================================== *)

brDFSampleX::usage = "brDFSampleX[] is the sample point at which the branches of the algebraic functions of a tower are read.";
brDFSampleX[] := 37/17;

brDFExact::usage = "brDFExact[e] is the 80-digit value of the exact surface expression e at the sample point.";
brDFExact[e_, x_Symbol] := Quiet[N[e /. Prepend[surfaceParamSample[], x -> brDFSampleX[]], 80]];

brFnField::usage = "brFnField[vars, ext] is Q(vars) (vars including the parameters) with the algebraic extension ext = {al, mu} or None: fieldFn, or fieldQ / fieldNF when vars is empty.";
brFnField[{}, None] := fieldQ[];
brFnField[{}, {al_Symbol, mu_}] := fieldNF[al, mu, None];
brFnField[vars_List, None] := fieldFn[vars];
brFnField[vars_List, {al_Symbol, mu_}] := fieldFn[vars, {al, mu, None}];

brDFConstants::usage = "brDFConstants[x] is the DField of constants Q(params), the bottom of every tower in x.";
brDFConstants[x_Symbol] := <|"x" -> x, "vars" -> {}, "F" -> brFnField[brWithParams[{}], None], "der" -> {}, "monos" -> {}, "lower" -> {},
  "surf" -> {}, "num" -> Prepend[surfaceParamSample[], x -> brDFSampleX[]]|>;

brDFNew::usage = "brDFNew[x] is the DField Q(params)(x), D x = 1.";
brDFNew[x_Symbol] := brDFAddX[brDFConstants[x]];

brDFAddX::usage = "brDFAddX[K] is K(x), D x = 1, for a DField K of constants.";
brDFAddX[K_Association] := With[{x = K["x"]},
  Join[K, <|"vars" -> {x}, "F" -> brDFExtendVars[K["F"], {x}], "der" -> Join[K["der"], {x -> 1}],
    "monos" -> {<|"sym" -> x, "kind" -> "Var", "arg" -> None, "eta" -> 1, "kernel" -> x|>}, "lower" -> {{K, {}, 1}}|>]];

brDFExtendVars::usage = "brDFExtendVars[F, vars] is the field F over the transcendental symbols vars and the parameters.";
brDFExtendVars[F_Association, vars_List] := brFnField[brWithParams[vars], If[fieldExtQ[F], {F["t"], F["mu"]}, None]];

brDFD::usage = "brDFD[K, e] is the derivative of the element e of the DField K, in normal form.";
brDFD[K_Association, e_] := rc[K["F"], Sum[If[FreeQ[e, r[[1]]], 0, D[e, r[[1]]] r[[2]]], {r, K["der"]}]];

brDFSurface::usage = "brDFSurface[K, e] is the element e of the DField K written in the user's functions.";
brDFSurface[K_Association, e_] := e /. K["surf"];

brDFConstantQ::usage = "brDFConstantQ[K, e] is True when the element e of the DField K has derivative zero.";
brDFConstantQ[K_Association, e_] := brDFD[K, e] === 0;

(* -------------------------------------------------------------------------- *)
(* Factorisation over Q(vars)(al): Trager's norm method.                      *)
(* For p squarefree over F = Q(vars)[al]/(mu) and an integer c with           *)
(* N(z) = Res_al(mu, p(z - c al)) squarefree, the irreducible factors of p    *)
(* are gcd(p, N_i(z + c al)), N_i the irreducible factors of N over Q(vars).  *)
(* -------------------------------------------------------------------------- *)

brFieldSquareFree::usage = "brFieldSquareFree[F, p, z] is the squarefree decomposition of the nonzero p over F[z]: {{p_i, i}, ...}, p_i monic of positive degree.";
brFieldSquareFree[F_Association, p_, z_Symbol] := Module[{a = kMonic[F, kc[F, p], z], g, w, y, out = {}, i = 1},
  If[kDeg[F, a, z] <= 0, Return[{}, Module]];
  g = kGCD[F, a, D[a, z], z];
  w = kExactQuo[F, a, g, z];
  While[kDeg[F, w, z] > 0,
    y = kGCD[F, w, g, z];
    With[{f = kExactQuo[F, w, y, z]}, If[kDeg[F, f, z] > 0, AppendTo[out, {kMonic[F, f, z], i}]]];
    w = y;
    If[kDeg[F, g, z] > 0, g = kExactQuo[F, g, y, z]];
    i++];
  out];

brFieldNormShift::usage = "brFieldNormShift[F, p, z] is {c, N}: the least integer c (0, 1, -1, 2, ...) with N(z) = Norm(p(z - c al)) squarefree over Q(vars), for a squarefree p over F with the algebraic generator al.";
brFieldNormShift[F_Association, p_, z_Symbol] := Module[{c = 0, nm, al = F["t"], F0 = fieldBase[F]},
  While[True,
    nm = kNorm[F, kc[F, p /. z -> z - c al]];
    nm = kMonic[F0, kc[F0, nm], z];
    If[kDeg[F0, kGCD[F0, nm, D[nm, z], z], z] <= 0, Return[{c, nm}, Module]];
    c = If[c > 0, -c, 1 - c]]];

brFieldFactorList::usage = "brFieldFactorList[F, p, z] is {{q, e}, ...}, the monic irreducible factors over F of the nonzero polynomial p in z with their multiplicities (F = Q(vars) or Q(vars)[al]/(mu); Trager's norm method over an extension).";
brFieldFactorList[F_Association, p_, z_Symbol] := Module[{F0 = fieldBase[F], irr},
  irr[q_] := kMonic[F0, #, z] & /@ (First /@ Select[FactorList[Numerator[Together[q]]], !FreeQ[#[[1]], z] &]);
  Flatten[Function[sq, With[{q = sq[[1]], e = sq[[2]]},
    Which[
      kDeg[F, q, z] === 1, {{q, e}},
      !fieldExtQ[F], {#, e} & /@ irr[q],
      True,
        With[{sh = brFieldNormShift[F, q, z]},
          With[{ns = irr[sh[[2]]]},
            If[Length[ns] === 1, {{q, e}},
              {kGCD[F, q, kc[F, # /. z -> z + sh[[1]] F["t"]], z], e} & /@ ns]]]]]] /@ brFieldSquareFree[F, p, z], 1]];

brFieldAdjoin::usage = "brFieldAdjoin[F, q, s] adjoins a root of the monic irreducible polynomial q(s) over F: <|\"F\" -> F', \"root\" -> the root in F', \"old\" -> the rules taking the generator of F into F', \"gen\" -> {c, al}: the generator of F' is root + c al|>. F itself for q of degree 1.";
brFieldAdjoin[F_Association, q_, s_Symbol] := Module[{g, sh, al, F1, h, X, a1},
  If[kDeg[F, q, s] === 1, Return[<|"F" -> F, "root" -> kc[F, -Coefficient[q, s, 0]], "old" -> {}, "gen" -> None|>, Module]];
  g = Unique["Bronstein`Private`bral"];
  If[!fieldExtQ[F], Return[<|"F" -> brFnField[Lookup[F, "vars", {}], {g, Collect[q /. s -> g, g, Together]}], "root" -> g, "old" -> {}, "gen" -> {0, None}|>, Module]];
  sh = brFieldNormShift[F, q, s]; al = F["t"];
  F1 = brFnField[Lookup[F, "vars", {}], {g, Collect[sh[[2]] /. s -> g, g, Together]}];
  (* al is the common root of mu(X) and q^(al -> X)(g - c X) *)
  X = Unique["Bronstein`Private`brX"];
  h = kGCD[F1, kc[F1, F["mu"] /. al -> X], kc[F1, q /. al -> X /. s -> g - sh[[1]] X], X];
  If[kDeg[F1, h, X] =!= 1, throwInternal["brFieldAdjoinShape", <|"q" -> q|>]];
  a1 = kc[F1, -Coefficient[h, X, 0]];
  <|"F" -> F1, "root" -> kc[F1, g - sh[[1]] a1], "old" -> {al -> a1}, "gen" -> {sh[[1]], al}|>];

brDFAdjoin::usage = "brDFAdjoin[K, q, s, surf] adjoins to the DField K a root of the monic irreducible q(s) over K[\"F\"] whose surface value is surf (None for an abstract root: a residue field, without \"num\"): <|\"K\" -> K', \"root\" -> r, \"old\" -> rules|>; an element e of K is rc[K'[\"F\"], e /. rules] in K'.";
brDFAdjoin[K_Association, q_, s_Symbol, surf_] := Module[{ad = brFieldAdjoin[K["F"], q, s], F1, K1, g, der, muD, up},
  If[ad["gen"] === None, Return[<|"K" -> K, "root" -> ad["root"], "old" -> {}|>, Module]];
  F1 = ad["F"]; g = F1["t"];
  up[e_] := If[ad["old"] === {}, e, rc[F1, e /. ad["old"]]];
  der = (#[[1]] -> up[#[[2]]]) & /@ Select[K["der"], MemberQ[K["vars"], #[[1]]] &];
  (* D g = -mu^D(g)/mu'(g) *)
  muD = Sum[D[F1["mu"], r[[1]]] r[[2]], {r, der}];
  AppendTo[der, g -> rc[F1, -muD/D[F1["mu"], g]]];
  K1 = Join[K, <|"F" -> F1, "der" -> der,
    "monos" -> (Join[#, <|"arg" -> If[#["arg"] === None, None, up[#["arg"]]], "eta" -> up[#["eta"]]|>] & /@ K["monos"]),
    "lower" -> (With[{Fl = #[[1]]["F"]}, {#[[1]], If[!fieldExtQ[Fl], {}, {Fl["t"] -> up[Fl["t"] /. #[[2]]]}], #[[3]]}] & /@ K["lower"])|>];
  With[{gs = Which[surf === None, None, ad["gen"][[1]] === 0, surf, True, surf + ad["gen"][[1]] brDFSurface[K, ad["gen"][[2]]]]},
    K1["surf"] = Append[Select[K["surf"], MemberQ[K["vars"], #[[1]]] &], g -> gs];
    K1["num"] = Append[Select[K["num"], !fieldExtQ[K["F"]] || #[[1]] =!= K["F"]["t"] &], g -> If[surf === None, None, brDFExact[gs, K["x"]]]]];
  <|"K" -> K1, "root" -> ad["root"], "old" -> ad["old"]|>];

(* -------------------------------------------------------------------------- *)
(* The tower of a surface expression.                                         *)
(* -------------------------------------------------------------------------- *)

brDFNearZeroQ::usage = "brDFNearZeroQ[K, p, extra] is True when the polynomial expression p vanishes at the sample values of K and the rules extra, to 30 digits relative to the size of its terms.";
brDFNearZeroQ[K_Association, p_, extra_List] := With[{e = Expand[Numerator[Together[p]]]},
  With[{ts = N[(If[Head[e] === Plus, List @@ e, {e}] /. Join[extra, K["num"]]), 60]},
    Abs[Total[ts]] < 10^-30 (1 + Total[Abs[ts]])]];

brParamBranch::usage = "brParamBranch is True once brDFAlgebraic has chosen between the values of a radical by a factor or a radical that holds a parameter (Sqrt[a^2] is a or -a; Sqrt[x] is Sqrt[a x] Sqrt[1/a] or its negative), or brDFAddKernel the branch of a logarithm that does (Log[a^2 x^2] is 2 Log[a x] or that plus 2 Pi I): the choice is that of the positive sample values, so the general route keeps a verified answer and gives no certificate.";
brParamBranch = False;

brDFAlgebraic::usage = "brDFAlgebraic[K, p, s, surf] is the element of (an extension of) the DField K that is the root of p(s) (over K[\"F\"], not nec. irreducible) with surface value surf: brDFAdjoin's Association for the irreducible factor of p that vanishes at the sample point.";
brDFAlgebraic[K_Association, p_, s_Symbol, surf_] := Module[{fl, v, c},
  fl = First /@ brFieldFactorList[K["F"], p, s];
  If[Length[fl] === 1, c = fl,
    v = brDFExact[surf, K["x"]];
    If[!NumericQ[v], throwUnimplemented["DField:sample", "a kernel of the integrand has no value at the sample point"]];
    (* the radical, or an element of K that a factor is built from (Sqrt[x] = Sqrt[a x] Sqrt[1/a]
       for a > 0 only: the radical adjoined last holds no parameter) *)
    If[tragerParamsOf[{surf, brDFSurface[K, CoefficientList[#, s] & /@ fl]} /. tragerSampleValues, K["x"]] =!= {}, brParamBranch = True];
    c = Select[fl, brDFNearZeroQ[K, #, {s -> v}] &]];
  If[Length[c] =!= 1, throwUnimplemented["DField:branch", "the branch of an algebraic function was not identified at the sample point"]];
  brDFAdjoin[K, First[c], s, surf]];

brDFAddMonomial::usage = "brDFAddMonomial[K, kind, arg, kernel] appends the monomial t = Log[arg] (\"Log\") or E^arg (\"Exp\"), arg in the field, kernel its surface form, already proved to be a new monomial: {K', t}.";
brDFAddMonomial[K_Association, kind_String, arg_, kernel_] := Module[{t, eta, F = K["F"], F1, vars, K1},
  t = Symbol["Bronstein`Private`brG" <> ToString[Length[K["monos"]]]];
  eta = If[kind === "Log", rc[F, brDFD[K, arg]/arg], brDFD[K, arg]];
  vars = Append[K["vars"], t];
  F1 = brDFExtendVars[F, vars];
  K1 = Join[K, <|"vars" -> vars, "F" -> F1,
    "der" -> Append[K["der"], t -> If[kind === "Log", eta, rc[F1, t eta]]],
    "monos" -> Append[K["monos"], <|"sym" -> t, "kind" -> kind, "arg" -> arg, "eta" -> eta, "kernel" -> kernel|>],
    "lower" -> Append[K["lower"], {K, If[fieldExtQ[F], {F["t"] -> F["t"]}, {}], eta}],
    "surf" -> Append[K["surf"], t -> kernel],
    "num" -> Append[K["num"], t -> brDFExact[kernel, K["x"]]]|>];
  {K1, t}];

brDFSpanOf::usage = "brDFSpanOf[K, th, extra] decides whether the element th of the DField K is a rational combination of the elements extra (default {}) and the eta_i of its monomials (the structure theorem's test: Log[u] with th = Du/u, or E^w with th = Dw, is a new monomial over the algebraic extension K of the tower exactly when it is not): the list of coefficients, False (a proof, by the exact linear system on normal forms in 1, al, ...), or $Failed.";
brDFSpanOf[K_Association, th_, extra_List : {}] := Module[{F = K["F"], gens = Join[extra, #["eta"] & /@ Rest[K["monos"]]], r, vars},
  If[th === 0, Return[ConstantArray[0, Length[gens]], Module]];
  If[gens === {}, Return[False, Module]];
  vars = Join[K["vars"], If[fieldExtQ[F], {F["t"]}, {}]];
  r = Risch`RationalSpan[th, gens, vars];
  Which[
    r === False, False,
    ListQ[r] && Length[r] === Length[gens] && AllTrue[r, rationalNumberQ] && rc[F, th - r . gens] === 0, r,
    True, $Failed]];

brDFMonoLog::usage = "brDFMonoLog[m] is the logarithm of the monomial record m over its field: m[\"sym\"] for Log[u], m[\"arg\"] for E^w.";
brDFMonoLog[m_Association] := If[m["kind"] === "Log", m["sym"], m["arg"]];

brDFMonoUnit::usage = "brDFMonoUnit[m] is the exponential of the monomial record m over its field: m[\"arg\"] for Log[u], m[\"sym\"] for E^w.";
brDFMonoUnit[m_Association] := If[m["kind"] === "Log", m["arg"], m["sym"]];

brDependentLogs::usage = "brDependentLogs is the list of the pairs {Log[u], s} met by brDFAddKernel: Log[u] equal to the combination s of earlier logarithms (on the surface) up to a locally constant function.";
brDependentLogs = {};

brDFAddKernel::usage = "brDFAddKernel[K, kind, arg, kernel] adds Log[arg] or E^arg to the DField K: <|\"K\", \"root\" (its value in K'), \"old\"|>. A new monomial when the structure theorem proves it (brDFSpanOf False); else the combination of earlier monomials it equals, a root adjoined for a fractional exponent. Unimplemented when it differs from the combination by a constant other than 0 (a logarithm) or 1 (an exponential).";
brDFAddKernel[K_Association, kind_String, arg_, kernel_] := Module[{F = K["F"], th, sp, ms = Rest[K["monos"]], d, c, r, s},
  If[arg === 0, throwUnimplemented["DField:degenerate-kernel", "a logarithm or exponential of zero"]];
  th = If[kind === "Log", rc[F, brDFD[K, arg]/arg], brDFD[K, arg]];
  sp = brDFSpanOf[K, th];
  If[sp === $Failed, throwUnimplemented["DField:span", "the structure theorem's linear system was not decided"]];
  If[sp === False,
    With[{km = brDFAddMonomial[K, kind, arg, kernel]}, Return[<|"K" -> km[[1]], "root" -> km[[2]], "old" -> {}|>, Module]]];
  If[kind === "Log",
    r = rc[F, Sum[sp[[i]] brDFMonoLog[ms[[i]]], {i, Length[ms]}]];
    AppendTo[brDependentLogs, {kernel, brDFSurface[K, r]}];
    c = brDFExact[kernel, K["x"]] - N[r /. K["num"], 60];
    If[!(NumericQ[c] && Abs[c] < 10^-30),
      throwUnimplemented["DField:log-offset", "a logarithm that differs from a combination of the others by a nonzero constant"]];
    (* the difference is a constant that is (Log[kappa] + 2 Pi I m)/d with
       kappa = arg^d / Prod unit^(d r) in the constant field: kappa = 1 exactly
       makes the 30-digit test a proof (values 2 Pi I m/d are isolated) *)
    d = LCM @@ (Denominator /@ sp);
    If[rc[F, arg^d - Product[brDFMonoUnit[ms[[i]]]^(d sp[[i]]), {i, Length[ms]}]] =!= 0,
      throwUnimplemented["DField:log-offset", "a logarithm that differs from a combination of the others by a nonzero constant"]];
    (* the offset 0 was read at the positive sample values: Log[a^2 x^2] = 2 Log[a x] for a > 0 only *)
    If[tragerParamsOf[Prepend[Pick[brDFSurface[K, brDFMonoLog[#]] & /@ ms, # =!= 0 & /@ sp], kernel] /. tragerSampleValues, K["x"]] =!= {},
      brParamBranch = True];
    Return[<|"K" -> K, "root" -> r, "old" -> {}|>, Module]];
  c = rc[F, arg - Sum[sp[[i]] brDFMonoLog[ms[[i]]], {i, Length[ms]}]];
  If[c =!= 0, throwUnimplemented["DField:exp-offset", "an exponential that differs from a product of the others by a transcendental constant"]];
  d = LCM @@ (Denominator /@ sp);
  r = rc[F, Product[brDFMonoUnit[ms[[i]]]^(d sp[[i]]), {i, Length[ms]}]];
  If[d === 1, <|"K" -> K, "root" -> r, "old" -> {}|>,
    s = Unique["Bronstein`Private`brs"];
    brDFAlgebraic[K, s^d - r, s, kernel]]];

brDFAtoms::usage = "brDFAtoms[f, x] is the list of the kernels of f in an order in which each depends only on earlier ones: {\"Log\", u}, {\"Exp\", w} (E^w), {\"Rad\", b, q} (b^(1/q), q the common index of the powers of b in f), with the surface expressions as arguments. Exponentials whose exponents have rational ratios share one base exponent.";
brDFAtoms[f_, x_Symbol] := Module[{exps, logs, rads, groups = {}, atoms, inner, depth, pat},
  (* b^w = E^(w Log[b]): kept as an exponential atom, since E^(w Log[b]) evaluates back to b^w *)
  exps = DeleteDuplicates[Cases[{f}, p_Power?brDFExponentialQ :> brDFExponent[p], Infinity]];
  logs = DeleteDuplicates[Join[Cases[{f}, Log[u_] :> u, Infinity],
    Cases[{f}, p : Power[b_, _] /; b =!= E && brDFExponentialQ[p] :> b, Infinity]]];
  rads = DeleteDuplicates[Cases[{f}, Power[b_, r_Rational] /; b =!= E :> {b, Denominator[r]}, Infinity]];
  rads = {#[[1, 1]], LCM @@ (Last /@ #)} & /@ GatherBy[rads, First];
  Do[
    With[{i = SelectFirst[Range[Length[groups]], rationalNumberQ[Together[w/groups[[#, 1]]]] &, None]},
      If[i === None, AppendTo[groups, {w, {1}}], AppendTo[groups[[i, 2]], Together[w/groups[[i, 1]]]]]],
    {w, exps}];
  atoms = Join[{"Log", #} & /@ logs,
    (* the exponent keeps its form (no Together): its kernels must stay the atoms found in f *)
    ({"Exp", With[{q = GCD @@ (Numerator /@ #[[2]])/LCM @@ (Denominator /@ #[[2]])}, If[q === 1, #[[1]], q #[[1]]]]} &) /@ groups,
    ({"Rad", #[[1]], #[[2]]} &) /@ rads,
    If[FreeQ[f, _Complex], {}, {{"I"}}]];
  (* b^w stands for E^(w Log[b]): one level above its logarithm, so that x^a precedes E^(x^a) *)
  depth[e_] := Which[AtomQ[e], 0,
    brDFExponentialQ[e] && e[[1]] =!= E, 1 + depth[brDFExponent[e]],
    True, If[brDFKernelQ[e], 1, 0] + Max[0, depth /@ (List @@ e)]];
  SortBy[atoms, If[#[[1]] === "I", -1, depth[#[[2]]]] &]];

brDFExponentialQ::usage = "brDFExponentialQ[e] is True for a power that is an exponential kernel: E^w, or b^w with w not a rational number.";
brDFExponentialQ[Power[b_, w_]] := b === E || !rationalNumberQ[w];
brDFExponentialQ[_] := False;

brDFExponent::usage = "brDFExponent[b^w] is the exponent of the exponential kernel b^w to the base E: w, or w Log[b].";
brDFExponent[Power[b_, w_]] := If[b === E, w, w Log[b]];

brDFKernelQ::usage = "brDFKernelQ[e] is True for the kernels brDFConvert replaces: Log[u], an exponential (brDFExponentialQ), b^r with r a non-integer rational.";
brDFKernelQ[Log[_]] := True;
brDFKernelQ[Power[_, _Rational]] := True;
brDFKernelQ[e_Power] := brDFExponentialQ[e];
brDFKernelQ[_] := False;

brDFConvert::usage = "brDFConvert[e, vals] is the surface expression e with its outermost kernels replaced by their values vals (an Association: {\"Log\", u} | {\"Exp\", w} | {\"Rad\", b, q} | {\"I\"} -> element); None when a kernel has no value.";
brDFConvert[e_, vals_Association] := Module[{conv, ks = Keys[vals]},
  conv[Log[u_]] := Lookup[vals, Key[{"Log", u}], Throw[None, "brDFConvert"]];
  conv[p_Power?brDFExponentialQ] := With[{w = brDFExponent[p]}, With[{k = SelectFirst[ks, #[[1]] === "Exp" && IntegerQ[Together[w/#[[2]]]] &, None]},
    If[k === None, Throw[None, "brDFConvert"], vals[k]^Together[w/k[[2]]]]]];
  conv[Power[b_, r_Rational]] := With[{k = SelectFirst[ks, #[[1]] === "Rad" && #[[2]] === b && IntegerQ[r #[[3]]] &, None]},
    If[k === None, Throw[None, "brDFConvert"], vals[k]^(r k[[3]])]];
  conv[Complex[a_, b_]] := a + b Lookup[vals, Key[{"I"}], Throw[None, "brDFConvert"]];
  conv[a_?AtomQ] := a;
  conv[h_[args___]] := h @@ (conv /@ {args});
  Catch[conv[e], "brDFConvert"]];

brDFClass::usage = "brDFClass[f, x] is \"Field\" when f is built by Plus, Times, Log and Power from x, exact rational and Gaussian numbers, radicals of constants, the number E and symbols that name parameters; \"Constant\" when it holds another constant (Pi, Log[2], Cosh[1], 2^Sqrt[2], a Root object, an approximate number), \"Head\" for another function of x. A list of what is taken, not of what is refused: two constants with a relation the field does not know (Cosh[1]^2 - Sinh[1]^2 = 1) would make a certificate false. E is transcendental and no other transcendental number is taken beside it.";
brDFClass[f_, x_Symbol] := Module[{cls, all},
  all = Function[l, Which[MemberQ[l, "Constant"], "Constant", MemberQ[l, "Head"], "Head", True, "Field"]];
  cls = Function[e, Which[
    e === x || e === E || rationalNumberQ[e], "Field",
    Head[e] === Complex, If[rationalNumberQ[Re[e]] && rationalNumberQ[Im[e]], "Field", "Constant"],
    Head[e] === Symbol, If[Context[e] === "System`" || NumericQ[e], "Constant", "Field"],
    Head[e] === Plus || Head[e] === Times, all[cls /@ List @@ e],
    Head[e] === Power && e[[1]] === E, If[FreeQ[e, x], "Constant", cls[e[[2]]]],
    Head[e] === Power, If[FreeQ[e[[1]], x] && !rationalNumberQ[e[[2]]], "Constant", all[{cls[e[[1]]], cls[e[[2]]]}]],
    Head[e] === Log && Length[e] === 1 && !FreeQ[e, x], cls[e[[1]]],
    FreeQ[e, x], "Constant",
    True, "Head"]];
  cls[f]];

brHideConstants::usage = "brHideConstants[f, x] is {g, rules, sole}: f with every transcendental constant (Pi, Log[2], E^Sqrt[2], Cosh[1], ...) replaced by a new symbol, rules the values of the symbols. Log of a positive rational is split over the primes, a power of E into the powers of one symbol, b^w becomes E^(w Log[b]), and positive rational factors and constant terms leave the logarithms and the exponents. sole is True when at most one constant is hidden and it is provably transcendental: g is then f in an isomorphic field, and a certificate for g is one for f; otherwise an unknown relation between the constants is possible, and only a verified answer counts.";
brHideConstants[f_, x_Symbol] := Module[{tab = {}, atom, clog, cexp, go, fieldQ1, provable, g},
  fieldQ1 = Function[c, FreeQ[c, x] && FreeQ[c, E] && brDFClass[c, x] === "Field"];
  atom = Function[c, With[{k = SelectFirst[tab, #[[2]] === c &, None]},
    If[k =!= None, k[[1]], With[{s = Unique["Bronstein`Private`brc"]}, AppendTo[tab, s -> c]; s]]]];
  clog = Function[b, Which[
    b === E, 1,
    rationalNumberQ[b] && b > 0, Total[If[#[[1]] === 1, 0, #[[2]] atom[Log[#[[1]]]]] & /@ FactorInteger[b]],
    Head[b] === Power && rationalNumberQ[b[[1]]] && b[[1]] > 0 && rationalNumberQ[b[[2]]], b[[2]] clog[b[[1]]],
    True, atom[Log[b]]]];
  (* E^w0, w0 free of x: the rational term as a power of E, the rest one constant *)
  cexp = Function[w0, With[{ts = If[Head[w0] === Plus, List @@ w0, {w0}]},
    With[{r = Total[Select[ts, rationalNumberQ]], o = Total[Select[ts, !rationalNumberQ[#] &]]},
      If[r === 0, 1, atom[E]^r] If[o === 0, 1, atom[E^o]]]]];
  go = Function[e, Which[
    e === x || fieldQ1[e], e,
    e === E, atom[E],
    e === Degree, atom[Pi]/180,
    AtomQ[e], If[NumericQ[e] && Head[e] === Symbol, atom[e], e],
    Head[e] === Plus || Head[e] === Times, go /@ e,
    Head[e] === Power && e[[1]] === E,
      With[{ts = With[{w = Expand[e[[2]]]}, If[Head[w] === Plus, List @@ w, {w}]]},
        With[{w0 = Total[Select[ts, FreeQ[#, x] &]], w1 = Total[Select[ts, !FreeQ[#, x] &]]},
          If[w0 === 0, 1, cexp[w0]] If[w1 === 0, 1, E^go[w1]]]],
    Head[e] === Power && FreeQ[e[[1]], x] && !rationalNumberQ[e[[2]]],
      If[FreeQ[e, x], atom[e], E^Expand[go[e[[2]]] clog[e[[1]]]]],
    Head[e] === Power, go[e[[1]]]^go[e[[2]]],
    Head[e] === Log && FreeQ[e, x], clog[e[[1]]],
    Head[e] === Log && Head[e[[1]]] === Times && rationalNumberQ[e[[1, 1]]] && e[[1, 1]] > 0,
      clog[e[[1, 1]]] + Log[go[Rest[e[[1]]]]],
    FreeQ[e, x], atom[e],
    True, go /@ e]];
  g = go[f];
  provable = Function[c, c === Pi || c === E ||
    (MatchQ[c, Log[_] | Power[E, _]] && fieldQ1[If[Head[c] === Log, c[[1]], c[[2]]]] &&
      With[{v = N[(If[Head[c] === Log, c, c[[2]]]) /. surfaceParamSample[], 40]}, NumericQ[v] && Abs[v] > 10^-20])];
  {g, tab, Length[tab] <= 1 && AllTrue[tab, provable[#[[2]]] &]}];

brDFTower::usage = "brDFTower[f, x] builds the DField of the surface expression f: <|\"K\" -> K, \"f\" -> f as an element of K, \"vals\" -> the values of the kernels|>, the algebraic constants (radicals of numbers, I) adjoined below x. Unimplemented for heads or constants it does not take.";
brDFTower[f0_, x_Symbol] := Module[{f = f0 /. {Exp[a_] :> E^a, GoldenRatio -> (1 + Sqrt[5])/2}, K = brDFConstants[x], atoms, vals = <||>, r, s, a},
  Switch[brDFClass[f, x],
    "Constant", throwUnimplemented["DField:constants", "a constant outside the algebraic numbers, or a Root object, in the integrand"],
    "Head", throwDecline["a function outside the elementary tower"]];
  atoms = brDFAtoms[f, x];
  (* the constants first: they lie below x *)
  atoms = Join[Select[atoms, FreeQ[#, x] &], {{"x"}}, Select[atoms, !FreeQ[#, x] &]];
  Do[
    r = Switch[at[[1]],
      "x", <|"K" -> brDFAddX[K], "root" -> x, "old" -> {}|>,
      "I", s = Unique["Bronstein`Private`brs"]; brDFAlgebraic[K, s^2 + 1, s, I],
      _,
        a = brDFConvert[at[[2]], vals];
        If[a === None, throwInternal["brDFTowerOrder", <|"atom" -> at|>]];
        a = rc[K["F"], a];
        Switch[at[[1]],
          "Log", brDFAddKernel[K, "Log", a, Log[at[[2]]]],
          "Exp", brDFAddKernel[K, "Exp", a, E^at[[2]]],
          "Rad", s = Unique["Bronstein`Private`brs"]; brDFAlgebraic[K, s^at[[3]] - a, s, at[[2]]^(1/at[[3]])]]];
    If[r["old"] =!= {}, vals = rc[r["K"]["F"], # /. r["old"]] & /@ vals];
    K = r["K"];
    vals[at] = r["root"],
    {at, atoms}];
  a = brDFConvert[f, vals];
  If[a === None, throwInternal["brDFTowerIntegrand"]];
  a = Quiet[Together[a]];
  If[!FreeQ[a, ComplexInfinity | Indeterminate], throwDecline["the integrand is undefined"]];
  <|"K" -> K, "f" -> rc[K["F"], a], "vals" -> vals|>];

(* -------------------------------------------------------------------------- *)
(* Certificates over Q(params): no branch chosen by the sign of a parameter.  *)
(* -------------------------------------------------------------------------- *)

brKummerVector::usage = "brKummerVector[b, fs, p] is the vector of the exponents mod p of the irreducible factors fs in the rational function b.";
brKummerVector[b_, fs_List, p_Integer] := With[{fl = Join[FactorList[Numerator[b]], {#[[1]], -#[[2]]} & /@ FactorList[Denominator[b]]]},
  Table[Mod[Total[Cases[fl, {f, e_} :> e]], p], {f, fs}]];

brKummerIndependentQ::usage = "brKummerIndependentQ[rads, vars] is True when the radicals b^(1/q) of rads = {{b, q}, ...}, b rational functions, generate an extension of full degree Product q over the field of all algebraic numbers with vars adjoined: for every prime p the exponent vectors mod p of the b with p | q, on the irreducible factors that involve vars, are linearly independent (Kummer theory).";
brKummerIndependentQ[rads_List, vars_List] := Module[{fs},
  fs = DeleteDuplicates[Flatten[Function[r, First /@ Join[FactorList[Numerator[r[[1]]]], FactorList[Denominator[r[[1]]]]]] /@ rads]];
  fs = Select[fs, Function[u, AnyTrue[vars, !FreeQ[u, #] &]]];
  AllTrue[DeleteDuplicates[Flatten[(First /@ FactorInteger[#[[2]]]) & /@ rads]], Function[p,
    With[{m = brKummerVector[#[[1]], fs, p] & /@ Select[rads, Divisible[#[[2]], p] &]},
      fs =!= {} && MatrixRank[m, Modulus -> p] === Length[m]]]]];

brParamKummerFreeQ::usage = "brParamKummerFreeQ[f, x] is True when no branch of f depends on the sign of a parameter because its radicals are independent (brKummerIndependentQ): no radical lies inside another kernel, no logarithm or exponential is free of x and holds a parameter, and the tower of the other kernels has no parameter-dependent branch. It spares the primitive element of several radicals; False decides nothing.";
brParamKummerFreeQ[f0_, x_Symbol] := Module[{f = f0 /. Exp[a_] :> E^a, atoms, rads, rest, T, bs},
  atoms = Select[brDFAtoms[f, x], #[[1]] =!= "I" &];
  If[AnyTrue[atoms, FreeQ[#, x] && #[[1]] =!= "Rad" && tragerParamsOf[#, x] =!= {} &], Return[False, Module]];
  atoms = Select[atoms, !FreeQ[#, x] || tragerParamsOf[#, x] =!= {} &];
  If[!FreeQ[#[[2]] & /@ atoms, Power[b_, _Rational] /; !FreeQ[b, x] || tragerParamsOf[b, x] =!= {}], Return[False, Module]];
  rads = Select[atoms, #[[1]] === "Rad" &];
  rest = If[#[[1]] === "Log", Log[#[[2]]], E^#[[2]]] & /@ Select[atoms, #[[1]] =!= "Rad" &];
  (* one expression that holds every kernel and radicand; one lost by cancellation is not converted below *)
  T = brDFTower[Total[MapIndexed[(7 #2[[1]] + 1) #1 &, Join[rest, #[[2]] & /@ rads]]], x];
  If[brParamBranch || fieldExtQ[T["K"]["F"]], Return[False, Module]];
  bs = brDFConvert[#[[2]], T["vals"]] & /@ rads;
  If[MemberQ[bs, None], Return[False, Module]];
  rads === {} || brKummerIndependentQ[MapThread[{Together[#1], #2[[3]]} &, {bs, rads}], Join[T["K"]["vars"], tragerParams]]];

brPositiveContent::usage = "brPositiveContent[f, x] is f with the factors of the radicands (rational functions of x and the parameters) that are free of parameters taken out of the radicals, each with the sign that makes it positive at the sample point: (u b)^r = u^r b^r near that point for u > 0 there and every value of b, so Sqrt[x^4 + a x] is Sqrt[x] Sqrt[x^3 + a] for every a.";
brPositiveContent[f_, x_Symbol] := Module[{ps = Prepend[tragerParamsOf[f, x], x], one},
  one[b_, r_] := Module[{t = Together[b], fl, out},
    If[!(PolynomialQ[Numerator[t], ps] && PolynomialQ[Denominator[t], ps]), Return[b^r, Module]];
    fl = Join[FactorList[Numerator[t]], {#[[1]], -#[[2]]} & /@ FactorList[Denominator[t]]];
    out = Select[fl, !FreeQ[#[[1]], x] && tragerParamsOf[#[[1]], x] === {} &];
    out = {Sign[#[[1]] /. x -> brDFSampleX[]], #[[1]], #[[2]]} & /@ out;
    If[out === {} || MemberQ[First /@ out, 0], Return[b^r, Module]];
    Times @@ (((#[[1]] #[[2]])^(#[[3]] r)) & /@ out) *
      (Factor[Together[t/Times @@ ((#[[1]] #[[2]])^#[[3]] & /@ out)]])^r];
  Replace[f, Power[b_, r_Rational] /; !FreeQ[b, x] && tragerParamsOf[b, x] =!= {} :> one[b, r], {0, Infinity}]];

brParamInKernelQ::usage = "brParamInKernelQ[f, x] is True when a parameter occurs in f inside anything but sums, products and integer powers; otherwise no branch of f can depend on a parameter.";
brParamInKernelQ[f_, x_Symbol] := Which[
  tragerParamsOf[f, x] === {} || AtomQ[f], False,
  MemberQ[{Plus, Times}, Head[f]], AnyTrue[List @@ f, brParamInKernelQ[#, x] &],
  Head[f] === Power && IntegerQ[f[[2]]], brParamInKernelQ[f[[1]], x],
  True, True];

brOption["ParameterBranchTime"] = 5;
brParameterBranchFreeQ::usage = "brParameterBranchFreeQ[f, x] is True when the field of f over Q(params) is built (brDFTower) without choosing a branch by the sample values of the parameters (brParamBranch), so that a non-elementarity certificate of any engine holds for generic parameters: (a x + Sqrt[a^2 x^2]) g is 2 a x g for a > 0 and 0 for a < 0. False when a branch was chosen, when the field was not built, or after brOption[\"ParameterBranchTime\"] CPU seconds.";
brParameterBranchFreeQ[f_, x_Symbol] := With[{g = tragerExtractRadicalContent[brTrigFrontEnd[f], x]},
  Module[{try, h},
    (* the general engine built this field already *)
    If[MemberQ[tragerParamProved, g] || !brParamInKernelQ[g, x], Return[True, Module]];
    try[e_, rules_] := Block[{brParamBranch = False, tragerSampleValues = rules, tragerConstantI = False, tragerAlgConstants = {},
        tragerBaseOverride = None, tragerParams = tragerParamsOf[e, x]},
      If[TrueQ[brCatch[brGRun[brParamKummerFreeQ[e, x]]]], True,
        brParamBranch = False;
        With[{T = brCatch[brGRun[brDFTower[e, x]]]}, If[brFailQ[T], None, !brParamBranch]]]];
    TrueQ[Quiet[Internal`CPUTimeConstrained[
      h = try[g, {}];
      If[h === False, With[{g1 = brPositiveContent[g, x]}, If[g1 =!= g, h = try[g1, {}]]]];
      If[h === None,
        h = Block[{tragerParams = tragerParamsOf[g, x]}, brHideConstants[g, x]];
        h = If[h[[2]] === {}, None, try[h[[1]], h[[2]]]]];
      h, brOption["ParameterBranchTime"], False]]]]];

Unprotect[Bronstein`ParameterBranchFreeQ];
Bronstein`ParameterBranchFreeQ[f_, x_Symbol] := brParameterBranchFreeQ[f, x];
Protect[Bronstein`ParameterBranchFreeQ];
