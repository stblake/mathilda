(* ::Package:: *)

(* ========================================================================== *)
(* Orbit.m -- the per-orbit logarithmic part, for a large residue field       *)
(*            ([T] Ch 5; Trager's tragerOrbitLogPart, specialised).            *)
(*                                                                            *)
(* The Q-basis construction (Residues.m) works over the field of ALL the       *)
(* residues, whose degree can be the product of the factorials of the factor   *)
(* degrees of R: large heights, and good primes (a root of its minimal         *)
(* polynomial mod p) far up the primes, where the Weil bound -- and so the     *)
(* baby-step giant-step order search -- is large.  Per orbit, each irreducible *)
(* factor q of R over Q is handled over Q(alpha) = Q[t]/q alone:               *)
(*   H(alpha) = [a, b]  (the places of residue alpha, Residues.m),             *)
(*   n H(alpha) = div(u + v w) + n deg(a) P_inf  (Torsion.m, LogPart.m),       *)
(*   log part  Sum_q k_q RootSum[q, alpha |-> alpha/n Log[(u + v w)/(u - v w)]] *)
(* with k_q = 1/2 for an even q (alpha and -alpha both its roots: the ratio   *)
(* term of -alpha repeats that of alpha) and 1 otherwise (q(-Z) is another     *)
(* factor, whose orbit the ratio form covers).  Each term has residue alpha    *)
(* at the places of H(alpha) and -alpha at their conjugates, so the            *)
(* difference with the remainder has no residue: it is T/w, deg T <= g - 1,    *)
(* and a nonzero T proves non-elementarity, exactly as for the Q-basis         *)
(* construction (a log form with no residues is zero).                         *)
(* An orbit divisor of infinite order proves nothing here (the residues of     *)
(* different orbits may be Q-dependent): the caller falls back to the Q-basis *)
(* construction, which is complete.                                            *)
(* ========================================================================== *)

btOrbitFactors::usage = "btOrbitFactors[R, Z] is the list of {q, k} for the representative irreducible factors q (monic, over Q) of the residue polynomial R(Z) = S(Z^2): k = 1/2 for an even q (q(-Z) = q(Z) up to sign), k = 1 for a q whose negative q(-Z) is a different factor (which is then skipped).";
btOrbitFactors[R_, Z_Symbol] := Module[{facs, used = {}, out = {}, qn},
  facs = (Expand[#/Coefficient[#, Z, Exponent[#, Z]]] &) /@ (First /@ Select[FactorList[R], !FreeQ[#[[1]], Z] &]);
  Do[
    If[!MemberQ[used, q],
      qn = Expand[(q /. Z -> -Z)/Coefficient[q /. Z -> -Z, Z, Exponent[q, Z]]];
      If[qn === q,
        AppendTo[out, {q, 1/2}],
        AppendTo[out, {q, 1}]; AppendTo[used, qn]]],
    {q, facs}];
  out];

btOrbitField::usage = "btOrbitField[q, Z, t] is <|\"F\" -> Q(alpha), \"alpha\" -> alpha|> for the monic irreducible q(Z) over Q: fieldQ[] and the rational root for a linear q, else fieldNF[t, q(t), Root[q, 1]] and alpha = t.";
btOrbitField[q_, Z_Symbol, t_Symbol] := If[Exponent[q, Z] === 1,
  <|"F" -> fieldQ[], "alpha" -> -Coefficient[q, Z, 0]|>,
  <|"F" -> fieldNF[t, q /. Z -> t, First[rootObjects[q, Z]]], "alpha" -> t|>];

btOrbitLogPart::usage = "btOrbitLogPart[P, Q, f, x, R, Z] is the per-orbit log part of the remainder P/(Q w) dx (Q-coefficients) over the factors of its residue polynomial R(Z): a list of <|\"q\" -> q, \"Z\" -> Z, \"F\" -> Q(alpha), \"c\" -> k alpha/n, \"u\" -> u, \"v\" -> v|>, verified exactly (btOrbitResidual), or $Failed when an orbit divisor is not torsion (no verdict: the caller falls back to the Q-basis construction). A nonzero holomorphic residual is a certificate (thrown).";
btOrbitLogPart[P_, Q_, f_, x_Symbol, R_, Z_Symbol] := Catch[
  Module[{terms},
    terms = Function[qk, Module[{t = Unique["t"], of, F, al, H, n, gen},
        of = btOrbitField[qk[[1]], Z, t]; F = of["F"]; al = of["alpha"];
        H = btResidueDivisor[F, P, Q, f, al, x];
        n = catchTrager[btTorsionOrders[F, f, {H}, x]];
        If[!ListQ[n], btVerbose[1, "orbit construction abandoned (an orbit divisor of infinite order)", "q(Z)" -> qk[[1]]]; Throw[$Failed, "btOrbit"]];
        n = First[n];
        btVerbose[1, "orbit of the residues (Orbit.m): one divisor over Q(alpha)", "q(Z)" -> qk[[1]], "order" -> n];
        gen = btGenerator[F, H[[1]], H[[2]], n, f, x];
        If[gen === None, Throw[$Failed, "btOrbit"]];
        <|"q" -> qk[[1]], "Z" -> Z, "F" -> F, "c" -> kc[F, qk[[2]] al/n], "u" -> gen[[1]], "v" -> gen[[2]]|>]] /@
      btOrbitFactors[R, Z];
    btOrbitResidual[P, Q, terms, f, x];
    terms],
  "btOrbit"];

btOrbitResidual::usage = "btOrbitResidual[P, Q, terms, f, x] is btResidual for the per-orbit log part: the remainder minus Sum over the orbits of Tr_{Q(alpha)/Q}(c L(u, v)) (the RootSum of the log derivatives) is T/w, deg T <= g - 1; checked at g + 1 integer points, a nonzero value confirmed by the exact normal form. True, or a non-elementarity certificate (thrown), or an internal error.";
btOrbitResidual[P_, Q_, terms_List, f_, x_Symbol] := Module[{g = btGenus[f, x], tr, diff, pts = {}, x0 = 2, den, nd},
  (* the trace of c L over Q(alpha), as a rational function over Q *)
  tr[tm_, at_] := With[{F = tm["F"]},
    With[{nd1 = rcNumDen[F, (tm["c"] btLogDerivative[tm["u"], tm["v"], f, x]) /. x -> at]},
      kTrace[F, nd1[[1]]]/nd1[[2]]]];
  den = Expand[Q Times @@ (kNorm[#["F"], kc[#["F"], #["u"]^2 - f #["v"]^2]] & /@ terms)];
  While[Length[pts] < g + 1,
    If[(den /. x -> x0) =!= 0, AppendTo[pts, x0]];
    x0++];
  If[AllTrue[pts, Function[p0, Together[(P/Q /. x -> p0) - Total[tr[#, p0] & /@ terms]] === 0]], Return[True, Module]];
  diff = Together[P/Q - Total[(Module[{F = #["F"], nd1},
      nd1 = rcNumDen[F, #["c"] btLogDerivative[#["u"], #["v"], f, x]];
      kTrace[F, nd1[[1]]]/nd1[[2]]]) & /@ terms]];
  If[diff === 0, throwInternal["OrbitResidualPointTest", <|"pts" -> pts|>]];
  nd = {Numerator[diff], Denominator[diff]};
  If[btDeg[nd[[2]], x] =!= 0 || btDeg[nd[[1]], x] > g - 1,
    throwInternal["OrbitResidualNotHolomorphic", <|"num" -> nd[[1]], "den" -> nd[[2]]|>]];
  throwNonElementary["a nonzero holomorphic differential remains after the logarithmic part", <|"T" -> diff|>]];

(* -------------------------------------------------------------------------- *)
(* The trace certificate (Trager's traceCertificate, specialised): a proof of  *)
(* non-elementarity over the field Q(gamma) of ONE residue.  If the integral   *)
(* is elementary then for every Q-linear lambda on the span of the residues    *)
(* Sum_alpha lambda(alpha) H(alpha) is torsion.  lambda_g(alpha) =             *)
(* Tr(alpha g), g in Q(gamma), is constant on the roots of each irreducible    *)
(* factor f_k of R over Q(gamma) (lambda_k = Tr_{Q(gamma)/Q}(g s_k)/(d d_k),   *)
(* s_k the sum of the roots of f_k), so that divisor is defined over Q(gamma). *)
(* An even f_k (its roots +-) carries places with their conjugates: principal, *)
(* dropped.  f_k and f_k(-Z) have opposite lambda, and their divisors are       *)
(* conjugate, so the divisor is ~ 2 Sum lambda_k Delta(f_k) over one of each    *)
(* pair.  Delta(f_k) = [a, b]: a = gcd(Q, Res_Z(f_k, Z^2 Q'^2 f - P^2)), and   *)
(* the residue beta at a place of it is the root of f_k with beta^2 = r(x),    *)
(* r = P^2/(Q'^2 f): writing f_k(Z) = E(Z^2) + Z O(Z^2), beta = -E(r)/O(r)      *)
(* mod a ([Be] Remark 2.1), and b = P/(beta Q') mod a.                          *)
(* -------------------------------------------------------------------------- *)

btFactorDivisor::usage = "btFactorDivisor[K, P, Q, f, fk, Z, x] is the divisor Delta(fk) = [a, b] over K of the places of P/(Q w) dx whose residue is a root of the irreducible factor fk(Z) (over K, not even) of the residue polynomial; None when no place has such a residue or the residue cannot be read off (O(r) not a unit mod a).";
btFactorDivisor[K_Association, P_, Q_, f_, fk_, Z_Symbol, x_Symbol] := Module[{Qp = D[Q, x], a, r, cl, Ez, Oz, Ev, Ov, beta, b, W = Unique["W"]},
  a = kGCD[K, kc[K, Q], kc[K, Resultant[fk, Expand[Z^2 Qp^2 f - P^2], Z]], x];
  If[btDeg[a, x] <= 0, Return[None, Module]];
  r = kRem[K, kc[K, P^2 btModInverse[K, kRem[K, kc[K, Qp^2 f], a, x], a, x]], a, x];
  cl = CoefficientList[kc[K, fk], Z];
  Ez = Sum[cl[[2 i + 1]] W^i, {i, 0, Floor[(Length[cl] - 1)/2]}];
  Oz = Sum[cl[[2 i + 2]] W^i, {i, 0, Floor[(Length[cl] - 2)/2]}];
  Ev = kRem[K, kc[K, Ez /. W -> r], a, x]; Ov = kRem[K, kc[K, Oz /. W -> r], a, x];
  If[kExtGCD[K, Ov, a, x][[1]] =!= 1, Return[None, Module]];
  beta = kRem[K, kc[K, -Ev btModInverse[K, Ov, a, x]], a, x];
  b = kRem[K, kc[K, P btModInverse[K, kRem[K, kc[K, beta Qp], a, x], a, x]], a, x];
  {a, b}];

btTraceCertificate::usage = "btTraceCertificate[P, Q, f, x, R, Z] looks for a non-elementarity proof of P/(Q w) dx over the field of ONE residue: for each orbit factor q of R (btOrbitFactors) and gamma its root, each trace functional lambda_g, g = gamma^j, gives the divisor Sum lambda_k Delta(f_k) over Q(gamma) (f_k the factors of R over Q(gamma), one of each +- pair, even ones dropped), which must be torsion if the integral is elementary. A divisor of infinite order throws the certificate (btTorsionOrders); otherwise Null, no verdict.";
btTraceCertificate[P_, Q_, f_, x_Symbol, R_, Z_Symbol] := Module[{},
  btVerbose[1, "trace certificate (Orbit.m): trace functionals over the field of one residue", "R(Z)" -> R];
  Do[
    Module[{t = Unique["t"], of, K, gm, d, facs, reps = {}, used = {}, fn, lam, ed, divs},
      of = btOrbitField[qk[[1]], Z, t]; K = of["F"]; gm = of["alpha"]; d = Exponent[qk[[1]], Z];
      facs = If[K["Type"] === "Q", (#/Coefficient[#, Z, Exponent[#, Z]] &) /@ (First /@ Select[FactorList[R], !FreeQ[#[[1]], Z] &]),
        factorOverField[K, R, Z]];
      Do[
        If[!MemberQ[used, fk],
          fn = kMonic[K, kc[K, fk /. Z -> -Z], Z];
          If[fn =!= kc[K, fk],
            AppendTo[reps, fk]; AppendTo[used, fn]]],
        {fk, facs}];
      divs = btFactorDivisor[K, P, Q, f, #, Z, x] & /@ reps;
      If[!MemberQ[divs, None] && reps =!= {},
        Do[
          lam = Table[kTrace[K, kc[K, gm^j (-Coefficient[kc[K, reps[[k]]], Z, Exponent[reps[[k]], Z] - 1])]]/
                  (d Exponent[reps[[k]], Z]), {k, Length[reps]}];
          If[AnyTrue[lam, # =!= 0 &],
            lam = lam LCM @@ (Denominator /@ lam);
            lam = lam/(GCD @@ lam);
            (* the order of Sum lam_k Delta(f_k) from the reductions of the
               Delta(f_k): the sum itself, built in characteristic 0, has degree
               Sum |lam_k| deg, and |lam_k| reached 7 10^13 (B09) *)
            btCombinationOrder[K, f, divs, lam, x]],
          {j, 0, d - 1}]]],
    {qk, btOrbitFactors[R, Z]}];
  Null];
