(* ::Package:: *)

(* ========================================================================== *)
(* LogPart.m -- the logarithmic part ([Be] Sec 2.2 steps 4-6).                *)
(*                                                                            *)
(* Principal generator.  Let E = [A, B] be effective and semi-reduced over F   *)
(* (no place with its conjugate, no branch place), N = n deg A.  n E - N P_inf *)
(* is principal iff some h = u + v w in F[x, w] has exactly that divisor; then *)
(* u^2 - f v^2 = c A^n (c a nonzero constant), comparing the pole orders at infinity    *)
(* (x: 2, w: 2g + 1), deg u <= N/2 and deg v <= (N - 2g - 1)/2.  h vanishes on *)
(* n E: u + v B_n = 0 mod A^n, B_n the square root of f modulo A^n lifting B   *)
(* (btHensel).  As deg u + deg v < N, (u, v) is a constant multiple of a       *)
(* (remainder, cofactor) pair (r_j, t_j) of the extended Euclidean algorithm   *)
(* on (A^n, B_n) (u = -r_j, v = t_j), and the degree bounds force j to be the  *)
(* FIRST index with deg r_j <= N/2: if N is even deg u = N/2 < deg r_{j-1};    *)
(* if N is odd deg v = (N - 2g - 1)/2 = N - deg r_{j-1}.  So one Euclidean     *)
(* run either yields h -- checked by the norm identity -- or proves that       *)
(* n E is not principal.  (A polynomial multiple lambda (r_j, t_j) is          *)
(* excluded: a root of lambda would put the conjugate of a place of E into     *)
(* div h.)  This replaces [Be]'s NTimesDivi, which carries the function        *)
(* through n Cantor steps.                                                    *)
(*                                                                            *)
(* Log terms.  D_i = E_i - sigma(E_i) (Residues.m); if n E_i = div(h) + N P_inf *)
(* then n D_i = div(h / sigma(h)), sigma(u + v w) = u - v w, and the          *)
(* contribution of beta_i is (beta_i / n) Log[(u + v w)/(u - v w)], whose x-   *)
(* derivative is (2 f (u v' - u' v) + u v f') / ((u^2 - f v^2) w).             *)
(*                                                                            *)
(* Residual.  The remainder minus the log part has no residues and no pole,    *)
(* so it is T(x)/w dx with deg T <= g - 1 (a holomorphic differential).  It    *)
(* must be 0 when the integral is elementary ([T] Ch 5 Thm p.55: the log part *)
(* is determined up to such a differential, and a nonzero one is not exact):   *)
(* a nonzero T is a certificate, anything that is not of that shape is a bug.  *)
(* ========================================================================== *)

btGenerator::usage = "btGenerator[F, A, B, n, f, x] is {u, v} over F with u + v w a function whose divisor is n E - n deg(A) P_inf, E = {A, B} effective and semi-reduced on w^2 = f, and u^2 - f v^2 = c A^n (c a nonzero constant); None when n E is not principal. One extended Euclidean algorithm on (A^n, B_n), stopped at the first remainder of degree <= n deg(A)/2.";
btGenerator[F_Association, A_, B_, n_Integer, f_, x_Symbol] := Module[
  {g = btGenus[f, x], An, Bn, NN, r0, r1, t0, t1, q, u, v, norm, qr},
  (* A^n is built in characteristic 0 (as in btBasisDivisor) *)
  If[n > btOption["MaxMultiple"],
    throwDecline["a torsion order is too large to build its generator", <|"n" -> n|>]];
  NN = n btDeg[A, x];
  (* under btOption["GeneratorTime"] CPU seconds: past it a decline naming the *)
  (* multiple and the degree of the field, not a run of minutes               *)
  With[{uv = Quiet[Internal`CPUTimeConstrained[
      Module[{a0 = kc[F, A^n], b0 = btHensel[F, A, B, n, f, x], s0 = 0, s1 = 1, w0, w1},
        w0 = a0; w1 = b0;
        While[btDeg[w1, x] > NN/2,
          q = kQuo[F, w0, w1, x];
          {w0, w1} = {w1, kc[F, w0 - q w1]};
          {s0, s1} = {s1, kc[F, s0 - q s1]}];
        {a0, w1, s1}], btOption["GeneratorTime"], $Aborted]]},
    If[uv === $Aborted,
      throwDecline["the generator of " <> ToString[n] <> " E over a field of degree " <>
        ToString[If[F["Type"] === "NF", Exponent[F["mu"], F["t"]], 1]] <> " was not built within " <>
        ToString[btOption["GeneratorTime"]] <> " CPU seconds (btOption[\"GeneratorTime\"])",
        <|"n" -> n, "degree" -> NN|>]];
    {An, r1, t1} = uv];
  u = kc[F, -r1]; v = t1;
  If[2 btDeg[v, x] + 2 g + 1 > NN, btVerbose[1, "generator of n E: none (n E not principal)", "n" -> n]; Return[None, Module]];
  norm = kc[F, u^2 - f v^2];
  qr = kDivRem[F, norm, An, x];
  If[qr[[2]] =!= 0 || btDeg[qr[[1]], x] =!= 0, btVerbose[1, "generator of n E: none (norm identity fails)", "n" -> n]; Return[None, Module]];
  btVerbose[1, "generator of n E (LogPart.m: half-gcd of A^n and the Hensel lift; N(u + v w) = c A^n)", "n" -> n, "u" -> u, "v" -> v];
  {u, v}];

btLogDerivative::usage = "btLogDerivative[u, v, f, x] is the rational function L with d/dx Log[(u + v w)/(u - v w)] = L / w on w^2 = f: L = (2 f (u v' - u' v) + u v f')/(u^2 - f v^2).";
btLogDerivative[u_, v_, f_, x_Symbol] :=
  (2 f (u D[v, x] - D[u, x] v) + u v D[f, x])/(u^2 - f v^2);

btLogTerms::usage = "btLogTerms[F, res, orders, f, x] is the list of the log terms {beta_i/n_i, u_i, v_i} over F, one per basis divisor E_i of the residue data res, n_i its order; throws a non-elementarity certificate when n_i E_i is not principal (n_i being its only possible order, the divisor has infinite order).";
btLogTerms[F_Association, res_Association, orders_List, f_, x_Symbol] := Table[
  With[{ei = res["E"][[i]], n = orders[[i]]},
    With[{gen = btGenerator[F, ei[[1]], ei[[2]], n, f, x]},
      If[gen === None,
        throwNonElementary["a residue divisor is not torsion: n D is not principal for its only possible order n",
          <|"n" -> n|>]];
      {kc[F, res["basis"][[i]]/n], gen[[1]], gen[[2]]}]],
  {i, Length[res["E"]]}];

btResidual::usage = "btResidual[F, P, Q, logs, f, x] checks the log part exactly over F: the remainder P/(Q w) minus the derivative of Sum c Log[(u + v w)/(u - v w)] is T/w with T a polynomial of degree <= g - 1 (the residues match by construction and every generator's norm identity was checked). So T = 0 iff it vanishes at g + 1 points: the difference is evaluated exactly at g + 1 integers x0 (away from the poles), cheap field arithmetic instead of a rational function over F. A nonzero value is confirmed by the full normal form over F (rcNumDen) before anything is concluded: True when T = 0, a non-elementarity certificate for a nonzero T (a holomorphic differential), an internal error when the difference is not of that shape.";
btResidual[F_Association, P_, Q_, logs_List, f_, x_Symbol] := Module[{g = btGenus[f, x], diff, nd, pts = {}, x0 = 2, den, ok},
  diff = P/Q - Total[(#[[1]] btLogDerivative[#[[2]], #[[3]], f, x]) & /@ logs];
  den = kc[F, Q Times @@ ((#[[2]]^2 - f #[[3]]^2) & /@ logs)];
  While[Length[pts] < g + 1,
    If[kc[F, den /. x -> x0] =!= 0, AppendTo[pts, x0]];
    x0++];
  ok = AllTrue[pts, rcNumDen[F, diff /. x -> #][[1]] === 0 &];
  btVerbose[1, "residual check: P/(Q w) - Sum c dLog = T/w at g + 1 points", "points" -> pts, "T vanishes" -> ok];
  If[ok, Return[True, Module]];
  nd = rcNumDen[F, diff];
  If[nd[[1]] === 0, throwInternal["ResidualPointTest", <|"pts" -> pts|>]];
  If[btDeg[nd[[2]], x] =!= 0 || btDeg[nd[[1]], x] > g - 1,
    throwInternal["ResidualNotHolomorphic", <|"num" -> nd[[1]], "den" -> nd[[2]]|>]];
  throwNonElementary["a nonzero holomorphic differential remains after the logarithmic part", <|"T" -> nd[[1]]/nd[[2]]|>]];
