(* ========================================================================== *)
(* gunther/Answer.m -- the antiderivative (Theorem 6.5) in the shape the other *)
(* algebraic integrators write theirs.                                          *)
(*                                                                            *)
(*   Integral omega = G y^-m + Sum_F b_F/(n beta_F) Sum_{alpha^n = beta_F}       *)
(*                       alpha^m Log[g_F/y - alpha].                             *)
(*                                                                            *)
(* A fibre over Q(lambda0) (lambda0 = z, a root of rho(z)) sums over z as well. *)
(* With mu m + nu n = 1 and beta = lambda0^mu, the map                          *)
(*   (z, alpha) -> theta = alpha^m z^nu,   z = theta^n,  alpha = theta^mu       *)
(* is a bijection from {(z, alpha): rho(z) = 0, alpha^n = z^mu} onto the roots  *)
(* of rho(theta^n), so the double sum is ONE RootSum over rho(#^n),             *)
(*   RootSum[rho(#^n) &, b(z) z^(-mu-nu)/n # Log[g(x, z)/y - z^q #^mu'] &]       *)
(* (z = #^n, mu = mu' + q n, 0 <= mu' < n): the shape Trager's engine and       *)
(* GeneralisedGoursat give, which the shared presentation pass                  *)
(* (algebraic/RootSumPresent.m via Trager`Private`presentable) turns into real  *)
(* ArcTan / ArcTanh / Log terms.  A rational fibre is the case rho = z - lambda0. *)
(* ========================================================================== *)

fibreTerm[F_, minpoly_, n_, m_, y_] := Module[{x = xVar[], K = F["K"], mu, nu, mup, q, th, rho, lam, b, g, poly, body},
  {mu, nu} = bezoutMN[m, n];
  mup = Mod[mu, n]; q = (mu - mup)/n;
  lam = F["lam0"]; b = F["b"]; g = F["A"]/F["B"];
  rho = If[minpoly === None, gz - lam, minpoly];
  If[minpoly =!= None, (* lambda0 = z, the generator of K *)
    {lam, b, g} = {lam, b, g} /. gz -> th^n];
  poly = Expand[rho /. gz -> th^n];
  body = (b lam^(-mu - nu)/n) th Log[g/y - lam^q th^mup];
  With[{pp = poly /. th -> Slot[1], bb = body /. th -> Slot[1]},
    RootSum[Function[pp], Function[bb]]]];

(* the type1 answer in x and the symbol y (y^n = out["r"]), the Moebius step  *)
(* undone: x = c + 1/w, y_w = w^(R/n) y(c + 1/w), so w -> 1/(x - c),         *)
(* y_w -> (x - c)^(-R/n) y.                                                     *)
answerY[out_, y_] := Module[{x = xVar[], n = out["n"], m = out["m"], A, c, R},
  A = Together[out["G"]] y^(-m) + Total[fibreTerm[#["F"], #["minpoly"], n, m, y] & /@ out["fibres"]];
  If[out["mobius"] =!= None,
    {c, R} = out["mobius"];
    A = A /. {x -> 1/(x - c), y -> (x - c)^(-R/n) y}];
  A];

(* ---- genus one (Section 7): Carlson's R_F for the first-kind part --------- *)
(* Theorem 7.2: Integral f dx/y = G/y + (logarithms of the torsion fibres)     *)
(*   + b Integral x dx/y + a Integral dx/y + Sum_p c_p Integral dx/((x - p) y).  *)
(* Integral dx/Y = -2/Sqrt[c] R_F(x - e1, x - e2, x - e3), Y = Sqrt[c] Prod    *)
(* Sqrt[x - e_i] (DLMF 19.16): the core has CarlsonRF.  It has no R_D or R_J   *)
(* (nor their derivatives), so the second-kind part b x/y and each third-kind  *)
(* pole stay as Inactive[Integrate] terms -- a documented gap, not an answer    *)
(* the method claims.                                                          *)
(* Returns {answer, elementary part, a, the branch ratio Ysub/Yb, the inactive *)
(* integrand}: the pieces GuntherElliptic's verifier needs.                    *)
ellipticAnswer[out_, y_, Ysub_] := Module[{x = xVar[], r = out["r"], c, es, Yb, IF, A, A0, rest = 0, ratio = 1},
  A0 = answerY[out, y] /. y -> Ysub;
  A = A0;
  If[out["first"] =!= 0,
    (* the branch Yb of the R_F formula differs from Ysub by a sign that is     *)
    (* constant only on regions; the first-kind part is written against Ysub's  *)
    (* own branch through the ratio Ysub/Yb, a locally constant +-1             *)
    c = Coefficient[r, x, 3];
    es = Table[Root[Function[Evaluate[(r /. x -> #)]], k], {k, 3}];
    Yb = Sqrt[c] Times @@ (Sqrt[x - #] & /@ es);
    IF = -2/Sqrt[c] CarlsonRF[x - es[[1]], x - es[[2]], x - es[[3]]];
    ratio = Ysub/Yb;
    A = A + out["first"] ratio IF];
  If[out["second"] =!= 0, rest = rest + out["second"] x];
  If[out["third"] =!= None, rest = rest + out["third"][[1]]/out["third"][[2]]];
  If[rest =!= 0, A = A + Inactive[Integrate][Together[rest]/Ysub, x]];
  {A, A0, out["first"], ratio, If[rest === 0, 0, Together[rest]/Ysub]}];
