(* IntegralTableCheck.m -- the real-line derivative check shared by the
   integral tables (src/internal/GRTable.m, src/internal/CRCMathTablesIntegrals.m)
   and their verification tooling (tools/gr/verify.m, tools/gr/branchaudit.m).

   A table antiderivative F of f is accepted only when D[F, x] == f at sample
   points spread over EVERY real component of f's real domain: both signs of x,
   and several periods of a periodic integrand.  A sample point is in the real
   domain when f is finite and real there; a point outside it says nothing about
   the formula (the book's antiderivative is a real-variable statement) and is
   skipped.

   Why both signs and several periods.  A table formula is usually derived on
   one component of the real domain and stated as if it held on all of them.
   Two classes of wrong answer pass a check that samples only 0 < x < 1.5:
     - ArcSec[x/c] for Int c/(x Sqrt[x^2 - c^2]) dx: d/dx ArcSec[x/c] is
       c/(|x| Sqrt[x^2 - c^2]), so the formula is wrong for every x < -c
       (CRC Formulas 171, 178, 181, ...);
     - a half-angle substitution whose radicand changes sign from one period
       to the next: G&R 2.621.1's EllipticF[ArcSin[Sqrt[2 Sin[x]/(1 + Sin[x] +
       Cos[x])]], 1/2] for Int dx/Sqrt[Sin[2 x]] is right on (0, Pi/2) and
       wrong on (Pi, 3 Pi/2), where Sin[2 x] > 0 again.
   The point set below covers |x| from 0.31 to 27.1 on both sides: at least two
   periods for every frequency down to about 1/4, which is the scale the table
   generics (31/97 .. 79/113) put the parameters at.  A component of a periodic
   integrand is a translate of one that is sampled, so a handful of periods is
   the whole real domain in practice.

   IntegralTableCheck`RealLineQ[F, f, x] is True when every in-domain sample
   agrees (relative 10^-6, at 20 digits) and at least one sample is in the
   domain.  The free symbols other than x are set to generic positive rationals
   first.  IntegralTableCheck`RealLineDisagreements[F, f, x] is the list of
   {x, residual} disagreements alone (empty also when no sample is in the
   domain); IntegralTableCheck`RealLineReport[F, f, x, rep] is
   {in-domain agreements, disagreements} at the parameter values rep, for the
   audit tools. *)

IntegralTableCheck`Private`savedPath = $ContextPath;
$ContextPath = {"System`"};
Begin["IntegralTableCheck`Private`"];

IntegralTableCheck`Points = Join[#, -#] &[
  {31/100, 77/100, 143/100, 229/100, 7/2, 41/10, 503/100, 67/10, 93/10, 137/10, 271/10}];

IntegralTableCheck`Generics = {31/97, 47/89, 53/71, 61/83, 67/101, 73/109, 79/113, 37/59};

finiteQ[z_] := NumberQ[z] && Abs[z] < 10^300;

(* f is real at the point: finite, and its imaginary part negligible *)
realQ[z_] := finiteQ[z] && Abs[Im[z]] <= 10^-10 Max[1, Abs[z]];

genericRules[e_, x_] := Module[{syms},
  syms = DeleteDuplicates[Cases[e, s_Symbol /; Context[s] =!= "System`" && s =!= x, {0, Infinity}]];
  Thread[syms -> Take[PadRight[IntegralTableCheck`Generics, Length[syms],
                               IntegralTableCheck`Generics], Length[syms]]]];

(* Abs' and Sign' have no numeric value: the real-line form Abs[u] = Sqrt[u^2]
   is differentiated instead (the sample points and generics are real) *)
deriv[F_, x_] := Quiet[D[F /. Abs[u_] :> Sqrt[u^2], x]];

(* {ok, bad list} over the point set; rep fixes the free symbols *)
scan[F_, f_, x_, rep_] := Module[{d, fv, z, ok = 0, bad = {}},
  d = deriv[F, x] - f;
  Do[fv = Quiet[N[(f /. rep) /. x -> p, 20]];
     If[!realQ[fv], Continue[]];
     z = Quiet[N[(d /. rep) /. x -> p, 20]];
     If[!finiteQ[z], Continue[]];
     If[Abs[z] <= 10^-6 Max[1, Abs[fv]], ok++, AppendTo[bad, {p, z}]],
     {p, IntegralTableCheck`Points}];
  {ok, bad}];

(* z is a finite real number (up to a negligible imaginary part): a sample of
   the integrand there is inside its real domain *)
IntegralTableCheck`RealNumberQ[z_] := realQ[z];

IntegralTableCheck`RealLineQ[F_, f_, x_Symbol] := IntegralTableCheck`RealLineQ[F, f, x, genericRules[{F, f}, x]];

IntegralTableCheck`RealLineQ[F_, f_, x_Symbol, rep_List] := Module[{r},
  r = scan[F, f, x, rep];
  r[[1]] > 0 && r[[2]] === {}];

IntegralTableCheck`RealLineReport[F_, f_, x_Symbol, rep_List] := scan[F, f, x, rep];

(* the {x, residual} disagreements alone, at the generic parameter values; {}
   when there are none, including when no sample is in the real domain *)
IntegralTableCheck`RealLineDisagreements[F_, f_, x_Symbol] := scan[F, f, x, genericRules[{F, f}, x]][[2]];

End[];
$ContextPath = IntegralTableCheck`Private`savedPath;
