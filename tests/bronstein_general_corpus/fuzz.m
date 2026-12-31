(* fuzz.m -- random derivatives D[F, x], F in a random tower with algebraic
   functions at every level: the verdict is always "elementary", so a
   "NonElementary" is a false certificate and a failed check a wrong answer.
   Environment: SEED, COUNT, CAP (seconds per case), KIND (one of alg log exp
   rde logs place, default all).  Driven by fuzz.py (one process per batch).
   Prints  @@seed-i <TAB> class <TAB> seconds <TAB> detail <TAB> F          *)
LoadModule["bronstein/Bronstein.m"];
zzseed = ToExpression[Environment["SEED"]]; zzcount = ToExpression[Environment["COUNT"]]; zzcap = ToExpression[Environment["CAP"]];
zzkind = Environment["KIND"]; zzfrom = Environment["FROM"]; zzfrom = If[StringQ[zzfrom], ToExpression[zzfrom], 1];
rc1[l_] := RandomChoice[l];
nz[] := rc1[{-3, -2, -1, 1, 2, 3}];
sm[] := rc1[{0, 0, 0, 1, 1, -1}];
base[] := rc1[{x, 1, 1, 1, 1, 1/x}];
lin[t_] := With[{b = rc1[{1, 1, 1, 1, x}]}, b t + sm[] x + nz[]];
rad[u_] := u^(1/rc1[{2, 2, 2, 2, 2, 2, 3}]);
mono[] := rc1[{Log[x], Log[x], Log[x], E^x, E^x, E^(x^2), Log[x + 1], x, x, Log[Log[x]], E^(-1/x), Log[x + Sqrt[x^2 + 1]], Log[1 + Sqrt[x]], E^Sqrt[x], Log[1 + E^x]}];
(* a random algebraic function over t, maybe nested, maybe over a second one *)
alg[t_] := Switch[RandomInteger[{0, 7}],
  0 | 1 | 2 | 3, rad[lin[t]],
  4, rad[t + sm[] x + nz[] rad[t + rc1[{0, 1, x}]]],
  5, rad[lin[t] + nz[] rad[t]],
  6, rad[t^2 + sm[] x t + nz[]],
  7, rad[lin[t]] rad[lin[t]]];
el[t_, y_] := (base[] y + sm[] t + sm[] x + nz[]);
kinds = <|
  "alg" :> Module[{t = mono[], y}, y = alg[t]; rc1[{base[] y^rc1[{1, 3, -1, -3}], el[t, y]/el[t, y], 1/el[t, y]^rc1[{1, 2}], y/lin[t]^rc1[{1, 2}], base[] y t}]],
  "log" :> Module[{t = rc1[{Log[x], Log[x], Log[x + 1], Log[x + Sqrt[x^2 + 1]], Log[1 + Sqrt[x]]}], y}, y = alg[t]; rc1[{t^2 y + nz[] y^3, Log[el[t, y]] t, Log[el[t, y]]^2, y^5 + nz[] x y, Log[el[t, y]] + base[] y}]],
  "exp" :> Module[{t = rc1[{E^x, E^x, E^(x^2), E^Sqrt[x], E^(-1/x), E^(x + Sqrt[x])}], y}, y = alg[t]; rc1[{y/t^rc1[{1, 2}], t^rc1[{-1, 1/2, -3/2}] y, Log[el[t, y]] + y/t, el[t, y]/(t + nz[]), Log[el[t, y]] x}]],
  "rde" :> Module[{t = rc1[{x, x, x, Log[x], E^x}], y, w, v}, y = alg[t]; w = rc1[{y, x y, x + y, 1/y, x + rc1[{2, 3, -2, 1/2}] Log[y], x + rc1[{2, 3, -1}] Log[y + nz[]], x^2 + nz[] Log[t]}];
     v = rc1[{y, 1/y, y^-3, 1/(y + nz[]), 1/t^rc1[{2, 3}], x y, t^2, y/x^rc1[{1, 2, 3}], y^rc1[{-2, 5}] + x}]; v E^w],
  "logs" :> Module[{t = mono[], y, y2}, y = alg[t]; rc1[{Log[el[t, y]] + rc1[{Sqrt[2], 2, 1/3, -1}] Log[el[t, y]], Log[el[t, y]/el[t, y]], Log[el[t, y]] + Log[lin[t]], Log[el[t, y]] + Log[Log[el[t, 0]]]}]],
  "place" :> Module[{t = rc1[{Log[x], E^x, E^x, x}], q = rc1[{2, 2, 3}], y, p}, p = rc1[{x, 1, x + 1}]; y = (t^rc1[{3, 4, 5}] + (rc1[{0, 1, x}] t + p)^2)^(1/2);
     rc1[{Log[(y - (rc1[{0, 1, x}] t + p))/(y + nz[])], Log[y + t^2], Log[t + y] + y/t, y/t^2 + Log[y + 1]}]]|>;
pts = {37/17, 43/20, 11/5};
Do[
  Module[{k, F, f, r, t, v, cls, det = ""},
    SeedRandom[1000 zzseed + i];
    k = If[StringQ[zzkind], zzkind, rc1[Keys[kinds]]];
    F = Quiet[kinds[k]]; f = Quiet[D[F, x]];
    If[!FreeQ[{F, f}, Indeterminate | ComplexInfinity | DirectedInfinity] || FreeQ[F, x], Print["@@", zzseed, "-", i, "\tSKIP\t0\t\t"],
      t = AbsoluteTiming[TimeConstrained[Trager`Private`catchTrager[Bronstein`Private`brGeneralIntegrate[f, x]], zzcap, "zzT"]]; r = t[[2]];
      cls = Which[r === "zzT" || r === $Aborted, "TIMEOUT",
        Head[r] === Trager`Private`tragerFail, det = r[[2]]; Switch[r[[1]], "NonElementary", "FALSE-CERT", "Internal", "INTERNAL", "Unimplemented", "UNIMPL", _, "DECLINE"],
        True,
          v = TimeConstrained[Module[{d = D[r, x] - f}, (Quiet[N[N[d /. x -> #, 100]/(1 + Abs[N[f /. x -> #, 100]])]] & /@ pts)], 20, $Aborted];
          det = "leaves " <> ToString[LeafCount[r]];
          Which[!ListQ[v], "UNVERIFIED", !AllTrue[v, NumericQ], "UNVERIFIED", AllTrue[v, Abs[#] < 10^-18 &], "OK", True, "WRONG"]];
      Print["@@", zzseed, "-", i, "\t", cls, "\t", t[[1]], "\t", k, ": ", det, "\t", ToString[InputForm[F]]]]],
  {i, zzfrom, zzfrom + zzcount - 1}];
