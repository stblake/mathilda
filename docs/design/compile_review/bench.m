(* Compile[] / auto-compilation review benchmark (docs/design/compile_review_2026-12.md).
   Run:  ./Mathilda -file docs/design/compile_review/bench.m
   Prints one line per case: label, ns per iteration/element (median of 5 warm runs). *)

med[l_] := Sort[l][[Ceiling[Length[l]/2]]];
bench[label_, expr_, n_] := Module[{t},
  expr; (* warm *)
  t = med[Table[First[AbsoluteTiming[expr]], {5}]];
  Print[label, "\t", NumberForm[10.^9 t / n, {6, 1}]]];
SetAttributes[bench, HoldAll];

n6 = 10^6; n7 = 10^7;
v = RandomReal[1, n6];

(* 1: AddTo in a top-level Do (numloop) vs the Set spelling *)
bench["do-set      s = s + Sin", Module[{s = 0.}, Do[s = s + Sin[i 0.001], {i, n6}]; s], n6];
bench["do-addto    s += Sin   ", Module[{s = 0.}, Do[s += Sin[i 0.001], {i, n6}]; s], n6];

(* 2: array returned from a compiled function *)
cfT = Compile[{{n, _Integer}}, Table[i 0.5, {i, n}]];
bench["cf-table-return /el    ", cfT[n6], n6];
cfP = Compile[{{n, _Integer}}, Module[{a = Table[0., {n}]}, Do[a[[i]] = i 0.5, {i, n}]; a]];
bench["cf-partset-return /el  ", cfP[n6], n6];
bench["cf-table-return 2e6 /el", cfT[2 n6], 2 n6];

(* 3: uninitialised Module locals (x/2 would be Real-typed in Compile, as in the
   reference implementation; Quotient keeps the integer Collatz step exact) *)
cfC = Compile[{{m, _Integer}}, Module[{x, s = 0}, Do[x = k; While[x != 1, x = If[EvenQ[x], Quotient[x, 2], 3 x + 1]; s++], {k, 1, m}]; s]];
bench["collatz-uninit /k      ", cfC[20000], 20000];

(* 4: Table over an integer iterator with an inexact body *)
bench["table-int-iter /el     ", Table[Sin[i 1.*^-6]^2, {i, n6}], n6];
bench["table-real-iter /el    ", Table[Sin[x]^2 + x, {x, 0., 1., 10^-6}], n6];

(* 5: a CompiledFunction called inside Compile *)
cfI = Compile[{x}, x^2 + 1.];
cfO = Compile[{{n, _Integer}}, Module[{s = 0.}, Do[s += cfI[i 0.001], {i, n}]; s]];
bench["cf-in-cf /iter         ", cfO[n6], n6];

(* 6: read-only Part loop at top level *)
bench["toplevel-part-read /el ", Module[{s = 0.}, Do[s = s + v[[i]] v[[i]], {i, Length[v]}]; s], n6];
cfR = Compile[{{w, _Real, 1}}, Module[{s = 0.}, Do[s += w[[i]] w[[i]], {i, Length[w]}]; s]];
bench["cf-part-read /el       ", cfR[v], n6];

(* 7: fused array body vs interpreter *)
cfF = Compile[{{w, _Real, 1}}, Total[w^2 + Sin[w]]];
bench["cf-fused-total /el     ", cfF[v], n6];
bench["interp-total /el       ", Total[v^2 + Sin[v]], n6];

(* scalar loops: VM quality *)
cfA = Compile[{{n, _Integer}}, Module[{s = 0.}, Do[s += i 1.0001 - s 0.5, {i, n}]; s]];
bench["cf-arith-loop /iter    ", cfA[n7], n7];
cfS = Compile[{{n, _Integer}}, Module[{s = 0.}, Do[s += Sin[i 0.001] Cos[i 0.002], {i, n}]; s]];
bench["cf-sincos-loop /iter   ", cfS[n7], n7];
bench["cf-call-overhead /call ", Do[cfI[1.5], {n6}], n6];
