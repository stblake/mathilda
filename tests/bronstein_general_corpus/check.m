(* check.m -- one case of corpus.m in one process (driven by run.py).
   Environment: GC_CORPUS the corpus file, GC_ID the case (or GC_F an integrand
   in InputForm), GC_MODE general | ship, GC_CAP seconds for the engine,
   GC_CHECK seconds for the check.  Prints "@@key value" lines.             *)
zzMode = Environment["GC_MODE"]; zzCap = ToExpression[Environment["GC_CAP"]]; zzCk = ToExpression[Environment["GC_CHECK"]];
zzOut[zzk_, zzv_] := Print["@@", zzk, " ", If[StringQ[zzv], zzv, ToString[InputForm[zzv]]]];
If[StringQ[Environment["GC_F"]], zzf = ToExpression[Environment["GC_F"]],
  Get[Environment["GC_CORPUS"]];
  zzrec = SelectFirst[bronsteinGeneralCorpus, #["id"] === Environment["GC_ID"] &, None];
  If[zzrec === None, zzOut["verdict", "NOCASE"]; Quit[]];
  zzf = ReleaseHold[zzrec["f"]]];
If[zzMode === "general", LoadModule["bronstein/Bronstein.m"]];
zzOut["f", zzf];
zzt = AbsoluteTiming[TimeConstrained[
  If[zzMode === "general",
    Trager`Private`catchTrager[Bronstein`Private`brGeneralIntegrate[zzf, x]],
    Integrate[zzf, x, Method -> "Bronstein"]], zzCap, "zzTIMEOUT"]];
zzr = zzt[[2]]; zzOut["seconds", zzt[[1]]];
Which[
  zzr === "zzTIMEOUT" || zzr === $Aborted, zzOut["verdict", "TIMEOUT"]; Quit[],
  Head[zzr] === Trager`Private`tragerFail, zzOut["verdict", zzr[[1]]]; zzOut["reason", zzr[[2]]]; Quit[],
  !FreeQ[zzr, Integrate], zzOut["verdict", "UNEVALUATED"]; Quit[]];
zzOut["leaves", LeafCount[zzr]];
zzOut["answer", zzr];
zzOut["verdict", "ANSWER"];
(* D[r, x] - f at points: the first three lie by the engine's sample point
   37/17 (its branch), the others elsewhere on the real line and off it      *)
zzPts = {37/17, 43/20, 11/5, 1/7, 7/10, 31/10, 53/10, 12, 2 + I/3, -3/2 + 2 I/5, 1/2 - 9 I/5};
zzRS[zze_] := zze /. RootSum[zzp_, zzg_] :> Total[(zzg[#[[1, 2]]]) & /@ NSolve[zzp[zzz] == 0, zzz, WorkingPrecision -> 130]];
zzRes[zzd_, zzp_] := Module[{a = Quiet[N[zzf /. x -> zzp, 100]], b = Quiet[N[zzd /. x -> zzp, 100]]},
  If[NumericQ[a] && NumericQ[b] && FreeQ[{a, b}, Overflow | Underflow], N[Abs[a - b]/(1 + Abs[a])], None]];
zzCheck[] := Module[{d = D[zzr, x], v},
  v = zzRes[d, #] & /@ zzPts;
  If[Count[v, None] > 6, d = D[zzRS[zzr], x]; v = zzRes[d, #] & /@ zzPts];
  v];
zzv = TimeConstrained[zzCheck[], zzCk, $Aborted];
If[!ListQ[zzv], zzOut["check", "CHECK-TIMEOUT"]; Quit[]];
zzb = Table[If[zzv[[zi]] === None, "-", If[zzv[[zi]] < 10^-20, "0", "X"]], {zi, Length[zzv]}];
zzOut["points", StringJoin[zzb]];
zzOut["check", Which[
  Union[Take[zzb, 3]] === {"-"}, If[MemberQ[zzb, "X"], "BAD-NO-HOME", If[MemberQ[zzb, "0"], "OK", "UNCHECKED"]],
  MemberQ[Take[zzb, 3], "X"], "WRONG",
  MemberQ[zzb, "X"], "BRANCH",
  True, "OK"]];
