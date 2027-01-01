(* run.m -- integrate the cases of the file CASES (lines CASE<TAB>id<TAB>fam<TAB>f)
   with BronsteinIntegrate (METHOD=Bronstein) or plain Integrate (METHOD=Automatic),
   and print one RESULT line per case:
     RESULT<TAB>id<TAB>fam<TAB>class<TAB>seconds<TAB>detail
   class: OK | SLOWCHECK (verified numerically, PossibleZeroQ out of time) |
          WRONG | CERT ("not elementary") | DECLINE | TIMEOUT | UNEVAL.
   stress.py reads CERT as FALSE_CERT on a family that is elementary by
   construction; on the random family it is a claim FriCAS cross-checks.  *)
LoadModule["bronstein/Bronstein.m"];
method = Environment["METHOD"]; If[!StringQ[method], method = "Bronstein"];
budget = ToExpression[Environment["BUDGET"]]; If[!NumberQ[budget], budget = 30];
lines = Select[ReadList[Environment["CASES"], String], StringLength[#] > 5 && StringTake[#, 5] === "CASE\t" &];
Do[Module[{parts = StringSplit[ln, "\t"], id, fam, f, t0, res, cls, det = ""},
   {id, fam} = parts[[2 ;; 3]]; f = ToExpression[parts[[4]]];   (* parts[[5]], when present, is the source F *)
   t0 = AbsoluteTime[]; Trager`$LastCertificate = None;
   res = TimeConstrained[Quiet[If[method === "Bronstein", BronsteinIntegrate[f, x], Integrate[f, x]]], budget, $Aborted];
   Which[
     res === $Aborted, cls = "TIMEOUT",
     ListQ[res] && First[res] === "not elementary", cls = "CERT";
       det = res[[2]] <> " [witness: " <> If[AssociationQ[Trager`$LastCertificate],
         With[{c = Trager`$LastCertificate["Check"]}, If[StringQ[c], c, First[c]]], "none"] <> "]",
     ListQ[res], cls = "DECLINE"; det = res[[2]],
     !FreeQ[res, Integrate], cls = "UNEVAL",
     (pz = Quiet[TimeConstrained[PossibleZeroQ[D[res, x] - f], 60, $Aborted]]) === True, cls = "OK",
     (* PossibleZeroQ out of time on a large answer: a 30-digit check at three
        points separates a slow verification (SLOWCHECK) from a wrong answer;
        a symbolic parameter a is given the value 1/7 there *)
     pz === $Aborted && AllTrue[{7/10, 13/10, 23/10},
        Abs[Quiet[N[((D[res, x] - f) /. a -> 1/7) /. x -> #, 30]]] < 10^-20 &], cls = "SLOWCHECK",
     True, cls = "WRONG"; det = ToString[InputForm[res]]];
   Print["RESULT\t", id, "\t", fam, "\t", cls, "\t", Round[AbsoluteTime[] - t0, 0.01], "\t", det]],
  {ln, lines}];
