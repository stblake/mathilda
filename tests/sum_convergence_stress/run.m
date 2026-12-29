(* tests/sum_convergence_stress/run.m -- developer runner (the ctest driver is
   tests/test_sum_convergence_stress.c).  From the repository root:

       ./Mathilda -file tests/sum_convergence_stress/run.m

   prints one line per record (verdict, label, answer) and a tally. *)

Get["tests/sum_convergence_stress/prelude.m"];
sccFiles = FileNames["tests/sum_convergence_stress/corpus_*.m"];
sccTally = <||>;
Do[
  Module[{sccRecs = Get[sccFile]},
    Do[
      Module[{sccV = Apply[sccCheck, sccRec], sccA},
        sccTally[sccV] = Lookup[sccTally, sccV, 0] + 1;
        If[sccV =!= "PASS",
          sccA = Apply[sccAnswer, sccRec];
          Print[sccV, "  ", sccRec[[1]], "  ", ToString[sccA, InputForm]]]],
      {sccRec, sccRecs}]],
  {sccFile, sccFiles}];
Print["TALLY ", sccTally];
