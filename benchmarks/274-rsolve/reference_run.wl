(* One-time reference run (NOT part of the pipeline): evaluates every corpus
   case in the reference kernel, 60 s each, and writes reference.jsonl next to
   this file.  run.py only reads reference.jsonl; it never starts the
   reference kernel.
     wolframscript -file benchmarks/274-rsolve/reference_run.wl *)
dir = DirectoryName[$InputFileName];
Get[FileNameJoin[{dir, "corpus.m"}]];
out = OpenWrite[FileNameJoin[{dir, "reference.jsonl"}]];
Do[
  Module[{id = case[[1]], in = case[[3]], t, r, status, s},
    {t, r} = AbsoluteTiming[TimeConstrained[Quiet[ToExpression[in]], 60, $TimedOut]];
    status = Which[r === $TimedOut, "timeout",
      !FreeQ[r, RSolve | RSolveValue], "unevaluated",
      !FreeQ[r, DifferenceRoot], "differenceroot",
      True, "ok"];
    s = ToString[r, InputForm, PageWidth -> Infinity, CharacterEncoding -> "ASCII"];
    WriteString[out, ExportString[<|"id" -> id, "status" -> status, "time" -> t, "output" -> s|>,
      "RawJSON", "Compact" -> True], "\n"]],
  {case, rsolveCorpus}];
Close[out];
