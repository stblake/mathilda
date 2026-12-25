(* ==========================================================================
   281-scientific-io / Parquet -- read and write of Parquet columns, Mathilda
   side.  Twin: parquet_bench.py (pyarrow.parquet at the same settings).

   Run:   cd benchmarks/281-scientific-io && ../../Mathilda -file parquet_bench.m

   Cases (label "parquet <op> <data> <n> <codec>"):
     op     write | read
     data   f64   one float64 column        f32  one float32 column
            i32   one int32 column (written with "DataFormat" -> "Integer32",
                  read back into an int64 buffer)
            tab3  a table of the three
     n      1e5 | 1e7 rows
     codec  none | snappy | zstd  (numbers are never dictionary-encoded, the
            pyarrow twin passes use_dictionary=False to match)
   Each case prints  BENCH<TAB>label<TAB>milliseconds  (the benchmarks/ emit
   contract): the median of 21 warm runs at 1e5 and of 5 at 1e7, after one
   untimed warm-up.  Files live in $TemporaryDirectory and
   are deleted at the end.

   The data and options are GLOBALS on purpose: a packed buffer passed as an
   argument to a user function is materialised before the body runs, which
   would time that instead of the Export.
   ========================================================================== *)

pqDir = $TemporaryDirectory;
pqFiles = {};

pqMedian[f_, reps_] := (f[]; Median[Table[First[AbsoluteTiming[f[]]], {reps}]]);

pqCase[name_, nlabel_, reps_] := Do[
  Module[{file, w, r, codec = c[[1]], label = c[[2]]},
    file = FileNameJoin[{pqDir, "mathilda_pq_bench_" <> name <> "_" <> nlabel <> "_" <> label <> ".parquet"}];
    AppendTo[pqFiles, file];
    w = pqMedian[Export[file, pqData, CompressionMethod -> codec, Sequence @@ pqOpts] &, reps];
    r = pqMedian[Import[file] &, reps];
    Print["BENCH\tparquet write ", name, " ", nlabel, " ", label, "\t", ToString[Round[1000. w, 0.001]]];
    Print["BENCH\tparquet read ", name, " ", nlabel, " ", label, "\t", ToString[Round[1000. r, 0.001]]]],
  {c, {{"None", "none"}, {"Snappy", "snappy"}, {"ZSTD", "zstd"}}}];

SeedRandom[281];
Do[
  {pqN, pqNLabel, pqReps} = pqSpec;
  pqF64 = RandomReal[{-1, 1}, pqN];
  pqF32 = NDArray[RandomReal[{-1, 1}, pqN], DataType -> "float32"];
  pqI32 = RandomInteger[{-2^31, 2^31 - 1}, pqN];
  pqData = <|"C1" -> pqF64|>; pqOpts = {}; pqCase["f64", pqNLabel, pqReps];
  pqData = <|"C1" -> pqF32|>; pqOpts = {}; pqCase["f32", pqNLabel, pqReps];
  pqData = <|"C1" -> pqI32|>; pqOpts = {"DataFormat" -> "Integer32"}; pqCase["i32", pqNLabel, pqReps];
  pqData = <|"x" -> pqF64, "y" -> pqF32, "k" -> pqI32|>; pqOpts = {"DataFormat" -> {"k" -> "Integer32"}};
  pqCase["tab3", pqNLabel, pqReps],
  {pqSpec, {{10^5, "1e5", 21}, {10^7, "1e7", 5}}}];
pqData = pqF64 = pqF32 = pqI32 = Null;

Scan[If[FileExistsQ[#], DeleteFile[#]] &, DeleteDuplicates[pqFiles]];
