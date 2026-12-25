(* ==========================================================================
   281-scientific-io / Matrix Market -- read and write, Mathilda side.
   Twin: mtx_bench.py (scipy.io.mmread / mmwrite; fast_matrix_market as [fmm]).

   Run:   cd benchmarks/281-scientific-io && ../../Mathilda -file mtx_bench.m
          (put  mtxMax = 10^8;  in front to add the 10^8-nonzero cases, which
          need ~4 GB of disk and ~8 GB of memory)

   Labels: "mtx <op> <nnz> <structure> <field> [<order>]"
     op         read | write
     nnz        1e5 | 1e7 | 1e8    (stored entries; a 1e5 matrix is 10^4 x 10^4,
                                    1e7 is 10^6 x 10^6, 1e8 is 10^7 x 10^7)
     structure  general | symmetric (a banded symmetric matrix, 10 diagonals,
                                     only the lower triangle stored)
     field      real | integer
     order      rowmajor (what both writers produce) | colmajor (the order of
                the large public collections; read only)
   Read is end to end: the file to a canonical SparseArray (sorted CSR,
   duplicates and zeros resolved) on this side, to scipy's COO matrix on the
   other (no CSR conversion; [fmm csr] adds it). Write starts from the
   in-memory matrix.

   Each line is  BENCH<TAB>label<TAB>milliseconds : the median of warm runs
   (11 at 1e5, 3 above) after one untimed warm-up. Files go to
   $TemporaryDirectory and are deleted when their case is done.
   ========================================================================== *)

If[!IntegerQ[mtxMax], mtxMax = 10^7];
mtxMedian[f_, reps_] := (f[]; Median[Table[First[AbsoluteTiming[f[]]], {reps}]]);
mtxEmit[label_, secs_] := Print["BENCH\t", label, "\t", ToString[NumberForm[1000. secs, {12, 3}]]];
mtxReps[n_] := If[n <= 10^5, 11, 3];
mtxTag[n_] := "1e" <> ToString[Round[Log10[n]]];
mtxDim[n_] := Which[n == 10^5, 10^4, n == 10^7, 10^6, True, 10^7];

(* A random m x m matrix with about n distinct entries. *)
mtxRandom[n_, field_] := Module[{m = mtxDim[n], p, v},
  p = RandomInteger[{1, m}, {n, 2}];
  v = If[field === "integer", RandomInteger[{-10^6, 10^6}, n], RandomReal[{-1, 1}, n]];
  SparseArray[p -> v, {m, m}, If[field === "integer", 0, 0.]]];
(* Banded symmetric, 10 diagonals stored (about n entries written). *)
mtxBanded[n_] := Module[{m = n/10, b},
  b = SparseArray[Table[Band[{k, 1}] -> RandomReal[{-1, 1}, m - k + 1], {k, 1, 10}], {m, m}, 0.];
  b + Transpose[b]];

SeedRandom[281];
mtxFile = FileNameJoin[{$TemporaryDirectory, "mathilda_mtx_bench_b.mtx"}];
mtxOut = FileNameJoin[{$TemporaryDirectory, "mathilda_mtx_bench_w.mtx"}];
Do[
  Do[
    mtxS = If[c[[1]] === "symmetric", mtxBanded[n], mtxRandom[n, c[[2]]]];
    mtxLab = StringRiffle[{"mtx", "%s", mtxTag[n], c[[1]], c[[2]]}, " "];
    Export[mtxFile, mtxS];
    mtxEmit[StringReplace[mtxLab, "%s" -> "read"] <> " rowmajor", mtxMedian[(Import[mtxFile]) &, mtxReps[n]]];
    mtxEmit[StringReplace[mtxLab, "%s" -> "write"], mtxMedian[(Export[mtxOut, mtxS]) &, mtxReps[n]]];
    If[c === {"general", "real"},
      Export[mtxFile, mtxS, "EntryOrder" -> "ColumnMajor"];
      mtxEmit[StringReplace[mtxLab, "%s" -> "read"] <> " colmajor", mtxMedian[(Import[mtxFile]) &, mtxReps[n]]]];
    DeleteFile[mtxFile]; DeleteFile[mtxOut];
    Clear[mtxS],
    {c, If[n > 10^7, {{"general", "real"}}, {{"general", "real"}, {"general", "integer"}, {"symmetric", "real"}}]}],
  {n, Select[{10^5, 10^7, 10^8}, # <= mtxMax &]}]
