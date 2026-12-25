(* ==========================================================================
   281-scientific-io / HDF5, netCDF, GRIB -- read and write, Mathilda side.
   Twin: h5nc_bench.py (h5py, netCDF4-python, eccodes / cfgrib).

   Run:   cd benchmarks/281-scientific-io && ../../Mathilda -file h5nc_bench.m
          (add  hbMax = 10^7;  in front to skip the 10^8 cases)

   Labels: "<fmt> <op> <dtype> <shape> <n> <codec>"
     fmt    hdf5 | netcdf          op  write | read
     dtype  f64 | f32 | i32        (i32: Mathilda writes its int64 Integers as
            "Integer32" and reads them back into an int64 buffer -- it has no
            32-bit integer dtype; numpy writes and reads an int32 array, and
            its "[int64]" lines do Mathilda's work: write int64 data as int32,
            read int32 into an int64 array)
     shape  1d | 3d                n   1e5 | 1e7 | 1e8
     codec  none | gzip4           (deflate level 4, ~1 MiB chunks; 1e8 cases
                                    are uncompressed only)
   GRIB:  "grib <op> <n> <packing>"  -- n values as 250 x 400 fields (1e5: one
   field, 1e7: 100 messages), packing ieee (exact) | simple16 (16 bits).

   Each line is  BENCH<TAB>label<TAB>milliseconds : the median of warm runs
   (21 at 1e5, 5 at 1e7, 3 at 1e8) after one untimed warm-up. Files are written
   to $TemporaryDirectory and deleted as soon as their case is done.

   Data and options are GLOBALS: a packed buffer passed to a user function as
   an argument would be timed being materialised, not exported.
   ========================================================================== *)

If[!IntegerQ[hbMax], hbMax = 10^8];
hbDir = $TemporaryDirectory;

hbMedian[f_, reps_] := (f[]; Median[Table[First[AbsoluteTiming[f[]]], {reps}]]);
hbEmit[label_, secs_] := Print["BENCH\t", label, "\t", ToString[NumberForm[1000. secs, {12, 3}]]];
hbReps[n_] := Which[n <= 10^5, 21, n <= 10^7, 5, True, 3];
hbShape["1d", n_] := {n};
hbShape["3d", n_] := Which[n == 10^5, {50, 40, 50}, n == 10^7, {200, 250, 200}, True, {400, 500, 500}];
hbNs = Select[{10^5, 10^7, 10^8}, # <= hbMax &];
hbNTag[n_] := "1e" <> ToString[Round[Log10[n]]];

(* Bit-identical data in both halves, so compression does the same work:
   x_i = frac(i phi) (a low-discrepancy sequence; float32 by rounding it) and
   k_i = (2654435761 i mod 2^31) - 2^30, computed the same way in numpy. *)
Do[
  Do[
    hbSh = hbShape[shape, n];
    hbData["f64"] = ArrayReshape[Mod[Range[n] * 0.6180339887498949, 1.], hbSh];
    hbData["f32"] = ToNDArray[hbData["f64"], DataType -> "float32"];
    hbData["i32"] = ArrayReshape[Mod[Range[n] * 2654435761, 2^31] - 2^30, hbSh];
    Do[
      Do[
        If[n == 10^8 && codec =!= "none", Continue[]];
        Do[
          hbFile = FileNameJoin[{hbDir, "mathilda_h5nc_bench." <> If[fmt === "hdf5", "h5", "nc"]}];
          hbX = hbData[dt];
          hbOpts = Join[If[dt === "i32", {"DataFormat" -> "Integer32"}, {}],
                        If[codec === "gzip4", {CompressionLevel -> 4}, {}]];
          hbName = If[fmt === "hdf5", "/x", "x"];
          hbLab = StringRiffle[{fmt, "write", dt, shape, hbNTag[n], codec}, " "];
          hbEmit[hbLab, hbMedian[(Export[hbFile, hbName -> hbX, Sequence @@ hbOpts]) &, hbReps[n]]];
          hbLab = StringRiffle[{fmt, "read", dt, shape, hbNTag[n], codec}, " "];
          hbEmit[hbLab, hbMedian[(Import[hbFile, {"Datasets", hbName}]) &, hbReps[n]]];
          DeleteFile[hbFile],
          {fmt, {"hdf5", "netcdf"}}],
        {codec, {"none", "gzip4"}}],
      {dt, {"f64", "f32", "i32"}}];
    Clear[hbData],
    {shape, {"1d", "3d"}}],
  {n, hbNs}];

(* GRIB: 250 x 400 fields *)
Do[
  hbFields = ArrayReshape[250. + 60. Mod[Range[n] * 0.6180339887498949, 1.], {n/10^5, 250, 400}];
  hbX = If[n == 10^5, hbFields[[1]], hbFields];
  Do[
    hbFile = FileNameJoin[{hbDir, "mathilda_h5nc_bench.grib2"}];
    hbOpts = If[pk === "ieee", {}, {"PackingType" -> "grid_simple", "BitsPerValue" -> 16}];
    hbEmit["grib write " <> hbNTag[n] <> " " <> pk, hbMedian[(Export[hbFile, hbX, Sequence @@ hbOpts]) &, hbReps[n]]];
    hbEmit["grib read " <> hbNTag[n] <> " " <> pk, hbMedian[(Import[hbFile, "Data"]) &, hbReps[n]]];
    DeleteFile[hbFile],
    {pk, {"ieee", "simple16"}}],
  {n, Select[{10^5, 10^7}, # <= hbMax &]}];
Clear[hbFields, hbX];
