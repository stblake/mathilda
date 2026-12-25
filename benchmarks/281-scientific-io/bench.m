(* ==========================================================================
   Experiment 281 -- scientific array I/O (HDF5, netCDF, GRIB, Parquet,
   Matrix Market), Mathilda side. Twin: bench.py (h5py, netCDF4-python,
   eccodes / cfgrib, pyarrow.parquet, scipy.io).

   This driver runs the three halves in one process, in the order run_all.py
   expects one .m / .py pair per experiment folder:
       h5nc_bench.m     HDF5, netCDF, GRIB
       parquet_bench.m  Parquet
       mtx_bench.m      Matrix Market
   Each prints   BENCH<TAB>label<TAB>milliseconds   (warm medians), the labels
   matching the .py halves exactly. By default the 10^8-element cases run;
   set  hbMax = 10^7  (and leave mtxMax unset) first for a ~10 minute run:
       cd benchmarks/281-scientific-io && ../../Mathilda -file bench.m
   Results and the analysis are in README.md.
   ========================================================================== *)

Get["h5nc_bench.m"];
Get["parquet_bench.m"];
Get["mtx_bench.m"];
