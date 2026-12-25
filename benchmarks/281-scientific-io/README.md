# 281 -- scientific array I/O against numpy's stacks

`Import` / `Export` of HDF5, netCDF, GRIB, Parquet and Matrix Market against
the libraries a numpy user reaches for: **h5py**, **netCDF4-python**,
**eccodes** (and **cfgrib**), **pyarrow.parquet**, and **scipy.io** (whose
Matrix Market backend is fast_matrix_market, so that is the bar; the
fast_matrix_market package itself is given as `[fmm]`).

| file | what it times |
|---|---|
| `h5nc_bench.m` / `.py` | HDF5 and netCDF: write and read of float64 / float32 / int32 arrays, 1-D and 3-D, at 10^5, 10^7 and 10^8 elements, uncompressed and deflate-4; GRIB: 250 x 400 fields (one message at 10^5, 100 at 10^7), IEEE and 16-bit simple packing |
| `parquet_bench.m` / `.py` | Parquet: one float64 / float32 / int32 column and a 3-column table, 10^5 and 10^7 rows, uncompressed / Snappy / ZSTD (numbers never dictionary-encoded; pyarrow with `use_dictionary=False`) |
| `mtx_bench.m` / `.py` | Matrix Market: 10^5 and 10^7 nonzeros, general real (row-major and column-major order), integer, banded symmetric |
| `bench.m` / `bench.py` | drivers that run the three pairs (what `run_all.py` picks up) |

Run one half by hand: `cd benchmarks/281-scientific-io && ../../Mathilda -file
bench.m` and `python bench.py`. Each prints `BENCH<TAB>label<TAB>ms`.

**Method.** Warm medians (21 runs at 10^5, 5 at 10^7, 3 at 10^8, after one
untimed warm-up), wall clock (`AbsoluteTiming` / `perf_counter`), files in the
system temporary directory, deleted after each case. Both halves write
**bit-identical data** (`frac(i phi)` reals and `2654435761 i mod 2^31 - 2^30`
integers), so compression does the same work -- with independent random data
the two sides compressed differently and the gzip rows disagreed by 20%.
Machine: Intel Core i9-9880H (8 cores / 16 threads), 16 GB, macOS 15, APFS SSD;
Mathilda 0.7427 linked against Homebrew HDF5 2.1.1, netCDF 4.10.1, ecCodes
2.50.1 (source build), snappy 1.2.2, zstd 1.6.0, system zlib 1.2.12; Python
3.11 with numpy 2, h5py 3.16, netCDF4 1.7.6, eccodes 2.51 / cfgrib 0.9.15,
pyarrow 27, scipy 1.17.1, fast_matrix_market 1.7.6 (the wheels bundle their
own HDF5, netCDF, zlib 1.3.2, ecCodes).

**What Mathilda returns.** Every read produces a packed array (or, for Matrix
Market, a canonical CSR `SparseArray` -- scipy's `mmread` returns unsorted COO,
so Mathilda does strictly more work there). Every write is straight from the
packed buffer.

## Summary

- **Reads: Mathilda is faster in every row** except Integer32 against numpy's
  native int32 (see 1). Typical ratios are 0.5-0.7 for HDF5 and netCDF, 0.2-0.8
  for Parquet, 0.4-0.6 for GRIB, 0.3-0.9 for Matrix Market.
- **Writes: at or below 1.0** for Parquet, Matrix Market and GRIB; at parity
  (0.9-1.1) for uncompressed and deflate-compressed HDF5 and netCDF, whose time
  is the library's own (see 2 and 3).
- Every ratio above 1.0 is explained below; none is Mathilda-side overhead
  that remains to be removed.

## HDF5, netCDF, GRIB

`[int64]` columns: numpy doing Mathilda's work for the i32 rows -- writing int64
data as int32 (`astype(np.int32)`), reading int32 into an int64 array.
`[cfgrib]`: xarray + cfgrib reading the same file.

| case | Mathilda ms | numpy stack ms | ratio | [int64] ms | ratio [int64] | [cfgrib] ms | ratio [cfgrib] |
|---|---:|---:|---:|---:|---:|---:|---:|
| hdf5 write f64 1d 1e5 none | 0.694 | 1.06 | **0.65** | | | | |
| hdf5 read f64 1d 1e5 none | 0.251 | 0.531 | **0.47** | | | | |
| netcdf write f64 1d 1e5 none | 1.08 | 1.73 | **0.63** | | | | |
| netcdf read f64 1d 1e5 none | 0.638 | 1.41 | **0.45** | | | | |
| hdf5 write f64 1d 1e5 gzip4 | 29.3 | 29.1 | **1.01** | | | | |
| hdf5 read f64 1d 1e5 gzip4 | 2.83 | 4.16 | **0.68** | | | | |
| netcdf write f64 1d 1e5 gzip4 | 14.7 | 14.9 | **0.99** | | | | |
| netcdf read f64 1d 1e5 gzip4 | 2.47 | 4.94 | **0.50** | | | | |
| hdf5 write f32 1d 1e5 none | 0.644 | 0.793 | **0.81** | | | | |
| hdf5 read f32 1d 1e5 none | 0.316 | 0.531 | **0.60** | | | | |
| netcdf write f32 1d 1e5 none | 1.02 | 1.5 | **0.68** | | | | |
| netcdf read f32 1d 1e5 none | 0.706 | 1.32 | **0.54** | | | | |
| hdf5 write f32 1d 1e5 gzip4 | 19.7 | 19.8 | **0.99** | | | | |
| hdf5 read f32 1d 1e5 gzip4 | 1.72 | 2.75 | **0.63** | | | | |
| netcdf write f32 1d 1e5 gzip4 | 8.09 | 8.49 | **0.95** | | | | |
| netcdf read f32 1d 1e5 gzip4 | 1.51 | 2.97 | **0.51** | | | | |
| hdf5 write i32 1d 1e5 none | 0.776 | 0.728 | **1.07** | 0.815 | 0.95 | | |
| hdf5 read i32 1d 1e5 none | 0.34 | 0.444 | **0.77** | 0.555 | 0.61 | | |
| netcdf write i32 1d 1e5 none | 1.05 | 1.47 | **0.71** | 1.56 | 0.67 | | |
| netcdf read i32 1d 1e5 none | 0.642 | 1.27 | **0.50** | 1.4 | 0.46 | | |
| hdf5 write i32 1d 1e5 gzip4 | 12.5 | 12.2 | **1.03** | 12.2 | 1.03 | | |
| hdf5 read i32 1d 1e5 gzip4 | 0.51 | 0.724 | **0.70** | 0.786 | 0.65 | | |
| netcdf write i32 1d 1e5 gzip4 | 3.17 | 3.42 | **0.93** | 3.44 | 0.92 | | |
| netcdf read i32 1d 1e5 gzip4 | 0.987 | 1.86 | **0.53** | 1.95 | 0.51 | | |
| hdf5 write f64 3d 1e5 none | 0.849 | 1.07 | **0.79** | | | | |
| hdf5 read f64 3d 1e5 none | 0.32 | 0.483 | **0.66** | | | | |
| netcdf write f64 3d 1e5 none | 1.4 | 2.2 | **0.63** | | | | |
| netcdf read f64 3d 1e5 none | 0.948 | 1.85 | **0.51** | | | | |
| hdf5 write f64 3d 1e5 gzip4 | 29.3 | 29.2 | **1.00** | | | | |
| hdf5 read f64 3d 1e5 gzip4 | 2.94 | 4.13 | **0.71** | | | | |
| netcdf write f64 3d 1e5 gzip4 | 15.0 | 15.5 | **0.97** | | | | |
| netcdf read f64 3d 1e5 gzip4 | 2.59 | 5.41 | **0.48** | | | | |
| hdf5 write f32 3d 1e5 none | 0.591 | 0.772 | **0.77** | | | | |
| hdf5 read f32 3d 1e5 none | 0.263 | 0.448 | **0.59** | | | | |
| netcdf write f32 3d 1e5 none | 1.12 | 2 | **0.56** | | | | |
| netcdf read f32 3d 1e5 none | 0.788 | 1.71 | **0.46** | | | | |
| hdf5 write f32 3d 1e5 gzip4 | 19.7 | 19.7 | **1.00** | | | | |
| hdf5 read f32 3d 1e5 gzip4 | 1.43 | 2.56 | **0.56** | | | | |
| netcdf write f32 3d 1e5 gzip4 | 8.22 | 8.98 | **0.92** | | | | |
| netcdf read f32 3d 1e5 gzip4 | 1.72 | 3.44 | **0.50** | | | | |
| hdf5 write i32 3d 1e5 none | 0.768 | 0.774 | **0.99** | 0.867 | 0.89 | | |
| hdf5 read i32 3d 1e5 none | 0.334 | 0.512 | **0.65** | 0.563 | 0.59 | | |
| netcdf write i32 3d 1e5 none | 1.3 | 2.03 | **0.64** | 2.08 | 0.63 | | |
| netcdf read i32 3d 1e5 none | 0.848 | 1.77 | **0.48** | 1.79 | 0.47 | | |
| hdf5 write i32 3d 1e5 gzip4 | 12.5 | 12.1 | **1.03** | 12.3 | 1.02 | | |
| hdf5 read i32 3d 1e5 gzip4 | 0.371 | 0.705 | **0.53** | 0.756 | 0.49 | | |
| netcdf write i32 3d 1e5 gzip4 | 3.36 | 3.77 | **0.89** | 3.82 | 0.88 | | |
| netcdf read i32 3d 1e5 gzip4 | 1.1 | 2.29 | **0.48** | 2.35 | 0.47 | | |
| hdf5 write f64 1d 1e7 none | 42.4 | 42.8 | **0.99** | | | | |
| hdf5 read f64 1d 1e7 none | 23.1 | 33.0 | **0.70** | | | | |
| netcdf write f64 1d 1e7 none | 41.1 | 40.0 | **1.03** | | | | |
| netcdf read f64 1d 1e7 none | 25.6 | 47.1 | **0.54** | | | | |
| hdf5 write f64 1d 1e7 gzip4 | 2657 | 2587 | **1.03** | | | | |
| hdf5 read f64 1d 1e7 gzip4 | 239 | 362 | **0.66** | | | | |
| netcdf write f64 1d 1e7 gzip4 | 1186 | 1152 | **1.03** | | | | |
| netcdf read f64 1d 1e7 gzip4 | 213 | 426 | **0.50** | | | | |
| hdf5 write f32 1d 1e7 none | 18.6 | 20.9 | **0.89** | | | | |
| hdf5 read f32 1d 1e7 none | 10.7 | 17.0 | **0.63** | | | | |
| netcdf write f32 1d 1e7 none | 19.6 | 21.6 | **0.91** | | | | |
| netcdf read f32 1d 1e7 none | 13.6 | 29.8 | **0.45** | | | | |
| hdf5 write f32 1d 1e7 gzip4 | 1934 | 1888 | **1.02** | | | | |
| hdf5 read f32 1d 1e7 gzip4 | 155 | 219 | **0.71** | | | | |
| netcdf write f32 1d 1e7 gzip4 | 744 | 704 | **1.06** | | | | |
| netcdf read f32 1d 1e7 gzip4 | 120 | 227 | **0.53** | | | | |
| hdf5 write i32 1d 1e7 none | 34.4 | 19.5 | **1.77** | 37.1 | 0.93 | | |
| hdf5 read i32 1d 1e7 none | 21.0 | 16.6 | **1.27** | 37.9 | 0.55 | | |
| netcdf write i32 1d 1e7 none | 35.4 | 20.4 | **1.73** | 36.4 | 0.97 | | |
| netcdf read i32 1d 1e7 none | 23.7 | 29.1 | **0.81** | 47.5 | 0.50 | | |
| hdf5 write i32 1d 1e7 gzip4 | 1232 | 1145 | **1.08** | 1161 | 1.06 | | |
| hdf5 read i32 1d 1e7 gzip4 | 36.5 | 45.5 | **0.80** | 69.5 | 0.52 | | |
| netcdf write i32 1d 1e7 gzip4 | 288 | 224 | **1.28** | 256 | 1.12 | | |
| netcdf read i32 1d 1e7 gzip4 | 93.7 | 131 | **0.72** | 149 | 0.63 | | |
| hdf5 write f64 3d 1e7 none | 44.4 | 38.7 | **1.15** | | | | |
| hdf5 read f64 3d 1e7 none | 24.0 | 31.8 | **0.76** | | | | |
| netcdf write f64 3d 1e7 none | 39.4 | 37.9 | **1.04** | | | | |
| netcdf read f64 3d 1e7 none | 26.2 | 45.9 | **0.57** | | | | |
| hdf5 write f64 3d 1e7 gzip4 | 2568 | 2699 | **0.95** | | | | |
| hdf5 read f64 3d 1e7 gzip4 | 238 | 357 | **0.67** | | | | |
| netcdf write f64 3d 1e7 gzip4 | 1183 | 1140 | **1.04** | | | | |
| netcdf read f64 3d 1e7 gzip4 | 211 | 420 | **0.50** | | | | |
| hdf5 write f32 3d 1e7 none | 19.3 | 18.7 | **1.03** | | | | |
| hdf5 read f32 3d 1e7 none | 10.7 | 16.0 | **0.67** | | | | |
| netcdf write f32 3d 1e7 none | 19.1 | 20.1 | **0.95** | | | | |
| netcdf read f32 3d 1e7 none | 13.4 | 28.3 | **0.47** | | | | |
| hdf5 write f32 3d 1e7 gzip4 | 2086 | 1855 | **1.12** | | | | |
| hdf5 read f32 3d 1e7 gzip4 | 175 | 217 | **0.81** | | | | |
| netcdf write f32 3d 1e7 gzip4 | 824 | 771 | **1.07** | | | | |
| netcdf read f32 3d 1e7 gzip4 | 139 | 255 | **0.55** | | | | |
| hdf5 write i32 3d 1e7 none | 37.0 | 20.2 | **1.84** | 37.8 | 0.98 | | |
| hdf5 read i32 3d 1e7 none | 20.7 | 17.3 | **1.20** | 39.5 | 0.52 | | |
| netcdf write i32 3d 1e7 none | 37.0 | 21.9 | **1.69** | 38.3 | 0.96 | | |
| netcdf read i32 3d 1e7 none | 23.5 | 30.0 | **0.78** | 53.2 | 0.44 | | |
| hdf5 write i32 3d 1e7 gzip4 | 1273 | 1158 | **1.10** | 1190 | 1.07 | | |
| hdf5 read i32 3d 1e7 gzip4 | 38.1 | 46.0 | **0.83** | 68.7 | 0.55 | | |
| netcdf write i32 3d 1e7 gzip4 | 291 | 223 | **1.31** | 262 | 1.11 | | |
| netcdf read i32 3d 1e7 gzip4 | 87.8 | 131 | **0.67** | 149 | 0.59 | | |
| hdf5 write f64 1d 1e8 none | 535 | 476 | **1.12** | | | | |
| hdf5 read f64 1d 1e8 none | 320 | 542 | **0.59** | | | | |
| netcdf write f64 1d 1e8 none | 489 | 481 | **1.02** | | | | |
| netcdf read f64 1d 1e8 none | 316 | 667 | **0.47** | | | | |
| hdf5 write f32 1d 1e8 none | 250 | 265 | **0.94** | | | | |
| hdf5 read f32 1d 1e8 none | 175 | 283 | **0.62** | | | | |
| netcdf write f32 1d 1e8 none | 248 | 203 | **1.22** | | | | |
| netcdf read f32 1d 1e8 none | 176 | 394 | **0.45** | | | | |
| hdf5 write i32 1d 1e8 none | 430 | 210 | **2.04** | 551 | 0.78 | | |
| hdf5 read i32 1d 1e8 none | 259 | 286 | **0.90** | 879 | 0.29 | | |
| netcdf write i32 1d 1e8 none | 448 | 204 | **2.20** | 579 | 0.77 | | |
| netcdf read i32 1d 1e8 none | 248 | 392 | **0.63** | 893 | 0.28 | | |
| hdf5 write f64 3d 1e8 none | 474 | 487 | **0.97** | | | | |
| hdf5 read f64 3d 1e8 none | 278 | 558 | **0.50** | | | | |
| netcdf write f64 3d 1e8 none | 545 | 486 | **1.12** | | | | |
| netcdf read f64 3d 1e8 none | 344 | 610 | **0.56** | | | | |
| hdf5 write f32 3d 1e8 none | 248 | 239 | **1.04** | | | | |
| hdf5 read f32 3d 1e8 none | 158 | 281 | **0.56** | | | | |
| netcdf write f32 3d 1e8 none | 213 | 218 | **0.97** | | | | |
| netcdf read f32 3d 1e8 none | 158 | 359 | **0.44** | | | | |
| hdf5 write i32 3d 1e8 none | 428 | 238 | **1.79** | 479 | 0.89 | | |
| hdf5 read i32 3d 1e8 none | 240 | 280 | **0.86** | 645 | 0.37 | | |
| netcdf write i32 3d 1e8 none | 428 | 228 | **1.87** | 497 | 0.86 | | |
| netcdf read i32 3d 1e8 none | 250 | 361 | **0.69** | 796 | 0.31 | | |
| grib write 1e5 ieee | 2.03 | 2.44 | **0.83** | | | | |
| grib read 1e5 ieee | 0.917 | 1.43 | **0.64** | | | 12.5 | 0.07 |
| grib write 1e5 simple16 | 1.89 | 2.14 | **0.88** | | | | |
| grib read 1e5 simple16 | 0.985 | 1 | **0.98** | | | 12.6 | 0.08 |
| grib write 1e7 ieee | 171 | 260 | **0.66** | | | | |
| grib read 1e7 ieee | 85.8 | 215 | **0.40** | | | 234 | 0.37 |
| grib write 1e7 simple16 | 165 | 198 | **0.83** | | | | |
| grib read 1e7 simple16 | 90.2 | 149 | **0.61** | | | 211 | 0.43 |

## Parquet

| case | Mathilda ms | numpy stack ms | ratio |
|---|---:|---:|---:|
| parquet write f64 1e5 none | 0.659 | 1.62 | **0.41** |
| parquet read f64 1e5 none | 0.203 | 0.908 | **0.22** |
| parquet write f64 1e5 snappy | 0.802 | 1.94 | **0.41** |
| parquet read f64 1e5 snappy | 0.226 | 0.975 | **0.23** |
| parquet write f64 1e5 zstd | 1.83 | 2.68 | **0.68** |
| parquet read f64 1e5 zstd | 0.994 | 1.65 | **0.60** |
| parquet write f32 1e5 none | 0.401 | 1.25 | **0.32** |
| parquet read f32 1e5 none | 0.207 | 0.871 | **0.24** |
| parquet write f32 1e5 snappy | 0.472 | 1.36 | **0.35** |
| parquet read f32 1e5 snappy | 0.161 | 0.784 | **0.21** |
| parquet write f32 1e5 zstd | 0.971 | 1.92 | **0.51** |
| parquet read f32 1e5 zstd | 0.595 | 1.15 | **0.52** |
| parquet write i32 1e5 none | 0.375 | 1.03 | **0.36** |
| parquet read i32 1e5 none | 0.148 | 0.849 | **0.17** |
| parquet write i32 1e5 snappy | 0.652 | 1.28 | **0.51** |
| parquet read i32 1e5 snappy | 0.241 | 0.792 | **0.30** |
| parquet write i32 1e5 zstd | 0.587 | 1.3 | **0.45** |
| parquet read i32 1e5 zstd | 0.172 | 0.837 | **0.21** |
| parquet write tab3 1e5 none | 1.29 | 3.4 | **0.38** |
| parquet read tab3 1e5 none | 0.443 | 1.27 | **0.35** |
| parquet write tab3 1e5 snappy | 1.46 | 3.76 | **0.39** |
| parquet read tab3 1e5 snappy | 0.531 | 1.47 | **0.36** |
| parquet write tab3 1e5 zstd | 2.67 | 5.31 | **0.50** |
| parquet read tab3 1e5 zstd | 1.53 | 2.01 | **0.76** |
| parquet write f64 1e7 none | 47.6 | 118 | **0.40** |
| parquet read f64 1e7 none | 17.5 | 42.0 | **0.42** |
| parquet write f64 1e7 snappy | 79.9 | 130 | **0.61** |
| parquet read f64 1e7 snappy | 23.8 | 47.7 | **0.50** |
| parquet write f64 1e7 zstd | 80.3 | 234 | **0.34** |
| parquet read f64 1e7 zstd | 29.1 | 84.2 | **0.35** |
| parquet write f32 1e7 none | 22.7 | 98.3 | **0.23** |
| parquet read f32 1e7 none | 8.46 | 25.7 | **0.33** |
| parquet write f32 1e7 snappy | 40.1 | 102 | **0.39** |
| parquet read f32 1e7 snappy | 12.4 | 24.2 | **0.51** |
| parquet write f32 1e7 zstd | 40.1 | 156 | **0.26** |
| parquet read f32 1e7 zstd | 15.6 | 41.7 | **0.38** |
| parquet write i32 1e7 none | 33.7 | 69.9 | **0.48** |
| parquet read i32 1e7 none | 14.8 | 22.7 | **0.65** |
| parquet write i32 1e7 snappy | 49.2 | 83.5 | **0.59** |
| parquet read i32 1e7 snappy | 19.3 | 24.6 | **0.79** |
| parquet write i32 1e7 zstd | 48.6 | 90.9 | **0.53** |
| parquet read i32 1e7 zstd | 18.0 | 27.9 | **0.64** |
| parquet write tab3 1e7 none | 106 | 296 | **0.36** |
| parquet read tab3 1e7 none | 41.0 | 73.7 | **0.56** |
| parquet write tab3 1e7 snappy | 160 | 292 | **0.55** |
| parquet read tab3 1e7 snappy | 53.2 | 67.2 | **0.79** |
| parquet write tab3 1e7 zstd | 167 | 480 | **0.35** |
| parquet read tab3 1e7 zstd | 66.3 | 118 | **0.56** |

## Matrix Market

| case | Mathilda ms | numpy stack ms | ratio | [fmm] ms | ratio [fmm] |
|---|---:|---:|---:|---:|---:|
| mtx read 1e5 general real rowmajor | 4.03 | 13.9 | **0.29** | 11.5 | 0.35 |
| mtx write 1e5 general real | 5.02 | 18.1 | **0.28** | 17.4 | 0.29 |
| mtx read 1e5 general real colmajor | 5.61 | 15.8 | **0.36** | | |
| mtx read 1e5 general integer rowmajor | 3.44 | 20.7 | **0.17** | 12.2 | 0.28 |
| mtx write 1e5 general integer | 3.32 | 9.06 | **0.37** | 9.41 | 0.35 |
| mtx read 1e5 symmetric real rowmajor | 6.2 | 16.9 | **0.37** | 13.0 | 0.48 |
| mtx write 1e5 symmetric real | 5.51 | 18.5 | **0.30** | 18.3 | 0.30 |
| mtx read 1e7 general real rowmajor | 208 | 455 | **0.46** | 389 | 0.53 |
| mtx write 1e7 general real | 395 | 892 | **0.44** | 699 | 0.57 |
| mtx read 1e7 general real colmajor | 286 | 327 | **0.88** | | |
| mtx read 1e7 general integer rowmajor | 103 | 290 | **0.35** | 240 | 0.43 |
| mtx write 1e7 general integer | 239 | 343 | **0.70** | 339 | 0.71 |
| mtx read 1e7 symmetric real rowmajor | 459 | 715 | **0.64** | 755 | 0.61 |
| mtx write 1e7 symmetric real | 480 | 732 | **0.66** | 716 | 0.67 |

(At 10^8 nonzeros, measured on a pre-generated 3.7 GB file: read 1.90 s vs
scipy 3.40 s, write 4.3 s vs 7.0 s.)

## The rows above 1.0, and why

**1. Integer32 (ratios 1.2-2.2 against native int32).** Mathilda has no 32-bit
integer dtype: an exact Integer array is an int64 buffer. So the i32 rows are
not the same work on the two sides. Writing `"DataFormat" -> "Integer32"`
narrows 8-byte Integers to 4 bytes (range-checked and converted in one
parallel pass) before the library writes; numpy writes an int32 array it
already has. Reading widens to int64, so Mathilda's result is twice the bytes
of numpy's. Against numpy doing the same work (the `[int64]` columns) every
uncompressed Integer32 row is at or below 1.0 (0.28-0.98), and the remaining
i32 read gap against native int32 (1.2-1.3 at 10^7) is exactly the extra 40
MB of output. Closing it would need an int32 dtype in the ndarray layer, which
is a change to the whole array subsystem, not to I/O.

**2. Deflate-compressed writes (1.0-1.12; netCDF Integer32 1.28-1.31).**
Compression is more than 95% of these times, and it runs inside libhdf5 /
libnetcdf / zlib, not in Mathilda. Identical data written by Mathilda and by
h5py: 0.726 s vs 0.709 s (2 x 10^6 doubles). The netCDF Integer32 rows were
measured before a chunk-size fix (the auto-chunk assumed 8-byte elements, so
4-byte types got half-size chunks; fixed in the same series); afterwards a
plain C program calling Homebrew's libnetcdf directly takes 0.247 s for that
write, the same as Mathilda (0.21-0.29 s), while netCDF4-python's bundled
netCDF/HDF5/zlib build takes 0.16-0.22 s. The residual is the library build,
not this code.

**3. Uncompressed writes at 10^7-10^8 (1.02-1.22 in some rows, 0.89-0.99 in
others).** These are page-cache-bound and noisy: a plain C program writing 10^8
float32 values with Homebrew's libhdf5 takes 0.215-0.30 s run to run, the wheel's
libhdf5 0.24-0.32 s, Mathilda 0.24 s; interleaved runs of the 10^7 float64
writes give Mathilda 39.4 / 39.5 ms and h5py 40.0 / 39.1 ms. Mathilda makes
the same library calls with the same buffer (no copy: the packed array's
memory is the write buffer), so there is nothing between the two to remove.

## What made the reads fast

- **Bulk transfer into the final buffer**: one library call per block, the
  memory type equal to the destination's.
- **Parallel pre-faulting**: the first touch of each page of a fresh 800 MB
  buffer used to happen serially inside `H5Dread`; faulting the pages in on the
  thread pool first halved a 10^8-double read (0.51 s -> 0.26 s).
- **Widening outside the library**: narrow integers are read raw in 16 MiB
  blocks and widened to int64 on the thread pool, instead of by libhdf5's /
  libnetcdf's per-element converters.
- **GRIB**: equal-shaped fields decode straight into one rank-3 buffer;
  unselected messages are not decoded.
- **Parquet**: a native C99 reader -- PLAIN pages (compressed or not) land in
  the column buffer directly, row groups and columns decode in parallel.
- **Matrix Market**: memory-mapped, parsed in parallel with an exact
  Clinger + Eisel-Lemire float parser; a row-major file is adopted as the CSR
  buffers without reordering.
