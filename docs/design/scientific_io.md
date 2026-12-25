# Scientific array I/O: HDF5, netCDF-4, GRIB, Parquet, Matrix Market

`Import` and `Export` read and write the five array formats scientific code
exchanges data in. This document records the decisions and the reasons for
them. The user-facing reference is
[`../spec/builtins/file-io.md`](../spec/builtins/file-io.md); the code is
`src/sciio/`.

| format | extensions | format names | backend | build switch |
|---|---|---|---|---|
| HDF5 | `.h5 .hdf5 .he5` | `"HDF5"` | libhdf5 C API | `USE_HDF5` (autodetected) |
| netCDF-4 / classic | `.nc .nc4 .cdf` | `"NetCDF"` | libnetcdf C API | `USE_NETCDF` (autodetected) |
| GRIB editions 1 and 2 | `.grib .grb .grib2 .grb2` | `"GRIB"` | ecCodes C API | `USE_ECCODES` (autodetected) |
| Parquet | `.parquet` | `"Parquet"` | native C99 reader/writer | always; codecs `USE_SNAPPY`, `USE_ZSTD`, `USE_ZLIB` |
| Matrix Market | `.mtx .mm` | `"MTX"`, `"MatrixMarket"` | native C99 | always |

---

## 1. What the formats have in common, and the one rule that follows

All five store **typed, rectangular, machine-number arrays**. Mathilda has a
representation for exactly that: the packed list (an `EXPR_NDARRAY` presenting
as `List`) and the visible `NDArray`. So the governing rule is:

> **A numeric array goes between the file and an ndarray buffer in bulk, and
> never through one boxed `Expr` per element.**

Import allocates the destination buffer at the final dtype, hands it to the
library (or the native decoder) once, and wraps it in a node. Export borrows
the buffer of a packed list or `NDArray` and hands it to the library as is. A
plain `List` is packed first (one probe pass, `pack_force`), so it pays one
copy and then takes the same path. The boxed path does not exist; if data
cannot be packed it is either a list of strings (handled as strings) or it is
refused with a message.

This is also what makes the speed bar attainable: numpy's stacks (h5py,
netCDF4-python, pyarrow, eccodes) read into a numpy buffer the same way, and
anything slower than "library call into the final buffer" loses to them by a
constant factor that no tuning recovers.

## 2. Libraries

### HDF5 and netCDF-4

The C APIs of libhdf5 and libnetcdf. They are the reference implementations,
are present on every scientific system, and are what h5py and netCDF4-python
wrap. netCDF-4 files *are* HDF5 files, but going through libnetcdf rather than
reading them as HDF5 is the right choice: it gives dimension names, shared
dimensions, coordinate variables and the attribute conventions
(`_FillValue`, `missing_value`, `scale_factor`/`add_offset`) on their own terms,
and it also reads classic and 64-bit-offset files, which are not HDF5.

### GRIB

ecCodes. GRIB2 packing alone (simple, complex, second-order, JPEG2000, CCSDS,
IEEE) plus the WMO table machinery is far past what is reasonable to
reimplement, and ecCodes is what cfgrib and the eccodes Python package use.
Mathilda calls it once per message (`codes_get_double_array` into the final
buffer) and reads metadata by key.

### Parquet: native C99 (option a), not arrow-glib (option b)

Parquet's C++ reference implementation is unusable here (Mathilda has no C++
translation unit and is strict C99). The two options were:

- **(a)** a native C99 reader/writer: the Thrift compact-protocol footer, the
  page headers, the PLAIN / RLE-bit-packed-hybrid / dictionary encodings, and
  the codecs through the C APIs of snappy, zstd and zlib;
- **(b)** `apache-arrow-glib`, Arrow's GObject binding.

(a) is chosen. Reasons:

1. **The common case is small.** Scientific Parquet is flat numeric columns,
   which need the footer, PLAIN and dictionary pages, definition levels for
   nulls, and three codecs. That is a few thousand lines of C99 with no
   dependency at all for the format itself.
2. **(b) costs more than it gives.** arrow-glib pulls GLib, GObject and the
   whole Arrow C++ runtime (~100 MB) into a C99 kernel, adds a second object
   system, and copies once more (Arrow buffer to ndarray buffer) on every read.
   It is also not packaged on MSYS2, which would make Parquet the one format
   unavailable on Windows.
3. **Speed is not given up.** The decode of a PLAIN page is a `memcpy`; the
   costs are I/O, decompression (the same snappy/zstd libraries pyarrow links)
   and page faults on the destination, all of which a native reader controls
   directly. Row groups and columns decode in parallel on the ndarray thread
   pool.
4. **Correctness is bounded explicitly.** What is not implemented is
   *declined* with `Import::pqunsup` naming the feature (nested or repeated
   schemas, INT96, `FIXED_LEN_BYTE_ARRAY`, DECIMAL, external or encrypted
   column data) or `Import::pqcodec` (LZ4, LZO, Brotli). It is never read
   wrongly. The supported set -- PLAIN, dictionary, RLE, BYTE_STREAM_SPLIT and
   the three DELTA encodings, pages V1 and V2 -- covers every file pyarrow,
   pandas, polars and DuckDB write for flat numeric/string/boolean tables by
   default.

Codecs are optional and autodetected (`USE_SNAPPY`, `USE_ZSTD`, `USE_ZLIB`). A
file using an absent codec gives `Import::pqcodec` and `$Failed`; Export with a
`CompressionMethod` whose codec is absent gives `Export::pqcodec` and
`$Failed`. Uncompressed Parquet always works.

### Matrix Market

Native C99, always built: it is a text format, and the whole question is parse
and print speed (§7).

### Optional builds

Every library is optional and autodetected by the makefile (pkg-config, then a
compile-link probe), mirrored in `tests/CMakeLists.txt`, and switchable off
(`make USE_HDF5=0 USE_NETCDF=0 USE_ECCODES=0 USE_SNAPPY=0 USE_ZSTD=0
USE_ZLIB=0`). Without a library the format's code compiles to a stub and the
format stays *recognised*: `Import["f.h5"]` emits `Import::nolib` ("HDF5
support was not compiled into this kernel (libhdf5 not found at build time)")
and returns `$Failed`, so a missing library is never mistaken for a missing
file or an unknown format. All five files compile under `-std=c99` on glibc
and MinGW with every combination of switches.

## 3. Surface: elements

Formats are chosen by explicit name, else by extension. Element names follow
the established conventions for each format; where a format has no
established convention (Parquet) the names follow the tabular formats
(`"Data"`, `"ColumnLabels"`, `"Dimensions"`).

`Import[f, "Elements"]` lists a format's elements. Element names are
case-sensitive, as everywhere else; an unknown element gives
`Import::noelem` and `$Failed`.

### 3.1 HDF5

Dataset names are full paths: `"/x"`, `"/grp/y"`. A name without a leading
slash is accepted and means the same path.

| element | value |
|---|---|
| default, `"Datasets"` | list of dataset paths, in depth-first group order |
| `{"Datasets", name}` | the dataset's contents |
| `{"Datasets", {n1, n2, ...}}` | list of contents |
| `{"Datasets", name, s1, s2, ...}` | a hyperslab: `si` is a part spec for axis i (§3.6) |
| `"Data"` | `<|path -> contents, ...|>` for every dataset |
| `{"Data", k}` / `{"Data", name}` | the k-th dataset / the named one |
| `"Attributes"` | `<|path -> <|attr -> value|>|>` for the root, every group and every dataset |
| `{"Attributes", name}` | the attributes of one object |
| `"Groups"` | list of group paths, including `"/"` |
| `"Dimensions"` | `<|path -> dims|>` |
| `"DataFormat"` | `<|path -> type name|>` (§4.1) |
| `"DataEncoding"` | `<|path -> "None" | "GZIP" | {"Shuffle", "GZIP"} | ...|>` |
| `"ChunkDimensions"` | `<|path -> chunk dims | None|>` |
| `"Summary"` | `<|"Format" -> "HDF5", "DatasetCount" -> n, "GroupCount" -> g, "FileSize" -> bytes|>` |

Export:

- `Export[f, array]` writes the dataset `"/Dataset1"`.
- `Export[f, {"/a" -> a, "/b" -> b}, "Datasets"]`, or an `Association`, writes
  named datasets; intermediate groups are created.
- `Export[f, {"Datasets" -> {...}, "Attributes" -> {path -> {key -> value}},
  "DataFormat" -> {path -> type}, "DataEncoding" -> {path -> enc}}, "Rules"]`
  is the full form.
- Options: `"DataFormat" -> type` (all datasets), `CompressionLevel -> 0..9`
  (deflate; `0` = none, the default), `"DataEncoding" -> enc`,
  `"ChunkDimensions" -> dims | Automatic`, `OverwriteTarget -> "Append"` (add
  datasets to an existing file; an existing dataset of the same name is
  replaced).

### 3.2 netCDF

Variables are datasets, named by path (`"/temp"`, `"/grp/v"`).

| element | value |
|---|---|
| default, `"Datasets"` | list of variable paths |
| `{"Datasets", name, s1, ...}` | contents / hyperslab |
| `"Data"` | `<|path -> contents|>` |
| `"Attributes"` | `<|"/" -> global, path -> <|...|>|>` |
| `"Dimensions"` | `<|path -> dims|>` |
| `"DimensionNames"` | `<|path -> {dimname, ...}|>` |
| `"NamedDimensions"` | `<|dimname -> length|>` (`"/g/d"` for a group's) |
| `"DataFormat"` | `<|path -> type name|>` |
| `"Groups"` | group paths |
| `"Version"` | `"netCDF-4"`, `"netCDF-4 classic model"`, `"classic"`, `"64-bit offset"`, `"CDF5"` |
| `"Metadata"` | `<|path -> <|"Dimensions", "DimensionNames", "DataFormat", "Attributes", "FillValue"|>|>` |
| `"Summary"` | counts and the version |

Export takes the HDF5 forms plus `"DimensionNames" -> {path -> {names}}` in
the `"Rules"` form (or as an option), which is how variables share a
dimension. Unnamed axes get `"<var>_dim<k>"` names. A string variable is
written as an `NC_STRING` variable (netCDF-4 only).

Packed variables (`scale_factor`, `add_offset`) are **not** unpacked by
default: the stored integers come back, as stored, with their attributes. The
option `"ScaleOffset" -> True` applies `v * scale_factor + add_offset` and gives
a machine-real array; this is an explicit request because it changes the
dtype and the values.

### 3.3 GRIB

A GRIB file is a sequence of self-contained messages, each one 2-D field on
one grid. That is the unit ecCodes exposes and the unit exposed here.

| element | value |
|---|---|
| default, `"Datasets"` | list of the messages' parameter names (`"name"` key, e.g. `"2 metre temperature"`) |
| `"Data"` | list of fields, one per message: a packed `Nj x Ni` array for a regular grid, a packed vector for any other grid |
| `{"Data", k}` | the k-th message's field (k may be a list or a `Span`) |
| `"GeoPosition"`, `{"GeoPosition", k}` | `{latitudes, longitudes}`, each packed in the field's shape |
| `"Dimensions"` | list of field shapes |
| `"DataFormat"` | list of `"Real64"` (ecCodes decodes to double) |
| `"Metadata"`, `{"Metadata", k}` | `<|key -> value|>` per message: `shortName`, `name`, `units`, `paramId`, `typeOfLevel`, `level`, `dataDate`, `dataTime`, `stepRange`, `validityDate`, `validityTime`, `gridType`, `Ni`, `Nj`, the corner coordinates, `edition`, `centre`, `packingType`, `bitsPerValue`, `missingValue`, `numberOfMissing` |
| `{"Metadata", k, key}` | one key, read by name (any ecCodes key) |
| `"MessageCount"` | number of messages |
| `"Summary"` | `<|"Format" -> "GRIB", "MessageCount" -> n, "Editions" -> {...}, "Parameters" -> {...}|>` |

Export writes regular latitude/longitude fields. `Export[f, field]` writes one
message, `Export[f, {f1, f2, ...}]` several; options:

- `"Metadata" -> <|key -> value|>` (or a list of them, one per message) sets
  any ecCodes key by name (`"shortName" -> "2t"`, `"level" -> 850`, ...).
- `"GeoPosition" -> {{lat1, lon1}, {lat2, lon2}}`, the first and last grid
  points, default `{{90, 0}, {-90, 360 - 360/Ni}}`.
- `"Edition" -> 1 | 2` (default 2, or from the extension: `.grib2`/`.grb2`
  is 2, `.grib`/`.grb` is 2 unless set).
- `"PackingType"`: `"grid_ieee"` (default: lossless, 32-bit for a float32
  field and 64-bit otherwise in GRIB2, 32-bit in GRIB1) or `"grid_simple"`
  with `"BitsPerValue" -> n` (lossy, the GRIB norm, much smaller).

### 3.4 Parquet

| element | value |
|---|---|
| default | `<|column -> values, ...|>`, each column packed when numeric |
| `"Data"` | the table as a list of rows (packed when every column has one numeric type) |
| `{"Data", rows}` | a row subset; `rows` is a part spec (§3.6) |
| `"Columns"` / `{"Columns", c}` | list of columns / one column (name or index; a list of either) |
| `{"Columns", c, rows}` | a row subset of some columns |
| `"ColumnLabels"` | the column names |
| `"ColumnTypes"` | the type names (§4.1; `"String"`, `"Boolean"`, ...) |
| `"Dimensions"` | `{rows, columns}` |
| `"RowGroupCount"` | number of row groups |
| `"Metadata"` | the file's key-value metadata, `<|key -> value|>` |
| `"Schema"` | `<|column -> <|"PhysicalType", "LogicalType", "Repetition", "Encodings", "Compression"|>|>` |
| `"Summary"` | rows, columns, row groups, creator |

Only the row groups a row subset touches are read, and only the requested
columns' chunks.

Export: an `Association` of equal-length columns, or a list of rule
`name -> column`, writes those columns; a matrix writes columns `"C1"`,
`"C2"`, ...; a vector writes one column `"C1"`. Options:

- `CompressionMethod -> "None" | "Snappy" | "ZSTD" | "GZIP"` (default `"None"`),
  `CompressionLevel -> n` for ZSTD/GZIP;
- `"RowGroupSize" -> n` rows (default 1048576, the common default);
- `"DataFormat" -> type` or `{column -> type}`;
- `"Dictionary" -> True` dictionary-encodes string columns (default `True`
  for strings, falling back to PLAIN when the dictionary does not pay; never
  for numbers);
- `"Metadata" -> <|key -> "value"|>` the footer's key-value metadata.

### 3.5 Matrix Market

| element | value |
|---|---|
| default, `"Data"` | the matrix: a `SparseArray` for coordinate files, a packed matrix for array files |
| `"Comments"` | the comment lines, without the leading `%` |
| `"MatrixStructure"` | `"General"`, `"Symmetric"`, `"SkewSymmetric"`, `"Hermitian"` |
| `"DataFormat"` | `"Real"`, `"Integer"`, `"Complex"`, `"Pattern"` |
| `"Dimensions"` | `{rows, cols}` |
| `"NonzeroCount"` | entries stored in the file |
| `"Header"` | `<|"Object", "Format", "Field", "Symmetry"|>`, the banner as written |
| `"Summary"` | dims, nnz, field, symmetry |

Import choices:

- **Symmetric, skew-symmetric and Hermitian storage expands** to the full
  matrix by default (the stored triangle is mirrored, negated, or mirrored and
  conjugated). `"MatrixStructure" -> "Stored"` keeps just the stored triangle.
- **Pattern files give integer 1s** (`SparseArray` of `1`), the value a
  pattern denotes as a matrix.
- **Duplicate coordinates: the first entry wins.** This is the rule
  `SparseArray[{pos -> v, ...}]` itself applies (the first rule for a position
  wins), so `Import` of a file and `SparseArray` of the same entries in file
  order agree. Summing is what a finite-element assembler wants, so it is
  available: `"DuplicateEntries" -> "Sum"`.
- **Explicit zeros are dropped**: a `SparseArray`'s canonical form never
  stores its background, and `expr_eq`/`expr_hash` rely on that uniqueness.
  `"NonzeroCount"` reports what the file stored.
- **The background follows the field**: `0` for integer and pattern files,
  `0.` for real and complex files, so `Normal` of a real file is a packed
  machine matrix rather than a mixture of exact zeros and reals.
- **Array files** (dense, column-major) give a packed matrix; the format holds
  dense data and the rest of the system calls that a packed matrix.
- Malformed input -- a bad banner, a size line that does not parse, an index
  out of range, a value that does not parse, fewer entries than the size line
  promises, or more -- is `Import::mtxbad` naming the line, and `$Failed`.
  Never a partial or wrong matrix.

Export:

- A `SparseArray` (rank 1 is written as an `n x 1` column, rank 2 as is)
  writes `coordinate`; the field is `integer`, `real` or `complex` from the
  value kind (exact rationals and other exact numbers are written as reals).
  A background other than 0 is refused (`Export::mtxbg`): the format has
  no background.
- A dense matrix (List, packed, `NDArray`) writes `array` format;
  `"MatrixFormat" -> "Coordinate"` writes it as coordinate instead (zeros
  omitted).
- **Symmetry is detected**: `"MatrixStructure" -> Automatic` (the default)
  writes `symmetric` / `skew-symmetric` / `hermitian` storage when the matrix
  is square and has that symmetry (exactly, element for element), halving the
  file; `"General"` forces general storage; an explicit structure that does
  not hold is `Export::mtxsym` and `$Failed`.
- `"Comments" -> {"line", ...}` writes comment lines; `"DataFormat" ->
  "Pattern"` writes positions only; `"EntryOrder" -> "ColumnMajor"` writes
  entries sorted by column (the order of most published collections).
- Reals are written in the **shortest form that reads back to the same
  double** (§7), so a round trip is exact.

### 3.6 Hyperslabs and row subsets

A part spec selects along one axis, exactly as in `Part`: an integer `i`
(negative counts from the end; the axis is dropped), `All`, `i ;; j` or
`i ;; j ;; s` (a strided range; `s > 0`), or a list of integers. Trailing axes
not given are `All`. `{"Datasets", name, 2 ;; 10, All, 5}` reads that slab.

For HDF5 and netCDF, an index/range spec on every axis becomes **one** strided
hyperslab read (`H5Sselect_hyperslab` / `nc_get_vars`): only the selected
elements leave the disk. A list on an axis reads its bounding range and
gathers. For Parquet, a row spec reads only the row groups it touches and
slices them. For GRIB, `{"Data", k}` selects messages and skips the others
without decoding them.

### 3.7 Options common to all formats

- `"ArrayType" -> "Packed"` (default) | `"NDArray"` | `"List"`: how a numeric
  array is returned (§4.3).
- `"MissingValues" -> Automatic` (default) | `None` | `v`: §5.

## 4. Array semantics

### 4.1 Type names and the dtype map

File types are named as everywhere else for machine arrays (`"Integer8"`,
`"Integer16"`, `"Integer32"`, `"Integer64"`, `"UnsignedInteger8"` ...
`"UnsignedInteger64"`, `"Real32"`, `"Real64"`, `"ComplexReal32"`,
`"ComplexReal64"`, `"Boolean"`, `"String"`). In memory:

| file type | in memory | exact? |
|---|---|---|
| Integer8/16/32/64, UnsignedInteger8/16/32 | int64 buffer, exact Integers | yes (widening) |
| UnsignedInteger64 | int64 buffer if every value < 2^63; otherwise an ordinary List of exact Integers (BigInts where needed) | yes, always |
| Real32 | float32 buffer (elements read as Reals with the float's exact value) | yes |
| Real64 | float64 buffer | yes |
| Real16 (HDF5) | float32 buffer | yes (widening) |
| ComplexReal32 / ComplexReal64 | complex32 / complex64 buffer | yes |
| Boolean (HDF5 enum `FALSE/TRUE` of int8, Parquet BOOLEAN) | bool buffer (True/False) | yes |
| String (fixed or variable length, any charset) | List of Strings | yes |
| anything else (compound other than complex, opaque, reference, bitfield, an enum other than boolean, vlen sequences) | not read: `Import::h5type` / `Import::nctype` naming the type, `$Failed` | -- |

**No silent narrowing, ever.** The only conversions are exact widenings. The
in-memory int64 does not remember that the file held Integer16; the file type
is what `"DataFormat"` reports, and Export writes Integer64 unless told
otherwise (`"DataFormat" -> "Integer16"`).

Complex arrays use the h5py convention in HDF5: a compound of two fields named
`r` and `i` of one float type. A compound with fields `re`/`im` or `real`/`imag`
is read the same way; on export `r`/`i` is written. netCDF-4 complex follows the
same compound convention (nc-complex); Parquet has no complex type (a complex
column is refused on export).

**Export narrowing is checked.** `"DataFormat" -> "Integer16"` on data with a
value outside [-32768, 32767] is `Export::range` and `$Failed`, not a
wrapped value. `"Real32"` on float64 data rounds (that is what asking for
Real32 means) and is the one lossy conversion, which the user requested by
name. An integer type on real data is `Export::dtype`.

### 4.2 Shapes

- Rank 0 (an HDF5 scalar dataspace, a netCDF scalar variable) is a scalar.
- Rank 1-32 is a packed array of that shape.
- An empty array (some dimension 0) has no buffer form (an ndarray has every
  dimension >= 1), so it is the nested empty List: `{}` for `{0}`, `{{}, {}}`
  for `{2, 0}`, `{}` for `{0, 3}`. The true shape is still reported by
  `"Dimensions"`, and export of `{}` writes a `{0}` dataset.
- Storage order: everything is row-major (C order), which is what HDF5,
  netCDF and the ndarray use; GRIB fields are returned `Nj x Ni` (rows are
  latitudes); Matrix Market `array` files are column-major on disk and
  transposed on read and write.
- Endianness: the libraries convert to native order (the memory type is
  always the native type); the native readers (Parquet is little-endian by
  definition, Matrix Market is text) are endian-correct by construction.

### 4.3 Packed, NDArray or List

`"ArrayType" -> "Packed"` (default) gives a packed list: an ordinary `List` to
everything in the system, with the buffer underneath. `"NDArray"` gives the
same buffer presented as a visible `NDArray` (dtype kept: float32 stays
float32). `"List"` materialises (only useful for debugging). This is an
*option* and not an element, because it applies to every element that
returns arrays (`"Data"`, `{"Datasets", ...}`, `"GeoPosition"`,
`"Columns"`).

Packing below the automatic threshold: an imported array is packed at any
size (as `ToNDArray` packs), because "Import returns a packed array" is the
contract and a 3-element dataset is no exception. With packing switched off
(`MATHILDA_NO_PACK`), Import materialises, so the differential packing test
still compares like with like.

### 4.4 Export from buffers

A packed list or an `NDArray` is written from its buffer with no copy: the
buffer pointer is the library's write buffer. A plain `List` is packed with
`pack_force` (one pass) and then written the same way. The data must be
rectangular and of one machine type:

- ragged (`{{1, 2}, {3}}`) is `Export::ragged` and `$Failed`;
- symbolic or exact non-integer (`{x, 1/2}`) is `Export::nonnum` and
  `$Failed` (`N` it first);
- mixed Integer/Real data packs to Real (the contagion rule linear algebra
  uses, `pack_force_machine`), which is what writing it to a typed file means;
- a list of Strings is a string dataset; `True`/`False` a boolean one.

## 5. Missing values and non-finite numbers

**Non-finite numbers.** A packed buffer holds finite numbers only -- the whole
packed-array layer assumes it (`pack.c` refuses to pack an infinity), and a
machine `Real` holding NaN has no meaning elsewhere in the system. So an array
read from a file that holds NaN or an infinity comes back as an ordinary List,
with `Indeterminate` for NaN and `DirectedInfinity[1]` / `DirectedInfinity[-1]`
(`Infinity`, `-Infinity`) for the infinities; a complex element with a NaN part
is `Indeterminate`, with an infinite part `ComplexInfinity`. The check is one
vectorised, threaded pass over the buffer the read has just filled. On export
these symbols are written back as NaN / +-inf.

**Missing values.** One mapping, the same in every format, chosen by
`"MissingValues"`:

| value | result |
|---|---|
| `Automatic` (default) | missing elements are `Missing[]`; the array is then an ordinary List (a machine buffer has no slot for a non-number). With nothing missing it stays packed |
| `None` | the stored values, unmasked (netCDF fill values, the GRIB `missingValue` sentinel) -- always packed |
| a machine number of the array's own kind (`-9999.` for real data, `0` for integer data) | written into the buffer at missing elements, which keeps the array packed |
| any other expression `v` | `v` at missing elements, in an ordinary List |

`Missing[]` rather than NaN by default because it is exact and visible: NaN
compares unequal to itself, silently poisons `Total`, and would be read as
`Indeterminate` anyway. The packed form is one option away (`None`, or a
sentinel number) for code that wants speed.

What counts as missing:

- **HDF5**: nothing. HDF5's fill value is the value of unwritten storage, not
  a mask, and NaNs are values (see above). Data comes back as stored.
- **netCDF**: elements equal to the variable's `_FillValue` (or, when it has
  none and fill is on, the type's default fill, except for byte types), to
  `missing_value` (a scalar or a list), or outside
  `valid_min`/`valid_max`/`valid_range` -- the CF rules netCDF4-python masks by.
- **GRIB**: points the bitmap marks missing.
- **Parquet**: nulls (definition level below the maximum).
- **Matrix Market**: none (the format has no missing values).

On export, `Missing[...]` is written as a Parquet null, as the netCDF type's
default fill value (declared as `_FillValue`), as a GRIB bitmap point, and is
refused for HDF5 (`Export::nonnum`).

## 6. Performance

- **Bulk transfers into the final buffer.** One `H5Dread` / `nc_get_vara_*` /
  `codes_get_double_array` per array, with the memory type the target dtype.
- **Widening without the library's converter.** HDF5's and netCDF's generic
  type conversion runs at a fraction of memory bandwidth. When the file type
  is a narrower integer than int64, the data is read raw in chunk-sized
  blocks into a small scratch buffer and widened in a tight loop into the
  destination, block by block (cache-resident; the total is one pass).
- **Chunk-aligned reads.** A chunked dataset is read whole or by hyperslab;
  HDF5's chunk cache is sized to hold one row of chunks of the selection
  (`H5Pset_chunk_cache`), so no chunk is decompressed twice.
- **Export chunking.** Compressed datasets need chunks; the automatic chunk is
  about 1 MiB, row-major-contiguous (whole trailing axes first), which is
  what both compression ratio and sequential reads want.
- **Parquet** decodes PLAIN pages with `memcpy` straight into the column
  buffer, row groups and columns in parallel, and reads the file with one
  large `fread` per column chunk (no per-page syscalls).
- **No per-element allocation anywhere** except strings, which are one
  allocation each by the nature of a String.
- **Memory accounting.** The destination size is computed (overflow-checked)
  before anything is allocated, and checked with `mth_alloc_ok`, so a file
  declaring a 2^60-element dataset or an `nnz` of 10^15 is `General::nomem`
  at once and a `MemoryConstrained` budget is honoured.
- **Interruptible.** Long reads proceed in blocks; between blocks the reader
  polls the user interrupt, `TimeConstrained` and `MemoryConstrained` and
  stops cleanly (closing handles, freeing buffers). Library calls are
  bracketed by `tc_async_defer_push/pop`, so the `TimeConstrained` backstop
  never jumps out of the middle of libhdf5 or ecCodes, whose internal state
  would not survive it.

## 7. Matrix Market speed

Matrix Market is text, so the reader is a number parser and the writer a
number printer.

- **Read** the file in one block (one `fread` into a buffer, which the OS
  serves at disk speed) and parse it **in parallel**: the body is split at
  line boundaries into one chunk per thread; each thread counts its lines,
  a prefix sum gives each chunk its first entry index, and each thread
  parses its lines straight into the preallocated `(row, col, value)`
  arrays, sized from the header's `nnz` (validated against the byte count
  of the body first: an `nnz` larger than the file could hold is rejected
  before allocating).
- **Integers** are parsed by a hand loop. **Reals** by an exact parser: the
  Clinger fast path (mantissa < 2^53, |exponent| <= 22: one IEEE multiply or
  divide, exact) and the Eisel-Lemire algorithm (a 128-bit product with a
  power of five) for everything else, falling back to `strtod` only on the
  rare halfway case Eisel-Lemire cannot decide. Every result is the
  correctly rounded double.
- **Building the SparseArray** is a counting sort by row into the CSR arrays
  (stable, so first-wins is preserved), a check that each row's columns are
  increasing (already true for row-sorted files; files sorted by column, the
  SuiteSparse norm, come out of a stable row-sort already sorted too), a sort
  of any row that is not, then duplicate removal and zero dropping in the
  same pass. The pattern and value buffers are adopted by `sp_new`, with no
  second copy.
- **Write** formats in parallel chunks into per-thread buffers with a
  hand-written integer formatter and a **Grisu2 shortest-round-trip** double
  formatter (always round-trips, shortest in > 99.9% of cases), then writes
  the buffers in order.

## 8. Safety

Every size read from a file is validated before it sizes an allocation:

- HDF5/netCDF: rank <= 32; dims non-negative; the product checked with
  `ci_mul_i64`, then `mth_alloc_ok(count, elem)`; string lengths capped by the
  library's own allocation.
- Parquet: the footer length must fit in the file; every Thrift length, list
  count and page size is bounded by the bytes remaining; `num_values` of a
  page must agree with the row group; decompressed sizes are checked against
  the header's `uncompressed_page_size` and the codec's own output length; RLE
  runs cannot write past the page's value count; dictionary indices are
  checked against the dictionary size.
- Matrix Market: dims and `nnz` checked against int64 and against the byte
  count of the file; every index range-checked before use.
- GRIB: message sizes come from ecCodes, which validates them; the value count
  is checked against `Ni * Nj` before the buffer is allocated.

A corrupt or truncated file gives `Import::fmterr` (or a format-specific tag)
and `$Failed`. It never crashes, never allocates unbounded memory, and never
returns a partial array as if it were whole.

## 9. Messages

All through `mth_message`, so `Quiet` and `Check` see them:

| tag | meaning |
|---|---|
| `Import::nffil` | file not found |
| `Import::fmterr` | the file is not valid in the format |
| `Import::nolib` / `Export::nolib` | the format's library was not compiled in |
| `Import::noelem` | element not present (unknown element, or a dataset name that does not exist) |
| `Import::h5type`, `Import::nctype` | a stored type that has no faithful in-memory form |
| `Import::pqunsup` | a Parquet feature not supported (nested schema, encoding, ...) |
| `Import::pqcodec` / `Export::pqcodec` | a Parquet codec not compiled in |
| `Import::mtxbad` | malformed Matrix Market input, with the line number |
| `Import::hslab` | a hyperslab spec out of range |
| `Export::ragged`, `Export::nonnum`, `Export::dtype`, `Export::range`, `Export::missing` | data that cannot be written as asked |
| `Export::mtxbg`, `Export::mtxsym`, `Export::mtxdim` | Matrix Market background / structure / rank |
| `Export::pqlen`, `Export::pqname`, `Export::pqrank`, `Export::pqdata`, `Export::pqcols`, `Export::pqenc` | Parquet: columns of different lengths, a duplicate or non-string name, a column that is not a vector, data that is not a table, over 100000 columns, an encoding failure |
| `Export::h5write`, `Export::ncwrite`, `Export::ncdim`, `Export::attr`, `Export::enc`, `Export::gribkey`, `Export::gribgeo`, `Export::gribdata` | a library refused a write; a dimension-length conflict; a bad attribute, encoding, GRIB key, grid or field |
| `Export::noelem`, `Export::form`, `Export::optx`, `Export::noset` | an Export element, data layout or option value the format does not take |
| `Export::noopen` | the file could not be created |

## 10. Layout

| file | role |
|---|---|
| `src/sciio/sciio.h` | entry points called by `Import`/`Export` |
| `src/sciio/sciio_internal.h` | shared types: `SioType`, `SioRequest`, part specs |
| `src/sciio/sciio_common.c` | dispatch, element parsing, options, dtype map, buffer wrap/borrow, missing values, polling |
| `src/sciio/sciio_hdf5.c` | HDF5 |
| `src/sciio/sciio_netcdf.c` | netCDF |
| `src/sciio/sciio_grib.c` | GRIB |
| `src/sciio/sciio_parquet*.c` | Parquet: Thrift compact protocol, encodings, codecs, reader, writer |
| `src/sciio/sciio_mtx.c` | Matrix Market |
| `src/sciio/sciio_numfmt.c` | exact decimal parse (Clinger + Eisel-Lemire) and Grisu2 print |
| `tests/test_sciio.c` | the suite (`sciio_tests`) |
| `tools/sciio/interop.py` | interoperability with h5py, netCDF4, eccodes, pyarrow, scipy.io |
| `benchmarks/281-scientific-io/` | read/write timings against the numpy stacks |
