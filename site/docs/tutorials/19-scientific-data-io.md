# Scientific data I/O: HDF5, netCDF, GRIB and Parquet

Scientific data lives in a handful of binary array formats: **HDF5** for
experiment and simulation output, **netCDF** for climate and ocean data,
**GRIB** for weather fields, **Parquet** for columnar tables, and **Matrix
Market** for sparse matrices. Mathilda reads and writes all five with `Import`
and `Export`.

Three design decisions run through all of it:

- **Arrays go in and out in bulk.** Numeric data is read from the file straight
  into a packed array, one bulk transfer, never element by element, and written
  straight from the buffer of a packed array or `NDArray`. That is what makes
  these formats as fast as numpy's own I/O stacks (section 11).
- **Types are preserved exactly.** Every integer type widens exactly to
  Integers, single-precision data stays single precision, complex, Boolean and
  string data are kept. Nothing is ever narrowed silently: writing a value that
  does not fit the requested type is an error, not a wrapped number.
- **The files are the standard ones.** h5py, netCDF4-python, xarray, eccodes,
  cfgrib, pyarrow and scipy read what Mathilda writes, and Mathilda reads what
  they write (section 10).

Every transcript below was produced by the Mathilda binary.

## 1. Writing and reading an array

`Export` chooses the format from the extension (or from a format name given as
the third argument) and returns the file name. An array on its own is written as
the HDF5 dataset `"/Dataset1"`:

```mathematica
In[1]:= a = RandomReal[1, {1000, 500}];

In[2]:= Export["/tmp/tut.h5", a]
Out[2]= "/tmp/tut.h5"

In[3]:= Import["/tmp/tut.h5"]
Out[3]= {"/Dataset1"}
```

The default element of an HDF5 file is the list of its datasets. Ask for one by
name to read it:

```mathematica
In[4]:= b = Import["/tmp/tut.h5", {"Datasets", "/Dataset1"}];

In[5]:= {b === a, PackedArrayQ[b], Dimensions[b]}
Out[5]= {True, True, {1000, 500}}
```

The array came back identical, and packed: the 500 000 doubles went from the
file into one buffer.

## 2. Types

Each dataset keeps its stored type. A file can mix integers of any width,
single and double precision, complex numbers, Booleans and strings; the
`"Rules"` form of `Export` names the datasets and sets a stored type per
dataset with `"DataFormat"`:

```mathematica
In[6]:= Export["/tmp/tut_types.h5", {"Datasets" -> {"/i16" -> Range[-3, 3], "/f32" -> NDArray[{0.25, 0.5, 0.75}, DataType -> "float32"], "/z" -> {1. + 2. I, -3. I}, "/flags" -> {True, False, True}, "/names" -> {"alpha", "beta"}}, "DataFormat" -> {"/i16" -> "Integer16"}}, "Rules"]
Out[6]= "/tmp/tut_types.h5"

In[7]:= Import["/tmp/tut_types.h5", "DataFormat"]
Out[7]= <|"/f32" -> "Real32", "/flags" -> "Boolean", "/i16" -> "Integer16", "/names" -> "String", "/z" -> "ComplexReal64"|>

In[8]:= Import["/tmp/tut_types.h5", "Data"]
Out[8]= <|"/f32" -> {0.25, 0.5, 0.75}, "/flags" -> {True, False, True}, "/i16" -> {-3, -2, -1, 0, 1, 2, 3}, "/names" -> {"alpha", "beta"}, "/z" -> {1.0 + 2.0*I, 0.0 - 3.0*I}|>
```

`"Data"` reads every dataset into an Association. The single-precision
`NDArray` was written as `Real32`; `"ArrayType" -> "NDArray"` reads it back as a
visible `NDArray` with its dtype intact (the default is a packed list):

```mathematica
In[9]:= Import["/tmp/tut_types.h5", {"Datasets", "/f32"}, "ArrayType" -> "NDArray"]
Out[9]= NDArray[{0.25, 0.5, 0.75}]
```

Narrowing is checked. 40000 does not fit in 16 bits, so nothing is written
(`Export::range` says which value):

```mathematica
In[10]:= Quiet[Export["/tmp/tut_bad.h5", {1, 40000}, "DataFormat" -> "Integer16"]]
Out[10]= $Failed
```

## 3. Groups and attributes

Dataset names are paths; intermediate groups are created as needed.
`"Attributes"` attaches key-value metadata to the root `"/"`, to a group, or to
a dataset:

```mathematica
In[11]:= Export["/tmp/tut_run.h5", {"Datasets" -> {"/run1/signal" -> N[Sin[Range[1000]/50]], "/run1/time" -> N[Range[1000]]/100, "/run2/signal" -> N[Cos[Range[1000]/50]]}, "Attributes" -> {"/" -> {"experiment" -> "demo", "version" -> 3}, "/run1" -> {"operator" -> "Ada"}, "/run1/signal" -> {"units" -> "V", "gain" -> {1., 2.5}}}}, "Rules"]
Out[11]= "/tmp/tut_run.h5"

In[12]:= Import["/tmp/tut_run.h5", "Groups"]
Out[12]= {"/", "/run1", "/run2"}

In[13]:= Import["/tmp/tut_run.h5"]
Out[13]= {"/run1/signal", "/run1/time", "/run2/signal"}

In[14]:= Import["/tmp/tut_run.h5", {"Attributes", "/run1/signal"}]
Out[14]= <|"gain" -> {1.0, 2.5}, "units" -> "V"|>

In[15]:= Import["/tmp/tut_run.h5", "Attributes"]["/"]
Out[15]= <|"experiment" -> "demo", "version" -> 3|>
```

`OverwriteTarget -> "Append"` adds datasets to an existing file instead of
replacing it:

```mathematica
In[16]:= Export["/tmp/tut_run.h5", "/run3/signal" -> N[Range[10]], OverwriteTarget -> "Append"];

In[17]:= Import["/tmp/tut_run.h5"]
Out[17]= {"/run1/signal", "/run1/time", "/run2/signal", "/run3/signal"}
```

## 4. Hyperslabs

A dataset can be far larger than the part you need. Give `Part` specs after the
dataset name, one per axis, and only those elements are read from the file:

```mathematica
In[18]:= cube = Table[N[100 i + 10 j + k], {i, 6}, {j, 5}, {k, 4}];

In[19]:= Export["/tmp/tut_cube.h5", cube];

In[20]:= Import["/tmp/tut_cube.h5", {"Datasets", 1, 2}]
Out[20]= {{211.0, 212.0, 213.0, 214.0}, {221.0, 222.0, 223.0, 224.0}, {231.0, 232.0, 233.0, 234.0}, {241.0, 242.0, 243.0, 244.0}, {251.0, 252.0, 253.0, 254.0}}

In[21]:= slab = Import["/tmp/tut_cube.h5", {"Datasets", 1, 2 ;; 6 ;; 2, -1, {1, 4}}]
Out[21]= {{251.0, 254.0}, {451.0, 454.0}, {651.0, 654.0}}

In[22]:= slab === cube[[2 ;; 6 ;; 2, -1, {1, 4}]]
Out[22]= True
```

An index or a strided range on every axis becomes one strided hyperslab read
in HDF5 and netCDF. A list of indices reads its bounding range and picks the
listed ones. (A dataset can also be chosen by number, here `1`.)

## 5. Compression

`CompressionLevel -> n` deflates the data. Compressed datasets are stored in
chunks of about 1 MiB:

```mathematica
In[23]:= big = N[Range[10^6]];

In[24]:= Export["/tmp/tut_raw.h5", big]; Export["/tmp/tut_gz.h5", big, CompressionLevel -> 6];

In[25]:= {FileSize["/tmp/tut_raw.h5"], FileSize["/tmp/tut_gz.h5"]}
Out[25]= {8002048, 1306520}

In[26]:= Import["/tmp/tut_gz.h5", "DataEncoding"]
Out[26]= <|"/Dataset1" -> "GZIP"|>

In[27]:= Import["/tmp/tut_gz.h5", "ChunkDimensions"]
Out[27]= <|"/Dataset1" -> {131072}|>
```

For integer data the byte-shuffle filter in front of deflate usually helps.
`"DataEncoding"` takes a list of filters, and `"ChunkDimensions"` sets the chunk
shape (here whole rows, for reading row blocks):

```mathematica
In[28]:= Export["/tmp/tut_shuf.h5", RandomInteger[1000, {500, 400}], "DataEncoding" -> {"Shuffle", "GZIP"}, "ChunkDimensions" -> {100, 400}];

In[29]:= Import["/tmp/tut_shuf.h5", "DataEncoding"]
Out[29]= <|"/Dataset1" -> {"Shuffle", "GZIP"}|>
```

## 6. netCDF and missing values

netCDF adds **named, shared dimensions** to the HDF5 picture: a coordinate
variable `lat` and a data variable on `(lat, lon)` share the dimension `lat`.
`"DimensionNames"` declares them. A `Missing[]` in the data is written as the
variable's fill value:

```mathematica
In[30]:= Export["/tmp/tut.nc", {"Datasets" -> {"lat" -> {-30., 0., 30.}, "lon" -> {0., 90., 180., 270.}, "sst" -> {{18.2, 19.0, Missing[], 17.5}, {28.1, 28.4, 27.9, 28.0}, {Missing[], 20.3, 21.0, 19.8}}}, "DimensionNames" -> {"lat" -> {"lat"}, "lon" -> {"lon"}, "sst" -> {"lat", "lon"}}, "Attributes" -> {"sst" -> {"units" -> "degC", "long_name" -> "sea surface temperature"}, "Global" -> {"Conventions" -> "CF-1.8"}}}, "Rules", CompressionLevel -> 4]
Out[30]= "/tmp/tut.nc"

In[31]:= Import["/tmp/tut.nc"]
Out[31]= {"/lat", "/lon", "/sst"}

In[32]:= Import["/tmp/tut.nc", "NamedDimensions"]
Out[32]= <|"lat" -> 3, "lon" -> 4|>

In[33]:= Import["/tmp/tut.nc", "DimensionNames"]
Out[33]= <|"/lat" -> {"lat"}, "/lon" -> {"lon"}, "/sst" -> {"lat", "lon"}|>
```

On reading, elements equal to the fill value (or to `missing_value`, or outside
`valid_min`/`valid_max`/`valid_range`) are **missing**. By default they come
back as `Missing[]`:

```mathematica
In[34]:= sst = Import["/tmp/tut.nc", {"Datasets", "sst"}]
Out[34]= {{18.2, 19.0, Missing[], 17.5}, {28.1, 28.4, 27.9, 28.0}, {Missing[], 20.3, 21.0, 19.8}}
```

A packed array cannot hold `Missing[]`, so that result is an ordinary List.
`"MissingValues"` chooses otherwise: `None` gives the stored values, and a
machine number of the array's own kind is written in their place, which keeps
the array packed:

```mathematica
In[35]:= Import["/tmp/tut.nc", {"Datasets", "sst"}, "MissingValues" -> None]
Out[35]= {{18.2, 19.0, 9.96921*^36, 17.5}, {28.1, 28.4, 27.9, 28.0}, {9.96921*^36, 20.3, 21.0, 19.8}}

In[36]:= s2 = Import["/tmp/tut.nc", {"Datasets", "sst"}, "MissingValues" -> -999.]; {s2[[1, 3]], PackedArrayQ[s2]}
Out[36]= {-999.0, True}

In[37]:= Import["/tmp/tut.nc", {"Attributes", "sst"}]
Out[37]= <|"_FillValue" -> 9.96921*^36, "units" -> "degC", "long_name" -> "sea surface temperature"|>

In[38]:= Import["/tmp/tut.nc", "Version"]
Out[38]= "netCDF-4"
```

The same three choices apply to GRIB bitmaps and Parquet nulls. NaN is not a
missing value but a number; an array holding NaN or an infinity comes back as
an ordinary List with `Indeterminate` and `Infinity` in those places.

## 7. GRIB fields

A GRIB file is a sequence of messages, each one 2-D field on a grid. A matrix
is exported as one message on a regular latitude/longitude grid (by default
from 90° to -90° and from 0° eastward), a list of matrices as one message each;
`"Metadata"` sets ecCodes keys by name:

```mathematica
In[39]:= field = Table[N[280 + 20 Cos[Pi lat/180] + Sin[Pi lon/90]], {lat, 90, -90, -10}, {lon, 0, 350, 10}];

In[40]:= Dimensions[field]
Out[40]= {19, 36}

In[41]:= Export["/tmp/tut.grib2", {field, field + 1.5}, "Metadata" -> {<|"shortName" -> "2t", "dataDate" -> 20261225|>, <|"shortName" -> "2t", "dataDate" -> 20261226|>}]
Out[41]= "/tmp/tut.grib2"

In[42]:= Import["/tmp/tut.grib2"]
Out[42]= {"2 metre temperature", "2 metre temperature"}

In[43]:= Import["/tmp/tut.grib2", "MessageCount"]
Out[43]= 2

In[44]:= Import["/tmp/tut.grib2", {"Data", 2}] === field + 1.5
Out[44]= True
```

`{"Data", k}` decodes only message `k`; the others are skipped. The default
IEEE packing makes the round trip exact. Any key can be read by name, and
`"GeoPosition"` gives the latitude and longitude of every point:

```mathematica
In[45]:= Import["/tmp/tut.grib2", {"Metadata", 2, "dataDate"}]
Out[45]= 20261226

In[46]:= KeyTake[Import["/tmp/tut.grib2", {"Metadata", 1}], {"shortName", "units", "gridType", "Ni", "Nj", "packingType"}]
Out[46]= <|"shortName" -> "2t", "units" -> "K", "gridType" -> "regular_ll", "Ni" -> 36, "Nj" -> 19, "packingType" -> "grid_ieee"|>

In[47]:= {lats, lons} = Import["/tmp/tut.grib2", {"GeoPosition", 1}]; {lats[[1, 1]], lats[[-1, 1]], lons[[1, 1]], lons[[1, -1]]}
Out[47]= {90.0, -90.0, 0.0, 350.0}
```

GRIB's conventional packing is lossy: `"grid_simple"` with `n` bits per value
quantises the field to `2^n` levels, which is much smaller:

```mathematica
In[48]:= Export["/tmp/tut_small.grib2", field, "PackingType" -> "grid_simple", "BitsPerValue" -> 12];

In[49]:= {FileSize["/tmp/tut.grib2"]/2, FileSize["/tmp/tut_small.grib2"]}
Out[49]= {5642, 1205}

In[50]:= Max[Abs[Import["/tmp/tut_small.grib2", {"Data", 1}] - field]] < 0.01
Out[50]= True
```

## 8. Parquet tables

Parquet stores a table column by column. An Association of equal-length columns
exports as a table; columns holding `Missing[]` are written with nulls:

```mathematica
In[51]:= Export["/tmp/tut.parquet", <|"station" -> {"north", "south", "east", "west"}, "temp" -> {12.5, 18.25, Missing[], 9.75}, "count" -> {3, 7, 2, 5}|>, CompressionMethod -> "Snappy"]
Out[51]= "/tmp/tut.parquet"

In[52]:= Import["/tmp/tut.parquet"]
Out[52]= <|"station" -> {"north", "south", "east", "west"}, "temp" -> {12.5, 18.25, Missing[], 9.75}, "count" -> {3, 7, 2, 5}|>

In[53]:= Import["/tmp/tut.parquet", "ColumnTypes"]
Out[53]= {"String", "Real64", "Integer64"}
```

`"Data"` gives rows; a row subset reads only the row groups it touches, and
`"Columns"` reads only the columns asked for:

```mathematica
In[54]:= Import["/tmp/tut.parquet", {"Data", 2 ;; 3}]
Out[54]= {{"south", 18.25, 7}, {"east", Missing[], 2}}

In[55]:= Import["/tmp/tut.parquet", {"Columns", "count"}]
Out[55]= {3, 7, 2, 5}

In[56]:= Import["/tmp/tut.parquet", {"Columns", {"temp", "count"}, -2 ;; -1}]
Out[56]= {{Missing[], 9.75}, {2, 5}}

In[57]:= Import["/tmp/tut.parquet", "Schema"]["temp"]
Out[57]= <|"PhysicalType" -> "DOUBLE", "LogicalType" -> "None", "Repetition" -> "Optional", "Encodings" -> {"PLAIN", "RLE"}, "Compression" -> "Snappy", "DataFormat" -> "Real64"|>
```

The reader and writer are Mathilda's own, with no Arrow dependency. Flat tables
of numbers, Booleans and strings are supported with every common encoding and
the Snappy, ZSTD and GZIP codecs. A feature it does not implement (a nested
schema, `INT96` timestamps, decimals) is refused with `Import::pqunsup`, never
read approximately.

## 9. Sparse matrices: Matrix Market

A `SparseArray` exports to Matrix Market coordinate format from its compressed
rows. A symmetric matrix is detected and written as its lower triangle, and
reals are printed in the shortest form that reads back to the same double:

```mathematica
In[58]:= m = SparseArray[{{1, 1} -> 4., {2, 2} -> 4., {3, 3} -> 4., {1, 2} -> -1., {2, 1} -> -1., {2, 3} -> -1., {3, 2} -> -1.}, {3, 3}];

In[59]:= Export["/tmp/tut.mtx", m, "Comments" -> {"1-D Laplacian, n = 3"}]
Out[59]= "/tmp/tut.mtx"

In[60]:= ReadString["/tmp/tut.mtx"]
Out[60]= "%%MatrixMarket matrix coordinate real symmetric\n%1-D Laplacian, n = 3\n3 3 5\n1 1 4\n2 1 -1\n2 2 4\n3 2 -1\n3 3 4\n"

In[61]:= m2 = Import["/tmp/tut.mtx"];

In[62]:= {m2 == m, Import["/tmp/tut.mtx", "MatrixStructure"], Import["/tmp/tut.mtx", "NonzeroCount"]}
Out[62]= {True, "Symmetric", 5}

In[63]:= Normal[Import["/tmp/tut.mtx", "MatrixStructure" -> "Stored"]]
Out[63]= {{4.0, 0.0, 0.0}, {-1.0, 4.0, 0.0}, {0.0, -1.0, 4.0}}
```

Symmetric storage is expanded on import unless you ask for the stored
triangle. (A real file imports with background `0.`, so its `Normal` is a packed
matrix.) When a file lists a position twice, the first entry wins, as in
`SparseArray[{pos -> v, ...}]`; a finite-element assembly that wants them added
says so:

```mathematica
In[64]:= Export["/tmp/tut_dup.mtx", "%%MatrixMarket matrix coordinate real general\n2 2 3\n1 1 1.5\n1 1 2.0\n2 2 3.0\n", "String"];

In[65]:= {Normal[Import["/tmp/tut_dup.mtx"]], Normal[Import["/tmp/tut_dup.mtx", "DuplicateEntries" -> "Sum"]]}
Out[65]= {{{1.5, 0.0}, {0.0, 3.0}}, {{3.5, 0.0}, {0.0, 3.0}}}
```

A malformed file never produces a wrong matrix. An index out of range,
for instance, is `Import::mtxbad` naming the line:

```mathematica
In[66]:= Export["/tmp/tut_bad.mtx", "%%MatrixMarket matrix coordinate real general\n2 2 1\n3 1 1.0\n", "String"];

In[67]:= Import["/tmp/tut_bad.mtx"]
Out[67]= $Failed

In[68]:= x = 0.1 + 0.2; Export["/tmp/tut_x.mtx", SparseArray[{{1, 1} -> x}, {1, 1}]]; Import["/tmp/tut_x.mtx"][[1, 1]] === x
Out[68]= True
```

The last line is the round-trip guarantee: `0.30000000000000004` survives the
text format bit for bit.

## 10. Working with Python

The files are the standard formats, so the Python side needs no special
handling. Mathilda's complex datasets are h5py's `{r, i}` compound and its
Booleans h5py's enum, so both arrive with numpy dtypes:

```python
import h5py, netCDF4, eccodes, pyarrow.parquet as pq, scipy.io

f = h5py.File("/tmp/tut_types.h5")
f["z"][()], f["z"].dtype            # array([1.+2.j, 0.-3.j]), complex128
f["i16"].dtype                      # int16

ds = netCDF4.Dataset("/tmp/tut.nc")
ds["sst"][:]                        # a masked array: the Missing[] elements are masked

pq.read_table("/tmp/tut.parquet").to_pandas()   # temp has a null in row 3

scipy.io.mmread("/tmp/tut.mtx")     # the full symmetric matrix
```

And in the other direction:

```python
import numpy as np, h5py
with h5py.File("/tmp/from_python.h5", "w") as f:
    f["counts"] = np.arange(10, dtype=np.uint16)
    f["grid"] = np.random.rand(100, 200).astype(np.float32)
```

```mathematica
Import["/tmp/from_python.h5", "DataFormat"]
(* <|"/counts" -> "UnsignedInteger16", "/grid" -> "Real32"|> *)
```

`tools/sciio/interop.py` in the source tree checks both directions for every
format against h5py, netCDF4, eccodes, cfgrib, pyarrow and scipy.io.

## 11. Performance

Reading goes straight into the packed buffer and writing straight out of it,
so the cost is the library's (or, for Parquet and Matrix Market, Mathilda's
own native code), not a conversion. Measured against the numpy stacks on the
same data (warm medians, ms, 10^7 elements unless noted; the full tables and
the method are in `benchmarks/281-scientific-io/` of the source tree):

| operation | Mathilda | numpy stack | ratio |
|---|---:|---:|---:|
| HDF5 read float64 | 23.1 | 33.0 (h5py) | 0.70 |
| HDF5 read float64, 10^8 | 320 | 542 (h5py) | 0.59 |
| HDF5 write float64 | 42.4 | 42.8 (h5py) | 0.99 |
| HDF5 read float64, deflate | 239 | 362 (h5py) | 0.66 |
| netCDF read float64 | 25.6 | 47.1 (netCDF4) | 0.54 |
| netCDF read float32, 10^8 | 176 | 394 (netCDF4) | 0.45 |
| GRIB read 100 fields of 250 x 400 | 85.8 | 215 (eccodes) | 0.40 |
| GRIB write 100 fields | 171 | 260 (eccodes) | 0.66 |
| Parquet read float64, ZSTD | 29.1 | 84.2 (pyarrow) | 0.35 |
| Parquet write float64 | 47.6 | 118 (pyarrow) | 0.40 |
| Parquet read 3-column table, Snappy | 53.2 | 67.2 (pyarrow) | 0.79 |
| Matrix Market read, 10^7 nonzeros | 208 | 455 (scipy.io) | 0.46 |
| Matrix Market write, 10^7 nonzeros | 395 | 892 (scipy.io) | 0.44 |

Four things make the reads fast. The destination buffer's pages are faulted in
on all cores before the library writes into it. Narrow integers are widened
to Mathilda's 64-bit Integers in parallel rather than by the library's
converter. GRIB fields of one shape decode straight into one 3-D array.
Parquet pages and Matrix Market text are decoded in parallel by Mathilda's own
code. One structural difference remains: Mathilda has no 32-bit integer type,
so an `"Integer32"` dataset is read into 64-bit Integers (twice the bytes of a
numpy `int32` array) and written by narrowing them. Against numpy doing the
same work, those rows are faster too.

## 12. When something goes wrong

Every failure is a message and `$Failed`, never a partial or wrong array. A
missing file is `Import::nffil`; a dataset that does not exist is
`Import::noelem`:

```mathematica
In[69]:= Import["/tmp/nope.h5"]
Out[69]= $Failed

In[70]:= Import["/tmp/tut_run.h5", {"Datasets", "/run9"}]
Out[70]= $Failed
```

A file that is not valid in its format (or is truncated) is `Import::fmterr`.
Ragged data is `Export::ragged`, and symbolic or exact non-integer data is
`Export::nonnum` (apply `N` first). A format whose library was not compiled
into the kernel gives `Import::nolib`; `$Version` lists the libraries that were.

The complete element and option tables are on the `Import` and `Export`
reference pages and in the file I/O reference.
