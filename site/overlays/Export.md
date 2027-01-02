### Worked examples

```mathematica
In[1]:= img = Image[Table[N[(i + j)/16], {i, 8}, {j, 12}], "Real"];  (* an 8x12 grey image *)
In[2]:= Export["/tmp/mathilda_export.png", img]  (* returns the file name *)
In[3]:= ImageDimensions[Import["/tmp/mathilda_export.png"]]  (* {width, height} = {12, 8} *)
In[4]:= Export["/tmp/mathilda_export.h5", RandomReal[1, {200, 300}]]  (* an array is written as the dataset /Dataset1 *)
In[5]:= Export["/tmp/mathilda_export2.h5", {"Datasets" -> {"/counts" -> Range[10], "/grid/x" -> N[Range[5]]}, "Attributes" -> {"/counts" -> {"units" -> "events"}, "/" -> {"title" -> "demo"}}, "DataFormat" -> {"/counts" -> "Integer16"}}, "Rules"]  (* datasets in groups, attributes and a stored type *)
In[6]:= Import["/tmp/mathilda_export2.h5", "DataFormat"]
In[7]:= Quiet[Export["/tmp/mathilda_export3.h5", {1, 200, 3}, "DataFormat" -> "Integer8"]]  (* narrowing is range-checked: 200 does not fit, so nothing is written *)
In[8]:= Export["/tmp/mathilda_export4.h5", N[Range[10^5]], CompressionLevel -> 6];  (* deflate, in ~1 MiB chunks *)
In[9]:= {FileSize["/tmp/mathilda_export4.h5"], Import["/tmp/mathilda_export4.h5", "DataEncoding"]}
In[10]:= Export["/tmp/mathilda_export.nc", {"Datasets" -> {"lat" -> {-10., 0., 10.}, "t" -> {{1., 2.}, {3., 4.}, {5., 6.}}}, "DimensionNames" -> {"lat" -> {"lat"}, "t" -> {"lat", "lon"}}}, "Rules"];  (* netCDF variables sharing the dimension lat *)
In[11]:= Import["/tmp/mathilda_export.nc", "NamedDimensions"]
In[12]:= Export["/tmp/mathilda_export.parquet", RandomInteger[100, {1000, 3}], CompressionMethod -> "ZSTD"];  (* a matrix is written as columns C1, C2, ... *)
In[13]:= Import["/tmp/mathilda_export.parquet", "ColumnLabels"]
In[14]:= Export["/tmp/mathilda_export.mtx", SparseArray[{{1, 2} -> 0.1, {3, 1} -> -2.5}, {3, 3}]]  (* a SparseArray, from its compressed rows *)
In[15]:= ReadString["/tmp/mathilda_export.mtx"]  (* reals in the shortest form that reads back exactly *)
In[16]:= Export["/tmp/mathilda_export.mx", {x^2 + Sin[y], 2^100, <|"k" -> {1., 2.}|>}]  (* any expression, exactly, in Mathilda's binary MX format *)
In[17]:= Import["/tmp/mathilda_export.mx"]
```

### Notes

`Export["file", obj]` writes `obj` to a file, choosing the format from the
extension; `Export["file", obj, "FMT"]` states it. An `Image` writes to a raster
file (PNG, JPEG, BMP, TGA), and a `Graphics`/`Graphics3D` object writes to a graphic
(PDF, PNG, or JPEG). It **returns the file name**, which is what makes
`Import[Export[f, img]]` a single-expression round trip.

PDF of a 2D `Graphics` is a resolution-independent vector file from a built-in
emitter — no external library and no display, so it works headless and is the
recommended print format. PNG/JPEG render through the graphics backend, so they
need `USE_GRAPHICS` and a GUI session and otherwise return `$Failed` gracefully;
PDF still works. On raster export, samples outside the unit interval are **clamped**
(not wrapped), and `NaN` clamps to `0`. An `Image3D` is declined rather than
silently reduced to a slice. Writing is by the vendored `stb_image_write`.

**Scientific array formats.** HDF5, netCDF, GRIB, Parquet and Matrix Market are
written straight from the buffer of a packed array or `NDArray`, with no
materialisation; a plain `List` is packed once first. The data must be rectangular
machine numbers, Booleans or strings (`Export::ragged`, `Export::nonnum` otherwise).
`"DataFormat"` chooses the stored type and integer narrowing is range-checked;
`CompressionLevel` / `"DataEncoding"` / `CompressionMethod` compress; `Missing[]`
becomes a netCDF fill value, a GRIB bitmap point or a Parquet null. GRIB fields are
IEEE-packed by default, so a round trip is exact; Matrix Market writes symmetric
storage when the matrix is symmetric. Each format's library is optional; without it
`Export::nolib`.

**Any expression: MX.** `Export["file.mx", expr]` stores an arbitrary expression
exactly in Mathilda's own binary format, with packed arrays still packed and repeated
subexpressions stored once. `CompressionMethod -> "ZLIB"` or `"ZSTD"` and
`CompressionLevel` compress it. For the *definitions* of symbols use `DumpSave`. See
the tutorial *Saving expressions and definitions*.

`Export` always writes to the filesystem (`BinarySerialize` gives an expression's MX bytes in memory);
these examples write under `/tmp`.
