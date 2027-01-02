### Worked examples

```mathematica
In[1]:= img = Image[Table[{N[i/8], N[j/8], 0.5}, {i, 8}, {j, 8}], "Real"];  (* an 8x8 RGB image *)
In[2]:= Export["/tmp/mathilda_import.png", img];  (* write it so there is something to read *)
In[3]:= ImageDimensions[Import["/tmp/mathilda_import.png"]]  (* decode it back *)
In[4]:= ImageType[Import["/tmp/mathilda_import.png"]]  (* always a "Real" image *)
In[5]:= Export["/tmp/mathilda_import.h5", {"/temperature" -> Table[N[20 + i + j/10], {i, 3}, {j, 4}], "/station/names" -> {"north", "south", "east"}}, "Datasets"];  (* an HDF5 file with two datasets *)
In[6]:= Import["/tmp/mathilda_import.h5"]  (* the default element lists the dataset paths *)
In[7]:= t = Import["/tmp/mathilda_import.h5", {"Datasets", "/temperature"}]  (* one dataset, read in bulk *)
In[8]:= PackedArrayQ[t]  (* numeric data always comes back packed *)
In[9]:= Import["/tmp/mathilda_import.h5", {"Datasets", "/temperature", 2 ;; 3, {1, 4}}]  (* a hyperslab: Part specs per axis, only these elements are read *)
In[10]:= Import["/tmp/mathilda_import.h5", "DataFormat"]  (* the stored types *)
In[11]:= Export["/tmp/mathilda_import.nc", {"Datasets" -> {"sst" -> {{15.1, Missing[]}, {27.3, 27.9}}}, "DimensionNames" -> {"sst" -> {"lat", "lon"}}}, "Rules"];  (* netCDF, with a missing value *)
In[12]:= Import["/tmp/mathilda_import.nc", {"Datasets", "sst"}]  (* fill values come back as Missing[] *)
In[13]:= Import["/tmp/mathilda_import.nc", {"Datasets", "sst"}, "MissingValues" -> -999.]  (* or as a sentinel of the array's own kind, which keeps it packed *)
In[14]:= Export["/tmp/mathilda_import.grib2", Table[N[Sin[i/5] Cos[j/7]], {i, 19}, {j, 36}], "Metadata" -> <|"shortName" -> "2t"|>];  (* one GRIB2 field *)
In[15]:= {Import["/tmp/mathilda_import.grib2"], Import["/tmp/mathilda_import.grib2", "Dimensions"]}  (* parameter names and field shapes, one per message *)
In[16]:= Export["/tmp/mathilda_import.parquet", <|"id" -> {1, 2, 3}, "x" -> {0.5, Missing[], 2.5}|>];  (* a Parquet table with a null *)
In[17]:= Import["/tmp/mathilda_import.parquet"]  (* columns by name *)
In[18]:= Import["/tmp/mathilda_import.parquet", {"Data", 2 ;; 3}]  (* a row subset *)
In[19]:= Export["/tmp/mathilda_import.mtx", SparseArray[{{1, 1} -> 1, {2, 1} -> 7, {1, 2} -> 7, {3, 3} -> 2}, {3, 3}]];  (* a symmetric matrix: written as symmetric storage *)
In[20]:= {Import["/tmp/mathilda_import.mtx", "MatrixStructure"], Normal[Import["/tmp/mathilda_import.mtx"]]}  (* and expanded on read *)
In[21]:= Export["/tmp/mathilda_import.mx", Unevaluated[1 + 1]];  (* an expression in the binary MX format *)
In[22]:= {Import["/tmp/mathilda_import.mx"], Import["/tmp/mathilda_import.mx", {"MX", "HeldExpression"}]}  (* evaluated, and as it was stored *)
```

### Notes

`Import["file"]` decodes a raster image (PNG, JPEG, BMP, GIF, TGA, PSD, HDR, PNM) by
content and returns an `Image`; `Import["file", "Image"]` states it explicitly.
Samples are scaled by `1/255` into the unit interval, so the result is a `"Real"`
image whatever the file's bit depth, and the file's channel count is **preserved**
— a grey file stays 1-channel and an RGBA file keeps its alpha.

**Scientific array formats.** HDF5, netCDF, GRIB, Parquet and Matrix Market files are
read straight into packed arrays (or a `SparseArray`), keeping the stored type: every
integer type widens exactly to Integers, Real32 stays single precision, complex,
Boolean and string data are kept. A hyperslab `{"Datasets", name, s1, s2, ...}` takes
a `Part` spec per axis and reads only the selected elements. `"ArrayType" ->
"NDArray"` gives a visible `NDArray`; `"MissingValues"` chooses how netCDF fill
values, GRIB bitmap points and Parquet nulls appear (`Missing[]` by default). NaN and
infinities in a file come back as `Indeterminate` and `Infinity`, because a packed
array holds finite numbers only. Each format's library is optional; without it the
format gives `Import::nolib`. The full element tables are in the file I/O reference
and in the tutorial *Scientific data I/O*.

**Expressions: MX.** `Import["file.mx"]` gives the expression that `Export` stored in
Mathilda's binary format. The elements are `"Expression"` (the default) and
`"HeldExpression"`, which gives it unevaluated in `HoldComplete`. A file made by
`DumpSave` holds definitions and is loaded with `Get` instead. Files with the
extension `.mx` from other systems are refused with `Import::mxfmt`.

The result of an image import is packed and canonical, the same representation a
filter produces, so `Import[Export[f, img]]` round-trips. A missing or malformed file
gives `$Failed` with `Import::nffil` / `Import::fmterr`; a path whose format is not
handled at all stays unevaluated (so `Import` does not appear to implement every
format).

These examples write to and read from paths under `/tmp`; there is no in-memory
file source, so `Import`/`Export` necessarily touch the filesystem.
