# Import

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Import["file"]`**

reads a raster image file (PNG, JPEG, BMP, GIF, TGA, PSD, HDR, PNM) and returns an Image. Import\["file", "Image"\] is the same. Samples are scaled by 1/255 into the unit interval, so the result is a "Real" image whatever the file's bit depth, and the file's channel count is preserved -- grey stays 1 channel, RGBA keeps its alpha. Gives $Failed for a missing or malformed file.

**`Import["file", "Text"]`**

gives the file's contents as a string, less one trailing line break; "String" gives them exactly; "Lines" gives a list of lines. Line ends are normalised to \n. A ".txt" file imports as "Text" by default. "Words" gives the list of words and "Table" the rows of white-space separated fields, numbers as numbers; {"Lines", n} and {"Words", n} give one item.

**`Import["file.m"], also .wl or the format "Package", evaluates the file as Get does and gives the last value.`**

**`Import["file.mx"], or the format "MX", gives the expression Export wrote there; {"MX", "HeldExpression"} gives it unevaluated in HoldComplete.`**

**`Import["https://..."]`**

and Import\[URL\["..."\]\] download the file (http, https or ftp, with the curl program) and import it like a file of that name, so a .m URL is executed: use only sources you trust, or give "Text" to see the code. A name without a known extension is imported by its contents. Import::nfurl and $Failed when it cannot be retrieved: an HTTP error, a redirect from https to an insecure protocol, a file over 1 GiB, a connection not made within 30 seconds, or a transfer slower than 1 byte per second for 60 seconds.

<details>
<summary>Notes</summary>

Scientific array formats, chosen by extension or by name (Import\["f", "HDF5"\], Import\["f", {"HDF5", elem, ...}\]): HDF5 (.h5 .hdf5 .he5), NetCDF (.nc .nc4 .cdf), GRIB editions 1 and 2 (.grib .grb .grib2 .grb2), Parquet (.parquet) and MTX / MatrixMarket (.mtx .mm). Numeric data is read in bulk straight into a packed array, keeping its type: every integer type widens exactly to Integers (unsigned 64-bit past 2^63 gives exact big Integers), Real32 stays single precision, complex and Boolean data are kept; strings come back as Strings. HDF5: Import\[f\] and "Datasets" list the dataset paths ("/grp/x"); {"Datasets", name} reads one, {"Datasets", name, s1, s2, ...} reads a hyperslab, where each si is a Part spec for one axis (i, -i, All, i;;j, i;;j;;k, {i, j, ...}); "Data" gives \<|path -\> array|\>, {"Data", k} the k-th; also "Attributes" ({"Attributes", path}), "Groups", "Dimensions", "DataFormat", "DataEncoding", "ChunkDimensions", "Summary". NetCDF: the HDF5 elements for variables, plus "DimensionNames", "NamedDimensions", "Version", "Metadata"; the CF missing-value attributes (\_FillValue, missing\_value, valid range) are applied; "ScaleOffset" -\> True applies scale\_factor and add\_offset. GRIB: Import\[f\] and "Datasets" list the messages' parameter names; "Data" gives one field per message (an Nj x Ni matrix on a grid with Ni, Nj; a vector otherwise), {"Data", k} selects messages without decoding the others; "GeoPosition" gives {latitudes, longitudes}; "Metadata" ({"Metadata", k, "key"} reads any ecCodes key); "Dimensions", "DataFormat", "MessageCount", "Summary". Parquet: Import\[f\] gives \<|column -\> values|\>; "Data" the rows; {"Data", rows} a row subset; "Columns", {"Columns", c, rows}; "ColumnLabels", "ColumnTypes", "Dimensions", "RowGroupCount", "Metadata", "Schema", "Summary". MTX: Import\[f\] and "Data" give the SparseArray of a coordinate file (symmetric, skew-symmetric and Hermitian storage expanded; pattern entries are 1; the first of duplicate entries wins, "DuplicateEntries" -\> "Sum" adds them) or the packed matrix of an array file; also "Comments", "MatrixStructure", "DataFormat", "Dimensions", "NonzeroCount", "Header", "Summary". Options for these formats: "ArrayType" -\> "Packed" (default) | "NDArray" | "List"; "MissingValues" -\> Automatic (missing elements -- netCDF fill values, GRIB bitmap points, Parquet nulls -- are Missing\[\], in an ordinary List) | None (stored values) | v (v there; a machine number of the array's kind keeps it packed). NaN and infinities in a file come back as Indeterminate and Infinity. Import\[f, "Elements"\] lists a format's elements. Gives $Failed with Import::nffil (missing file), Import::fmterr (not valid in the format), Import::noelem (no such element or dataset), Import::nolib (the format's library was not compiled in), or a format-specific message.

</details>

## Examples (43)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (5)

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= Export["/tmp/mathilda_doc.png", img]
Out[2]= "/tmp/mathilda_doc.png"
```

```mathematica
In[3]:= Import["/tmp/mathilda_doc.png"]
Out[3]= -Image-
```

![32x24 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABICAYAAAAJZ/BjAAABA0lEQVR42u3aQQqCUBRG4b8IklyEupP2v6kcCQalTh538L4zesTjEsQ9aJzbOLw/2Rjm/D5POb+zXLjTYP6z8fzG3/8elOIHKObxym5Nvs7Tn8/35+XCHfOP7tgACupcQSMtlM63ARTUvYJooXK+DaAgL2K0UDjfBlCQFzFaKJxvAyio+6cgWqicbwMoyFMQLRTOtwEUREG0UDjfBlCQv6NpQRdEQdAFRRcECtIF0UJ0QRQEXVB0QaAgXRDt6IIoCLogXRAoSBdEO7ogCoIuSBcECtIF0Y4uiIKgC4ouCBSkC6IdXRAFQRcUXRAoSBdEO7ogCoIuKLogUJAuiHZ0QRSEQ1bK4WPbnlzn4wAAAABJRU5ErkJggg==)

```mathematica
In[4]:= ImageDimensions[Import["/tmp/mathilda_doc.png"]]
Out[4]= {32, 24}

In[5]:= ImageType[Import["/tmp/mathilda_doc.png"]]
Out[5]= "Real"
```

### Scope (7)

```mathematica
In[6]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[7]:= ImageChannels[Import[Export["/tmp/mathilda_doc_g.png", Image[Table[N[i/16], {i, 1, 16}, {j, 1, 16}], "Real"]]]]
Out[7]= 1

In[8]:= ImageChannels[Import[Export["/tmp/mathilda_doc_a.png", Image[Table[{0.2, 0.4, 0.6, 0.8}, {i, 1, 8}, {j, 1, 8}], "Real"]]]]
Out[8]= 4

In[9]:= ImageDimensions[Import[Export["/tmp/mathilda_doc.jpg", img]]]
Out[9]= {32, 24}

In[10]:= ImageDimensions[Import[Export["/tmp/mathilda_doc.bmp", img]]]
Out[10]= {32, 24}

In[11]:= ImageDimensions[Import[Export["/tmp/mathilda_doc.tga", img]]]
Out[11]= {32, 24}

In[12]:= Import["/tmp/mathilda_doc_missing.png"]
Out[12]= $Failed
```

### Applications (4)

```mathematica
In[13]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];
```

Filters compose with an imported image exactly as with a constructed one

```mathematica
In[14]:= ImageDimensions[GaussianFilter[Import["/tmp/mathilda_doc.png"], 2]]
Out[14]= {32, 24}
```

A pipeline written end to end: read, edge-detect, write

```mathematica
In[15]:= Export["/tmp/mathilda_doc_edges.png", EdgeDetect[Import["/tmp/mathilda_doc.png"]]]
Out[15]= "/tmp/mathilda_doc_edges.png"
```

```mathematica
In[16]:= ImageDimensions[Import["/tmp/mathilda_doc_edges.png"]]
Out[16]= {32, 24}
```

### Properties & Relations (5)

```mathematica
In[17]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];
```

PNG is lossless, so a round trip is exact to within half a quantisation level

```mathematica
In[18]:= Max[Abs[Flatten[ImageData[Import[Export["/tmp/mathilda_doc.png", img]]] - ImageData[img]]]] <= 1/510. + 1.*^-12
Out[18]= True
```

An imported image is packed, like every filter's result

```mathematica
In[19]:= Head[Part[Import["/tmp/mathilda_doc.png"], 1]]
Out[19]= NDArray
```

JPEG is lossy: the same round trip is bounded, not exact

```mathematica
In[20]:= 0 < Mean[Flatten[Abs[ImageData[Import[Export["/tmp/mathilda_doc.jpg", img]]] - ImageData[img]]]] < 0.1
Out[20]= True
```

A format nothing here claims stays unevaluated, which is not the same failure as a missing file

```mathematica
In[21]:= Head[Import["/tmp/mathilda_doc.xyz"]]
Out[21]= Import
```

### Applications (22)

An 8x8 RGB image

```mathematica
In[22]:= img = Image[Table[{N[i/8], N[j/8], 0.5}, {i, 8}, {j, 8}], "Real"];
```

Write it so there is something to read

```mathematica
In[23]:= Export["/tmp/mathilda_import.png", img];
```

Decode it back

```mathematica
In[24]:= ImageDimensions[Import["/tmp/mathilda_import.png"]]
Out[24]= {8, 8}
```

Always a "Real" image

```mathematica
In[25]:= ImageType[Import["/tmp/mathilda_import.png"]]
Out[25]= "Real"
```

An HDF5 file with two datasets

```mathematica
In[26]:= Export["/tmp/mathilda_import.h5", {"/temperature" -> Table[N[20 + i + j/10], {i, 3}, {j, 4}], "/station/names" -> {"north", "south", "east"}}, "Datasets"];
```

The default element lists the dataset paths

```mathematica
In[27]:= Import["/tmp/mathilda_import.h5"]
Out[27]= {"/station/names", "/temperature"}
```

One dataset, read in bulk

```mathematica
In[28]:= t = Import["/tmp/mathilda_import.h5", {"Datasets", "/temperature"}]
Out[28]= {{21.1, 21.2, 21.3, 21.4}, {22.1, 22.2, 22.3, 22.4}, {23.1, 23.2, 23.3, 23.4}}
```

Numeric data always comes back packed

```mathematica
In[29]:= PackedArrayQ[t]
Out[29]= True
```

A hyperslab: Part specs per axis, only these elements are read

```mathematica
In[30]:= Import["/tmp/mathilda_import.h5", {"Datasets", "/temperature", 2 ;; 3, {1, 4}}]
Out[30]= {{22.1, 22.4}, {23.1, 23.4}}
```

The stored types

```mathematica
In[31]:= Import["/tmp/mathilda_import.h5", "DataFormat"]
Out[31]= <|"/station/names" -> "String", "/temperature" -> "Real64"|>
```

NetCDF, with a missing value

```mathematica
In[32]:= Export["/tmp/mathilda_import.nc", {"Datasets" -> {"sst" -> {{15.1, Missing[]}, {27.3, 27.9}}}, "DimensionNames" -> {"sst" -> {"lat", "lon"}}}, "Rules"];
```

Fill values come back as Missing[]

```mathematica
In[33]:= Import["/tmp/mathilda_import.nc", {"Datasets", "sst"}]
Out[33]= {{15.1, Missing[]}, {27.3, 27.9}}
```

Or as a sentinel of the array's own kind, which keeps it packed

```mathematica
In[34]:= Import["/tmp/mathilda_import.nc", {"Datasets", "sst"}, "MissingValues" -> -999.]
Out[34]= {{15.1, -999.0}, {27.3, 27.9}}
```

One GRIB2 field

```mathematica
In[35]:= Export["/tmp/mathilda_import.grib2", Table[N[Sin[i/5] Cos[j/7]], {i, 19}, {j, 36}], "Metadata" -> <|"shortName" -> "2t"|>];
```

Parameter names and field shapes, one per message

```mathematica
In[36]:= {Import["/tmp/mathilda_import.grib2"], Import["/tmp/mathilda_import.grib2", "Dimensions"]}
Out[36]= {{"2 metre temperature"}, {{19, 36}}}
```

A Parquet table with a null

```mathematica
In[37]:= Export["/tmp/mathilda_import.parquet", <|"id" -> {1, 2, 3}, "x" -> {0.5, Missing[], 2.5}|>];
```

Columns by name

```mathematica
In[38]:= Import["/tmp/mathilda_import.parquet"]
Out[38]= <|"id" -> {1, 2, 3}, "x" -> {0.5, Missing[], 2.5}|>
```

A row subset

```mathematica
In[39]:= Import["/tmp/mathilda_import.parquet", {"Data", 2 ;; 3}]
Out[39]= {{2, Missing[]}, {3, 2.5}}
```

A symmetric matrix: written as symmetric storage

```mathematica
In[40]:= Export["/tmp/mathilda_import.mtx", SparseArray[{{1, 1} -> 1, {2, 1} -> 7, {1, 2} -> 7, {3, 3} -> 2}, {3, 3}]];
```

And expanded on read

```mathematica
In[41]:= {Import["/tmp/mathilda_import.mtx", "MatrixStructure"], Normal[Import["/tmp/mathilda_import.mtx"]]}
Out[41]= {"Symmetric", {{1, 7, 0}, {7, 0, 0}, {0, 0, 2}}}
```

An expression in the binary MX format

```mathematica
In[42]:= Export["/tmp/mathilda_import.mx", Unevaluated[1 + 1]];
```

Evaluated, and as it was stored

```mathematica
In[43]:= {Import["/tmp/mathilda_import.mx"], Import["/tmp/mathilda_import.mx", {"MX", "HeldExpression"}]}
Out[43]= {2, HoldComplete[1 + 1]}
```

## Options & behaviour

### Applications

- `Import[file, "String"]` (and `"Text"`, `"Lines"`) keeps the bytes after a
  NUL: a 0 byte becomes the character U+0000 (held as C0 80, the strings'
  representation), so the string of a binary file is as long as the file. It
  used to end at the first NUL (8 characters of a 71-byte PNG).

### Import from a URL

- `Import["https://..."]` and `Import[URL["https://..."], ...]` download the file
  and import it exactly as a file of that name on disk. The schemes are `http`,
  `https`, `ftp` and `ftps`. All formats and elements work.
- **A URL ending in `.m` or `.wl` is executed**, as `Get` would execute the file:
  its definitions and contexts stay in the session. Import only code you trust
  `Import[url, "Text"]` shows it without running it.
- The extension is that of the URL's path; a query (`?...`) is ignored. Without a
  known extension the format is told from the contents: images, HDF5, netCDF,
  GRIB, Parquet and Matrix Market files by their signatures, other text as
  `"Text"`. Unknown binary data gives `Import::infer` and `$Failed`.
- Text is taken to be UTF-8, whatever character set the server names.
- Redirects are followed (at most 20), only to `http`, `https`, `ftp` or `ftps`
  from an `https` or `ftps` URL only to `https` or `ftps`, so a secure transfer
  is never downgraded. Spaces and non-ASCII characters in the URL are
  percent-encoded.
- Limits, chosen so that no legitimate large download is cut off by a total
  time limit: a file over **1 GiB** is refused; a connection must be made within
  **30 seconds**; a transfer slower than **1 byte per second for 60 seconds**
  (a stalled server) is abandoned. Each gives `Import::nfurl` with the reason.
- `Import::nfurl` and `$Failed` when the file cannot be retrieved. An HTTP error
  such as 404 is a failure: the server's error page is never imported. A user
  name and password in the URL (`https://user:pw@host/...`) are not shown in
  the message.
- The transfer is made by the `curl` program, which macOS and Windows 10 and later
  include and every Linux distribution packages. Without it: `Import::nocurl` and
  `$Failed`. The usual proxy variables (`https_proxy`, ...) apply; `~/.curlrc` is
  not read.
- Nothing is downloaded while `$AllowInternet` is `False` (below).
- `TimeConstrained` and Ctrl-C stop a download. The temporary file is deleted.

## Implementation notes

**Dispatch.** `builtin_import` first offers the call to `sciio_import` (`src/sciio/sciio_common.c`), which claims it when an explicit format name (`"HDF5"`, `"NetCDF"`, `"GRIB"`, `"Parquet"`, `"MTX"`/`"MatrixMarket"`, alone or leading an element list) or the file extension names one of the five scientific array formats, and no general-purpose format (`"Text"`, `"Lines"`, ...) was asked for. The call is parsed once into a `SioRequest` -- path, element, element arguments (`{"Datasets", name, s1, ...}`), and string- or symbol-named options -- and handed to the format's reader. Anything unclaimed falls through to the raster-image and text paths unchanged.

**Expressions.** A name ending in `.mx`, or the format `"MX"`, is claimed before any of these by `mx_import` (`src/sciio/mx_builtins.c`), which decodes the file as described under `BinaryDeserialize`.

**Raster images.** `stbi_load(path, &w, &h, &n, 0)` (the vendored `stb_image`) decodes with the file's own channel count; samples are scaled by `1/255` and `image_build_real` returns a canonical packed `"Real"` image. A missing file is `Import::nffil`, an undecodable one `Import::fmterr`.

**Arrays: one bulk transfer into the final buffer.** Every numeric reader computes the result's shape and element count first (overflow-checked with `ci_mul_i64`, then `mth_alloc_ok` against physical memory and any `MemoryConstrained`), allocates the destination at its final dtype, and fills it with the library in blocks along the first axis -- 64 MiB per block when the file type equals the memory type, so the library writes straight into the destination; 1 MiB scratch blocks widened in a tight loop (`sio_widen`) when the file holds a narrower integer than the in-memory int64, so the widening stays cache-resident and libhdf5's generic converter never runs over the bulk. Between blocks the reader polls the user interrupt, `TimeConstrained` and `MemoryConstrained` (`sio_should_stop`) and stops cleanly; every library call is bracketed by `tc_async_defer_push/pop`, so the `TimeConstrained` backstop jump never lands inside libhdf5 or ecCodes. `sio_wrap` turns the filled buffer into a packed list (any size), a visible `NDArray`, or a List, after one branch-free threaded scan for NaN and infinities -- a packed buffer holds finite numbers only, so an array holding them comes back boxed with `Indeterminate` / `Infinity`. Missing values are applied afterwards from a mask (`sio_apply_missing`).

- **HDF5** (`sciio_hdf5.c`): the object tree is listed with `H5Literate` over hard links (depth-first, name order); a dataset's datatype is classified (`H5T_INTEGER` by size and sign, `H5T_FLOAT` 2/4/8 bytes, `H5T_STRING` fixed or variable, a two-member float compound named `r`/`i` as complex, the `FALSE`/`TRUE` enum as Boolean, HDF5 2's native complex class) and read with a native memory type. A hyperslab is one `H5Sselect_hyperslab` with per-axis start/stride/count; list-valued axes read their bounding box and gather (`sio_slab_gather`). Blocks of a chunked dataset are aligned to the chunk's first dimension, so no chunk is decompressed twice.
- **netCDF** (`sciio_netcdf.c`): groups and variables are listed with `nc_inq_grps` / `nc_inq_varids`; values are read with the typed `nc_get_vara_*` / `nc_get_vars_*` getters (the `longlong` getter widens every integer type exactly), complex `{r, i}` compounds raw into the complex buffer. The CF mask (`_FillValue` or the default fill, `missing_value`, valid range) is computed in the destination type in one pass.
- **GRIB** (`sciio_grib.c`): `codes_count_in_file`, then messages are streamed with `codes_handle_new_from_file`; a selected message is decoded once with `codes_get_double_array` into the final buffer (`missingValue` is first set to a sentinel when a bitmap is present, so masked points are recognisable), the others are released undecoded. The shape is `{Nj, Ni}` when the grid accounts for every value, transposed when `jPointsAreConsecutive`.
- **Parquet** (`sciio_parquet*.c`): the footer is decoded by a Thrift compact-protocol reader that skips unknown fields; for each requested column chunk the bytes are read with one `fread`, pages are decompressed (snappy / zstd / zlib) straight into the output where possible, and decoded -- PLAIN by `memcpy`, dictionary indices through the RLE/bit-packed hybrid, definition levels into a null mask -- with row groups and columns split across threads (`nd_parallel_for`; callbacks touch no `Expr` and record errors for the main thread to report).
- **Matrix Market** (`sciio_mtx.c`): the file is memory-mapped; the body is split at line boundaries into one chunk per thread; each chunk counts its lines, a prefix sum places it, and each parses into preallocated `(row, col, value)` arrays with an exact decimal parser (Clinger's fast path, Eisel-Lemire with a 128-bit power-of-five table built once with GMP, `strtod` for the rare undecidable case). A row-major file becomes the `SparsePattern`'s `colidx` and the value buffer directly; other orders take one stable two-pass counting sort (which mirrors symmetric storage at the same time), then each row is sorted only if needed, deduplicated (first wins, or summed) and cleared of zeros. `sp_new` adopts the buffers.

**Data structures.** `SioRequest` (parsed call), `SioSlab` (one `SioSel` per axis: index / range / list, resolved to 0-based start, count, stride), `SioView` (a borrowed buffer for writing), the ndarray buffer (`EXPR_NDARRAY`, presented as a packed `List` or a visible `NDArray`), and for Matrix Market the CSR `SparsePattern` (`rowptr`, `colidx` as `int32` when every column index fits) with a typed value buffer (`SPV_INT64` / `SPV_F64` / `SPV_C128`).

**Complexity / limits.** Reads are `O(elements)` with one pass over the destination (plus one scan for non-finite values); hyperslabs read only the selected elements. Ranks above 32 are refused. Integer types wider than 64 bits, long doubles, compounds other than complex, opaque and reference types (HDF5), user types other than complex (netCDF), and nested schemas, `INT96`, `DECIMAL` and LZ4/LZO/Brotli (Parquet) are declined with a message rather than read approximately. Every size read from a file is validated before it sizes an allocation; a truncated or corrupt file gives `Import::fmterr` and `$Failed`, never a partial result. `ATTR_PROTECTED`.

- `Protected`.
- Samples are scaled by `1/255` into the unit interval, so the result is a `"Real"`
  image whatever the file's bit depth. The stored range of an image fixes what every
  downstream kernel's arithmetic means (see `ImageData`), and a range that depended on
  the file would make a Gaussian's scale depend on it too.
- The file's channel count is preserved: a grey file stays 1-channel and an RGBA file
  keeps its alpha. Forcing 3 channels would invent two for the first and silently
  discard transparency from the second.
- The result is packed and canonical — the same representation a filter produces, so an
  imported photograph needs no special-casing downstream.
- `$Failed` for a missing or malformed file. A path whose format is not handled at all
  stays unevaluated instead, which keeps `Import` from appearing to implement every
  format in existence.
- Decoding is by the vendored `stb_image` (public domain), so no system image library is
  a build requirement.

**Attributes:** `Protected`.

## References

**See also:** [Image](../../image-processing/Image/), [Get](../../file-io/Get/), [$Failed](../../control-flow/$Failed/), [Protected](../../expression-information/Protected/), [ImageData](../../image-processing/ImageData/), [$AllowInternet](../../file-io/$AllowInternet/), [False](../../control-flow/False/), [TimeConstrained](../../time-and-date/TimeConstrained/)

- The HDF Group, *HDF5 Reference Manual* (H5D, H5S hyperslab selection, H5T conversion).
- Unidata, *NetCDF Users Guide* and the CF Conventions 1.8, section 2.5.1 (missing data).
- ECMWF, *ecCodes* documentation (GRIB editions 1 and 2, the message iterator and keys).
- Apache Parquet format specification (Thrift compact protocol, RLE/bit-packing hybrid, dictionary encoding).
- R. F. Boisvert, R. Pozo and K. A. Remington, *The Matrix Market Exchange Formats: Initial Design*, NISTIR 5935 (1996).
- W. D. Clinger, How to read floating point numbers accurately, PLDI 1990.
- D. Lemire, Number parsing at a gigabyte per second, Software: Practice and Experience 51 (2021).
- F. Loitsch, Printing floating-point numbers quickly and accurately with integers, PLDI 2010 (Grisu2).
- Source: [`src/imageio.c`](https://github.com/stblake/mathilda/blob/main/src/imageio.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)
- Tests: [`tests/test_import_url.c`](https://github.com/stblake/mathilda/blob/main/tests/test_import_url.c)

## Notes & additional examples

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
