# Export

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Export["file", obj]`**

writes obj to a file, choosing the format from the file extension; Export\["file", obj, "FMT"\] states it explicitly. An Image writes to a raster file (PNG, JPEG, BMP, TGA); its samples outside the unit interval are clamped, since 8-bit output has no room for them. A Graphics object (the result of Plot, ListPlot, Graphics, ...) writes to PDF, PNG, or JPEG: PDF is a resolution-independent vector file produced without any external library and works headless, while PNG and JPEG render through the graphics backend and so need graphics support compiled in and a display. A Graphics3D object (Plot3D, ParametricPlot3D, ...) exports to PNG or JPEG the same way; it has no vector-PDF form. The text formats "Text" (the default for .txt: a string as its characters, a list one element per line, anything else in input form), "Lines" (one element per line) and "String" (the bytes exactly) write what Import reads back in the same format.

<details>
<summary>Notes</summary>

Scientific array formats (by extension or name: HDF5, NetCDF, GRIB, Parquet, MTX) are written straight from the buffer of a packed array or NDArray; a plain List is packed first. Data must be rectangular machine numbers, Booleans or Strings: ragged data is Export::ragged, symbolic or exact non-integer data Export::nonnum. HDF5 and NetCDF: Export\[f, array\] writes "/Dataset1"; Export\[f, {"/a" -\> a, ...}\] (or an Association, or with the element "Datasets") writes named datasets, creating groups; Export\[f, {"Datasets" -\> {...}, "Attributes" -\> {path -\> {key -\> value}}, "DataFormat" -\> {path -\> type}, "DataEncoding" -\> {...}, "DimensionNames" -\> {path -\> {names}}}, "Rules"\] is the full form. Options: "DataFormat" -\> "Integer8" ... "Integer64", "UnsignedInteger8" ... "UnsignedInteger64", "Real32", "Real64", "ComplexReal32", "ComplexReal64" (integer narrowing is range-checked, Export::range); CompressionLevel -\> 0..9 (deflate); "DataEncoding" -\> "GZIP" | "Shuffle" | "Fletcher32" | a list; "ChunkDimensions" -\> dims; OverwriteTarget -\> "Append" adds to an existing file. Missing\[\] is written as the NetCDF fill value. GRIB: Export\[f, field\] writes one regular latitude/longitude message, Export\[f, {f1, f2, ...}\] several; options "Metadata" -\> \<|key -\> value|\> (any ecCodes key, or one Association per message), "GeoPosition" -\> {{lat1, lon1}, {lat2, lon2}} (first and last grid points), "Edition" -\> 1 | 2, "PackingType" -\> "grid\_ieee" (default, exact) | "grid\_simple" with "BitsPerValue" -\> n. Missing\[\] points go in the bitmap. Parquet: an Association or list of name -\> column, a matrix (columns "C1", ...) or a vector; options CompressionMethod -\> "None" | "Snappy" | "ZSTD" | "GZIP", CompressionLevel, "RowGroupSize" -\> n, "DataFormat"; Missing\[\] is written as null. MTX: a SparseArray writes coordinate format (integer, real or complex from its values; the background must be 0), a dense matrix writes array format ("MatrixFormat" -\> "Coordinate" for coordinate); "MatrixStructure" -\> Automatic (default: symmetric, skew-symmetric or Hermitian storage when the matrix has that symmetry) | "General" | ...; "Comments" -\> {lines}. Reals are written in the shortest form that reads back exactly. Returns the file name, so Import\[Export\[f, x\], ...\] round-trips; $Failed with Export::nodir or OpenWrite::noopen (Export::noopen for the array formats) when the file cannot be written, Export::infer for a name with no extension and no format, and Export::nolib when an array format's library was not compiled in.

</details>

## Examples (34)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (4)

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= Export["/tmp/mathilda_doc_e.png", img]
Out[2]= "/tmp/mathilda_doc_e.png"

In[3]:= FileExistsQ["/tmp/mathilda_doc_e.png"]
Out[3]= True

In[4]:= ImageDimensions[Import["/tmp/mathilda_doc_e.png"]]
Out[4]= {32, 24}
```

### Scope (9)

```mathematica
In[5]:= Export["/tmp/mathilda_doc.txt", "hello"]
Out[5]= "/tmp/mathilda_doc.txt"

In[6]:= Import["/tmp/mathilda_doc.txt"]
Out[6]= "hello"

In[7]:= Import[Export["/tmp/mathilda_doc.txt", {"a", "b"}, "Lines"], "Lines"]
Out[7]= {"a", "b"}

In[8]:= Import[Export["/tmp/mathilda_doc.txt", x^2 + 1, "Text"], "Text"]
Out[8]= "1 + x^2"

In[9]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[10]:= Export["/tmp/mathilda_doc_e.jpg", img]
Out[10]= "/tmp/mathilda_doc_e.jpg"

In[11]:= Export["/tmp/mathilda_doc_e.bmp", img]
Out[11]= "/tmp/mathilda_doc_e.bmp"

In[12]:= Export["/tmp/mathilda_doc_e.tga", img]
Out[12]= "/tmp/mathilda_doc_e.tga"
```

A grey image writes a 1-channel file

```mathematica
In[13]:= ImageChannels[Import[Export["/tmp/mathilda_doc_eg.png", Image[Table[N[i/16], {i, 1, 16}, {j, 1, 16}], "Real"]]]]
Out[13]= 1
```

### Options (3)

```mathematica
In[14]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];
```

The format may be stated rather than inferred, which is the only way to write a file with no extension

```mathematica
In[15]:= Export["/tmp/mathilda_doc_noext", img, "PNG"]
Out[15]= "/tmp/mathilda_doc_noext"
```

```mathematica
In[16]:= ImageDimensions[Import["/tmp/mathilda_doc_noext", "Image"]]
Out[16]= {32, 24}
```

### Properties & Relations (3)

```mathematica
In[17]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];
```

Out-of-range samples clamp to the ends rather than wrapping

```mathematica
In[18]:= ImageData[Import[Export["/tmp/mathilda_doc_clamp.png", Image[{{2.0, -1.0}, {1.0, 0.0}}, "Real"]]]]
Out[18]= {{1.0, 0.0}, {1.0, 0.0}}
```

A volume is declined rather than silently reduced to a slice

```mathematica
In[19]:= Head[Export["/tmp/mathilda_doc_vol.png", Image3D[Table[0.5, {z, 1, 2}, {y, 1, 2}, {x, 1, 2}], "Real"]]]
Out[19]= Export
```

### Applications (15)

An 8x12 grey image

```mathematica
In[20]:= img = Image[Table[N[(i + j)/16], {i, 8}, {j, 12}], "Real"];
```

Returns the file name

```mathematica
In[21]:= Export["/tmp/mathilda_export.png", img]
Out[21]= "/tmp/mathilda_export.png"
```

{width, height} = {12, 8}

```mathematica
In[22]:= ImageDimensions[Import["/tmp/mathilda_export.png"]]
Out[22]= {12, 8}
```

An array is written as the dataset /Dataset1

```mathematica
In[23]:= Export["/tmp/mathilda_export.h5", RandomReal[1, {200, 300}]]
Out[23]= "/tmp/mathilda_export.h5"
```

Datasets in groups, attributes and a stored type

```mathematica
In[24]:= Export["/tmp/mathilda_export2.h5", {"Datasets" -> {"/counts" -> Range[10], "/grid/x" -> N[Range[5]]}, "Attributes" -> {"/counts" -> {"units" -> "events"}, "/" -> {"title" -> "demo"}}, "DataFormat" -> {"/counts" -> "Integer16"}}, "Rules"]
Out[24]= "/tmp/mathilda_export2.h5"
```

```mathematica
In[25]:= Import["/tmp/mathilda_export2.h5", "DataFormat"]
Out[25]= <|"/counts" -> "Integer16", "/grid/x" -> "Real64"|>
```

Narrowing is range-checked: 200 does not fit, so nothing is written

```mathematica
In[26]:= Quiet[Export["/tmp/mathilda_export3.h5", {1, 200, 3}, "DataFormat" -> "Integer8"]]
Out[26]= $Failed
```

Deflate, in ~1 MiB chunks

```mathematica
In[27]:= Export["/tmp/mathilda_export4.h5", N[Range[10^5]], CompressionLevel -> 6];
```

```mathematica
In[28]:= {FileSize["/tmp/mathilda_export4.h5"], Import["/tmp/mathilda_export4.h5", "DataEncoding"]}
Out[28]= {116409, <|"/Dataset1" -> "GZIP"|>}
```

NetCDF variables sharing the dimension lat

```mathematica
In[29]:= Export["/tmp/mathilda_export.nc", {"Datasets" -> {"lat" -> {-10., 0., 10.}, "t" -> {{1., 2.}, {3., 4.}, {5., 6.}}}, "DimensionNames" -> {"lat" -> {"lat"}, "t" -> {"lat", "lon"}}}, "Rules"];
```

```mathematica
In[30]:= Import["/tmp/mathilda_export.nc", "NamedDimensions"]
Out[30]= <|"lat" -> 3, "lon" -> 2|>
```

A matrix is written as columns C1, C2, ...

```mathematica
In[31]:= Export["/tmp/mathilda_export.parquet", RandomInteger[100, {1000, 3}], CompressionMethod -> "ZSTD"];
```

```mathematica
In[32]:= Import["/tmp/mathilda_export.parquet", "ColumnLabels"]
Out[32]= {"C1", "C2", "C3"}
```

A SparseArray, from its compressed rows

```mathematica
In[33]:= Export["/tmp/mathilda_export.mtx", SparseArray[{{1, 2} -> 0.1, {3, 1} -> -2.5}, {3, 3}]]
Out[33]= "/tmp/mathilda_export.mtx"
```

Reals in the shortest form that reads back exactly

```mathematica
In[34]:= ReadString["/tmp/mathilda_export.mtx"]
Out[34]= "%%MatrixMarket matrix coordinate real general\n3 3 2\n1 2 0.1\n3 1 -2.5\n"
```

## Options & behaviour

**Text export**. Each format is the writing half of the `Import` format of the same name:

| Format | What is written |
|---|---|
| `"Text"` (the default for `.txt`) | a string as its characters; a list one element per line; any other expression in input form. The file ends in a line break. |
| `"Lines"` | a list, one element per line, each line terminated; a non-list is one line. A string element is written as its characters, any other in input form (`{"b"}` keeps its quotes). |
| `"String"` | a string byte for byte, with nothing added; a non-string in output form. |

- Round trips: `Import[Export[f, s, "Text"], "Text"] === s` for every string `s` with no
  CR in it (the final line break written is the one `Import "Text"` removes, so a string
  that itself ends in `"\n"` keeps it). `Import[Export[f, lines, "Lines"], "Lines"] ===
  lines` for a list of strings with no line breaks in them whose first and last elements
  are not `""`, since `Import "Lines"` drops leading and trailing empty lines.
  `Import[Export[f, s, "String"], "String"] === s` for every string.
- Bytes are written as they are (binary mode): no line-end translation on any platform.
- A directory that does not exist emits `Export::nodir` and gives `$Failed`; a file that
  cannot be opened or written emits `OpenWrite::noopen` and gives `$Failed`.
- A file name with no extension and no format stated emits `Export::infer` and gives
  `$Failed`. A format or extension nothing here writes stays unevaluated.

### Graphics export

- **PDF** is a resolution-independent **vector** file written by a small built-in PDF
  emitter — no external library, no display, so it works headless and in every build. It
  walks the graphics primitives directly (`Line`, `Point`, `Polygon`, `Disk`/`Circle`,
  `Rectangle`, `Arrow`, `Text`) with the `RGBColor`/`GrayLevel`/`Hue`/`CMYKColor`,
  `Opacity`, `Thickness`/`AbsoluteThickness`, `PointSize`/`AbsolutePointSize`,
  `Dashing`/`AbsoluteDashing` (`Dashed`, `Dotted`, `DotDashed`) and `Directive`
  directives, each `{...}` list scoping the directives set inside it, and draws a framed
  set of axes with "nice" ticks and numeric labels. It honours `PlotStyle` (the style a
  single-curve `Plot`/`ListPlot`/`ParametricPlot` is drawn in), `Prolog`/`Epilog`,
  `PlotLabel`, `AxesLabel` and `PlotLegends` (a swatch-and-label legend to the right of the
  plot). Coordinates may be exact (`1/2`, `Pi/4`, `Sqrt[2]`): they are converted the same
  way the on-screen renderer converts them. Text uses the PDF base-14 Helvetica, so no font
  is embedded. This is the recommended format for print and for the book.
- In the PDF, `Text[s, pos, {ox, oy}]` aligns as the reference does (`{-1, 0}` puts the left
  end of `s` at `pos`, `{0, 0}` centres it, using the Helvetica advance widths), and
  `Text[Style[s, n | FontSize -> n | colour, ...], ...]` sets that string's size and
  colour. `Arrowheads[s]` fixes the arrowhead length at `s` times the plot width, and an
  arrow's shaft stops inside its head rather than poking past the point.
  `AspectRatio -> Automatic` maps x and y with one scale (the page height follows the
  data unless `ImageSize -> {w, h}` fixes both, in which case the picture is centred).
- **PNG** and **JPEG** render through the graphics backend into an offscreen buffer, so the
  file is pixel-identical to the on-screen plot (the same axes, ticks, labels and text).
  They therefore need graphics support compiled in (`USE_GRAPHICS`) **and** a usable GUI
  session; with none (a headless box, `ssh`, cron) they return `$Failed` gracefully rather
  than crashing, while PDF still works. "Usable" is decided by doing it: on macOS the first
  raster export of a session renders once in a spawned child process, because raylib can crash
  inside `InitWindow` when a window or GL context is unusable even where a GUI session exists.
  If that child fails, the export emits `Export::nogl` and returns `$Failed`; the answer is
  cached for the session. Resolution follows the `ImageSize` option: a width
  (default 800) with the height derived from the plot's `AspectRatio`, sized exactly as the
  on-screen window is, so an aspect-driven plot (`ArrayPlot`, `DensityPlot`, `ContourPlot`,
  …) fills its frame edge-to-edge instead of letterboxing inside a fixed canvas
  `ImageSize -> {w, h}` pins both dimensions (then `AspectRatio` shapes the data inside that
  box). The pixels are encoded by the vendored `stb_image_write`, so JPEG output does not
  depend on which formats the Raylib build happens to support. Directive sizes mean the
  same thing in both formats: `Thickness`/`PointSize`/`Dashing` are fractions of the plot
  width and the `Absolute*` forms are printer's points (one pixel in a raster).
- A `Graphics3D` object (`Plot3D`, `ParametricPlot3D`, `ComplexPlot3D`, ...) exports to
  **PNG or JPEG** through the 3D renderer, with the same graphics-support/display
  requirement; it has no vector-PDF form (PDF of a 3D scene returns `$Failed`).
- Samples outside the unit interval are **clamped**, not wrapped. An unsharp mask
  legitimately overshoots and 8-bit output has nowhere to put the overshoot; wrapping
  would turn a bright highlight black, which reads as a bug in the filter rather than in
  the writer. `NaN` clamps to 0.
- JPEG is written at quality 90 — a documented constant rather than a silent one. Use PNG
  when the bytes must survive.
- An `Image3D` is declined (the expression stays unevaluated): a volume has no single
  raster, and quietly writing its middle slice would misreport what was exported.
- Writing is by the vendored `stb_image_write` (public domain).

### Properties & Relations

**Wave 4 G8.** Format names are case-insensitive (`"png"` is `"PNG"`). Tables export as `"CSV"` / `"TSV"` (a `.csv` / `.tsv` file; a list of lists one row per sublist, a CSV cell holding a comma or quote quoted), and an expression as `"Package"` (a `.m` / `.wl` file, in input form, read back by Get).

## Algorithm

imageio.c -- Import and Export for raster image files.

Until this landed, every image in the system had to be typed out as an array of numbers, which makes the whole subsystem a demonstration rather than a tool: a filter is judged on photographs, and a synthetic checkerboard cannot show what a bilateral filter does that a Gaussian does not.

WHY A VENDORED DECODER. JPEG decoding is a baseline-Huffman-plus-IDCT project of its own and PNG needs an inflate, so the choice is between vendoring or making libpng and libjpeg hard build requirements. Two dependency-free public-domain headers cost less than either, and -- unlike a system library -- they cannot be missing at a user's site, which for an `Import` is the whole point. The headers are included HERE AND NOWHERE ELSE so that this is the only object file carrying third-party code.

WHAT A SAMPLE MEANS. A decoded 8-bit sample is scaled by 1/255 into the unit interval, because that is what the rest of the subsystem means by a brightness (see `image_load`) and the type a filter answers with is always "Real". So `Import` produces a "Real" image, not a "Byte" one: an image whose stored range depended on the file's bit depth would make every downstream kernel's scale depend on it too.

## Implementation notes

**Algorithm.** `builtin_export` writes an object to a file and **returns the file name** (so
`Import[Export[f, img]]` is a one-expression round trip). The format comes from an explicit
third-argument string, else from the path's extension.

**Scientific array formats** (HDF5, netCDF, GRIB, Parquet, Matrix Market) are offered first to
`sciio_export` (`src/sciio/`). `Export` is packed-aware, nested-aware and int64-exact, so a packed
list or `NDArray` -- at the top level or inside the rules / Association of a multi-dataset export --
reaches the writer as a buffer: `sio_view_of` borrows the buffer pointer (no copy) and the library
writes from it (`H5Dwrite`, `nc_put_var`, `codes_set_double_array`, Parquet PLAIN pages, the Matrix
Market formatter). A plain `List` is packed once (`pack_force`, or the machine-contagion pack for
mixed Integer/Real data); strings, Booleans, `Missing[]` and non-finite symbols take a typed fill
pass. A requested narrower file type is range-checked in one vectorised min/max pass and converted
in parallel (`Export::range` instead of a wrapped value). HDF5 and netCDF share one export-spec
parser (`sio_export_spec_parse`: a bare array, named datasets, or the `"Rules"` form with
attributes, per-dataset `"DataFormat"`, `"DataEncoding"`, `"ChunkDimensions"`, `"DimensionNames"`);
compressed datasets get ~1 MiB chunks, whole trailing axes first. The Matrix Market writer walks the
`SparseArray`'s CSR buffers, detects symmetric / skew-symmetric / Hermitian structure exactly, and
formats blocks of entries in parallel (Grisu2 shortest round-trip reals) before writing them in
order. Every other writer (text, CSV, image, graphics) receives the data materialised, as before.

A `Graphics`/`Graphics3D` second argument is handled first. **PDF** of 2D graphics goes through
`graphics_export_pdf`, a dependency-free built-in vector emitter — no external library and no
display, so it works headless; a 3D scene has no vector projection and is declined. **PNG/JPEG**
render the scene to an RGBA buffer through the Raylib backend (`graphics_render_rgba` /
`graphics3d_render_rgba`, sized by `ImageSize`/`AspectRatio`) and encode it with `stb_image_write`
— so they need `USE_GRAPHICS` **and** a usable GUI session, and return `$Failed` gracefully
otherwise while PDF still works.

Otherwise the second argument is loaded as an image by `image_load` (which declines an
`Image3D`, returning `NULL`, rather than silently writing a middle slice). Each `double` sample
is converted to a byte with **clamping, not wrapping**: `v <= 0` (and `NaN`, via `!(v > 0)`) → `0`,
`v >= 1` → `255`, else `v·255 + 0.5`. The bytes are written by extension/format with
`stbi_write_png` / `stbi_write_jpg` (quality 90) / `stbi_write_bmp` / `stbi_write_tga`; an
unclaimed format returns `NULL` (unevaluated) and a failed write returns `$Failed`.

**Data structures.** The vendored public-domain **`stb_image_write`** encoder
(`src/external/stb/stb_image_write.h`), a transient `unsigned char` byte buffer, and — for
graphics — the Raylib RGBA render buffer or the PDF emitter's primitive walk. Encoding the
bytes with `stb` rather than Raylib's own writers means JPEG output does not depend on which
formats a given Raylib build supports.

**Complexity / limits.** `O(w·h·channels)` for an image; a plot's cost is dominated by
rendering. Clamping is deliberate: 8-bit output has nowhere to put an unsharp mask's legitimate
overshoot, and wrapping would turn a bright highlight black. `ATTR_PROTECTED`.

- `Protected`.
- Returns the file name, so `Import[Export[f, img]]` is a round trip that can be written
  as a single expression.
- `File["file"]` is accepted as the name. A raster write that fails is `Export::noopen`
  and `$Failed`.
- Trailing options: `ImageSize -> w` (or `{w, h}`) resizes a raster image with
  `ImageResize` before it is written; other options are accepted and ignored.

**Attributes:** `Protected`.

## References

**See also:** [Image](../../image-processing/Image/), [Plot](../../graphics/Plot/), [ListPlot](../../graphics/ListPlot/), [ImageResize](../../image-processing/ImageResize/), [Import](../../file-io/Import/), [CMYKColor](../../graphics/CMYKColor/), [ParametricPlot](../../graphics/ParametricPlot/), [ImageSize](../../other-advanced/ImageSize/)

- Source: [`src/imageio.c`](https://github.com/stblake/mathilda/blob/main/src/imageio.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)

## Notes & additional examples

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

There is no in-memory file target, so `Export` necessarily touches the filesystem;
these examples write under `/tmp`.
