# ImageDimensions

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ImageDimensions[image]`**

gives {width, height}. This is TRANSPOSED relative to ImageData, which returns a height x width array -- the same convention Mathematica uses.

## Examples (34)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (9)

```mathematica
In[1]:= ImageDimensions[Image[{{1., 2., 3.}, {4., 5., 6.}}]]
Out[1]= {3, 2}

In[2]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[3]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[4]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[5]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[6]:= ImageDimensions[chk]
Out[6]= {16, 16}

In[7]:= ImageDimensions[rgb]
Out[7]= {16, 16}

In[8]:= ImageDimensions[bit]
Out[8]= {8, 8}

In[9]:= ImageDimensions[byte]
Out[9]= {16, 16}
```

### Scope (16)

```mathematica
In[10]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[11]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[12]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[13]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[14]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[15]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];

In[16]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[17]:= volb = Image3D[Table[N[Boole[x <= 6 && y <= 5]], {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[18]:= ImageDimensions[disk]
Out[18]= {16, 16}

In[19]:= ImageDimensions[ramp]
Out[19]= {16, 16}

In[20]:= ImageDimensions[zone]
Out[20]= {32, 32}

In[21]:= ImageDimensions[noise]
Out[21]= {32, 32}

In[22]:= ImageDimensions[sky]
Out[22]= {24, 16}

In[23]:= ImageDimensions[vol]
Out[23]= {12, 10, 8}

In[24]:= ImageDimensions[volb]
Out[24]= {12, 10, 8}

In[25]:= ImageDimensions[Import[Export["/tmp/mathilda_ex.png", rgb]]]
Out[25]= {16, 16}
```

### Applications (2)

```mathematica
In[26]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[27]:= Table[ImageDimensions[GaussianFilter[chk, r]], {r, 1, 3}]
Out[27]= {{16, 16}, {16, 16}, {16, 16}}
```

### Properties & Relations (2)

```mathematica
In[28]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[29]:= ImageDimensions[chk] === ImageDimensions[GaussianFilter[chk, 1]]
Out[29]= True
```

### Neat Examples (2)

```mathematica
In[30]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[31]:= ImageDimensions[zone]
Out[31]= {32, 32}
```

### Applications (3)

One row of three pixels: width 3, height 1

```mathematica
In[32]:= ImageDimensions[Image[{{0., 1., 0.}}]]
Out[32]= {3, 1}
```

Height x width 2x3 stores, reports {3, 2}

```mathematica
In[33]:= ImageDimensions[Image[{{0., 1., 0.}, {1., 0., 1.}}]]
Out[33]= {3, 2}
```

A volume reports {width, height, depth}

```mathematica
In[34]:= ImageDimensions[Image3D[{{{0., 1.}, {1., 0.}}, {{1., 0.}, {0., 1.}}}]]
Out[34]= {2, 2, 2}
```

## Implementation notes

**Algorithm.** `builtin_imagedimensions` reports an image's size. It tries `image3d_info`
first: a volume answers `{width, height, depth}` — three elements, **fully reversed** from the
`depth × height × width` storage order. A plane answers `{width, height}` via `image_info` —
**transposed** relative to `ImageData`, which returns a `height × width` array. Both are
Mathematica's conventions and the subsystem's most common trap, which is why every size test
uses a non-square image (a square one cannot tell the two axes apart).

The size comes from `img_shape_fast`, not the full validator, and that is a measured
decision: routing the query through the per-pixel validator made `ImageDimensions` cost
0.59 ms on a 512 × 512 image because asking how wide an image is touched all 262144 pixels. A
filter pipeline queries dimensions constantly, so `img_shape_fast` instead reads a packed
buffer's dims in `O(1)` and, for nested data, checks only that rows are the same length
(`O(height)`) — ~500× cheaper, with the per-pixel numeric check left where it is paid once, in
construction.

**Data structures.** Reads the stored `NDArray` dims (or the nested-`List` row lengths); the
result is a 2- or 3-element `List` of integers.

**Complexity / limits.** `O(1)` for a packed image, `O(height)` (or `O(depth · height)`) for a
nested one. Registered packed-aware, so a packed image's dims are read directly rather than the
buffer being materialised first.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Graphics](../../graphics/Graphics/), [ImageData](../../image-processing/ImageData/)

- Source: [`src/image.c`](https://github.com/stblake/mathilda/blob/main/src/image.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)
- Tests: [`tests/test_import_url.c`](https://github.com/stblake/mathilda/blob/main/tests/test_import_url.c)

## Notes & additional examples

### Notes

`ImageDimensions` gives `{width, height}`, which is **transposed** from `ImageData`'s
`height × width` array — the convention Mathematica uses and the single most common source of
silently-wrong image code. The example above pins it with a non-square image: a 2 × 3 pixel
array (two rows of three) reports `{3, 2}`.

For an `Image3D` the result is `{width, height, depth}`, fully reversed from the
`depth × height × width` storage order.

The size is read without walking the pixels, so querying it repeatedly in a filter pipeline is
cheap — it was deliberately taken off the full-validator path that once made it `O(pixels)`.
