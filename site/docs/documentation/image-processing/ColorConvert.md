# ColorConvert

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ColorConvert[image, "Grayscale"] (or "Gray") reduces an image or an Image3D to a single channel using the Rec. 601 luminance weights 0.299 R + 0.587 G + 0.114 B, the same weights every filter here uses when it needs brightness. An image that is ALREADY GREY is returned unchanged, bit for bit, since no weighting happens. An image whose three channels are merely EQUAL is returned only to within an ulp, and whether it is exact depends on the value: those weights sum to 0.9999999999999999 when added in the order they are applied, though to exactly 1.0 in any order beginning with 0.114, so the final rounding lands on the input for some values and one ulp below it for others. The weights are the standard's and are not adjusted to compensate; a triple hand-tuned to sum to exactly 1.0 in double would no longer be Rec. 601.`**

## Examples (33)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (6)

```mathematica
In[1]:= ImageData[ColorConvert[Image[{{{1., 0., 0.}, {0., 1., 0.}}}], "Grayscale"]]
Out[1]= {{0.299, 0.587}}

In[2]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[3]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];
```

```mathematica
In[4]:= ColorConvert[rgb, "Grayscale"]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABHUlEQVR42u3dQQrDMAwFUaXYC/sOvv8xmwtkEyjIrt4sU0hLB32ErKbXWusbD4wx4s31OWecfJ+s9/0EUiGAAAJAQF1aa+3xhd77q+u/uk/W9azvQQWIIAJAAAHI6oJ0I7ndnQoQQQSAAAKwWxdUrRvJ6u5UgAgiAAQQgFNmQad3Nbt9fhUggggAAQTg9L0gJ2j2gkQQCCAABNTcC3KCFmZBIggEEAAC7AU5QbMXJIJAAAEgwF6QE7QwCxJBIIAAEOCX8mZNKkAEgQACQICnJpo1qQARBAIIIAD2gurOmlSACCIABBAAz46ueYKmAkQQASCAAHhqYs0TNBUggggAAQTAXlD4N1WIIAJAAAH4o70gsyZ7QSIIBBAAArbkBhyIET1hNe4tAAAAAElFTkSuQmCC)

```mathematica
In[5]:= ImageChannels[ColorConvert[rgb, "Grayscale"]]
Out[5]= 1
```

```mathematica
In[6]:= ColorConvert[sky, "Grayscale"]
Out[6]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAkklEQVR42u3cwQkAIQxFQRX7ryltJRctI4IzJfj4hL3sjIgzaLM8gQAC0GdnplewAAEQwA3AAgRAADcACxAAAT65AVXlFSxAAATwHYAFCIAAbgAWIAACuAFYgAAI4AZgAQIggBuABQiAAG4AFiAAArgBWIAACOAGYAECIIAbgAUIgABuABYgAAL4VwQWIAACvO0CBngvqKaFg9kAAAAASUVORK5CYII=)

### Scope (13)

```mathematica
In[7]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[8]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[9]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[10]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];

In[11]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[12]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[13]:= ColorConvert[chk, "Grayscale"]
Out[13]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3aMQ6EMBAEwV7E/79sXkDgxARUxyeS0m1gzVSrjdba+nkzk++/d6VPAwAAgAAAEAAAAgBAAP7V7W3n2+/7BzhBAAQAgAAAEAAAAgBAB5vsgrILcoIEAIAAABAAAAIAQACyC8rbjl2QEyQAAAQAgAAAEAAAApBdkLcduyAnSAAACAAAAQAgAAAEILugvB3ZBTlBAgBAAAAIAAABACAA2QX5vn+AEyQAAAQAgAAAEAAAApBdUHZBcoIACAAAAQAgAAAEAIAO9QC292S1XLLeOgAAAABJRU5ErkJggg==)

```mathematica
In[14]:= ColorConvert[zone, "Grayscale"]
Out[14]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[15]:= ColorConvert[byte, "Grayscale"]
Out[15]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA4klEQVR42u3YMQqAQAwF0ShCqnS5/1X1AjYWIm7elCkd9jO4dfcZN2RmuL9/3wOfQgABBICAuRxVpUZUkAkCAQSAABWkUlSQCQIBBIAAFeSugkwQCCAABKggdxVkgkAAASBABbmrIBMEAggAASrIXQWZIBBAAAhQQe4qyASBAAJAgApyV0EmCAQQAAJUkLsKMkEggAAQoILcvQATBAIIAAEqyN0LMEEE+AQEEAAVtMz96ff0AkwQASCAAKigNarGvyATBAIIAAEqaGbVqCATBAIIAAEqaGbVqCATBAIIAAE/4QJSnxhav9FdIQAAAABJRU5ErkJggg==)

```mathematica
In[16]:= ColorConvert[vol, "Grayscale"]
Out[16]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[17]:= ColorConvert[rgb, "Gray"]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABHUlEQVR42u3dQQrDMAwFUaXYC/sOvv8xmwtkEyjIrt4sU0hLB32ErKbXWusbD4wx4s31OWecfJ+s9/0EUiGAAAJAQF1aa+3xhd77q+u/uk/W9azvQQWIIAJAAAHI6oJ0I7ndnQoQQQSAAAKwWxdUrRvJ6u5UgAgiAAQQgFNmQad3Nbt9fhUggggAAQTg9L0gJ2j2gkQQCCAABNTcC3KCFmZBIggEEAAC7AU5QbMXJIJAAAEgwF6QE7QwCxJBIIAAEOCX8mZNKkAEgQACQICnJpo1qQARBAIIIAD2gurOmlSACCIABBAAz46ueYKmAkQQASCAAHhqYs0TNBUggggAAQTAXlD4N1WIIAJAAAH4o70gsyZ7QSIIBBAAArbkBhyIET1hNe4tAAAAAElFTkSuQmCC)

```mathematica
In[18]:= ImageChannels[ColorConvert[sky, "Grayscale"]]
Out[18]= 1

In[19]:= ImageDimensions[ColorConvert[rgb, "Grayscale"]]
Out[19]= {16, 16}
```

### Applications (4)

```mathematica
In[20]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[21]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];
```

```mathematica
In[22]:= EdgeDetect[ColorConvert[sky, "Grayscale"]]
Out[22]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAhUlEQVR42u3ZwQ3AIBAEsSFK/y0fXYRIeErA2s+xqknHejwBAAACAEAAAAgAAAEAoO96Z5yCLACAAFzayn+ABQAQAAACAEAAcguSBQAQgNyCZAEABACAAAAQAAACAEAA8h8gCwAgAPkPkAUAEAAAAgBAAAAIAAABACAAAAQAgAAAEIA/twE5oA12++15WwAAAABJRU5ErkJggg==)

```mathematica
In[23]:= Binarize[ColorConvert[rgb, "Grayscale"]]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3YwQ3CQBAEwQaRf8pHBDyNLU11CFday5pXddLPzrn2ed6e+N4AAAAgALt9PMF//nZcgE+QAAAQAAACAEAAAAhAtqBWNh8X4BMkAAAEAIAAABAAAAKQLaiVzccFABAAAAIAQAAACAAAAcgW1Mrm4wIACAAAAQAgAAAEAIAAZAtqZfNxAQAEAIAAABAAAAIAQACyBbWy+bgAAAIAQAAACAAAAQAgAA1vQWubjwsAIAAABACAAAAQAAAC0MAWZPNxAQAEAIAAPLIvVPYctP+7jrcAAAAASUVORK5CYII=)

### Properties & Relations (5)

```mathematica
In[24]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[25]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[26]:= ImageData[ColorConvert[chk, "Grayscale"]] === ImageData[chk]
Out[26]= True

In[27]:= ImageData[ColorConvert[rgb, "Gray"]] === ImageData[ColorConvert[rgb, "Grayscale"]]
Out[27]= True

In[28]:= ImageChannels[ColorConvert[rgb, "Grayscale"]] === 1
Out[28]= True
```

### Neat Examples (2)

```mathematica
In[29]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[30]:= ColorConvert[zone, "Grayscale"]
Out[30]= -Image-
```

![32x32 result](data:image/png;base64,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)

### Applications (3)

Pure red -> its Rec. 601 luminance 0.299

```mathematica
In[31]:= ImageData[ColorConvert[Image[{{{1., 0., 0.}}}], "Grayscale"]]
Out[31]= {{0.299}}
```

Green carries most of the perceived brightness

```mathematica
In[32]:= ImageData[ColorConvert[Image[{{{0., 1., 0.}}}], "Grayscale"]]
Out[32]= {{0.587}}
```

The result is one channel

```mathematica
In[33]:= ImageChannels[ColorConvert[Image[{{{1., 1., 0.}, {0., 0., 1.}}}], "Gray"]]
Out[33]= 1
```

## Implementation notes

**Algorithm.** `builtin_colorconvert` converts an image (plane or `Image3D`) to greyscale.
Only `"Grayscale"` (or `"Gray"`) is accepted: the other colour spaces Mathematica supports
(LAB, HSB, XYZ, …) each carry their own white point and transfer-function decisions, and
accepting the name while doing something approximate would be worse than declining it. The
reduction uses the **Rec. 601** luminance weights `0.299 R + 0.587 G + 0.114 B` (`img_to_grey`
for a plane, `img3_grey_volume` for a volume — one place, so both ranks agree), because the eye
is not equally sensitive across the spectrum: green carries most perceived brightness and blue
almost none, so a plain average would put pure red and pure blue on the same side of a
threshold when perceptually they are far apart.

What is exact is documented honestly. An **already-grey** image is copied through bit for bit.
An image whose three channels are merely **equal** is exact only to within an ulp, and *whether*
depends on the value: those weights sum to `0.9999999999999999` in the order they are applied
but exactly `1.0` in any order beginning with `0.114`, so the final rounding lands on the input
for some values and one ulp below for others. The weights are the standard's and are not
adjusted to compensate — a triple hand-tuned to sum to exactly `1.0` in double would no longer
be Rec. 601.

**Data structures.** One decoded unit buffer in; a fresh single-channel buffer out, wrapped by
`image_build_real` / `image3d_build_real` as a packed `"Real"` image (every image head returns
a packed buffer — `make check-image-packing`).

**Complexity / limits.** `O(pixels)`. Only the greyscale target is implemented.

**Attributes:** `Protected`.

## References

**See also:** [GrayLevel](../../graphics/GrayLevel/), [Protected](../../expression-information/Protected/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`ColorConvert[image, "Grayscale"]` (or `"Gray"`) reduces an image or an `Image3D` to one
channel using the Rec. 601 weights `0.299 R + 0.587 G + 0.114 B` — the same weights every
filter here uses when it needs brightness. The weights are not a mean: green carries most of
the perceived brightness and blue almost none, so a plain average would make a saturated blue
and a saturated green look equally bright.

An already-grey image is returned unchanged, bit for bit. An image whose channels are merely
equal matches the input only to within an ulp, since those weights do not sum to exactly 1 in
binary; the weights are the standard's and are not adjusted to compensate. Only the greyscale
target is supported.
