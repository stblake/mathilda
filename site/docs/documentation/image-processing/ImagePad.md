# ImagePad

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ImagePad[image, m]`**

pads m pixels on every side; ImagePad\[image, {{left, right}, {bottom, top}}\] pads each side separately, in Mathematica's VISUAL order -- so \`top\` adds rows at the start of the data, since row 1 is the top of the image. Negative amounts crop, but may not erase the image. ImagePad\[image, m, v\] fills with the value v (default 0), or a colour (RGBColor, GrayLevel or a channel list); "Periodic" wraps around and "Reversed" mirrors repeating the edge pixel; ImagePad\[image, m, "Fixed"\] replicates the edge pixel, the same boundary rule the filters use, so padding then filtering composes with it; ImagePad\[image, m, "Reflected"\] mirrors WITHOUT repeating the edge -- {1,2,3} padded by 1 gives {2,1,2,3,2}, not {1,1,2,3,3}, because doubling the edge sample biases any later average toward the border. Reflection uses a period of 2n-2, so padding deeper than the image still works.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

One pixel on every side, filled with 0

```mathematica
In[1]:= ImageData[ImagePad[Image[{{0.5}}], 1]]
Out[1]= {{0.0, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, 0.0}}
```

Another fill value

```mathematica
In[2]:= ImageData[ImagePad[Image[{{0.5}}], 1, 0.9]]
Out[2]= {{0.9, 0.9, 0.9}, {0.9, 0.5, 0.9}, {0.9, 0.9, 0.9}}
```

Amounts for {{left, right}, {bottom, top}}

```mathematica
In[3]:= ImageData[ImagePad[Image[{{0.5}}], {{1, 2}, {0, 1}}]]
Out[3]= {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.5, 0.0, 0.0}}
```

Repeat the edge pixel

```mathematica
In[4]:= row = Image[{{0.1, 0.2, 0.3}}]; ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Fixed"]]
Out[4]= {{0.1, 0.1, 0.1, 0.2, 0.3, 0.3, 0.3}}
```

Repeat the whole image

```mathematica
In[5]:= ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Periodic"]]
Out[5]= {{0.2, 0.3, 0.1, 0.2, 0.3, 0.1, 0.2}}
```

Mirror, without repeating the edge pixel

```mathematica
In[6]:= ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Reflected"]]
Out[6]= {{0.3, 0.2, 0.1, 0.2, 0.3, 0.2, 0.1}}
```

Mirror, with the edge pixel repeated

```mathematica
In[7]:= ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Reversed"]]
Out[7]= {{0.2, 0.1, 0.1, 0.2, 0.3, 0.3, 0.2}}
```

A colour for a colour image

```mathematica
In[8]:= ImageData[ImagePad[Image[{{{0., 0., 1.}}}], {{1, 0}, {0, 0}}, Red]]
Out[8]= {{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}}}
```

A negative amount crops

```mathematica
In[9]:= ImageData[ImagePad[Image[{{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}, {0.7, 0.8, 0.9}}], -1]]
Out[9]= {{0.5}}
```

Application: bars above and below to make a picture square

```mathematica
In[10]:= ImageDimensions[ImagePad[RandomImage[1, {30, 20}], {{0, 0}, {5, 5}}]]
Out[10]= {30, 30}
```

## Implementation notes

**Algorithm.** `builtin_imagepad` reads the amounts, computes the new size and fills the new buffer. For a constant filling the whole buffer is set to the value or colour first. Then each row of the old image is copied as one block to its place. For the other fillings only the pixels of the frame are computed one by one: `pad_src_index` maps a position outside the image to the source pixel, by clamping (`"Fixed"`), by the remainder modulo `n` (`"Periodic"`), or by mirroring with period `2n-2` (`"Reflected"`) or `2n` (`"Reversed"`). The padding can therefore be deeper than the image.

A colour used on a one-channel image is reduced to its luminance.

A volume (`Image3D`) goes to `pad3_run`, with the same fillings except colours.

**Data structures.** One `double` buffer for the source and one for the result, which `build_as` turns into an image modelled on the input.

**Complexity / limits.** Linear in the number of output pixels. Amounts must be integers, and the result must keep at least one pixel in each direction. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ImageCrop](../../image-processing/ImageCrop/), [Image3D](../../image-processing/Image3D/), [ImageConvolve](../../image-processing/ImageConvolve/)

- Source: [`src/imagegeom.c`](https://github.com/stblake/mathilda/blob/main/src/imagegeom.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`ImagePad[image, m]` adds `m` pixels on every side, and `ImagePad[image, {{left, right}, {bottom, top}}]` gives each side its own amount. Negative amounts remove pixels but may not remove the whole image.

The third argument is the filling:

| filling | pixels outside the image |
|---|---|
| a number (default 0) | this value |
| `RGBColor`, `GrayLevel` or a list with one number per channel | this colour |
| `"Fixed"` | the nearest edge pixel |
| `"Periodic"` | the image repeated |
| `"Reflected"` | the image mirrored at the edge pixel, which is not repeated |
| `"Reversed"` | the image mirrored at its border, so the edge pixel is repeated |

See also: `ImageCrop`, `ArrayPad`, `ImageResize`.
