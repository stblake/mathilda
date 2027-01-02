# ImageCrop

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ImageCrop[image, {w, h}]`**

crops to w x h about the centre, any odd remainder going to the right and bottom -- the same floor-division convention the kernel centres use, which is what makes ImageCrop\[ImagePad\[image, m\], ImageDimensions\[image\]\] exactly the original image. A crop may not enlarge. ImageCrop\[image\] instead TRIMS A UNIFORM BORDER, asking how much of the frame carries no information; the border colour is read from a corner rather than assumed black, since a scanned page's margin is white. An entirely uniform image comes back unchanged, there being no content to keep and a zero-sized image not being one.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Without a size a uniform border is removed

```mathematica
In[1]:= img = Image[{{0., 0., 0., 0.}, {0., 0.5, 1., 0.}, {0., 0., 0., 0.}}]; ImageData[ImageCrop[img]]
Out[1]= {{0.5, 1.0}}
```

The border can have any colour; here it is white

```mathematica
In[2]:= ImageData[ImageCrop[Image[{{1., 1., 1.}, {1., 0.2, 1.}, {1., 1., 1.}}]]]
Out[2]= {{0.2}}
```

A size {width, height} keeps the middle

```mathematica
In[3]:= ImageData[ImageCrop[img, {2, 1}]]
Out[3]= {{0.5, 1.0}}
```

An odd remainder is taken from the right

```mathematica
In[4]:= grid = Image[{{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}, {0.7, 0.8, 0.9}}]; ImageData[ImageCrop[grid, {2, 3}]]
Out[4]= {{0.1, 0.2}, {0.4, 0.5}, {0.7, 0.8}}
```

Take the columns away on the left

```mathematica
In[5]:= ImageData[ImageCrop[grid, {2, 2}, Left]]
Out[5]= {{0.2, 0.3}, {0.5, 0.6}}
```

One side for each direction

```mathematica
In[6]:= ImageData[ImageCrop[grid, {2, 2}, {Right, Top}]]
Out[6]= {{0.4, 0.5}, {0.7, 0.8}}
```

A uniform image has no content to keep and comes back unchanged

```mathematica
In[7]:= ImageDimensions[ImageCrop[Image[{{0.5, 0.5}, {0.5, 0.5}}]]]
Out[7]= {2, 2}
```

Cropping undoes padding

```mathematica
In[8]:= ImageCrop[ImagePad[grid, 4], ImageDimensions[grid]] == grid
Out[8]= True
```

Application: a square from a wider picture

```mathematica
In[9]:= ImageDimensions[ImageCrop[RandomImage[1, {7, 5}], {5, 5}]]
Out[9]= {5, 5}
```

## Implementation notes

**Algorithm.** `builtin_imagecrop` first finds a window and then copies it.

- With a size `{w, h}` the window starts at `(W - w)/2` and `(H - h)/2`, rounded down, so an odd remainder is removed at the right and bottom. A third argument moves the window to one side: `Left` keeps the right part, `Top` keeps the lower part.
- Without a size `border_trim` moves each of the four sides inward while its whole row or column equals the top left pixel. An image of one colour is returned unchanged.

A volume (`Image3D`) accepts only a size with three numbers (`crop3_run`).

**Data structures.** The image is decoded to a `double` buffer. The result is built by `build_as`, which takes the input image as its model.

**Complexity / limits.** Linear in the number of pixels kept, plus the rows and columns examined when trimming. Sizes must be positive integers not larger than the image; otherwise the call stays unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ImagePad](../../image-processing/ImagePad/), [Image3D](../../image-processing/Image3D/), [ImageConvolve](../../image-processing/ImageConvolve/)

- Source: [`src/imagegeom.c`](https://github.com/stblake/mathilda/blob/main/src/imagegeom.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`ImageCrop[image]` removes rows and columns at the border that have one uniform colour. The colour is read from the top left pixel.

`ImageCrop[image, {w, h}]` cuts to `w` by `h` pixels. By default the middle is kept. A third argument `Left`, `Right`, `Top`, `Bottom` or `Center`, or a pair of these, names the side where pixels are removed. The size may not be larger than the image; use `ImagePad` to enlarge.

See also: `ImagePad`, `ImageResize`.
