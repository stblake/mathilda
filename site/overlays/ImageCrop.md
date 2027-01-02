### Worked examples

```mathematica
In[1]:= img = Image[{{0., 0., 0., 0.}, {0., 0.5, 1., 0.}, {0., 0., 0., 0.}}]; ImageData[ImageCrop[img]]  (* Without a size a uniform border is removed *)
In[2]:= ImageData[ImageCrop[Image[{{1., 1., 1.}, {1., 0.2, 1.}, {1., 1., 1.}}]]]  (* The border can have any colour; here it is white *)
In[3]:= ImageData[ImageCrop[img, {2, 1}]]  (* A size {width, height} keeps the middle *)
In[4]:= grid = Image[{{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}, {0.7, 0.8, 0.9}}]; ImageData[ImageCrop[grid, {2, 3}]]  (* An odd remainder is taken from the right *)
```

```mathematica
In[1]:= ImageData[ImageCrop[grid, {2, 2}, Left]]  (* Take the columns away on the left *)
In[2]:= ImageData[ImageCrop[grid, {2, 2}, {Right, Top}]]  (* One side for each direction *)
In[3]:= ImageDimensions[ImageCrop[Image[{{0.5, 0.5}, {0.5, 0.5}}]]]  (* A uniform image has no content to keep and comes back unchanged *)
In[4]:= ImageCrop[ImagePad[grid, 4], ImageDimensions[grid]] == grid  (* Cropping undoes padding *)
In[5]:= ImageDimensions[ImageCrop[RandomImage[1, {7, 5}], {5, 5}]]  (* Application: a square from a wider picture *)
```

### Notes

`ImageCrop[image]` removes rows and columns at the border that have one uniform colour. The colour is read from the top left pixel.

`ImageCrop[image, {w, h}]` cuts to `w` by `h` pixels. By default the middle is kept. A third argument `Left`, `Right`, `Top`, `Bottom` or `Center`, or a pair of these, names the side where pixels are removed. The size may not be larger than the image; use `ImagePad` to enlarge.

See also: `ImagePad`, `ImageResize`.
