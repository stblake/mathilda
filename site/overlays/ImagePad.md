### Worked examples

```mathematica
In[1]:= ImageData[ImagePad[Image[{{0.5}}], 1]]  (* One pixel on every side, filled with 0 *)
In[2]:= ImageData[ImagePad[Image[{{0.5}}], 1, 0.9]]  (* Another fill value *)
In[3]:= ImageData[ImagePad[Image[{{0.5}}], {{1, 2}, {0, 1}}]]  (* Amounts for {{left, right}, {bottom, top}} *)
```

```mathematica
In[1]:= row = Image[{{0.1, 0.2, 0.3}}]; ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Fixed"]]  (* Repeat the edge pixel *)
In[2]:= ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Periodic"]]  (* Repeat the whole image *)
In[3]:= ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Reflected"]]  (* Mirror, without repeating the edge pixel *)
In[4]:= ImageData[ImagePad[row, {{2, 2}, {0, 0}}, "Reversed"]]  (* Mirror, with the edge pixel repeated *)
In[5]:= ImageData[ImagePad[Image[{{{0., 0., 1.}}}], {{1, 0}, {0, 0}}, Red]]  (* A colour for a colour image *)
```

```mathematica
In[1]:= ImageData[ImagePad[Image[{{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}, {0.7, 0.8, 0.9}}], -1]]  (* A negative amount crops *)
In[2]:= ImageDimensions[ImagePad[RandomImage[1, {30, 20}], {{0, 0}, {5, 5}}]]  (* Application: bars above and below to make a picture square *)
```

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
