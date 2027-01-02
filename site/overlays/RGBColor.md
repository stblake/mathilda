### Worked examples

```mathematica
In[1]:= RGBColor[1, 0.5, 0]  (* a colour stays as written *)
In[1]:= Red  (* the named colours are stored as RGBColor values *)
```

```mathematica
In[1]:= RGBColor[{0.2, 0.4, 0.8}]  (* a list of channels is accepted *)
In[1]:= RGBColor["#ff8000"]  (* six hex digits, two for each channel *)
In[1]:= RGBColor["#f80"]  (* three hex digits: each digit is doubled *)
In[1]:= RGBColor["#ff800080"]  (* eight digits add an opacity *)
```

```mathematica
In[1]:= RGBColor["orange"]  (* a string that is not a hex code stays unevaluated *)
In[1]:= Lighter[RGBColor[1/2, 0, 0], 1/2]  (* half way to white, in exact arithmetic *)
```

```mathematica
In[1]:= Graphics[{RGBColor[0.9, 0.3, 0.1], Disk[{0, 0}, 1], RGBColor[0.1, 0.4, 0.8], Disk[{1.5, 0}, 1]}]  (* each colour applies to the shapes after it *)
In[1]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {RGBColor["#d62728"], RGBColor["#1f77b4"]}]  (* hex colours as plot styles *)
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, ColorFunction -> Function[{x, y}, RGBColor[y, 0.2, 1 - y]]]  (* colour computed from the scaled height *)
```

### Notes

`RGBColor[r, g, b]` gives the red, green and blue channels as numbers from 0 to 1.
`RGBColor[r, g, b, a]` adds an opacity `a`, where 0 is transparent and 1 is opaque.
Keep the channels inside 0 to 1: the function does not clip them.

- The list form `RGBColor[{r, g, b}]` and the hex strings `"#RGB"`, `"#RGBA"`, `"#RRGGBB"` and `"#RRGGBBAA"` rewrite to the plain channel form.
- A colour is a directive. Inside a list it applies to the primitives after it, up to the end of that list.
- `Lighter` and `Darker` compute related colours. `GrayLevel` and `Hue` are the other colour heads.
