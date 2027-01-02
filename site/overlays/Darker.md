### Worked examples

```mathematica
In[1]:= Darker[Red]  (* one third of the way to black *)
In[1]:= Darker[Green, 1/2]  (* choose the fraction *)
In[1]:= {Darker[Orange, 0], Darker[Orange, 1]}  (* the two ends: unchanged, and black *)
```

```mathematica
In[1]:= Darker[GrayLevel[3/4], 1/3]  (* 3/4 (1 - 1/3) *)
In[1]:= Darker[Hue[1/3, 1, 1], 1/4]  (* only the brightness changes *)
In[1]:= Darker[RGBColor[1, 1, 0, 1/2], 1/2]  (* the opacity is not changed *)
In[1]:= Darker[{Red, {Green, Blue}}, 1/2]  (* nested lists keep their shape *)
```

```mathematica
In[1]:= Darker[Red, -1]  (* a fraction outside 0 to 1 stays unevaluated *)
In[1]:= Darker[Lighter[RGBColor[0, 0, 1], 1/2], 1/2]  (* not the inverse of Lighter: some white remains *)
In[1]:= Graphics[{Lighter[Green, 0.3], Disk[{0, 0}, 1], Darker[Green, 0.5], Thick, Circle[{0, 0}, 1]}]  (* a shape with an outline in a darker shade *)
In[1]:= Plot[{x, x^2, x^3}, {x, 0, 1}, PlotStyle -> {Blue, Darker[Blue, 0.4], Darker[Blue, 0.8]}]  (* shades of one colour *)
```

### Notes

`Darker[c]` blends the colour `c` with black, and `Darker[c, f]` sets the share `f` of black, a real
number from 0 to 1 (default 1/3). It works on `RGBColor`, `GrayLevel`, `Hue` and `CMYKColor`, returns
the same kind of colour, and maps over lists.

For `RGBColor` the result is every channel times `1 - f`. `Darker` does not undo `Lighter`, because the
two blend with different end colours.
