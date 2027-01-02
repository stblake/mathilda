### Worked examples

```mathematica
In[1]:= edge = Image[{{0., 0., 1., 1.}, {0., 0., 1., 1.}, {0., 0., 1., 1.}}]; ImageData[GradientFilter[edge]]  (* A vertical step: the response is on both sides of the edge *)
In[2]:= ImageData[GradientFilter[Image[{{0.5, 0.5}, {0.5, 0.5}}]]]  (* A constant image has no gradient *)
In[3]:= ImageDimensions[GradientFilter[edge]]  (* The size does not change *)
In[4]:= ramp = Table[N[j/10], {i, 5}, {j, 5}]; GradientFilter[ramp][[3]]  (* A matrix gives a matrix; inside a ramp the response is its slope *)
```

```mathematica
In[1]:= line = UnitStep[Range[9] - 5.]; Chop[GradientFilter[{line, line, line}, 2][[2]]]  (* Radius 2: derivatives of a Gaussian, a wider and smoother response *)
In[2]:= Chop[GradientFilter[{line, line, line}, {2, 0.5}][[2]]]  (* Radius 2 with standard deviation 0.5 *)
```

```mathematica
In[1]:= rows = Table[UnitStep[i - 3.], {i, 5}, {j, 5}]; GradientFilter[Transpose[rows]] == Transpose[GradientFilter[rows]]  (* Horizontal and vertical edges are treated alike *)
In[2]:= ImageChannels[GradientFilter[Image[{{{1., 0., 0.}, {0., 0., 1.}}, {{1., 0., 0.}, {0., 0., 1.}}}]]]  (* A colour image is first reduced to brightness, so the result has one channel *)
In[3]:= ImageData[Binarize[GradientFilter[edge], 0.3]]  (* Application: mark the pixels next to an edge *)
```

### Notes

`GradientFilter[image]` gives the length of the brightness gradient, `Sqrt[dx^2 + dy^2]`, at each pixel. It is large at edges and zero in flat areas, and does not depend on the direction of the edge.

`GradientFilter[image, r]` uses derivatives of a Gaussian with radius `r` and standard deviation `r/2`, which suppresses noise. `GradientFilter[image, {r, s}]` sets the standard deviation `s`. `r` must be a positive integer.

The first argument can also be a vector or a matrix of numbers; the result then has the same shape. Pixels outside the image are taken equal to the nearest edge pixel.

See also: `DerivativeFilter`, `EdgeDetect`, `GaussianFilter`.
