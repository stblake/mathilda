# GradientFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GradientFilter[image]`**

gives the gradient magnitude Sqrt\[dx^2 + dy^2\], using the normalised Sobel derivatives of DerivativeFilter. GradientFilter\[image, r\] and GradientFilter\[image, {r, sigma}\] use the derivatives of a Gaussian of pixel radius r (standard deviation sigma, default r/2), normalised so a ramp of slope s gives s. The magnitude rather than |dx| + |dy| because it is ROTATION INVARIANT: an edge at 45 degrees reports the same strength as one at 0, where the absolute sum would report it sqrt(2) times stronger and so bias every downstream threshold by orientation. A colour image is reduced to luminance first and differentiated once, rather than differentiated per channel and combined by some arbitrary rule.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (1)

```mathematica
In[1]:= ImageData[GradientFilter[Image[{{0., 0., 1., 1.}, {0., 0., 1., 1.}}]]]
Out[1]= {{0.0, 0.5, 0.5, 0.0}, {0.0, 0.5, 0.5, 0.0}}
```

### Applications (9)

A vertical step: the response is on both sides of the edge

```mathematica
In[2]:= edge = Image[{{0., 0., 1., 1.}, {0., 0., 1., 1.}, {0., 0., 1., 1.}}]; ImageData[GradientFilter[edge]]
Out[2]= {{0.0, 0.5, 0.5, 0.0}, {0.0, 0.5, 0.5, 0.0}, {0.0, 0.5, 0.5, 0.0}}
```

A constant image has no gradient

```mathematica
In[3]:= ImageData[GradientFilter[Image[{{0.5, 0.5}, {0.5, 0.5}}]]]
Out[3]= {{0.0, 0.0}, {0.0, 0.0}}
```

The size does not change

```mathematica
In[4]:= ImageDimensions[GradientFilter[edge]]
Out[4]= {4, 3}
```

A matrix gives a matrix; inside a ramp the response is its slope

```mathematica
In[5]:= ramp = Table[N[j/10], {i, 5}, {j, 5}]; GradientFilter[ramp][[3]]
Out[5]= {0.05, 0.1, 0.1, 0.1, 0.05}
```

Radius 2: derivatives of a Gaussian, a wider and smoother response

```mathematica
In[6]:= line = UnitStep[Range[9] - 5.]; Chop[GradientFilter[{line, line, line}, 2][[2]]]
Out[6]= {0, 0, 0.117901, 0.382099, 0.382099, 0.117901, 0, 0, 0}
```

Radius 2 with standard deviation 0.5

```mathematica
In[7]:= Chop[GradientFilter[{line, line, line}, {2, 0.5}][[2]]]
Out[7]= {0, 0, 0.00245442, 0.497546, 0.497546, 0.00245442, 0, 0, 0}
```

Horizontal and vertical edges are treated alike

```mathematica
In[8]:= rows = Table[UnitStep[i - 3.], {i, 5}, {j, 5}]; GradientFilter[Transpose[rows]] == Transpose[GradientFilter[rows]]
Out[8]= True
```

A colour image is first reduced to brightness, so the result has one channel

```mathematica
In[9]:= ImageChannels[GradientFilter[Image[{{{1., 0., 0.}, {0., 0., 1.}}, {{1., 0., 0.}, {0., 0., 1.}}}]]]
Out[9]= 1
```

Application: mark the pixels next to an edge

```mathematica
In[10]:= ImageData[Binarize[GradientFilter[edge], 0.3]]
Out[10]= {{0.0, 1.0, 1.0, 0.0}, {0.0, 1.0, 1.0, 0.0}, {0.0, 1.0, 1.0, 0.0}}
```

## Implementation notes

**Algorithm.** `builtin_filter_data` is called first. If the argument is a list of numbers, it wraps it as a one-channel `"Real"` image, applies the filter and unwraps the result.

`builtin_gradientfilter` reduces colour to luminance (`img_grey_plane`) and convolves it with two kernels, one for each direction. With no radius these are the normalized Sobel kernels of `DerivativeFilter` (`deriv_kernel`). With a radius they are derivatives of a Gaussian (`gauss_deriv_kernels`), with standard deviation `r/2` unless one is given. The result at each pixel is the square root of the sum of the two squares.

A volume (`Image3D`) without a radius goes to `gradient3_run`, which uses three derivatives.

**Data structures.** One `double` buffer for the brightness and two for the derivatives. The result is a one-channel `"Real"` image on a packed buffer.

**Complexity / limits.** Linear in the number of pixels for a fixed kernel. The border is extended by repeating the edge pixel. The radius must be an integer from 1 to 1024; a volume with a radius stays unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [DerivativeFilter](../../image-processing/DerivativeFilter/), [GaussianFilter](../../image-processing/GaussianFilter/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`GradientFilter[image]` gives the length of the brightness gradient, `Sqrt[dx^2 + dy^2]`, at each pixel. It is large at edges and zero in flat areas, and does not depend on the direction of the edge.

`GradientFilter[image, r]` uses derivatives of a Gaussian with radius `r` and standard deviation `r/2`, which suppresses noise. `GradientFilter[image, {r, s}]` sets the standard deviation `s`. `r` must be a positive integer.

The first argument can also be a vector or a matrix of numbers; the result then has the same shape. Pixels outside the image are taken equal to the nearest edge pixel.

See also: `DerivativeFilter`, `EdgeDetect`, `GaussianFilter`.
