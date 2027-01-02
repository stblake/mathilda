# HistogramTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HistogramTransform[image, ref]`**

matches the histogram of a reference image, and HistogramTransform\[image, dist\] that of a distribution. HistogramTransform\[image\] equalises the histogram, spreading the brightness distribution toward uniform over 256 bins by mapping each value through the cumulative distribution. The mapping is computed from the LUMINANCE and applied to every channel as a ratio, so hue survives; equalising each channel independently would shift colour, since it removes exactly the imbalance that makes an image warm or cool. A black pixel has no ratio to scale and takes the new luminance in every channel. Alpha passes through.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (4)

```mathematica
In[1]:= dark = Image[Table[N[(i + j)/64], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[2]:= HistogramTransform[dark]
Out[2]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABdElEQVR42u3dOW7DUAwAUX8t1i7d/7TJBcgiKfgd5E3JwnA0IDFADLu11r5eAcMwROPXOI7hfJqmcD7Pczh/v9/hfFmWcL6uazjfti2c7/sezo/jCOfneYbz67rC+X3f4fx5nh/N46eMMggggAAQ8H+Z1E5N7aggJwgEEAACPq2C1E5N7WSvbwOcIAJAAAHoVUFqp6Z2svdjA5wgAkAAAehVQWqnpnay928DnCACQAAB6FVBaqemdrK/1wY4QQSAAALQq4LUTk3tZM/HBjhBBIAAAtCrgtROTe1kz9MGOEEEgAAC0KuC1E5N7WS1aQOcIAJAAAHoVUFqp6Z2sv882gAniAAQQAB6VZDaqamd7FPoNsAJIgAEEIBeFaR2amon+0YCG+AEEQACCECvClI7NbWTfTulDXCCCAABBKBXBamdmtrJfqnEBjhBBIAAAtCrgtROUe0kv1prA5wgAkAAAfgrFaR2flc7rTUb4ASBAAJAwCfxDbAPIb36YSl0AAAAAElFTkSuQmCC)

Nothing in the original is above 0.5; afterwards the range is covered

```mathematica
In[3]:= {Round[Max[Flatten[ImageData[dark]]], 0.01], Round[Max[Flatten[ImageData[HistogramTransform[dark]]]], 0.01], Round[Min[Flatten[ImageData[HistogramTransform[dark]]]], 0.01]}
Out[3]= {0.5, 1.0, 0.0}
```

```mathematica
In[4]:= HistogramTransform[Image[Table[{N[i/32], N[j/32], 0.25}, {i, 1, 16}, {j, 1, 16}], "Real"]]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAADs0lEQVR42u2dy27bMBRESfEhSrIs20GbLlrk//+vCJK4rvsDcxYEUlhFZ5YXhqRoxIuD4SMxxnwPQnGYgqzXRdfHUdaH41nXt1XWw1r077+ddP27rsdt0PUXfd/4Q/9d4XTX932Z9e+fkyzfw5u+TrAeKhtgA2yAZQP+X+UYsnYmahpJA9SLpoLhrikiZ33fvAClxKh/P+hvKG2HADiifw/PORz13xWnAq/0d0fVI8AtyAZYNsAGWI+joAS0k4eqaSFqz2rSWVCZDuB8hOvoLKVum36eqQHFATVtmmrSrJ8/0pebB4AszTs3jwC3IMsG2ADLBuyMgnLQFFSBjmqaoa6pqUB21Gad+dRp7sp8aoFMaQKqgSyoFMiUWobI594TNYVfHgFuQZYNsAGWDdgZBdWo6WUcNEW0RHV9nVYb0JHOfOair1Nbgyk9yJRyAjqqXV9ihuukSdPRFVKfq0eAW5BlA2yAZQN2RkEjZD4T1WGmrEHmswAdzQ0yJaCaCdYR1QarsiGUGYmORv38ETKfkvS3+w4v+sMjwC3IsgE2wLIBO6OgKWhKWSALIqpZcgM60tSxZn2dadR70wrREawjKpD5JHgRtB4pQ+YTbnr9zzvc4N0jwC3IsgE2wLIBO6OgGWbEFsiCDlA/Ah2tVWc+I1DNCplPo534sBJnJjqCzIf2so2Q+RBOvcKLfvMIcAuybIANsGzAzijoEDVdbJAFHZPOfGbIfC6Q+Sxj65oRW4BqxlFfHxKc0IBqSqOTASKsggZqCn105BHgFmQDLBtgA6xHUdARMx/NEWfIfE5wXtAEVHNKsO4IVkfTzNdIO+tr6Zr5KnTuEDz/DSiowouuHgFuQZYNsAGWDdgZBW2QXlzg7OgLZERENWvRmc8hZZjJghkxoBfKdirVgXYKZD5Qxp3vpbPuEeAWZAMsG2ADrEdR0BnWBV1gL9gT1M+wR2wFqjnQTnmgnd4saEQ6ojOoY9epiURBubPuEeAWZAMsG2ADrEdR0BNQ0JdIFFS6sqDjkGGdT+6jIMhwGtRHzHyGrr1j4ZNOQUweAW5Blg2wAZYN+FcoaOikIKCddejMgoa+LIhmxCgLovN/wu3ehzug2PmlewS4BdkAywbYAOtRFPQMe8S+4kxZHwUdgV4WpCD9TWTYyR4+4FTmn9e+BTq9U1aAO+fz59CR5RZkAywbYAOsv05BgbKgAhSkceEEe8pWqGf6j1vXj74Dd147N2X1UlD6HDo6nTwC3IIsG2ADLBuwK/0B7o5JyKtrbFUAAAAASUVORK5CYII=)

### Properties & Relations (4)

```mathematica
In[5]:= dark = Image[Table[N[(i + j)/64], {i, 1, 16}, {j, 1, 16}], "Real"];
```

Monotone: equalisation is a cumulative distribution, so it cannot reorder pixels

```mathematica
In[6]:= Module[{d = ImageData[HistogramTransform[dark]]}, d[[1, 1]] <= d[[8, 8]] && d[[8, 8]] <= d[[16, 16]]]
Out[6]= True
```

```mathematica
In[7]:= ImageDimensions[HistogramTransform[dark]] === ImageDimensions[dark]
Out[7]= True
```

An already-spread image is near a fixed point, which is what "toward uniform" means

```mathematica
In[8]:= Module[{a = HistogramTransform[dark]}, Max[Abs[Flatten[ImageData[HistogramTransform[a]] - ImageData[a]]]] < 0.2]
Out[8]= True
```

### Applications (3)

```mathematica
In[9]:= ImageDimensions[HistogramTransform[Image[{{0.1, 0.5}, {0.5, 0.9}}]]]
Out[9]= {2, 2}

In[10]:= ImageType[HistogramTransform[Image[{{0.1, 0.5}, {0.5, 0.9}}]]]
Out[10]= "Real"

In[11]:= ImageChannels[HistogramTransform[Image[{{0.2, 0.4, 0.6, 0.8}}]]]
Out[11]= 1
```

## Algorithm

imagecolor.c -- ColorReplace, ColorQuantize and HistogramTransform.

Three heads that act on an image's COLOURS rather than its geometry, and they share the one thing that makes such operations awkward: a decision made per pixel needs a global view first. Replacing a colour needs a distance rule, quantising needs a palette derived from every pixel, and equalising needs the whole distribution. So each of these makes a pass to gather, then a pass to write — which is why none of them fits the filter machinery in imagefilter.c.

## Implementation notes

**Algorithm.** `builtin_histogramtransform` equalises the histogram, spreading
the brightness distribution toward uniform over 256 bins (`HT_BINS`). It builds
the histogram of the **luminance** (Rec. 601 `luma` for a colour image, the
single channel otherwise), accumulates it into a cumulative distribution `cdf`
normalised to `[0, 1]`, and remaps each pixel's luminance `l` to `nl = cdf[bin]`.
The new luminance is applied to every channel **as a ratio** `f = nl / l`, so hue
survives — equalising each channel independently is the other obvious choice and
it shifts colour, because it removes exactly the imbalance that makes an image
warm or cool. A black pixel (`l <= 1e-9`) has no ratio to scale and takes the new
luminance `nl` in every channel, which is grey — the only hue-free answer
available — and each channel is clamped to `[0, 1]`. An alpha channel passes
through unchanged.

**Data structures.** A fixed 256-element `size_t` histogram and `double` CDF on
the stack; one flat unit-scale pixel buffer (`image_load`) and one output buffer
of the same shape. Two passes over the pixels — one to build the histogram, one
to remap. The result is a `"Real"` image.

**Complexity / limits.** `O(n + bins)`, `n = width · height · channels`, bins
fixed at 256. Operates on a plane; the mapping is derived once from the global
luminance distribution and applied to every pixel.

- `Protected`. Each value is mapped through the cumulative distribution over 256 bins, spreading
  the histogram toward uniform.
- The mapping is computed from the **luminance** and applied to every channel as a ratio, so hue
  survives. Equalising each channel independently would shift colour — it removes exactly the
  imbalance that makes an image warm or cool.
- A black pixel has no ratio to scale and takes the new luminance in every channel.
- **Monotone**: a cumulative distribution can never reorder two pixels.
- Alpha passes through.

**Attributes:** `Protected`.

## References

**See also:** [Image3D](../../image-processing/Image3D/), [Protected](../../expression-information/Protected/)

- R. C. Gonzalez and R. E. Woods, *Digital Image Processing*, 3rd ed. (Pearson, 2008), §3.3 (histogram equalization).
- Source: [`src/imagecolor.c`](https://github.com/stblake/mathilda/blob/main/src/imagecolor.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`HistogramTransform[image]` equalises the histogram, spreading the brightness
distribution toward uniform over 256 bins by mapping each value through the
cumulative distribution.

The mapping is computed from the **luminance** and applied to every channel as a
ratio, so hue survives — equalising each channel independently would shift
colour, since it removes exactly the imbalance that makes an image warm or cool.
A black pixel has no ratio to scale and takes the new luminance in every channel.
An alpha channel passes through.
