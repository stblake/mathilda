# ChessboardDistance

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ChessboardDistance`**

is a setting of DistanceFunction for image functions such as DistanceTransform: the largest coordinate difference, Max\[Abs\[u - v\]\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Distance to the background when a diagonal step costs 1

```mathematica
In[1]:= blob = Image[{{0, 0, 0, 0, 0}, {0, 1, 1, 1, 0}, {0, 1, 1, 1, 0}, {0, 1, 1, 1, 0}, {0, 0, 0, 0, 0}}]; ImageData[DistanceTransform[blob, DistanceFunction -> ChessboardDistance]]
Out[1]= {{0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 1.0, 1.0, 0.0}, {0.0, 1.0, 2.0, 1.0, 0.0}, {0.0, 1.0, 1.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0}}
```

King moves from the one background pixel: the larger of the two coordinate differences

```mathematica
In[2]:= corner = Image[{{0, 1, 1}, {1, 1, 1}, {1, 1, 1}}]; ImageData[DistanceTransform[corner, DistanceFunction -> ChessboardDistance]]
Out[2]= {{0.0, 1.0, 2.0}, {1.0, 1.0, 2.0}, {2.0, 2.0, 2.0}}
```

The metric itself: one king move to each neighbour of the centre

```mathematica
In[3]:= Table[Max[Abs[{i, j} - {2, 2}]], {i, 3}, {j, 3}]
Out[3]= {{1, 1, 1}, {1, 0, 1}, {1, 1, 1}}
```

For comparison, the sum of the two differences

```mathematica
In[4]:= ImageData[DistanceTransform[corner, DistanceFunction -> ManhattanDistance]]
Out[4]= {{0.0, 1.0, 2.0}, {1.0, 2.0, 3.0}, {2.0, 3.0, 4.0}}
```

In ImageCorrelate: the largest difference between the neighbourhood and the kernel

```mathematica
In[5]:= ImageData[ImageCorrelate[Image[{{0., 0.2, 0.9}}, "Real"], {{0.2}}, ChessboardDistance]]
Out[5]= {{0.2, 0.0, 0.7}}
```

## Implementation notes

**What it is.** A symbol used as a setting. It has no evaluation rule; its attribute `Protected` is set in `src/attr.c` and its usage text in `src/info_symbols.c`.

**Where it is read.** `builtin_distancetransform` accepts it for `DistanceFunction`. It then runs `dt_chamfer` with cost 1 for both straight and diagonal steps: one pass over the image from the top left and one from the bottom right. For this metric the two passes give the exact distance. It works for plane images only, not for volumes.

`builtin_imagecorrelate` accepts it as the third argument and computes, at each pixel, the largest absolute difference between the neighbourhood and the kernel.

**Limits.** No other function in the kernel gives the name a meaning.

**Attributes:** `Protected`.

## References

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)

## Notes & additional examples

### Notes

`ChessboardDistance` names the metric `Max[Abs[u - v]]`, the number of moves a chess king needs between two squares. It is a setting, not a function: `ChessboardDistance[u, v]` stays unevaluated. Use `Max[Abs[u - v]]` to compute the distance of two vectors.

It is accepted by `DistanceTransform` as the value of `DistanceFunction`, and by `ImageCorrelate` as the third argument. See also: `ManhattanDistance`, `EuclideanDistance`.
