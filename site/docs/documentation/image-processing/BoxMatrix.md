# BoxMatrix

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BoxMatrix[r]`**

gives a (2r+1) x (2r+1) matrix of 1s; BoxMatrix\[{r1, r2}\] a (2 r1 + 1) x (2 r2 + 1) one. It is NOT normalised, matching Mathematica, so ImageConvolve\[image, BoxMatrix\[1\]\] is nine times too bright; the normalised version is a mean filter. Kept faithful rather than helpfully rescaled, since a caller using BoxMatrix in arithmetic needs the ones.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (1)

```mathematica
In[1]:= BoxMatrix[1]
Out[1]= {{1, 1, 1}, {1, 1, 1}, {1, 1, 1}}
```

### Applications (9)

Radius 1: a 3 by 3 matrix of ones

```mathematica
In[2]:= BoxMatrix[1]
Out[2]= {{1, 1, 1}, {1, 1, 1}, {1, 1, 1}}
```

Radius 0 is a single 1

```mathematica
In[3]:= BoxMatrix[0]
Out[3]= {{1}}
```

One radius for the rows and one for the columns

```mathematica
In[4]:= BoxMatrix[{1, 2}]
Out[4]= {{1, 1, 1, 1, 1}, {1, 1, 1, 1, 1}, {1, 1, 1, 1, 1}}
```

The box in the middle of a 5 by 5 matrix of zeros

```mathematica
In[5]:= BoxMatrix[1, 5]
Out[5]= {{0, 0, 0, 0, 0}, {0, 1, 1, 1, 0}, {0, 1, 1, 1, 0}, {0, 1, 1, 1, 0}, {0, 0, 0, 0, 0}}
```

A rectangular matrix around the box

```mathematica
In[6]:= BoxMatrix[1, {3, 7}]
Out[6]= {{0, 0, 1, 1, 1, 0, 0}, {0, 0, 1, 1, 1, 0, 0}, {0, 0, 1, 1, 1, 0, 0}}
```

Always 2 r + 1 in each direction

```mathematica
In[7]:= Dimensions[BoxMatrix[4]]
Out[7]= {9, 9}
```

The sum of the entries, 25 here: the matrix is not normalized

```mathematica
In[8]:= Total[BoxMatrix[2], 2]
Out[8]= 25
```

As the shape of a dilation: the pixel grows to a square

```mathematica
In[9]:= img = Image[{{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}]; ImageData[Dilation[img, BoxMatrix[1]]]
Out[9]= {{1.0, 1.0, 1.0, 0.0}, {1.0, 1.0, 1.0, 0.0}, {1.0, 1.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0}}
```

Divided by the number of ones it is a moving average

```mathematica
In[10]:= ListConvolve[BoxMatrix[1]/9, {{1, 2, 3, 4}, {5, 6, 7, 8}, {9, 10, 11, 12}}]
Out[10]= {{6, 7}}
```

## Implementation notes

**Algorithm.** `builtin_boxmatrix` reads the radius or pair of radii with `matrix_radii`. The box has `2 r1 + 1` rows and `2 r2 + 1` columns. Without a second argument the result has this size. With one, the result has the requested size, the box is centered in it, and each entry is 1 inside the box and 0 outside. If the requested size is smaller than the box, the box is cut.

Centering needs an equal margin on both sides, so the call stays unevaluated when the parity of the requested size differs from that of the box.

**Data structures.** A byte array is filled first and turned into a `List` of rows of integers by `matrix_from_buf`. The result is an ordinary integer matrix, not an image.

**Complexity / limits.** Linear in the number of entries. Radii must be nonnegative integers. There is no normalization and there are no options. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`BoxMatrix[r]` is a square matrix of ones with side `2 r + 1`. `BoxMatrix[{r1, r2}]` uses different radii for rows and columns, and a second argument `w` or `{w1, w2}` gives the size of the whole matrix, with zeros outside the box. The size must have the same parity as the box, so it must be odd.

The matrix is not normalized. As a convolution kernel `BoxMatrix[1]` makes an image nine times brighter; divide by the sum, or use `MeanFilter`, for an average. For `Dilation`, `Erosion`, `Opening` and `Closing` only the positions of the ones matter.

See also: `GaussianMatrix`, `MeanFilter`, `ConstantArray`.
