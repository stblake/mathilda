### Worked examples

```mathematica
In[1]:= BoxMatrix[1]  (* Radius 1: a 3 by 3 matrix of ones *)
In[2]:= BoxMatrix[0]  (* Radius 0 is a single 1 *)
In[3]:= BoxMatrix[{1, 2}]  (* One radius for the rows and one for the columns *)
In[4]:= BoxMatrix[1, 5]  (* The box in the middle of a 5 by 5 matrix of zeros *)
In[5]:= BoxMatrix[1, {3, 7}]  (* A rectangular matrix around the box *)
In[6]:= Dimensions[BoxMatrix[4]]  (* Always 2 r + 1 in each direction *)
```

```mathematica
In[1]:= Total[BoxMatrix[2], 2]  (* The sum of the entries, 25 here: the matrix is not normalized *)
In[2]:= img = Image[{{0, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}]; ImageData[Dilation[img, BoxMatrix[1]]]  (* As the shape of a dilation: the pixel grows to a square *)
In[3]:= ListConvolve[BoxMatrix[1]/9, {{1, 2, 3, 4}, {5, 6, 7, 8}, {9, 10, 11, 12}}]  (* Divided by the number of ones it is a moving average *)
```

### Notes

`BoxMatrix[r]` is a square matrix of ones with side `2 r + 1`. `BoxMatrix[{r1, r2}]` uses different radii for rows and columns, and a second argument `w` or `{w1, w2}` gives the size of the whole matrix, with zeros outside the box. The size must have the same parity as the box, so it must be odd.

The matrix is not normalized. As a convolution kernel `BoxMatrix[1]` makes an image nine times brighter; divide by the sum, or use `MeanFilter`, for an average. For `Dilation`, `Erosion`, `Opening` and `Closing` only the positions of the ones matter.

See also: `GaussianMatrix`, `MeanFilter`, `ConstantArray`.
