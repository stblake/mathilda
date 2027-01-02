# DataRange

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`DataRange`**

A ListPlot option: the x-range {xmin, xmax} to assume for a list of heights (default Automatic = 1 to n). DataRange -\> All reads a flat list of pairs as several height datasets.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Without the option the x values are 1, 2, 3

```mathematica
In[1]:= ListPlot[{1, 4, 9}][[1]]
Out[1]= {Point[{{1.0, 1.0}, {2.0, 4.0}, {3.0, 9.0}}]}
```

The same heights spread over 0 to 1

```mathematica
In[2]:= ListPlot[{1, 4, 9}, DataRange -> {0, 1}][[1]]
Out[2]= {Point[{{0.0, 1.0}, {0.5, 4.0}, {1.0, 9.0}}]}
```

Samples shown against the true variable

```mathematica
In[3]:= ListPlot[Table[Sin[t], {t, 0, 6.2, 0.1}], DataRange -> {0, 6.2}, Joined -> True]
Out[3]= -Graphics-
```

All reads pairs as two data sets, not as points

```mathematica
In[4]:= ListPlot[{{1, 2}, {3, 4}}, DataRange -> All][[1]]
Out[4]= {RGBColor[0.368417, 0.506779, 0.709798], Point[{{1.0, 1.0}, {2.0, 2.0}}], RGBColor[0.880722, 0.611041, 0.142051], Point[{{1.0, 3.0}, {2.0, 4.0}}]}
```

Pairs already contain their x values, so the range is not used

```mathematica
In[5]:= ListPlot[{{5, 1}, {6, 4}}, DataRange -> {0, 1}][[1]]
Out[5]= {Point[{{5.0, 1.0}, {6.0, 4.0}}]}
```

## Implementation notes

**What it is.** `DataRange` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** Only the option reader of `src/graphics/listplot.c`, `split_options`, which is shared by
`ListPlot` and `DiscretePlot`. A pair of numbers sets the first and last x value, and the data reader places
the n heights at equal steps between them. `All` changes how the first argument is read: a flat list of
pairs becomes a list of data sets with the x values 1, 2, 3 and so on. Any other value sends
`ListPlot::drng`, and the plot is not made.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/listplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/listplot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`DataRange` is an option of `ListPlot`. It gives the x values of data that are only heights:

- `Automatic` (default): 1, 2, 3, ...
- `{xmin, xmax}`: equally spaced from `xmin` to `xmax`.
- `All`: as `Automatic`, and a list of pairs is read as several data sets instead of points.

Another value gives the message `ListPlot::drng`.
