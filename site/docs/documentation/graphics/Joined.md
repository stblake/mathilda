# Joined

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`Joined`**

A ListPlot option: True connects the points with a line instead of drawing markers (default False).

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A line through the data

```mathematica
In[1]:= ListPlot[{1, 3, 2, 5, 4}, Joined -> True]
Out[1]= -Graphics-
```

Separate points, the default

```mathematica
In[2]:= ListPlot[{1, 3, 2, 5, 4}, Joined -> False]
Out[2]= -Graphics-
```

The points become one Line

```mathematica
In[3]:= ListPlot[{1, 3, 2}, Joined -> True][[1]]
Out[3]= {Line[{{1.0, 1.0}, {2.0, 3.0}, {3.0, 2.0}}]}
```

Every data set is joined

```mathematica
In[4]:= ListPlot[{Accumulate[{1, 2, -1, 3, -2, 4}], {1, 1, 2, 2, 3, 3}}, Joined -> True, PlotStyle -> {Blue, Red}]
Out[4]= -Graphics-
```

In DiscretePlot the filling follows the line

```mathematica
In[5]:= DiscretePlot[Fibonacci[n], {n, 1, 8}, Joined -> True]
Out[5]= -Graphics-
```

## Implementation notes

**What it is.** `Joined` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `split_options` in `src/graphics/listplot.c`, for `ListPlot` and `DiscretePlot`. It sets one
flag, which is on only for the value `True`. `emit_dataset` then writes each data set as a single `Line`
instead of a single `Point`. With `Filling`, a joined data set is filled by `Polygon` strips below the line,
while separate points get one vertical line each.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/listplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/listplot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Joined` is an option of `ListPlot` and `DiscretePlot`. `True` connects the points of each data set with
straight lines. `False` or `Automatic` shows the points themselves. The value applies to all data sets
together; a list with one value for each set is not read.
