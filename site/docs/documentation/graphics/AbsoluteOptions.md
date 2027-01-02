# AbsoluteOptions

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsoluteOptions[expr]`**

The options of expr with their actual values: for a Graphics or Graphics3D, PlotRange is the range actually drawn (Automatic resolved).

**`AbsoluteOptions[expr, name] / AbsoluteOptions[expr, {names...}]`**

Only the options named.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Options (1)

```mathematica
In[1]:= AbsoluteOptions[Graphics[Line[{{0, 0}, {1, 2}}], Axes -> True]]
Out[1]= {Axes -> True, PlotRange -> {{0.0, 1.0}, {0.0, 2.0}}}
```

### Applications (11)

The range the plot really uses

```mathematica
In[2]:= AbsoluteOptions[Plot[Sin[x], {x, 0, 2 Pi}], PlotRange]
Out[2]= {PlotRange -> {{0.0, 6.28319}, {-0.999486, 0.999486}}}
```

Options only reports what was written

```mathematica
In[3]:= Options[Graphics[Circle[{1, 2}, 3]], PlotRange]
Out[3]= {}
```

AbsoluteOptions computes the range from the shapes

```mathematica
In[4]:= AbsoluteOptions[Graphics[Circle[{1, 2}, 3]], PlotRange]
Out[4]= {PlotRange -> {{-2.0, 4.0}, {-1.0, 5.0}}}
```

Without a second argument: all stored options

```mathematica
In[5]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}]]
Out[5]= {Axes -> True, AspectRatio -> 0.618034, PlotStyle -> RGBColor[0.2, 0.4, 0.8], PlotRange -> {{0.0, 2.0}, {0.0, 4.0}}}
```

A list of names

```mathematica
In[6]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}], {PlotRange, Axes}]
Out[6]= {PlotRange -> {{0.0, 2.0}, {0.0, 4.0}}, Axes -> True}
```

At a pole the automatic range cuts the spikes

```mathematica
In[7]:= AbsoluteOptions[Plot[1/x, {x, -1, 1}], PlotRange]
Out[7]= {PlotRange -> {{-1.0, 1.0}, {-11.8657, 11.8657}}}
```

Automatic is replaced, the given range is kept

```mathematica
In[8]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}, PlotRange -> {Automatic, {0, 10}}], PlotRange]
Out[8]= {PlotRange -> {{0.0, 2.0}, {0.0, 10.0}}}
```

Three ranges for a surface

```mathematica
In[9]:= AbsoluteOptions[Plot3D[x y, {x, 0, 1}, {y, 0, 2}], PlotRange]
Out[9]= {PlotRange -> {{0.0, 1.0}, {0.0, 2.0}, {0.0, 2.0}}}
```

The range of combined plots, as a list

```mathematica
In[10]:= r = PlotRange /. AbsoluteOptions[Show[Plot[x, {x, 0, 1}], Plot[x^2, {x, 1, 2}]], PlotRange]
Out[10]= {{0.0, 2.0}, {0.0, 4.0}}
```

Its height

```mathematica
In[11]:= r[[2, 2]] - r[[2, 1]]
Out[11]= 4.0
```

An empty drawing has no range

```mathematica
In[12]:= AbsoluteOptions[Graphics[{}], PlotRange]
Out[12]= {}
```

## Implementation notes

**Algorithm.** `builtin_absoluteoptions` in `src/graphics/graphics_layout.c` takes one or two arguments.
It works out the displayed range with `gfx_graphic_range` (`graphics_options.c`): a stored `PlotRange` is
resolved by `gfx_plot_range_resolve`, and missing or `Automatic` parts come from `gfx_prims_extent`, which
walks the primitives and collects their extent. It then rebuilds the graphic with that explicit
`PlotRange` and passes it on to `Options`, together with the second argument when there is one.

**Data structures.** The graphic is an ordinary expression, and the result is a list of rules. Ranges are
pairs of machine numbers, one pair per axis, so a `Graphics3D` object gives three.

**Complexity / limits.** Linear in the number of primitives. No option other than `PlotRange` is
computed: tick positions, colours and sizes chosen during drawing are not reported. For an argument that
is not a graphic the call returns whatever `Options` returns, normally an empty list.

**Attributes:** `Protected`.

## References

**See also:** [Graphics](../../graphics/Graphics/), [Graphics3D](../../graphics/Graphics3D/), [PlotRange](../../graphics/PlotRange/), [Options](../../assignment-and-rules/Options/), [Protected](../../expression-information/Protected/)

- Source: [`src/graphics/graphics_layout.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_layout.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Notes

`AbsoluteOptions[g]` gives the options stored in a graphic with `PlotRange` replaced by actual numbers.
`AbsoluteOptions[g, name]` and `AbsoluteOptions[g, {name1, ...}]` select options. Only `PlotRange` is
computed; other options are returned as `Options` gives them, and an option that is not stored in the
graphic is left out.

The range does not include the small margin that is added when the picture is drawn.
