# AbsoluteOptions

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsoluteOptions[expr]`**

The options of expr with their actual values: for a Graphics or Graphics3D, PlotRange is the range actually drawn (Automatic resolved).

**`AbsoluteOptions[expr, name] / AbsoluteOptions[expr, {names...}]`**

Only the options named.

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Options (1)

```mathematica
In[1]:= AbsoluteOptions[Graphics[Line[{{0, 0}, {1, 2}}], Axes -> True]]
Out[1]= {Axes -> True, PlotRange -> {{0.0, 1.0}, {0.0, 2.0}}}
```

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [PlotRange](../../graphics/PlotRange/), [Options](../../assignment-and-rules/Options/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
