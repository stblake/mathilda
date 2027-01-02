# ControlPlacement

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`ControlPlacement`**

Animate option: where the playback control bar appears. Bottom (default) or Top.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

Controls above the plot; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[Sin[a x]/a, {x, 0, 6}], {a, 1, 5}, ControlPlacement -> Top]
Out[1]= Animate[Plot[Sin[a x]/a, {x, 0, 6}], {a, 1, 5}, ControlPlacement -> Top]
```

Below the plot, the default; stays as written here

```mathematica
In[2]:= Animate[Plot[Sin[a x]/a, {x, 0, 6}], {a, 1, 5}, ControlPlacement -> Bottom]
Out[2]= Animate[Plot[Sin[a x]/a, {x, 0, 6}], {a, 1, 5}, ControlPlacement -> Bottom]
```

A protected option name

```mathematica
In[3]:= Attributes[ControlPlacement]
Out[3]= {Protected}
```

## Implementation notes

**What it is.** `ControlPlacement` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` compares the value with the symbols
`Bottom` and `Top` and stores one of two enumeration values.

**Effect.** `graphics_animate` opens a window of 800 by 500 pixels and reserves a strip whose height depends
on the number of parameters, one slider row for each plus the button row. `Top` puts the strip at the upper
edge and moves the drawing area down by the same height; `Bottom` puts it at the lower edge.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`ControlPlacement` is an option of `Animate` for the position of its sliders and buttons. The values are
`Bottom` (default) and `Top`. Any other value leaves the default. Write the name directly, because the value
is not evaluated.

`AppearanceElements` chooses which buttons are shown.
