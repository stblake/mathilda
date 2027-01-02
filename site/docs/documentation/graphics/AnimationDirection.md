# AnimationDirection

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`AnimationDirection`**

Animate option: direction of parameter traversal. Forward (default), Backward, ForwardBackward, BackwardForward.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A wave running the other way; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[Sin[x - t], {x, 0, 6}], {t, 0, 2 Pi}, AnimationDirection -> Backward]
Out[1]= Animate[Plot[Sin[x - t], {x, 0, 6}], {t, 0, 2 Pi}, AnimationDirection -> Backward]
```

To and fro without a jump; stays as written here

```mathematica
In[2]:= Animate[Plot[t Sin[x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, -1, 1}, AnimationDirection -> ForwardBackward]
Out[2]= Animate[Plot[t Sin[x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, -1, 1}, AnimationDirection -> ForwardBackward]
```

Three frames in the order Backward shows them

```mathematica
In[3]:= GraphicsRow[Table[Plot[Sin[x - t], {x, 0, 6}], {t, {2, 1, 0}}]]
Out[3]= -Graphics-
```

A protected option name

```mathematica
In[4]:= Attributes[AnimationDirection]
Out[4]= {Protected}
```

## Implementation notes

**What it is.** `AnimationDirection` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` compares the value, unevaluated, with the
four symbols `Forward`, `Backward`, `ForwardBackward` and `BackwardForward` and stores an enumeration
value. Another value is ignored without a message.

**Effect.** The loop in `graphics_animate` keeps a phase between 0 and 1 that drives all parameters. The
direction sets the starting end and what happens at each end: `Forward` and `Backward` jump back to
their start, and the two-way values reverse the sign of the motion.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`AnimationDirection` is an option of `Animate` for the order in which the parameter runs through its range.

| value | the parameter goes |
|---|---|
| `Forward` (default) | from the minimum to the maximum, then starts again at the minimum |
| `Backward` | from the maximum to the minimum, then starts again at the maximum |
| `ForwardBackward` | up, then down, and so on, starting at the minimum |
| `BackwardForward` | down, then up, and so on, starting at the maximum |

Write one of these four names directly. `Animate` holds its arguments and does not look up a variable
given as the value; anything else leaves the default. The direction button in the window changes the
direction while the animation runs.
