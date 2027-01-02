# AnimationRunning

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`AnimationRunning`**

Animate option: True (default) starts playing immediately; False opens the window paused.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

Start paused; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[ParametricPlot[{Cos[a t], Sin[t]}, {t, 0, 2 Pi}], {a, 1, 3}, AnimationRunning -> False]
Out[1]= Animate[ParametricPlot[{Cos[a t], Sin[t]}, {t, 0, 2 Pi}], {a, 1, 3}, AnimationRunning -> False]
```

The frame that is shown while it waits

```mathematica
In[2]:= ParametricPlot[{Cos[a t], Sin[t]} /. a -> 1, {t, 0, 2 Pi}]
Out[2]= -Graphics-
```

A protected option name

```mathematica
In[3]:= Attributes[AnimationRunning]
Out[3]= {Protected}
```

## Implementation notes

**What it is.** `AnimationRunning` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` compares the value with the symbols
`True` and `False`. Anything else leaves the default, `True`.

**Effect.** The value is the starting state of the `running` flag in `graphics_animate`. While the flag is off,
the phase does not change and the same parameter values are used for each redraw. The play button and the
space bar switch the flag, and so does reaching the last pass of `AnimationRepetitions`.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`AnimationRunning` is an option of `Animate`. `True` (default) starts the animation when the window opens.
`False` opens the window with the first frame and waits for the play button or the space bar. This is useful
when you want to drag the slider by hand.

Write `True` or `False` directly; the value is not evaluated.
