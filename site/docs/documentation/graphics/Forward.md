# Forward

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`Forward`**

Animate AnimationDirection value: parameter increases from tmin to tmax.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

The default direction; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[BesselJ[0, x - t], {x, 0, 10}], {t, 0, 5}, AnimationDirection -> Forward]
Out[1]= Animate[Plot[BesselJ[0, x - t], {x, 0, 10}], {t, 0, 5}, AnimationDirection -> Forward]
```

Frames of a moving pulse in forward order

```mathematica
In[2]:= GraphicsRow[Table[Plot[Exp[-(x - t)^2], {x, 0, 4}, PlotRange -> {0, 1}], {t, 1, 3}]]
Out[2]= -Graphics-
```

A plain symbol without a value

```mathematica
In[3]:= Head[Forward]
Out[3]= Symbol
```

## Implementation notes

**What it is.** `Forward` is an inert, protected symbol registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no value and no effect outside an option.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c`, as the value of `AnimationDirection`. It
selects `ANIM_DIR_FORWARD`, which is also the default of `animate_opts_defaults`.

**Effect.** In `graphics_animate` the phase starts at 0 and grows. When it reaches 1 it is set to 0 again and
the pass counter goes up; once `AnimationRepetitions` passes are done the phase stays at 1 and the animation
stops on the last frame.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Forward` is a value of `AnimationDirection`, the default: `Animate` runs the parameter from its minimum to
its maximum, then jumps back to the minimum and starts again. The opposite is `Backward`, and
`ForwardBackward` returns without a jump.

For a periodic motion choose a range of exactly one period, so that the jump cannot be seen.
