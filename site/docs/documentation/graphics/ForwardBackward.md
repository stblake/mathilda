# ForwardBackward

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`ForwardBackward`**

Animate AnimationDirection value: parameter pingpongs tmin→tmax→tmin→...

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

A standing wave; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[t Sin[x], {x, 0, 2 Pi}, PlotRange -> {-1, 1}], {t, -1, 1}, AnimationDirection -> ForwardBackward]
Out[1]= Animate[Plot[t Sin[x], {x, 0, 2 Pi}, PlotRange -> {-1, 1}], {t, -1, 1}, AnimationDirection -> ForwardBackward]
```

Four frames of one full cycle

```mathematica
In[2]:= GraphicsRow[Table[Plot[t Sin[x], {x, 0, 2 Pi}, PlotRange -> {-1, 1}], {t, {-1, 0, 1, 0}}]]
Out[2]= -Graphics-
```

The phase between 0 and 1 over three cycles

```mathematica
In[3]:= ListPlot[Table[1 - Abs[Mod[s, 2] - 1], {s, 0, 6, 0.25}], DataRange -> {0, 6}, Joined -> True]
Out[3]= -Graphics-
```

## Implementation notes

**What it is.** `ForwardBackward` is an inert, protected symbol registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c`, as the value of `AnimationDirection`, where
it selects `ANIM_DIR_FORWARD_BACKWARD`.

**Effect.** In `graphics_animate` the phase starts at 0 and grows. On reaching 1 the direction flag is turned
round and a repetition is counted; on reaching 0 the flag is turned round again without counting. The
parameter values therefore follow a triangle wave, and one full cycle takes twice as long as a single
forward pass.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`ForwardBackward` is a value of `AnimationDirection`: `Animate` runs the parameter from its minimum to its
maximum, back to the minimum, and so on, without a jump. It suits motions that are not periodic in the
parameter. `BackwardForward` is the same motion started at the maximum.

`AnimationRepetitions` counts the upward sweeps, so with the value 1 the animation stops at the maximum.
