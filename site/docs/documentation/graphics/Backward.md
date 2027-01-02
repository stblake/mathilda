# Backward

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`Backward`**

Animate AnimationDirection value: parameter decreases from tmax to tmin.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

A decay played in reverse; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[Exp[-t] Sin[4 x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, 0, 3}, AnimationDirection -> Backward]
Out[1]= Animate[Plot[Exp[-t] Sin[4 x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, 0, 3}, AnimationDirection -> Backward]
```

Three frames in that order: the wave grows

```mathematica
In[2]:= GraphicsRow[Table[Plot[Exp[-t] Sin[4 x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, 2, 0, -1}]]
Out[2]= -Graphics-
```

A plain symbol without a value

```mathematica
In[3]:= Head[Backward]
Out[3]= Symbol
```

## Implementation notes

**What it is.** `Backward` is an inert, protected symbol registered by `register_inert` in
`src/graphics/graphics_init.c`. It has no value of its own.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c`, as the value of `AnimationDirection`,
where it selects `ANIM_DIR_BACKWARD`.

**Effect.** `graphics_animate` starts with the phase at 1, the maximum of every parameter, and lowers it. At
0 the phase returns to 1 and a pass is counted. After the last pass allowed by `AnimationRepetitions` it stays
at 0, so the animation ends with the parameter at its minimum.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Backward` is a value of `AnimationDirection`: `Animate` starts at the maximum of the parameter, runs down to
the minimum, and then starts again at the maximum. `Forward` is the opposite and the default. For a motion
that reverses at each end use `ForwardBackward`.
