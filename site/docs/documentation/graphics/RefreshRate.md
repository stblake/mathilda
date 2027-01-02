# RefreshRate

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`RefreshRate`**

Animate option: target display frames per second (default 60).

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

Fewer frames for a heavy picture; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot3D[Sin[x + t] Cos[y], {x, -3, 3}, {y, -3, 3}], {t, 0, 2 Pi}, RefreshRate -> 20]
Out[1]= Animate[Plot3D[Sin[x + t] Cos[y], {x, -3, 3}, {y, -3, 3}], {t, 0, 2 Pi}, RefreshRate -> 20]
```

Seconds available for each of those frames

```mathematica
In[2]:= N[1/20]
Out[2]= 0.05
```

120 frames for one pass; stays as written here

```mathematica
In[3]:= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 2 Pi}, RefreshRate -> 30, DefaultDuration -> 4]
Out[3]= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 2 Pi}, RefreshRate -> 30, DefaultDuration -> 4]
```

## Implementation notes

**What it is.** `RefreshRate` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` evaluates the value and accepts an integer or
a machine number. The default of 60 comes from `animate_opts_defaults`.

**Effect.** `graphics_animate` passes the number, cut to an integer, to the window library as the target
frame rate, which then waits at the end of a frame when there is time left. The phase advances by the
measured time since the last frame, so a low refresh rate makes the motion coarser but not slower.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`RefreshRate -> n` is an option of `Animate`: the largest number of frames drawn per second. The default is 60.
Give an integer or a decimal number; the fraction is dropped.

It does not change the speed of the motion, which depends on `DefaultDuration` or `AnimationRate`. If a
frame takes longer to compute than `1/n` seconds, fewer frames are shown and the parameter moves further
between them.
