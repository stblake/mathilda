# AnimationRate

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`AnimationRate`**

Animate option: parameter units advanced per second. Overrides DefaultDuration when set.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

Increase t by 2 each second; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 10}, AnimationRate -> 2]
Out[1]= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 10}, AnimationRate -> 2]
```

Slow motion; stays as written here

```mathematica
In[2]:= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 10}, AnimationRate -> 0.5]
Out[2]= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 10}, AnimationRate -> 0.5]
```

Seconds for one pass at rate 2

```mathematica
In[3]:= With[{tmin = 0, tmax = 10, rate = 2}, (tmax - tmin)/rate]
Out[3]= 5
```

The values of t in the first six frames at 60 frames per second

```mathematica
In[4]:= Table[2 k/60., {k, 0, 5}]
Out[4]= {0.0, 0.0333333, 0.0666667, 0.1, 0.133333, 0.166667}
```

## Implementation notes

**What it is.** `AnimationRate` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` evaluates the value and keeps it if it is
an integer or a machine number; an exact fraction such as 1/2 is not one and is ignored.

**Effect.** `graphics_animate` uses the rate as units of the first iterator per second. If it is not
positive, the span divided by `DefaultDuration` is used. For every frame the phase grows by the rate times the
speed factor times the elapsed time, divided by the span, so the motion does not depend on how many
frames are drawn.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`AnimationRate -> r` is an option of `Animate`. The first parameter moves `r` units per second, so a pass over
`{t, tmin, tmax}` takes `(tmax - tmin)/r` seconds. It has priority over `DefaultDuration`. With several
parameters, the others move in step and finish at the same time.

Give a positive integer or decimal number. Without the option, or with zero or a negative number, the
speed comes from `DefaultDuration`. The speed buttons of the window multiply the rate by factors of 2, from
1/8 to 8.
