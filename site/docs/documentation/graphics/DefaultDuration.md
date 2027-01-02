# DefaultDuration

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`DefaultDuration`**

Animate option: seconds for one full parameter pass (default 1.0). Determines AnimationRate when Rate is not given.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

One pass in five seconds; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[Cos[x + t], {x, 0, 6}], {t, 0, 2 Pi}, DefaultDuration -> 5]
Out[1]= Animate[Plot[Cos[x + t], {x, 0, 6}], {t, 0, 2 Pi}, DefaultDuration -> 5]
```

The same speed written as an AnimationRate

```mathematica
In[2]:= N[2 Pi/5]
Out[2]= 1.25664
```

AnimationRate has priority: a pass takes 2 Pi seconds; stays as written here

```mathematica
In[3]:= Animate[Plot[Cos[x + t], {x, 0, 6}], {t, 0, 2 Pi}, DefaultDuration -> 5, AnimationRate -> 1]
Out[3]= Animate[Plot[Cos[x + t], {x, 0, 6}], {t, 0, 2 Pi}, DefaultDuration -> 5, AnimationRate -> 1]
```

## Implementation notes

**What it is.** `DefaultDuration` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` evaluates the value and accepts an integer
or a machine number. The default of 1.0 is set in `animate_opts_defaults`.

**Effect.** When no positive `AnimationRate` is given, `graphics_animate` divides the span of the first
parameter by the duration to get the rate. If the duration is not positive either, a pass takes one second.
The speed buttons change a separate factor and leave the duration as it is.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`DefaultDuration -> s` is an option of `Animate`: one pass over the range of the parameter takes `s` seconds.
The default is 1 second, whatever the length of the range. Give a positive integer or decimal number.

`AnimationRate` sets the speed in units of the parameter per second instead, and is used when both are
given.
