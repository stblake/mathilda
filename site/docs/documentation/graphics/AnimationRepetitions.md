# AnimationRepetitions

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`AnimationRepetitions`**

Animate option: number of loop repetitions. Infinity (default) loops forever; an integer stops after that many passes.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

One pass, then stop; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[x^n, {x, 0, 1}], {n, 1, 5}, AnimationRepetitions -> 1]
Out[1]= Animate[Plot[x^n, {x, 0, 1}], {n, 1, 5}, AnimationRepetitions -> 1]
```

Three passes of two seconds each; stays as written here

```mathematica
In[2]:= Animate[Plot[x^n, {x, 0, 1}], {n, 1, 5}, AnimationRepetitions -> 3, DefaultDuration -> 2]
Out[2]= Animate[Plot[x^n, {x, 0, 1}], {n, 1, 5}, AnimationRepetitions -> 3, DefaultDuration -> 2]
```

First, middle and last frame of a pass

```mathematica
In[3]:= GraphicsRow[Table[Plot[x^n, {x, 0, 1}], {n, 1, 5, 2}]]
Out[3]= -Graphics-
```

## Implementation notes

**What it is.** `AnimationRepetitions` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` stores -1 for `Infinity` and otherwise
evaluates the value and accepts an integer. Other values are ignored.

**Effect.** `graphics_animate` counts the passes each time the phase reaches the end of a sweep. For
`Forward` and `Backward` it jumps back to the start until the count is reached. For the two-way directions the
count goes up at the far end only. When the number is used up the loop stops advancing the phase but
keeps drawing, and the window remains open for the controls.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`AnimationRepetitions` is an option of `Animate`: how many times the parameter runs through its range.

- `Infinity` (default): until the window is closed.
- a positive integer `n`: stop after `n` passes, with the last frame left on the screen.

The window stays open when the animation stops, and the play button starts it again. With
`AnimationDirection -> ForwardBackward` one sweep up counts as a pass, so `1` stops at the maximum.
