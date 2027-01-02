# AppearanceElements

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`AppearanceElements`**

Animate option: list of control elements to show. All (default) shows all controls; None hides the control bar. Named elements: "PlayPauseButton", "ProgressSlider", "StepLeftButton", "StepRightButton", "DirectionButton", "FasterSlowerButtons", "ResetButton", "AnimationSlider".

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

Two buttons only; opens a window, so here it stays as written

```mathematica
In[1]:= Animate[Plot[Sin[k x], {x, 0, 6}], {k, 1, 4}, AppearanceElements -> {"PlayPauseButton", "ResetButton"}]
Out[1]= Animate[Plot[Sin[k x], {x, 0, 6}], {k, 1, 4}, AppearanceElements -> {"PlayPauseButton", "ResetButton"}]
```

No buttons: use the keyboard; stays as written here

```mathematica
In[2]:= Animate[Plot[Sin[k x], {x, 0, 6}], {k, 1, 4}, AppearanceElements -> None]
Out[2]= Animate[Plot[Sin[k x], {x, 0, 6}], {k, 1, 4}, AppearanceElements -> None]
```

A list with everything except the direction button

```mathematica
In[3]:= Complement[{"PlayPauseButton", "StepLeftButton", "StepRightButton", "DirectionButton", "FasterSlowerButtons", "ResetButton"}, {"DirectionButton"}]
Out[3]= {"FasterSlowerButtons", "PlayPauseButton", "ResetButton", "StepLeftButton", "StepRightButton"}
```

## Implementation notes

**What it is.** `AppearanceElements` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `parse_animate_opts` in `src/graphics/animate.c` keeps five switches: play, step,
direction, speed and reset. `None` turns all of them off. A literal list first turns them off and then turns
on those whose names it contains; names it does not know, and the slider names, have no effect. `All` leaves
the defaults, which are all on.

**Effect.** `graphics_animate` lays out one slot for each button that is switched on and draws the row
under the sliders. Key presses are handled separately and do not depend on these switches.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/animate.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/animate.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`AppearanceElements` is an option of `Animate` for the buttons in its window.

- `All` (default): every button.
- `None`: no buttons.
- a list with any of `"PlayPauseButton"`, `"StepLeftButton"`, `"StepRightButton"`, `"DirectionButton"`, `"FasterSlowerButtons"` and `"ResetButton"`.

Either step name shows both step buttons. The slider of each parameter is always shown. The keyboard works
in every case: space plays and pauses, the left and right arrows step, R returns to the start and Esc closes
the window.
