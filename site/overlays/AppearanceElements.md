### Worked examples

```mathematica
In[1]:= Animate[Plot[Sin[k x], {x, 0, 6}], {k, 1, 4}, AppearanceElements -> {"PlayPauseButton", "ResetButton"}]  (* two buttons only; opens a window, so here it stays as written *)
In[1]:= Animate[Plot[Sin[k x], {x, 0, 6}], {k, 1, 4}, AppearanceElements -> None]  (* no buttons: use the keyboard; stays as written here *)
In[1]:= Complement[{"PlayPauseButton", "StepLeftButton", "StepRightButton", "DirectionButton", "FasterSlowerButtons", "ResetButton"}, {"DirectionButton"}]  (* a list with everything except the direction button *)
```

### Notes

`AppearanceElements` is an option of `Animate` for the buttons in its window.

- `All` (default): every button.
- `None`: no buttons.
- a list with any of `"PlayPauseButton"`, `"StepLeftButton"`, `"StepRightButton"`, `"DirectionButton"`, `"FasterSlowerButtons"` and `"ResetButton"`.

Either step name shows both step buttons. The slider of each parameter is always shown. The keyboard works
in every case: space plays and pauses, the left and right arrows step, R returns to the start and Esc closes
the window.
