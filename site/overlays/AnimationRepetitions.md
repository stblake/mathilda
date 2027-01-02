### Worked examples

```mathematica
In[1]:= Animate[Plot[x^n, {x, 0, 1}], {n, 1, 5}, AnimationRepetitions -> 1]  (* one pass, then stop; opens a window, so here it stays as written *)
In[1]:= Animate[Plot[x^n, {x, 0, 1}], {n, 1, 5}, AnimationRepetitions -> 3, DefaultDuration -> 2]  (* three passes of two seconds each; stays as written here *)
In[1]:= GraphicsRow[Table[Plot[x^n, {x, 0, 1}], {n, 1, 5, 2}]]  (* first, middle and last frame of a pass *)
```

### Notes

`AnimationRepetitions` is an option of `Animate`: how many times the parameter runs through its range.

- `Infinity` (default): until the window is closed.
- a positive integer `n`: stop after `n` passes, with the last frame left on the screen.

The window stays open when the animation stops, and the play button starts it again. With
`AnimationDirection -> ForwardBackward` one sweep up counts as a pass, so `1` stops at the maximum.
