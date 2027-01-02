### Worked examples

```mathematica
In[1]:= Animate[ParametricPlot[{Cos[a t], Sin[t]}, {t, 0, 2 Pi}], {a, 1, 3}, AnimationRunning -> False]  (* start paused; opens a window, so here it stays as written *)
In[1]:= ParametricPlot[{Cos[a t], Sin[t]} /. a -> 1, {t, 0, 2 Pi}]  (* the frame that is shown while it waits *)
In[1]:= Attributes[AnimationRunning]  (* a protected option name *)
```

### Notes

`AnimationRunning` is an option of `Animate`. `True` (default) starts the animation when the window opens.
`False` opens the window with the first frame and waits for the play button or the space bar. This is useful
when you want to drag the slider by hand.

Write `True` or `False` directly; the value is not evaluated.
