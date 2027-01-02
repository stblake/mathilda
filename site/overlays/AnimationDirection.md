### Worked examples

```mathematica
In[1]:= Animate[Plot[Sin[x - t], {x, 0, 6}], {t, 0, 2 Pi}, AnimationDirection -> Backward]  (* a wave running the other way; opens a window, so here it stays as written *)
In[1]:= Animate[Plot[t Sin[x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, -1, 1}, AnimationDirection -> ForwardBackward]  (* to and fro without a jump; stays as written here *)
In[1]:= GraphicsRow[Table[Plot[Sin[x - t], {x, 0, 6}], {t, {2, 1, 0}}]]  (* three frames in the order Backward shows them *)
In[1]:= Attributes[AnimationDirection]  (* a protected option name *)
```

### Notes

`AnimationDirection` is an option of `Animate` for the order in which the parameter runs through its range.

| value | the parameter goes |
|---|---|
| `Forward` (default) | from the minimum to the maximum, then starts again at the minimum |
| `Backward` | from the maximum to the minimum, then starts again at the maximum |
| `ForwardBackward` | up, then down, and so on, starting at the minimum |
| `BackwardForward` | down, then up, and so on, starting at the maximum |

Write one of these four names directly. `Animate` holds its arguments and does not look up a variable
given as the value; anything else leaves the default. The direction button in the window changes the
direction while the animation runs.
