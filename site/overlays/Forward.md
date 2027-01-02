### Worked examples

```mathematica
In[1]:= Animate[Plot[BesselJ[0, x - t], {x, 0, 10}], {t, 0, 5}, AnimationDirection -> Forward]  (* the default direction; opens a window, so here it stays as written *)
In[1]:= GraphicsRow[Table[Plot[Exp[-(x - t)^2], {x, 0, 4}, PlotRange -> {0, 1}], {t, 1, 3}]]  (* frames of a moving pulse in forward order *)
In[1]:= Head[Forward]  (* a plain symbol without a value *)
```

### Notes

`Forward` is a value of `AnimationDirection`, the default: `Animate` runs the parameter from its minimum to
its maximum, then jumps back to the minimum and starts again. The opposite is `Backward`, and
`ForwardBackward` returns without a jump.

For a periodic motion choose a range of exactly one period, so that the jump cannot be seen.
