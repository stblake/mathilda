### Worked examples

```mathematica
In[1]:= Animate[Plot[Exp[-t] Sin[4 x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, 0, 3}, AnimationDirection -> Backward]  (* a decay played in reverse; opens a window, so here it stays as written *)
In[1]:= GraphicsRow[Table[Plot[Exp[-t] Sin[4 x], {x, 0, 6}, PlotRange -> {-1, 1}], {t, 2, 0, -1}]]  (* three frames in that order: the wave grows *)
In[1]:= Head[Backward]  (* a plain symbol without a value *)
```

### Notes

`Backward` is a value of `AnimationDirection`: `Animate` starts at the maximum of the parameter, runs down to
the minimum, and then starts again at the maximum. `Forward` is the opposite and the default. For a motion
that reverses at each end use `ForwardBackward`.
