### Worked examples

```mathematica
In[1]:= Animate[Plot[t Sin[x], {x, 0, 2 Pi}, PlotRange -> {-1, 1}], {t, -1, 1}, AnimationDirection -> ForwardBackward]  (* a standing wave; opens a window, so here it stays as written *)
In[1]:= GraphicsRow[Table[Plot[t Sin[x], {x, 0, 2 Pi}, PlotRange -> {-1, 1}], {t, {-1, 0, 1, 0}}]]  (* four frames of one full cycle *)
In[1]:= ListPlot[Table[1 - Abs[Mod[s, 2] - 1], {s, 0, 6, 0.25}], DataRange -> {0, 6}, Joined -> True]  (* the phase between 0 and 1 over three cycles *)
```

### Notes

`ForwardBackward` is a value of `AnimationDirection`: `Animate` runs the parameter from its minimum to its
maximum, back to the minimum, and so on, without a jump. It suits motions that are not periodic in the
parameter. `BackwardForward` is the same motion started at the maximum.

`AnimationRepetitions` counts the upward sweeps, so with the value 1 the animation stops at the maximum.
