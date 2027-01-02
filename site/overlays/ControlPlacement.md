### Worked examples

```mathematica
In[1]:= Animate[Plot[Sin[a x]/a, {x, 0, 6}], {a, 1, 5}, ControlPlacement -> Top]  (* controls above the plot; opens a window, so here it stays as written *)
In[1]:= Animate[Plot[Sin[a x]/a, {x, 0, 6}], {a, 1, 5}, ControlPlacement -> Bottom]  (* below the plot, the default; stays as written here *)
In[1]:= Attributes[ControlPlacement]  (* a protected option name *)
```

### Notes

`ControlPlacement` is an option of `Animate` for the position of its sliders and buttons. The values are
`Bottom` (default) and `Top`. Any other value leaves the default. Write the name directly, because the value
is not evaluated.

`AppearanceElements` chooses which buttons are shown.
