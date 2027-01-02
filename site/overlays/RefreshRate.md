### Worked examples

```mathematica
In[1]:= Animate[Plot3D[Sin[x + t] Cos[y], {x, -3, 3}, {y, -3, 3}], {t, 0, 2 Pi}, RefreshRate -> 20]  (* fewer frames for a heavy picture; opens a window, so here it stays as written *)
In[1]:= N[1/20]  (* seconds available for each of those frames *)
In[1]:= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 2 Pi}, RefreshRate -> 30, DefaultDuration -> 4]  (* 120 frames for one pass; stays as written here *)
```

### Notes

`RefreshRate -> n` is an option of `Animate`: the largest number of frames drawn per second. The default is 60.
Give an integer or a decimal number; the fraction is dropped.

It does not change the speed of the motion, which depends on `DefaultDuration` or `AnimationRate`. If a
frame takes longer to compute than `1/n` seconds, fewer frames are shown and the parameter moves further
between them.
