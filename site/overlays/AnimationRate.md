### Worked examples

```mathematica
In[1]:= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 10}, AnimationRate -> 2]  (* increase t by 2 each second; opens a window, so here it stays as written *)
In[1]:= Animate[Plot[Sin[x + t], {x, 0, 6}], {t, 0, 10}, AnimationRate -> 0.5]  (* slow motion; stays as written here *)
In[1]:= With[{tmin = 0, tmax = 10, rate = 2}, (tmax - tmin)/rate]  (* seconds for one pass at rate 2 *)
In[1]:= Table[2 k/60., {k, 0, 5}]  (* the values of t in the first six frames at 60 frames per second *)
```

### Notes

`AnimationRate -> r` is an option of `Animate`. The first parameter moves `r` units per second, so a pass over
`{t, tmin, tmax}` takes `(tmax - tmin)/r` seconds. It has priority over `DefaultDuration`. With several
parameters, the others move in step and finish at the same time.

Give a positive integer or decimal number. Without the option, or with zero or a negative number, the
speed comes from `DefaultDuration`. The speed buttons of the window multiply the rate by factors of 2, from
1/8 to 8.
