### Worked examples

```mathematica
In[1]:= Animate[Plot[Cos[x + t], {x, 0, 6}], {t, 0, 2 Pi}, DefaultDuration -> 5]  (* one pass in five seconds; opens a window, so here it stays as written *)
In[1]:= N[2 Pi/5]  (* the same speed written as an AnimationRate *)
In[1]:= Animate[Plot[Cos[x + t], {x, 0, 6}], {t, 0, 2 Pi}, DefaultDuration -> 5, AnimationRate -> 1]  (* AnimationRate has priority: a pass takes 2 Pi seconds; stays as written here *)
```

### Notes

`DefaultDuration -> s` is an option of `Animate`: one pass over the range of the parameter takes `s` seconds.
The default is 1 second, whatever the length of the range. Give a positive integer or decimal number.

`AnimationRate` sets the speed in units of the parameter per second instead, and is used when both are
given.
