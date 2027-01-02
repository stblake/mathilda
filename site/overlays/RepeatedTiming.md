### Worked examples

```mathematica
In[1]:= Last[RepeatedTiming[Sum[i, {i, 100}], 1/100]]  (* the second part is the result of the expression *)
In[2]:= Head /@ RepeatedTiming[2^100, 1/100]  (* the first part is the average time, a real number *)
In[3]:= n = 0; RepeatedTiming[n++, 1/100][[2]]  (* the result kept is that of the first run *)
In[4]:= n >= 4  (* the expression was evaluated at least four times *)
In[5]:= {fast, slow} = {First[RepeatedTiming[Total[Range[10]], 1/50]], First[RepeatedTiming[Total[Range[10^5] + 0.5], 1/50]]}; fast < slow  (* compare two computations *)
In[6]:= First[AbsoluteTiming[RepeatedTiming[1 + 1, 1/5]]] >= 1/5  (* the second argument is the least time to spend *)
In[7]:= First[RepeatedTiming[Pause[1/50], 1/1000]] < 1/50  (* processor time is measured, so waiting does not count *)
In[8]:= Attributes[RepeatedTiming]
```

### Notes

`RepeatedTiming[expr]` evaluates `expr` again and again for about one second and returns
`{time, result}`, where the time is the average for one evaluation in seconds. `RepeatedTiming[expr, t]`
goes on for at least `t` seconds of processor time. There are always at least four evaluations, so
a slow expression takes at least four times its own time.

Use it for short computations, for which a single `Timing` is too coarse. Since `expr` is
evaluated many times, its side effects are repeated. A function that remembers its values is fast
from the second run on, and the average shows that, not the first run.
