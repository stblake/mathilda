### Worked examples

```mathematica
In[1]:= Head /@ Timing[2 + 2]  (* a real number of seconds, and the result *)
In[2]:= Last[Timing[Sum[i, {i, 1, 1000000}]]]  (* the second part is the result *)
In[3]:= Timing[D[Tan[x]^10, x]][[2]]
In[4]:= {t, r} = Timing[PrimeQ[2^521 - 1]]; r  (* keep the time and the result in two variables *)
In[5]:= t >= 0
In[6]:= First[Timing[Pause[1/10]]] < 1/20  (* processor time: waiting is not counted *)
In[7]:= First[AbsoluteTiming[Pause[1/10]]] >= 1/10  (* by the clock it is *)
In[8]:= Last[Timing[a = 5; a^2;]] === Null  (* end with a semicolon to hide a large result *)
In[9]:= First[Timing[Total[Range[10]]]] < First[Timing[Do[k^2, {k, 10^5}]]]  (* more work takes more time *)
In[10]:= Attributes[Timing]  (* the argument is held, so that its evaluation can be measured *)
```

### Notes

`Timing[expr]` evaluates `expr` once and returns `{time, result}`. The time is processor time in
seconds. It differs from run to run and from machine to machine, and for that reason the examples
here show only the result or a comparison.

- Work in several threads is added up, so for operations on large arrays the time can be longer
  than the wait. Use `AbsoluteTiming` to measure how long you wait.
- A very short evaluation is measured badly; use `RepeatedTiming`.
- A second evaluation can be faster, because intermediate results may be remembered.
