### Worked examples

```mathematica
In[1]:= FixedPoint[Floor[#/2] &, 100]  (* The function is applied until the value no longer changes *)
In[2]:= FixedPointList[Floor[#/2] &, 20]  (* All the values on the way *)
In[3]:= FixedPoint[Cos, 1.0]  (* The solution of cos x = x *)
In[4]:= FixedPoint[Cos, 1.0, 3]  (* At most three steps *)
In[5]:= FixedPoint[Cos, 1, 3]  (* With exact input the steps stay exact, and without a limit they would never end *)
In[6]:= FixedPoint[(# + 2/#)/2 &, 1, 4]  (* Four Newton steps for the square root of 2 *)
In[7]:= FixedPoint[(# + 2/#)/2 &, 1., SameTest -> (Abs[#1 - #2] < 0.01 &)]  (* Stopping as soon as two values are close *)
In[8]:= FixedPoint[Union[#, Mod[2 #, 7]] &, {1}]  (* The set that is closed under doubling modulo 7 *)
In[9]:= FixedPoint[# /. {a -> b, b -> c} &, {a, b}]  (* Applying rules until nothing changes, as ReplaceRepeated does *)
In[10]:= Catch[FixedPoint[If[# > 50, Throw[#], 2 #] &, 1]]  (* Throw leaves the iteration *)
In[11]:= FixedPoint[f, x, 0]  (* No step at all *)
In[12]:= Options[FixedPoint]
```

### Options

| option | default | meaning |
|---|---|---|
| `SameTest` | `Automatic` | the test that compares the last two values. `Automatic` stops when they are identical in the sense of `SameQ`, which ignores the last bit of inexact numbers. A function `g` stops when `g[old, new]` gives `True`. |

### Notes

- `FixedPoint[f, x]` computes `f[x]`, `f[f[x]]`, ... and gives the first value that equals the one before it. `FixedPoint[f, x, n]` makes at most `n` steps and gives the last value reached.
- An iteration may go around in a cycle, or grow for ever. Give a maximum number of steps if that is possible.
- A negative `n` issues `FixedPoint::intnm`.
- Attributes: `Protected`.
