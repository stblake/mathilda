### Worked examples

```mathematica
In[1]:= Reap[Sow[1]; Sow[2]; Sow[3]]  (* {lastValue, {{everything sown}}} *)
```

```mathematica
In[1]:= Reap[Do[Sow[i^2], {i, 1, 4}]]  (* collect squares across a loop *)
```

```mathematica
In[1]:= Reap[Sow[1, "a"]; Sow[2, "b"]; Sow[3, "a"], _]  (* grouped by tag in first-encounter order *)
```

```mathematica
In[1]:= Sow[42]  (* returns its value; collection is a side effect *)
```

```mathematica
In[5]:= Reap[Sow[7, {"a", "b"}], _]  (* a list of tags records the value once for each tag *)
In[6]:= Reap[Do[If[PrimeQ[n], Sow[n]], {n, 30}]][[2, 1]]  (* collecting a number of results not known in advance *)
In[7]:= Reap[FixedPoint[Sow[N[(# + 2/#)/2]] &, 1.]][[2, 1]]  (* the iterates of Newton's method for the square root of 2 *)
In[8]:= Reap[Sow[1, a]; Reap[Sow[2, a]; Sow[3, b], b], a]  (* the inner Reap wants only the tag b, so the value 2 reaches the outer one *)
```

### Notes

`Sow[e]` records `e` into the nearest enclosing `Reap` and returns `e` unchanged — it is
transparent in an expression, so you can drop it into existing code to harvest
intermediate values. `Sow[e, tag]` routes `e` to the `Reap` whose pattern matches `tag`;
`Sow[e, {t1, t2, ...}]` records `e` once per tag.

`Reap[expr]` returns `{value, collected}` where `value` is the result of `expr` and
`collected` holds everything sown, grouped by tag in the order each tag was first seen.
Outside any `Reap`, `Sow` simply returns its argument (nothing is collected). Note that
`Sow` evaluates its argument normally — it is `Reap` that is `HoldFirst`. `Sow` is
`Protected`.
