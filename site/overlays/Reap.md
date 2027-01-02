### Worked examples

```mathematica
In[1]:= Reap[Sow[1]; Sow[2]; 99]  (* {final value, {sown values in order}} *)
```

```mathematica
In[1]:= Reap[Do[Sow[i^2], {i, 4}]]  (* Do iterates faithfully, so Sow fires each step *)
```

```mathematica
In[1]:= Reap[Sow[1, x]; Sow[2, y]; Sow[3, x], _]  (* grouped by tag, in first-seen order *)
```

```mathematica
In[1]:= Reap[42]  (* nothing sown -> an empty collection *)
```

```mathematica
In[5]:= Reap[Sow[1, x]; Sow[2, y]; Sow[3, x], _, f]  (* the third argument is applied to each tag and its list of values *)
In[6]:= Reap[Do[Sow[i, Mod[i, 3]], {i, 10}], _, #1 -> Total[#2] &][[2]]  (* sums of the numbers 1 to 10 by remainder modulo 3 *)
In[7]:= Reap[Sow[1, x]; Sow[2, y], {x, y}]  (* a list of patterns gives one result for each pattern *)
In[8]:= Reap[Sow[1]; Reap[Sow[2]]; Sow[3]]  (* the inner Reap collects its own values *)
In[9]:= Reap[NestWhile[If[EvenQ[#], Sow[#/2], Sow[3 # + 1]] &, 6, # > 1 &]][[2, 1]]  (* recording the steps of the 3n+1 iteration from 6 *)
```

### Notes

`Reap[expr]` evaluates `expr` and returns `{value, {sown...}}`, where the second part
holds one list of values for each tag, in the order the tags were first used. Values
appear in the order in which they were sown.

- `Reap[expr, patt]` collects only values whose tag matches `patt`; the others go on to an enclosing `Reap`. `Sow[e]` without a tag uses the tag `None`.
- `Reap[expr, {p1, p2, ...}]` gives one collection for each pattern.
- `Reap[expr, patt, f]` gives `f[tag, {e1, ...}]` for each tag.
- When nothing was sown the result is `{value, {}}`, so `[[2, 1]]` fails; test for `{}` first when that can happen.
- Collecting with `Sow` takes time proportional to the number of values, unlike repeated `AppendTo`.
