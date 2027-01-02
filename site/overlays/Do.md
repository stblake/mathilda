### Worked examples

```mathematica
In[1]:= s = 0; Do[s += i, {i, 5}]; s  (* The value of Do is Null, so the result is read from a variable *)
In[2]:= p = 1; Do[p = 2 p, 3]; p  (* Repeating without a loop variable *)
In[3]:= r = {}; Do[AppendTo[r, i^2], {i, 2, 8, 3}]; r  (* Start, end and step *)
In[4]:= r = {}; Do[AppendTo[r, i], {i, 1, 1/4, -1/4}]; r  (* Steps may be negative and exact fractions *)
In[5]:= r = {}; Do[AppendTo[r, {i, j}], {i, 3}, {j, i}]; r  (* The last iterator runs fastest and may depend on the earlier ones *)
In[6]:= r = ""; Do[r = c <> r, {c, {"x", "y", "z"}}]; r  (* Running over the elements of a list *)
In[7]:= r = {}; Do[If[EvenQ[i], Continue[]]; If[i > 7, Break[]]; AppendTo[r, i], {i, 100}]; r  (* Continue goes to the next value and Break ends the loop *)
In[8]:= Do[If[i^2 > 50, Return[i]], {i, 100}]  (* Return ends the loop and gives it a value *)
In[9]:= i = "outer"; Do[Null, {i, 3}]; i  (* The loop variable is local to the loop *)
In[10]:= r = {}; Do[AppendTo[r, k], {k, a, a + 2}]; r  (* Symbolic limits work if their difference is a number *)
In[11]:= x = 1; Do[x = x/2 + 1/x, 3]; x  (* Three Newton steps for the square root of 2 *)
In[12]:= Attributes[Do]  (* The body is held and evaluated anew in every pass *)
```

### Notes

- Iterators: `n` or `{n}` repeats `n` times; `{i, max}`, `{i, min, max}` and `{i, min, max, step}` run over a range; `{i, {a, b, ...}}` runs over a list. With several iterators the first is the outermost loop.
- The value is `Null`, except after `Return[v]`.
- `Break[]` and `Return[v]` leave the whole `Do`, also one with several iterators.
- The loop variable gets its value as an assignment, not by substitution, so functions called in the body see it. Its former value is restored at the end.
- To collect results use `Table`, which is shorter than `AppendTo` in a loop.
- Attributes: `HoldAll`, `Protected`.
