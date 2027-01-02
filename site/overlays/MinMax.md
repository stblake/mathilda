### Worked examples

```mathematica
In[1]:= MinMax[{3, 1, 4, 1, 5, 9, 2, 6}]  (* {smallest, largest} in one shot *)
In[2]:= MinMax[<|a -> 3, b -> 1, c -> 4|>]  (* over an association, uses the values *)
```

```mathematica
In[3]:= MinMax[{{1, 2}, {3, -4}}]  (* Over all elements of a matrix *)
In[4]:= MinMax[{1, 5, 3}, 1]  (* The range widened by 1 at both ends *)
In[5]:= MinMax[{1, 5, 3}, {0, 2}]  (* Different amounts below and above *)
In[6]:= MinMax[{1, 5, 3}, Scaled[1/10]]  (* A tenth of the range at both ends *)
In[7]:= MinMax[{a, 2, 5}]  (* Symbols stay *)
In[8]:= MinMax[{}]  (* The values for no elements *)
In[9]:= With[{d = {3., 9., 6.}}, (d - First[MinMax[d]])/Subtract @@ Reverse[MinMax[d]]]  (* Scale data to the range from 0 to 1 *)
In[10]:= MinMax[Table[Sin[x], {x, 0., 6.2, 0.1}]]
```

### Notes

`MinMax[list]` is `{Min[list], Max[list]}` computed without writing the two calls by
hand. It threads onto the packed-array fast path, so a large numeric vector stays on
the buffer and both extrema come from one data pass each rather than from 10⁶ boxed
elements.
