### Worked examples

```mathematica
In[1]:= SequenceReplace[{a, b, c, a, b}, {a, b} -> x]  (* Each occurrence of the sublist becomes one element *)
In[2]:= SequenceReplace[{a, b, c, a, b}, {a, b} -> Sequence[]]  (* An empty sequence removes it *)
In[3]:= SequenceReplace[{1, 2, 3, 4, 5}, {x_, y_} :> Sequence[y, x]]  (* A sequence puts in several elements: swapping neighbours *)
In[4]:= SequenceReplace[{1, 1, 2, 2, 2, 3}, r : {x_ ..} :> {x, Length[r]}]  (* Run-length encoding *)
In[5]:= SequenceReplace[{{1, 2}, {2, 3}, {3, 1}}, {{x_, n_}} :> Sequence @@ Table[x, n]]  (* And back *)
In[6]:= SequenceReplace[{a, b, c, a, b}, {a, b} -> x, 1]  (* At most one replacement *)
In[7]:= SequenceReplace[{a, b, c}, {{a, b} -> 1, {b, c} -> 2}]  (* With several rules the first that fits at a place is used *)
In[8]:= SequenceReplace[{3, "+", 4, "*", 5}, {x_, "*", y_} :> x y]  (* One step of evaluating a formula *)
In[9]:= FixedPoint[SequenceReplace[#, {"(", x___, ")"} /; FreeQ[{x}, "(" | ")"] :> {x}] &, {"(", 1, "(", 2, 3, ")", ")"}]  (* Turning brackets into nested lists, from the inside out *)
In[10]:= SequenceReplace[{1, 2, 3}, {5} -> 0]
In[11]:= {a, b, c, a, b} /. {u___, a, b, v___} :> {u, x, v}  (* ReplaceAll with sequence patterns makes one replacement only *)
In[12]:= Attributes[SequenceReplace]
```

### Notes

- `SequenceReplace[list, rule]` and `SequenceReplace[list, {rule1, ...}]` replace contiguous sublists. The left-hand sides must describe lists. A third argument `n` limits the number of replacements.
- The replacement is put in as one element. Use `Sequence` to put in several or none.
- The list is scanned once from left to right. At each start the rules are tried in order, each with the longest sublist first. Replaced elements are not looked at again.
- Attributes: `Protected`.
