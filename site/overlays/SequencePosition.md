### Worked examples

```mathematica
In[1]:= SequencePosition[{a, b, c, a, b}, {a, b}]  (* First and last index of each place where the sublist occurs *)
In[2]:= SequencePosition[{5, 1, 1, 1, 2, 2}, {x_, x_ ..}]  (* A pattern: runs of at least two equal elements *)
In[3]:= SequencePosition[{a, a, a}, {a, a}]  (* A match is skipped before the search goes on *)
In[4]:= SequencePosition[{a, a, a}, {a, a}, Overlaps -> True]
In[5]:= SequencePosition[{a, b, c, a, b}, {a, b}, 1]  (* At most one match *)
In[6]:= SequencePosition[{3, 5, 4, 6, 2}, {x_, y_} /; x > y, Overlaps -> True]  (* The places where the values fall *)
In[7]:= list = {7, 8, 9, 1, 2}; Map[Take[list, #] &, SequencePosition[list, {x_, y_, z_} /; x < y < z]]  (* A pair of indices can be used in Take *)
In[8]:= SequencePosition[{1, 2, 3}, {4}]
In[9]:= SequencePosition[Characters["GATTACA"], {"T", "T"}]
In[10]:= StringPosition["GATTACA", "TT"]  (* The same question for a string *)
In[11]:= Attributes[SequencePosition]
```

### Options

| option | default | meaning |
|---|---|---|
| `Overlaps` | `False` | `False` continues after the end of a match. `True` continues with the element after the start of the match, so matches may overlap; there is still at most one match for each start. |

### Notes

- `SequencePosition[list, patt]` gives a list of pairs `{first, last}`. Each pair can be used in `Take` or as a span in `Part`.
- The search goes from left to right and tries the longest sublist first at each start. Empty sublists are not tested.
- `Position` looks for single elements, also in deeper levels.
- Attributes: `Protected`.
