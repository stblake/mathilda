### Worked examples

```mathematica
In[1]:= SequenceCases[{1, 2, 3, 1, 5}, {x_, y_} /; x < y]  (* The sublists of neighbours that match *)
In[2]:= SequenceCases[{1, 1, 2, 2, 2, 3}, {x_ ..}]  (* At each place the longest match is taken: runs of equal elements *)
In[3]:= SequenceCases[{1, 2, 3, 1, 5}, {x_, y_} /; x < y :> x + y]  (* With a rule its right-hand side is collected *)
In[4]:= SequenceCases[{1, 2, 3, 4}, {_, _}]  (* A match is skipped before the search goes on *)
In[5]:= SequenceCases[{1, 2, 3, 4}, {_, _}, Overlaps -> True]  (* Here the search goes on one element further *)
In[6]:= SequenceCases[{1, 2, 3, 1, 5}, {x_, y_} /; x < y, 1]  (* At most one match *)
In[7]:= SequenceCases[{1, 2, 4, 3, 5, 1}, _?OrderedQ]  (* The pattern is matched with the sublist as a whole: increasing runs *)
In[8]:= SequenceCases[{"x", 3, "y", "z", 5, 7}, {s_String, n__Integer} :> {s, {n}}]  (* A name and the numbers that follow it *)
In[9]:= SequenceCases[{a, b, c}, {d}]
In[10]:= SequenceCases[{}, {_}]
In[11]:= Cases[{1, 2, 3, 1, 5}, x_ /; x > 2]  (* Cases looks at single elements *)
In[12]:= Attributes[SequenceCases]
```

### Options

| option | default | meaning |
|---|---|---|
| `Overlaps` | `False` | `False` continues after the end of a match. `True` continues with the element after the start of the match, so matches may overlap; there is still at most one match for each start. |

### Notes

- The pattern must describe a list, for example `{x_, y_}` or `{__Integer}`. It is compared with the contiguous sublists of `list`.
- The search goes from left to right and tries the longest sublist first at each start. Empty sublists are not tested.
- `SequencePosition` gives the places of the matches and `SequenceReplace` replaces them.
- Attributes: `Protected`.
