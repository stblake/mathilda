### Worked examples

```mathematica
In[1]:= KeyTake[<|a -> 1, b -> 2, c -> 3|>, {a, c}]  (* Keep only a and c *)
In[2]:= KeyTake[<|a -> 1, b -> 2, c -> 3|>, {c, a}]  (* In the order asked for *)
In[3]:= KeyTake[<|a -> 1, b -> 2, c -> 3|>, b]  (* A single key *)
In[4]:= KeyTake[<|a -> 1, b -> 2|>, {a, z}]  (* A key that is not there is skipped *)
In[5]:= KeyTake[{<|"id" -> 1, "name" -> "x"|>, <|"id" -> 2, "name" -> "y"|>}, "id"]  (* A list of records: choose columns *)
In[6]:= KeyTake[{a}][<|a -> 1, b -> 2|>]  (* The operator form *)
In[7]:= KeyTake[<|{1, 2} -> x, 3 -> y|>, {{1, 2}}]  (* A key that is a list needs another list around it *)
In[8]:= KeyDrop[<|a -> 1, b -> 2, c -> 3|>, {a, c}]  (* The complement *)
In[9]:= Lookup[<|a -> 1, b -> 2|>, {b, z}, 0]  (* Lookup gives values, with a default *)
In[10]:= KeyTake[<|a -> 1|>, {}]
```

### Notes

- The entries of the result stand in the order of the list of keys, not in the order of the association. A key that is listed twice appears once, at its last place in the list.
- Keys that are not in the association are ignored without a message.
- For a list of associations the same keys are taken from each.
- See also `KeyDrop`, `KeySelect`, `Lookup`, `Take`.
