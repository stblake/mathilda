### Worked examples

```mathematica
In[1]:= Insert[{a, b, c}, x, 2]  (* x goes before position 2 *)
```

```mathematica
In[1]:= Insert[{a, b, c}, x, -1]  (* -1 appends at the end *)
```

```mathematica
In[1]:= Insert[{a, b, c, d}, x, {{2}, {4}}]  (* insert at several positions at once *)
```

```mathematica
In[4]:= Insert[{{1, 2}, {3, 4}}, x, {2, 1}]  (* Inside the second row *)
In[5]:= Insert[f[a, b], x, 2]  (* Any head *)
In[6]:= Insert[{a, b, c}, x, {{1}, {1}, {-1}}]  (* The same position twice *)
In[7]:= Insert[<|a -> 1, b -> 2|>, c -> 3, 1]  (* A rule into an association *)
In[8]:= Insert[<|a -> 1, b -> 2|>, c -> 3, Key[b]]  (* Before the entry with key b *)
In[9]:= Insert[x, 2][{a, b}]  (* The operator form *)
In[10]:= Quiet[Insert[{a, b}, x, 5]]  (* There is no position 5, so it stays as it is, with a message *)
In[11]:= With[{list = {1, 3, 7, 9}, x = 5}, Insert[list, x, LengthWhile[list, # < x &] + 1]]  (* Into a sorted list *)
```

### Notes

`Insert[expr, elem, pos]` inserts `elem` so that it occupies position `pos` in
the result, shifting later elements along; negative positions count from the end,
so `pos = -1` appends. A position may be a path for nested insertion, and a list
of positions `{{p1}, {p2}, ...}` inserts a copy of `elem` at each (positions
refer to the original expression). The original head is preserved, so `Insert`
works on any expression, not just lists.
