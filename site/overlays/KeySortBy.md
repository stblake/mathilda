### Worked examples

```mathematica
In[1]:= KeySortBy[<|"bbb" -> 1, "a" -> 2, "cc" -> 3|>, StringLength]  (* order keys by length *)
```

```mathematica
In[2]:= KeySortBy[<|-3 -> a, 1 -> b, 2 -> c|>, Abs]
In[3]:= KeySortBy[<|1 -> a, 2 -> b, 3 -> c|>, Minus]  (* Largest key first *)
In[4]:= KeySortBy[<|{1, 9} -> a, {2, 3} -> b, {0, 5} -> c|>, Last]  (* By the second entry of each key *)
In[5]:= KeySortBy[<|"bb" -> 1, "a" -> 2, "cc" -> 3|>, StringLength]  (* Equal lengths keep their order *)
In[6]:= KeySortBy[StringLength][<|"bb" -> 1, "a" -> 2|>]  (* The operator form *)
In[7]:= KeySortBy[<|"mar" -> 3, "jan" -> 1, "feb" -> 2|>, First[FirstPosition[{"jan", "feb", "mar"}, #]] &]  (* An order of your own *)
In[8]:= KeySortBy[<|b -> 1, a -> 2|>, Identity] === KeySort[<|b -> 1, a -> 2|>]
In[9]:= KeySortBy[<||>, f]
```

### Notes

Entries are ordered by `f` applied to each key, with ties keeping the association's
original order (the sort is stable). `f` is evaluated once per key. Contrast
`KeySort` (sort by the keys directly) and `SortBy` (sort by a function of the
values).
