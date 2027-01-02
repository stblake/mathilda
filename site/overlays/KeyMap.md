### Worked examples

```mathematica
In[1]:= KeyMap[f, <|a -> 1, b -> 2|>]  (* transform each key, values kept *)
In[2]:= KeyMap[EvenQ, <|1 -> a, 2 -> b, 3 -> c, 4 -> d|>]  (* distinct keys may collapse; last value wins *)
```

```mathematica
In[3]:= KeyMap[ToUpperCase, <|"ab" -> 1, "cd" -> 2|>]
In[4]:= KeyMap[ToString, <|1 -> x, 2 -> y|>]  (* Integer keys become strings *)
In[5]:= KeyMap[f][<|a -> 1|>]  (* The operator form *)
In[6]:= KeyMap[Replace[{"nm" -> "name", "yr" -> "year"}], <|"nm" -> "Ada", "yr" -> 1815, "id" -> 7|>]  (* Rename some keys *)
In[7]:= KeyMap[Reverse, <|{1, 2} -> a, {3, 4} -> b|>]  (* Keys can be any expression *)
In[8]:= Map[f, <|a -> 1, b -> 2|>]  (* Map changes the values instead *)
In[9]:= KeyMap[f, <||>]
```

### Notes

Only the keys are transformed; the values ride along. If `f` sends two keys to the
same result the association re-canonicalises and the later entry's value survives, so
the output can be shorter than the input (as in the `EvenQ` example, where four keys
collapse to `False` and `True`).
