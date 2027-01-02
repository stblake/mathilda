### Worked examples

```mathematica
In[1]:= KeyValueMap[f, <|a -> 1, b -> 2|>]  (* f sees each key and value *)
In[2]:= KeyValueMap[#1 -> #2^2 &, <|a -> 2, b -> 3|>]  (* rebuild rules from key and value *)
```

```mathematica
In[3]:= KeyValueMap[List, <|a -> 1, b -> 2|>]  (* Pairs *)
In[4]:= KeyValueMap[f][<|a -> 1|>]  (* The operator form *)
In[5]:= KeyValueMap[StringJoin[#1, "=", ToString[#2]] &, <|"x" -> 1, "y" -> 2|>]  (* Format a line for each entry *)
In[6]:= Total[KeyValueMap[Times, <|2 -> 3, 5 -> 2|>]]  (* Sum of key times value *)
In[7]:= Times @@ KeyValueMap[Power, <|2 -> 3, 5 -> 1|>]  (* A number from its factorisation *)
In[8]:= Association[KeyValueMap[#2 -> #1 &, <|a -> 1, b -> 2|>]]  (* Exchange keys and values *)
In[9]:= Map[f, <|a -> 1|>]  (* Map sees only the value and keeps the association *)
In[10]:= KeyValueMap[f, <||>]
```

### Notes

`f` is applied to each key and value together, and the results form a plain `List`
(not an association). This is the two-argument counterpart of mapping over an
association, which sees only the values.
