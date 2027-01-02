### Worked examples

```mathematica
In[1]:= KeySelect[<|1 -> a, 2 -> b, 3 -> c, 4 -> d|>, EvenQ]  (* keep even-numbered keys *)
In[2]:= KeySelect[<|1 -> a, 2 -> b, 3 -> c, 4 -> d|>, OddQ]
```

```mathematica
In[3]:= KeySelect[<|"apple" -> 3, "pear" -> 5, "avocado" -> 2|>, StringStartsQ["a"]]
In[4]:= KeySelect[EvenQ][<|1 -> a, 2 -> b|>]  (* The operator form *)
In[5]:= KeySelect[<|a -> 1, 2 -> x, "s" -> y|>, StringQ]  (* By type of key *)
In[6]:= KeySelect[<|1 -> a, 2 -> b, 3 -> c|>, # > 1 &]
In[7]:= KeySelect[<|2020 -> 11, 2021 -> 14, 2022 -> 9|>, 2021 <= # <= 2022 &]  (* Years in a range *)
In[8]:= KeySelect[<|a -> 1, b -> 2|>, MemberQ[{b, c}, #] &] === KeyTake[<|a -> 1, b -> 2|>, {b, c}]
In[9]:= Select[<|1 -> 10, 2 -> 25|>, OddQ]  (* Select tests the values instead *)
In[10]:= KeySelect[<|a -> 1|>, EvenQ]  (* Nothing passes *)
```

### Notes

The predicate is applied to each key; an entry is kept only when the result is
exactly `True`. Order is preserved. To filter by the values rather than the keys, use
`Select` over the association.
