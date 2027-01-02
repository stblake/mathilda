### Worked examples

```mathematica
In[1]:= DeleteDuplicatesBy[{1, 2, 3, 4, 5, 6}, EvenQ]  (* first odd and first even survive *)
```

```mathematica
In[1]:= DeleteDuplicatesBy[{-1, 1, 2, -2, 3}, Abs]  (* keyed by |x| *)
```

```mathematica
In[3]:= DeleteDuplicatesBy[{"Ann", "bob", "ANN", "Bob"}, ToLowerCase]  (* Ignore upper and lower case *)
In[4]:= DeleteDuplicatesBy[{{1, a}, {2, b}, {1, c}}, First]  (* One row for each value in the first column *)
In[5]:= DeleteDuplicatesBy[<|a -> 1, b -> -1, c -> 2|>, Abs]  (* The values of an association are compared *)
In[6]:= DeleteDuplicatesBy[Abs][{3, -3, 4}]  (* The operator form *)
In[7]:= DeleteDuplicatesBy[{{1, 2}, {2, 1}, {1, 3}}, Sort]  (* Pairs without regard to order *)
In[8]:= DeleteDuplicatesBy[Range[20], DigitCount[#, 2, 1] &]  (* The smallest number with each count of binary ones *)
In[9]:= DeleteDuplicatesBy[{1.01, 1.02, 2.5, 2.49}, Round[#, 0.5] &]  (* Merge nearly equal numbers *)
In[10]:= DeleteDuplicatesBy[{a, b, a}, Identity] === DeleteDuplicates[{a, b, a}]
```

### Notes

`DeleteDuplicatesBy[list, f]` keeps the first element for each distinct value of
`f[element]`, preserving order — the deduplicating cousin of `GatherBy`, returning
one representative per group instead of the groups themselves. With
`f = Abs` it collapses `±x` to whichever sign appears first. Over an association
`f` is applied to each value and the surviving entries are returned as an
association with keys preserved. Use `DeleteDuplicates` for the plain
`f = Identity` case.
