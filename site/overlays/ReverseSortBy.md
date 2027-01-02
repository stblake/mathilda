### Worked examples

```mathematica
In[1]:= ReverseSortBy[{"fig", "banana", "kiwi"}, StringLength]  (* The longest string first *)
In[2]:= ReverseSortBy[{{1, x}, {3, y}, {2, z}}, First]
In[3]:= ReverseSortBy[Tally[Characters["banana"]], Last]  (* The most frequent letter first *)
In[4]:= ReverseSortBy[{{1, 2}, {2, 1}, {1, 3}}, {First, Last}]  (* With a list of functions the second decides when the first gives equal values *)
In[5]:= ReverseSortBy[{2, -2, 1, -1}, Abs]  (* Equal keys: the elements themselves are compared, in reverse order too *)
In[6]:= ReverseSortBy[<|"a" -> 2, "b" -> 5, "c" -> 3|>, Identity]  (* An association is sorted by its values and keeps its keys *)
In[7]:= {ReverseSortBy[{1, 3, 2}, Identity, Less], ReverseSortBy[{1, 3, 2}, Identity, Greater]}  (* An ordering function for the keys, reversed *)
In[8]:= ReverseSortBy[Last][{{a, 1}, {b, 3}}]  (* The operator form *)
In[9]:= Take[ReverseSortBy[Range[20], DivisorSigma[0, #] &], 3]  (* The three numbers up to 20 with the most divisors *)
In[10]:= ReverseSortBy[h[3, 1, 2], Identity]  (* Any head will do *)
In[11]:= ReverseSortBy[{}, f]
In[12]:= Attributes[ReverseSortBy]
```

### Notes

- `ReverseSortBy[list, f]` sorts by the values `f[element]` from the last to the first in canonical order. It is the same as `Reverse[SortBy[list, f]]`.
- `ReverseSortBy[list, f, p]` orders the keys with the function `p`, reversed.
- Keys are compared in canonical order, not by size. For exact numbers and machine numbers the two agree, but `Sqrt[2]` and `3` are ordered as expressions. Use `N[f[#]] &` in such a case.
- An atom as the first argument issues `ReverseSortBy::normal`.
- Attributes: `Protected`.
