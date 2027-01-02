### Worked examples

```mathematica
In[1]:= Reverse[{a, b, c, d}]
In[2]:= Reverse[{{1, 2}, {3, 4}}]  (* only the top level is reversed: the rows change places *)
In[3]:= Reverse[{{1, 2}, {3, 4}}, 2]  (* level 2: each row is reversed *)
In[4]:= Reverse[{{1, 2}, {3, 4}}, {1, 2}]  (* both levels: the matrix is rotated by 180 degrees *)
In[5]:= Reverse[f[a, b, c]]  (* any head *)
In[6]:= Reverse[<|"a" -> 1, "b" -> 2|>]  (* the entries of an association *)
In[7]:= FromDigits[Reverse[IntegerDigits[1234]]]  (* reversing the digits of a number *)
In[8]:= Select[Range[100, 200], IntegerDigits[#] === Reverse[IntegerDigits[#]] &]  (* the palindromes between 100 and 200 *)
```

### Notes

- `Reverse[expr]` reverses the elements at the top level, `Reverse[expr, n]` those at level `n`, and `Reverse[expr, {n1, n2, ...}]` those at each of the listed levels.
- Levels must be positive integers; anything else gives `Reverse::ilsmp`. An atom has no elements and gives an error message. In both cases the call stays unevaluated.
- For a string use `StringReverse`. To sort in descending order use `ReverseSort` instead of reversing a sorted list.
