### Worked examples

```mathematica
In[1]:= StringCases["abababa", "aba"]  (* without the option the search goes on after each match *)
In[2]:= StringCases["abababa", "aba", Overlaps -> True]  (* matches may share characters *)
In[3]:= StringCases["abc", __, Overlaps -> True]  (* one match, the first found, from each starting point *)
In[4]:= StringCases["abc", __, Overlaps -> All]  (* every substring that matches *)
In[5]:= StringCount["aaaa", "aa", Overlaps -> #] & /@ {False, True}
In[6]:= StringPosition["abababa", "aba", Overlaps -> False]  (* StringPosition allows overlaps unless told not to *)
In[7]:= Select[StringCases["racecar", __, Overlaps -> All], StringLength[#] > 1 && # === StringReverse[#] &]  (* all palindromes inside a word *)
```

### Notes

`Overlaps` is an option of `StringCases`, `StringCount` and `StringPosition`.

| Value | Meaning |
|---|---|
| `False` | the next search starts where the last match ended |
| `True` | the next search starts one character after the last match began, so each starting point gives at most one match |
| `All` | every matching substring of every length is given |

The default is `False` for `StringCases` and `StringCount` and `True` for `StringPosition`.
`All` tests every pair of start and end points; a string of `n` characters has `n(n + 1)/2`, so
keep the string short.
