### Worked examples

```mathematica
In[1]:= SplitBy[{1, 3, 5, 2, 4, 7}, EvenQ]  (* runs of equal parity, adjacency only *)
```

```mathematica
In[1]:= SplitBy[{1, 2, 4, 3, 5}, EvenQ]  (* a new run starts each time the key changes *)
```

```mathematica
In[3]:= SplitBy[{1.2, 1.7, 2.1, 2.9, 3.5}, Floor]  (* runs with the same integer part *)
In[4]:= SplitBy[{1, 2, 3, 4, 5, 6}, {# > 3 &, OddQ}]  (* two functions: split by the first, then split each run by the second *)
In[5]:= StringJoin /@ SplitBy[Characters["ab12cd3"], DigitQ]  (* separating letters from digits *)
In[6]:= {First[#], Length[#]} & /@ SplitBy[{a, a, b, a, a, a}, Identity]  (* run-length encoding *)
In[7]:= GatherBy[{1, 3, 5, 2, 4, 7}, EvenQ]  (* GatherBy collects equal keys from the whole list *)
In[8]:= SplitBy[h[1, 3, 2], OddQ]  (* the head of the expression is used for the runs too *)
```

### Notes

`SplitBy[list, f]` splits `list` into runs of consecutive elements that share the same value
of `f[element]`. Only **adjacent** elements are grouped: in the first example the leading
odds `{1, 3, 5}` form one run, the evens `{2, 4}` the next, and the trailing odd `7` its own
run — unlike `GatherBy`, which would collect all the odds together regardless of position.

It differs from `Split` in comparing the evaluated keys `f[e]` rather than the elements
themselves. `SplitBy[list, {f1, f2, ...}]` splits by `f1`, then splits each run by `f2`, and
so on, nesting one level deeper per function. Element order is preserved within every run.
