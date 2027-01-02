### Worked examples

```mathematica
In[1]:= CountsBy[{1, 2, 3, 4, 5}, EvenQ]
```

```mathematica
In[1]:= CountsBy[{-2, -1, 0, 1, 2}, Sign]
```

```mathematica
In[1]:= CountsBy[Range[10], Mod[#, 3] &]
```

```mathematica
In[4]:= CountsBy[{"fig", "apple", "pear", "plum", "date"}, StringLength]  (* Words by length *)
In[5]:= CountsBy[<|a -> 1, b -> 2, c -> 3|>, OddQ]  (* The values of an association are counted *)
In[6]:= CountsBy[EvenQ][{1, 2, 3}]  (* The operator form *)
In[7]:= KeySort[CountsBy[{3.1, 1.2, 3.7, 1.9, 2.2, 3.3}, Floor]]  (* A histogram with bins of width 1 *)
In[8]:= CountsBy[Prime[Range[2, 100]], Mod[#, 4] &]  (* Odd primes that leave 1 and 3 on division by 4 *)
In[9]:= CountsBy[{x, x^2, y, x + y, y^3}, Head]  (* Expressions by head *)
In[10]:= CountsBy[{1, 1, 2}, Identity] === Counts[{1, 1, 2}]
In[11]:= CountsBy[{}, f]
```

### Notes

`CountsBy[list, f]` returns `<|f[x] -> count|>` — a histogram keyed by the value
of `f` applied to each element, in first-appearance order of the `f`-values. It
is `Counts` after bucketing by `f`: `CountsBy[list, Sign]` tallies how many
elements are negative, zero, and positive. Over an association the values are
tallied by `f`.
