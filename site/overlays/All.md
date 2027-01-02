### Worked examples

```mathematica
In[1]:= m = {{1, 2, 3}, {4, 5, 6}}; m[[All, 2]]  (* The second column: all rows, element 2 *)
In[2]:= m[[All, 1]] = 0; m  (* Assign to a whole column *)
In[3]:= Take[{{a, b, c}, {d, e, f}}, All, 2]  (* All rows, the first two columns *)
In[4]:= StringSplit["a,b,,c,", ",", All]  (* Keep the empty string at the end *)
In[5]:= Level[f[g[x], y], All]  (* Every level, including the whole expression *)
In[6]:= <|"p" -> {1, 2}, "q" -> {3, 4}|>[[All, 1]]  (* The first element of each value of an association *)
```

### Notes

`All` is a symbol without a value. It means "everything" in a place where a function expects a part
specification, a level specification or an option value:

| where | meaning |
|---|---|
| `expr[[All, ...]]`, `Take`, `Drop` | all elements at that level |
| `Level`, `Cases`, `Count`, `Position` | all levels, the whole expression included |
| `StringSplit[s, patt, All]` | keep empty strings at the ends |
| `Quiet[expr, All]` | all messages |
| `PlotRange -> All` | show all points |

`None` is the opposite in several of these places.
