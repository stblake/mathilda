### Worked examples

```mathematica
In[1]:= Echo[3]  (* prints >> 3 and returns 3 *)
```

```mathematica
In[1]:= Echo[5] + 1  (* the value passes through, so Echo can be dropped into a computation *)
```

```mathematica
In[1]:= Echo[Range[5], "in:"] // Total  (* a label is printed before the value *)
```

```mathematica
In[1]:= Echo[{1, 2, 3}, "total:", Total]  (* the third argument changes only what is printed; the list itself is returned *)
```

```mathematica
In[1]:= Echo[Expand[(x + 1)^3], "terms:", Length]  (* useful to print a summary of a large intermediate result *)
```

```mathematica
In[1]:= Attributes[Echo]  (* no hold attributes, so the argument is evaluated first *)
```

### Notes

- `Echo[expr]` prints `>> expr` through `Print` and returns `expr`. `Echo[expr, label]` prints `>> label expr`, and `Echo[expr, label, f]` prints `>> label f[expr]` but still returns `expr`.
- The argument is evaluated before `Echo` sees it, so the printed value is the evaluated one.
- A call with no arguments, or with more than three, emits `Echo::argb` and stays unevaluated.
- See also `EchoTiming`, which prints the elapsed time instead of the value.
