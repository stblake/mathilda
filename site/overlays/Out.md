### Worked examples

```mathematica
In[1]:= FullForm[Hold[%]]  (* the previous output: % is read as Out[-1] *)
```

```mathematica
In[1]:= FullForm[Hold[%%%]]  (* each extra % reaches one line further back *)
```

```mathematica
In[1]:= Hold[%3] === Hold[Out[3]]  (* the form %n is the nth output *)
```

```mathematica
In[1]:= Attributes[Out]  (* three attributes, including Listable *)
```

```mathematica
In[1]:= Out[{1, 2}]  (* the call threads over a list of line numbers; this batch session stores no history, so both stay symbolic *)
```

```mathematica
In[1]:= Out[x]  (* a non-integer argument stays unevaluated *)
```

### Notes

- `Out[n]` (`%n`) is the value of output line `n`. `Out[]` and `Out[-1]` (`%`) are the previous output, and `Out[-k]` (`%%...%`, `k` times) is the output `k` lines back. A negative `k` is counted back from `$Line`.
- Values are stored in the interactive REPL and in notebook cells, including a result suppressed by `;` or equal to `Null`. A line number with no stored value leaves `Out[n]` unevaluated.
- Batch evaluation (`-file` scripts and plain pipe requests, which this page's examples use) keeps no history and does not set `$Line`. There `%` and `Out[n]` stay symbolic.
- Attributes: `Listable`, `NHoldFirst`, `Protected`.
