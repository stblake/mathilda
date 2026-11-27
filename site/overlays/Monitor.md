### Worked examples

```mathematica
In[1]:= Monitor[Table[Prime[k], {k, 10}], k]  (* the value of the first argument is returned *)
```

```mathematica
In[1]:= Monitor[Sum[1/k^2, {k, 1, 1000}], k] // N
```

```mathematica
In[1]:= k = 99; Monitor[Do[s = k, {k, 3}], Print[k]]; {s, k}  (* here the monitor expression is never evaluated, so nothing prints *)
```

```mathematica
In[1]:= Monitor[Monitor[2 + 2, inner], outer]  (* nesting is allowed; the innermost monitor is shown *)
```

```mathematica
In[1]:= Check[Monitor[x], "wrong argument count"]  (* one argument is Monitor::argrx *)
```

```mathematica
In[1]:= Attributes[Monitor]
```

### Notes

- `Monitor[expr, mon]` evaluates `expr` and returns its value. In the interactive REPL, once an evaluation has run for 200 ms, the status line shows the current value of `mon`, refreshed about ten times a second. `mon` is evaluated on the main thread at a loop step or at the evaluator's periodic check, with its messages suppressed.
- In pipe (notebook) mode, `-file` scripts and an embedding host, `mon` is never evaluated, so `Monitor[expr, mon]` is just `expr`. These examples run in pipe mode.
- Attributes: `HoldAll`, `Protected`. `Monitor` does not compile inside `Compile[]`.
- See also: `Echo`, `Print`, `PrintTemporary`, `TimeConstrained`.
