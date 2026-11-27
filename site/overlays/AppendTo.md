### Worked examples

```mathematica
In[1]:= v = {1, 2};  (* set up a variable *)
```

```mathematica
In[1]:= AppendTo[v, 3]  (* the new value is returned *)
```

```mathematica
In[1]:= v  (* and assigned back to the variable *)
```

```mathematica
In[1]:= m = {{1, 2}, {3, 4}}; AppendTo[m[[2]], 5]; m  (* a part of a variable can be extended *)
```

```mathematica
In[1]:= s = f[a]; AppendTo[s, b]; s  (* any head works *)
```

```mathematica
In[1]:= as = <|"a" -> 1|>; AppendTo[as, "b" -> 2]; as  (* an association appends a key *)
```

```mathematica
In[1]:= w = {}; Do[AppendTo[w, i^2], {i, 5}]; w  (* an accumulator loop *)
```

```mathematica
In[1]:= AppendTo[{1, 2}, 3]  (* a literal list is not a variable, so the call stays unevaluated *)
```

### Notes

- `AppendTo[x, e]` is `x = Append[x, e]`, and returns the new value. `x` must be a variable with a value or a `Part` of one; the `Part` indices are evaluated once.
- A literal or a symbol without a value gives `AppendTo::rvalue`; a `Protected` variable gives `Set::wrsym` before anything changes.
- A list owned only by the variable grows in place (a packed buffer doubles its capacity), so an accumulator loop is linear rather than quadratic; a LinkedList grows in O(1).
- Attributes: `HoldFirst`, `Protected`.
