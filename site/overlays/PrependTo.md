### Worked examples

```mathematica
In[1]:= v = {1, 2};  (* set up a variable *)
```

```mathematica
In[1]:= PrependTo[v, 0]  (* the new value is returned *)
```

```mathematica
In[1]:= v  (* and assigned back to the variable *)
```

```mathematica
In[1]:= pp = {}; Do[PrependTo[pp, i], {i, 4}]; pp  (* repeated prepending reverses the order of arrival *)
```

```mathematica
In[1]:= m = {{1, 2}, {3, 4}}; PrependTo[m[[1]], 0]; m  (* a part of a variable can be extended *)
```

```mathematica
In[1]:= as = <|"a" -> 1|>; PrependTo[as, "b" -> 2]; as  (* an association gets the new key first *)
```

```mathematica
In[1]:= PrependTo[unsetVar, 1]  (* a symbol without a value cannot be changed *)
```

### Notes

- `PrependTo[x, e]` is `x = Prepend[x, e]`, and returns the new value. `x` must be a variable with a value or a `Part` of one.
- A literal or a symbol without a value gives `PrependTo::rvalue`; a `Protected` variable gives `Set::wrsym`.
- Unlike `AppendTo`, a plain list is copied on every call, so a loop of n prepends is O(n^2); a LinkedList prepends in O(1).
- Attributes: `HoldFirst`, `Protected`.
