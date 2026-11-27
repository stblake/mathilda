### Worked examples

```mathematica
In[1]:= {OptionQ[a -> 1], OptionQ[b :> 2], OptionQ["s" -> 2]}  (* a rule or delayed rule with a symbol or string name *)
```

```mathematica
In[1]:= {OptionQ[{a -> 1, b -> 2}], OptionQ[{{a -> 1}, b -> 2}], OptionQ[{}]}  (* nested lists of option rules, and the empty list, qualify *)
```

```mathematica
In[1]:= {OptionQ[x], OptionQ[1 -> 2], OptionQ[{a -> 1, 3}]}  (* a bare symbol, a numeric left-hand side or a stray element do not *)
```

```mathematica
In[1]:= fo[x_, opts___?OptionQ] := {x, {opts}}; {fo[1, a -> 2, b -> 3], fo[1, 2]}  (* the classic use: a trailing option sequence in a definition *)
```

### Notes

- `OptionQ[e]` is `True` for a `Rule` or `RuleDelayed` whose name is a symbol or string, and for a list (nested to any depth, empty included) of such rules; otherwise `False`.
- It is the usual test in `opts___?OptionQ`. For new code, `OptionsPattern[]` with `OptionValue` is the richer mechanism.
- Attributes: `Protected`.
