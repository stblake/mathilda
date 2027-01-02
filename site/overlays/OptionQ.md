### Worked examples

```mathematica
In[1]:= {OptionQ[a -> 1], OptionQ[b :> 2], OptionQ["s" -> 2]}  (* A rule or delayed rule whose name is a symbol or a string *)
In[2]:= {OptionQ[{a -> 1, b -> 2}], OptionQ[{{a -> 1}, b -> 2}], OptionQ[{}]}  (* Lists of such rules, nested lists and the empty list qualify *)
In[3]:= {OptionQ[x], OptionQ[1 -> 2], OptionQ[{a -> 1, 3}]}  (* A bare symbol, a numeric name or a stray element does not *)
In[4]:= Select[{a -> 1, 2, {b :> 3}, c}, OptionQ]  (* Picking the options out of mixed arguments *)
In[5]:= fo[x_, opts___?OptionQ] := {x, {opts}}; {fo[1, a -> 2, b -> 3], fo[1, 2]}  (* The usual place: the second call does not match *)
In[6]:= size = 3; OptionQ[size -> 1]  (* The argument is evaluated first, so this is the rule 3 -> 1 *)
In[7]:= OptionQ[Options[NIntegrate]]
In[8]:= OptionQ[<|a -> 1|>]  (* An association is not a list of rules *)
In[9]:= plotSize[opts___?OptionQ] := "Size" /. {opts} /. {"Size" -> 10}; {plotSize[], plotSize["Size" -> 20]}  (* Defaults supplied by a second replacement *)
```

### Notes

- `OptionQ[e]` is `True` for a `Rule` or `RuleDelayed` whose left-hand side is a symbol or a string, and for a list, nested to any depth and possibly empty, of such rules. Otherwise it is `False`.
- It is the usual test in `opts___?OptionQ`. In new code `OptionsPattern[]` with `OptionValue` does the same job and looks up the defaults as well.
- Attributes: `Protected`.
