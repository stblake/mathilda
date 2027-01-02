### Worked examples

```mathematica
In[1]:= Options[Plot, {PlotLegends, Filling}]  (* Options that are off unless you set them *)
In[2]:= Drop[{{a, b, c}, {d, e, f}}, None, 1]  (* Drop no rows and one column *)
In[3]:= Take[{{a, b, c}, {d, e, f}}, None, 1]  (* Take no rows *)
In[4]:= f[x_, OptionsPattern[{Label -> None}]] := If[OptionValue[Label] === None, x, OptionValue[Label] -> x]; {f[3], f[3, Label -> "n"]}  (* As a default in your own function *)
In[5]:= Check[Quiet[1/0, None], "message seen"]  (* Here None means that no message is suppressed *)
```

### Notes

`None` is a symbol without a value. As an option setting it turns a feature off, as in
`PlotLegends -> None` or `EvaluationMonitor -> None`. In specifications it means "nothing", the
opposite of `All`. It is different from `Null`, which is the result of an expression that returns
nothing, and from `False`, which is used for options that are either on or off.
