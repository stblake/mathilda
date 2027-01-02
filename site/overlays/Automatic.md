### Worked examples

```mathematica
In[1]:= Options[FindRoot, {Method, Jacobian}]  (* Many options are Automatic unless you set them *)
In[2]:= FindRoot[Cos[x] - x, {x, 1}, Method -> Automatic]  (* The same as leaving the option out *)
In[3]:= SetOptions[Simplify, TimeConstraint -> 20]; Options[Simplify, ComplexityFunction]  (* Other options keep the setting Automatic *)
In[4]:= grid[n_, OptionsPattern[{Spacing -> Automatic}]] := With[{s = OptionValue[Spacing]}, Range[0, 1, If[s === Automatic, 1/n, s]]]; {grid[4], grid[4, Spacing -> 1/2]}  (* A computed default in your own function *)
```

### Notes

`Automatic` is a symbol without a value. As an option setting it asks the function to choose: a
method suited to the input, a plot range that fits the data, or an accuracy goal derived from the
working precision. What it stands for is described on the page of each function. Giving
`opt -> Automatic` explicitly is useful to undo a default that was changed with `SetOptions`.
