### Worked examples

```mathematica
In[1]:= $GuntherCascadeBudget  (* The default, in seconds of CPU time *)
In[2]:= Integrate`CascadeGateQ["GeneralisedGunther", (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x]  (* The stage looks at integrands with one radicand *)
```

```mathematica
In[1]:= Block[{$GuntherCascadeBudget = 5}, Integrate[1/(x (x^2 - 3 x + 2)^(1/3)), x]]  (* A larger budget for one integral *)
In[2]:= Integrate`$LastCascadeStage  (* The stage that found the answer *)
```

```mathematica
In[1]:= Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> "GeneralisedGunther"]  (* The method on its own does not use this variable *)
In[2]:= {Block[{$GuntherCascadeBudget = 5}, $GuntherCascadeBudget], $GuntherCascadeBudget}  (* Block restores the default *)
```

### Notes

- `Integrate[f, x]` with the default method runs a sequence of stages. The GeneralisedGunther stage runs just before the Trager stage, on algebraic integrands whose radicals all have the same radicand. It looks for a substitution that makes the integrand rational.
- When the budget runs out, or the stage finds nothing, the Trager stage runs as if this stage did not exist. This stage never claims that an integral is not elementary.
- The value must be a positive number or `Infinity`. Anything else counts as the default, 2.
- An answer that still contains `RootSum` is kept aside and compared with the one from the Trager stage.
- See also `$BertrandCascadeBudget`, `$TragerCascadeBudget`, `$BronsteinCascadeBudget`, `Integrate`.
