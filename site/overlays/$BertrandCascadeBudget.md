### Worked examples

```mathematica
In[1]:= $BertrandCascadeBudget  (* The default, in seconds of CPU time *)
In[2]:= Integrate`CascadeGateQ["Bertrand", 1/Sqrt[x^3 + 1], x]  (* The stage looks at algebraic integrands with one square root *)
In[3]:= Integrate`CascadeGateQ["Bertrand", 1/(x^3 + 1), x]  (* It skips a rational one *)
```

```mathematica
In[1]:= Block[{$BertrandCascadeBudget = 3}, Integrate[(2 - x^3)/((1 + x^3) Sqrt[1 + x^2 + x^3]), x]]  (* A smaller budget for one integral *)
In[2]:= Integrate`$LastCascadeStage  (* The stage that found the answer *)
```

```mathematica
In[1]:= Integrate[(5 x^4 + 1)/Sqrt[x^5 + x], x, Method -> "Bertrand"]  (* An explicit method has no budget *)
In[2]:= {Block[{$BertrandCascadeBudget = Infinity}, $BertrandCascadeBudget], $BertrandCascadeBudget}  (* Infinity removes the limit; Block restores the default *)
```

### Notes

- `Integrate[f, x]` with the default method runs a sequence of stages. The Bertrand stage comes just before the Trager stage. It integrates a function of `x` and one square root `Sqrt[p[x]]` with `p` of degree 3 or more, or proves that no elementary antiderivative exists.
- When the budget runs out, or the stage finds nothing, the Trager stage runs next. So the budget decides how long to wait, and seldom whether an answer is found.
- The value must be a positive number or `Infinity`. Anything else counts as the default, 10.
- Raise it for a hard integral that the Trager stage does not finish. Lower it for many easy integrals.
- See also `$GuntherCascadeBudget`, `$TragerCascadeBudget`, `$BronsteinCascadeBudget`, `Integrate`.
