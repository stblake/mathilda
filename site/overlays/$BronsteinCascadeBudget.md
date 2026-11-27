### Worked examples

```mathematica
In[1]:= $BronsteinCascadeBudget  (* the default budget in seconds *)
```

```mathematica
In[1]:= {Integrate`CascadeGateQ["Bronstein", Sqrt[Log[x]]/x, x], Integrate`CascadeGateQ["Bronstein", Sin[x] Sqrt[Log[x]], x]}  (* the gate: a radical over a Log/Exp kernel, and no other functions *)
```

```mathematica
In[1]:= Block[{$BronsteinCascadeBudget = 5}, Integrate[Sqrt[Log[x]]/(x Log[x]), x]]  (* a tighter budget, scoped by Block *)
```

```mathematica
In[1]:= Block[{$BronsteinCascadeBudget = Infinity}, Integrate[(1 + Log[x])/Sqrt[x Log[x]], x]]  (* setting it to Infinity removes the budget *)
```

```mathematica
In[1]:= Integrate[Sqrt[Log[x]]/(x Log[x]), x, Method -> "Bronstein"]  (* an explicit Method is never budgeted *)
```

### Notes

- This is the wall-clock budget, in seconds, of the Bronstein stage of the `Automatic`
  `Integrate` cascade. The default is `10`. A positive number sets it, and `Infinity` removes it.
- When the budget runs out, the cascade tries its later elementary stages. If none of them
  closes the integral, Bronstein is resumed with no budget (stage 17b) at the outermost
  `Integrate`, before the special-function stage.
- The same budget bounds the whole-integrand Bronstein attempt after a term-by-term
  `Linearity` answer that contains a special function. An expiry there keeps that answer.
- The method itself is described in the advanced tutorial
  [Bronstein's algorithm](../../tutorials/integration-methods/bronstein.md).
- See also: `$TragerCascadeBudget`, `Integrate`.
