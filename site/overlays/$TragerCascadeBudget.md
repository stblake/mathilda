### Worked examples

```mathematica
In[1]:= $TragerCascadeBudget  (* the default budget in seconds *)
```

```mathematica
In[1]:= Integrate`CascadeGateQ["Trager", x/Sqrt[x^4 + 1], x]  (* the structural gate in front of the Trager stage *)
```

```mathematica
In[1]:= Block[{$TragerCascadeBudget = 1}, Integrate[(2 x^3 - 1)/Sqrt[x^4 - 2 x], x]]  (* a tighter budget, scoped by Block *)
```

```mathematica
In[1]:= Block[{$TragerCascadeBudget = Infinity}, Integrate[(3 x^2 + 1)/Sqrt[x^3 + x + 1], x]]  (* setting it to Infinity removes the budget *)
```

```mathematica
In[1]:= Integrate[x/Sqrt[x^4 + 1], x, Method -> "Trager"]  (* an explicit Method is never budgeted *)
```

```mathematica
In[1]:= {Block[{$TragerCascadeBudget = 3}, $TragerCascadeBudget], $TragerCascadeBudget}  (* the default is restored when the Block exits *)
```

### Notes

- This is the wall-clock budget, in seconds, of the Trager stage of the `Automatic`
  `Integrate` cascade. The default is `10`. A positive number sets it, and `Infinity` removes it.
- An expired budget defers the stage. It does not decline it. The cascade first tries its
  cheaper later stages, and if none of them closes the integral, Trager is resumed with no
  budget (stage 17b) before the special-function stage. The resume happens only at the
  outermost `Integrate`.
- The budget is wall-clock time, so whether it expires depends on machine load. Because of
  the resumed attempt, an expiry at the top level does not lose an answer Trager can find,
  though a later stage may close the integral first and in a different form.
- The method itself is described in the advanced tutorial
  [Trager's algorithm](../../tutorials/integration-methods/trager.md).
- See also: `$BronsteinCascadeBudget`, `Integrate`, `TimeConstrained`.
