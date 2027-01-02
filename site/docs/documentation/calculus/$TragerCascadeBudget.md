# $TragerCascadeBudget

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$TragerCascadeBudget is the CPU-time budget in seconds (default 10) of the Trager stage of the Automatic Integrate cascade. Past it the cascade moves on to its later stages, and if none of them closes the integral, Trager is resumed with no budget before the special-function stages. Infinity removes the budget. An explicit Method -\> "Trager" is unbudgeted.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= {$TragerCascadeBudget, $BronsteinCascadeBudget}
Out[1]= {10, 10}

In[2]:= Block[{$TragerCascadeBudget = 1}, Integrate[(2 x^3 - 1)/Sqrt[x^4 - 2 x], x]]
Out[2]= Sqrt[-2 x + x^4]

In[3]:= Block[{$TragerCascadeBudget = Infinity, $BronsteinCascadeBudget = Infinity}, Integrate[(1 + Log[x])/Sqrt[x Log[x]], x]]
Out[3]= 2 Sqrt[x Log[x]]

In[4]:= {Integrate`CascadeGateQ["Trager", x/Sqrt[x^4 + 1], x], Integrate`CascadeGateQ["Bronstein", Sin[x] Sqrt[Log[x]], x]}
Out[4]= {True, False}
```

### Applications (6)

The default budget in seconds

```mathematica
In[5]:= $TragerCascadeBudget
Out[5]= 10
```

The structural gate in front of the Trager stage

```mathematica
In[6]:= Integrate`CascadeGateQ["Trager", x/Sqrt[x^4 + 1], x]
Out[6]= True
```

A tighter budget, scoped by Block

```mathematica
In[7]:= Block[{$TragerCascadeBudget = 1}, Integrate[(2 x^3 - 1)/Sqrt[x^4 - 2 x], x]]
Out[7]= Sqrt[-2 x + x^4]
```

Setting it to Infinity removes the budget

```mathematica
In[8]:= Block[{$TragerCascadeBudget = Infinity}, Integrate[(3 x^2 + 1)/Sqrt[x^3 + x + 1], x]]
Out[8]= 2 Sqrt[1 + x + x^3]
```

An explicit Method is never budgeted

```mathematica
In[9]:= Integrate[x/Sqrt[x^4 + 1], x, Method -> "Trager"]
Out[9]= 1/2 Log[x^2 + Sqrt[1 + x^4]]
```

The default is restored when the Block exits

```mathematica
In[10]:= {Block[{$TragerCascadeBudget = 3}, $TragerCascadeBudget], $TragerCascadeBudget}
Out[10]= {3, 10}
```

## Implementation notes

**Algorithm.** `$TragerCascadeBudget` is a plain variable with no builtin. At init, `integrate_init` gives it the OwnValue `TRAGER_CASCADE_BUDGET_DEFAULT` (10). On each pass of the `Automatic` `Integrate` cascade, `cascade_budget("$TragerCascadeBudget", 10)` reads it: a positive Integer or Real is the budget in seconds, `Infinity` means no limit (0), and anything else falls back to 10. `try_trager_cascade` runs `cascade_gate_trager` first. If the gate passes, `run_cascade_decider` evaluates ``TimeConstrained[Integrate`Trager[f, x], budget, Integrate`Private`$CascadeBudgetExpired]``. When the sentinel comes back, `trager_expired` is set and the cascade continues with its later elementary stages. If none of them closes the integrand, and this is the outermost `Integrate` (`g_integrate_depth == 1`), `try_cascade_resumed("Integrate`Trager", ...)` reruns the method with budget 0 (unlimited) at stage `17b Trager/Bronstein resumed`, before `ParallelMixedSpecial`.

**Data structures.** One OwnValue on the symbol. The cascade keeps a local `trager_expired` flag for each top-level pass.

**Complexity / limits.** Reading the budget costs one symbol evaluation per cascade pass. The budget is wall-clock time, so the same integrand can expire under machine load and then be finished by the resumed run. Only the outermost `Integrate` resumes, so a nested speculative sub-integral declines when its budget runs out. An explicit `Method -> "Trager"` ignores the variable. The symbol has no attributes, so `Block[{$TragerCascadeBudget = t}, ...]` scopes a change.

**Attributes:** none registered.

## References

**See also:** [$BronsteinCascadeBudget](../../calculus/$BronsteinCascadeBudget/), [Automatic](../../expression-information/Automatic/), [Integrate](../../calculus/Integrate/), [Block](../../scoping-constructs/Block/), [Infinity](../../mathematical-constants/Infinity/), [Log](../../elementary-functions/Log/), [Exp](../../elementary-functions/Exp/), [TimeConstrained](../../time-and-date/TimeConstrained/)

- Source: [`src/calculus/integrate.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/integrate.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)

## Notes & additional examples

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
