# $BronsteinCascadeBudget

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$BronsteinCascadeBudget is the CPU-time budget in seconds (default 10) of the Bronstein stage of the Automatic Integrate cascade. Past it the cascade moves on to its later stages, and if none of them closes the integral, Bronstein is resumed with no budget before the special-function stages. Infinity removes the budget. An explicit Method -\> "Bronstein" is unbudgeted.

## Examples (9)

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

### Applications (5)

The default budget in seconds

```mathematica
In[5]:= $BronsteinCascadeBudget
Out[5]= 10
```

The gate: a radical over a Log/Exp kernel, and no other functions

```mathematica
In[6]:= {Integrate`CascadeGateQ["Bronstein", Sqrt[Log[x]]/x, x], Integrate`CascadeGateQ["Bronstein", Sin[x] Sqrt[Log[x]], x]}
Out[6]= {True, False}
```

A tighter budget, scoped by Block

```mathematica
In[7]:= Block[{$BronsteinCascadeBudget = 5}, Integrate[Sqrt[Log[x]]/(x Log[x]), x]]
Out[7]= 2 Sqrt[Log[x]]
```

Setting it to Infinity removes the budget

```mathematica
In[8]:= Block[{$BronsteinCascadeBudget = Infinity}, Integrate[(1 + Log[x])/Sqrt[x Log[x]], x]]
Out[8]= 2 Sqrt[x Log[x]]
```

An explicit Method is never budgeted

```mathematica
In[9]:= Integrate[Sqrt[Log[x]]/(x Log[x]), x, Method -> "Bronstein"]
Out[9]= 2 Sqrt[Log[x]]
```

## Implementation notes

**Algorithm.** `$BronsteinCascadeBudget` is a plain variable with no builtin. At init, `integrate_init` sets its OwnValue to `BRONSTEIN_CASCADE_BUDGET_DEFAULT` (10). `cascade_budget` reads it on each use: a positive number is seconds, `Infinity` is no limit, and anything else falls back to the default. It is read at two sites.
- **The cascade stage.** `try_bronstein_cascade` runs behind `cascade_gate_bronstein`, which requires a radical whose radicand contains a `Log`/`Exp` kernel of `x`. The method runs under ``TimeConstrained[Integrate`Bronstein[f, x], budget, ...]`` through `run_cascade_decider`. An expiry sets `bronstein_expired`. If no later elementary stage closes the integrand, `try_cascade_resumed("Integrate`Bronstein", ...)` reruns it unbudgeted at stage `17b`, at the outermost `Integrate` only.
- **The Linearity whole-integrand decision.** When `Linearity` produced a special-function answer for an integrand with a radical, `lin_whole_decision` tries Bronstein on the whole integrand under the same budget. An expiry there keeps the special answer, so this site has no resume.

In `Pipeline.m`, `brPresentable` limits its optional real-form presentation step, so that a slow presentation cannot use up this budget and lose a verified answer.

**Data structures.** One OwnValue on the symbol, plus the cascade's local `bronstein_expired` flag.

**Complexity / limits.** One symbol evaluation per read. Wall-clock semantics, as for `$TragerCascadeBudget`. An explicit `Method -> "Bronstein"` is never budgeted. The symbol has no attributes, so `Block` scopes a change.

**Attributes:** none registered.

## References

**See also:** [$TragerCascadeBudget](../../calculus/$TragerCascadeBudget/), [Automatic](../../expression-information/Automatic/), [Integrate](../../calculus/Integrate/), [Block](../../scoping-constructs/Block/), [Infinity](../../mathematical-constants/Infinity/), [Log](../../elementary-functions/Log/), [Exp](../../elementary-functions/Exp/), [TimeConstrained](../../time-and-date/TimeConstrained/)

- Source: [`src/calculus/integrate.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/integrate.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)

## Notes & additional examples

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
