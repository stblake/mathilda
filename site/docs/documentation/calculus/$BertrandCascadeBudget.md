# $BertrandCascadeBudget

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

$BertrandCascadeBudget is the CPU-time budget in seconds (default 10) of the Bertrand stage of the Automatic Integrate cascade, which runs just before Trager on integrands with one square root. Past it, or on a decline, Trager runs as before. Infinity removes the budget. An explicit Method -\> "Bertrand" is unbudgeted.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The default, in seconds of CPU time

```mathematica
In[1]:= $BertrandCascadeBudget
Out[1]= 10
```

The stage looks at algebraic integrands with one square root

```mathematica
In[2]:= Integrate`CascadeGateQ["Bertrand", 1/Sqrt[x^3 + 1], x]
Out[2]= True
```

It skips a rational one

```mathematica
In[3]:= Integrate`CascadeGateQ["Bertrand", 1/(x^3 + 1), x]
Out[3]= False
```

A smaller budget for one integral

```mathematica
In[4]:= Block[{$BertrandCascadeBudget = 3}, Integrate[(2 - x^3)/((1 + x^3) Sqrt[1 + x^2 + x^3]), x]]
Out[4]= -Log[1 + x^3] + 2 Log[x + Sqrt[1 + x^2 + x^3]]
```

The stage that found the answer

```mathematica
In[5]:= Integrate`$LastCascadeStage
Out[5]= "Bertrand"
```

An explicit method has no budget

```mathematica
In[6]:= Integrate[(5 x^4 + 1)/Sqrt[x^5 + x], x, Method -> "Bertrand"]
Out[6]= 2 Sqrt[x + x^5]
```

Infinity removes the limit; Block restores the default

```mathematica
In[7]:= {Block[{$BertrandCascadeBudget = Infinity}, $BertrandCascadeBudget], $BertrandCascadeBudget}
Out[7]= {Infinity, 10}
```

## Implementation notes

**Algorithm.** The variable has no code of its own. `integrate_init` gives it the value `BERTRAND_CASCADE_BUDGET_DEFAULT` (10). `cascade_budget` reads it when the stage starts: a positive number is a limit in seconds, `Infinity` means none, and anything else gives the default. `try_bertrand_cascade` first asks `cascade_gate_bertrand` whether the integrand is algebraic in `x` with square roots of a single base. It then evaluates the method through `run_cascade_decider` under a CPU time limit. The stage for nested radicals reads the same variable.

**Data structures.** One ordinary value on the symbol.

**Complexity / limits.** The limit is CPU time, so it does not depend on machine load. An expired run counts as a decline and Trager's algorithm follows. The symbol has no attributes, so `Block` and plain assignment both work.

**Attributes:** none registered.

## References

- Source: [`src/calculus/integrate.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/integrate.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)

## Notes & additional examples

### Notes

- `Integrate[f, x]` with the default method runs a sequence of stages. The Bertrand stage comes just before the Trager stage. It integrates a function of `x` and one square root `Sqrt[p[x]]` with `p` of degree 3 or more, or proves that no elementary antiderivative exists.
- When the budget runs out, or the stage finds nothing, the Trager stage runs next. So the budget decides how long to wait, and seldom whether an answer is found.
- The value must be a positive number or `Infinity`. Anything else counts as the default, 10.
- Raise it for a hard integral that the Trager stage does not finish. Lower it for many easy integrals.
- See also `$GuntherCascadeBudget`, `$TragerCascadeBudget`, `$BronsteinCascadeBudget`, `Integrate`.
