# $GuntherCascadeBudget

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$GuntherCascadeBudget is the CPU-time budget in seconds (default 2) of the GeneralisedGunther stage of the Automatic Integrate cascade, which runs just before Trager on integrands with one radicand. Past it, or on a decline, Trager runs as before; a found answer is then presented under a budget of its own. Infinity removes the budget. An explicit Method -\> "GeneralisedGunther" uses Integrate\`$GeneralisedGuntherBudget.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The default, in seconds of CPU time

```mathematica
In[1]:= $GuntherCascadeBudget
Out[1]= 2
```

The stage looks at integrands with one radicand

```mathematica
In[2]:= Integrate`CascadeGateQ["GeneralisedGunther", (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x]
Out[2]= True
```

A larger budget for one integral

```mathematica
In[3]:= Block[{$GuntherCascadeBudget = 5}, Integrate[1/(x (x^2 - 3 x + 2)^(1/3)), x]]
Out[3]= -(Sqrt[3] ArcTan[(-1 + x - 2^(1/3) (2 - 3 x + x^2)^(2/3))/(Sqrt[3] (-1 + x))])/(2 2^(1/3)) + Log[(x^2 + 3 2^(2/3) (-2 + x) (2 - 3 x + x^2)^(1/3) + 6 2^(1/3) (2 - 3 x + x^2)^(2/3))/x^2]/(4 2^(1/3))
```

The stage that found the answer

```mathematica
In[4]:= Integrate`$LastCascadeStage
Out[4]= "GeneralisedGunther"
```

The method on its own does not use this variable

```mathematica
In[5]:= Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> "GeneralisedGunther"]
Out[5]= -ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]
```

Block restores the default

```mathematica
In[6]:= {Block[{$GuntherCascadeBudget = 5}, $GuntherCascadeBudget], $GuntherCascadeBudget}
Out[6]= {5, 2}
```

## Implementation notes

**Algorithm.** The variable has no code of its own. `integrate_init` gives it the value `GUNTHER_CASCADE_BUDGET_DEFAULT` (2). `try_gunther_cascade` first asks `cascade_gate_gunther` whether the integrand is algebraic in `x` with one radicand and no nested radicals. It then reads the variable with `cascade_budget` and passes the limit to `gu_run`. The search for an answer uses this budget. Rewriting a found answer has a separate limit of 2 seconds.

**Data structures.** One ordinary value on the symbol. An answer with a `RootSum` waits in a slot for each nesting level of `Integrate` (`gu_held_slot`) until Trager's result can be compared with it (`gu_take_held`).

**Complexity / limits.** The limit is CPU time. The symbol has no attributes, so `Block` and plain assignment both work. An explicit `Method -> "GeneralisedGunther"` has its own budget variable.

**Attributes:** none registered.

## References

- Source: [`src/calculus/integrate.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/integrate.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)

## Notes & additional examples

### Notes

- `Integrate[f, x]` with the default method runs a sequence of stages. The GeneralisedGunther stage runs just before the Trager stage, on algebraic integrands whose radicals all have the same radicand. It looks for a substitution that makes the integrand rational.
- When the budget runs out, or the stage finds nothing, the Trager stage runs as if this stage did not exist. This stage never claims that an integral is not elementary.
- The value must be a positive number or `Infinity`. Anything else counts as the default, 2.
- An answer that still contains `RootSum` is kept aside and compared with the one from the Trager stage.
- See also `$BertrandCascadeBudget`, `$TragerCascadeBudget`, `$BronsteinCascadeBudget`, `Integrate`.
