# HoldAllComplete

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`HoldAllComplete`**

is an attribute which specifies that all arguments to a function are not to be modified or looked at in any way in the process of evaluation.

<details>
<summary>Notes</summary>

HoldAllComplete prevents argument evaluation, Sequence flattening inside arguments, Unevaluated wrapper stripping, and application of Evaluate. Evaluate cannot override HoldAllComplete.

</details>

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Arguments are not evaluated

```mathematica
In[1]:= SetAttributes[h, HoldAllComplete]; h[1 + 1]
Out[1]= h[1 + 1]
```

The builtin wrapper with this attribute

```mathematica
In[2]:= Attributes[HoldComplete]
Out[2]= {HoldAllComplete, Protected}
```

Evaluate works under HoldAll but not here

```mathematica
In[3]:= SetAttributes[g, HoldAll]; {g[Evaluate[1 + 1]], h[Evaluate[1 + 1]]}
Out[3]= {g[2], h[Evaluate[1 + 1]]}
```

Sequence is not spliced either

```mathematica
In[4]:= {g[Sequence[a, b]], h[Sequence[a, b]]}
Out[4]= {g[a, b], h[Sequence[a, b]]}
```

Count arguments exactly as typed

```mathematica
In[5]:= argc[x___] := Length[HoldComplete[x]]; SetAttributes[argc, HoldAllComplete]; argc[1/0, Sequence[a, b]]
Out[5]= 2
```

## Implementation notes

**What it is.** An attribute name. `string_to_attribute` in `src/attr.c` maps it to the flag
`ATTR_HOLDALLCOMPLETE`, which is a separate bit and not a combination of `HoldFirst` and
`HoldRest`. The builtin heads that carry it include `HoldComplete`, `Unevaluated`,
`InterpretationBox` and the notation functions.

**Where it is read.** `evaluate_step_core` in `src/eval.c` computes `hold_all_complete` from the
flag. If it is set, all arguments are copied unevaluated, `Evaluate[...]` is not forced, the
passes that splice `Sequence`, strip `Unevaluated` and flatten `Flat` calls are skipped, and
upvalues of the arguments are not tried. Builtin functions and downvalues of the head are
applied as usual, which is how such a head can do useful work.

**Attributes:** `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [HoldComplete](../../expression-information/HoldComplete/), [Unevaluated](../../expression-information/Unevaluated/)

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`HoldAllComplete` is an attribute. A function that has it receives its arguments exactly as
they were written: they are not evaluated, `Evaluate` and `Sequence` have no effect in them,
`Unevaluated` is not removed, and upvalues of the arguments are not used. Definitions of the
function itself still apply. `HoldAll` is the weaker form that most control structures have.
