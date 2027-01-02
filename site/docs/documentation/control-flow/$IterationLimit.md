# $IterationLimit

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$IterationLimit`**

gives the maximum number of times an expression is re-evaluated before a $IterationLimit::itlim message is issued (4096).

<details>
<summary>Notes</summary>

The value is fixed; assigning to it does not change the limit.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

```mathematica
In[1]:= $IterationLimit
Out[1]= 4096
```

This rule can always be used again; the result is the last form, held

```mathematica
In[2]:= f[n_] := f[n + 1]; Quiet[f[0]]
Out[2]= Hold[f[4095 + 1]]
```

Detecting it: the message is $IterationLimit::itlim

```mathematica
In[3]:= Quiet[Check[f[0], "limit reached"]]
Out[3]= "limit reached"
```

Two definitions that lead to each other

```mathematica
In[4]:= a := b; b := a; Quiet[a]
Out[4]= Hold[a]
```

A chain shorter than the limit is no problem

```mathematica
In[5]:= g[n_ /; n < 3000] := g[n + 1]; g[0]
Out[5]= g[3000]
```

A longer chain stops too early

```mathematica
In[6]:= h[n_ /; n < 5000] := h[n + 1]; Quiet[h[0]]
Out[6]= Hold[h[4095 + 1]]
```

A loop is not limited, because each step is a complete evaluation

```mathematica
In[7]:= NestWhile[# + 1 &, 0, # < 5000 &]
Out[7]= 5000
```

## Implementation notes

**What it is.** A symbol with the OwnValue 4096, set when the evaluator is initialised. It shows the compile-time constant `MAX_ITERATIONS`. The evaluator never reads the symbol, so a new value has no effect on the limit, and the symbol is not `Protected`.

**Effect.** `evaluate` in `eval.c` calls `evaluate_step` in a loop until the expression does not change. When the loop has run `MAX_ITERATIONS` times it issues `$IterationLimit::itlim` through `mth_message`, so `Quiet` and `Check` work on it, and wraps the unfinished expression in `Hold`. Without the `Hold` the enclosing evaluation would continue with the expression and reach the limit again.

The count belongs to one expression. Arguments are evaluated by their own calls of `evaluate`, each with a new count, and nesting is limited by `$RecursionLimit` instead.

**Attributes:** none registered.

## References

**See also:** [$RecursionLimit](../../control-flow/$RecursionLimit/), [Hold](../../expression-information/Hold/), [Throw](../../control-flow/Throw/), [Catch](../../control-flow/Catch/), [Check](../../control-flow/Check/), [FindRoot](../../calculus/FindRoot/), [Do](../../control-flow/Do/), [Quiet](../../control-flow/Quiet/)

- Source: [`src/eval.c`](https://github.com/stblake/mathilda/blob/main/src/eval.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- The evaluator rewrites an expression until it no longer changes. `$IterationLimit` is the largest number of rewrites of one expression; then `$IterationLimit::itlim` is issued and the unfinished expression is returned inside `Hold`.
- The limit is fixed at 4096. Assigning another value to the symbol does not change it.
- `$RecursionLimit` is the limit for the depth of nested evaluations, which a definition such as `f[n_] := 1 + f[n - 1]` reaches.
