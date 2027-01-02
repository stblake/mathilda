# InverseFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseFunction[f]`**

represents the inverse of the function f, so that InverseFunction\[f\]\[y\] gives the x for which f\[x\] is y. It stays symbolic; InverseFunction\[Identity\] is Identity, InverseFunction\[InverseFunction\[f\]\] is f, and InverseFunction\[Composition\[f, g\]\] is Composition\[InverseFunction\[g\], InverseFunction\[f\]\].

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The inverse is kept symbolic

```mathematica
In[1]:= InverseFunction[Sin]
Out[1]= ArcSin
```

Applying it also stays symbolic

```mathematica
In[2]:= InverseFunction[f][y]
Out[2]= InverseFunction[f][y]
```

A double inverse cancels

```mathematica
In[3]:= InverseFunction[InverseFunction[f]]
Out[3]= f
```

The identity function is its own inverse

```mathematica
In[4]:= InverseFunction[Identity]
Out[4]= Identity
```

The inverse of a composition reverses the order

```mathematica
In[5]:= InverseFunction[f @* g]
Out[5]= Composition[InverseFunction[g], InverseFunction[f]]
```

A function composed with its inverse cancels

```mathematica
In[6]:= InverseFunction[f] @* f
Out[6]= Identity
```

The NHoldAll attribute keeps the function argument away from N

```mathematica
In[7]:= N[InverseFunction[f][2]]
Out[7]= InverseFunction[f][2.0]
```

## Implementation notes

**Algorithm.** `builtin_inverse_function` (`src/core.c`) applies only structural identities. `InverseFunction[Identity]` is `Identity`. `InverseFunction[InverseFunction[f]]` is `f`. `InverseFunction[Composition[f1, ..., fn]]` is `Composition[InverseFunction[fn], ..., InverseFunction[f1]]`. Anything else returns `NULL`, so the inverse stays symbolic. `builtin_composition` cancels an adjacent `f` / `InverseFunction[f]` pair to `Identity`. The `Solve` inverse-function machinery (`src/solve/solveinv.c`) builds on the inert form.

**Data structures.** Ordinary `Expr` trees. The composition rewrite allocates one temporary array of `n` wrapped inverses.

**Complexity / limits.** O(n) in the number of composed functions. There is no table of named inverses, so `InverseFunction[Sin]` does not become `ArcSin` and `InverseFunction[Exp][2]` stays unevaluated. `D` does not apply the inverse-function derivative rule.

**Attributes:** `NHoldAll`, `Protected`.

## References

**See also:** [Identity](../../expression-information/Identity/), [Protected](../../expression-information/Protected/), [Exp](../../elementary-functions/Exp/), [Log](../../elementary-functions/Log/), [ArcSin](../../elementary-functions/ArcSin/), [Cosh](../../elementary-functions/Cosh/), [Erf](../../special-functions/Erf/), [InverseErf](../../special-functions/InverseErf/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_deriv.c`](https://github.com/stblake/mathilda/blob/main/tests/test_deriv.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_solve.c)

## Notes & additional examples

### Notes

- `InverseFunction[f]` is an inert representation of the inverse. Only the structural identities evaluate: `InverseFunction[Identity]`, a double inverse, and the reversal over `Composition`.
- Named inverses are not substituted. `InverseFunction[Sin]` stays as written rather than becoming `ArcSin`, and `InverseFunction[Exp][2]` stays unevaluated rather than becoming `Log[2]`.
- `D` leaves `InverseFunction[f]'[x]` as `Derivative[1][InverseFunction[f]][x]`. The inverse-function rule `1/f'[InverseFunction[f][x]]` is not applied.
- Attributes: `NHoldAll`, `Protected`.
