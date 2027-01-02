# AppellF2

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AppellF2[a, b1, b2, c1, c2, x, y]`**

gives the Appell hypergeometric function Sum\[(a)\_(m+n) (b1)\_m (b2)\_n/((c1)\_m (c2)\_n m! n!) x^m y^n\] (|x| + |y| \< 1), continued analytically.

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D\[AppellF2\[...\], x\] = a b1/c1 AppellF2\[a+1, b1+1, b2, c1+1, c2, x, y\].

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= AppellF1[0.3, 0.2, 0.5, 1.7, 0.4, 0.3]
Out[1]= 1.04745

In[2]:= AppellF1[a, b1, b2, c, x, x]
Out[2]= Hypergeometric2F1[a, b1 + b2, c, x]

In[3]:= D[AppellF4[a, b, c1, c2, x, y], x]
Out[3]= (a b AppellF4[1 + a, 1 + b, 1 + c1, c2, x, y])/c1

In[4]:= N[AppellF1[3/10, 1/5, 1/2, 17/10, 10, -20], 20]
Out[4]= 0.66115898412418623440 - 0.097619401256830917067*I
```

### Applications (5)

With x = 0 the function is a Gauss 2F1 in y

```mathematica
In[5]:= AppellF2[a, b1, b2, c1, c2, 0, y]
Out[5]= Hypergeometric2F1[a, b2, c2, y]
```

A machine value

```mathematica
In[6]:= AppellF2[1, 2, 3, 4, 5, 0.2, 0.3]
Out[6]= 1.40409
```

Arbitrary precision

```mathematica
In[7]:= N[AppellF2[1, 1/2, 1/3, 2, 3, 1/4, 1/5], 30]
Out[7]= 1.09952515227703915067299708827
```

A machine-real list

```mathematica
In[8]:= AppellF2[1, 2, 3, 4, 5, {0.1, 0.2, 0.3}, 0.3]
Out[8]= {1.30766, 1.40409, 1.52047}
```

A complex argument

```mathematica
In[9]:= AppellF2[1, 2, 3, 4, 5, 0.2 + 0.1 I, 0.3]
Out[9]= 1.39435 + 0.104306*I
```

## Implementation notes

**Algorithm.** `builtin_appellf2` calls `ap_builtin(2, res)`. Numeric calls use the shared Appell engine with the outer series `Sum_m (a)_m (b1)_m/((c1)_m m!) x^m 2F1(a+m, b2; c2; y)`. That series converges for `|x| < min(1, |1 - y|)`, and either variable may be the outer one. `appell_plan` also considers the three Pfaff-type transformations (DLMF 16.16.6–8) and keeps the one with the smallest outer ratio. The inner `G_m` follow Gauss's contiguous relation DLMF 15.5.11 (`ap_rec`). When the recurrence's two roots lie within a factor 1.5 of each other in modulus (`ap_separation`), each `G_m` is evaluated directly instead. The machine kernel is `sf_machine_appell`. It falls back to arb in-kernel on cancellation, slow convergence, or a denominator parameter left of 1/2. Arbitrary precision uses `appell_acb`. Exact rules (`ap_exact`) reduce `x = 0` or `y = 0` to `Hypergeometric2F1`.

**Data structures.** As for `AppellF1`: `double` re/im parameter arrays, an `AppellPlan`, double-complex arithmetic, and `acb_t` balls on the arb path.

**Complexity / limits.** A fixed handful of Gauss evaluations plus an `O(M)` recurrence, where `M` is the number of outer terms. The cost rises sharply near `|x| + |y| = 1`, where the plan's ratio approaches 1 and arb takes over.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [AppellF1](../../special-functions/AppellF1/), [AppellF3](../../special-functions/AppellF3/), [AppellF4](../../special-functions/AppellF4/), [Hypergeometric2F1](../../special-functions/Hypergeometric2F1/), [NDArray](../../linear-algebra/NDArray/), [D](../../calculus/D/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/)

- NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions).
- Source: [`src/special_functions/appell.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/appell.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)

## Notes & additional examples

### Notes

- `AppellF2[a, b1, b2, c1, c2, x, y]` = Σ (a)ₘ₊ₙ (b1)ₘ (b2)ₙ / ((c1)ₘ (c2)ₙ m! n!) xᵐ yⁿ, which converges for |x| + |y| < 1 and is continued analytically beyond that.
- `D[AppellF2[...], x] = a b1/c1 AppellF2[a+1, b1+1, b2, c1+1, c2, x, y]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with the packed, `NDArray` and `Compile[]` paths.
