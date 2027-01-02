# AppellF4

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AppellF4[a, b, c1, c2, x, y]`**

gives the Appell hypergeometric function Sum\[(a)\_(m+n) (b)\_(m+n)/((c1)\_m (c2)\_n m! n!) x^m y^n\] (Sqrt\[|x|\] + Sqrt\[|y|\] \< 1), continued analytically.

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D\[AppellF4\[...\], x\] = a b/c1 AppellF4\[a+1, b+1, c1+1, c2, x, y\].

</details>

## Examples (10)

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

### Applications (6)

With y = 0 the function is a Gauss 2F1 in x

```mathematica
In[5]:= AppellF4[a, b, c1, c2, x, 0]
Out[5]= Hypergeometric2F1[a, b, c1, x]
```

A machine value

```mathematica
In[6]:= AppellF4[1, 2, 3, 4, 0.1, 0.2]
Out[6]= 1.21789
```

Arbitrary precision

```mathematica
In[7]:= N[AppellF4[1, 1/2, 2, 3, 1/8, 1/10], 30]
Out[7]= 1.05484761377584816756979795334
```

A machine-real list

```mathematica
In[8]:= AppellF4[1, 2, 3, 4, {0.05, 0.1, 0.15}, 0.2]
Out[8]= {1.16289, 1.21789, 1.28037}
```

A complex argument

```mathematica
In[9]:= AppellF4[1, 2, 3, 4, 0.1 + 0.05 I, 0.2]
Out[9]= 1.2142 + 0.0581561*I
```

The y-derivative raises a, b and c2

```mathematica
In[10]:= D[AppellF4[a, b, c1, c2, x, y], y]
Out[10]= (a b AppellF4[1 + a, 1 + b, c1, 1 + c2, x, y])/c2
```

## Implementation notes

**Algorithm.** `builtin_appellf4` calls `ap_builtin(4, res)`. The engine sums `Sum_m (a)_m (b)_m/((c1)_m m!) x^m 2F1(a+m, b+m; c2; y)`, which converges for `|x| < min |1 ∓ sqrt y|^2`. The inner functions follow the `(a, b) → (a+1, b+1)` relation derived from the hypergeometric equation in theta form (`ap_rec`). A degenerate step at `a + b - c2 + 1 + 2m = 0` is handled by evaluating each `G_m` directly. The machine kernel `sf_machine_appell` falls back to arb in-kernel on cancellation or slow convergence. Arbitrary precision uses `appell_acb`. Exact rules (`ap_exact`) reduce `x = 0` or `y = 0` to `Hypergeometric2F1`. The derivative rule `D[AppellF4, x] = a b/c1 AppellF4[a+1, b+1, c1+1, c2, x, y]` lives in `calculus/deriv.c`, together with the y-derivative.

**Data structures.** As for the other Appell heads: `double` re/im parameter arrays, an `AppellPlan`, double-complex values, and `acb_t` balls.

**Complexity / limits.** The defining double series converges only for `Sqrt[|x|] + Sqrt[|y|] < 1`. Outside that region the result comes from the analytic continuation of the inner function, and the cost rises as the outer ratio approaches 1.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [AppellF1](../../special-functions/AppellF1/), [AppellF2](../../special-functions/AppellF2/), [AppellF3](../../special-functions/AppellF3/), [Hypergeometric2F1](../../special-functions/Hypergeometric2F1/), [NDArray](../../linear-algebra/NDArray/), [D](../../calculus/D/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/)

- NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions).
- Source: [`src/special_functions/appell.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/appell.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)

## Notes & additional examples

### Notes

- `AppellF4[a, b, c1, c2, x, y]` = Σ (a)ₘ₊ₙ (b)ₘ₊ₙ / ((c1)ₘ (c2)ₙ m! n!) xᵐ yⁿ, which converges for √|x| + √|y| < 1 and is continued analytically beyond that.
- Exact calls other than x = 0 or y = 0 stay unevaluated. `N` evaluates them.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with the packed, `NDArray` and `Compile[]` paths.
