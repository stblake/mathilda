# AppellF3

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AppellF3[a1, a2, b1, b2, c, x, y]`**

gives the Appell hypergeometric function Sum\[(a1)\_m (a2)\_n (b1)\_m (b2)\_n/((c)\_(m+n) m! n!) x^m y^n\] (|x|, |y| \< 1), continued analytically.

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D\[AppellF3\[...\], x\] = a1 b1/c AppellF3\[a1+1, a2, b1+1, b2, c+1, x, y\].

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

With y = 0 only the x part survives

```mathematica
In[5]:= AppellF3[a1, a2, b1, b2, c, x, 0]
Out[5]= Hypergeometric2F1[a1, b1, c, x]
```

A machine value

```mathematica
In[6]:= AppellF3[1, 2, 3, 4, 5, 0.2, 0.3]
Out[6]= 1.96868
```

Arbitrary precision

```mathematica
In[7]:= N[AppellF3[1, 1/2, 1/3, 2, 3, 1/4, 1/5], 30]
Out[7]= 1.10738748978251378691803350830
```

A machine-real list

```mathematica
In[8]:= AppellF3[1, 2, 3, 4, 5, {0.1, 0.2, 0.3}, 0.3]
Out[8]= {1.85271, 1.96868, 2.10321}
```

A complex argument

```mathematica
In[9]:= AppellF3[1, 2, 3, 4, 5, 0.2 + 0.1 I, 0.3]
Out[9]= 1.95954 + 0.123744*I
```

## Implementation notes

**Algorithm.** `builtin_appellf3` calls `ap_builtin(3, res)`. The engine sums `Sum_m (a1)_m (b1)_m/((c)_m m!) x^m 2F1(a2, b2; c+m; y)`, which converges for `|x| < 1` and any `y` off its cut. The inner functions follow DLMF 15.5.16 (`ap_rec`). The recurrence runs backward when `G_m` is the minimal solution, which happens when `|1 - 1/y| > 1`. The machine kernel `sf_machine_appell` sends any F3 call whose inner variable lies beyond 0.6, and any cancelling sum, to arb at 53 bits, so the scalar, packed and compiled answers stay identical. Arbitrary precision uses `appell_acb`. Exact rules reduce `x = 0` or `y = 0` to `Hypergeometric2F1`.

**Data structures.** Seven parameters as `double` re/im pairs, an `AppellPlan`, and `acb_t` arrays on the arb path.

**Complexity / limits.** Two directly summed Gauss values and a linear recurrence per machine call. Because of the conservative 0.6 inner-variable threshold, more F3 calls reach arb than calls to the other Appell functions do.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [AppellF1](../../special-functions/AppellF1/), [AppellF2](../../special-functions/AppellF2/), [AppellF4](../../special-functions/AppellF4/), [Hypergeometric2F1](../../special-functions/Hypergeometric2F1/), [NDArray](../../linear-algebra/NDArray/), [D](../../calculus/D/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/)

- NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions).
- Source: [`src/special_functions/appell.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/appell.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)

## Notes & additional examples

### Notes

- `AppellF3[a1, a2, b1, b2, c, x, y]` = Σ (a1)ₘ (a2)ₙ (b1)ₘ (b2)ₙ / ((c)ₘ₊ₙ m! n!) xᵐ yⁿ, which converges for |x|, |y| < 1 and is continued analytically beyond that.
- `D[AppellF3[...], x] = a1 b1/c AppellF3[a1+1, a2, b1+1, b2, c+1, x, y]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with the packed, `NDArray` and `Compile[]` paths.
