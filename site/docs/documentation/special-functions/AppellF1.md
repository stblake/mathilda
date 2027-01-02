# AppellF1

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AppellF1[a, b1, b2, c, x, y]`**

gives the Appell hypergeometric function of two variables Sum\[(a)\_(m+n) (b1)\_m (b2)\_n/((c)\_(m+n) m! n!) x^m y^n\], continued analytically from |x|, |y| \< 1 (branch cuts x, y in \[1, Infinity), from below).

**`D[AppellF1[a, b1, b2, c, x, y], x] = a b1/c AppellF1[a+1, b1+1, b2, c+1, x, y].`**

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. Reduces to Hypergeometric2F1 for x = 0, y = 0, x = y, a = c, c = b1 + b2; a polynomial for a negative integer a.

</details>

## Examples (12)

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

### Applications (8)

With y = 0 the function is a Gauss 2F1

```mathematica
In[5]:= AppellF1[a, b1, b2, c, x, 0]
Out[5]= Hypergeometric2F1[a, b1, c, x]
```

On the diagonal x = y the two b parameters merge

```mathematica
In[6]:= AppellF1[a, b1, b2, c, x, x]
Out[6]= Hypergeometric2F1[a, b1 + b2, c, x]
```

A negative integer a gives a polynomial

```mathematica
In[7]:= AppellF1[-2, b1, b2, c, x, y]
Out[7]= 1 - (2 b1 x)/c + (b1 (1 + b1) x^2)/(c (1 + c)) - (2 b2 y)/c + (2 b1 b2 x y)/(c (1 + c)) + (b2 (1 + b2) y^2)/(c (1 + c))
```

Arbitrary precision in ball arithmetic

```mathematica
In[8]:= N[AppellF1[1, 1/2, 1/3, 2, 1/4, 1/5], 30]
Out[8]= 1.11211724251235427528929769083
```

A machine-real list threads through the packed kernel

```mathematica
In[9]:= AppellF1[1, 2, 3, 4, {0.1, 0.2, 0.3}, 0.5]
Out[9]= {1.75247, 1.88953, 2.05288}
```

A complex argument

```mathematica
In[10]:= AppellF1[1, 2, 3, 4, 0.3 + 0.2 I, 0.5]
Out[10]= 1.98593 + 0.344447*I
```

Beyond the cut at x = 1 the continuation is taken from below

```mathematica
In[11]:= AppellF1[1, 2, 3, 4, 2.5, 0.5]
Out[11]= -1.94697 - 1.54625*I
```

The derivative raises a, b1 and c by one

```mathematica
In[12]:= D[AppellF1[a, b1, b2, c, x, y], x]
Out[12]= (a b1 AppellF1[1 + a, 1 + b1, b2, 1 + c, x, y])/c
```

## Implementation notes

**Algorithm.** `builtin_appellf1` calls `ap_builtin(1, res)`. If every argument is a number and at least one is inexact, `sf_machine_appell` runs the machine plan. `appell_plan` picks one of the five Euler-integral substitutions (DLMF 16.16.1–5) and an orientation, choosing the combination with the smallest outer ratio. The result is then summed as a single outer series, `Sum_m (a)_m (b1)_m/((c)_m m!) x^m 2F1(a+m, b2; c+m; y)`. The inner Gauss functions are not evaluated one by one. They satisfy a three-term recurrence in `m` (`ap_rec`), which is run in its stable direction: backward, starting from two directly summed values, when `|y| < 1` (`ap_backward`). The double-complex kernel hands the work to arb at 53 bits whenever the sum cancels (the sum of `|terms|` exceeds 4 times `|sum|`), the ratio is above 0.97, or no expansion converges. Arbitrary precision runs the same plan in ball arithmetic (`appell_acb` in `appell_arb.c`), with a tail bound. Where no series converges, it integrates the Euler integral with `acb_calc_integrate` instead. Exact rules are in `ap_exact`: `x = 0` or `y = 0`, `x = y`, `a = c`, and `c = b1 + b2` reduce to `Hypergeometric2F1`, and a negative-integer `a` gives the terminating polynomial `ap_f1_poly`.

**Data structures.** Six parameters as `double re[]/im[]` pairs, an `AppellPlan` (transformation, orientation, ratio) and `cd` double-complex values. The arb path uses `acb_t` arrays. The kernel is the helper the NDArray map and the `Compile[]` lowering share.

**Complexity / limits.** About three 2F1 evaluations plus a linear recurrence per machine call. The outer series converges for `|x| < 1`. The cut `x, y ∈ [1, ∞)` is taken from below. Near the region boundaries, or when cancellation occurs, the cost of the arb fallback grows with precision.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [AppellF2](../../special-functions/AppellF2/), [AppellF3](../../special-functions/AppellF3/), [AppellF4](../../special-functions/AppellF4/), [Hypergeometric2F1](../../special-functions/Hypergeometric2F1/), [NDArray](../../linear-algebra/NDArray/), [D](../../calculus/D/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/)

- NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions).
- Source: [`src/special_functions/appell.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/appell.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)

## Notes & additional examples

### Notes

- `AppellF1[a, b1, b2, c, x, y]` = Σ (a)ₘ₊ₙ (b1)ₘ (b2)ₙ / ((c)ₘ₊ₙ m! n!) xᵐ yⁿ, continued analytically from |x|, |y| < 1.
- Exact reductions to `Hypergeometric2F1` occur for x = 0, y = 0, x = y, a = c and c = b1 + b2. Other exact calls stay unevaluated.
- Machine values use one double-complex kernel shared by the scalar, packed, `NDArray` and `Compile[]` paths. It switches to arb at 53 bits whenever the double sum would cancel.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `AppellF2`, `AppellF3`, `AppellF4`, `Hypergeometric2F1`.
