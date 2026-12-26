# WeierstrassP

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WeierstrassP[u, {g2, g3}]`**

gives the Weierstrass elliptic function wp(u; g2, g3), the solution of wp'^2 = 4 wp^3 - g2 wp - g3 with a double pole at u = 0.

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex; threads over a List or packed array u and compiles. D\[wp, u\] = WeierstrassPPrime.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= WeierstrassP[0.3, {1., 2.}]
Out[1]= 11.1162

In[2]:= WeierstrassHalfPeriods[{2., 3.}]
Out[2]= {1.19722, 0.59861 + 1.17514*I}

In[3]:= WeierstrassP[u, {12, -8}]
Out[3]= 1 + 3 Csch[Sqrt[3] u]^2

In[4]:= D[WeierstrassZeta[u, {g2, g3}], u]
Out[4]= -WeierstrassP[u, {g2, g3}]
```

### Applications (8)

A machine-precision value

```mathematica
In[5]:= WeierstrassP[0.3, {1., 2.}]
Out[5]= 11.1162
```

30 digits through arb

```mathematica
In[6]:= N[WeierstrassP[3/10, {1, 2}], 30]
Out[6]= 11.1161903563069050162033093046
```

A double root of the cubic degenerates to a hyperbolic form

```mathematica
In[7]:= WeierstrassP[u, {12, -8}]
Out[7]= 1 + 3 Csch[Sqrt[3] u]^2
```

Zero invariants

```mathematica
In[8]:= WeierstrassP[u, {0, 0}]
Out[8]= 1/u^2
```

Complex argument

```mathematica
In[9]:= WeierstrassP[0.3 + 0.2 I, {1., 2.}]
Out[9]= 2.96023 - 7.09374*I
```

Periodic with period 2 w1

```mathematica
In[10]:= w = WeierstrassHalfPeriods[{2., 3.}]; Chop[WeierstrassP[0.4 + 2 w[[1]], {2., 3.}] - WeierstrassP[0.4, {2., 3.}]]
Out[10]= 0
```

The Laurent series at the double pole

```mathematica
In[11]:= Series[WeierstrassP[u, {g2, g3}], {u, 0, 4}]
Out[11]= 1/u^2 + 1/20 g2 u^2 + 1/28 g3 u^4 + O[u]^5
```

A list of u threads

```mathematica
In[12]:= WeierstrassP[{0.1, 0.2, 0.3}, {1., 2.}]
Out[12]= {100.001, 25.0021, 11.1162}
```

## Implementation notes

**Algorithm.** `builtin_weierstrass_p` is `wp_builtin(res, WP_P)`, shared by the four Weierstrass functions. It applies the exact rules first: `{0, 0}`, the double-root closed forms through `wp_double_root`, the pole at `u = 0`, and parity. A packed or `NDArray` `u` goes to `wp_ndarray`. Inexact numeric input at up to 53 bits goes to `sf_machine_weierstrass`; higher precision goes to `flint_num_weierstrass`. The machine plan (`sf_wp_plan`) takes the roots of `4t^3 - g2 t - g3` (`wp_roots`: Cardano plus Newton) and builds a period basis from the complete elliptic integral by complex AGM (`wp_K`, `wp_agm`). `sf_wp_normalize` reduces `tau = w3/w1` to the fundamental domain. The basis is certified by recomputing the invariants from the theta constants (`wp_theta0`); if it fails, the next root ordering is tried. `wp_refine` / `wp_constants` then carry `tau`, `1/(2 w1)`, the nome and `eta` in double-double. `sf_wp_eval_plan` reduces `z = u/(2 w1)` modulo the lattice and evaluates the theta series (`wp_thetas`, at most 6 terms since `|q| <= 0.066`). `wp` is a theta quotient. A value that cancels near a zero of the function is recomputed in arb from the plan (`wp_eval_plan_arb` -> `flint_wp_unit_d`).

**Data structures.** `WpPlan` (`weierstrass.h`) stores the invariants, the reduced half-periods, `tau` and `1/(2 w1)` as double-double pairs, the nome and its fourth root, the theta-constant products and `eta`. An 8-slot round-robin memo `g_wp_memo` (`wp_plan_get`, mutex-guarded when threads are enabled) keeps plans for recently used invariants.

**Complexity / limits.** With a memoised plan, a machine value costs about 1 microsecond; a new pair of invariants about 20 microseconds. Packed `u` runs in parallel chunks (`wp_nd_chunk`) and `Compile[]` lowers the head at scalar and rank-1 shapes through the same `sf_machine_weierstrass`, so all surfaces agree. Arbitrary precision builds the lattice in ball arithmetic and calls arb's `acb_elliptic_*` routines. Exact non-degenerate arguments stay unevaluated.

**Attributes:** `NumericFunction`, `Protected`.

## References

**See also:** [WeierstrassPPrime](../../special-functions/WeierstrassPPrime/), [WeierstrassZeta](../../special-functions/WeierstrassZeta/), [WeierstrassSigma](../../special-functions/WeierstrassSigma/), [WeierstrassHalfPeriods](../../special-functions/WeierstrassHalfPeriods/), [WeierstrassInvariants](../../special-functions/WeierstrassInvariants/), [Cot](../../elementary-functions/Cot/), [Csc](../../elementary-functions/Csc/), [Sinc](../../special-functions/Sinc/)

- NIST Digital Library of Mathematical Functions, ch. 23 (Weierstrass elliptic and modular functions).
- Source: [`src/special_functions/weierstrass.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/weierstrass.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_series_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series_dispatch.c)
- Tests: [`tests/test_weierstrass.c`](https://github.com/stblake/mathilda/blob/main/tests/test_weierstrass.c)

## Notes & additional examples

### Notes

- `WeierstrassP[u, {g2, g3}]` is the elliptic function `wp` solving `wp'^2 = 4 wp^3 - g2 wp - g3`, with a double pole at `u = 0`. It is even in `u`; `WeierstrassP[0, {g2, g3}]` is `ComplexInfinity`.
- Closed forms are returned for `{0, 0}` (`1/u^2`) and for a double root of the cubic (`Csch`/`Cot` forms, e.g. `WeierstrassP[u, {3, 1}] = 1 + 3/2 Cot[Sqrt[3/2] u]^2`).
- Machine values come from theta functions on a certified, reduced lattice. Packed/`NDArray` `u` and `Compile[]` use the same helper, and arbitrary precision uses arb.
- `D` gives `WeierstrassPPrime`; derivatives in `g2` and `g3` have closed forms.
- Attributes: `NumericFunction`, `Protected`.
