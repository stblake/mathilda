# WeierstrassPPrime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WeierstrassPPrime[u, {g2, g3}]`**

gives the derivative of WeierstrassP\[u, {g2, g3}\] with respect to u.

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision; threads over packed u and compiles.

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
In[5]:= WeierstrassPPrime[0.3, {1., 2.}]
Out[5]= -74.0363
```

The defining differential equation holds

```mathematica
In[6]:= p = WeierstrassP[0.7, {2., 3.}]; pp = WeierstrassPPrime[0.7, {2., 3.}]; Chop[pp^2 - (4 p^3 - 2 p - 3)]
Out[6]= 0
```

The double-root closed form

```mathematica
In[7]:= WeierstrassPPrime[u, {12, -8}]
Out[7]= -6 Sqrt[3] Coth[Sqrt[3] u] Csch[Sqrt[3] u]^2
```

Odd in u

```mathematica
In[8]:= WeierstrassPPrime[-u, {g2, g3}]
Out[8]= -WeierstrassPPrime[u, {g2, g3}]
```

The second derivative is 6 wp^2 - g2/2

```mathematica
In[9]:= D[WeierstrassPPrime[u, {g2, g3}], u]
Out[9]= -1/2 g2 + 6 WeierstrassP[u, {g2, g3}]^2
```

Integrates back to WeierstrassP

```mathematica
In[10]:= Integrate[WeierstrassPPrime[u, {g2, g3}], u]
Out[10]= WeierstrassP[u, {g2, g3}]
```

30 digits

```mathematica
In[11]:= N[WeierstrassPPrime[1/2, {2, 3}], 30]
Out[11]= -15.8456022596893054423588206592
```

A triple pole at 0

```mathematica
In[12]:= Series[WeierstrassPPrime[u, {g2, g3}], {u, 0, 3}]
Out[12]= -2/u^3 + 1/10 g2 u + 1/7 g3 u^3 + O[u]^4
```

## Implementation notes

**Algorithm.** `builtin_weierstrass_pprime` is `wp_builtin(res, WP_PPRIME)`, shared by the four Weierstrass functions. It applies the exact rules first: `{0, 0}`, the double-root closed forms through `wp_double_root`, the pole at `u = 0`, and parity. A packed or `NDArray` `u` goes to `wp_ndarray`. Inexact numeric input at up to 53 bits goes to `sf_machine_weierstrass`; higher precision goes to `flint_num_weierstrass`. The machine plan (`sf_wp_plan`) takes the roots of `4t^3 - g2 t - g3` (`wp_roots`: Cardano plus Newton) and builds a period basis from the complete elliptic integral by complex AGM (`wp_K`, `wp_agm`). `sf_wp_normalize` reduces `tau = w3/w1` to the fundamental domain. The basis is certified by recomputing the invariants from the theta constants (`wp_theta0`); if it fails, the next root ordering is tried. `wp_refine` / `wp_constants` then carry `tau`, `1/(2 w1)`, the nome and `eta` in double-double. `sf_wp_eval_plan` reduces `z = u/(2 w1)` modulo the lattice and evaluates the theta series (`wp_thetas`, at most 6 terms since `|q| <= 0.066`). `wp'` is a theta quotient. A value that cancels near a zero of the function is recomputed in arb from the plan (`wp_eval_plan_arb` -> `flint_wp_unit_d`).

**Data structures.** `WpPlan` (`weierstrass.h`) stores the invariants, the reduced half-periods, `tau` and `1/(2 w1)` as double-double pairs, the nome and its fourth root, the theta-constant products and `eta`. An 8-slot round-robin memo `g_wp_memo` (`wp_plan_get`, mutex-guarded when threads are enabled) keeps plans for recently used invariants.

**Complexity / limits.** With a memoised plan, a machine value costs about 1 microsecond; a new pair of invariants about 20 microseconds. Packed `u` runs in parallel chunks (`wp_nd_chunk`) and `Compile[]` lowers the head at scalar and rank-1 shapes through the same `sf_machine_weierstrass`, so all surfaces agree. Arbitrary precision builds the lattice in ball arithmetic and calls arb's `acb_elliptic_*` routines. Exact non-degenerate arguments stay unevaluated.

**Attributes:** `NumericFunction`, `Protected`.

## References

**See also:** [WeierstrassP](../../special-functions/WeierstrassP/), [WeierstrassZeta](../../special-functions/WeierstrassZeta/), [WeierstrassSigma](../../special-functions/WeierstrassSigma/), [WeierstrassHalfPeriods](../../special-functions/WeierstrassHalfPeriods/), [WeierstrassInvariants](../../special-functions/WeierstrassInvariants/), [Cot](../../elementary-functions/Cot/), [Csc](../../elementary-functions/Csc/), [Sinc](../../special-functions/Sinc/)

- NIST Digital Library of Mathematical Functions, ch. 23 (Weierstrass elliptic and modular functions).
- Source: [`src/special_functions/weierstrass.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/weierstrass.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_weierstrass.c`](https://github.com/stblake/mathilda/blob/main/tests/test_weierstrass.c)

## Notes & additional examples

### Notes

- `WeierstrassPPrime[u, {g2, g3}]` is the `u`-derivative of `WeierstrassP`. It is odd in `u`, with a triple pole at `0` (`{0, 0}` gives `-2/u^3`).
- It is computed together with `wp` from the same theta quotients and plan, so `wp'^2 = 4 wp^3 - g2 wp - g3` holds to rounding.
- Attributes: `NumericFunction`, `Protected`.
