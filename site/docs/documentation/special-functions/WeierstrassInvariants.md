# WeierstrassInvariants

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WeierstrassInvariants[{w1, w3}]`**

gives the invariants {g2, g3} of the lattice with half-periods w1, w3.

## Examples (10)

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

### Applications (6)

Numeric half-periods

```mathematica
In[5]:= WeierstrassInvariants[{1., 0.5 + 1.2 I}]
Out[5]= {7.08693, 5.62231}
```

A reduced basis is recovered by WeierstrassHalfPeriods

```mathematica
In[6]:= WeierstrassHalfPeriods[WeierstrassInvariants[{1., 0.5 + 1.2 I}]]
Out[6]= {1.0, 0.5 + 1.2*I}
```

The square lattice in closed form

```mathematica
In[7]:= WeierstrassInvariants[{1, I}]
Out[7]= {Gamma[1/4]^8/(256 Pi^2), 0}
```

And its numerical value

```mathematica
In[8]:= N[WeierstrassInvariants[{1, I}], 20]
Out[8]= {11.817045008077115768, 0}
```

The hexagonal lattice in closed form

```mathematica
In[9]:= WeierstrassInvariants[{1, (-1)^(1/3)}]
Out[9]= {0, Gamma[1/3]^18/(4096 Pi^6)}
```

Machine half-periods of the square lattice

```mathematica
In[10]:= WeierstrassInvariants[{1., 1. I}]
Out[10]= {11.817, 0.0}
```

## Implementation notes

**Algorithm.** `builtin_weierstrass_invariants` takes `{w1, w3}`. For inexact machine half-periods, `sf_wp_normalize` reduces the basis to the fundamental domain; if the half-periods are dependent it emits `EllipticReducedHalfPeriods::nind` and stays unevaluated. `wp_invariants_machine` then computes `g2 = (2/3) c^2 (theta2^8 + theta3^8 + theta4^8)` and `g3 = -(4/27) c^3 (theta3^4 + theta4^4)(theta2^4 - theta4^4)(theta2^4 + theta3^4)` with `c = (Pi/(2 w1))^2`, from the theta constants of `tau`, and clears an imaginary part below the rounding level. Higher precision, or a `tau` too close to the real axis, goes to `flint_num_wp_invariants`. For exact input it reports a zero half-period or a real ratio `w3/w1` as dependent; otherwise it recognises the square lattice (`w3/w1 = +-I`, giving `{Gamma[1/4]^8/(256 Pi^2 w1^4), 0}`) and the hexagonal lattice (`w3/w1` one of `+-(-1)^(1/3)`, `+-(-1)^(2/3)`, giving `{0, Gamma[1/3]^18/(4096 Pi^6 w1^6)}`) after `Together`.

**Data structures.** No state beyond a few complex doubles; the exact branch builds its tests as small pure functions (`wp_apply`).

**Complexity / limits.** Constant cost. The exact square and hexagonal rules match the ratio `w3/w1` only syntactically after `Together`: a ratio written as `E^(I Pi/3)` is not recognised (it stays unevaluated), while `(-1)^(1/3)` is. Other exact half-periods stay unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [WeierstrassP](../../special-functions/WeierstrassP/), [WeierstrassPPrime](../../special-functions/WeierstrassPPrime/), [WeierstrassZeta](../../special-functions/WeierstrassZeta/), [WeierstrassSigma](../../special-functions/WeierstrassSigma/), [WeierstrassHalfPeriods](../../special-functions/WeierstrassHalfPeriods/), [Cot](../../elementary-functions/Cot/), [Csc](../../elementary-functions/Csc/), [Sinc](../../special-functions/Sinc/)

- NIST Digital Library of Mathematical Functions, ch. 23 (Weierstrass elliptic and modular functions).
- Source: [`src/special_functions/weierstrass.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/weierstrass.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_weierstrass.c`](https://github.com/stblake/mathilda/blob/main/tests/test_weierstrass.c)

## Notes & additional examples

### Notes

- `WeierstrassInvariants[{w1, w3}]` gives `{g2, g3}` of the lattice spanned by `2 w1` and `2 w3`, computed from theta constants after the basis is reduced. An imaginary part below rounding is cleared.
- Dependent half-periods (a zero, or a real ratio `w3/w1`) emit `EllipticReducedHalfPeriods::nind` and stay unevaluated.
- Exact closed forms exist for the square (`w3/w1 = I`) and hexagonal (`w3/w1 = (-1)^(1/3)`) lattices. The hexagonal ratio must be written in the `(-1)^(1/3)` form: `{1, E^(I Pi/3)}` stays unevaluated.
- Attributes: `Protected`.
