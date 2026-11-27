# WeierstrassHalfPeriods

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WeierstrassHalfPeriods[{g2, g3}]`**

gives the half-periods {w1, w3} of the lattice with invariants g2, g3: tau = w3/w1 in the fundamental domain (Re tau = 1/2 rather than -1/2, Re tau \>= 0 on |tau| = 1) and Re w1 \> 0.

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

Negative discriminant: w1 is real, w3 = w1/2 + I y

```mathematica
In[5]:= WeierstrassHalfPeriods[{2., 3.}]
Out[5]= {1.19722, 0.59861 + 1.17514*I}
```

Positive discriminant: one real and one imaginary half-period

```mathematica
In[6]:= WeierstrassHalfPeriods[{4., 1.}]
Out[6]= {1.22569, 0.0 + 1.49673*I}
```

25 digits

```mathematica
In[7]:= N[WeierstrassHalfPeriods[{2, 3}], 25]
Out[7]= {1.197220889778368567747837, 0.5986104448891842838739185 + 1.175140614639771173415041*I}
```

G3 = 0: the square lattice

```mathematica
In[8]:= WeierstrassHalfPeriods[{1., 0.}]
Out[8]= {1.85407, 0.0 + 1.85407*I}
```

G2 = 0: the hexagonal lattice

```mathematica
In[9]:= WeierstrassHalfPeriods[{0., 1.}]
Out[9]= {1.52995, 0.764977 + 1.32498*I}
```

A double root: one half-period is infinite

```mathematica
In[10]:= WeierstrassHalfPeriods[{12, -8}]
Out[10]= {((-1/2*I) Pi)/Sqrt[3], Infinity}
```

Both half-periods are infinite

```mathematica
In[11]:= WeierstrassHalfPeriods[{0, 0}]
Out[11]= {Infinity, I Infinity}
```

WeierstrassInvariants inverts it

```mathematica
In[12]:= WeierstrassInvariants[WeierstrassHalfPeriods[{2., 3.}]]
Out[12]= {2.0, 3.0}
```

## Implementation notes

**Algorithm.** `builtin_weierstrass_halfperiods` takes a two-element list. `{0, 0}` gives `{Infinity, DirectedInfinity[I]}`. For inexact machine invariants it builds the same certified plan as the function values (`sf_wp_plan`). The plan takes the roots of `4t^3 - g2 t - g3` (`wp_roots`: Cardano plus Newton) and builds a period basis from the complete elliptic integral by complex AGM (`wp_K`, `wp_agm`). `sf_wp_normalize` reduces `tau = w3/w1` to the fundamental domain. The basis is certified by recomputing the invariants from the theta constants (`wp_theta0`); if it fails, the next root ordering is tried. It returns the reduced pair `{w1, w3}`; a double root (`P.kind == 2`) returns `{-I Pi/(2 c), Infinity}` or `{Pi/(2 c), I Infinity}` with `c = Sqrt[3 |e|]`. Exact invariants with a double root (`wp_double_root`) get the symbolic form of the same rule, through `e = -3 g3/(2 g2)`. Higher precision goes to `flint_num_wp_halfperiods`, which finds the roots with `acb_poly_find_roots`, uses `acb_elliptic_k` and certifies with `acb_elliptic_invariants`.

**Data structures.** Uses the `WpPlan` record of the Weierstrass functions. The answer is a `List` of two reals or complexes; a real or purely imaginary half-period is returned as a `Real` or as a complex with zero real part.

**Complexity / limits.** Constant cost: a cubic, two AGMs and a few theta series, about 20 microseconds at machine precision. The normalisation is `tau = w3/w1` in the closed fundamental domain (`Re tau = +1/2` on that boundary, `Re tau >= 0` on `|tau| = 1`), then `Re w1 > 0`. Exact non-degenerate invariants stay unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [WeierstrassP](../../special-functions/WeierstrassP/), [WeierstrassPPrime](../../special-functions/WeierstrassPPrime/), [WeierstrassZeta](../../special-functions/WeierstrassZeta/), [WeierstrassSigma](../../special-functions/WeierstrassSigma/), [WeierstrassInvariants](../../special-functions/WeierstrassInvariants/), [Cot](../../elementary-functions/Cot/), [Csc](../../elementary-functions/Csc/), [Sinc](../../special-functions/Sinc/)

- NIST Digital Library of Mathematical Functions, ch. 23 (Weierstrass elliptic and modular functions).
- Source: [`src/special_functions/weierstrass.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/weierstrass.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_weierstrass.c`](https://github.com/stblake/mathilda/blob/main/tests/test_weierstrass.c)

## Notes & additional examples

### Notes

- `WeierstrassHalfPeriods[{g2, g3}]` returns `{w1, w3}` with `tau = w3/w1` in the closed fundamental domain (`|Re tau| <= 1/2`, `|tau| >= 1`; `Re tau = +1/2` on that boundary and `Re tau >= 0` on `|tau| = 1`), then `Re w1 > 0`. Function values do not depend on this choice.
- Exact invariants evaluate only for `{0, 0}` and for a double root of `4t^3 - g2 t - g3`; otherwise apply `N`.
- Attributes: `Protected`.
