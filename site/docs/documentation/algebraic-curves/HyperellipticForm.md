# HyperellipticForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HyperellipticForm[c, {u, v}]`**

gives a hyperelliptic model of the hyperelliptic plane curve c: {v^2 == P(u), {u -\> U(x, y), v -\> V(x, y)}} with P a squarefree polynomial of degree 2g + 1 or 2g + 2 over the rationals and the birational map from c. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}; u, v are symbols. Algorithm: u is a ratio of two holomorphic differentials of degree 2 on the curve (the canonical map factors through the degree-2 quotient); x then has degree 2 over Q(u), with minimal polynomial a2 x^2 + a1 x + a0 taken from Res\_y(f, num(u) - U den(u)), and v = (2 a2 x + a1)/s(u) with s(u)^2 the square part of the discriminant a1^2 - 4 a0 a2. The model is verified on the curve. A non-hyperelliptic curve gives ::nhyp. The same as c\["HyperellipticForm", {u, v}\].

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= HyperellipticForm[3 y^2 - 12 x^6 - 1, {x, y}, {u, v}]
Out[1]= {v^2 == 3 + 36 u^6, {u -> x, v -> 3 y}}
```

### Applications (9)

A genus-2 quartic that is not quadratic in y: u = (y^2 - 1)/x^2 gives x = (u - 1)^2 and y^2 = 1 + u (u - 1)^4

```mathematica
In[2]:= HyperellipticForm[(y^2 - x^2 - 1)^2 - x^5, {x, y}, {u, v}]
Out[2]= {v^2 == 1 + u - 4 u^2 + 6 u^3 - 4 u^4 + u^5, {u -> (-1 + y^2)/x^2, v -> y}}
```

Genus 2 from a curve that is cubic in y; u = y/x is a ratio of differentials

```mathematica
In[3]:= h = HyperellipticForm[x^4 + y^3 + x y, {x, y}, {u, v}]
Out[3]= {v^2 == -4 u + u^6, {u -> y/x, v -> (2 x^4 + y^3)/x^3}}
```

The model holds on the curve; the function checks this before returning

```mathematica
In[4]:= PolynomialRemainder[Numerator[Together[(h[[1, 1]] - h[[1, 2]]) /. h[[2]]]], x^4 + y^3 + x y, y]
Out[4]= 0
```

Genus 3: P has degree 2g + 2 = 8

```mathematica
In[5]:= First[HyperellipticForm[(x^2 + y^2 - 1)^2 - x^7, {x, y}, {u, v}]]
Out[5]= v^2 == u - u^4 + u^8
```

The model has the same genus

```mathematica
In[6]:= AlgebraicCurveGenus[v^2 - u^8 + u^4 - u, {u, v}]
Out[6]= 3
```

Completing the square: v = 2 y - 1

```mathematica
In[7]:= HyperellipticForm[4 y^2 - 4 y - x^5 - 1, {x, y}, {u, v}]
Out[7]= {v^2 == 2 + u^5, {u -> x, v -> -1 + 2 y}}
```

A curve already in form gives the identity map

```mathematica
In[8]:= HyperellipticForm[y^2 - x^7 - 1, {x, y}, {u, v}]
Out[8]= {v^2 == 1 + u^7, {u -> x, v -> y}}
```

The property form: a superelliptic cubic cover of genus 2

```mathematica
In[9]:= AlgebraicCurve[y^3 - x^4 + x^2, {x, y}]["HyperellipticForm", {u, v}]
Out[9]= {v^2 == 4 + u^6, {u -> y/x, v -> (2 x^4 - y^3)/x^3}}
```

The Klein quartic is not hyperelliptic: ::nhyp

```mathematica
In[10]:= HyperellipticForm[x^3 y + y^3 + x, {x, y}, {u, v}]
Out[10]= HyperellipticForm[x + x^3 y + y^3, {x, y}, {u, v}]
```

## Implementation notes

**Algorithm.** `prop_hyperelliptic_form` first runs the hyperelliptic test (`prop_hyperelliptic_q`). A curve that fails gives `::nhyp`. On a hyperelliptic curve the canonical map factors through the degree-2 quotient C → P¹, so a ratio of two holomorphic differentials is a function of that quotient. The candidates are u = ω_i/ω_1, i = 2, …, g. For genus 2 every such ratio has degree 2. For each candidate, and for w = x (eliminating y) or w = y (eliminating x), the function computes Res(num u − U·den u, f) with respect to the other variable. It looks for an irreducible factor a₂w² + a₁w + a₀ that is quadratic in w and actually involves U. That factor is the minimal polynomial of w over Q(u), so [Q(C) : Q(u)] = 2. Completing the square gives V = 2a₂w + a₁ with V² = a₁² − 4a₀a₂. The discriminant is factored. Square factors in U are moved into s(U), and the square part of the rational constant is removed by factoring its numerator times its denominator (`FactorInteger`). The model is v² = P(u) with v = (2a₂w + a₁)/s(u). It is accepted only if P has degree 2g + 1 or 2g + 2 and `PolynomialRemainder` shows that V² − P(U) vanishes modulo f.

**Data structures.** The differentials are `Expr` rational functions P_k/f_y. The resultants and factorisations use the kernel's `Resultant` and `FactorList`. The output is `{v^2 == P(u), {u -> U(x, y), v -> V(x, y)}}`, with P a squarefree polynomial in u with rational coefficients.

**Complexity / limits.** The cost is at most 2(g − 1) resultants and factorisations of degree about d·deg u, which is fast for moderate degrees. The map V can be large when u has a high-degree denominator. The model is over Q, but its constant is reduced only by integer squares, so P is not normalised further (no Möbius change of u). Only the forward map is returned. The inverse map is not computed. If no ratio of differentials has a quadratic factor in x or in y, the result is `::fail`.

- `Protected`. Correspond to Maple's `algcurves[is_hyperelliptic]`.
- The test is Noether's theorem: the products of the holomorphic
  differentials span 2g − 1 dimensions on a hyperelliptic curve and 3g − 3
  otherwise. Genus 2 is always hyperelliptic.
- u is a ratio of two differentials, a function of degree 2. A coordinate of
  degree 2 over Q(u) then gives v from its discriminant, with the square
  parts (the constant included) removed.

**Attributes:** `Protected`.

## References

**See also:** [HyperellipticCurveQ](../../algebraic-curves/HyperellipticCurveQ/), [True](../../control-flow/True/), [Protected](../../expression-information/Protected/)

- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123.
- M. van Hoeij, Rational parametrizations of algebraic curves using a canonical divisor, J. Symbolic Comput. 23 (1997) 209-227.
- Source: [`src/alg_curves/ac_forms.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_forms.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)

## Notes & additional examples

### Notes

- The result is `{v^2 == P(u), {u -> U(x, y), v -> V(x, y)}}`, a birational map
  from the curve onto v² = P(u). P is squarefree with rational coefficients and
  has degree 2g + 1 or 2g + 2. Only the forward map is returned.
- u is a ratio of two holomorphic differentials, which is a function of degree 2
  on a hyperelliptic curve. x or y then has degree 2 over Q(u), and v comes from
  its discriminant after the square factors are removed, the rational constant
  included.
- The model is not normalised any further. Möbius changes of u, which could move
  a root of P to ∞ (degree 2g + 2 → 2g + 1), are not applied.
- Messages: `::nhyp` (not hyperelliptic, which includes genus 0 and 1), `::vars`
  (the target is not a pair of symbols), `::fail`.
- Attributes: `Protected`. Same as `c["HyperellipticForm", {u, v}]`.
- See also: `HyperellipticCurveQ`, `HolomorphicDifferentials`, `WeierstrassForm`,
  `AlgebraicCurveGenus`.
