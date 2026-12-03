### Worked examples

```mathematica
In[1]:= IntegralBasis[y^2 - x^3, {x, y}]  (* the cusp: y/x = x^(1/2) is integral over Q[x] *)
```

```mathematica
In[1]:= IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}]  (* a deeper singularity needs denominators up to x^5 *)
```

```mathematica
In[1]:= IntegralBasis[y^2 - (x^2 - 2)^3 (x - 1), {x, y}]  (* the prime of Q[x] is x^2 - 2, treated as one Galois class *)
```

```mathematica
In[1]:= IntegralBasis[y^4 - x^3 (x - 1)^2, {x, y}]  (* two primes, x and x - 1, at once *)
```

```mathematica
In[1]:= IntegralBasis[x y^2 - 1, {x, y}]  (* not monic in y: y = x^(-1/2) has a pole at x = 0, but w = x y is integral *)
```

```mathematica
In[1]:= IntegralBasis[3 x y^2 - x^3 - 1, {x, y}]  (* the basis is reported in w = lc_y(f) y, here w = 3 x y *)
```

```mathematica
In[1]:= IntegralBasis[y^2 - x^5 - 1, {x, y}]  (* {1, y} although the curve is singular at infinity: the basis sees only the finite x-line *)
```

```mathematica
In[1]:= b = IntegralBasis[y^3 - x^7, {x, y}]; PowerExpand[b /. y -> x^(7/3)]  (* on the branch y = x^(7/3) the basis is 1, x^(1/3), x^(2/3) *)
```

```mathematica
In[1]:= {Exponent[Discriminant[y^3 - x^7, y], x], 2 (2 + 4) + 2}  (* the Dedekind relation: deg disc = 2 Sum deg D_i + finite ramification *)
```

### Notes

- The result b_0 = 1, b_1, …, b_{n−1} (n = deg_y f) is a basis of the integral
  closure of Q[x] in Q(x)[y]/(f), as a free Q[x]-module. These are the functions
  with no pole over any finite x. Poles over x = ∞ are not constrained.
- The basis is triangular: b_d = (w^d + lower powers of w)/D_d(x), with
  D_0 | D_1 | … | D_{n−1} and w = a·y, a = lc_y(f). The computation runs in the
  monic model g(x, w) = a^(n−1) f(x, w/a), in which w is integral. When f is
  monic in y, w = y. A basis is unique only up to triangular unimodular
  changes, so other systems may print a different but equivalent basis (equal
  as Q[x]-modules).
- Only the primes p of Q[x] with p² | disc_w(g) can occur in the denominators.
  A curve whose discriminant is squarefree gets {1, w, …, w^(n−1)} immediately.
- Certificate: deg disc_w(g) = 2 Σ deg D_i + Σ_{finite places}(e − 1), the
  Dedekind relation between the index and the discriminant. The ramification
  is computed independently by the genus walk. A mismatch gives `::intern`.
  `::fail` means the local computation could not complete.
- Irreducibility over Q is enough. The curve need not be absolutely
  irreducible.
- The same as `c["IntegralBasis"]`, cached on the curve. Corresponds to Maple's
  `algcurves[integral_basis]`. For the ring of integers of a number field see
  `NumberFieldIntegralBasis`.
- Attributes: `Protected`.
- See also: `PuiseuxSeries`, `HolomorphicDifferentials`,
  `AlgebraicCurveSingularities`, `NumberFieldIntegralBasis`.
