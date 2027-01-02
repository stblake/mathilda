# CurveDivisor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CurveDivisor[c, <|P1 -> m1, P2 -> m2, ...|>]`**

represents the divisor m1 P1 + m2 P2 + ... on the normalisation of the plane curve c. The curve c is an AlgebraicCurve object (or the two arguments f, {x, y}); each P is a smooth point of its projective closure with rational coordinates, given as {x0, y0} (affine) or {x0, y0, z0} (projective, possibly at infinity), and each m an integer; a list of rules may replace the Association. A singular point is allowed when it has a single branch (one place); points not on the curve give ::notpt, multi-branch singular points ::sing, malformed entries ::place and ::pt. The canonical form keys the normalised projective coordinates ({x, y, 1}, {t, 1, 0} or {1, 0, 0}), sorted, merging repeated points and dropping zero multiplicities. Divisors of the same curve add (D1 + D2, D1 - D2) and scale by integers (n D). Properties D\["name"\]: "Degree" (the sum of the multiplicities), "EffectiveQ" (no negative multiplicity), "Support" (the points), "Curve", "RiemannRochBasis" (a basis of L(D), as RiemannRochBasis\[c, D\]), "Dimension" (dim L(D)), and "Properties".

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

An elliptic curve with rational points (2, +-3), (0, +-1), (-1, 0) and the origin (0 : 1 : 0)

```mathematica
In[1]:= e = AlgebraicCurve[y^2 - x^3 - 1, {x, y}];
```

Affine points are keyed by normalised projective coordinates

```mathematica
In[2]:= p1 = CurveDivisor[e, <|{2, 3} -> 1|>]
Out[2]= CurveDivisor[AlgebraicCurve[-1 - x^3 + y^2, {x, y}], <|{2, 3, 1} -> 1|>]
```

A list of rules also works; zero multiplicities are dropped

```mathematica
In[3]:= o = CurveDivisor[e, {{0, 1, 0} -> 1, {-1, 0} -> 0}]
Out[3]= CurveDivisor[AlgebraicCurve[-1 - x^3 + y^2, {x, y}], <|{0, 1, 0} -> 1|>]
```

Integer combinations of divisors of one curve

```mathematica
In[4]:= 2 p1 - 3 o
Out[4]= CurveDivisor[AlgebraicCurve[-1 - x^3 + y^2, {x, y}], <|{0, 1, 0} -> -3, {2, 3, 1} -> 2|>]
```

Properties of P + 2 O

```mathematica
In[5]:= d = p1 + 2 o; {d["Degree"], d["EffectiveQ"], d["Support"], d["Dimension"]}
Out[5]= {3, True, {{0, 1, 0}, {2, 3, 1}}, 3}
```

L(P + 2 O): functions with at most a simple pole at P and a double pole at O

```mathematica
In[6]:= d["RiemannRochBasis"]
Out[6]= {1, (3 + y)/(-2 + x), 2 + x}
```

P - O is not principal; (2, -3) + (2, 3) - 2 O is the divisor of x - 2

```mathematica
In[7]:= {(p1 - o)["Dimension"], (CurveDivisor[e, <|{2, -3} -> 1|>] + p1 - 2 o)["Dimension"]}
Out[7]= {0, 1}
```

The cusp is a singular point with one place, so it is allowed

```mathematica
In[8]:= CurveDivisor[y^2 - x^3, {x, y}, <|{0, 0} -> 2|>]
Out[8]= CurveDivisor[AlgebraicCurve[-x^3 + y^2, {x, y}], <|{0, 0, 1} -> 2|>]
```

The node carries two places: ::sing

```mathematica
In[9]:= Check[CurveDivisor[y^2 - x^2 (x + 1), {x, y}, <|{0, 0} -> 1|>], "not a single place"]
Out[9]= "not a single place"
```

The properties a divisor answers

```mathematica
In[10]:= p1["Properties"]
Out[10]= {"Curve", "Degree", "Dimension", "EffectiveQ", "RiemannRochBasis", "Support"}
```

## Algorithm

ac_divisor.c ------------ CurveDivisor (divisors on the normalisation of a plane curve) and RiemannRochBasis (bases of Riemann-Roch spaces L(D)).

```text
DIVISORS.  CurveDivisor[c, <|P -> m, ...|>] with P a rational point of the
```

projective closure, given as {x0, y0} (affine) or {x0, y0, z0}; the point

```text
must be smooth, so it is a single place.  The canonical form keys the
```

normalised projective coordinates ({x, y, 1}, {t, 1, 0} or {1, 0, 0}),

```text
sorted, with zero multiplicities dropped.  Divisors of one curve add and
```

scale through UpValues (D1 + D2, n D, D1 - D2), installed on first use.

RIEMANN-ROCH (Brill-Noether residue theorem, as in Haché's algorithm and

```text
Singular's brnoeth).  The series cut on C by adjoint forms of degree m,
less the conductor, is complete for m >= d - 3 (Noether).  So, with B an
```

adjoint form of degree m, not divisible by f, vanishing on D+ (div(B) >= D+ at the places of D):

```text
    L(D) = { A/B : A adjoint of degree m, div(A) >= div(B) - D } / (f),
i.e. at every place P of C, v_P(A) >= v_P(B) - D(P).  The places where this
```

says anything are those of C . B (B adjoint vanishes at the singular points, which makes A adjoint too) and those of D with D(P) < 0; all are reached through the Duval branches of the common points (ac_common_branches) and

```text
give exact rational linear conditions on the coefficients of A.  Multiples
of f satisfy every condition and are factored out.  If deg D > 2g - 2 the
```

dimension must be deg D - g + 1 (Riemann-Roch), which is checked.

## Implementation notes

**Algorithm.** `builtin_curve_divisor` takes the curve through `ac_curve_from_args` (object or `f, {x, y}`) and the divisor as an Association or a list of rules. `places_parse` validates each entry:

1. `place_parse` reads `{x0, y0}` or `{x0, y0, z0}` with rational entries (`::pt`), normalises the projective point to `{x, y, 1}`, `{t, 1, 0}` or `{1, 0, 0}`, and records its chart (z = 1, y = 1 or x = 1) and chart coordinates.
2. `place_on_curve` evaluates the homogenised F (`ac_bpoly_homogenize`) at an integral representative (`::notpt` if nonzero) and its three partial derivatives, to decide smoothness.
3. A singular point is accepted only if `place_branch_count`, which counts Duval branches through it in its chart with `ac_branches_at_point`, finds exactly one place (`::sing` otherwise). Such a place is flagged so that Riemann–Roch adds its conductor exponent.
4. Repeated points are merged by adding multiplicities.

`div_canonical` then drops zero multiplicities, sorts the keys with `KeySort`, and returns `CurveDivisor[canonical curve, assoc]`. A canonical divisor evaluates to itself. On first use `div_install_rules` installs two UpValues on `CurveDivisor`: D1 + D2 → `Merge[{a, b}, Total]`, and n D → `Map[n # &, a]`. D1 − D2 follows from these as D1 + (−1)·D2. Property access `D["name"]` is handled by `ac_divisor_apply`. `"Degree"`, `"EffectiveQ"`, `"Support"` and `"Curve"` read the Association directly. `"RiemannRochBasis"` and `"Dimension"` re-parse the places and call `rr_basis` (see `RiemannRochBasis`).

**Data structures.** A place is an `AcPlace`: normalised projective coordinates X, Y, Z as `fmpq`, the chart, the chart coordinates (u0, v0), the multiplicity and a singular flag. The divisor itself is the expression `CurveDivisor[c, <|{X, Y, Z} -> m, ...|>]`. There is no separate cache. Arithmetic is ordinary rule rewriting on Associations, and the result is re-canonicalised when it evaluates.

**Complexity / limits.** Validation is one polynomial evaluation per point, plus a branch count at singular points. Only rational points that carry a single place are representable. Places at algebraic points, and individual branches of a node or another multi-branch singularity, are not supported yet. These need places given by Galois orbits or by Puiseux branches. The UpValues match only divisors of syntactically the same canonical curve, so divisors of different curves stay unevaluated sums.

- `Protected`.
- Each point must be smooth, or singular with a single branch (one place).
- The canonical form normalises the keys and drops zero multiplicities.
- `D1 + D2`, `D1 - D2` and `n D` work through UpValues.
- Properties: `"Degree"`, `"EffectiveQ"`, `"Support"`, `"Curve"`,
  `"RiemannRochBasis"`, `"Dimension"`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- W. Fulton, Algebraic Curves: An Introduction to Algebraic Geometry, W. A. Benjamin 1969 (reprinted 2008), ch. 8 (divisors, the Brill-Noether residue theorem, Riemann-Roch).
- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- Source: [`src/alg_curves/ac_divisor.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_divisor.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)

## Notes & additional examples

### Notes

- A divisor is a finite formal sum Σ m_P P of places of the normalisation.
  Here every P is a rational point of the projective closure that carries a
  single place: a smooth point, or a singular point with one branch (a cusp,
  for instance). Points are given as `{x0, y0}` or `{x0, y0, z0}` with rational
  coordinates.
- Canonical form: the keys are normalised projective coordinates (`{x, y, 1}`,
  `{t, 1, 0}` or `{1, 0, 0}`), sorted. Repeated points are merged and zero
  multiplicities dropped. Every key is validated, zero multiplicity or not.
- Arithmetic: `D1 + D2`, `D1 - D2` and `n D` work through UpValues of
  `CurveDivisor`, installed on first use. They apply only to divisors of the
  same curve. The result is re-canonicalised.
- Properties `D["name"]`: `"Degree"` (Σ m_P), `"EffectiveQ"` (no negative
  m_P), `"Support"`, `"Curve"`, `"RiemannRochBasis"` (a basis of L(D)),
  `"Dimension"` (ℓ(D) = dim L(D)) and `"Properties"`. An unknown name gives
  `CurveDivisor::nomthd`.
- Messages: `::place` (an entry that is not point → integer), `::pt` (a point
  without rational coordinates, such as `{Sqrt[2], 0}`), `::notpt` (not on the
  curve), `::sing` (a singular point with several branches).
- Not yet supported: places at algebraic, non-rational points, and individual
  branches of a multi-branch singular point.
- Attributes: `Protected`.
- See also: `RiemannRochBasis`, `AlgebraicCurve`, `AlgebraicCurveIntersections`.
