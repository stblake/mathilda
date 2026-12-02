# Algebraic Curves

The plane algebraic curves package lives in `src/alg_curves/`. A curve is a
first-class `AlgebraicCurve[...]` object. It answers property queries
(`c["Degree"]`), and every query that has a top-level head also accepts the raw
form `f, {x, y}`. Invariants are computed once per curve and cached.

The package requires FLINT. In a build without it, every head stays
unevaluated and emits `::noflint`.

The roadmap is in [`ALG_CURVES_PLAN.md`](../../../ALG_CURVES_PLAN.md) and the
literature in [`docs/references/alg_curves/`](../../references/alg_curves/README.md).

## AlgebraicCurve
- `AlgebraicCurve[f, {x, y}]`: the affine plane curve f(x, y) = 0.
- `AlgebraicCurve[F, {x, y, z}]`: the projective curve F(x, y, z) = 0, where F
  is homogeneous.

**Features**:
- `Protected`. The object evaluates to a canonical form, which is a normal
  form: a canonical curve evaluates to itself (a cache probe):
  - the denominators and the integer content are cleared;
  - the coefficient of the highest power of y (and, within it, of the highest
    power of x) is positive.
- Validation:
  - f must be a polynomial with rational coefficients in exactly the listed
    symbols (`::poly`, and `::hom` for an inhomogeneous projective F);
  - f must have positive degree in y, because the package projects onto the
    x-line (`::ydeg`);
  - f must be irreducible over Q (`::irred`, which names the factorisation).
  - An invalid specification stays unevaluated after its message.
- f only has to be irreducible over Q, not over the algebraic closure.
  Absolute irreducibility is the property `"AbsolutelyIrreducibleQ"`.
- Properties (`c["Properties"]` lists them):

  | Property | Value |
  |---|---|
  | `"Polynomial"` | the canonical defining polynomial |
  | `"Variables"` | the variable list |
  | `"Degree"` | the total degree, which is the degree of the projective closure |
  | `"ProjectiveQ"` | `True` for a curve given in `{x, y, z}` |
  | `"AffinePolynomial"` | f(x, y), or F(x, y, 1) for a projective curve |
  | `"AffineCurve"` | the affine chart z = 1 as an `AlgebraicCurve` |
  | `"AbsolutelyIrreducibleQ"` | irreducible over the algebraic closure; decided exactly |
  | `"Homogenize"` | `c["Homogenize", z]`, the same as `HomogenizeCurve[c, z]` |
- An unknown property gives `AlgebraicCurve::nomthd`. A property called with
  the wrong number of arguments gives `AlgebraicCurve::pargs`.

```mathematica
In[1]:= c = AlgebraicCurve[2 y^2 - 2 x^3 - 2 x, {x, y}]
Out[1]= AlgebraicCurve[-x - x^3 + y^2, {x, y}]

In[2]:= {c["Degree"], c["AbsolutelyIrreducibleQ"]}
Out[2]= {3, True}

In[3]:= AlgebraicCurve[x^2 - 2 y^2, {x, y}]["AbsolutelyIrreducibleQ"]
Out[3]= False

In[4]:= AlgebraicCurve[x^2 - y^2, {x, y}]
AlgebraicCurve::irred: x^2 - y^2 is not irreducible over the rationals: it is (x - y)*(x + y).
Out[4]= AlgebraicCurve[x^2 - y^2, {x, y}]
```

## AlgebraicCurveQ
- `AlgebraicCurveQ[c]`: `True` if c is a valid, canonical `AlgebraicCurve`,
  and `False` otherwise.

**Features**:
- `Protected`. It never emits a message: its own validation probe runs
  muted.

## HomogenizeCurve
- `HomogenizeCurve[c, z]`: the projective closure of the affine curve c, as an
  `AlgebraicCurve` in `{x, y, z}`.
- `HomogenizeCurve[f, {x, y}, z]`: the same for a polynomial.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[homogeneous]`. The inverse is
  `c["AffineCurve"]`.
- z must be a symbol different from x and y (`::var`).

```mathematica
In[1]:= HomogenizeCurve[y^2 - x^3 - x, {x, y}, z]
Out[1]= AlgebraicCurve[-x^3 + y^2 z - x z^2, {x, y, z}]
```
