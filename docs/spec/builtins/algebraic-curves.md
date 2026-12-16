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

## AlgebraicCurveSingularities
- `AlgebraicCurveSingularities[c]` and `AlgebraicCurveSingularities[f, {x, y}]`:
  the singular points of the projective closure of the curve.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[singularities]`. The same as
  `c["Singularities"]`.
- Returns one Association per point, with each Galois conjugate listed
  separately:

  | Key | Value |
  |---|---|
  | `"Point"` | exact projective coordinates `{x0, y0, 1}`, `{t, 1, 0}` or `{1, 0, 0}` |
  | `"Multiplicity"` | the order of f at the point |
  | `"Delta"` | the δ invariant |
  | `"Branches"` | the number of analytic branches |
- Method: Duval's rational Newton–Puiseux over exact number fields.
  - Each irreducible factor of disc_y(f)·lc_y(f) is analysed once, at one
    root.
  - δ = (S − R)/2, where S is the sum of the Puiseux contact orders over
    ordered pairs of roots and R = Σ(e − 1) over the places at the point.
  - Points at infinity are found in the charts y = 1 and x = 1.

```mathematica
In[1]:= AlgebraicCurveSingularities[y^2 - (x^2 - 2)^2 (x + 5), {x, y}]
Out[1]= {<|"Point" -> {Sqrt[2], 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>,
         <|"Point" -> {-Sqrt[2], 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>,
         <|"Point" -> {0, 1, 0}, "Multiplicity" -> 3, "Delta" -> 4, "Branches" -> 1|>}
```

## AlgebraicCurveGenus
- `AlgebraicCurveGenus[c]`: the geometric genus of an absolutely irreducible
  curve.
- ``AlgebraicCurveGenus`RiemannHurwitz[c]`` and ``AlgebraicCurveGenus`Plucker[c]``:
  one method each.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[genus]`.
- `Method`:

  | Setting | What it computes |
  |---|---|
  | `Automatic` (default) | both methods; the genus is returned only if they agree, otherwise `::intern` |
  | `"RiemannHurwitz"` | 2g − 2 = −2n + Σ(e − 1) over every place above P¹ₓ, including x = ∞ and y = ∞ |
  | `"Plucker"` | g = (d − 1)(d − 2)/2 − Σ δ_P over the singular points |

  Each setting is also a head: ``AlgebraicCurveGenus`RiemannHurwitz``,
  ``AlgebraicCurveGenus`Plucker``.
- A factor of the discriminant that occurs exactly once (and does not divide
  lc_y) is a simple branch point and is counted without any number-field
  arithmetic. A smooth sextic takes under 1 ms.
- A curve that is not absolutely irreducible gives `::absirr` and stays
  unevaluated.
- `c["GenusCertificate"]` returns both values as
  `<|"RiemannHurwitz" -> g1, "Plucker" -> g2|>`.

```mathematica
In[1]:= AlgebraicCurveGenus[x^3 y + y^3 + x, {x, y}]          (* Klein quartic *)
Out[1]= 3

In[2]:= AlgebraicCurveGenus[(y^2 - x^3)^2 - x^7, {x, y}, Method -> "Plucker"]
Out[2]= 0
```

## NewtonPolygon
- `NewtonPolygon[c, {x, x0}]`: the Newton polygon of f(x0 + u, y), as
  `<|"Vertices" -> {{j, i}, ...}, "Exponents" -> {s, ...}, "Multiplicities" -> {n, ...}|>`.

**Features**:
- `Protected`.
- x0 may be:
  - an exact rational;
  - an algebraic number, of which only the minimal polynomial is used, since
    the polygon is the same at every Galois conjugate;
  - `Infinity`.
- Each edge carries n roots y ~ (x − x0)^s:
  - s > 0: the roots tend to 0;
  - s = 0: the roots tend to a finite nonzero value;
  - s < 0: the roots tend to infinity.

```mathematica
In[1]:= NewtonPolygon[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0}]
Out[1]= <|"Vertices" -> {{0, 7}, {1, 3}, {3, 0}}, "Exponents" -> {4, 3/2}, "Multiplicities" -> {1, 2}|>
```

## PuiseuxSeries
- `PuiseuxSeries[c, {x, x0, n}]`: the Puiseux series y(x) of every branch over
  x = x0, to order (x − x0)^n. x0 is rational or `Infinity`.
- `PuiseuxSeries[c, {x, x0, n}, t]`: Duval's rational parametrizations
  `{x -> x0 + γ t^e, y -> series in t}` instead.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[puiseux]` and
  `algcurves[algfun_series_sol]`.
- One series per Galois class of branches, with exact coefficients (radicals
  or `Root` objects at one fixed embedding).
- Branches through every finite fibre point and branches with y → ∞ are all
  included; the latter have negative exponents.
- At x0 = `Infinity` the result is `SeriesData[1/x, 0, ...]`, the kernel's
  convention.
- Not yet supported: expansion at an irrational algebraic x0 (`::alg`).

```mathematica
In[1]:= PuiseuxSeries[y^2 - x^2 - x^3, {x, y}, {x, 0, 3}]
Out[1]= {x + 1/2 x^2 + O[x]^3, -x - 1/2 x^2 + O[x]^3}

In[2]:= PuiseuxSeries[y^2 + 2 x^3, {x, y}, {x, 0, 3}, t]
Out[2]= {{x -> -1/2 t^2, y -> -1/2 t^3 + O[t]^6}}
```

## IntegralBasis
- `IntegralBasis[c]`: a basis b₀ = 1, …, b_{n−1} of the integral closure of
  Q[x] in Q(x)[y]/(f), as a free Q[x]-module (n = deg_y f).

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[integral_basis]`.
- The basis is triangular: b_d = (a^d y^d + …)/D_d with D₀ | D₁ | …, where
  a = lc_y(f). The computation runs in the monic model w = a·y.
- Algorithm (van Hoeij 1994):
  - b_d starts as w·b_{d−1}.
  - For each prime p of Q[x] with p² | disc, b_d is replaced by
    (b_d + Σ cᵢ bᵢ)/p, with deg cᵢ < deg p, while integrality at every
    Puiseux branch over the roots of p allows it.
  - Integrality is an exact linear condition, imposed at one branch per
    Galois class.
- Certificate: deg disc_w = 2 Σ deg D_i + the finite ramification, which is
  computed independently. A mismatch gives `::intern`.

```mathematica
In[1]:= IntegralBasis[y^3 - x^7, {x, y}]
Out[1]= {1, y/x^2, y^2/x^4}
```

- `c["IntegralBasisData"]` (v0.7035) is the same basis as exact pairs `{N_d(x, y), D_d(x)}`,
  where `b_d = N_d / D_d` and `N_d` is expanded in `y`. Consumers that need the numerators
  and denominators separately use it; it is cached with the curve. Trager's algorithm on
  general curves reads it.
  - A `TimeConstrained` deadline is polled between the integrality steps, and the
    computation returns cleanly when the deadline passes.

```mathematica
In[2]:= AlgebraicCurve[y^3 - x^7, {x, y}]["IntegralBasisData"]
Out[2]= {{1, 1}, {y, x^2}, {y^2, x^4}}
```

- `IntegralBasis[c, Modulus -> p]` (v0.7036) is the integral basis of the curve reduced
  mod the prime p: the integral closure of GF(p)[x] in GF(p)(x)[y]/(f mod p), with
  coefficients in 0..p−1. `c["IntegralBasisData", Modulus -> p]` gives the same as pairs.
  Trager's torsion test (reduction mod a good prime) is the consumer.
  - Requires p > deg_y f. All ramification is then tame, and the algorithm is the one
    above: Duval's Puiseux expansions run over GF(p^k) residue fields (FLINT `fq_nmod`),
    and the integrality conditions are linear over GF(p).
  - Certificate: the tame Dedekind relation with the ramification counted over every prime
    factor of disc mod p, plus a census check (Σ f·e = n·deg P over each prime).
  - `::modp`, and the call stays unevaluated, when p is not a prime, p ≤ deg_y f, lc_y f
    vanishes mod p, or f is not squarefree in y mod p. `Modulus -> 0` is the basis over Q.
  - At a bad prime the singularities change and the index grows. For example, mod 5
    y² − (x²+1)³(x−2) acquires (x+2)(x+3)² as denominator, because x − 2 ≡ x + 3 divides
    x² + 1.

```mathematica
In[3]:= IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}, Modulus -> 11]
Out[3]= {1, y/x, y^2/x^3, (10 x^3 y + y^3)/x^5}
```

- `IntegralBasis[f, {x, y}, Extension -> a]` (v0.7038) is the integral basis over the number
  field Q(a): the integral closure of Q(a)[x] in Q(a)(x)[y]/(f). Every algebraic number in f
  must lie in Q(a); it is written in a by `ToNumberField`, and `::extn` is issued otherwise.
  The result is written back in a. The internal form
  `AlgebraicCurves`IntegralBasisData[F, {x, y}, {t, mu}]` takes F with coefficients
  polynomial in t modulo `mu(t)`. Trager's general-curve engine uses this form over its
  number fields.
  - The algorithm is van Hoeij's over K:
    - the discriminant is factored over K by Trager's norm method;
    - each prime's residue field K[x]/(P) is built directly from the norm data;
    - the unknowns are written in K-coordinates θ^k x^t, so the conditions are rational.
  - The certificate is the Dedekind relation over K, with the census Σ [E:K] e = n deg_K P.

```mathematica
In[5]:= IntegralBasis[y^2 - (x - Sqrt[2])^2 (x + 5), {x, y}, Extension -> Sqrt[2]]
Out[5]= {1, y/(-Sqrt[2] + x)}
```

- *Efficiency (v0.7038, all three fields).*
  - **Split fibres.** The fibre over each prime is split (`src/alg_curves/ac_etale.c`).
    The simple roots of g(α, y), and every ordinary multiple point (squarefree tangent
    cone, no vertical tangent), are handled as one étale algebra K0[y]/(s), resp.
    K1[ξ]/(φ). Their branches are lifted by Newton's method in A[[T]], with no
    factorisation and no field extension. Only the remaining singular points go through
    Duval's expansion.
  - **Cached branches.** Branches are enumerated once per prime, at the per-branch
    precision e·k + 1 (`AcBranchCache`), and replayed for every basis element and step.
  - **Cheap series.** Numerators are evaluated on a branch by binomial substitution
    x = α + γT^e (truncated Horner) and Horner in w.
  - **Field arithmetic.** Embedding θ into an extension uses one rational linear solve, not
    a gcd over the large field. The Newton leaf series inverts its constant only once.
    Chart coefficients are mapped through a table of θ-powers accumulated as rational
    polynomials.
  - **Certificate from the cache.** The ramification for the certificate is read from the
    cached branches.
  - **Timings.** The degree-8 curve of √x·√(1+√(1+x³)) took more than 60 s over Q and now
    takes 0.07 s. Its base change to Q(√2), with residue fields of degree 24, takes 1.2 s
    (71 s before the étale split).
  - **Large residue fields (unreleased: integral-basis optimisation).**
    - A repeated root of a fibre that is linear over the residue field K0 is
      irreducible: `ac_nf_factor` no longer computes its Trager norm (a resultant
      and a factorisation over Q of degree [K0 : Q]).
    - Over a number field, gcd and extended gcd (squarefree parts of fibres,
      tangent cones, the inverse of g_y in the Newton lifts) use the certified
      multi-modular engine of `src/poly/ffield` (`ac_nf_poly_gcd`,
      `ac_nf_poly_xgcd`). The Euclidean remainder sequence swells with the field
      degree. FLINT's Euclidean routine stays as the fallback.
    - On a degree-6 curve over Q(3^(1/6)), with a residue field of degree 36:
      50.3 s became 8.4 s. Over Q(3^(1/3) + √3), with a non-binomial minimal
      polynomial, 70.3 s became 10.6 s. The basis is unchanged
      (`tools/intbasis_bench.m`).

- `c["PlaceCounts", r, Modulus -> p]` (v0.7037) is `{N_1, …, N_r}`, where `N_k` is the
  number of places of degree 1 of the curve's function field over GF(p^k), i.e. points of
  the smooth projective model; p must be a prime > deg_y f. The count r may be up to 40,
  with the work bound p^r <= 4*10^7. It was r <= 12, which kept genus 13 at p = 3 out
  of Trager's torsion (unreleased: Trager high genus).
  - Ordinary fibres are counted by closed points (unreleased: Trager timeout
    optimisation). A closed point of degree e of the x-line is a Frobenius orbit of e
    elements x0 of GF(p^e); one representative per orbit is enough. The places over it
    are the irreducible factors of f(x0, y) over GF(p^e), and a factor of degree j is a
    place of degree e·j. One distinct-degree factorisation per orbit, cut off at degree
    r/e, gives the number A_d of places of each degree d ≤ r, and then
    N_k = Σ_{d | k} d·A_d for every k at once. At the top degree only
    gcd(f(x0, y), y^q − y) is needed.
  - Fields of order up to 2^24 use Zech logarithms (`fq_zech`). Their tables take 16 bytes
    per element, so 61^4 runs at 354 MB. Larger fields use `fq_nmod`.
  - y^(p^e) mod f(x0, y) comes from the p-power map, which is semilinear over Frobenius:
    u^p = Σ σ(u_i) A^i, with A = y^p. The map is applied e times, with no modular
    squaring by p^e.
  - Against the former enumeration (every x0 in GF(p^k) for every k, roots found one by
    one): a genus-4 sextic mod 19 took 53 s and now takes 0.4 s. A genus-4 quartic
    mod 41 (q = 41^4) took about 139 s and now takes 13 s.
  - The fibres over roots of lc·disc, and x = ∞, count the rational Puiseux branch
    classes over GF(p^k) whose expansion needs no field extension.
  - `Method -> "Enumerate"` runs the former enumeration, and `Method -> "ClosedPoints"`
    runs the closed-point count without Zech tables. Both are reference routes for the
    tests, and both give the same counts.
  - With N_1..N_g, Newton's identities give the L-polynomial and the class number
    #Jac(GF(p)) = L(1). Trager's torsion test on general curves uses it.
  - p^r is bounded by 4·10^7.

```mathematica
In[4]:= AlgebraicCurve[y^2 - x^3 - x - 1, {x, y}]["PlaceCounts", 2, Modulus -> 5]
Out[4]= {9, 27}
```

- `c["LPolynomial", Modulus -> p]` (unreleased: Trager p-adic L-polynomial) is the
  L-polynomial `{1, a_1, ..., a_2g}` of the curve mod p, `L(T) = Prod (1 - alpha_i T)`,
  by p-adic cohomology. Its cost is polynomial in the genus and linear in p, where
  `PlaceCounts` costs p^g.
  - It applies to a curve of degree 2 in y (Kedlaya's algorithm), or to a binomial
    `a_m y^m + a_0` (Gaudry and Guerel's generalisation). p must be an odd prime that
    does not divide m. The model mod p is w^m = F(x), the exponents of the factors of
    F reduced mod m.
    - Exponents 0 and 1 (F squarefree) take the squarefree kernel. When every
      exponent equals one e prime to m, F^k with k e = 1 mod m is the same curve and
      is squarefree.
    - Mixed exponents, each prime to m (v0.7062), as in
      `((x^4 + 1)^2 (x + 2))^(1/3)`: the poles are measured in the radical
      R = Prod f_i instead of F, and the reduction `v = A R + B G_s` is solved
      class by class over the idempotents of R (see `kd_lpoly_mixed` in
      `src/alg_curves/ac_kedlaya.c`). The genus is (m - 1)(deg R - 1)/2.
    - An optional third argument chooses the kernel: `"Automatic"` (the default),
      `"Squarefree"` (the former scope; a mixed model is declined) or `"RPole"` (the
      mixed kernel on every model with m >= 3, a cross-check of the two).
    - For m = 2 any degree of F is taken. An even degree has two points at infinity;
      their class has eigenvalue `(lc/p) p`.
    - For m >= 3, gcd(m, deg F) = 1 is required. A degree divisible by m is first
      lowered by `x = x0 + 1/u` at a root of F mod p.
  - Frobenius acts on the basis `x^i y^-j dx`.
    - Arithmetic is exact mod p^W. Divisions by multiples of p are tracked in a scale.
    - The characteristic polynomial is computed exactly.
    - The truncation and lattice losses are logarithmic and covered by margins.
  - Checks; any failure gives no answer, with an `lpoly` message:
    - every coefficient is p-integral;
    - the functional equation holds;
    - the Weil bounds hold;
    - `N_1 = p + 1 + a_1` matches a direct count.
  - It agrees with `PlaceCounts` wherever both apply.
  - A reduction of lower genus gives a shorter list.
  - Genus 14 at p = 5 takes 5 s; genus 20 at p = 3 takes 11 s.
- **General plane curves** (v0.7066). Every other curve (neither of degree
  2 in y nor a binomial with a model of exponents prime to m) goes to Tuitman's
  algorithm (Tuitman 2016, 2017; `src/alg_curves/ac_tuitman.c`). The kernel
  `"Tuitman"` forces it for any curve, the cross-check against Kedlaya's.
  - The map x is moved so that its fibre over infinity is unramified:
    `X = a + 1/x` at a point a of GF(p) where f(a, y) is squarefree of degree
    n = deg_y f, and the curve is made monic by the least scaling `Y = u(x) y`.
  - The integral basis (van Hoeij) is normalised at infinity. With r the
    squarefree part of the discriminant, H^1 of the curve minus the fibres over
    the roots of r and over infinity is the space of forms `w . b dx/r` with
    `deg w <= deg r - 2` (and one more slot), and the classes with zero residues
    over the roots of r are cut out by the projector of the residue matrices
    onto their eigenvalue 0.
  - Frobenius: `x -> x^p`, `y` by Newton's iteration on the overconvergent ring
    over `Z_p[x, 1/r]`; the poles are reduced at the roots of r and at infinity.
    The characteristic polynomial is divided by the factor of the n points at
    infinity, `Prod (T^d - p^d)/(T - p)` over the factors of f(a, y) mod p.
  - Hypotheses, each checked (no answer, an `lpoly` message, when one fails):
    p > n; an unramified fibre over a point of GF(p); good reduction of the
    integral basis; the removed points stay distinct mod p (r squarefree mod p,
    the hypothesis most often violated: branch points colliding mod p); the
    eigenvalue differences over each factor of r are p-units (always for
    p > n^2).
  - Checks: as above, plus N_2 against a direct count when p^2 <= 4·10^4, and
    internal ones (the structure of the connection at infinity, the dimension
    of H^1, Newton's residual, that Frobenius preserves the residue-free forms).
  - Validated against `PlaceCounts` (genus 1 to 6, n = 3 and 4, plane quartics)
    and against Kedlaya on hyperelliptic curves in models of degree 5 to 7 in y
    (`tests/test_alg_curves_tuitman.c`).
  - Genus 13 (`y^3 + x y + x^14 + x + 1`) takes 10 s at p = 11; genus 3 to 6
    take 0.2 to 6 s at p = 5 to 13.
- `c["TuitmanLPolynomialData", data, p, N]` (v0.7298, internal) runs Tuitman's algorithm on a
  *supplied* record. It serves curves over a number field K at a degree-1 prime 𝔭 above p
  (`src/internal/trager/TuitmanK.m`).
  - `data` is the record over K with every element mapped to Z/p^N by θ ↦ its Hensel root: the
    model, the basis, r, the connection, 1/Q_Y, the eigenvalues over the factors of r, the
    exponents and quotients r^k/den, and kinf.
  - c is an integer lift of the curve mod 𝔭; the kernel reads only its reduction.
  - Returns the L-polynomial `{a_0, ..., a_2g}`, or `{"Precision", W}` when the images are needed
    modulo p^W with W > N.
  - Unevaluated when a hypothesis or check fails at p; `c["TuitmanLastFail"]` names the step.
  - Theorem T′ of `docs/notes/TRAGER_PLAN.md` gives its bad set (`tuitmanKBadNorms`).
- `c["TuitmanBadPrimes"]` (v0.7068) is `{a, {q_1, ..., q_k}}`
  for the first shift a (0, -1, 1, ...) whose exact record is usable. At every odd
  prime p > n that divides no q_i, Tuitman's algorithm meets all its hypotheses on
  that record (`docs/notes/TRAGER_PLAN.md`, "The good-prime bound", Theorem T).
  - The q_i are:
    - lc and disc of f(a, y) and of r;
    - the denominators of the exact data and of the leading matrix at infinity, and
      that matrix's determinant;
    - the leading coefficients of the row denominators;
    - `lc(disc_Y Q)`;
    - the eigenvalue differences.
  - The record is pinned: `c["LPolynomial", Modulus -> p]` tries it first.
  - Trager's general torsion reads the list to tell a bad prime, which it skips, from
    a kernel failure at a good one, which it reports as an internal error.
  - Unevaluated when no usable record is found.

```mathematica
In[5]:= AlgebraicCurve[y^2 - x^3 - x - 1, {x, y}]["LPolynomial", Modulus -> 5]
Out[5]= {1, 3, 5}

In[6]:= AlgebraicCurve[y^3 + x y + x^4 + 1, {x, y}]["LPolynomial", Modulus -> 7]
Out[6]= {1, 2, 4, 28, 28, 98, 343}
```

## HolomorphicDifferentials
- `HolomorphicDifferentials[c]`: g functions P_k/f_y. Each one, multiplied by
  dx, is a holomorphic differential, and together they form a basis.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[differentials]`.
- Brill–Noether: P runs over the adjoints of degree ≤ d − 3. At every branch
  of every singular point, affine or at infinity, P must satisfy the conductor
  condition v_T(P) ≥ v_T(f_v) − (e − 1). These are exact rational linear
  equations.
- The dimension is checked against the genus.
- `c["AdjointPolynomials", m]` gives a basis of the adjoints of degree ≤ m.

```mathematica
In[1]:= HolomorphicDifferentials[x^3 y + y^3 + x, {x, y}]
Out[1]= {1/(x^3 + 3 y^2), x/(x^3 + 3 y^2), y/(x^3 + 3 y^2)}
```

## AlgebraicCurveIntersections
- `AlgebraicCurveIntersections[c1, c2]`: the intersection points in P², each as
  `<|"Point" -> {x, y, z}, "Multiplicity" -> m|>`.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[intersectcurves]`.
- c2 may be a curve in the same variables or any nonconstant rational
  polynomial.
- I_P = Σ over the branches of c1 at P of the order of c2 along the branch.
- Certified by Bézout: Σ I_P = deg c1 · deg c2. A common component gives
  `::comp`.

## CurveDivisor
- `CurveDivisor[c, <|P -> m, ...|>]`: a divisor supported on rational points
  of the curve, given as `{x0, y0}` or as projective `{x0, y0, z0}`.

**Features**:
- `Protected`.
- Each point must be smooth, or singular with a single branch (one place).
- The canonical form normalises the keys and drops zero multiplicities.
- `D1 + D2`, `D1 - D2` and `n D` work through UpValues.
- Properties: `"Degree"`, `"EffectiveQ"`, `"Support"`, `"Curve"`,
  `"RiemannRochBasis"`, `"Dimension"`.

## RiemannRochBasis
- `RiemannRochBasis[c, D]`: a basis of L(D) = {h : div(h) + D ≥ 0}.

**Features**:
- `Protected`.
- Algorithm: the Brill–Noether residue theorem.
  - B is an adjoint of degree m ≥ d − 3 that vanishes on D⁺.
  - Then L(D) = {A/B : A adjoint of degree m, v_P(A) ≥ v_P(B) − D(P) at
    every place}, modulo multiples of f. The adjoint series is complete, by
    Noether's theorem.
- Checked against Riemann–Roch, ℓ(D) = deg D − g + 1, whenever
  deg D > 2g − 2.

```mathematica
In[1]:= Table[RiemannRochBasis[y^2 - x^3 - x, {x, y}, <|{0, 1, 0} -> k|>], {k, 0, 4}]
Out[1]= {{1}, {1}, {1, x}, {1, x, y}, {1, x, y, x^2}}

In[2]:= RiemannRochBasis[y^2 - x^5 - 1, {x, y}, <|{0, 1, 0} -> 5|>]
Out[2]= {1, x, y, x^2}
```

## AlgebraicCurveParametrization
- `AlgebraicCurveParametrization[c, t]`: `{x -> X(t), y -> Y(t)}`, a birational
  parametrization of a genus-0 curve, over Q.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[parametrization]`.
- Option `"Point" -> P` chooses the rational place. Otherwise the points at
  infinity and then affine points of small height are searched.
- L(P) = ⟨1, h⟩, and h is inverted through the factors of
  Res(num(h) − t·den(h), f) that are linear in x and in y.
- The result is verified by substitution.
- Not yet supported (`::norat`): genus-0 curves with no rational place of
  small height. That case needs the anticanonical divisor.

```mathematica
In[1]:= AlgebraicCurveParametrization[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}, t]
Out[1]= {x -> (1 - t^4)/(1 + 6 t^2 + t^4), y -> (-2 t + 2 t^3)/(1 + 6 t^2 + t^4)}
```

## AlgebraicCurveImplicitization
- `AlgebraicCurveImplicitization[{X(t), Y(t)}, t, {x, y}]`: the
  `AlgebraicCurve` traced by a rational parametrization.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[implicitize]`.
- The curve is the irreducible factor of
  Res_t(den X·x − num X, den Y·y − num Y). A parametrization that is not
  proper (it traces the curve more than once) gives the same curve.

## WeierstrassForm / JInvariant
- `WeierstrassForm[c, {u, v}]`:
  `{v^2 == u^3 + A u + B, {u -> U(x,y), v -> V(x,y)}, {x -> X(u,v), y -> Y(u,v)}}`.
- `JInvariant[c]`: the j-invariant of a genus-1 curve.

**Features**:
- `Protected`. Correspond to Maple's `algcurves[Weierstrassform]` and
  `algcurves[j_invariant]`.
- The Weierstrass form is built as follows:
  - u ∈ L(2P) and v ∈ L(3P);
  - the single linear relation among 1, u, v, u², uv, u³, v² in L(6P) is
    read off exact Laurent coefficients at P;
  - the long form is then made monic and short;
  - the inverse map comes from a Laurent linear system.
- Both maps are verified on the curve.
- `JInvariant` needs no rational point in three cases:
  - y² = quartic: the classical I and J invariants;
  - any curve of degree 2 in y (or in x), a y² + b y + c: the squarefree part of
    b² − 4ac is a cubic or quartic with the same j;
  - a plane cubic: the Aronhold invariants s, t from the Hessian pencil (with
    H = Hess(F), Hess(λF + μH) has λ²μ-coefficient s F and λμ²-coefficient
    t F − s H), and j = 1728·4a³/(4a³ + 27b²) with a = −s/576, b = t/41472.

  Otherwise it goes through `WeierstrassForm`, which needs a rational place.

```mathematica
In[1]:= JInvariant[y^2 + y - x^3 + x, {x, y}]
Out[1]= 110592/37

In[2]:= JInvariant[3 x^3 + 4 y^3 + 5, {x, y}]      (* Selmer: no rational point *)
Out[2]= 0

In[3]:= JInvariant[x^2 y^2 - x^2 - y^2 - 3, {x, y}]
Out[3]= 2048/3
```

## HyperellipticCurveQ / HyperellipticForm
- `HyperellipticCurveQ[c]`: `True` for a hyperelliptic curve (genus ≥ 2).
- `HyperellipticForm[c, {u, v}]`: `{v^2 == P(u), {u -> U, v -> V}}`, with P
  squarefree of degree 2g + 1 or 2g + 2.

**Features**:
- `Protected`. Correspond to Maple's `algcurves[is_hyperelliptic]`.
- The test is Noether's theorem: the products of the holomorphic
  differentials span 2g − 1 dimensions on a hyperelliptic curve and 3g − 3
  otherwise. Genus 2 is always hyperelliptic.
- u is a ratio of two differentials, a function of degree 2. A coordinate of
  degree 2 over Q(u) then gives v from its discriminant, with the square
  parts (the constant included) removed.

```mathematica
In[1]:= HyperellipticForm[3 y^2 - 12 x^6 - 1, {x, y}, {u, v}]
Out[1]= {v^2 == 3 + 36 u^6, {u -> x, v -> 3 y}}
```

## MonodromyGroup / HomologyBasis / PeriodMatrix
- `MonodromyGroup[c]`: `<|"BasePoint" -> x0, "Sheets" -> {y...}, "Monodromy" -> {b -> Cycles[...], ...}|>`.
- `HomologyBasis[c]`: `<|"Cycles" -> {...}, "a" -> {...}, "b" -> {...}|>`, a
  canonical basis as integer combinations of the cycles of the lifted path
  graph.
- `PeriodMatrix[c]`: the g × 2g matrix (A | B). `c["RiemannMatrix"]` gives
  Ω = A⁻¹B.

**Features**:
- `Protected`. Correspond to Maple's `algcurves[monodromy]`,
  `algcurves[homology]` and `algcurves[periodmatrix]`.
- Paths (as in Bruin–Sijsling–Zotine and Sage's `RiemannSurface`): the
  Voronoi diagram of the branch points, with guard points on a large circle.
  - The sheets are continued along each Voronoi edge with step control: a
    root may move at most a quarter of its separation from the other roots.
  - Lifting the graph to the sheets gives a graph whose cycles generate H₁.
- Intersection numbers come from the planar rotation system. Integer
  symplectic Gram–Schmidt then gives a/b cycles.
- Periods are adaptive Gauss–Legendre quadratures in ball arithmetic at
  `WorkingPrecision` (MachinePrecision by default); results carry exactly the
  requested `Precision`. Each Voronoi edge is cut into pieces no longer than
  their distance to the nearest branch point, so the quadrature converges
  geometrically at any precision. Components below 2^−(¾ of the working bits)
  of the largest entry are returned as 0 (rounding noise of an exact 0).
- `MonodromyGroup` builds only the lifted path graph (no periods); its numbers
  are machine-precision labels, and `WorkingPrecision` does not change them.
- Limitation: branch points closer than about 10⁻¹⁰ relative to their size
  (a near-node such as (x − 1)(x − 1 − 10⁻¹²)(x + 1)) defeat the
  double-precision continuation and give `::path`.
- Ω is checked to be symmetric with Im Ω > 0 (`::riem` otherwise).
- Verified for genus 1 against `JInvariant` through the theta-constant formula
  for j(τ). Verified for genus 2 and the Klein quartic against closed forms.

```mathematica
In[1]:= AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]["RiemannMatrix"]
Out[1]= {{0.818915*I}}

In[2]:= AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["RiemannMatrix"]
Out[2]= {{0.125 + 0.992157*I, 0.25 - 0.661438*I, -0.625 + 0.330719*I}, ...}
```

## AbelMap
- `AbelMap[c, P0, P]`: the integrals from P0 to P of the normalised
  differentials (unit a-periods), reduced modulo Zᵍ + ΩZᵍ.

**Features**:
- `Protected`. Corresponds to Maple's `algcurves[AbelMap]`.
- P0 and P are points {x, y} of the curve. The sheet is fixed by y.
- The path goes from P0 into the Voronoi path graph, along the lifted graph,
  and out to P.

## SiegelTheta / SiegelReduce
- **Requires FLINT 3.1 or later** (`acb_theta`, `acb_siegel_reduce`). Built against FLINT 3.0 (Ubuntu 24.04 LTS), both heads emit `::noflint` and stay unevaluated.
- `SiegelTheta[W, s]`, `SiegelTheta[{a, b}, W, s]`: Riemann theta functions,
  optionally with characteristics, through FLINT's `acb_theta`.
- `SiegelReduce[W]`: `{W', M}` with M ∈ Sp(2g, Z), through
  `acb_siegel_reduce`.

**Features**:
- `Protected`. `SiegelReduce` corresponds to Maple's `algcurves[Siegel]`.
- The functions evaluate on inexact input, at its precision.
- θ[½,½] = −θ₁ in the `EllipticTheta` normalisation.
- An inexact W whose transposed entries differ only by rounding (within 2⁸
  ulps of its largest entry, at its precision) is symmetrized; a genuinely
  asymmetric W gives `::notsg`. `c["RiemannMatrix"]` is returned exactly
  symmetric, so it can be passed straight to either function.
- Malformed shapes give `::dims`; a theta series that cannot be evaluated at
  the input's precision gives `::prec`. `SiegelReduce` checks that its image is
  in Siegel space and reduced, and gives `::prec` when the input's imaginary
  part is too small for its precision (`{{0.3 + 10^-40 I}}` at machine
  precision).
