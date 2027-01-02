# IntegralBasis

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntegralBasis[c]`**

gives an integral basis of the function field of the plane curve c: a list of n functions b\_0 = 1, b\_1, ..., b\_(n-1) (n the degree of f in y) forming a basis, as a free module over Q\[x\], of the integral closure of Q\[x\] in Q(x)\[y\]/(f) -- the functions with no poles over the finite x-line. The curve c is an AlgebraicCurve\[f, {x, y}\] or AlgebraicCurve\[F, {x, y, z}\] object, or the two arguments f, {x, y}; f is a polynomial with rational coefficients, irreducible over the rationals. The basis is triangular, b\_d = (a^d y^d + lower powers of y) / D\_d(x) with D\_0 | D\_1 | ... and a = lc\_y(f) (y itself is integral only when f is monic in y; the computation runs in the monic model w = a y). Algorithm (van Hoeij 1994): b\_d starts as w b\_(d-1) and, for each prime p of Q\[x\] whose square divides the discriminant, is replaced by (b\_d + sum c\_i b\_i)/p, deg c\_i \< deg p, while some choice keeps it integral at every Puiseux branch over the roots of p -- an exact linear condition on the rational coefficients, written at one branch per Galois class (Duval's rational Newton-Puiseux over exact number fields). The result is certified by the Dedekind relation deg disc\_w = 2 sum deg D\_i + (ramification over the finite x-line), the ramification computed independently (::intern on a mismatch). Corresponds to Maple's algcurves\[integral\_basis\]. The same as c\["IntegralBasis"\]. IntegralBasis\[c, Modulus -\> p\] gives the integral basis of the curve reduced mod the prime p \> deg\_y f (GF(p)\[x\] in place of Q\[x\]; coefficients 0..p-1): the same algorithm over GF(p^k) residue fields, certified by the tame Dedekind relation; ::modp when p is not prime, p \<= deg\_y f, the leading coefficient in y vanishes mod p, or f is not squarefree mod p. IntegralBasis\[f, {x, y}, Extension -\> a\] gives the integral basis over the number field Q(a) (every algebraic number in f must lie in Q(a); ::extn otherwise), by the same algorithm over Q(a).

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= IntegralBasis[y^3 - x^7, {x, y}]
Out[1]= {1, y/x^2, y^2/x^4}
```

### Scope (1)

```mathematica
In[2]:= AlgebraicCurve[y^3 - x^7, {x, y}]["IntegralBasisData"]
Out[2]= {{1, 1}, {y, x^2}, {y^2, x^4}}
```

### Options (5)

```mathematica
In[3]:= IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}, Modulus -> 11]
Out[3]= {1, y/x, y^2/x^3, (10 x^3 y + y^3)/x^5}

In[4]:= IntegralBasis[y^2 - (x - Sqrt[2])^2 (x + 5), {x, y}, Extension -> Sqrt[2]]
Out[4]= {1, y/(-Sqrt[2] + x)}

In[5]:= AlgebraicCurve[y^2 - x^3 - x - 1, {x, y}]["PlaceCounts", 2, Modulus -> 5]
Out[5]= {9, 27}

In[6]:= AlgebraicCurve[y^2 - x^3 - x - 1, {x, y}]["LPolynomial", Modulus -> 5]
Out[6]= {1, 3, 5}

In[7]:= AlgebraicCurve[y^3 + x y + x^4 + 1, {x, y}]["LPolynomial", Modulus -> 7]
Out[7]= {1, 2, 4, 28, 28, 98, 343}
```

### Applications (9)

The cusp: y/x = x^(1/2) is integral over Q[x]

```mathematica
In[8]:= IntegralBasis[y^2 - x^3, {x, y}]
Out[8]= {1, y/x}
```

A deeper singularity needs denominators up to x^5

```mathematica
In[9]:= IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}]
Out[9]= {1, y/x, y^2/x^3, (-x^3 y + y^3)/x^5}
```

The prime of Q[x] is x^2 - 2, treated as one Galois class

```mathematica
In[10]:= IntegralBasis[y^2 - (x^2 - 2)^3 (x - 1), {x, y}]
Out[10]= {1, y/(-2 + x^2)}
```

Two primes, x and x - 1, at once

```mathematica
In[11]:= IntegralBasis[y^4 - x^3 (x - 1)^2, {x, y}]
Out[11]= {1, y, y^2/(-x + x^2), y^3/(-x^2 + x^3)}
```

Not monic in y: y = x^(-1/2) has a pole at x = 0, but w = x y is integral

```mathematica
In[12]:= IntegralBasis[x y^2 - 1, {x, y}]
Out[12]= {1, x y}
```

The basis is reported in w = lc_y(f) y, here w = 3 x y

```mathematica
In[13]:= IntegralBasis[3 x y^2 - x^3 - 1, {x, y}]
Out[13]= {1, 3 x y}
```

{1, y} although the curve is singular at infinity: the basis sees only the finite x-line

```mathematica
In[14]:= IntegralBasis[y^2 - x^5 - 1, {x, y}]
Out[14]= {1, y}
```

On the branch y = x^(7/3) the basis is 1, x^(1/3), x^(2/3)

```mathematica
In[15]:= b = IntegralBasis[y^3 - x^7, {x, y}]; PowerExpand[b /. y -> x^(7/3)]
Out[15]= {1, x^(1/3), x^(2/3)}
```

The Dedekind relation: deg disc = 2 Sum deg D_i + finite ramification

```mathematica
In[16]:= {Exponent[Discriminant[y^3 - x^7, y], x], 2 (2 + 4) + 2}
Out[16]= {14, 14}
```

## Options & behaviour

- `c["IntegralBasisData"]` (v0.7035) is the same basis as exact pairs `{N_d(x, y), D_d(x)}`,
  where `b_d = N_d / D_d` and `N_d` is expanded in `y`. Consumers that need the numerators
  and denominators separately use it; it is cached with the curve. Trager's algorithm on
  general curves reads it.
  - A `TimeConstrained` deadline is polled between the integrality steps, and the
    computation returns cleanly when the deadline passes.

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

- `IntegralBasis[f, {x, y}, Extension -> a]` (v0.7038) is the integral basis over the number
  field Q(a): the integral closure of Q(a)[x] in Q(a)(x)[y]/(f). Every algebraic number in f
  must lie in Q(a); it is written in a by `ToNumberField`, and `::extn` is issued otherwise.
  The result is written back in a. The internal form
  `AlgebraicCurves`IntegralBasisData[F, {x, y}, {t, mu}]` takes F with coefficients
  polynomial in t modulo `mu(t)`. Trager's general-curve engine uses this form over its
  number fields.
  - The algorithm is van Hoeij's over K:
    - the discriminant is factored over K by Trager's norm method
    - each prime's residue field K[x]/(P) is built directly from the norm data
    - the unknowns are written in K-coordinates θ^k x^t, so the conditions are rational.
  - The certificate is the Dedekind relation over K, with the census Σ [E:K] e = n deg_K P.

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
    - For m = 2 any degree of F is taken. An even degree has two points at infinity
      their class has eigenvalue `(lc/p) p`.
    - For m >= 3, gcd(m, deg F) = 1 is required. A degree divisible by m is first
      lowered by `x = x0 + 1/u` at a root of F mod p.
  - Frobenius acts on the basis `x^i y^-j dx`.
    - Arithmetic is exact mod p^W. Divisions by multiples of p are tracked in a scale.
    - The characteristic polynomial is computed exactly.
    - The truncation and lattice losses are logarithmic and covered by margins.
  - Checks; any failure gives no answer, with an `lpoly` message:
    - every coefficient is p-integral
    - the functional equation holds
    - the Weil bounds hold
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
    - lc and disc of f(a, y) and of r
    - the denominators of the exact data and of the leading matrix at infinity, and
      that matrix's determinant
    - the leading coefficients of the row denominators
    - `lc(disc_Y Q)`
    - the eigenvalue differences.
  - The record is pinned: `c["LPolynomial", Modulus -> p]` tries it first.
  - Trager's general torsion reads the list to tell a bad prime, which it skips, from
    a kernel failure at a good one, which it reports as an internal error.
  - Unevaluated when no usable record is found.

## Implementation notes

**Algorithm.** van Hoeij's method in the monic model. `monic_model` forms g(x, w) = a^(n−1) f(x, w/a), with a = lc_y(f), which is monic in w with integer coefficients. `prop_integral_basis` computes disc_w(g) (`ac_bpoly_disc_y`) and factors it over Q. Only the primes p with p² | disc can appear in a denominator. The basis is built triangular, one element at a time:

1. b_d starts as w·b_{d−1}, with numerator w·N_{d−1} and denominator D_{d−1}.
2. For each prime p with exponent ≥ 2 in the discriminant, `try_divide` asks whether some (b_d + Σ_{i<d} c_i(x) b_i)/p with deg c_i < deg p is still integral at every place over the roots of p. It repeats while the answer is yes, at most v_p(disc)/2 times.
3. Integrality is an exact linear condition. `ac_fibre_branches` enumerates the Duval branches x = α + γT^e, w = w(T) of g over the roots of p, one per Galois class. At each branch `step_branch` expands, as power series in T, the numerator N_d and the products x^t (D_d/D_i) N_i (the columns of the unknown rational coefficients of the c_i). It requires the combination to vanish to order e·k, where k = v_p(D_d) + 1. `acq_add_field_equation` writes each number-field equation as [F : Q] rational ones, so one branch per class suffices because the unknowns are rational. `acq_nullspace` solves the system. A null vector with a nonzero constant column gives the improved element, and its denominator becomes D_d·p.
4. Certificate (the Dedekind relation): deg disc_w(g) = 2 Σ deg D_i + Σ_{finite places}(e − 1). The right-hand ramification comes independently from `ac_finite_ramification`, the genus walk restricted to the finite x-line. A mismatch gives `::intern`.
5. The basis is reported in y by substituting w → a·y and dividing by D_d. The result is cached in `AC_SLOT_INTEGRAL_BASIS`.

**Data structures.** The basis is an `IBasis`: n numerators as `fmpq_mpoly` in (x, w) and n denominators as `fmpz_poly` in x, with D_0 | D_1 | …. Branch data arrive as `AcBranchData` over an `AcNF` number field. Series are `gr_poly` truncated at T^(e·k), and the linear conditions accumulate in an `AcQRows` (a dense row-major `fmpq` matrix with one column per unknown coefficient plus a constant column).

**Complexity / limits.** The cost is concentrated at the primes with p² | disc. Each division step costs one branch enumeration over p's residue fields and one rational nullspace of size (d·deg p + 1). A squarefree discriminant gives the power basis immediately. The basis is the maximal order over Q[x] only (integral over the finite x-line). Behaviour at x = ∞ is not normalised. Only a basis up to triangular unimodular change is determined, so other systems may print different but module-equal bases. The method uses no Hensel lifting or localisation in the style of Böhm–Decker–Laplagne–Pfister, and the Puiseux expansions are exact, not modular.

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

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [TimeConstrained](../../time-and-date/TimeConstrained/), [ToNumberField](../../algebra/ToNumberField/)

- M. van Hoeij, An algorithm for computing an integral basis in an algebraic function field, J. Symbolic Comput. 18(4) (1994) 353-363.
- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- J. Böhm, W. Decker, S. Laplagne, G. Pfister, Computing integral bases via localization and Hensel lifting, arXiv:1505.05054.
- Source: [`src/alg_curves/ac_intbasis.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_intbasis.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_alg_curves_nf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_nf.c)
- Tests: [`tests/test_alg_curves_object.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_object.c)

## Notes & additional examples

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
