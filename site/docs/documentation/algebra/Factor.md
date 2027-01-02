# Factor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Factor[poly]`**

factors a polynomial over the rationals into irreducible factors: the numerical content in front, then each factor primitive over the integers with a positive leading coefficient (lexicographic, the variables in canonical order), repeated factors as powers.

**`Factor[poly, opts]`**

Extension -\> None | Automatic | alpha | {a1, ...} factor over Q(alpha) (alpha algebraic, e.g. Sqrt\[2\], 2^(1/3), I); Automatic uses the algebraic numbers in poly.  The generators rank above the variables in the leading term, so the term in alpha leads and is positive: x^2 - 2 over Q(Sqrt\[2\]) is -((Sqrt\[2\] - x) (Sqrt\[2\] + x)).  I is a coefficient, not a generator: x^2 + 1 over Q(I) is (-I + x) (I + x) GaussianIntegers -\> True   factor over the Gaussian rationals Q(I) Modulus -\> 0 | p           factor over GF(p) for a prime p of any size (monic factors, coefficients in \[0, p)) Trig -\> False | True       accepted; no trigonometric rewriting

<details>
<summary>Notes</summary>

A rational function factors its numerator and denominator; Factor threads over lists, equations, inequalities and logical combinations.  Products and powers factor base by base without expansion.  Non-polynomial subexpressions (Sin\[x\], E^x, x^(1/3), f\[x\]) act as independent variables.  Inexact coefficients are made exact, factored, and numericalised. Messages: nonopt, optx, modp, bmod, mext, facim, nmod, lrgexp (a variable exponent of 2^20 or more). Method: FLINT (fmpz\_poly / fmpq\_mpoly / fmpz\_mod\_mpoly factorisation, cyclotomic splitting of x^n +- 1) and Trager's norm method for algebraic extensions; Berlekamp-Zassenhaus and Hensel lifting without FLINT.

</details>

## Examples (21)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Factor[1 + 2x + x^2]
Out[1]= (1 + x)^2

In[2]:= Factor[x^10 - 1]
Out[2]= (-1 + x) (1 + x) (1 - x + x^2 - x^3 + x^4) (1 + x + x^2 + x^3 + x^4)

In[3]:= Factor[x^10 - y^10]
Out[3]= (x - y) (x + y) (x^4 - x^3 y + x^2 y^2 - x y^3 + y^4) (x^4 + x^3 y + x^2 y^2 + x y^3 + y^4)

In[4]:= Factor[2x^3 y - 2a^2 x y - 3a^2 x^2 + 3a^4]
Out[4]= (a - x) (a + x) (3 a^2 - 2 x y)

In[5]:= Factor[(x^3 + 2x^2)/(x^2 - 4y^2) - (x + 2)/(x^2 - 4y^2)]
Out[5]= ((-1 + x) (1 + x) (2 + x))/((x - 2 y) (x + 2 y))

In[6]:= Factor[Integrate[f[x], x] x^2 - Integrate[f[x], x]]
Out[6]= (-1 + x) (1 + x) Integrate[f[x], x]
```

### Options (2)

```mathematica
In[7]:= Factor[x^4 + 1, Modulus -> 3] In[6a]:= Factor[x^4 - y^4, Modulus -> 3] Out[6a]= (x + y) (x + 2 y) (x^2 + y^2)
Out[7]= $Failed

In[8]:= Factor[x^4 + 1, Extension -> Sqrt[2]]
Out[8]= -(-1 + Sqrt[2] x - x^2) (1 + Sqrt[2] x + x^2)
```

### Worked examples (3)

```mathematica
In[9]:= Factor[E^x (x^2 - 1)]
Out[9]= E^x (-1 + x) (1 + x)

In[10]:= Factor[Log[x] (x^2 - 1)]
Out[10]= (-1 + x) (1 + x) Log[x]

In[11]:= Factor[x^2 a[x]^2 - b[x]^2]
Out[11]= (x a[x] - b[x]) (x a[x] + b[x])
```

### Applications (10)

Factorisation over the integers with a non-monic leading coefficient

```mathematica
In[12]:= Factor[6 x^2 + 7 x + 2]
Out[12]= (1 + 2 x) (2 + 3 x)
```

Cyclotomic factors of x^10 - 1

```mathematica
In[13]:= Factor[x^10 - 1]
Out[13]= (-1 + x) (1 + x) (1 - x + x^2 - x^3 + x^4) (1 + x + x^2 + x^3 + x^4)
```

The multivariate FLINT path: one factor for each divisor of 99

```mathematica
In[14]:= Length[Factor[x^99 - y^99]]
Out[14]= 6
```

A rational function: combined first, then numerator and denominator factored

```mathematica
In[15]:= Factor[(x^3 + 2 x^2)/(x^2 - 4 y^2) - (x + 2)/(x^2 - 4 y^2)]
Out[15]= ((-1 + x) (1 + x) (2 + x))/((x - 2 y) (x + 2 y))
```

An irreducible quartic splits over Q(Sqrt[2])

```mathematica
In[16]:= Factor[x^4 + 1, Extension -> Sqrt[2]]
Out[16]= -(-1 + Sqrt[2] x - x^2) (1 + Sqrt[2] x + x^2)
```

A tower of extensions, reduced to one primitive element

```mathematica
In[17]:= Factor[x^4 - 5 x^2 + 6, Extension -> {Sqrt[2], Sqrt[3]}]
Out[17]= (Sqrt[2] - x) (Sqrt[3] - x) (Sqrt[2] + x) (Sqrt[3] + x)
```

The extension is detected from the coefficients

```mathematica
In[18]:= Factor[x^2 - 2 Sqrt[2] x + 2, Extension -> Automatic]
Out[18]= (Sqrt[2] - x)^2
```

Factorisation in F_3[x]

```mathematica
In[19]:= Factor[x^4 + 1, Modulus -> 3]
Out[19]= (2 + x + x^2) (2 + 2 x + x^2)
```

A polynomial in the kernel E^x

```mathematica
In[20]:= Factor[E^(2 x) - 1]
Out[20]= (-1 + E^x) (1 + E^x)
```

An unevaluated integral is carried as an opaque factor

```mathematica
In[21]:= Factor[Integrate[f[x], x] x^2 - Integrate[f[x], x]]
Out[21]= (-1 + x) (1 + x) Integrate[f[x], x]
```

## Options & behaviour

**v0.6035.** The transcendental constants Pi, E, EulerGamma and Catalan, and their fractional powers (`Sqrt[Pi]`), are indeterminates to the multivariate factoriser, so a rational expression carrying them reaches FLINT. A 13-generator Struve residual went from 61 s to 2.5 ms. `Factor[x^2 - Pi^2]` is `(-Pi + x) (Pi + x)`.

## Implementation notes

**Algorithm.** `builtin_factor` lives in `src/poly/facpoly.c`, which is assembled from a set of `.inc` fragments (squarefree, Berlekamp–Zassenhaus univariate, bivariate/trivariate Hensel, the heuristic dispatcher, the memo cache, and the builtin entry point). The entry point (`facpoly_factor_builtin.inc`) is a cascade:

0. **Modulus and FLINT fast paths.** `Modulus -> p` factors in `F_p[x]` through `flint_nmod_poly_factor_list`. The classical path declines on a composite or non-word modulus or on several variables, rather than ignoring the option. A free-symbol radicand `Sqrt[k]` is factored over `Q(t…)(Sqrt[k])` by `flint_parametric_sqrt_factor`. Once the memo and inexact checks pass, a univariate polynomial over Z goes to `flint_univariate_factor_auto` (`fmpz_poly_factor`, bignum-safe), and a multivariate polynomial over Q given as one plain argument goes to `flint_polynomial_factor` (`fmpq_mpoly_factor`; `x^99 - y^99` takes milliseconds). Both emit primitive, positive-leading factors and decline on any non-polynomial head, which then takes the classical cascade below.
1. **Options / algebraic extensions.** A trailing `Extension -> α` (or `-> Automatic`, autodetected via `extension_autodetect`, or a `List` tower) routes to the algebraic-number factorer in `qafactor.c` (Trager's algorithm over `Q(α)`). The Simplify-scoped result memo (`factor_memo_*`) is bypassed in this branch.
2. **Memo + inexact handling.** A per-`Simplify` result cache is consulted; inexact coefficients are sent through `internal_rationalize_then_numericalize`.
3. **Threading.** `Factor` is `LISTABLE`; comparison/logic heads (`Less`, `Equal`, `Inequality`, `And`, …) are hand-threaded elementwise.
4. **Radical generators.** If the input contains a fractional-power sub-expression `u^{p/q}`, it substitutes `u → g^m` (m = lcm of the q's), factors as a polynomial in `g`, and back-substitutes. Since v0.434 this substitution (`poly_subst_radical_to_gen`) treats binding operators (`poly_is_binding_operator`: unevaluated `Integrate`, `D`, `Sum`, `Hold*`, …) as opaque atoms, so a factor such as `Integrate[f[x], x]` is carried through untouched.
5. **Rational normalisation.** `Together` → split into `Numerator`/`Denominator`; each is factored independently (in a direct call) or with a shared variable scope (inside Simplify).

The numerator/denominator are factored by variable count: **univariate** → `bz_factor_to_expr` (the Berlekamp–Zassenhaus pipeline, `facpoly_bz_uni.inc`); **bivariate** → a direct bivariate Hensel lift fast path (`factor_bivariate_via_hensel`), falling back to `FactorSquareFree` + `heuristic_factor`; **≥ 3 variables** → `FactorSquareFree` followed by `heuristic_factor`'s recursive per-piece dispatch.

The univariate **Berlekamp–Zassenhaus** core (`factor_zassenhaus`): take the primitive part, pick a prime `p` (starting at 13) under which the polynomial stays square-free, factor mod `p` by **distinct-degree** (`cz_ddf`) then **equal-degree** (`cz_edf`) Cantor–Zassenhaus splitting, **Hensel-lift** the modular factors to `p^k` (`multifactor_hensel_lift`/`hensel_lift`) with `p^k` chosen large, then **recombine** by brute-force subset enumeration over the lifted factors — each candidate true factor is reconstructed with leading-coefficient and content correction and accepted when `upoly_div_exact_z` divides the remaining polynomial exactly.

**Data structures.** The univariate path uses a packed `UPoly { int deg; int64_t* c; }` with `__int128_t`-guarded modular arithmetic (`upoly_mul_mod`, `upoly_div_rem_mod`, `upoly_gcd_mod`, `mod_inverse_int`) and `UPolyList` collections. Multivariate paths use `Expr*` polynomials plus the `MPoly`/`BPoly` representations from `mpoly.c`/`bpoly.c` for Hensel lifting. The algebraic path uses `QATower` from `qafactor.c`.

**Complexity / limits.** With FLINT, plain integer and rational polynomials take the FLINT factorers, and the classical engine below handles the remaining cases. Modular coefficients are carried in `int64`/`int128`, so the chosen `p^k` is bounded below `10^15`. Since v0.434 the trial division `upoly_div_exact_z` checks every multiply and subtract for overflow (`ci_mul_i64`/`ci_sub_i64`) and skips a candidate divisor that would overflow. Skipping leaves a coarser but still exact factorisation; before the fix the corrupted remainder trapped with SIGFPE. the Zassenhaus recombination is exponential in the number of modular factors (the classical worst case). The integer-arithmetic UPoly path caps degree at 10000. Multivariate factoring is heuristic (`heuristic_factor`) rather than a complete algorithm.

- `Listable`, `Protected`.  `Options[Factor]` is `{Extension -> None, GaussianIntegers -> False, Modulus -> 0, Trig -> False}`; `SetOptions` applies.
- **Sign convention** (v0.6132, as the reference). Every polynomial factor has a positive leading coefficient, "leading" meaning lexicographic over the variables in the order they first appear in the input (the order the reference's `Variables` reports), and the sign goes into the numeric content: `Factor[(1 - 4 x) (1 + 3 y)]` is `-((-1 + 4 x) (1 + 3 y))`, `Factor[(3 - D) s]` is `-((-3 + D) s)`, `Factor[12 - 16 eps]` is `-4 (-3 + 4 eps)`, `Factor[-2 a c + 2 b]` is `2 (b - a c)`. A lone irreducible factor with unit content keeps the form it came in (`Factor[1 - x]` is `1 - x`, `Factor[-a - b]` is `-a - b`). Mathilda used to keep the constant term positive and to pass an already-factored product through unchanged; FeynCalc's traces (DiracTrace, PauliTrace, Tdec, FourSeries) depend on the reference's choice.
- **A product with Gaussian coefficients takes its sign from the expansion** (v0.6168). A product of a negative real number and a sum with non-real coefficients is factored as its expansion, as in the reference: `Factor[-2 (I x - y)]` is `2 (-I x + y)`, the same as `Factor[-2 I x + 2 y]`. It used to be factored factor by factor and kept `-2 (I x - y)`, so two equal Dirac traces (BMHV scheme) did not cancel. A power of such a sum still factors base by base. The reference's choice of Gaussian unit is not a monomial order (`Factor[I x - y]` is `I (x + I y)`, but `-I x + y` stays as it is); Mathilda keeps such a lone sum as written.
- **Option handling** (v0.6062). Options are parsed once: every trailing argument must be a rule (`Factor::nonopt`) naming one of the four options (`Factor::optx`, e.g. `Method`, which `Factor` does not have); the first occurrence of an option wins.  A call whose options are all at their defaults (`Extension -> None`, `Modulus -> 0`, ...) is the plain form and takes every fast path; before, *any* option pushed a multivariate input onto the classical path (`Factor[x^99 - y^99, Extension -> None]`: over 100 s, now 4 ms).
- **Arbitrary precision is kept; the factors are monic** (v0.6147, #124). When every inexact coefficient is arbitrary-precision, the round trip runs at the lowest of their precisions: each is made exact as the simplest rational within a quarter ulp at that precision (not through a double), and the result is numericalised back to it. `Factor[N[Pi, 50] x + 1]` is `3.14159...(50 digits) (0.31830... + x)` with 50-digit coefficients; it was `1.2778445685836367*^-8 (78256779. + 245850922. x)` at machine precision, digits wrong from the 17th. One machine number makes the whole round trip machine precision. Every polynomial factor of an approximate factorisation is written monic in its lexicographically leading monomial, the leading coefficients gathered in front, as in the reference: `Factor[2.5 x + 1]` is `2.5 (0.4 + x)` (it was `0.5 (2. + 5. x)`), `Factor[2.5 x + 3.5 y + 1]` is `2.5 (0.4 + x + 1.4 y)`. The reference also splits an approximate polynomial into its numerical real roots (`Factor[x^2 - 2.]` is `(-1.41421 + x) (1.41421 + x)`); Mathilda factors over Q only and leaves it whole.
- **Inexact input.** Machine and arbitrary-precision coefficients are rationalised, factored exactly and numericalised back. A number inside a kernel (`f[1.]`, `x[0.5]`) is part of an indeterminate, not a coefficient: it neither triggers that round trip nor is touched by it, so `Factor[f[1.] x + f[1.]]` is `f[1.] (1 + x)` with exact 1s (v0.6141, #121). `FactorSquareFree`, `Together`, `Cancel`, `Apart` and `PolynomialGCD` follow the same rule.
- **`Modulus -> p`** (v0.6062) factors over GF(p) through `fmpz_mod_mpoly_factor`, for a prime of any size and any number of variables: monic factors with coefficients in `[0, p)`, the leading coefficient in front.  `Factor[3 x^2 + 3, Modulus -> 5]` is `3 (2 + x) (3 + x)`, `Factor[x^4 - y^4, Modulus -> 3]` is `(x + y) (x + 2 y) (x^2 + y^2)`, `Factor[x^4 + 1, Modulus -> 18446744073709551629]` works past a machine word.  A rational coefficient `a/b` is `a b^-1 mod p`; a rational function factors its numerator and denominator; lists and relations thread; a product or power factors base by base, so `(1 + x)^32768 (1 + x + x^2)` is never expanded over Q.  `Modulus -> 0` or a symbolic value means Q and `-p` means `p`.  Messages: `Factor::modp` (not a prime, e.g. 9 or 1), `::bmod` (not an integer), `::mext` (with an extension), `::facim` (with `GaussianIntegers -> True` or a complex coefficient), `::nmod` (a coefficient denominator divisible by p), `Power::infy` (a denominator that vanishes mod p).  A non-polynomial input is returned unchanged.
- **Fast entry** (v0.6063). A `Times` or an integer power factors base by base and multiplies back — factoring is multiplicative and equal factors merge — so `Factor[(x + 1)^500 (x - 1)^500]` takes 0.06 ms (1.44 s before, through the expansion) and `Factor[(x^2 - 1)/(x + 1)]` cancels to `-1 + x`.  A polynomial over Q in plain symbols goes straight to FLINT ahead of the pre-stage cascade.
- **Cyclotomic splitting.** `c x^k (x^m ± 1)` factors into cyclotomic polynomials (`fmpz_poly_cyclotomic`) instead of a general factorisation: `x^2310 - 1` (33 factors) went from 2.9 s to milliseconds.
- **Exponent bound.** A variable exponent of `2^20` or more is refused with `Factor::lrgexp`; it was read through an `int`, so `Factor[x^(2^32 + 2) + x^2 - 1]` returned `(-1 + x) (1 + x)`.  A large power of a sum is fine: `Factor[(x^2 - 1)^(2^31)]` is `(-1 + x)^2147483648 (1 + x)^2147483648`.
- **Huge radical index.** A fractional power `B^(p/q)` is factored over the generator `g = B^(1/Q)` (`Q` the lcm of `B`'s indices), which turns `q` into polynomial degree. A power whose generator degree would reach the same `2^20` bound is an opaque atom instead, in Factor, Together, Cancel, Apart and Simplify's radical passes (`POLY_RADICAL_GEN_MAX_DEGREE`, `src/poly/poly.h`): `Factor[k^(1 + 10^-13)]` is `k^(1 + 1/10000000000000)` with no message (it was `Factor::lrgexp` and `$RecursionLimit`), and `Simplify[k^(1 + 10^-13)/(1 + k)^(1 + 10^-13)]` returns at once (it ran for minutes). Simplify's radical rationaliser reduces modulo `g^Q - B` by exponent arithmetic, linear in `Q` (index 3000: 15 s -> 3 s).
- **Kernels as generators** (v0.6065). A numeric base under a symbolic exponent (`E^x`, `2^x`, `Pi^x`, `(-1)^n`) and a positive fractional power (`x^(1/3)`, `(1 + x^2)^(1/4)`, `Sqrt[2]`) are generators of their own: `Factor[E^x y - E^x]` is `E^x (-1 + y)`, `Factor[(Sqrt[2] x^2 - Sqrt[2])/(x - 1)]` is `Sqrt[2] (1 + x)`.  Treating a radical as independent of the other variables can miss a factorisation, never invent one.
- **Rational functions** (v0.6061): each side of `Together`'s fraction goes to FLINT whatever its variable count.  A univariate side used to take the int64 Berlekamp-Zassenhaus path, which hung on `Factor[1/(x^43 - 1)]`, crashed on `Factor[1/(x^6001 + x + 1)]` and left wide-coefficient sides unfactored.
- **Inexact input** is made exact, factored, and numericalised.  A coefficient below `1e-4` was rationalised to `0` (`Factor[x - 0.000001]` gave `x`), and a real of `2^63` or more sent the round trip into infinite recursion (a crash); both fixed in v0.6061. Only the coefficients are numericalised (v0.6114): a kernel of the input comes back as it was written, so `Factor[0.4 a + c[1] + d]` is `0.4 (a + 2.5 d + 2.5 c[1])` (monic since v0.6147), not `... c[1.0]`, and `f[0.5]` is not returned as `f[1/2]`. The same holds for every head that uses the round trip (`Together`, `Cancel`, `Apart`, `Simplify`, `Series`, `Limit`, `PolynomialGCD`, `PolynomialLCM`, `FactorSquareFree`).
- **Gaussian-rational coefficients are fast** (v0.6051, issue #114). A
  multivariate polynomial with `I` in its coefficients is still factored over
  `Q(I)`, as in the reference (`Factor[Expand[(x + I)^2 (1 + y)]]` is
  `(I + x)^2 (1 + y)`), but FLINT's `fmpq_mpoly_factor` declines it, and the
  classical path was slow: a 28-term, 30-kernel irreducible input took 63 s
  and now takes 26 ms. Two changes did this. A polynomial of degree 1 in some
  variable with coprime coefficients is concluded irreducible (Gauss's lemma),
  provided every variable is a genuine indeterminate (not `Sqrt[3]`, a `Root`
  or an `AlgebraicNumber`). And the FLINT zero test now accepts Gaussian
  coefficients by mapping `I` to a fresh generator, instead of recursing
  through the classical zero test.
- **FLINT acceleration** (when built with FLINT): a univariate polynomial over Q is factored via `fmpz_poly_factor`, read in one pass (no coefficient extraction per degree), and a multivariate polynomial over Q via `fmpq_mpoly_factor`. This turns the exponential-in-variable-count classical multivariate factoriser — which hangs on inputs like `Factor[x^99 - y^99]` (> 20 s) — into a few-millisecond call. **Sign convention** (v0.6063): each irreducible factor has a positive *lexicographic* leading coefficient, the variables taken in canonical order (`a < A < aa < b < x < X < x1`, as `Sort` orders them) with the first most significant; the discarded signs fold into the content.  So `Factor[y^2 - x^2]` is `-(x - y)(x + y)` and `Factor[X^2 - a^2]` is `-((a - X)(a + X))` (it was `(-a + X)(a + X)` under a degree-lexicographic order with `strcmp`-sorted names). Inputs that are not a polynomial over Q (a denominator, fractional/symbolic exponent, or a non-polynomial head such as `Sqrt`/`Sin`) fall through to the classical path unchanged; `Extension`/`GaussianIntegers`/`Modulus` option forms travel their own branch and are untouched. See also the `` FLINT`Factor `` builtin.
- **Gaussian-integer content** (v0.6018), as in the reference. A polynomial
  with Gaussian-integer coefficients, at least one not real, takes its
  content over Z[i]:
  - `Factor[(1 + I) a + 2 b]` is `(1 + I) (a + (1 - I) b)`. The content is the
    first-quadrant associate of the gcd.
  - When what is left is purely imaginary, `I` joins the content:
    `Factor[4 I a - 4 I b]` is `(4 I) (a - b)`, and `Factor[I x^2 - I]` is
    `I (-1 + x) (1 + x)`.
  - In at most two variables the primitive part's sign moves into the
    content too (`Factor[-I a + I b]` is `-I (a - b)`). Over more variables
    the input's orientation is kept, as the reference keeps it.
  - A product with such a coefficient keeps it and factors the rest:
    `Factor[-(16 I) (56 - 30 D + 3 D^2) a b]` stays as it is. It used to come
    back as `16 a b (-56 I + (30 I) D - (3 I) D^2)`.
  - A univariate polynomial with Gaussian coefficients factors fully over
    Q(I) (v0.6069): `Factor[x^2 + 2 I x - 1]` is `(I + x)^2`, and
    `Factor[I x^2 + I]` is `I (-I + x) (I + x)` (an associate of the
    reference's `(1 + I x) (I + x)`: the unit sits in front).  A multivariate
    one still factors over Q unless `GaussianIntegers -> True` is given.
- **Number fields** (v0.6069). `Extension -> alpha | {a1, ...} | Automatic`
  and `GaussianIntegers -> True` work in any number of variables through
  `src/poly/flint_trager.c`: Trager's method, with a random shift until the
  norm is square-free, the norm from `fmpq_mpoly_resultant` and factored by
  `fmpq_mpoly_factor`, and each factor recovered with the certified modular
  field GCD.  The whole answer is checked by exact division before it is
  returned, and any decline falls back to the univariate `qafactor.c` path.
  Factors are spelled in the caller's own radicals, primitive over Z (over
  Z[i] for Q(I)), with the generator term leading and positive:
  `Factor[x^2 - 2 y^2, Extension -> Sqrt[2]]` is `-(-x + Sqrt[2] y) (x + Sqrt[2] y)`,
  `Factor[x^2 + y^2, GaussianIntegers -> True]` is `(x - I y) (x + I y)`.
  A polynomial over Q is factored over Q first and each irreducible factor
  over the field separately (v0.6071: `x^120 - 1` over Q(I) in 14 ms).
  `Extension -> Automatic` takes every generator in the input, and
  coefficients may be big rationals.
  **The field is generated by the numbers, not by their atoms** (v0.7310).
  `Extension -> Sqrt[-2]` is Q(Sqrt[-2]) of degree 2, although `Sqrt[-2]`
  evaluates to `I Sqrt[2]`, whose atoms `I` and `Sqrt[2]` generate a field of
  degree 4. Each generator counts whole, and so does each product of algebraic
  constants multiplying a monomial of the input (`I Sqrt[2]` in
  `I Sqrt[2] x`). So `Factor[x^2 - 2, Extension -> Sqrt[-2]]` is
  `-2 + x^2`, and `Factor[x^4 + 1, Extension -> Sqrt[-2]]` is
  `-(1 + I Sqrt[2] x - x^2) (-1 + I Sqrt[2] x + x^2)`.
  `Extension -> {Sqrt[-2], Sqrt[3]}` contains `I Sqrt[6]` but not `Sqrt[2]`
  or `I`, and `Extension -> 2^(1/4) I` contains `Sqrt[2]` but not `2^(1/4)`.
  `FactorList` and `Apart` with `Extension` use the same field.  Timings against the old path
  (degree-40 products over fields of degree 2, 4, 6): 0.78 s -> 0.027 s,
  17.4 s -> 0.34 s, 87.8 s -> 0.39 s.
- When given a rational expression, first resolves dependencies over `Together` before factoring.
- **Powers with a symbolic exponent factor over their generators.** The input
  is rewritten with each `b^t` as a private symbol, factored, and put back
  together, as in the reference: `Factor[x^(2 + e) - x^e]` is
  `(-1 + x) x^e (1 + x)`, and `Factor[x^(1 + e) + x^(2 + e)]` is
  `x^(1 + e) (1 + x)`. A single power such as `(x + y)^(-3 + 3 e)` stays.
- Threads over lists, equations, inequalities and logical combinations.
- Bivariate inputs whose leading coefficient (in some variable) is the constant `-1` are handled via Wang's leading-coefficient correction, Stage 1: the input is pre-negated to make it monic, the existing monic Hensel pipeline runs on `-P`, and the overall sign is absorbed into the highest-degree factor via `Expand`.  This unlocks inputs of shape `Factor[(1 - x^k)(x - y^m)]` (and similar non-monic cases with constant `±1` LC) that previously fell back to the legacy linear-trial-division loop.
- Bivariate inputs whose leading coefficient (in some variable) is a non-unit integer constant `a` (with `|a| > 1`) are handled via Wang's leading-coefficient correction, Stage 2: the monic substitution `Q(x, y) = a^(d-1) · P(x/a, y)` makes the lift's input monic in x with integer coefficients.  After lifting `Q = G_1 · ... · G_r` via the existing pipeline, the true factors of `P` are recovered as `F_i = G_i(a·x, y) / cont_Z(G_i(a·x, y))`, where the integer content collects exactly the share of `a^(d-1)` redistributed into G_i by the substitution.  Stages 1 and 2 compose, so inputs with negative non-unit LC (e.g. `lc_x(P) = -6`) also enter the structured pipeline.  This unlocks inputs like `Factor[Expand[(2x+3y)(3x+5y)]]`, `Factor[2 a^2 - 5 a b + 3 b^2]`, and three-factor non-monic forms whose LCs are constant in y (or constant in x).
- Bivariate inputs whose leading coefficient (in some variable) is a non-constant polynomial in the other variable are handled via Wang's leading-coefficient correction, Stage 3 (predicted-LC two-factor Hensel).  When `lc_x(P)(y) = A(y)`, Mathilda factors `A` over `Z[y]`, finds `α` with `A(α) = +1` so the squarefree univariate image `P(x, α)` factors into monic Z[x] pieces `u`, `v`, then enumerates distributions of `A`'s irreducible factors between two predicted leading coefficients `q_u, q_v` (with `q_u · q_v = A` and `q_u(α) = q_v(α) = +1`).  The Hensel iteration is modified so each `Δu` correction has its leading-x coefficient PINNED to the y^k coefficient of `q_u`, keeping `lc_x(U)(y) = q_u(y)` invariant across the lift.  This unlocks inputs like `Factor[Expand[(xy+1)(xy+2)]]`, `Factor[Expand[((y²+1)x+1)(x+3)]]`, `Factor[Expand[((y+1)x+1)((y+1)x+2)]]`.  MVP scope: r = 2 (two univariate factors), both monic, `|cont(A)| = 1`, and inputs with non-trivial monomial content fall through so `heuristic_factor`'s Phase 0 path produces the canonical fully-factored form.
- **Binomial-descent soundness.** The heuristic two-term `a^k ± b^k` descent fires only when *both* terms of the `Plus` parse as genuine polynomial monomials (an integer times variables and integer powers). A term with a non-polynomial head — `Cos[r^2]`, `r^2 Sin[r^2]`, a generic `f[r^2]` — is no longer misread as the bare constant `1`. Previously the monomial parse silently dropped such factors, so `Factor[Cos[r^2] - r^2]` returned the unsound `-(-1 + r)(1 + r)`, and, because `Simplify` runs `Factor` as a candidate and keeps the shorter form, `Simplify[Laplacian[Sin[r^2], {r, t}, "Polar"]]` collapsed to `4 - 4 r^2`. Such inputs are now returned unfactored.
- **A product never comes back as a sum.** `Factor` normalises through `Together`, and `Together` expands a multivariate product: `Together[E^x (x^2 - 1)]` is `-E^x + x^2 E^x`. That expansion is not a polynomial in the single variable `collect_variables` finds (`x`) — its coefficients carry `E^x` — so there was nothing to factor and the expansion came straight back: `Factor[E^x (x^2 - 1)]` returned `-E^x + x^2 E^x`, *less* factored than its own input, and `Integrate[x^5 E^x, x] // Factor` multiplied the integrator's answer out. Factoring is multiplicative, so a **denominator-free** product is now factored factor by factor: `Factor[E^x (x^2 - 1)]` → `E^x (-1 + x) (1 + x)`, `Factor[Log[x] (x^2 - 1)]` → `(-1 + x) (1 + x) Log[x]`, and an irreducible polynomial factor is returned whole rather than expanded. The denominator case is deliberately excluded, because a sum is the right answer there: `Factor[(x^2 - 1)/(x - 1)]` is `1 + x`, and threading over that `Times` would hand back an uncancelled `(x - 1) (x + 1)/(x - 1)`. Under that guard the rewrite fires only where the polynomial path has already failed, so nothing that factors today changes route. (The root defect is `Together`'s expansion, left alone here: a great deal of the integrator, `DSolve` and `Simplify` is tuned around the shape it returns.)
- **Function kernels are opaque generators.** Every non-symbol generator (`BesselJ[1/3, x]`, `Log[x]`, `f[x]`, `E^x`) is mapped to a fresh symbol before factoring and restored afterwards. Before this, the multivariate paths specialised a *symbol* generator by structural substitution: the ≥3-generator z-split step ran `ReplaceAll[P, x -> 0]`, which also rewrote the `x` *inside* `BesselJ[-2/3, x]`. That substitution is not a specialisation of the polynomial at all. For `BesselJ[-2/3, 0]` it produced `0 ComplexInfinity`, so `Factor` (and `Simplify`, which calls it) printed `Infinity::indet`. For `f[x]` it silently specialised to `f[0]`. The answer was still correct because candidates are trial-divided, but `Check` took the failure branch. Now `Factor[x^2 BesselJ[-2/3, x]^2 + x BesselJ[1/3, x]^2 + 1]` emits no message, and the FLINT multivariate fast path, which declines on unknown heads, takes these inputs. The fresh symbols are named in the kernels' canonical order, so the sign/ordering convention of the result is unchanged (`Factor[x^2 a[x]^2 - b[x]^2]` → `(x a[x] - b[x]) (x a[x] + b[x])`).
- **Uncombined-fraction soundness.** `Factor` derives its numerator/denominator from `Together`, then factors each as a polynomial. When `Together` *declines* to combine a sum of fractions (notably a sum whose numerators share ≥2 dependent trig/hyperbolic kernels over `Q(i)`, which `Together` leaves uncombined to avoid a GCD blow-up), the "numerator" is still a `Plus` carrying `Power[linear, -1]` denominators — not a polynomial. Feeding it to the polynomial factorer treated `1/(x - I)` as an indeterminate and returned a **non-equivalent** result: `Factor[(-1/2*I) (Cosh[x] + Sinh[x])/(-I + x) + (1/2*I) (Cosh[x] + Sinh[x])/(I + x)]` collapsed to `0`, which (via the same `Simplify`-trusts-`Factor` path) made `D[Integrate[Exp[x]/(x^2 + 1), x], x] // Simplify` return `0` instead of `E^x/(1 + x^2)`. `Factor` now verifies the numerator/denominator are genuinely denominator-free before factoring and, when they are not, returns the input unchanged rather than a false factorisation. The well-combined cases (polynomials, single-trig, symbol sums, real-denominator sums, `f[x] + g[x]`, Gaussian-integer polynomials) are unaffected.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [SetOptions](../../assignment-and-rules/SetOptions/), [Variables](../../algebra/Variables/), [Method](../../expression-information/Method/), [FactorSquareFree](../../algebra/FactorSquareFree/), [Together](../../algebra/Together/), [Cancel](../../algebra/Cancel/)

- B. M. Trager, "Algebraic factoring and rational function integration", SYMSAC 1976 — the norm / sqfr_norm / alg_factor approach used for the Extension path.
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), Ch. 8 (polynomial factorization).
- H. Zassenhaus, "On Hensel factorization, I", J. Number Theory 1969.
- D. G. Cantor, H. Zassenhaus, "A new algorithm for factoring polynomials over finite fields", Math. Comp. 1981.
- D. Y. Y. Yun, "On square-free decomposition algorithms", SYMSAC 1976.
- K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra* (Kluwer, 1992).
- B. M. Trager, "Algebraic factoring and rational function integration", SYMSAC 1976.
- Source: [`src/poly/facpoly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/facpoly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_bronstein_params_bronstein.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_params_bronstein.c)
- Tests: [`tests/test_cherry_dilog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cherry_dilog.c)

## Notes & additional examples

### Notes

- Over the integers, `Factor` returns irreducible factors with the integer
  content pulled out front. `x^2 + 1` stays as it is because it has no
  rational factors. Factors print in canonical term order, constant term
  first (`-1 + x`, not `x - 1`).
- **Engines.** With FLINT, univariate integer polynomials go to
  `fmpz_poly_factor` and multivariate rational polynomials to
  `fmpq_mpoly_factor`. Otherwise the native Berlekamp–Zassenhaus and Hensel
  code runs, with heuristics for three or more variables. `Extension -> α`
  (or a list, or `Automatic`) factors over the number field with Trager's
  algorithm. `Modulus -> p` factors over `F_p`. A composite modulus is left
  unevaluated.
- **Rational functions and kernels.** A rational expression is combined
  with `Together` first. Exponentials, trig functions and fractional powers
  are factored as polynomials in their kernels. Unevaluated `Integrate`,
  `D` and `Sum` are opaque atoms.
- **Threading.** `Listable`, and threads over equations, inequalities and
  logical connectives as well.
- `Protected`. Symbolic only.
- See also: `FactorList`, `FactorSquareFree`, `FactorTerms`, `Expand`,
  `Together`, `FactorInteger`.
