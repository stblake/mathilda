# Apart

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Apart[expr]`**

rewrites a rational expression as a sum of terms with minimal denominators.

**`Apart[expr, var]`**

treats all variables other than var as constants.

**`Apart[expr, var, opts]`**

decomposes with the options opts.

<details>
<summary>Notes</summary>

The result is the polynomial part in var plus, for each irreducible factor p of the denominator with multiplicity k, terms c\_j/p^j (j = 1..k) with deg c\_j \< deg p. Other variables are parameters: Apart\[1/((x + a)(x + b)), x\] gives 1/((-a + b)(a + x)) + 1/((a - b)(b + x)). Without var, the last variable in canonical order is used. A radical of var (Sqrt\[x\], x^(1/3)) is decomposed through a new generator. The denominator is factored over the rationals, over Q(I) when expr has Gaussian coefficients, over Q(alpha) with Extension -\> alpha (Automatic: the field of the algebraic numbers in expr), and over the integers modulo p with Modulus -\> p (p prime; one variable). Trig -\> False is the default and only setting. Apart is Listable and threads over equations, inequalities and logical operators.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= Apart[1/((1+x)(5+x))]
Out[1]= 1/(4 (1 + x)) - 1/(4 (5 + x))

In[2]:= Apart[(x^5-2)/((1+x+x^2)(2+x)(1-x))]
Out[2]= 2 + 1/(9 (-1 + x)) - x - 34/(9 (2 + x)) + (-3 - x)/(3 (1 + x + x^2))

In[3]:= Apart[(x+y)/((x+1)(y+1)(x-y)), x]
Out[3]= (1 - y)/((1 + x) (1 + y)^2) + (2 y)/((x - y) (1 + y)^2)

In[4]:= Apart[1/(y^(2/3) - 1/y^(1/3))]
Out[4]= 1/(3 (-1 + y^(1/3))) + (1/3 - 1/3 y^(1/3))/(1 + y^(1/3) + y^(2/3))

In[5]:= Apart[1/((Sqrt[x] + 2) (Sqrt[x] + 3)), x]
Out[5]= 1/(2 + Sqrt[x]) - 1/(3 + Sqrt[x])
```

### Options (1)

```mathematica
In[6]:= Apart[1/(x^2 - 2), x, Extension -> Sqrt[2]]
Out[6]= -1/(2 Sqrt[2] (Sqrt[2] - x)) - 1/(2 Sqrt[2] (Sqrt[2] + x))
```

### Applications (6)

```mathematica
In[7]:= Apart[1/(x (x+1))]
Out[7]= 1/x - 1/(1 + x)

In[8]:= Apart[(x+2)/(x^2 - 1)]
Out[8]= 3/(2 (-1 + x)) - 1/(2 (1 + x))

In[9]:= Apart[1/(x^2 (x+1))]
Out[9]= 1/x^2 - 1/x + 1/(1 + x)

In[10]:= Apart[(x^3 + 1)/(x^2 - 1)]
Out[10]= 1/(-1 + x) + x

In[11]:= Apart[(2 x + 3)/((x+1)^2 (x^2+1))]
Out[11]= 1/(2 (1 + x)^2) + 3/(2 (1 + x)) + (2 - 3 x)/(2 (1 + x^2))

In[12]:= Apart[1/(x^2 - 2), Extension -> Sqrt[2]]
Out[12]= -1/(2 Sqrt[2] (Sqrt[2] - x)) - 1/(2 Sqrt[2] (Sqrt[2] + x))
```

## Implementation notes

**Algorithm.** `builtin_apart` strips an optional `Extension -> α` (with `Automatic` running `extension_autodetect` for a single algebraic generator) and dispatches to `apart_impl`. Inexact coefficients route through `internal_rationalize_then_numericalize`. The core does an undetermined-coefficients partial-fraction decomposition over `Q` (or `Q(α)`):

1. Thread over `List`/relational/logical heads when the argument is one.
2. For a radical generator (fractional rational exponents), substitute `u -> g^m`, recurse, and back-substitute (`poly_find_radical_gen` / `poly_subst_radical_*`).
3. Combine to a single fraction with `Together`, pick the partial-fraction variable (explicit 2nd arg, else the lexicographically-last collected variable), and split into numerator `N` and denominator `D` (bailing back to the `Together`'d form if either is not polynomial in the variable, checked by `PolynomialQ`).
4. Polynomial-divide `N` by `D` (`PolynomialQuotient`/`PolynomialRemainder`) to get the polynomial part `Q` and proper remainder `R`.
5. `Factor` the denominator (over the extension if given), separate constant factors into a scalar `C`, and for each irreducible base `b_i` of multiplicity `k_i` set up unknown numerators of degree `deg(b_i)-1` over each power `b_i^j`.
6. Build the linear system by expanding each basis-times-`var^r` term, reading coefficients with `get_coeff`, and solving via `RowReduce`; assemble the sum `Q + sum A_ij / b_i^j`, factoring each solved coefficient.

**Data structures.** Everything is `Expr` trees driven through `eval_and_free`/`expr_expand`. The linear system is a dense `Expr***` augmented matrix (`S` rows by `S+1` columns, `S = deg(D)`) of coefficient expressions handed to `RowReduce`; factored denominator bases and their exponents are kept in parallel `Expr**`/`int64*` arrays.

**Complexity / limits.** Dominated by `Factor[D]` and the `O(S^3)` `RowReduce` over symbolic entries. Partial fractions are undefined when `N`/`D` are not polynomial in the chosen variable (handled by returning the combined fraction), and the matrix path assumes integer/rational coefficient structure.

- `Protected`, `Listable`.
- **Cyclotomic denominators** (2026-12-14). A binomial denominator
  `c x^k (x^m ± 1)` is split into cyclotomic polynomials directly
  (`x^m - 1 = Prod_{d | m} Phi_d`), not by the general factoriser, and when the
  whole denominator is such a squarefree binomial each numerator is read off in
  closed form, `N (-s x P_i'/m) mod P_i` with `s = ±1`, without an extended
  gcd. Every other denominator reduces the cofactor modulo each factor before
  inverting it, so the gcd runs at the factor's degree. `Apart[1/(x^n - 1), x]`
  cost about `n^2` (1.1 s at `n = 2000`, 3.6 s at `n = 4000`, nearly all of it
  Zassenhaus recombination in the factoriser); it is now 0.03 s at `n = 10^5`
  (36 terms). The reference returns `1/(x^n - 1)` unevaluated from
  `n = 500` on. The answers are the same as before (the inverses are unique).
- **Coefficients reduced over the number field** (2026-11-27). Over algebraic
  coefficients (`I`, `Sqrt[3]`, ...) each coefficient of the decomposition is
  reduced in the field (`Internal`NumberFieldCanonical`): the symbolic
  `RowReduce` returned quotients of unreduced field elements, so a degree-6
  denominator over `Q(I, Sqrt[3])` gave 110 leaves of 100-digit numbers
  (`-(u/(-3 + u^3)) + ((49 - 196 I Sqrt[3]) u)/(-429 + 540 I Sqrt[3] + 343 u^3)`,
  42 leaves, now). A squarefree denominator with algebraic coefficients takes the
  residue-formula (Bezout) path, which was gated on symbolic radicals only: over
  `Q(k)(I Sqrt[3])` 1.1 s -> 3 ms. A nested radical (`Sqrt[-567 - 324 Sqrt[3]]`)
  keeps the previous paths and spelling.
- **As the reference, v0.6137:** a denominator already split over radicals
  keeps its factors (`Apart[1/((z - Sqrt[2]) (z + Sqrt[2])), z]` is a sum of
  two terms; the radicals are treated as parameters and put back); a compound
  variable is decomposed in (`Apart[g[x[3]]/(x[3]^2 - 1), x[3]]` is
  `g[x[3]]/(2 (-1 + x[3])) - g[x[3]]/(2 (1 + x[3]))`); an expression free of
  the variable is returned as it is (`Apart[(a + b)/(c d), y]`).
- **Native partial fractions over Q and Q(params)** (v0.6072,
  `src/poly/ratfun.c`). The input is converted once and reduced; the
  denominator is factored with `fmpz_mpoly_factor` (an irreducible factor over
  `Z[x, params]` of positive degree in `x` is irreducible over `Q(params)`);
  factors free of `x` join the coefficient. With no parameters the
  decomposition is a CRT split and a `p`-adic expansion in `fmpq_poly`; with
  parameters, the same in `gr_poly` over `fmpz_mpoly_q` — replacing the
  symbolic `RowReduce`, which grew exponentially with the parameter count:
  `Apart[1/((x+a)(x+b)(x+c)(x+d)(x+f)), x]` 2.0 s → 1.6 ms (six parameters:
  a 60 s timeout → 3 ms). The factors are
  normalised to a positive leading coefficient in `var`, and each coefficient is
  one fraction over the parameters with its denominator factored:
  `Apart[x^3/(x - a), x]` is `a^2 + a x + x^2 + a^3/(-a + x)`,
  `Apart[1/((x + a)(x + b)), x]` is `1/((-a + b) (a + x)) + 1/((a - b) (b + x))`.
  One variable over Q(i) or a number field factors the denominator with the
  Trager engine and decomposes in `gr_poly` over the field (10 Gaussian linear
  factors 27 ms → 1.7 ms). `Extension` keeps the classical path.
- **Radical denominators are rationalised** (unreleased, ap-apart-rationalise),
  as the reference does: `Apart[1/(1 + Sqrt[1 + x^2])]` is
  `-x^(-2) + Sqrt[1 + x^2]/x^2`. A kernel is `b^(p/q)` whose base is a sum,
  product or power that depends on the variable (on `x` in `Apart[e, x]`; on
  any non-numeric symbol in `Apart[e]`): `Sqrt[c + d x]`, `(1 + x)^(1/3)`,
  `Sqrt[E^x]`, `Sqrt[1 + Sin[x]]`, `Sqrt[x/(1 + x)]`, nested ones
  (`Sqrt[1 + Sqrt[1 + x]]`) and several at once. When one occurs in a
  denominator, the denominator is multiplied by the norm cofactor over the
  radical's field (the conjugate for a square root, `1 - r + r^2` for a cube
  root; in general the inverse modulo `den(b) g^L - num(b)`, from
  `PolynomialExtendedGCD`), the numerator is reduced modulo the same relation,
  and the rational function in `x` is decomposed with the radicals as
  parameters; a term is spread over the radical monomials of its numerator.
  Radicals over one base share a generator (`Sqrt[1 + x]` and `(1 + x)^(1/3)`
  are powers of `(1 + x)^(1/6)`). Left alone, as in the reference: a symbol
  base (`Sqrt[x]`, which the generator pass decomposes in `x^(1/2)`), a number
  (`Sqrt[2]`), a bare kernel (`Sqrt[Sin[x]]`, `Sqrt[Log[x]]`), `Sqrt[c x]`
  with a number `c > 0`, a radical in the numerator only, and a denominator
  whose norm vanishes (`x + Sqrt[x^2]`). Deviation: in `Apart[e, x]` a radical
  constant in `x` (`Sqrt[1 + a]`) stays a coefficient over `Q(Sqrt[1 + a])`,
  where the reference rationalises it too. The gate is one read-only scan; a
  rational function never passes it.
- **`Apart[expr]` picks the last variable** in canonical order, as the reference
  does. When the denominator is free of it, the answer is a polynomial in that
  variable with coefficients in Q(params), each kept as one factored fraction
  (v0.6115): `Apart[1/((x - 1) (x + 2)) + y]` is `1/((-1 + x) (2 + x)) + y`.
  It used to be spread over the expanded denominator, term by term. The
  variable may be a kernel (`y[3]`, `Sin[z]`, `Log[x]`); it is mapped to a
  fresh symbol for the decomposition, so
  `Apart[1/((Sin[z] - 1) (Sin[z] + 1))]` is
  `1/(2 (-1 + Sin[z])) - 1/(2 (1 + Sin[z]))`.
- **`Modulus -> p`** (v0.6072): partial fractions over the integers modulo a
  prime, one variable (`fmpz_mod_poly` factor, CRT, digits):
  `Apart[1/(x^3 - 1), x, Modulus -> 7]` is `6/(3 + x) + 3/(5 + x) + 5/(6 + x)`.
- Writes `expr` as a polynomial in `var` together with a sum of ratios of polynomials with minimal denominators.
- If `var` is not specified, intelligently selects the main polynomial variable natively.
- **Algebraic-generator substitution.** When the input is a rational function of a radical or fractional power `g = u^(1/m)` (e.g. `Sqrt[x]`, `y^(1/3)`), the decomposition happens in `g`: the generator is substituted for a fresh symbol, `Apart` runs in that symbol, then `g` is back-substituted — so `Apart[1/((Sqrt[x]+2)(Sqrt[x]+3))]` gives `1/(2+Sqrt[x]) - 1/(3+Sqrt[x])`. The explicit two-argument form applies this too, but only when the radical is a genuine radical of `var` itself (`Apart[f[Sqrt[x]], x]`); a radical of any other symbol is left as an opaque constant in `var`.
- Implements exact undetermined coefficients algebraically leveraging row-reduced identity expansions over algebraic inputs avoiding recursive fractional losses natively.
- **Fast path (plain rationals over Q).** When `var` is a symbol and every coefficient is rational (no other symbol / radical / fractional power), the decomposition runs natively in FLINT `fmpq_poly` (`flint_apart_over_q`): a distinct-factor CRT split (`xgcd`) followed by a `p_i`-adic expansion, replacing the `O(S^2+)` symbolic `RowReduce`. High-degree denominators drop from tens of seconds to sub-second (`Apart[(x-99)/((x+2)^60 (x-3)^40), x]`: ~15.6 s → ~0.74 s). The multivariate / algebraic case declines to the classical elimination path, so output is unchanged.
- When `Together[expr]` produces a numerator or denominator that is not polynomial in the chosen variable and no algebraic-generator substitution applies (e.g. fractional-power inputs whose Together'd form is `y^(1/3)/(y - 1)`), the matrix-of-coefficients algorithm cannot apply; Apart returns the `Together` form unchanged rather than synthesising a spurious zero.
- **Option `Extension -> alpha`** (Phase 0 of the Integrate plan) factors the denominator over `Q(alpha)` before partial-fraction decomposition runs, splitting reducible-over-extension factors (e.g. `x^2 - 2` into `(x - Sqrt[2])(x + Sqrt[2])` under `Extension -> Sqrt[2]`) and producing the corresponding linear-factor partial fractions. The pre-`Together` step is also extension-aware so any algebraic-number cancellations in numerator/denominator fire before splitting.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [I](../../mathematical-constants/I/), [RowReduce](../../linear-algebra/RowReduce/), [PolynomialExtendedGCD](../../algebra/PolynomialExtendedGCD/), [Together](../../algebra/Together/)

- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), on partial fraction decomposition.
- von zur Gathen & Gerhard, "Modern Computer Algebra", on partial fractions and the extended Euclidean algorithm.
- K. O. Geddes, S. R. Czapor and G. Labahn, *Algorithms for Computer Algebra* (Kluwer, 1992), ch. on partial-fraction decomposition.
- Source: [`src/parfrac.c`](https://github.com/stblake/mathilda/blob/main/src/parfrac.c)
- Specification: [`docs/spec/builtins/algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebra.md)
- Tests: [`tests/test_audit_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_algebra.c)
- Tests: [`tests/test_eval_timestamps.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval_timestamps.c)
- Tests: [`tests/test_expr_sharing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_expr_sharing.c)
- Tests: [`tests/test_extension_auto_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extension_auto_builtins.c)

## Notes & additional examples

### Notes

Apart computes the partial-fraction decomposition with respect to the (sole)
variable, the inverse of `Together`. It factors the denominator and splits the
quotient into a sum of terms whose denominators are the factors, including
repeated-factor terms: `1/(x^2 (x+1))` decomposes into `1/x^2 - 1/x + 1/(1+x)`,
recovering both the `1/x^2` and the lower-order `1/x` contributions. Rational
residues appear when the factors are linear over the rationals, as in the
`-1/2` and `3/2` coefficients for `(x+2)/(x^2-1)`. When the numerator degree
meets or exceeds the denominator's, Apart first divides out a polynomial part:
`(x^3 + 1)/(x^2 - 1)` becomes `x + 1/(-1 + x)`. Irreducible quadratic factors
over `Q` are kept intact (the `(1 - 3/2 x)/(1 + x^2)` term), while
`Extension -> Sqrt[2]` splits `x^2 - 2` into the conjugate linear factors
`x +- Sqrt[2]` and produces the corresponding partial fractions over
`Q(Sqrt[2])`.
