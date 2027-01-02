# PolynomialReduce

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialReduce[poly, {p1, ..., pn}, {x1, ..., xk}]`**

gives {{a1, ..., an}, b} with

<details>
<summary>Notes</summary>

a1 p1 + ... + an pn + b == poly and b minimal: no term of b is divisible by any leading term of the pi. PolynomialReduce\[poly, polys\] uses Variables. Options as for GroebnerBasis: MonomialOrder (Lexicographic default), CoefficientDomain (RationalFunctions default; Rationals), Modulus -\> p (over GF(p)), ParameterVariables. Free symbols outside the variable list are coefficient-field parameters. If the pi are a Groebner basis, b is the unique normal form.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= PolynomialReduce[x^3 + y^3, {x^2 - y^2 - 1, x + 2 y - 7}, {x, y}]
Out[1]= {{x, 1 + y^2}, 7 - 2 y + 7 y^2 - y^3}

In[2]:= f == First[%].{x^2 - y^2 - 1, x + 2 y - 7} + Last[%] // Expand
Out[2]= f == -1 + -1 . {-1 + x^2 - y^2, -7 + x + 2 y}

In[3]:= PolynomialReduce[2 x^3 + y^3 + 3 y, {x^2 + y^2 - 1, x y - 2}, {x, y}]
Out[3]= {{2 x, -2 y}, 2 x - y + y^3}

In[4]:= gb = GroebnerBasis[{x^2 - y^3 - 5, y^2 - x^3 + 7}, {x, y}]; PolynomialReduce[x^6 - 14 x^3 - y^4 + 49, gb, {x, y}][[2]]
Out[4]= 0

In[5]:= PolynomialReduce[x^5 + (x + y)^2, {x^2 - y^3 - 5, y^3 - x^3 + 7}, {y, x}]
Out[5]= {{0, 0}, x^2 + x^5 + 2 x y + y^2}
```

### Options (2)

```mathematica
In[6]:= gb1 = GroebnerBasis[{a x^2 + 5 y - 1, 2 x + x y - y^2}, {x, y}, CoefficientDomain -> RationalFunctions]; PolynomialReduce[a^2 x - x y + y^2 - 3, gb1, {x, y}][[1]]
Out[6]= {1/(4 a), 1/4 a - y/(4 a)}

In[7]:= PolynomialReduce[x^3, {x^2 + 1}, {x}, Modulus -> 7]
Out[7]= {{x}, 6 x}
```

### Worked examples (1)

```mathematica
In[8]:= PolynomialReduce[b c, {Pi - b c}, {b, c}]
Out[8]= {{-1}, Pi}
```

### Applications (3)

{{quotient}, remainder}

```mathematica
In[9]:= PolynomialReduce[x^2 + y^2, {x - y}, {x, y}]
Out[9]= {{x + y}, 2 y^2}
```

Several divisors

```mathematica
In[10]:= PolynomialReduce[x^2 y + x y^2 + y^2, {x y - 1, y^2 - 1}, {x, y}]
Out[10]= {{x + y, 1}, 1 + x + y}
```

Univariate division

```mathematica
In[11]:= PolynomialReduce[x^2, {x - 1}, {x}]
Out[11]= {{1 + x}, 1}
```

## Options & behaviour

**Options** (as for `GroebnerBasis`):

| Option               | Default              | Supported                                          |
| -------------------- | -------------------- | -------------------------------------------------- |
| `MonomialOrder`      | `Lexicographic`      | `Lexicographic`, `DegreeLexicographic`, `DegreeReverseLexicographic`, or an integer weight matrix. Non-well-founded (`Negative*`) orders fall back to `Lexicographic`. |
| `CoefficientDomain`  | `RationalFunctions`  | `RationalFunctions` (the default; over the field `Q(params)`, so cofactors may carry parameter denominators), `Rationals` (over `Q`; requires every symbol to be a variable). |
| `Modulus`            | `0`                  | `Modulus -> p` (a prime `p` below 2^64; `-p` is `p`; anything else is `PolynomialReduce::modp`, unevaluated, since v0.6971 -- it reduced over Q with a note) reduces over `GF(p)` in any order: `Lexicographic` / `DegreeReverseLexicographic` by `gfp_divmod`, `DegreeLexicographic` and weight matrices by `gb_divmod_mod` (v0.6970; they were reduced in `Lexicographic` with a `nimpl` note). Not combined with parameters. |
| `ParameterVariables` | `{}`                 | Symbol or list of symbols treated as coefficient-field parameters. |
| `Tolerance`          | `0`                  | Only `0` is supported. |

**Deferred** (accepted, then the head declines with a
`PolynomialReduce::nimpl` note): `CoefficientDomain -> Integers` and
`InexactNumbers`, and a nonzero `Tolerance`.

## Algorithm

polynomialreduce.c

```text
`PolynomialReduce[poly, {p1, ..., pn}, {x1, ..., xk}]` -- multivariate
polynomial division with cofactors.  Returns {{a1, ..., an}, b} such that

    a1 p1 + a2 p2 + ... + an pn + b == poly   (exactly)
```

and b is fully reduced: no term of b is divisible by any leading term of the

```text
pi under the chosen monomial order.  This is the normal-form division that
```

sits at the heart of Buchberger's algorithm, exposed as a user builtin; it is the multivariate-division sibling of GroebnerBasis and shares its options.

Three coefficient domains are implemented:

```text
  - Rationals over Q (and RationalFunctions with no parameters, which is the
    same field): the exact GBPoly engine gb_divmod (groebner.c), with a FLINT
    fast path (fmpq_mpoly_divrem_ideal) for the Lexicographic case on a
    FLINT-enabled build.  gb_divmod is the authoritative, Wolfram-matching
    engine.
  - RationalFunctions over Q(params): when free symbols outside the variable
    list appear, they are coefficient-field elements, so the cofactors can
    carry denominators in the parameters (e.g. y/(4 a)).  The GBPoly engine
    (rational coefficients only) cannot express those; this case runs an
    Expr-coefficient division whose coefficient arithmetic is Together/Cancel
    over Q(params) -- exact, no numeric oracle.
  - Modulus -> p (GF(p)): Lex and DRL via the gbmod.c gfp_divmod engine;
    every other order (DegLex, weight matrices) via gb_divmod_mod.
```

CoefficientDomain -> Integers and InexactNumbers (+ Tolerance) are distinct ring/numeric engines and are DEFERRED: the option is accepted but the head declines (returns NULL) with a note, so behaviour is never silently wrong.

```text
Attributes: Protected.  Options: MonomialOrder, CoefficientDomain, Modulus,
```

ParameterVariables, Tolerance (defaults registered in options_builtin.c).

PolynomialReduce is a symbolic/structural head (it returns lists of symbolic polynomials, not element-wise machine numbers over a buffer), so it is genuinely exempt from the packed/NDArray and Compile[] numeric surfaces -- there is nothing element-wise to lower.

## Implementation notes

**Algorithm.** `builtin_polynomialreduce` is the multivariate-division sibling of
`GroebnerBasis` and shares its options. It gives `{{a1, ..., an}, b}` with
`a1 p1 + ... + an pn + b == poly` and `b` fully reduced — no term of `b` is
divisible by the leading term of any `pi` under the chosen `MonomialOrder`
(default `Lexicographic`). It extracts options (`MonomialOrder`,
`CoefficientDomain`, `Modulus`, `ParameterVariables`), resolves the main
variables (explicit argument, else `Variables` minus any `ParameterVariables`),
treats any remaining free symbols as coefficient-field parameters, normalises the
inputs (`pr_normalise`), and dispatches to one of three engines:

- **pure `Q`** (`pr_reduce_rational`): the exact `GBPoly` divisor engine
  `gb_divmod` (`groebner.c`), with a FLINT `fmpq_mpoly` fast path for
  `Lexicographic`;
- **rational-function field `Q(params)`** (`pr_reduce_field`): division in the
  coefficient field via `Together`/`Cancel` field arithmetic;
- **`GF(p)`** (`pr_reduce_modular`): the `gbmod.c` `gfp_divmod` engine
  (`Modulus -> p` prime; supports `Lexicographic` and
  `DegreeReverseLexicographic`).

If the `pi` form a Gröbner basis, `b` is the unique normal form.

**Data structures.** Polynomials cross into the engine as `GBPoly`
(sorted-monomial representation, built by `gb_from_expr` against the main-variable
array and a resolved `GBOrder`/weight matrix) or `GFpPoly` for the modular path;
the field engine uses `RPoly` terms with `Expr`-valued field coefficients. The
quotients and remainder come back through `gb_to_expr`/`rpoly_to_expr` into the
`{List{a1..an}, b}` result.

**Complexity / limits.** The reduction loop is worst-case exponential in the
divisor count and degrees, as multivariate division is; the FLINT path dominates
for large pure-`Q` inputs. `CoefficientDomain -> Integers`/`InexactNumbers`,
nonzero `Tolerance`, `Modulus` with parameters, and unsupported order/modulus
combinations decline with a note. A symbolic head — no packed/NDArray or
`Compile[]` path. `Protected`.

- `Protected`.
- Over Q the division is FLINT's `fmpq_mpoly_divrem_ideal` for
  `Lexicographic`, `DegreeLexicographic` and `DegreeReverseLexicographic`
  (v0.6078; formerly `Lexicographic` only), the variables in the user's
  order — the same division as `gb_divmod` (`src/poly/groebner.c`), which
  remains for general weight matrices and when FLINT is absent
  (`MATHILDA_POLYREDUCE_FLINT=off`).
- Shares `GroebnerBasis`'s monomial orders (including `DegreeLexicographic`
  via the shared named-order weight matrix) and its parameter discovery: a
  free symbol outside the variable list is a coefficient-field parameter.
- Exact constants outside Q, such as `Pi`, `E` and `Sqrt[2]`, are field
  coefficients even when no free parameter is present (v0.537), so
  `PolynomialReduce[b c, {Pi - b c}, {b, c}]` → `{{-1}, Pi}`. Before this, the
  rational engine declined such input and the call stayed unevaluated.
- The quotients and the remainder depend on the monomial order and on the
  order of the `pi` (as in `GroebnerBasis` / the multivariate division
  algorithm).
- Inputs are `Expand`ed and (inexact leaves) rationalised before division.

**Attributes:** `Protected`.

## References

**See also:** [Variables](../../algebra/Variables/), [Protected](../../expression-information/Protected/), [GroebnerBasis](../../algebra/GroebnerBasis/), [Pi](../../mathematical-constants/Pi/), [E](../../mathematical-constants/E/), [Expand](../../algebra/Expand/), [Rationals](../../expression-information/Rationals/), [Modulus](../../algebra/Modulus/)

- D. Cox, J. Little and D. O'Shea, *Ideals, Varieties, and Algorithms*, 4th ed. (Springer, 2015), ch. 2 §3 — the multivariate division algorithm.
- Source: [`src/poly/polynomialreduce.c`](https://github.com/stblake/mathilda/blob/main/src/poly/polynomialreduce.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_groebner.c`](https://github.com/stblake/mathilda/blob/main/tests/test_groebner.c)
- Tests: [`tests/test_groebner_methods.c`](https://github.com/stblake/mathilda/blob/main/tests/test_groebner_methods.c)
- Tests: [`tests/test_lean_certify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_certify.c)

## Notes & additional examples

### Notes

`PolynomialReduce[poly, {p1, ..., pn}, {x1, ..., xk}]` gives `{{a1, ..., an}, b}`
with `a1 p1 + ... + an pn + b == poly` and `b` fully reduced — no term of the
remainder `b` is divisible by any leading term of the `pi` under the chosen
`MonomialOrder` (default `Lexicographic`). It is the multivariate-division
sibling of `GroebnerBasis` and shares its options (`MonomialOrder`,
`CoefficientDomain`, `Modulus -> p` for `GF(p)`, `ParameterVariables`); free
symbols outside the variable list are treated as coefficient-field parameters. If
the `pi` happen to be a Gröbner basis, `b` is the unique normal form. The
variable list may be omitted, in which case `Variables` is used.
