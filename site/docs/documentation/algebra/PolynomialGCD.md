# PolynomialGCD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialGCD[poly1, poly2, ...]`**

gives the greatest common divisor of the polynomials.

<details>
<summary>Notes</summary>

Option Extension -\> alpha computes the GCD over Q(alpha); Extension -\> Automatic detects the extension from the operands. Coefficients in a number field are handled in either spelling, radical or AlgebraicNumber, in any number of variables. The result is determined only up to a constant of the field. Modulus -\> p (p prime) gives the monic GCD over GF(p), in any number of variables.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= PolynomialGCD[(1+x)^2(2+x)(4+x), (1+x)(2+x)(3+x)]
Out[1]= 2 + 3 x + x^2

In[2]:= PolynomialGCD[x^2+4x+4, x^2+2x+1]
Out[2]= 1

In[3]:= PolynomialGCD[x^2-1, x^3-1, x^4-1, x^5-1, x^6-1, x^7-1]
Out[3]= -1 + x
```

### Options (2)

```mathematica
In[4]:= PolynomialGCD[x^2 - 2, x - Sqrt[2], Extension -> Sqrt[2]]
Out[4]= -Sqrt[2] + x

In[5]:= PolynomialGCD[x^3 - 2, x - 2^(1/3), Extension -> 2^(1/3)]
Out[5]= -2^(1/3) + x
```

### Applications (6)

```mathematica
In[6]:= PolynomialGCD[x^2 - 1, x^2 + 2 x + 1]
Out[6]= 1 + x

In[7]:= PolynomialGCD[x^4 - 1, x^2 - 1]
Out[7]= -1 + x^2

In[8]:= PolynomialGCD[x^2 - 1, x - 1]
Out[8]= -1 + x

In[9]:= PolynomialGCD[x^3 - x, x^2 - x]
Out[9]= -x + x^2

In[10]:= PolynomialGCD[x^6 - 1, x^4 - 1, x^9 - 1]
Out[10]= -1 + x

In[11]:= PolynomialGCD[x^4 - 2, x^2 - Sqrt[2], Extension -> Sqrt[2]]
Out[11]= -Sqrt[2] + x^2
```

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| Discriminant of deg 20 | 2.51 s | 0.068 s | 0.182 s |
| Expand (1+x)^400 | 0.434 s | 0.107 s | 0.003 s |
| Cancel deg-60 over deg-58 | 0.337 s | 0.569 s | 7.37 s |
| PolynomialGCD, coprime deg 40 | 0.252 s | 0.087 s | 0.334 s |
| PolynomialGCD, shared deg-20 factor | 0.079 s | 0.063 s | 0.764 s |
| PolynomialQuotient deg 60 / deg 20 | 0.063 s | 0.209 s | 0.945 s |

## Implementation notes

**Algorithm.** `builtin_polynomialgcd` first strips an optional `Extension -> α` (or
`Extension -> Automatic`) and, when present, routes through the algebraic-number machinery
(`polynomialgcd_with_extension`, which lifts each input to a `QAUPoly` over `Q(α)` and folds
them with `qaupoly_gcd`; `qa_polynomialgcd_with_tower*` for multi-generator towers). Inexact
(floating) coefficients are force-rationalised, run through the exact algorithm, then
numericalised (`internal_rationalize_then_numericalize`).

The core path pre-processes each input with `decompose_to_bp` into a base/power list, peeling
off the integer content (numeric GCD of literal coefficients, including the integer content of
`Plus`-headed factors so it isn't double-counted) and any non-numeric factors common to every
argument. The remaining symbolic GCD is computed by `poly_gcd_internal`, which implements the
**recursive multivariate subresultant PRS**: it treats the last variable as main, splits each
operand into content (GCD of its coefficients, computed recursively in one fewer variable) and
primitive part, then reduces the primitive parts with `pseudo_rem` (a pseudo-remainder that
stays inside the coefficient ring, avoiding rationals) until the remainder is zero. The base
case (zero variables) is integer GCD via `my_number_gcd`. The result is `content_GCD ×
primitive_GCD`, normalised to a positive leading coefficient and expanded. Multi-argument GCD
folds left-to-right. A size budget (`max(input_size, 2000)` leaves) and a 50-iteration cap
guard against coefficient explosion over multi-radical rings; on overflow it conservatively
returns just the content GCD (always a valid divisor).

**Data structures.** Inputs are `Expr` trees; `BPList` holds the base/power decomposition;
`QAUPoly`/`QAExt`/`QATower` carry the algebraic-extension representation. Coefficients are
ordinary `Expr` subtrees, so coefficient GCDs recurse through the same machinery.

- `Protected`, `Listable`.
- Handles univariate and multivariate polynomials.
- **FLINT engine** (`src/poly/ratfun_gcd.inc`, v0.6077): any number of arguments over Q[vars, kernels] share ONE FLINT context (the atoms Together uses: symbols, `Log`/inverse-trig kernels, inert heads, and `E^(k u)` as powers of one generator, so `PolynomialGCD[E^(2x) - 1, E^x - 1]` is `-1 + E^x`). Each argument is converted once, the gcd folds `fmpz_mpoly_gcd` (`fmpz_poly_gcd` for one dense variable) and stops at 1, and the content is the `fmpq` gcd of the contents. The answer is the expanded gcd times that content, built canonical and certified. `MATHILDA_POLYGCD_FLINT=off` restores the classical path.
- **`Modulus -> p`** (p prime): the monic gcd over GF(p) on `nmod_mpoly`, in any number of variables (formerly one variable only). A composite or symbolic modulus leaves the call unevaluated.
- `PolynomialGCD[0, 0]` is `0`.
- Treats algebraic numbers (like `I`) as independent variables or constants seamlessly during complex arithmetic evaluations.
- Pre-extracts common factors before falling back to a full primitive Euclidean algorithm computation.
- **Option `Extension -> alpha`** (Phase 0 of the Integrate plan): computes the GCD over `Q(alpha)` for `alpha` ∈ {`Sqrt[c]`, `c^(1/n)`, `I`} via lifting both inputs into the QAUPoly substrate (`src/poly/qaupoly.h`) and folding `qaupoly_gcd`. Extension support requires univariate inputs (after stripping the alpha-render symbol). Defaults `Extension -> None` and `Extension -> Automatic` work over the rationals and treat algebraic numbers as opaque variables. `Extension -> {alpha_1, ..., alpha_n}` (tower form) currently falls back to the no-extension path; tower-aware GCD is a Phase 0.5 follow-up.
- **Related algebraic atoms.** Coefficients may mix algebraic numbers that are tied by relations, such as a nested radical and its powers. With `q = Sqrt[3/4 - 1/Sqrt[2]]` and `d1 = 7 + 5 Sqrt[2] - 4 x q`, `PolynomialGCD[Expand[d1 (3 - Sqrt[2] x + q^3)], Expand[d1^2]]` is `-17/2 - 6 Sqrt[2] + x`, which is `d1` up to a unit. The same answer comes with or without `Extension -> Automatic`. After `Expand` such operands carry `q`, `q^3`, `(3/4 - 1/Sqrt[2])^2` and `Sqrt[2]` as separate atoms. When the product of the atoms' degrees exceeds the degree of the field they generate (here `q = 1/Sqrt[2] - 1/2`, so the field is `Q(Sqrt[2])`), the atoms are dependent. The gcd is then computed and certified over that number field, and the answer is written back in the caller's own radicals. Before v0.6505 this case returned `1`, a wrong answer (found via issue #133). Univariate inputs with one atom, or with independent atoms, keep their existing route. Known gap: `Together` on the large rational function in `tasks/polygcd_together_deficiencies/` (D2) still does not finish.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Log](../../elementary-functions/Log/), [I](../../mathematical-constants/I/), [Expand](../../algebra/Expand/), [Together](../../algebra/Together/)

- von zur Gathen & Gerhard, "Modern Computer Algebra" (3rd ed.), Ch. 6 & 11 (Euclidean and modular GCD).
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), Ch. 7 (polynomial GCD computation).
- W. S. Brown, "On Euclid's Algorithm and the Computation of Polynomial Greatest Common Divisors", JACM 18(4), 1971.
- G. E. Collins, "Subresultants and Reduced Polynomial Remainder Sequences", JACM 14(1), 1967.
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_algebraicnumber.c`](https://github.com/stblake/mathilda/blob/main/tests/test_algebraicnumber.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_dsolve_m84_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve_m84_stress.c)
- Tests: [`tests/test_eval_timestamps.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval_timestamps.c)

## Notes & additional examples

### Notes

`PolynomialGCD` returns the greatest common divisor of its polynomial
arguments, here over the rationals. The result is the highest-degree common
factor — for `x^2 - 1` and `(x+1)^2` that shared factor is `1 + x`, and for
`x^4 - 1` and `x^2 - 1` it is the full `x^2 - 1`. The output is normalized in
canonical term order and is not forced monic, so a shared `x` factor surfaces
as `-x + x^2`. The `Extension -> alpha` option computes the GCD over `Q(alpha)`
for `Sqrt[c]`, `c^(1/n)`, or `I`; the default treats any algebraic numbers as
independent variables.
