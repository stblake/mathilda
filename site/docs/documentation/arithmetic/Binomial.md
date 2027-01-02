# Binomial

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Binomial[n, m]`**

gives the binomial coefficient C(n, m) = n! / (m! (n-m)!).

**`Gamma[n+1]/(Gamma[m+1] Gamma[n-m+1]): machine precision when an argument`**

<details>
<summary>Notes</summary>

For non-negative integer arguments, computed exactly via GMP's mpz\_bin\_uiui. Generalised forms (negative or symbolic n, half-integer m) reduce through the Gamma functional equation. Rational, real, and complex operands evaluate numerically as is a machine real, and arbitrary precision under N\[Binomial\[..\], p\]; complex arguments reuse the complex Gamma. Non-decidable forms stay symbolic.

</details>

## Examples (21)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (16)

```mathematica
In[1]:= Binomial[10, 3]
Out[1]= 120

In[2]:= Binomial[8.5, -4.2]
Out[2]= 0.0000604992

In[3]:= Binomial[9/2, 7/2]
Out[3]= 9/2

In[4]:= Binomial[n, 4]
Out[4]= 1/24 (-3 + n) (-2 + n) (-1 + n) n

In[5]:= Binomial[n, n - 1]
Out[5]= n

In[6]:= Binomial[1 + I, 5]
Out[6]= -1/12 - 1/12*I

In[7]:= Binomial[0, 1]
Out[7]= 0

In[8]:= Binomial[7/3, 1/5]
Out[8]= Binomial[7/3, 1/5]

In[9]:= N[Binomial[7/3, 1/5]]
Out[9]= 1.33313

In[10]:= N[Binomial[7/3, 1/5], 25]
Out[10]= 1.333125424465028652235923

In[11]:= Binomial[2.5, 1/5]
Out[11]= 1.34885

In[12]:= Binomial[1/2 + I/3, 1/4]
Out[12]= Binomial[1/2 + 1/3*I, 1/4]

In[13]:= N[Binomial[1/2 + I/3, 1/4]]
Out[13]= 1.08987 + 0.0929283*I

In[14]:= N[Binomial[1/2 + I/3, 1/4], 25]
Out[14]= 1.089867840719939260435327 + 0.09292830467720243431331304*I

In[15]:= Binomial[1 + I, 5.]
Out[15]= -0.0833333 - 0.0833333*I

In[16]:= Binomial[2. + I, 7 - 3 I]
Out[16]= -75.4683 + 106.815*I
```

### Applications (5)

```mathematica
In[17]:= Binomial[50, 25]
Out[17]= 126410606437752

In[18]:= Binomial[-1, 3]
Out[18]= -1

In[19]:= Binomial[1/2, 3]
Out[19]= 1/16

In[20]:= Binomial[n, 2]
Out[20]= 1/2 (-1 + n) n

In[21]:= Sum[Binomial[4, k] x^k, {k, 0, 4}]
Out[21]= 1 + 4 x + 6 x^2 + 4 x^3 + x^4
```

## Options & behaviour

**Size limit (review 2, C10).** `Binomial[N, k]` is computed exactly only while the
answer (bounded by `(e N / j)^j`, `j = Min[k, N - k]`) fits the exact-result cap
of `Factorial` (`2^31` bits); past it the call stays symbolic.
`Binomial[2^63 - 1, 2^62]` aborted the process inside GMP. `Multinomial` inherits it
(`Multinomial[10^10, 10^10]` is `Binomial[20000000000, 10000000000]`).

## Implementation notes

**Algorithm.** `builtin_binomial` dispatches on argument kind. (1) Integer/integer: it coerces both to `mpz_t` and calls GMP's `mpz_bin_ui` (requires the lower index to fit a `ulong`), returning `0` when the lower index is negative or exceeds a non-negative `n`, and handling negative `n` via the Pascal/upper-negation extension `C(n,k) = (-1)^k C(k-n-1, k)`. (2) Machine reals: the Gamma form `tgamma(n+1)/(tgamma(m+1) tgamma(n-m+1))`. (3) Symmetry/polynomial reduction: if `n - m` evaluates to a small non-negative integer, or `m` itself is a small concrete non-negative integer (`<= 32`), it expands the falling-factorial polynomial via `binomial_polynomial` so that symbolic `n` produces a degree-`m` polynomial that downstream `Expand`/`D` can act on. The `n - m` Subtract is evaluated with arithmetic warnings muted (the exploratory difference may hit a spurious `Power::infy`).

**Data structures.** GMP `mpz_t` for the exact path (results normalised by `expr_bigint_normalize`); symbolic expansions build `Times`/`Plus` trees through `eval_and_free`.

- `Protected`, `Listable`, `NumericFunction`.
- Exact integer/integer path uses GMP (`mpz_bin_uiui` when `n` is a machine
  word -- ~1 us for `Binomial[355, 150]`, against ~7 us for the general
  `mpz_bin_ui` it used before; `mpz_bin_ui` for larger `n`), including the
  Pascal extension `Binomial[n, m] = (-1)^m Binomial[m-n-1, m]` for
  negative `n`. When both are negative the Gamma quotient's poles cancel for
  `m ≤ n`: `Binomial[n, m] = (-1)^(n-m) Binomial[-m-1, n-m]`, so
  `Binomial[-1, -1] = 1` and `Binomial[-2, -5] = -4`; `m > n` gives `0`.
  The smaller of `m` and `n - m` is used, so `Binomial[2^70 + 1, 2^70]`
  evaluates.
- Machine-precision real branch through `sf_machine_binomial`, the helper the
  packed/NDArray kernel and `Compile[]` share (bit-identical surfaces): a
  product `prod (n - s + i)/i` for a small integer lower index or complement
  `s <= 64` (`Binomial[1.*^8, 2.] = 4.99999995*^15`), else the `tgamma`
  quotient while it is finite, else the `lgamma` form only while its error
  bound is below `1e-13` (otherwise MPFR answers). An integer-valued negative
  lower index of any size is `0.` (`Binomial[2., -1.*^308]`). Fires when either operand
  is a machine real; the other may be any real-numeric leaf (integer,
  bigint, rational, MPFR) — so `Binomial[2.5, 1/5] → 1.34885`. If an
  operand is symbolic the branch declines and the form stays symbolic
  (`Binomial[2.5, x]`) rather than reading the sibling as `0`.
  Integer-valued real operands follow the exact branch's conventions,
  where the Gamma quotient only has a ratio of poles: `Binomial[-5., 3.] =
  -35.` (reflection), `Binomial[5., 7.] = 0.`, `Binomial[-5., -7.] = 15.`
  (symmetry), matching `Binomial[-5, 3]`, `Binomial[5, 7]` and
  `Binomial[-5, -7]`. The same holds at arbitrary precision.
- When a Gamma factor overflows (the double range, then MPFR's), the
  quotient is taken in logarithms (`mpfr_lgamma`, with `log2|L|` extra bits
  so the exponential keeps its precision): `Binomial[1.*^8, 2.] =
  4.99999995*^15`, where both `tgamma` and `mpfr_gamma` overflow.
- Symmetric identity: when `n - m` simplifies to a non-negative
  integer `k ≤ 32` (`k ≤ 5` when `n` is not an explicit number, as in the
  reference: `Binomial[a + 5, a]` expands, `Binomial[a + 6, a]` stays), reduces to `Binomial[n, k]` and expands as a
  falling-factorial polynomial. This catches `Binomial[n, n - 1] → n`,
  `Binomial[9/2, 7/2] → 9/2`, `Binomial[n + 1, n - 1] → n (n + 1)/2`,
  etc.
- Concrete non-negative integer `m ≤ 32` (`m ≤ 5` for a symbolic `n`) with
  any other `n` (symbolic, rational, complex, …) expands to the falling-factorial polynomial
  `n (n-1) (n-2) ... (n-m+1) / m!`, which the `Times`/`Plus` folders
  then simplify.
- Exact rationals off the integer lattice. If `m` or `n - m` is a negative
  integer and `n` is not, the result is `0` (`Binomial[1/3, 4/3] = 0`). If
  `n`, `m` and `n - m` are all multiples of `1/2`, every Gamma is a rational
  multiple of a power of `Sqrt[Pi]` and the quotient closes:
  `Binomial[0, 1/2] = 2/Pi` and `Binomial[5, 1/2] = 512/(63 Pi)`. When `n` is a
  negative integer the result is `ComplexInfinity` (`Binomial[-2, 1/2]`). Any
  other rational pair stays symbolic (`Binomial[1/3, 1/2]`).
- Arbitrary-precision real branch via MPFR (`mpfr_gamma`), evaluating the
  Gamma quotient at the working precision. It leaves the exact rational
  form symbolic — `Binomial[7/3, 1/5]` stays `Binomial[7/3, 1/5]`, as in
  the reference — but supplies a value under `N[Binomial[7/3, 1/5], p]`.
  Placed after the integer-`m` branch so an integer `m` keeps the exact
  falling-factorial form. The working precision follows the usual
  contagion rule (minimum precision among the inexact operands, floored
  at machine 53).
- Complex numeric branch: fires when the computation is numeric — an
  inexact operand is present (a machine or MPFR real, or a `Complex[..]`
  with an inexact part) — **and** a complex operand is present, so the
  real-only machine branch has declined. The Gamma quotient is built as an
  expression and evaluated, reusing `Gamma`'s complex kernels (machine
  Lanczos, and the arbitrary-precision Spouge path under MPFR) and the
  complex-arithmetic folders; any exact Gaussian sibling (`1 + I`,
  `7 - 3 I`) is carried along by the `Times`/`Plus` numeric contagion as the
  quotient folds. So `Binomial[1 + I, 5.]`, `Binomial[2. + I, 7 - 3 I]`,
  `N[Binomial[1/2 + I/3, 1/4]]` and `N[Binomial[1/2 + I/3, 1/4], 25]` all
  evaluate. The result is accepted only if it is numeric, so a pole or a
  symbolic operand leaves the form symbolic. A pair of **exact** Gaussians
  with no inexact operand (`Binomial[1 + I, 2 + I]`) stays symbolic.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Times](../../arithmetic/Times/), [Plus](../../arithmetic/Plus/), [Gamma](../../special-functions/Gamma/), [Factorial](../../arithmetic/Factorial/), [Multinomial](../../arithmetic/Multinomial/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on binomial coefficients.
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), on the generalized binomial and its polynomial form.
- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_bigint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bigint.c)

## Notes & additional examples

### Notes

Integer arguments give exact coefficients via the falling-factorial product, with
`Binomial[50, 25]` returning the full bigint `126410606437752`. The generalized
definition extends to negative and rational upper arguments: `Binomial[-1, 3] =
-1` and `Binomial[1/2, 3] = 1/16`, using `binomial(x, k) = x(x-1)...(x-k+1)/k!`.
With a symbolic upper argument and a non-negative integer lower argument,
Binomial expands to a polynomial, so `Binomial[n, 2]` becomes `n(n-1)/2`.
