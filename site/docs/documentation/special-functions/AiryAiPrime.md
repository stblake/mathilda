# AiryAiPrime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AiryAiPrime[z]`**

gives the derivative Ai'(z) of the Airy function AiryAi.

**`AiryAiPrime[0] = -1/(3^(1/3) Gamma[1/3]), AiryAiPrime[+Infinity] = 0. Real`**

<details>
<summary>Notes</summary>

and complex inputs evaluate numerically at machine or arbitrary (MPFR) precision; D\[AiryAiPrime\[z\], z\] = z AiryAi\[z\]. Listable.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= AiryAiPrime[1.]
Out[1]= -0.159147
```

The exact value at the origin

```mathematica
In[2]:= AiryAiPrime[0]
Out[2]= -1/(3^(1/3) Gamma[1/3])
```

```mathematica
In[3]:= N[AiryAiPrime[0], 40]
Out[3]= -0.2588194037928067984051835601892039634791

In[4]:= AiryAiPrime[Infinity]
Out[4]= 0
```

Oscillates on the left, decays on the right

```mathematica
In[5]:= AiryAiPrime[{-2., 0., 2.}]
Out[5]= {0.618259, -0.258819, -0.0530904}
```

The Airy equation

```mathematica
In[6]:= D[AiryAiPrime[z], z]
Out[6]= z AiryAi[z]
```

Complex arguments

```mathematica
In[7]:= AiryAiPrime[1.0 + 1.0 I]
Out[7]= -0.130628 + 0.163068*I
```

```mathematica
In[8]:= Series[AiryAiPrime[x], {x, 0, 3}] // N
Out[8]= -0.258819 + 0.177514 x^2 - 0.0862731 x^3 + O[x]^4
```

The Wronskian is 1/Pi everywhere

```mathematica
In[9]:= AiryAi[1.3] AiryBiPrime[1.3] - AiryAiPrime[1.3] AiryBi[1.3]
Out[9]= 0.31831
```

```mathematica
In[10]:= N[1/Pi]
Out[10]= 0.31831
```

Where AiryAi has its largest value

```mathematica
In[11]:= FindRoot[AiryAiPrime[x], {x, -1}]
Out[11]= {x -> -1.01879}
```

The derivative grows by the integral of x AiryAi[x]

```mathematica
In[12]:= {NIntegrate[x AiryAi[x], {x, 0, 1}], AiryAiPrime[1.] - AiryAiPrime[0.]}
Out[12]= {0.099672, 0.099672}
```

## Algorithm

Mathilda -- the Airy function Ai.

```text
  AiryAi[z]   Airy function Ai(z), the solution of  y'' = z y  that tends to
              zero as z -> +Infinity along the real axis. Ai is an *entire*
              function of z (no branch cuts).
```

Evaluation is layered so each kind of argument takes the most accurate and cheapest route:

```text
  exact special values   ->  AiryAi[0] = 1/(3^(2/3) Gamma[2/3]),
                             AiryAi[+-Infinity] = 0
  machine real/complex   ->  the raw-double kernel (sf_machine_bessel.c, shared
                             with ND and Compile[]); where it declines (past
                             the double range, x < -1.4e10) arb at 53 bits
  arbitrary real/complex ->  arb (flint_num_airy_*: phase-guarded ladder)
  arb declined / no FLINT ->  the unified complex-MPFR core below
  everything else        ->  stays symbolic (return NULL)
```

The unified core `airy_ai_core` evaluates Ai(z) and Ai'(z) together in a file-local complex-MPFR toolkit (`acx`, pairs of mpfr_t -- no MPC library is available; this mirrors the `ecx`/`pcx`/`gcx` toolkits in erf.c/polylog.c/ gamma.c). It routes between two algorithms on r = |z| and the requested output precision P:

```text
  - Maclaurin series (small/moderate |z|). From Ai'' = z Ai the Taylor
    coefficients satisfy a_0 = Ai(0), a_1 = Ai'(0), a_2 = 0 and
    a_n = a_{n-3} / (n (n-1)) for n >= 3. The partial sums reach magnitude
    ~exp((2/3) r^{3/2}) before cancelling for complex / negative arguments,
    so the core adds  (2/3) r^{3/2} / ln2  guard bits to absorb that exactly.

  - Asymptotic series (large |z|), DLMF 9.7.5/9.7.6. With zeta = (2/3) z^{3/2}
        Ai(z)  ~ exp(-zeta)/(2 sqrt(pi) z^{1/4}) Sum (-1)^k u_k / zeta^k,
        Ai'(z) ~ -z^{1/4} exp(-zeta)/(2 sqrt(pi)) Sum (-1)^k v_k / zeta^k,
    summed to the optimal (smallest-term) truncation. The single series is
    accurate for |arg z| <= 2 pi / 3; closer to the negative real axis
    (2 pi / 3 < |arg z| <= pi) the core uses the connection relation
    (DLMF 9.2.12)
        Ai(z) = -[ w Ai(w z) + conj(w) Ai(conj(w) z)],  w = e^{2 pi i / 3},
    which maps the argument into two points with |arg| <= 2 pi / 3 where the
    direct series is accurate; the oscillation on the negative real axis then
    emerges naturally from the sum of the two rotated evaluations.
```

D[AiryAi[z], z] = AiryAiPrime[z] (see calculus/deriv.c); the Maclaurin series at 0 is produced by the generic Taylor-via-D path once AiryAi[0] / AiryAiPrime[0] have closed-form values.

AiryAiPrime[z] = Ai'(z) is a full numeric evaluator in its own right: because

```text
`airy_ai_core` returns Ai(z) and Ai'(z) together, AiryAiPrime reuses the very
```

same Maclaurin / asymptotic / connection machinery and simply selects the derivative component. Its exact values are AiryAiPrime[0] = -1/(3^(1/3) Gamma[1/3]) and AiryAiPrime[+Infinity] = 0; at -Infinity Ai' has no limit (oscillation with growing ~|z|^(1/4) amplitude) and is left unevaluated.

Attributes (both heads): Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_airyaiprime` computes `Ai'(z)`, the derivative of the Airy
function. It shares the one numeric engine, `airy_ai_core`, with `AiryAi`: the core
returns `Ai(z)` and `Ai'(z)` together, and the `prime` flag selects the derivative
component. The dispatch (`airyaiprime_one_arg`) is:

1. **Exact special values.** `AiryAiPrime[0] = -1/(3^(1/3) Gamma[1/3])` (built as an
   exact expression and evaluated); `AiryAiPrime[Infinity] = 0` (the recessive
   solution's derivative decays). `-Infinity` is deliberately left unevaluated
   because `Ai'` oscillates there with growing amplitude and has no limit, unlike
   `AiryAi`; `Indeterminate` maps to `Indeterminate`.
2. **Numeric evaluation (`USE_MPFR`).** A machine `Real` evaluates at 53 bits, an
   `EXPR_MPFR` at its own precision, and a `Complex` with an inexact part at the
   working precision implied by its parts. `airy_ai_core` picks a Maclaurin series
   for small `|z|`, the asymptotic expansion for large `|z|`, and the DLMF 9.2.12
   connection relation near the negative real axis; `Ai'` is assembled as
   `-z^{1/4} exp(-zeta)/(2 sqrt(pi)) · sumAp`.
3. Otherwise it returns `NULL` and stays symbolic (`AiryAiPrime[2]`,
   `AiryAiPrime[x]`), with the Maclaurin series produced by the generic
   Taylor-via-`D` path and `D[AiryAiPrime[z], z] = z AiryAi[z]` (the Airy equation)
   in `calculus/deriv.c`.

**Data structures.** An internal `acx` arbitrary-precision complex type (a pair of
`mpfr_t`) for the core; exact special values are ordinary `Expr` trees. The machine
real path has its own `double` kernel, `sf_machine_airy_ai_prime`, registered as a
unary (`REG_U`) ND kernel, so a packed or visible real `NDArray` runs element-wise
through it.

**Complexity / limits.** `O(1)` per element (the series/asymptotic term count is
bounded by the target precision). Attributes are `Listable | NumericFunction |
Protected`, and the head lowers in `Compile[]` at scalar and rank-1 real shapes
(`CompileDiagnostics` reports `Compiled -> True`). `-Infinity` is the one real
argument left unevaluated by design.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 9 (Airy and Related Functions), §9.2 (defining equation and values) and §9.7 (asymptotic expansions).
- Source: [`src/special_functions/airyai.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/airyai.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)

## Notes & additional examples

### Notes

`AiryAiPrime[z]` is the derivative `Ai'(z)` of the Airy function `AiryAi`. Its value at the origin is `-1/(3^(1/3) Gamma[1/3])`, and differentiating once more gives the Airy equation in the form `D[AiryAiPrime[z], z] == z AiryAi[z]`.

- Exact arguments other than 0 and `Infinity` stay symbolic. Use `N[..., n]` for `n` digits.
- `AiryAiPrime[-Infinity]` stays unevaluated: the function oscillates there with growing amplitude and has no limit.
- The function threads over lists.
- See also: `AiryAi`, `AiryBiPrime`, `AiryAiPrimeZero`.
