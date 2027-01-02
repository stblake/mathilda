# LogIntegral

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LogIntegral[z]`**

The logarithmic integral li(z), the principal value of Integral\_0^z dt/Log\[t\], equal to ExpIntegralEi\[Log\[z\]\], with a branch cut on (-Infinity, 1). LogIntegral\[0\] = 0 (also for 0.), LogIntegral\[1\] = -Infinity, LogIntegral\[Infinity\] = Infinity; LogIntegral\[ComplexInfinity\] stays unevaluated. Real and complex arguments evaluate at machine or arbitrary precision; packed arrays, NDArray and Compile share the machine kernel. D\[LogIntegral\[z\], z\] = 1/Log\[z\]. Listable, NumericFunction.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= LogIntegral[2.]
Out[1]= 1.04516
```

The same function in another variable

```mathematica
In[2]:= ExpIntegralEi[Log[2.]]
Out[2]= 1.04516
```

```mathematica
In[3]:= N[LogIntegral[2], 40]
Out[3]= 1.045163780117492784844588889194613136523

In[4]:= {LogIntegral[0], LogIntegral[1], LogIntegral[Infinity]}
Out[4]= {0, -Infinity, Infinity}

In[5]:= LogIntegral[{0.5, 2., 10.}]
Out[5]= {-0.378671, 1.04516, 6.1656}
```

Complex arguments

```mathematica
In[6]:= LogIntegral[1. + I]
Out[6]= 0.613912 + 2.05958*I
```

```mathematica
In[7]:= D[LogIntegral[z], z]
Out[7]= 1/Log[z]

In[8]:= Integrate[1/Log[x], x]
Out[8]= LogIntegral[x]

In[9]:= {NIntegrate[1/Log[x], {x, 2, 10}], LogIntegral[10.] - LogIntegral[2.]}
Out[9]= {5.12044, 5.12044}
```

Its only zero above 1, the Ramanujan-Soldner constant

```mathematica
In[10]:= FindRoot[LogIntegral[x], {x, 1.5}]
Out[10]= {x -> 1.45137}
```

A count of primes, this function, and the cruder estimate x/Log[x]

```mathematica
In[11]:= {PrimePi[10^6], LogIntegral[10.^6], 10.^6/Log[10.^6]}
Out[11]= {78498, 78627.5, 72382.4}
```

```mathematica
In[12]:= N[LogIntegral[10^6], 30]
Out[12]= 78627.5491594621819198629107479
```

## Options & behaviour

Arbitrary-precision arguments below machine precision keep their precision (LogIntegral[2.`10] has precision 10).

## Algorithm

Mathilda -- the logarithmic integral li.

```text
  LogIntegral[z]   li(z) = PV Int_0^z dt / ln t
```

li has a branch cut along (-Infinity, +1); the principal value is taken on the cut. The implementation rests on the identity

```text
  li(z) = Ei(Log z),
```

where Ei is ExpIntegralEi and Log is the principal logarithm. This lets us reuse ExpIntegralEi's fully-tested numeric stack (mpfr_eint / the real and complex convergent series with cancellation guard bits) without duplicating any of it, and the principal Log automatically supplies the +-i Pi jump that places the branch cut on (-Infinity, +1).

Evaluation is layered so each kind of argument takes the cheapest route:

```text
  exact special values     ->  0, -Infinity, Infinity, Indeterminate
  machine real / complex z ->  the double kernels sf_machine_li(_c)
                               (sf_machine_expint.c, shared with NDArray
                               and Compile[]), no expression is built
  arbitrary-precision z    ->  evaluate ExpIntegralEi[Log[z]]
  everything else           ->  stays symbolic (return NULL)
```

Exact non-special numbers (e.g. LogIntegral[2], LogIntegral[1/2]) stay symbolic, matching the Wolfram Language; only inexact input or an explicit N[...] (which rewrites the argument to an MPFR number) evaluates numerically.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_logintegral` evaluates `li(z)` through `li(z) = Ei(Log[z])`.

1. Machine arguments go to compiled kernels: `sf_machine_li` for real numbers and `sf_machine_li_c` for complex ones. They decline at the pole `z = 1`.
2. Any other inexact argument builds `ExpIntegralEi[Log[z]]` and evaluates it, so arbitrary precision comes from `ExpIntegralEi`. If that does not give a number the call stays symbolic.
3. Exact values are `0 -> 0`, `1 -> -Infinity` and `Infinity -> Infinity`. `Indeterminate` gives `Indeterminate`. Other exact arguments stay symbolic.

For a negative real argument `Log` takes its principal value, and the result is complex. A call with the wrong number of arguments gives the message `LogIntegral::argx`.

**Data structures.** Doubles in (re, im) pairs on the machine path. Packed lists, `NDArray`s and `Compile[]` use the same machine kernel.

**Complexity / limits.** One exponential integral per value. `D` gives `1/Log[z]`, and `Integrate` returns this function for `1/Log[x]`. Attributes: `Listable`, `NumericFunction`, `Protected`.

- Exact special values: `LogIntegral[0] = 0`, `LogIntegral[1] = -Infinity`,
  `LogIntegral[Infinity] = Infinity`, `LogIntegral[Indeterminate] =
  Indeterminate`; `LogIntegral[ComplexInfinity]` stays unevaluated (the limit
  depends on the direction). An inexact zero is li(0) = 0 (v0.476:
  `LogIntegral[0.] = LogIntegral[-0.] = 0.`, `LogIntegral[0.`30] = 0.`, also in
  packed, `NDArray` and compiled code; it was `Indeterminate`).
- Exact non-special arguments stay symbolic (`LogIntegral[2]`,
  `LogIntegral[1/2]`); numeric values follow from a `Real`/MPFR argument or from
  `N`.
- Numeric evaluation (machine *and* arbitrary precision) routes through
  `ExpIntegralEi[Log[z]]`:
  - Real z > 1 (`Log z > 0`) → MPFR `mpfr_eint`, correctly rounded and fast even
    at very high precision: `LogIntegral[20.] = 9.9053`, `LogIntegral[2.] = 1.04516`,
    `N[LogIntegral[2], 50] = 1.0451637801174927848445888891946131365226155781512`.
  - Real 0 < z < 1 (`Log z < 0`) → the on-cut convergent series, returning a
    **real** principal value: `LogIntegral[0.5] = -0.378671`,
    `LogIntegral[1.2] = -0.933787`.
  - **Complex** (and real z < 0, whose principal `Log` is complex) → the complex
    series with guard bits, so machine-precision complex results are fully
    accurate, e.g. `LogIntegral[2. + I] = 1.41126 + 1.22471 I`,
    `N[Re[LogIntegral[2 + I]], 30] = 1.41125904201780100568439320706`.
- **Machine precision** (real and complex) no longer builds and evaluates
  `ExpIntegralEi[Log[z]]`: double kernels shared bit-for-bit with the packed/NDArray kernels and `Compile[]` (`src/special_functions/sf_machine_expint.c`; the scalar builtin calls the same function, so scalar == List == packed == NDArray == Compile). A decline (pole, overflow, an underflow to a subnormal) falls through to the MPFR path unchanged, and arbitrary precision is untouched. The real kernel evaluates
  Ei(log x) with e^(log x) replaced by x itself in the large-argument forms, so
  the rounding of log x is not amplified by an exponential; a real x < 0 returns
  the complex value directly. The rounding of log x would otherwise cost ~log x
  ulps (9 at x = 1e4) through the e^y in Ei(y); it is recovered as
  dy = (x − e^y)/x and added back as (x/y)·dy. Accuracy vs mpmath: median 0.4 ulp,
  max 1.9 ulp (real, off the zero μ = 1.4513); max 2.7 ulp (complex).
- Derivative: `D[LogIntegral[z], z] = 1/Log[z]` (chain rule applies, e.g.
  `D[LogIntegral[x^2], x] = (2 x)/Log[x^2]`); the Taylor series at a regular
  point follows from the generic `D`-based fallback.
- Wrong arity emits `LogIntegral::argx` and stays unevaluated.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [ExpIntegralEi](../../special-functions/ExpIntegralEi/), [Log](../../elementary-functions/Log/), [NDArray](../../linear-algebra/NDArray/), [Real](../../expression-information/Real/), [N](../../arithmetic/N/)

- NIST DLMF, §6.2 (definition of the logarithmic integral).
- Source: [`src/special_functions/logintegral.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/logintegral.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_analytic_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_analytic_review.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_cherry_li.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cherry_li.c)
- Tests: [`tests/test_cherry_sigma.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cherry_sigma.c)

## Notes & additional examples

### Notes

`LogIntegral[z]` is the logarithmic integral `li(z)`, the principal value of `Integrate[1/Log[t], {t, 0, z}]`, equal to `ExpIntegralEi[Log[z]]`. The integral from 2, often written `Li(x)`, is `LogIntegral[x] - LogIntegral[2]`.

- It has a logarithmic singularity at 1, where the value is `-Infinity`. In the complex plane the branch cut runs along the real axis from `-Infinity` to 1; on `0 < x < 1` the real principal value is returned.
- Exact arguments other than 0, 1 and `Infinity` stay symbolic. Use `N[..., n]` for `n` digits.
- By the prime number theorem `PrimePi[x]` is asymptotic to `LogIntegral[x]`.
- See also: `ExpIntegralEi`, `PrimePi`, `RiemannR`.
