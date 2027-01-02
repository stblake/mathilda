# StieltjesGamma

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StieltjesGamma[n]`**

gives the n-th Stieltjes constant gamma\_n, the Laurent coefficients of Zeta about s = 1.

**`StieltjesGamma[n, a]`**

gives the generalized constant gamma\_n(a), the same for Zeta\[s, a\].

**`StieltjesGamma[0]`**

is EulerGamma and StieltjesGamma\[n, 1\] is StieltjesGamma\[n\];

<details>
<summary>Notes</summary>

other exact calls stay symbolic and appear in Series expansions of Zeta. An inexact a, or N, evaluates numerically at any precision. n must be a non-negative machine integer (StieltjesGamma::intnm). Listable, NHoldFirst.

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= StieltjesGamma[0]
Out[1]= EulerGamma

In[2]:= N[StieltjesGamma[3]]
Out[2]= 0.00205383
```

### Applications (4)

```mathematica
In[3]:= StieltjesGamma[0]
Out[3]= EulerGamma

In[4]:= StieltjesGamma[3]
Out[4]= StieltjesGamma[3]

In[5]:= N[StieltjesGamma[0], 40]
Out[5]= 0.5772156649015328606065120900824024310422

In[6]:= Series[Zeta[s], {s, 1, 2}]
Out[6]= 1/(s - 1) + EulerGamma - StieltjesGamma[1] (s - 1) + 1/2 StieltjesGamma[2] (s - 1)^2 + O[s - 1]^3
```

## Algorithm

Mathilda -- StieltjesGamma, the Stieltjes constants gamma_n and their generalisation gamma_n(a).

```text
  StieltjesGamma[n] = gamma_n, the coefficients of the Laurent expansion
  of the Riemann zeta function about s = 1:

    zeta(s) = 1/(s-1) + Sum_{n>=0} ((-1)^n / n!) gamma_n (s-1)^n,

  and StieltjesGamma[n, a] = gamma_n(a), the same coefficients for the
  Hurwitz zeta function zeta(s, a).
```

gamma_0 is EulerGamma. The higher constants have no elementary closed form, so an exact call stays symbolic, apart from StieltjesGamma[0] -> EulerGamma and StieltjesGamma[n, 1] -> StieltjesGamma[n]. It is the natural output of Series[Zeta[x], {x, 1, n}] (and the Taylor expansion of Zeta about 0).

Numerically (an inexact a, or N[...]) both forms come from arb's acb_dirichlet_stieltjes through flint_num_stieltjes; a at 0 or a negative integer, where zeta(s, a) has no Laurent expansion about s = 1, gives ComplexInfinity. The order n must be a non-negative machine integer (StieltjesGamma::intnm otherwise, as in the reference).

Attributes: Listable, NHoldFirst, Protected. NHoldFirst keeps N from turning the order into a real; numeric_stieltjes_n is N's route to the value.

## Implementation notes

**Algorithm.** `builtin_stieltjesgamma` represents the Stieltjes constants
`StieltjesGamma[n] = gamma_n`, the coefficients of the Laurent expansion of the
Riemann zeta function about `s = 1`:
`zeta(s) = 1/(s-1) + Sum_{n>=0} ((-1)^n/n!) gamma_n (s-1)^n`. It is deliberately
**inert**: the only reduction is `StieltjesGamma[0] -> EulerGamma`; every other
order (and all generic symbolic behaviour) is left to the evaluator. It is the
natural output of `Series[Zeta[x], {x, 1, n}]`. The module owns only the symbol's
identity and the `n = 0` reduction; the docstring lives in `info.c`.

**Data structures.** `Expr` only — there is no numeric backend. No ND kernel and
not on `pack.c`'s `AWARE` list; `Compile[]` does not lower it
(`CompileDiagnostics` reports `Compiled -> False`). Attributes: `Listable`,
`Protected` (notably **not** `NumericFunction` — the higher constants have no
numeric evaluation here).

**Complexity / limits.** `O(1)` symbolic reduction. The higher Stieltjes
constants (`n >= 1`) have no elementary closed form and are not evaluated
numerically; they stay symbolic.

**Attributes:** `Listable`, `NHoldFirst`, `Protected`.

## References

**See also:** [Zeta](../../special-functions/Zeta/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [Series](../../power-series/Series/), [N](../../arithmetic/N/), [NDArray](../../linear-algebra/NDArray/)

- DLMF §25.2.4 — the Stieltjes constants in the Laurent expansion of zeta about s = 1.
- Source: [`src/special_functions/stieltjesgamma.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/stieltjesgamma.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_flint_bridge.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_bridge.c)
- Tests: [`tests/test_limit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_limit.c)

## Notes & additional examples

### Notes

`StieltjesGamma[n]` denotes the `n`-th Stieltjes constant γ_n, defined by the
Laurent expansion `Zeta[s] = 1/(s - 1) + Sum[(-1)^n/n! γ_n (s - 1)^n]` about the
pole at `s = 1`. `StieltjesGamma[0]` is `EulerGamma`; the higher constants are
inert symbols that appear, with the correct `(-1)^n/n!` factors, in the `Series`
expansion of `Zeta` at `s = 1`. It is `Listable`.
