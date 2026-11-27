# MathieuCPrime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MathieuCPrime[a, q, z]`**

gives the derivative with respect to z of the even Mathieu function

**`MathieuC[a, q, z]. D[MathieuCPrime[a, q, z], z] = (2 q Cos[2 z] - a)`**

**`MathieuC[a, q, z]. Exact values: MathieuCPrime[a, q, 0] = 0,`**

**`MathieuCPrime[a, 0, z] = -Sqrt[a] Sin[Sqrt[a] z]; odd in z. Numerics as for`**

<details>
<summary>Notes</summary>

MathieuC (machine, arbitrary precision, packed/NDArray, Compile\[\]). Listable.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A machine-precision value

```mathematica
In[1]:= MathieuCPrime[2, 1, 3.2]
Out[1]= 0.335938
```

A central difference of MathieuC agrees

```mathematica
In[2]:= (MathieuC[2, 1, 3.2`30 + 10^-10] - MathieuC[2, 1, 3.2`30 - 10^-10])/(2 10^-10)
Out[2]= 0.335937841143378546708573647174
```

25 digits

```mathematica
In[3]:= N[MathieuCPrime[2, 1, 1/3], 25]
Out[3]= -0.05700941867528152952891142
```

The q = 0 closed form

```mathematica
In[4]:= MathieuCPrime[a, 0, z]
Out[4]= -Sqrt[a] Sin[Sqrt[a] z]
```

The derivative of an even function vanishes at 0

```mathematica
In[5]:= MathieuCPrime[a, q, 0]
Out[5]= 0
```

Odd in z

```mathematica
In[6]:= MathieuCPrime[2, 1, -x]
Out[6]= -MathieuCPrime[2, 1, x]
```

The Mathieu equation

```mathematica
In[7]:= D[MathieuCPrime[a, q, x], x]
Out[7]= (-a + 2 q Cos[2 x]) MathieuC[a, q, x]
```

Integrates back to MathieuC

```mathematica
In[8]:= Integrate[MathieuCPrime[a, q, x], x]
Out[8]= MathieuC[a, q, x]
```

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| BesselJ[0, .] over 10^6 | 3.46e+03 s | 1.74e+03 s | 53 s |
| Zeta over 10^6 | 8.17 s | 4.31e+03 s | 5.7 s |
| AiryAi over 10^6 | 3.14 s | 107 s | 58.9 s |
| PolyGamma[0, .] over 10^6 | 1.55 s | 151 s | 8.19 s |
| Gamma over 10^6 | 1.16 s | 1.35 s | 7.34 s |
| Erf over 10^6 | 0.968 s | 1.23 s | 7.43 s |

## Implementation notes

**Algorithm.** `builtin_mathieucprime` is `mathieu_builtin(res, "MathieuCPrime", 0, 1)`, the driver shared by all four Mathieu heads. It tries, in order: `mathieu_ndarray` for a packed/`NDArray` `z` with constant machine `a`, `q`; `mathieu_exact` (the `q = 0` closed forms and the parity rule on a superficially negative `z`); then, for inexact numeric arguments, the machine helper `sf_machine_mathieu_fn` when the lowest input precision is at most 53 bits, else the arb kernel `flint_num_mathieu` -> `mathieu_acb`. The value is the `z`-derivative of the cosine Floquet sum `Sum[c_k Cos[(nu + 2k) z]]`. A plan per `(a, q)` (`build_plan`) finds the characteristic exponent `nu` from Hill's determinant (`mth_hill_cos`, or `mth_monodromy_cos` by RK4 when Hill's determinant cancels at large `q`), picks the representative with `pick_nu`, refines it by Newton on the continued-fraction consistency function (`consistency_g`), finds the dominant coefficient by inverse iteration (`dominant_index`), and builds the coefficients from two Miller sweeps glued there (`glue_coefficients`; `glue_integer` when `nu` is an integer, i.e. `a` is a characteristic value). Generic `nu` is normalised to `Sum[c_k^2] = 1`; an integer `nu` takes the DLMF normalisation. `eval_plan` sums the series by Horner in `E^(2 I z)` (a single real pass on the real stable path); the odd functions use `taylor_eval` for small `|z|`. When the machine plan declines (Floquet-sum cancellation, a degenerate normalisation), the 53-bit ball kernel answers and is demoted to a machine number.

**Data structures.** `MathieuPlan` holds `a`, `q`, `nu`, the dominant index `m` and the coefficient window `c_{lo .. lo+n-1}` (to about `1e-300`), with flags for the real hot path and for purely imaginary normalised values. Plans live in a two-slot thread-local cache `g_plans[2]` keyed on the bit patterns of `(Re a, Im a, Re q, Im q)` (`key_of` / `get_plan`), so a sweep over `z` at fixed `(a, q)` builds one plan. The arb kernel (`mathieu_arb.c`) runs the same steps on `acb` balls, with a per-index precision profile (`profile_build`) and Clenshaw/Miller recurrences evaluated on midpoints with an a-priori error bound.

**Complexity / limits.** A new `(a, q)` plan costs tens of microseconds; each further `z` is one short sum (about 80 ns real, 200 ns complex). Packed and `NDArray` `z` loop over `sf_machine_mathieu_fn` directly, and `Compile[]` lowers the head at scalar and rank-1 shapes through the same helper, so the scalar, buffer and compiled answers agree bit for bit. All-exact numeric arguments stay unevaluated. Far from the real axis the arb kernel switches to a Bessel-series continuation (`far_plan` / `far_eval`); beyond `|Im z|` of about 2048 the call declines. In instability bands or for complex `a`, `q` the analytic normalisation `Sum[c_k^2] = 1` fixes the function only up to that convention.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [MathieuC](../../special-functions/MathieuC/), [MathieuCharacteristicA](../../special-functions/MathieuCharacteristicA/), [Cos](../../elementary-functions/Cos/), [N](../../arithmetic/N/), [$MaxNumber](../../expression-information/$MaxNumber/), [Check](../../control-flow/Check/), [Quiet](../../control-flow/Quiet/), [MathieuCharacteristicB](../../special-functions/MathieuCharacteristicB/)

- NIST Digital Library of Mathematical Functions, ch. 28 (Mathieu functions and Hill's equation).
- Source: [`src/special_functions/mathieu.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/mathieu.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_mathieu.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mathieu.c)

## Notes & additional examples

### Notes

- `MathieuCPrime[a, q, z]` is the `z`-derivative of `MathieuC[a, q, z]`, with the same coefficients, exponent and normalisation.
- `D[MathieuCPrime[a, q, x], x]` is `(-a + 2 q Cos[2 x]) MathieuC[a, q, x]`, so every higher derivative closes in `MathieuC` and `MathieuCPrime`. Derivatives in `a` and `q` stay inert.
- Exact rules: `q = 0` gives `-Sqrt[a] Sin[Sqrt[a] z]`, `z = 0` gives `0`, and a superficially negative `z` flips the sign.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
