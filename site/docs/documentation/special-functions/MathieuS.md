# MathieuS

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MathieuS[a, q, z]`**

gives the odd Mathieu function with characteristic value a and parameter q.

**`Sum[c_k Sin[(nu + 2 k) z], k]`**

with the coefficients of MathieuC (so MathieuC +

**`D[MathieuS[a, q, z], z] = MathieuSPrime[a, q, z]; Series follows. Listable.`**

<details>
<summary>Notes</summary>

It is the odd solution of y'' + (a - 2 q Cos\[2 z\]) y = 0, in the Floquet form I MathieuS is the Floquet solution): Sum\[c\_k^2\] = 1, Re(c\_0) \> 0. At a = b\_n (integer nu, odd type) it is se\_n with the DLMF normalization; at a = a\_n it is identically 0 (the limit; no periodic odd solution exists). Exact values: MathieuS\[a, 0, z\] = Sin\[Sqrt\[a\] z\], MathieuS\[a, q, 0\] = 0; odd in z. Evaluates numerically for all complex a, q, z at machine or arbitrary precision (the result tracks the input precision); a shared machine kernel drives the scalar, packed/NDArray and Compile\[\] surfaces.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A machine-precision value

```mathematica
In[1]:= MathieuS[2, 1, 3.2]
Out[1]= -0.768098
```

30 digits from a 30-digit argument

```mathematica
In[2]:= MathieuS[2, 1, 3.2`30]
Out[2]= -0.768098288875899150888476016017
```

The q = 0 closed form

```mathematica
In[3]:= MathieuS[a, 0, z]
Out[3]= Sin[Sqrt[a] z]
```

Odd in z

```mathematica
In[4]:= MathieuS[2, 1, -x]
Out[4]= -MathieuS[2, 1, x]
```

At b_2(1) this is se_2 with the DLMF normalisation

```mathematica
In[5]:= MathieuS[MathieuCharacteristicB[2, 1.], 1., 0.5]
Out[5]= 0.763792
```

At an even characteristic value there is no periodic odd solution, and the Floquet limit 0 is returned

```mathematica
In[6]:= MathieuS[MathieuCharacteristicA[2, 1.], 1., 0.5]
Out[6]= 0.0
```

A Taylor series from the differential equation

```mathematica
In[7]:= Series[MathieuS[3, 2, x], {x, 0, 5}]
Out[7]= MathieuSPrime[3, 2, 0] x + 1/6 MathieuSPrime[3, 2, 0] x^3 - 47/120 MathieuSPrime[3, 2, 0] x^5 + O[x]^6
```

The Wronskian of the even and odd solutions is constant

```mathematica
In[8]:= Table[MathieuC[2., 1., z] MathieuSPrime[2., 1., z] - MathieuCPrime[2., 1., z] MathieuS[2., 1., z], {z, {0.4, 1.1, 2.5}}]
Out[8]= {0.630971, 0.630971, 0.630971}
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

**Algorithm.** `builtin_mathieus` is `mathieu_builtin(res, "MathieuS", 1, 0)`, the driver shared by all four Mathieu heads. It tries, in order: `mathieu_ndarray` for a packed/`NDArray` `z` with constant machine `a`, `q`; `mathieu_exact` (the `q = 0` closed forms and the parity rule on a superficially negative `z`); then, for inexact numeric arguments, the machine helper `sf_machine_mathieu_fn` when the lowest input precision is at most 53 bits, else the arb kernel `flint_num_mathieu` -> `mathieu_acb`. The value is the sine Floquet sum `Sum[c_k Sin[(nu + 2k) z]]`. A plan per `(a, q)` (`build_plan`) finds the characteristic exponent `nu` from Hill's determinant (`mth_hill_cos`, or `mth_monodromy_cos` by RK4 when Hill's determinant cancels at large `q`), picks the representative with `pick_nu`, refines it by Newton on the continued-fraction consistency function (`consistency_g`), finds the dominant coefficient by inverse iteration (`dominant_index`), and builds the coefficients from two Miller sweeps glued there (`glue_coefficients`; `glue_integer` when `nu` is an integer, i.e. `a` is a characteristic value). Generic `nu` is normalised to `Sum[c_k^2] = 1`; an integer `nu` takes the DLMF normalisation. `eval_plan` sums the series by Horner in `E^(2 I z)` (a single real pass on the real stable path); the odd functions use `taylor_eval` for small `|z|`. When the machine plan declines (Floquet-sum cancellation, a degenerate normalisation), the 53-bit ball kernel answers and is demoted to a machine number.

**Data structures.** `MathieuPlan` holds `a`, `q`, `nu`, the dominant index `m` and the coefficient window `c_{lo .. lo+n-1}` (to about `1e-300`), with flags for the real hot path and for purely imaginary normalised values. Plans live in a two-slot thread-local cache `g_plans[2]` keyed on the bit patterns of `(Re a, Im a, Re q, Im q)` (`key_of` / `get_plan`), so a sweep over `z` at fixed `(a, q)` builds one plan. The arb kernel (`mathieu_arb.c`) runs the same steps on `acb` balls, with a per-index precision profile (`profile_build`) and Clenshaw/Miller recurrences evaluated on midpoints with an a-priori error bound.

**Complexity / limits.** A new `(a, q)` plan costs tens of microseconds; each further `z` is one short sum (about 80 ns real, 200 ns complex). Packed and `NDArray` `z` loop over `sf_machine_mathieu_fn` directly, and `Compile[]` lowers the head at scalar and rank-1 shapes through the same helper, so the scalar, buffer and compiled answers agree bit for bit. All-exact numeric arguments stay unevaluated. Far from the real axis the arb kernel switches to a Bessel-series continuation (`far_plan` / `far_eval`); beyond `|Im z|` of about 2048 the call declines. In instability bands or for complex `a`, `q` the analytic normalisation `Sum[c_k^2] = 1` fixes the function only up to that convention.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [MathieuSPrime](../../special-functions/MathieuSPrime/), [MathieuC](../../special-functions/MathieuC/)

- NIST Digital Library of Mathematical Functions, ch. 28 (Mathieu functions and Hill's equation).
- Source: [`src/special_functions/mathieu.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/mathieu.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_mathieu.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mathieu.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

- `MathieuS[a, q, z]` is the odd solution `Sum[c_k Sin[(nu + 2k) z]]`. It uses the same coefficients and exponent as `MathieuC`, so `MathieuC + I MathieuS` is the Floquet solution.
- At `a = b_n(q)` the value is `se_n` (DLMF normalisation). At `a = a_n(q)` the value returned is `0`, the limit of the Floquet-normalised odd function.
- For small `|z|` the value is computed from the Taylor series of the equation, so it stays relatively accurate as `z -> 0`.
- Exact rules: `q = 0` gives `Sin[Sqrt[a] z]`, and `z = 0` gives `0`.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
