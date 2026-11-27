# MathieuC

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MathieuC[a, q, z]`**

gives the even Mathieu function with characteristic value a and parameter q.

**`Sum[c_k Cos[(nu + 2 k) z], k], nu the characteristic exponent, normalized by`**

**`Sum[c_k^2] = 1 with Re(c_0) > 0 (analytic in a and q); at a characteristic`**

**`D[MathieuC[a, q, z], z] = MathieuCPrime[a, q, z]; Series follows. Listable.`**

<details>
<summary>Notes</summary>

It is the even solution of y'' + (a - 2 q Cos\[2 z\]) y = 0, in the Floquet form value (integer nu) the DLMF normalization Integrate\[ce^2, {z, 0, 2 Pi}\] = Pi. Exact values: MathieuC\[a, 0, z\] = Cos\[Sqrt\[a\] z\], MathieuC\[0, 0, z\] = 1/Sqrt\[2\]; even in z. Evaluates numerically for all complex a, q, z at machine or arbitrary precision (the result tracks the input precision); a shared machine kernel drives the scalar, packed/NDArray and Compile\[\] surfaces.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A machine-precision value

```mathematica
In[1]:= MathieuC[2, 1, 3.2]
Out[1]= -0.899531
```

Arbitrary precision follows the precision of the input

```mathematica
In[2]:= MathieuC[2, 1, 3.2`20]
Out[2]= -0.89953116344146128308
```

Exact arguments stay symbolic until N is applied

```mathematica
In[3]:= N[MathieuC[2, 1, 37/10], 30]
Out[3]= -0.706747341303767270467605040364
```

At q = 0 the equation is y'' + a y = 0

```mathematica
In[4]:= MathieuC[a, 0, z]
Out[4]= Cos[Sqrt[a] z]
```

Even in z

```mathematica
In[5]:= MathieuC[2, 1, -x]
Out[5]= MathieuC[2, 1, x]
```

At a characteristic value this is ce_2 with the DLMF normalisation

```mathematica
In[6]:= MathieuC[MathieuCharacteristicA[2, 1.], 1., 0.5]
Out[6]= 0.760768
```

Threads over a list of points

```mathematica
In[7]:= MathieuC[2., 1., {0., 0.5, 1.}]
Out[7]= {1.18244, 1.15872, 0.857773}
```

Complex argument

```mathematica
In[8]:= MathieuC[1.5, 2., 0.3 + 0.2 I]
Out[8]= 1.20216 + 0.163598*I
```

The second derivative closes through the Mathieu equation

```mathematica
In[9]:= D[MathieuC[a, q, x], {x, 2}]
Out[9]= (-a + 2 q Cos[2 x]) MathieuC[a, q, x]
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

**Algorithm.** `builtin_mathieuc` is `mathieu_builtin(res, "MathieuC", 0, 0)`, the driver shared by all four Mathieu heads. It tries, in order: `mathieu_ndarray` for a packed/`NDArray` `z` with constant machine `a`, `q`; `mathieu_exact` (the `q = 0` closed forms and the parity rule on a superficially negative `z`); then, for inexact numeric arguments, the machine helper `sf_machine_mathieu_fn` when the lowest input precision is at most 53 bits, else the arb kernel `flint_num_mathieu` -> `mathieu_acb`. The value is the cosine Floquet sum `Sum[c_k Cos[(nu + 2k) z]]`. A plan per `(a, q)` (`build_plan`) finds the characteristic exponent `nu` from Hill's determinant (`mth_hill_cos`, or `mth_monodromy_cos` by RK4 when Hill's determinant cancels at large `q`), picks the representative with `pick_nu`, refines it by Newton on the continued-fraction consistency function (`consistency_g`), finds the dominant coefficient by inverse iteration (`dominant_index`), and builds the coefficients from two Miller sweeps glued there (`glue_coefficients`; `glue_integer` when `nu` is an integer, i.e. `a` is a characteristic value). Generic `nu` is normalised to `Sum[c_k^2] = 1`; an integer `nu` takes the DLMF normalisation. `eval_plan` sums the series by Horner in `E^(2 I z)` (a single real pass on the real stable path); the odd functions use `taylor_eval` for small `|z|`. When the machine plan declines (Floquet-sum cancellation, a degenerate normalisation), the 53-bit ball kernel answers and is demoted to a machine number.

**Data structures.** `MathieuPlan` holds `a`, `q`, `nu`, the dominant index `m` and the coefficient window `c_{lo .. lo+n-1}` (to about `1e-300`), with flags for the real hot path and for purely imaginary normalised values. Plans live in a two-slot thread-local cache `g_plans[2]` keyed on the bit patterns of `(Re a, Im a, Re q, Im q)` (`key_of` / `get_plan`), so a sweep over `z` at fixed `(a, q)` builds one plan. The arb kernel (`mathieu_arb.c`) runs the same steps on `acb` balls, with a per-index precision profile (`profile_build`) and Clenshaw/Miller recurrences evaluated on midpoints with an a-priori error bound.

**Complexity / limits.** A new `(a, q)` plan costs tens of microseconds; each further `z` is one short sum (about 80 ns real, 200 ns complex). Packed and `NDArray` `z` loop over `sf_machine_mathieu_fn` directly, and `Compile[]` lowers the head at scalar and rank-1 shapes through the same helper, so the scalar, buffer and compiled answers agree bit for bit. All-exact numeric arguments stay unevaluated. Far from the real axis the arb kernel switches to a Bessel-series continuation (`far_plan` / `far_eval`); beyond `|Im z|` of about 2048 the call declines. In instability bands or for complex `a`, `q` the analytic normalisation `Sum[c_k^2] = 1` fixes the function only up to that convention.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [MathieuCPrime](../../special-functions/MathieuCPrime/), [MathieuCharacteristicA](../../special-functions/MathieuCharacteristicA/), [Cos](../../elementary-functions/Cos/), [N](../../arithmetic/N/), [$MaxNumber](../../expression-information/$MaxNumber/), [Check](../../control-flow/Check/), [Quiet](../../control-flow/Quiet/), [MathieuCharacteristicB](../../special-functions/MathieuCharacteristicB/)

- NIST Digital Library of Mathematical Functions, ch. 28 (Mathieu functions and Hill's equation).
- Source: [`src/special_functions/mathieu.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/mathieu.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_mathieu.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mathieu.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

- `MathieuC[a, q, z]` is the even solution of `y'' + (a - 2 q Cos[2 z]) y = 0`, written as the Floquet sum `Sum[c_k Cos[(nu + 2k) z]]`. For a generic exponent `nu` the coefficients are normalised by `Sum[c_k^2] = 1`; at a characteristic value `a = a_r(q)` the function is `ce_r` with DLMF's normalisation and sign.
- At an odd characteristic value `a = b_n(q)` there is no periodic even solution, and the value returned is `0.` (the Floquet limit).
- Exact rules: `q = 0` gives `Cos[Sqrt[a] z]` (and `1/Sqrt[2]` for `a = q = 0`); a superficially negative `z` is flipped. All-exact numeric input otherwise stays unevaluated.
- One machine helper serves the scalar path, packed/`NDArray` buffers in `z`, and `Compile[]`, so all of them give the same answer.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
