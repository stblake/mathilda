# StruveL

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StruveL[nu, z]`**

**`StruveL[nu, 0] = 0 for nu > -1 and nu = -3/2, -5/2, ...; 2/Pi at nu = -1;`**

<details>
<summary>Notes</summary>

The modified Struve function L\_nu(z), the particular solution of z^2 y'' + z y' - (z^2 + nu^2) y = 4 (z/2)^(nu+1)/(Sqrt\[Pi\] Gamma\[nu+1/2\]); L\_nu(z) = (z/2)^(nu+1) Sum\_k (z/2)^(2k)/(Gamma\[k+3/2\] Gamma\[k+nu+3/2\]). ComplexInfinity for other nu \< -1. A half-odd-integer order reduces to Sinh, Cosh and powers; a negative integer order -n to StruveL\[n, z\] plus a Laurent polynomial (StruveL\[-1, z\] = 2/Pi + StruveL\[1, z\]). Machine, arbitrary-precision and complex arguments; a double kernel for real and complex z, over packed arrays and in Compile\[\]. D\[StruveL\[nu, z\], z\] = ((z/2)^nu/(Sqrt\[Pi\] Gamma\[nu+3/2\]) + StruveL\[nu-1, z\] + StruveL\[nu+1, z\])/2.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= StruveL[1, 2.]
Out[1]= 1.10276

In[2]:= N[StruveL[1/3, 7], 30]
Out[2]= 166.928466768913900120706714408
```

### Applications (7)

A half-odd-integer order is elementary

```mathematica
In[3]:= StruveL[1/2, z]
Out[3]= -Sqrt[2]/(Sqrt[Pi] Sqrt[z]) + (Sqrt[2] Cosh[z])/(Sqrt[Pi] Sqrt[z])
```

A negative integer order is StruveL[n, z] plus a Laurent polynomial

```mathematica
In[4]:= StruveL[-1, z]
Out[4]= 2/Pi + StruveL[1, z]
```

The function vanishes at z = 0 for nu > -1

```mathematica
In[5]:= StruveL[3, 0]
Out[5]= 0
```

Arbitrary precision

```mathematica
In[6]:= N[StruveL[1/3, 2], 30]
Out[6]= 1.70216211565804722501799174379
```

Threads over a list of orders

```mathematica
In[7]:= StruveL[{0, 1, 2}, 1.5]
Out[7]= {1.21616, 0.553857, 0.159377}
```

A complex argument

```mathematica
In[8]:= StruveL[0.5, 1.0 + 2.0 I]
Out[8]= -0.445588 + 0.945681*I
```

The z-derivative

```mathematica
In[9]:= D[StruveL[nu, z], z]
Out[9]= 1/2 (z^nu/(2^nu Sqrt[Pi] Gamma[3/2 + nu]) + StruveL[-1 + nu, z] + StruveL[1 + nu, z])
```

## Options & behaviour

An inexact negative half-odd order at z = 0 gives an inexact zero (StruveL[-1.5, 0] = 0.).

**Large real arguments (review 2, F11).** For a real order and a real `z > 2 prec + 64`,
`L_nu(z) = I_nu(z) + M_nu(z)` with arb's `I_nu` and the asymptotic series of `M_nu`
(DLMF 11.6.2), the route StruveH already took. The convergent `1F2` needed about
`z/2` terms: `StruveL[1, 1.*^15]` never returned; it is now immediate (`Overflow[]`,
since `e^z` is past the exponent range).

## Algorithm

Mathilda -- the modified Struve function L_nu(z).

```text
  StruveL[nu, z]   L_nu(z) = (z/2)^(nu+1) (2/(Sqrt[Pi] Gamma[nu+3/2]))
                             1F2(1; 3/2, nu+3/2; z^2/4)        (DLMF 11.2.2)
```

Evaluation (mirrors StruveH, struveh.c):

```text
  StruveL[nu, 0] = 0             exact, for a real nu > -1
  machine precision, real nu, z  the shared double kernel sf_machine_struve_l
                                 (bit-for-bit with NDArray / Compile[])
  anything else numeric          arb's regularized 1F2 (flint_num_struvel),
                                 demoted to machine numbers for machine input
  exact half-odd-integer nu      elementary closed form in Sinh / Cosh
  exact integer nu = -n < 0      L_n(z) + a Laurent polynomial
                                 (struve_negative_integer_order, struveh.c)
  everything else                stays symbolic
```

D[StruveL[nu, z], z] lives in calculus/deriv.c with StruveH's rule.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_struvel` first applies `L_nu(0) = 0`. The result is an exact 0 for a real `nu > -1` or a negative half-odd rational order, and `0.` for an inexact negative half-odd order. Next, `sf2_numeric` handles inexact calls. Machine real `nu, z` go to `sf_machine_struve_l`; everything else numeric goes to arb's regularized 1F2 (`flint_num_struvel`), demoted to machine numbers for machine input. An exact negative integer order rewrites to `L_n(z)` plus a Laurent polynomial, through `struve_negative_integer_order`, which `StruveH` shares. An exact half-odd-integer order gives an elementary closed form in `Sinh`/`Cosh` (`sl_half_integer`, which builds the Hankel-type sum `sl_hankel_sum` and the spherical-Bessel term `sl_sph_bessel_i`). Anything else stays symbolic.

**Data structures.** `Expr` trees for the closed forms, raw `double`s in the machine kernel (shared with NDArray/packed and `Compile[]`), and `acb_t` on the arb path.

**Complexity / limits.** A closed form with `O(n)` terms for a half-odd order `n + 1/2`. The arb 1F2 cost grows with `|z|` and with precision.

- Exact value: `StruveL[nu, 0] = 0` for a real ν > −1 and ν = −3/2, −5/2, …;
  `2/Pi` at ν = −1; `ComplexInfinity` for every other real ν < −1 (a symbolic ν
  stays).
- **Negative integer order**: as for StruveH, without the signs,
  `L_{−n}(z) = L_n(z) + Σ_{k=0}^{n−1} (z/2)^(2k−n+1)/(Γ(k+3/2) Γ(k−n+3/2))`:
  `StruveL[-1, x] = 2/Pi + StruveL[1, x]`, and
  `D[StruveL[0, x], x] = 2/Pi + StruveL[1, x]`.
- **Half-odd-integer order → elementary**, in `Sinh`/`Cosh`:
  `L_{−(n+½)}(z) = I_{n+½}(z)` and `L_{n+½}(z) = I_{−(n+½)}(z) − (1/π)
  Σ_{j=0}^n (−1)^j Γ(j+½)(z/2)^(n−2j−½)/(n−j)!` (DLMF 11.4.4 and the
  terminating 11.6.2), with the half-integer modified Bessel functions in their
  spherical (Hankel-sum) form: `StruveL[1/2, z] = -Sqrt[2]/(Sqrt[Pi] Sqrt[z]) +
  (Sqrt[2] Cosh[z])/(Sqrt[Pi] Sqrt[z])`, `StruveL[-1/2, z] = Sqrt[2] Sinh[z]/(Sqrt[Pi] Sqrt[z])`.
- **Derivative**: `D[StruveL[ν, z], z] = ((z/2)^ν/(√π Γ(ν+3/2)) + L_{ν−1}(z) +
  L_{ν+1}(z))/2`; the ν-derivative is the inert `Derivative[1, 0][StruveL]`.
- **Machine precision**: a raw-`double` kernel shared bit for bit by the scalar
  path, packed arrays / `NDArray` and `Compile[]` (scalar and rank-1, and so
  auto-compiled `Table`/`Sum`). For ν > −3/2 every series term has one sign, so
  the convergent series is cancellation-free at every real z (measured
  ≤ 1.2e-15 relative against 40-digit arb over ν ∈ [−2.3, 6], z ∈ (0, 100]);
  for z > 30 it switches to `I_{−ν}(z)` plus the DLMF 11.6.2 asymptotic; for
  ν < −3/2, where the first terms alternate, the double-double series takes
  over. A complex z, or a real z < 0 with a complex value, goes to the complex
  machine kernel shared with StruveH, `L_ν(z) = e^(−(ν+1)πi/2) H_ν(i z)`
  (DLMF 11.2.5) after reflection into Re z ≥ 0 (`StruveL[0.5, -2.] =
  0. − 1.5584 I`; 0.6 µs a complex element, against 35 µs through arb).
- **Arbitrary precision / complex**: arb's regularized
  `(z/2)^(ν+1) ₁F̃₂(1; 3/2, ν+3/2; z²/4)`, entire in ν, whole complex plane,
  with the cancellation allowance ~1.44·(|z| − |Re z|) bits and StruveH's ball
  ladder; a large |z| off the positive axis goes through `H_ν(i z)` and
  StruveH's complex-sector asymptotic (`N[StruveL[1/3, 10^6 I], 30]` in 0.1 ms).

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Sinh](../../elementary-functions/Sinh/), [Cosh](../../elementary-functions/Cosh/), [NDArray](../../linear-algebra/NDArray/), [Table](../../lists-and-iteration/Table/), [Sum](../../calculus/Sum/)

- NIST Digital Library of Mathematical Functions, §11.2.2 (modified Struve function).
- Source: [`src/special_functions/struvel.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/struvel.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_integrate_roach.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_roach.c)
- Tests: [`tests/test_integrate_wallis.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_wallis.c)

## Notes & additional examples

### Notes

- `StruveL[nu, z]` is the modified Struve function L_ν(z) = (z/2)^(ν+1) Σ (z/2)^(2k)/(Γ(k + 3/2) Γ(k + ν + 3/2)).
- Exact orders other than half-odd integers and negative integers stay unevaluated. `N` evaluates them.
- Machine real arguments use a shared `double` kernel, also used by packed arrays and `Compile[]`. Complex and higher-precision arguments use arb's regularized 1F2.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `StruveH`, `BesselI`.
