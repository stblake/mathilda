# WeberE

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WeberE[nu, z]`**

or WeberE\[nu, mu, z\]

**`D[WeberE[nu, z], z] = (WeberE[nu-1, z] - WeberE[nu+1, z])/2.`**

<details>
<summary>Notes</summary>

The Weber function E\_nu(z) = (1/Pi) Integrate\[Sin\[nu t - z Sin\[t\]\], {t, 0, Pi}\], and the associated Weber function (2^mu/Pi) Integrate\[Sin\[t\]^mu Sin\[nu t - z Sin\[t\]\], {t, 0, Pi}\] (continued in mu; singular at negative integer mu). An integer order reduces to a polynomial minus StruveH\[n, z\] (WeberE\[0, z\] = -StruveH\[0, z\], WeberE\[-n, z\] = (-1)^n WeberE\[n, z\]); WeberE\[nu, 0\] = nu Pi Sinc\[nu Pi/2\]^2/2. Machine, arbitrary-precision and complex arguments; fast paths over packed arrays and in Compile\[\].

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= {AngerJ[2, z], WeberE[1, z], AngerJ[nu, 0]}
Out[1]= {BesselJ[2, z], 2/Pi - StruveH[1, z], Sinc[nu Pi]}

In[2]:= {AngerJ[1/3, 2.], WeberE[1/3, 2.]}
Out[2]= {0.55058, -0.565462}

In[3]:= {AngerJ[0.3, 0.4, 2.], WeberE[0.3, 0.4, 2.], AngerJ[0.3, 2. + 1. I]}
Out[3]= {0.481782, -0.744988, 0.606008 - 0.579444*I}
```

### Applications (7)

Order 0 is minus StruveH

```mathematica
In[4]:= WeberE[0, z]
Out[4]= -StruveH[0, z]
```

A positive integer order is a polynomial minus StruveH[n, z]

```mathematica
In[5]:= WeberE[1, z]
Out[5]= 2/Pi - StruveH[1, z]
```

Negative orders follow WeberE[-n, z] = (-1)^n WeberE[n, z]

```mathematica
In[6]:= WeberE[-3, z] == -WeberE[3, z]
Out[6]= True
```

At z = 0 the value is (1 - Cos[nu Pi])/(nu Pi)

```mathematica
In[7]:= WeberE[1/2, 0]
Out[7]= 2/Pi
```

Arbitrary precision

```mathematica
In[8]:= N[WeberE[1/3, 2], 30]
Out[8]= -0.565461952079081174723040985072
```

A machine-real list

```mathematica
In[9]:= WeberE[{0.5, 1.5, 2.5}, 1.0]
Out[9]= {0.0995075, 0.318053, 0.218032}
```

A complex argument

```mathematica
In[10]:= WeberE[0.5, 1.0 + 2.0 I]
Out[10]= -0.00383345 - 1.80912*I
```

## Options & behaviour

A wrong argument count prints WeberE::argt / ::argtu.

**Order cap (review 2, H2).** `WeberE[n, z]` for an exact integer `n` is expanded to its
polynomial form only for `|n| <= 2000` (LegendreP's cap); `WeberE[10^12, x]` stays
symbolic instead of running the coefficient product until killed. Numeric arguments
are unaffected.

## Algorithm

Mathilda -- the Anger function J_nu(z) and the Weber function E_nu(z), and their associated functions J_nu^mu(z), E_nu^mu(z).

```text
  AngerJ[nu, z]      J_nu(z) = (1/Pi) Int_0^Pi Cos[nu t - z Sin[t]] dt
  WeberE[nu, z]      E_nu(z) = (1/Pi) Int_0^Pi Sin[nu t - z Sin[t]] dt
  AngerJ[nu, mu, z]  (2^mu/Pi) Int_0^Pi Sin[t]^mu Cos[nu t - z Sin[t]] dt
  WeberE[nu, mu, z]  (2^mu/Pi) Int_0^Pi Sin[t]^mu Sin[nu t - z Sin[t]] dt
```

(Re mu > -1; elsewhere the continuation in mu by the power series, singular at the negative integers mu). Checked numerically against the integrals (mpmath quad, 30 digits): AngerJ[0.3, 0.4, 2.] = 0.4817819382489887, WeberE[0.3, 0.4, 2.] = -0.7449879315909063, AngerJ[0.3, 0.4, 2.+1.I], AngerJ[0.3, 0.4, -2.] and (by continuation) AngerJ[0.3, -1.4, 2.].

Exact reductions (each checked against the integral definition at 30 digits in tests/test_struvel_anger_kelvin.c):

```text
  AngerJ[n, z]   = BesselJ[n, z]                       integer n
  AngerJ[nu, 0]  = Sinc[nu Pi]
  WeberE[n, z]   = (1/Pi) Sum_{k=0}^{Floor[(n-1)/2]} Gamma[k+1/2] (z/2)^(n-2k-1)
                   / Gamma[n+1/2-k] - StruveH[n, z]      n >= 0 (DLMF 11.10.15)
  WeberE[-n, z]  = (-1)^n WeberE[n, z]                   (t -> Pi - t in the integral)
  WeberE[nu, 0]  = nu Pi Sinc[nu Pi/2]^2 / 2              (= (1 - Cos[nu Pi])/(nu Pi))

  AngerJ[nu, 0, z] = AngerJ[nu, z]
  AngerJ[nu, mu, 0] = Cos[nu Pi/2] Gamma[1+mu] / (Gamma[1+(mu-nu)/2] Gamma[1+(mu+nu)/2])
  WeberE[nu, mu, 0] = Sin[nu Pi/2] Gamma[1+mu] / (Gamma[1+(mu-nu)/2] Gamma[1+(mu+nu)/2])
```

Numerics: machine arguments through sf_machine_anger_weber (real z: the series for small |z|, J_nu / -Y_nu plus a Gauss-Legendre Laplace integral beyond) and sf_machine_anger_weber_c (complex z: the series, then the Laplace form with a turning phase); the associated functions through sf_machine_anger_weber3(_c) (the series; |z| <= 40). Arbitrary precision, and whatever a machine kernel declines, through arb: two regularized 1F2's (2F3's for the associated functions), or the Hankel-type expansion for a large real z (flint_num_anger_weber, flint_num_anger_weber3). The machine helpers are shared bit for bit with the NDArray / packed kernels and Compile[].

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_webere` calls `anger_weber(res, 1)`, the routine `AngerJ` also uses. The numeric routes come first, through `sf2_numeric`. A machine-real call goes to `sf_machine_anger_weber`, which uses a series for small `|z|` and, further out, `-BesselY` plus a Gauss–Legendre Laplace integral. Every other inexact call goes to arb's regularized 1F2 form (`flint_num_anger_weber`). For an exact integer order, `weber_integer` builds the DLMF 11.10.15 form, a polynomial minus `StruveH[n, z]`. Its coefficients `2/Prod(2j+1)` are generated top down, so each one extends the previous product. A negative odd order is negated, using `WeberE[-n, z] = (-1)^n WeberE[n, z]`. At `z = 0`, an exact numeric order gives `(1 - Cos[nu Pi])/(nu Pi)`, and a symbolic order gives `nu Pi Sinc[nu Pi/2]^2/2`.

**Data structures.** `Expr` trees for the exact forms. The order is held as a GMP `mpz_t` while the integer reduction runs. The raw-`double` kernel is shared with the packed/NDArray map and `Compile[]`.

**Complexity / limits.** The integer-order reduction is `O(n)` terms, and an order that does not fit in a `long` stays unevaluated. The machine and arb costs are as for `AngerJ`.

- **Exact reductions** (each checked against the integral definition at 30
  digits in `tests/test_struvel_anger_kelvin.c`):
  - `AngerJ[n, z] = BesselJ[n, z]` for an integer n;
  - `AngerJ[nu, 0] = Sinc[nu Pi]` (evaluated for an exact numeric ν:
    `AngerJ[1/2, 0] = 2/Pi`);
  - `WeberE[n, z] = (1/π) Σ_{k=0}^{⌊(n−1)/2⌋} Γ(k+½)(z/2)^(n−2k−1)/Γ(n+½−k) −
    StruveH[n, z]` for n ≥ 0 (DLMF 11.10.15): `WeberE[0, z] = -StruveH[0, z]`,
    `WeberE[3, z] = 2/(3 Pi) + (2 z^2)/(15 Pi) - StruveH[3, z]`;
  - `WeberE[-n, z] = (-1)^n WeberE[n, z]` (θ → π − θ in the integral);
  - `WeberE[nu, 0] = nu Pi Sinc[nu Pi/2]^2/2` (= (1 − cos νπ)/(νπ), evaluated
    for an exact numeric ν).
- **Derivative**: `D[AngerJ[ν, z], z] = (AngerJ[ν−1, z] − AngerJ[ν+1, z])/2`,
  likewise for `WeberE` (DLMF 11.10.32-33); the ν-derivative is inert.
- **Machine precision** (raw-`double`, shared bit for bit with packed /
  `NDArray` / `Compile[]`): the S1/S2 power series of DLMF 11.10.8-9 for small
  |z| (accepted at once when its cancellation estimate is within 16 ulp of the
  value — at 4 ulp it missed most of z < 2 at ν = 0.3, and the integral form it
  then tried calls a BesselY kernel that declines, after ~0.3 ms, for a
  non-integer order at 1.35 ≤ z ≤ 1.85: `WeberE[0.3, Subdivide[0.0001, 3.75,
  799999]]` took 42 s, now 0.38 s), otherwise
  `J_ν(z) + (sin νπ/π) A(ν)` and `−Y_ν(z) − (A(−ν) + cos νπ A(ν))/π`, with
  `A(μ) = ∫₀^∞ e^(−μt − z sinh t) dt` (DLMF 11.10.4-6) integrated by a 24-point
  Gauss–Legendre rule on [0, T] — the integrand is entire and decays
  double-exponentially, so the rule converges geometrically. Negative z uses
  `J_ν(−z) = J_{−ν}(z)`, `E_ν(−z) = −E_{−ν}(z)`. Errors are judged against the
  local envelope (both functions oscillate through zeros); measured ≤ 2.1e-15 of
  the envelope against 40-digit arb. An integer-order `AngerJ` is the BesselJ
  kernel itself.
- **Machine complex z** (real ν; `sf_machine_anger_weber_c`, a spelled-out
  re/im kernel on the same surfaces): the series where it holds within 16 ulp,
  else, after the parity reflection to Re z > 0, the same Laplace form with the
  turning phase `e^(−i Im z sinh t)` (one 24-point panel per ~1.5 turns) and the
  complex J/Y kernels; ≤ ~20 ulp of the envelope on a 7 × 13 grid to |z| = 40.
  `AngerJ[0.3, zs]` over 10⁴ complex points: 4.3 µs per element (was 84 µs via arb).
- **Associated functions at machine precision**: the series, accepted within
  32 ulp of the envelope (|z| up to ~4–6 on the real axis, further towards the
  imaginary one); beyond, the arb path answers (machine-demoted).
- **Arbitrary precision / complex**: two regularized ₁F₂'s in arb,
  `S1 = ₁F̃₂(1; 1+ν/2, 1−ν/2; −z²/4)` and `S2 = (z/2) ₁F̃₂(1; 3/2+ν/2, 3/2−ν/2;
  −z²/4)`, combined with `sin(νπ/2)`, `cos(νπ/2)`; entire in ν and z. A large
  real z (z > 2·prec + 64, z > 4(ν²+1)) uses `J_ν + sin(νπ) A_ν` and
  `−Y_ν − cos(νπ) A_ν − A_{−ν}` with Watson's expansion
  `A_ν(z) ~ (1/π) Σ d_k/z^(k+1)`, `d_0 = 1`, `d_1 = −ν`,
  `d_{k+2} = −((k+1)² − ν²) d_k` (`N[AngerJ[1/3, 10^6], 50]` was a
  1.4-million-bit ₁F₂; now 0.2 ms). A complex z off the imaginary axis whose series
  would need more than 2·prec + 64 bits of cancellation uses the same form with
  `∫₀^∞ e^(−νt − z sinh t) dt` from arb's rigorous integrator and a bounded tail
  (`N[AngerJ[1/3, 30000 + 7 I], 30]`: 2.8 s → 7 ms). The associated functions use
  `S1 = Γ(1+μ)Γ(½) ₂F̃₃((1+μ)/2, (2+μ)/2; ½, p, q; −z²/4)`,
  `S2 = (z/2)Γ(2+μ)Γ(3/2) ₂F̃₃((2+μ)/2, (3+μ)/2; 3/2, p+½, q+½; −z²/4)`,
  p = 1 + (μ−ν)/2, q = 1 + (μ+ν)/2.
- **TimeConstrained**: every arb call up to 16384 bits of working precision runs
  abort-protected, with the deadline polled between rungs and between the two
  hypergeometric calls of a rung, so a timeout frees everything (12 timeouts:
  0 bytes leaked, was 2.7 MB) at an overrun of at most one call (~0.15 s). Above
  16384 bits one ₁F₂ can take minutes (`N[AngerJ[1/3, 10^6 I], 30]`), and such a
  call stays asynchronously interruptible as before (leaking that call's balls).
- **Compile[]**: the two-argument forms lower at scalar and rank-1 shapes, real and
  complex, through the NDBinaryKernel; the associated forms through an
  NDNaryKernel (3 arguments), and at `WorkingPrecision -> n` through the
  arbitrary-precision special-function opcode, which evaluates them by this
  builtin — so `CompileDiagnostics` reports `Compiled -> True` truthfully.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [AngerJ](../../special-functions/AngerJ/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/)

- NIST Digital Library of Mathematical Functions, §11.10 (Anger–Weber functions), eq. 11.10.15.
- Source: [`src/special_functions/angerweber.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/angerweber.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_struvel_anger_kelvin.c`](https://github.com/stblake/mathilda/blob/main/tests/test_struvel_anger_kelvin.c)

## Notes & additional examples

### Notes

- `WeberE[nu, z]` is (1/π)∫₀^π sin(ν t − z sin t) dt, the companion of `AngerJ`.
- Integer orders reduce exactly to a polynomial in z minus `StruveH[n, z]` (DLMF 11.10.15). Other exact orders stay unevaluated unless `z = 0`.
- `D[WeberE[nu, z], z] = (WeberE[nu-1, z] - WeberE[nu+1, z])/2`.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The packed, `NDArray` and `Compile[]` paths share the machine kernel.
