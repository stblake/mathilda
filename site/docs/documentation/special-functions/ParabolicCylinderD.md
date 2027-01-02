# ParabolicCylinderD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParabolicCylinderD[nu, z]`**

gives the parabolic cylinder function D\_nu(z), the solution of w'' + (nu + 1/2 - z^2/4) w = 0 that decays as z -\> +Infinity.

**`D[ParabolicCylinderD[nu,z],z] = z/2 ParabolicCylinderD[nu,z] - ParabolicCylinderD[nu+1,z].`**

<details>
<summary>Notes</summary>

Entire in nu and z. D\_nu(0) = 2^(nu/2) Sqrt\[Pi\]/Gamma\[(1-nu)/2\]; an exact integer order stays unevaluated (FunctionExpand gives the Hermite / Erfc form). Numeric at machine and arbitrary precision, real and complex arguments; threads over packed arrays and compiles.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= ParabolicCylinderD[2.5, 3.]
Out[1]= 1.29848

In[2]:= ParabolicCylinderD[nu, 0]
Out[2]= (2^(1/2 nu) Sqrt[Pi])/Gamma[1/2 - 1/2 nu]

In[3]:= D[ParabolicCylinderD[nu, z], z]
Out[3]= 1/2 z ParabolicCylinderD[nu, z] - ParabolicCylinderD[1 + nu, z]

In[4]:= FunctionExpand[ParabolicCylinderD[-2, z]]
Out[4]= E^(-1/4 z^2) - E^(1/4 z^2) Sqrt[1/2 Pi] z Erfc[z/Sqrt[2]]
```

### Applications (8)

The value at z = 0 for every order

```mathematica
In[5]:= ParabolicCylinderD[nu, 0]
Out[5]= (2^(1/2 nu) Sqrt[Pi])/Gamma[1/2 - 1/2 nu]
```

An exact integer order stays unevaluated

```mathematica
In[6]:= ParabolicCylinderD[2, z]
Out[6]= ParabolicCylinderD[2, z]
```

Expanding gives the Hermite form

```mathematica
In[7]:= FunctionExpand[ParabolicCylinderD[2, z]]
Out[7]= (-2 + 2 z^2)/(2 E^(1/4 z^2))
```

Arbitrary precision

```mathematica
In[8]:= N[ParabolicCylinderD[1/3, 2], 30]
Out[8]= 0.474092755602535213964624995771
```

A machine-real list, decaying along the positive axis

```mathematica
In[9]:= ParabolicCylinderD[0.5, {-2., 0., 2., 10.}]
Out[9]= {-0.904956, 0.581368, 0.534014, 4.39719*^-11}
```

A complex argument

```mathematica
In[10]:= ParabolicCylinderD[0.5, 1.0 + 1.0 I]
Out[10]= 1.19354 - 0.189897*I
```

A complex order

```mathematica
In[11]:= ParabolicCylinderD[-0.5 + 1.0 I, 1.5]
Out[11]= 0.358433 + 0.289022*I
```

An underflowing value returns as an extended-range real

```mathematica
In[12]:= ParabolicCylinderD[0.5, 60.]
Out[12]= 1.05696*^-390
```

## Algorithm

Mathilda -- ParabolicCylinderD[nu, z], Whittaker's parabolic cylinder function

```text
D_nu(z), the solution of  w'' + (nu + 1/2 - z^2/4) w = 0  that decays along
```

the positive real axis. Entire in z for every nu, entire in nu for every z.

Two representations, each used where it does not cancel (DLMF 12.7.14 and 12.4.1 / 12.7.12 with a = -nu - 1/2, x = z^2/2):

```text
  (U)  D_nu(z) = 2^(nu/2) e^(-z^2/4) U(-nu/2, 1/2, z^2/2)            Re z > 0
  (M)  D_nu(z) = 2^(nu/2) Sqrt[Pi] e^(-z^2/4) [ M(-nu/2, 1/2, x) / Gamma((1-nu)/2)
                      - Sqrt[2] z M((1-nu)/2, 3/2, x) / Gamma(-nu/2) ]   any z
```

(U) is the principal-branch Tricomi function: x = z^2/2 stays off its cut (-inf, 0] exactly when Re z > 0, and the (z^2)^(1/2) = z that its connection formula produces is then the right branch. In |arg z| < Pi/4, where D decays like z^nu e^(-z^2/4), the two terms of (M) are each of size e^(+z^2/4) and cancel -- (U) has no such cancellation. In Re z <= 0 the two terms of (M) add (both grow like e^(z^2/4) |z|^(-nu-1) along the negative axis, with the same sign), so (M) is used there. 1/Gamma vanishes at its poles, which is what makes (M) collapse to the Hermite form at a non-negative integer nu.

Numerics:

```text
  machine scalar                  -> sf_machine_pcfd / _c / _cc, the shared
                                     double kernels (see "The real kernel"
                                     below; complex z rides the 1F1 / U kernels
                                     of sf_machine_hyper.c; declines are
                                     answered in-kernel by arb at 53 bits);
                                     identical to the NDArray / packed map and
                                     the Compile VM.
  anything else inexact           -> arb (flint_num_pcfd) at the arguments'
                                     precision, lowered back to machine numbers
                                     for a machine call -- so a value outside
                                     the double range comes back as an
                                     extended-range real, never inf / 0.
```

Exact rules: D_nu(0) = 2^(nu/2) Sqrt[Pi] / Gamma[(1-nu)/2] for every nu. An exact integer order stays unevaluated, as in the reference system; FunctionExpand rewrites it (Hermite form for n >= 0, Erfc recurrence for n < 0).

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_parabolic_cylinder_d` first tries the machine kernels: `sf_machine_pcfd` for real `nu, z`, `sf_machine_pcfd_c` for complex `z`, and `sf_machine_pcfd_cc` for complex `nu` too. The real kernel chooses between representations so that it never cancels. Where `Re z > 0` it uses the Tricomi `U` form, `2^(nu/2) e^(-z^2/4) U(-nu/2, 1/2, z^2/2)`, with large-`z` asymptotics (`pcfd_asym_pos`) and an ODE integration (`pcfd_integrate`). Elsewhere it uses the two-term Kummer `M` form (`pcfd_m_series`), with negative-axis asymptotics in `pcfd_neg_asym`. The complex kernels ride the 1F1/U kernels. Every decline is answered in-kernel by arb at 53 bits (`pcfd_arb`). Other inexact calls go to `flint_num_pcfd` at the arguments' precision. That result is lowered to machine numbers for a machine call, so a value outside the double range returns as an extended-range real. An exact `z = 0` gives `2^(nu/2) Sqrt[Pi]/Gamma[(1-nu)/2]` (`pcfd_at_zero`). An exact integer order stays unevaluated, and `FunctionExpand` gives the Hermite form.

**Data structures.** `double`, double-double (`pcfd_mquarter_sq`) and scaled-exponent values in the kernels, and `acb_t` on the arb path. The kernels are shared with the packed map and the Compile VM.

**Complexity / limits.** A fixed amount of work per machine call when `|nu| <= 150` (`PCFD_NU_MAX`). Above that bound, arb takes over.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Hypergeometric1F1](../../special-functions/Hypergeometric1F1/), [N](../../arithmetic/N/), [NumericQ](../../expression-information/NumericQ/), [True](../../control-flow/True/), [NDArray](../../linear-algebra/NDArray/), [HypergeometricU](../../special-functions/HypergeometricU/), [Series](../../power-series/Series/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/)

- NIST Digital Library of Mathematical Functions, §12.4.1, §12.7.12, §12.7.14 (parabolic cylinder functions).
- Source: [`src/special_functions/parabolic_cylinder.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/parabolic_cylinder.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_parabolic_cylinder.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parabolic_cylinder.c)

## Notes & additional examples

### Notes

- `ParabolicCylinderD[nu, z]` is Whittaker's D_ν(z), the solution of w'' + (ν + 1/2 − z²/4) w = 0 that decays as z → +∞. It is entire in both ν and z.
- The machine kernel chooses the Tricomi U form for Re z > 0 and the Kummer M form elsewhere, so neither form cancels. Declines are answered by arb at 53 bits.
- `D[ParabolicCylinderD[nu, z], z] = z/2 ParabolicCylinderD[nu, z] - ParabolicCylinderD[nu + 1, z]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
