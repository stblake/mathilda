# ArcSec

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcSec[z]`**

gives the inverse secant of z, ArcCos\[1/z\]; in \[0, Pi\] for real |z| \>= 1.

<details>
<summary>Notes</summary>

ArcSec is Listable. The branch cut runs along the real axis between -1 and 1.

</details>

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= {ArcCot[1], ArcCot[Sqrt[3]], ArcCot[-1 + Sqrt[2]], ArcCot[0], ArcCot[Infinity]}
Out[1]= {1/4 Pi, 1/6 Pi, ArcCot[-1 + Sqrt[2]], 1/2 Pi, 0}

In[2]:= {ArcSec[2], ArcSec[Sqrt[2]], ArcSec[-1], ArcSec[0], ArcSec[-x]}
Out[2]= {1/3 Pi, 1/4 Pi, Pi, ComplexInfinity, Pi - ArcSec[x]}

In[3]:= {ArcCsc[2], ArcCsc[Sqrt[2]], ArcCsc[-1], ArcCsc[Infinity], ArcCsc[I]}
Out[3]= {1/6 Pi, 1/4 Pi, -1/2 Pi, 0, -I ArcCsch[1]}
```

### Scope (5)

```mathematica
In[4]:= N[{ArcCot[2], ArcSec[3], ArcCsc[3]}, 20]
Out[4]= {0.46364760900080611621, 1.2309594173407746821, 0.33983690945412193710}

In[5]:= ArcCot[{-2., -0., 0., 2.}]
Out[5]= {-0.463648, -1.5708, 1.5708, 0.463648}

In[6]:= ArcSec[{-2., 2., 0.5, -0.5}]
Out[6]= {2.0944, 1.0472, 0.0 + 1.31696*I, 3.14159 - 1.31696*I}

In[7]:= ArcCsc[{-2., 2., 0.5, -0.5}]
Out[7]= {-0.523599, 0.523599, 1.5708 - 1.31696*I, -1.5708 + 1.31696*I}

In[8]:= {ArcCot[1. + 2. I], ArcSec[1. + 1. I], ArcCsc[1. + 1. I]}
Out[8]= {0.231824 - 0.402359*I, 1.11852 + 0.530638*I, 0.452278 - 0.530638*I}
```

### Applications (6)

Exact values from the Sec table

```mathematica
In[9]:= {ArcSec[1], ArcSec[-1], ArcSec[2], ArcSec[Sqrt[2]], ArcSec[2/Sqrt[3]], ArcSec[0], ArcSec[Infinity]}
Out[9]= {0, Pi, 1/3 Pi, 1/4 Pi, 1/6 Pi, ComplexInfinity, 1/2 Pi}
```

The reflection Pi - ArcSec[x]

```mathematica
In[10]:= ArcSec[-x]
Out[10]= Pi - ArcSec[x]
```

Equals ArcCos[1/3]

```mathematica
In[11]:= N[ArcSec[3], 30]
Out[11]= 1.23095941734077468213492917825
```

Real for |x| >= 1, complex inside (-1, 1)

```mathematica
In[12]:= ArcSec[{-2., 1., 2., 0.5, -0.5}]
Out[12]= {2.0944, 0.0, 1.0472, 0.0 + 1.31696*I, 3.14159 - 1.31696*I}
```

A complex argument

```mathematica
In[13]:= ArcSec[1. + 1. I]
Out[13]= 1.11852 + 0.530638*I
```

The derivative

```mathematica
In[14]:= D[ArcSec[x], x]
Out[14]= 1/(Sqrt[1 - 1/x^2] x^2)
```

## Implementation notes

**Algorithm.** `builtin_arcsec` (`src/trig.c`) treats `ArcSec[z]` as `ArcCos[1/z]`. A superficially negative argument is rewritten by `arc_pi_minus_fold` to `Pi - ArcSec[x]`. Every infinity gives `Pi/2`, and `ArcSec[0]` is `ComplexInfinity`. `exact_arcsec` scans `exact_sec(n, d)` for `d` in `{1, 2, 3, 4, 5, 6, 10, 12}` and `0 <= n <= d` and returns `n/d Pi` on an exact match, giving `ArcSec[2] = Pi/3` and `ArcSec[2/Sqrt[3]] = Pi/6`. For an MPFR real with `|x| >= 1`, `mpfr_acos_recip_op` computes `atan2(sqrt((x - 1)(x + 1)), sign x)`. That never forms `1/x`, so full precision is kept next to `x = +-1`. Otherwise it uses `mpfr_complex_asec`. A machine value calls `cacos(1/c)`. For a real `0 < |x| < 1` the imaginary sign is flipped, because there `1/x` lies on `ArcCos`'s cut and C99 picks the opposite side.

**Data structures.** `Expr` trees. The buffer kernel is `UK_ESC_RECIP_FLIP(ArcSec, cacos(1.0 / z))` (`src/ndkernels.c`), an escaping complex-only kernel with the same flip. `Compile[]` lowers through it.

**Complexity / limits.** One reciprocal and one `cacos` per element. The value is real only for real `|x| >= 1`. Inside `(-1, 1)` the value is complex: `0 + i acosh(1/x)` for `0 < x < 1`, and `Pi - i acosh(-1/x)` for `-1 < x < 0`.

- `Listable`, `NumericFunction`, `Protected`.
- **Exact values** come from inverting the forward tables. `ArcCot` tries the denominators 1, 2, 3, 4, 5, 6, 8, 10 and 12; `ArcSec` and `ArcCsc` try 1, 2, 3, 4, 5, 6, 10 and 12. An argument that matches `Cot`, `Sec` or `Csc` of `n/d Pi` gives `n/d Pi` (`ArcCot[-1 + Sqrt[2]]` is `3 Pi/8`).
- **Symmetry.** `ArcCot` and `ArcCsc` are odd. `ArcSec[-x]` is rewritten to `Pi - ArcSec[x]`. An imaginary argument goes to the hyperbolic twin: `ArcCot[I y]` is `-I ArcCoth[y]`, and `ArcCsc[I y]` is `-I ArcCsch[y]`.
- **Special points.** Every infinity gives `0` for `ArcCot` and `ArcCsc`, and `Pi/2` for `ArcSec`. `ArcSec[0]` and `ArcCsc[0]` are `ComplexInfinity`, and `ArcCot[0]` is `Pi/2`. A machine zero follows its IEEE sign, so `ArcCot[-0.]` is `-Pi/2`.
- **Real domain.** `ArcCot` is real on the whole real line, with values in `(-Pi/2, Pi/2]`. `ArcSec` and `ArcCsc` are real for `|x| >= 1`. Inside `(-1, 1)` they take the complex value of `ArcCos` or `ArcSin` at `1/x`, and the machine, `N` and MPFR paths take the same side of the cut.
- **Arbitrary precision.** A real `ArcSec`/`ArcCsc` argument is computed as `atan2` of `sqrt((x - 1)(x + 1))` and `sign x`, never through a rounded `1/x`, so precision is kept next to `x = +-1`.
- **Buffers and Compile.** Each has an ND kernel in `src/ndkernels.c`: `ArcCot` is real-closed, while `ArcSec` and `ArcCsc` escape to complex. `Compile[]` lowers all three at scalar and array shapes through those kernels.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcCot](../../elementary-functions/ArcCot/), [ArcCsc](../../elementary-functions/ArcCsc/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Cot](../../elementary-functions/Cot/), [Sec](../../elementary-functions/Sec/), [Csc](../../elementary-functions/Csc/)

- Source: [`src/trig.c`](https://github.com/stblake/mathilda/blob/main/src/trig.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_arc_exact.c`](https://github.com/stblake/mathilda/blob/main/tests/test_arc_exact.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_complexexpand.c`](https://github.com/stblake/mathilda/blob/main/tests/test_complexexpand.c)

## Notes & additional examples

### Notes

- `ArcSec[z]` is `ArcCos[1/z]`. It is real for real `|x| >= 1`, with values in `[0, Pi]`. On `(0, 1)` it is purely imaginary (`ArcSec[0.5]` is `1.31696 I`), and on `(-1, 0)` its real part is `Pi`.
- It is neither even nor odd: `ArcSec[-x]` is rewritten to `Pi - ArcSec[x]`.
- Exact values come from inverting the `Sec` table (`ArcSec[2] = Pi/3`, `ArcSec[2/Sqrt[3]] = Pi/6`). `ArcSec[0]` is `ComplexInfinity`, and every infinity gives `Pi/2`.
- At arbitrary precision a real `|x| >= 1` is computed without forming `1/x`, so accuracy is kept next to `x = +-1`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
