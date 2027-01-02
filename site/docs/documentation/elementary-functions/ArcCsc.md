# ArcCsc

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcCsc[z]`**

gives the inverse cosecant of z, ArcSin\[1/z\]; in \[-Pi/2, Pi/2\] for real |z| \>= 1.

<details>
<summary>Notes</summary>

ArcCsc is Listable. The branch cut runs along the real axis between -1 and 1.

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

Exact values from the Csc table

```mathematica
In[9]:= {ArcCsc[1], ArcCsc[-1], ArcCsc[2], ArcCsc[Sqrt[2]], ArcCsc[0], ArcCsc[Infinity]}
Out[9]= {1/2 Pi, -1/2 Pi, 1/6 Pi, 1/4 Pi, ComplexInfinity, 0}
```

An imaginary argument goes to ArcCsch

```mathematica
In[10]:= ArcCsc[I]
Out[10]= -I ArcCsch[1]
```

Equals ArcSin[1/3]

```mathematica
In[11]:= N[ArcCsc[3], 30]
Out[11]= 0.339836909454121937096392513392
```

Real for |x| >= 1, complex inside (-1, 1)

```mathematica
In[12]:= ArcCsc[{-2., 1., 2., 0.5, -0.5}]
Out[12]= {-0.523599, 1.5708, 0.523599, 1.5708 - 1.31696*I, -1.5708 + 1.31696*I}
```

A complex argument at 25 digits

```mathematica
In[13]:= N[ArcCsc[1 + I], 25]
Out[13]= 0.4522784471511906820636584 - 0.5306375309525178260165095*I
```

The derivative

```mathematica
In[14]:= D[ArcCsc[x], x]
Out[14]= -1/(Sqrt[1 - 1/x^2] x^2)
```

## Implementation notes

**Algorithm.** `builtin_arccsc` (`src/trig.c`) treats `ArcCsc[z]` as `ArcSin[1/z]`. It applies `odd_fold`, then `trig_i_fold(arg, "ArcCsch", -1)` (`ArcCsc[I y] = -I ArcCsch[y]`). Every infinity gives `0`, and `ArcCsc[0]` is `ComplexInfinity`. `exact_arccsc` inverts the forward `exact_csc` table over the same denominators as `ArcSec`, giving `ArcCsc[2] = Pi/6` and `ArcCsc[Sqrt[2]] = Pi/4`. For an MPFR real with `|x| >= 1`, `mpfr_asin_recip_op` computes `atan2(sign x, sqrt((x - 1)(x + 1)))` without a rounded `1/x`. Otherwise it uses `mpfr_complex_acsc`. A machine value calls `casin(1/c)`, with the imaginary sign flipped for a real `0 < |x| < 1`, so that the value matches the MPFR path and `ArcSin[1/x]`.

**Data structures.** `Expr` trees. The buffer kernel is `UK_ESC_RECIP_FLIP(ArcCsc, casin(1.0 / z))` in `src/ndkernels.c`. It is escaping: a buffer becomes complex once one element is. `Compile[]` lowers through the descriptor.

**Complexity / limits.** One reciprocal and one `casin` per element. The value is real only for real `|x| >= 1`. The exact table covers only the arguments `Csc` itself produces at rational multiples of `Pi` with those denominators.

- `Listable`, `NumericFunction`, `Protected`.
- **Exact values** come from inverting the forward tables. `ArcCot` tries the denominators 1, 2, 3, 4, 5, 6, 8, 10 and 12; `ArcSec` and `ArcCsc` try 1, 2, 3, 4, 5, 6, 10 and 12. An argument that matches `Cot`, `Sec` or `Csc` of `n/d Pi` gives `n/d Pi` (`ArcCot[-1 + Sqrt[2]]` is `3 Pi/8`).
- **Symmetry.** `ArcCot` and `ArcCsc` are odd. `ArcSec[-x]` is rewritten to `Pi - ArcSec[x]`. An imaginary argument goes to the hyperbolic twin: `ArcCot[I y]` is `-I ArcCoth[y]`, and `ArcCsc[I y]` is `-I ArcCsch[y]`.
- **Special points.** Every infinity gives `0` for `ArcCot` and `ArcCsc`, and `Pi/2` for `ArcSec`. `ArcSec[0]` and `ArcCsc[0]` are `ComplexInfinity`, and `ArcCot[0]` is `Pi/2`. A machine zero follows its IEEE sign, so `ArcCot[-0.]` is `-Pi/2`.
- **Real domain.** `ArcCot` is real on the whole real line, with values in `(-Pi/2, Pi/2]`. `ArcSec` and `ArcCsc` are real for `|x| >= 1`. Inside `(-1, 1)` they take the complex value of `ArcCos` or `ArcSin` at `1/x`, and the machine, `N` and MPFR paths take the same side of the cut.
- **Arbitrary precision.** A real `ArcSec`/`ArcCsc` argument is computed as `atan2` of `sqrt((x - 1)(x + 1))` and `sign x`, never through a rounded `1/x`, so precision is kept next to `x = +-1`.
- **Buffers and Compile.** Each has an ND kernel in `src/ndkernels.c`: `ArcCot` is real-closed, while `ArcSec` and `ArcCsc` escape to complex. `Compile[]` lowers all three at scalar and array shapes through those kernels.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcCot](../../elementary-functions/ArcCot/), [ArcSec](../../elementary-functions/ArcSec/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Cot](../../elementary-functions/Cot/), [Sec](../../elementary-functions/Sec/), [Csc](../../elementary-functions/Csc/)

- Source: [`src/trig.c`](https://github.com/stblake/mathilda/blob/main/src/trig.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_arc_exact.c`](https://github.com/stblake/mathilda/blob/main/tests/test_arc_exact.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_complexexpand.c`](https://github.com/stblake/mathilda/blob/main/tests/test_complexexpand.c)

## Notes & additional examples

### Notes

- `ArcCsc[z]` is `ArcSin[1/z]`. It is odd and real for real `|x| >= 1`, with values in `[-Pi/2, Pi/2]`. Inside `(-1, 1)` it is complex, as `ArcSin` of a number outside `[-1, 1]` is.
- Exact values come from inverting the `Csc` table (`ArcCsc[2] = Pi/6`, `ArcCsc[Sqrt[2]] = Pi/4`). `ArcCsc[0]` is `ComplexInfinity`, every infinity gives `0`, and an imaginary argument maps to `-I ArcCsch[y]`.
- The machine, `N` and MPFR paths take the same side of the cut. `ArcCsc[0.5]` is `1.5708 - 1.31696 I`, the same as `ArcSin[2.]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
