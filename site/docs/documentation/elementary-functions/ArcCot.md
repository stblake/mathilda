# ArcCot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcCot[z]`**

gives the inverse cotangent of z, ArcTan\[1/z\]; in (-Pi/2, Pi/2\] for real z.

<details>
<summary>Notes</summary>

ArcCot is Listable. The branch cut runs along the imaginary axis between -I and I.

</details>

## Examples (15)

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

### Applications (7)

Exact angles from the forward Cot table

```mathematica
In[9]:= {ArcCot[0], ArcCot[1], ArcCot[Sqrt[3]], ArcCot[-1 + Sqrt[2]], ArcCot[Infinity]}
Out[9]= {1/2 Pi, 1/4 Pi, 1/6 Pi, ArcCot[-1 + Sqrt[2]], 0}
```

Equals ArcTan[1/2]

```mathematica
In[10]:= N[ArcCot[2], 30]
Out[10]= 0.463647609000806116214256231461
```

The IEEE sign of zero picks -Pi/2 or Pi/2

```mathematica
In[11]:= ArcCot[{-2., -0., 0., 0.5, 2.}]
Out[11]= {-0.463648, -1.5708, 1.5708, 1.10715, 0.463648}
```

A complex argument

```mathematica
In[12]:= ArcCot[1. + 2. I]
Out[12]= 0.231824 - 0.402359*I
```

A point on the imaginary-axis cut

```mathematica
In[13]:= N[ArcCot[I/2]]
Out[13]= -1.5708 - 0.549306*I
```

A complex argument at 25 digits

```mathematica
In[14]:= N[ArcCot[1/2 + I], 25]
Out[14]= 0.6629088318340162325296196 - 0.7083033360140540200623837*I
```

The derivative

```mathematica
In[15]:= D[ArcCot[x], x]
Out[15]= -1/(1 + x^2)
```

## Implementation notes

**Algorithm.** `builtin_arccot` (`src/trig.c`) treats `ArcCot[z]` as `ArcTan[1/z]`. It tries `Interval` arguments (`interval_apply_function`), then `odd_fold` (`ArcCot[-x] = -ArcCot[x]`) and `trig_i_fold(arg, "ArcCoth", -1)` (`ArcCot[I y] = -I ArcCoth[y]`). Every infinity gives `0` (`is_any_infinity_arg`). Next `exact_arccot` inverts the forward table: for each denominator `d` in `{1, 2, 3, 4, 5, 6, 8, 10, 12}` and each `n < d` it evaluates `exact_cot(n, d)`, and it returns `n/d Pi` when the result is `expr_eq` to the argument. That gives `ArcCot[Sqrt[3]] = Pi/6` and `ArcCot[-1 + Sqrt[2]] = 3 Pi/8`. MPFR reals use `mpfr_atan_recip_op` (`atan(1/x)`) and MPFR complexes use `mpfr_complex_acot`. Machine values use `mth_acot_machine_z` (`src/mth_machine_elem.h`): `atan(1/x)` for real `x`, and otherwise `mth_atan_machine_z(1/z)`.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(ArcCot, atan(1.0 / x), mth_acot_machine_z(z))` in `src/ndkernels.c`. It is real-closed, so a real packed buffer stays real and packed. `Compile[]` lowers through the same descriptor.

**Complexity / limits.** The exact inversion does at most a few dozen table evaluations, and `exact_inverse_table_cannot_match` rejects most arguments before any of them run. The numeric path costs one `atan`. `ArcCot` is odd and discontinuous at `0`: `ArcCot[0] = Pi/2`, and the machine value follows the IEEE sign of zero, so `ArcCot[-0.] = -Pi/2`.

- `Listable`, `NumericFunction`, `Protected`.
- **Exact values** come from inverting the forward tables. `ArcCot` tries the denominators 1, 2, 3, 4, 5, 6, 8, 10 and 12; `ArcSec` and `ArcCsc` try 1, 2, 3, 4, 5, 6, 10 and 12. An argument that matches `Cot`, `Sec` or `Csc` of `n/d Pi` gives `n/d Pi` (`ArcCot[-1 + Sqrt[2]]` is `3 Pi/8`).
- **Symmetry.** `ArcCot` and `ArcCsc` are odd. `ArcSec[-x]` is rewritten to `Pi - ArcSec[x]`. An imaginary argument goes to the hyperbolic twin: `ArcCot[I y]` is `-I ArcCoth[y]`, and `ArcCsc[I y]` is `-I ArcCsch[y]`.
- **Special points.** Every infinity gives `0` for `ArcCot` and `ArcCsc`, and `Pi/2` for `ArcSec`. `ArcSec[0]` and `ArcCsc[0]` are `ComplexInfinity`, and `ArcCot[0]` is `Pi/2`. A machine zero follows its IEEE sign, so `ArcCot[-0.]` is `-Pi/2`.
- **Real domain.** `ArcCot` is real on the whole real line, with values in `(-Pi/2, Pi/2]`. `ArcSec` and `ArcCsc` are real for `|x| >= 1`. Inside `(-1, 1)` they take the complex value of `ArcCos` or `ArcSin` at `1/x`, and the machine, `N` and MPFR paths take the same side of the cut.
- **Arbitrary precision.** A real `ArcSec`/`ArcCsc` argument is computed as `atan2` of `sqrt((x - 1)(x + 1))` and `sign x`, never through a rounded `1/x`, so precision is kept next to `x = +-1`.
- **Buffers and Compile.** Each has an ND kernel in `src/ndkernels.c`: `ArcCot` is real-closed, while `ArcSec` and `ArcCsc` escape to complex. `Compile[]` lowers all three at scalar and array shapes through those kernels.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcSec](../../elementary-functions/ArcSec/), [ArcCsc](../../elementary-functions/ArcCsc/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Cot](../../elementary-functions/Cot/), [Sec](../../elementary-functions/Sec/), [Csc](../../elementary-functions/Csc/)

- Source: [`src/trig.c`](https://github.com/stblake/mathilda/blob/main/src/trig.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_arc_exact.c`](https://github.com/stblake/mathilda/blob/main/tests/test_arc_exact.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_bronstein_phase5.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_phase5.c)

## Notes & additional examples

### Notes

- `ArcCot[z]` is `ArcTan[1/z]`. It is odd, real on the real line, and discontinuous at `0`. For real `x` its values lie in `(-Pi/2, Pi/2]`: `ArcCot[-1] = -Pi/4`, not `3 Pi/4`.
- `ArcCot[0]` is `Pi/2`. A machine zero follows the IEEE sign, so `ArcCot[-0.]` is `-Pi/2` on every surface.
- Exact angles come from inverting the `Cot` table over the denominators 1, 2, 3, 4, 5, 6, 8, 10 and 12, so `ArcCot[-1 + Sqrt[2]] = 3 Pi/8`. Every infinity gives `0`, and an imaginary argument maps to `-I ArcCoth[y]`.
- The branch cuts are the imaginary-axis segment `(-I, I)`, where `1/z` lies on `ArcTan`'s cuts. `N[ArcCot[I/2]]` is `-1.5708 - 0.549306 I`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
