# Elementary Functions

## Machine overflow never leaks a libm artifact

A numeric function on a machine-precision argument whose true value over/underflows
the IEEE double range never returns a raw `inf.0`, `-inf.0`, or `nan` — those are
C-library artifacts, not Mathilda values. `Exp[800.]` promotes to an
extended-exponent machine number (`2.72…×10^347`, `MachineNumberQ → False`, as
`N[Exp[800]]` already gave); `Exp[-800.]` to `3.67…×10^-348`; a magnitude past even
MPFR's exponent range (`Exp[10^25]`) returns `Overflow[]` (`Indeterminate` for a
`NaN`). This holds for the elementary heads here (`Exp`, `Power`, `Sinh`, `Cosh`,
`Sech`, `Csch`) and the special/number-theory heads (`Gamma`, `Factorial`,
`Binomial`, `Erfi`, `Erfc`, `BesselK`, `BernoulliB`, …); see
[`special-functions.md`](special-functions.md) and the 2026-09-21 changelog.

## Trig Functions

**Audit wave 4.** Sin, Cos, Tan, Cot, Sec and Csc reduce a shift by a multiple of Pi/2: `Sin[x + Pi]` is `-Sin[x]`, `Cos[Pi/2 - x]` is `Sin[x]`, `Tan[x + Pi/2]` is `-Cot[x]`; a shift that is not a multiple of Pi/2 (`Sin[x + Pi/3]`) stays. A big exact multiple of Pi is reduced by the period first (`Sin[10^30 Pi]` is 0, `Sec[(10^30 + 1) Pi]` is -1). `Tan`/`Cot` at odd multiples of Pi/8 stay unevaluated, as in the reference (`Tan[Pi/8]`; `Tan[3 Pi/8]` is `Cot[Pi/8]`), and so does `ArcTan[1 + Sqrt[2]]` (until 2026-12 `Tan[Pi/8]` was `-1 + Sqrt[2]`).

**Canonical angle (2026-12).** A rational multiple of Pi with no closed form is put in the reference's canonical form: the angle is reduced by the period and the reflections to `(0, Pi/4]`, an angle in `(Pi/4, Pi/2)` becomes the co-function of its complement, and the sign is pulled out: `Cos[3 Pi/8]` is `Sin[Pi/8]`, `Sin[5 Pi/8]` is `Cos[Pi/8]`, `Cos[7 Pi/8]` is `-Cos[Pi/8]`, `Sin[15 Pi/7]` is `Sin[Pi/7]`, `Tan[2 Pi/7]` is `Cot[3 Pi/14]`, `Sec[5 Pi/7]` is `-Csc[3 Pi/14]`; `Sin[Pi/7]` and `Cos[2 Pi/9]` are already canonical. A Degree argument is left as written. The inverses undo any of these at a rational multiple of Pi, onto the principal branch: `ArcSin[Cos[Pi/8]]` is `3 Pi/8`, `ArcCos[Sin[Pi/7]]` is `5 Pi/14`, `ArcSin[Sin[3 Pi/7]]` is `3 Pi/7`, `ArcTan[Cot[Pi/8]]` is `3 Pi/8`. (The reference also shifts a sum, `Sin[x + 3 Pi/8]` to `Cos[Pi/8 - x]`; Mathilda does that only for multiples of `Pi/2`.) Two-argument `ArcTan[x, y]` takes exact rationals, bignums, surds and Pi when `ArcTan[y/x]` has a closed form (`ArcTan[1, -Sqrt[3]]` is `-Pi/3`). `Log[E^z]` is z for an exact complex z on the principal strip (`Log[E^(1 + I)]` is `1 + I`) and `Log[(-1)^q]` is `I Pi q` for rational -1 < q <= 1. `ArcCosh[x]` is `I ArcCos[x]` for an exact x in [-1, 1) with an exact ArcCos value (`ArcCosh[0]` is `I Pi/2`).


**Imaginary argument (2026-12).** An argument that is `I y`, or a sum every term of which is a multiple of `I`, goes to the hyperbolic twin, as in the reference: `Sin[I c + I d x]` is `I Sinh[c + d x]`, `Tan[I c + I d x]` is `I Tanh[c + d x]`, `Cos[I c - I d x]` is `Cosh[c - d x]`, `ArcTan[Tan[I c + I d x]]` is `I ArcTanh[Tanh[c + d x]]`; `Sin[1 + I x]` stays. The hyperbolic functions do the same in reverse (`Sinh[I c + I d x]` is `I Sin[c + d x]`). Rubi's hyperbolic rules integrate through `f[I c + I d x]` and rely on this to come back to hyperbolic form.

**One machine evaluation per head.** Every surface (scalar, packed, NDArray,
`Compile[]`) evaluates `Exp`, the circular and hyperbolic functions and their
inverses through one helper per head (`src/mth_machine_elem.h`): a real
argument inside the real domain takes the real libm function, anything else the
C99 complex one, with Mathilda's branch-cut side. The two families round
differently (`creal(catan(0.5))` and `atan(0.5)` differ by one ulp), so before
this the scalar and buffer answers could differ in the last bit. Signed zero is
IEEE for a real argument: `ArcCot[-0.]` is `-Pi/2`, `Arg[-0.]` is `Pi`,
`Arg[0.]` is `0.` (an exact `0` still gives `Arg[0] = 0`). A zero *part* of a
complex argument that lies on a branch cut is read as an exact zero, of either
sign, on every surface (below).
`Sin`, `Cos`, `Tan`, `Cot`, `Sec`, `Csc` and their inverses `ArcSin`, etc.

**Values on the branch cuts.** On a cut every surface (exact `N`, MPFR at any
precision, machine scalar, packed, NDArray, `Compile[]`) gives the value of the
principal-branch definition, with principal `Log`/`Sqrt` and the zero read as
exact:

| function | definition | cut | value on it |
|---|---|---|---|
| `ArcSin` | `-I Log[I z + Sqrt[1 - z^2]]` | real, `Abs[x] > 1` | `ArcSin[2] = Pi/2 - 1.317 I`, `ArcSin[-2] = -Pi/2 + 1.317 I` |
| `ArcCos` | `Pi/2 - ArcSin[z]` | real, `Abs[x] > 1` | `ArcCos[2] = 1.317 I`, `ArcCos[-2] = Pi - 1.317 I` |
| `ArcTan` | `(I/2)(Log[1 - I z] - Log[1 + I z])` | imaginary, `Abs[y] > 1` | `ArcTan[2 I] = Pi/2 + 0.549 I`, `ArcTan[-2 I] = -Pi/2 - 0.549 I` |
| `ArcSinh` | `Log[z + Sqrt[z^2 + 1]]` | imaginary, `Abs[y] > 1` | `ArcSinh[2 I] = 1.317 + Pi/2 I`, `ArcSinh[-2 I] = -1.317 - Pi/2 I` |
| `ArcCosh` | `Log[z + Sqrt[z - 1] Sqrt[z + 1]]` | real, `x < 1` | `ArcCosh[1/2] = Pi/3 I`, `ArcCosh[-2] = 1.317 + Pi I` |
| `ArcTanh` | `(Log[1 + z] - Log[1 - z])/2` | real, `Abs[x] > 1` | `ArcTanh[2] = 0.549 - Pi/2 I`, `ArcTanh[-2] = -0.549 + Pi/2 I` |

`ArcCot`, `ArcSec`, `ArcCsc`, `ArcCoth`, `ArcSech`, `ArcCsch` are the same
functions of `1/z` (`ArcCot[I/2] = -Pi/2 - 0.549 I`, `ArcCoth[1/2] = 0.549 -
Pi/2 I`). The odd functions (`ArcSin`, `ArcTan`, `ArcSinh`, `ArcTanh` and the
reciprocals of these) stay odd on the cuts. C99's `catan`/`casinh` take the
side from the sign of the zero real part instead, so the machine helpers pass
them the zero whose sign selects this side (`mth_imag_cut_side`).

**Arbitrary precision.** The MPFR complex functions (`src/numeric_complex.c`)
use cancellation-free forms (Kahan 1987): `ArcSin`, `ArcCos`, `ArcCosh` from
`Sqrt[1 -+ z]` (resp. `Sqrt[z -+ 1]`) and real `ArcTan`/`ArcSinh`; `ArcTanh`,
`ArcCoth` from `Log[((1+a)^2 + b^2)/((1-a)^2 + b^2)]/4` and an `ArcTan` of two
parts; `ArcTan`, `ArcCot`, `ArcSinh` through `z -> I z`; the reciprocal
functions from `(z -+ 1)/z`, never `1 -+ 1/z`; `Log` near `|z| = 1` through
`Log1p`. They are accurate to the working precision everywhere, including at
`10^30`, `10^-30` and `10^-25` from a branch point (`ArcSin[SetPrecision[-10^30,
40]]` was `Overflow[]`; `ArcTan` of `10^-30 I` at 30 digits had six correct).
The circular and hyperbolic `Tan`, `Cot`, `Sec`, `Csc` (and `Tanh`, ...) are
divided through by `Cosh` of the imaginary (real) part, so `Tan[SetPrecision[10^30
I, 30]]` is `I`, not `Indeterminate`.

**Features**:
- `Listable`, `NumericFunction`.
- Exact values for rational multiples of `Pi` with denominators `1, 2, 3, 4, 5, 6, 10, 12`.
- `Degree` (= `Pi/180`) is interpreted inside the argument, so `Sin[30 Degree]`
  folds to `1/2` exactly the way `Sin[Pi/6]` does. Both spellings funnel through
  one detector (`extract_pi_multiplier` in `src/trig.c`); a `c Degree` argument
  contributes an extra factor of `1/180`. `Degree` remains an opaque numeric
  constant everywhere else (`30 Degree` does not auto-expand to `Pi/6`).
- `ArcTan[x, y]` computes the quadrant-aware inverse tangent.
- `ArcTan[x, y]` with an inexact complex `x` or `y` is `-I Log[(x + I y)/Sqrt[x^2 + y^2]]` at the arguments' precision, as in the reference (`ArcTan[0.6, -1.6 I]` is `-1.5707963267948966 - 0.39422868018213514 I`).
- Numeric evaluation on `Complex[MPFR, MPFR]` (and out-of-real-domain
  MPFR arguments like `ArcSin[N[2, 50]]`) is carried at MPFR precision
  via the `numeric_mpfr_apply_complex_unary` helper rather than coerced
  to `double` through libc's `csin / ccos / ...` (see
  `src/numeric_complex.c`).

**Wrong arity.** Every elementary function validates its argument count and,
on a mismatch, emits the standard reference diagnostic on stderr and leaves
the call unevaluated (returns the expression unchanged). The unary functions
(`Sin`, `Cos`, …, `ArcSin`, …, `Exp`, `Sqrt`, and the hyperbolic set below)
use `argx`; the variadic `ArcTan` and `Log` (1 or 2 arguments) use `argt`. The
message is produced by the shared `builtin_arg_error` helper in `src/common.c`.

```
Sin[]          -> Sin::argx: Sin called with 0 arguments; 1 argument is expected.
Sin[1, 2, 3]   -> Sin::argx: Sin called with 3 arguments; 1 argument is expected.
ArcTan[1,2,3]  -> ArcTan::argt: ArcTan called with 3 arguments; 1 or 2 arguments are expected.
```

```mathematica
In[1]:= Sin[Pi/6]
Out[1]= 1/2

In[2]:= Sin[30 Degree]
Out[2]= 1/2

In[3]:= Tan[60 Degree]
Out[3]= Sqrt[3]

In[4]:= ArcTan[1, 1]
Out[4]= 1/4*Pi
```

Inverse values: ArcSin and ArcCos compare against the evaluated table values, so ArcSin[Sin[Pi/12]] = Pi/12, ArcSin[(1 + Sqrt[5])/4] = 3 Pi/10. The even and odd functions pull the sign out of an all-negative sum (Cos[-x - y] = Cos[x + y], Sin[-x - y] = -Sin[x + y]; Sin[x - y] stays). ArcCot, ArcSec and ArcCsc have docstrings.

## ArcCot, ArcSec, ArcCsc

The reciprocal inverse circular functions: `ArcCot[z]` is `ArcTan[1/z]`, `ArcSec[z]` is `ArcCos[1/z]`, and `ArcCsc[z]` is `ArcSin[1/z]`, each on the principal branch.

**Features**:
- `Listable`, `NumericFunction`, `Protected`.
- **Exact values** come from inverting the forward tables. `ArcCot` tries the denominators 1, 2, 3, 4, 5, 6, 8, 10 and 12; `ArcSec` and `ArcCsc` try 1, 2, 3, 4, 5, 6, 10 and 12. An argument that matches `Cot`, `Sec` or `Csc` of `n/d Pi` gives `n/d Pi` (`ArcCot[-1 + Sqrt[2]]` is `3 Pi/8`).
- **Symmetry.** `ArcCot` and `ArcCsc` are odd. `ArcSec[-x]` is rewritten to `Pi - ArcSec[x]`. An imaginary argument goes to the hyperbolic twin: `ArcCot[I y]` is `-I ArcCoth[y]`, and `ArcCsc[I y]` is `-I ArcCsch[y]`.
- **Special points.** Every infinity gives `0` for `ArcCot` and `ArcCsc`, and `Pi/2` for `ArcSec`. `ArcSec[0]` and `ArcCsc[0]` are `ComplexInfinity`, and `ArcCot[0]` is `Pi/2`. A machine zero follows its IEEE sign, so `ArcCot[-0.]` is `-Pi/2`.
- **Real domain.** `ArcCot` is real on the whole real line, with values in `(-Pi/2, Pi/2]`. `ArcSec` and `ArcCsc` are real for `|x| >= 1`. Inside `(-1, 1)` they take the complex value of `ArcCos` or `ArcSin` at `1/x`, and the machine, `N` and MPFR paths take the same side of the cut.
- **Arbitrary precision.** A real `ArcSec`/`ArcCsc` argument is computed as `atan2` of `sqrt((x - 1)(x + 1))` and `sign x`, never through a rounded `1/x`, so precision is kept next to `x = +-1`.
- **Buffers and Compile.** Each has an ND kernel in `src/ndkernels.c`: `ArcCot` is real-closed, while `ArcSec` and `ArcCsc` escape to complex. `Compile[]` lowers all three at scalar and array shapes through those kernels.

```mathematica
In[1]:= {ArcCot[1], ArcCot[Sqrt[3]], ArcCot[-1 + Sqrt[2]], ArcCot[0], ArcCot[Infinity]}
Out[1]= {1/4 Pi, 1/6 Pi, 3/8 Pi, 1/2 Pi, 0}

In[2]:= {ArcSec[2], ArcSec[Sqrt[2]], ArcSec[-1], ArcSec[0], ArcSec[-x]}
Out[2]= {1/3 Pi, 1/4 Pi, Pi, ComplexInfinity, Pi - ArcSec[x]}

In[3]:= {ArcCsc[2], ArcCsc[Sqrt[2]], ArcCsc[-1], ArcCsc[Infinity], ArcCsc[I]}
Out[3]= {1/6 Pi, 1/4 Pi, -1/2 Pi, 0, -I ArcCsch[1]}
```

```mathematica
In[1]:= N[{ArcCot[2], ArcSec[3], ArcCsc[3]}, 20]
Out[1]= {0.46364760900080611621, 1.2309594173407746821, 0.33983690945412193710}

In[2]:= ArcCot[{-2., -0., 0., 2.}]
Out[2]= {-0.463648, -1.5708, 1.5708, 0.463648}

In[3]:= ArcSec[{-2., 2., 0.5, -0.5}]
Out[3]= {2.0944, 1.0472, 0.0 + 1.31696*I, 3.14159 - 1.31696*I}

In[4]:= ArcCsc[{-2., 2., 0.5, -0.5}]
Out[4]= {-0.523599, 0.523599, 1.5708 - 1.31696*I, -1.5708 + 1.31696*I}

In[5]:= {ArcCot[1. + 2. I], ArcSec[1. + 1. I], ArcCsc[1. + 1. I]}
Out[5]= {0.231824 - 0.402359*I, 1.11852 + 0.530638*I, 0.452278 - 0.530638*I}
```

## Hyperbolic Functions
`Sinh`, `Cosh`, `Tanh`, `Coth`, `Sech`, `Csch` and their inverses.

**Features**:
- `Listable`, `NumericFunction`.
- Special values for `0` and `Infinity`.
- `Complex[MPFR, MPFR]` and out-of-real-domain MPFR inputs (e.g.
  `ArcCosh[N[0.5, 50]]`, `ArcTanh[N[2, 50]]`) preserve the working
  precision via the shared MPFR-complex helpers in
  `src/numeric_complex.c`.

The I Pi quarter periods are reduced: Cosh[x + I Pi] = -Cosh[x], Sinh[x + I Pi/2] = I Cosh[x], Tanh[x + I Pi/2] = Coth[x], a 2 I Pi shift drops out. Sinh[ArcCsch[x]] = Cosh[ArcSech[x]] = 1/x. An all-negative sum loses its sign as for the trig functions (Cosh[-x - y] = Cosh[x + y]).

**Wave 5 (2026-11).** Of `Log[a]`: `Sinh = (a - 1/a)/2`, `Cosh = (a + 1/a)/2`, `Tanh = (a^2 - 1)/(a^2 + 1)`, `Coth`, `Sech = 2 a/(a^2 + 1)`, `Csch` likewise (`Sech[Log[2]]` is `4/5`). A term `m I Pi` (integer `m`) in the argument is shed (`Sech[2 + I Pi]` is `-Sech[2]`), and a sum whose every term is negative pulls the sign out (`Tanh[-x - y]` is `-Tanh[x + y]`). `ArcSech` of an exact rational with an exact `ArcCosh[1/z]` evaluates (`ArcSech[2]` is `I Pi/3`). Every hyperbolic and inverse-hyperbolic head has a docstring.

## ArcSinh, ArcCosh, ArcTanh

The principal inverse hyperbolic functions, with `ArcSinh[z] = Log[z + Sqrt[z^2 + 1]]`, `ArcCosh[z] = Log[z + Sqrt[z - 1] Sqrt[z + 1]]` and `ArcTanh[z] = (Log[1 + z] - Log[1 - z])/2`. The branch-cut table in Trig Functions above gives the value on each cut.

**Features**:
- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcSinh` is real on the whole real line. `ArcCosh` is real for `x >= 1`, and `ArcTanh` for `-1 < x < 1`. Elsewhere the result is complex. Each cut is approached from the side the definition gives: `ArcCosh[-2.]` is `1.31696 + 3.14159 I`, `ArcTanh[2.]` is `0.549306 - 1.5708 I`, and `ArcSinh` and `ArcTanh` stay odd on their cuts.
- **Exact values.** `ArcSinh[0] = ArcTanh[0] = ArcCosh[1] = 0`. An imaginary argument goes through the circular inverse: `ArcSinh[I y]` is `I ArcSin[y]`, and `ArcTanh[I y]` is `I ArcTan[y]`. An exact `x` in `[-1, 1)` with an exact `ArcCos` gives `ArcCosh[x] = I ArcCos[x]`.
- **Poles and infinities.** `ArcTanh[+-1] = +-Infinity`, `ArcTanh[Infinity] = -I Pi/2`, `ArcSinh[Infinity] = ArcCosh[Infinity] = Infinity`, and `ArcSinh[ComplexInfinity] = ArcCosh[ComplexInfinity] = ComplexInfinity`. `ArcTanh[ComplexInfinity]` stays unevaluated, because the limit depends on the direction.
- **No inverse folding.** `ArcSinh[Sinh[x]]` and its siblings stay as written, since they equal `x` only on a strip. The forward compositions do fold (`Sinh[ArcSinh[x]]` is `x`).
- **Buffers and Compile.** `ArcSinh` has a real-closed ND kernel, so a real packed list stays real and packed. `ArcCosh` and `ArcTanh` have escaping kernels, whose output turns complex when any element leaves the real domain. `Compile[]` lowers all three at scalar and array shapes. The scalar, packed and compiled answers agree.

```mathematica
In[1]:= {ArcSinh[0], ArcSinh[I/2], ArcCosh[0], ArcCosh[1/2], ArcTanh[1], ArcTanh[I], ArcTanh[Infinity]}
Out[1]= {0, (1/6*I) Pi, (1/2*I) Pi, (1/3*I) Pi, Infinity, (1/4*I) Pi, (-1/2*I) Pi}

In[2]:= N[{ArcSinh[1], ArcCosh[2], ArcTanh[1/2]}, 20]
Out[2]= {0.88137358701954302523, 1.3169578969248167086, 0.54930614433405484570}

In[3]:= N[ArcCosh[2 + I], 20]
Out[3]= 1.4693517443681852733 + 0.50735630321714456304*I
```

```mathematica
In[1]:= ArcSinh[Range[-2., 2., 1.]]
Out[1]= {-1.44364, -0.881374, 0.0, 0.881374, 1.44364}

In[2]:= ArcCosh[{1., 2., 0.5, -2.}]
Out[2]= {0.0, 1.31696, 0.0 + 1.0472*I, 1.31696 + 3.14159*I}

In[3]:= ArcTanh[{0.5, 2., -2.}]
Out[3]= {0.549306, 0.549306 - 1.5708*I, -0.549306 + 1.5708*I}

In[4]:= {ArcSinh[1.5 + 2. I], ArcCosh[2. + 1. I], ArcTanh[0.5 + 1. I]}
Out[4]= {1.60041 + 0.887765*I, 1.46935 + 0.507356*I, 0.238878 + 0.847576*I}
```

```mathematica
In[1]:= {D[ArcSinh[x], x], D[ArcCosh[x], x], D[ArcTanh[x], x]}
Out[1]= {1/Sqrt[1 + x^2], 1/Sqrt[-1 + x^2], 1/(1 - x^2)}
```

## ArcCoth, ArcSech, ArcCsch

The reciprocal inverse hyperbolic functions: `ArcCoth[z]` is `ArcTanh[1/z]`, `ArcSech[z]` is `ArcCosh[1/z]`, and `ArcCsch[z]` is `ArcSinh[1/z]`, each on the principal branch.

**Features**:
- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcCoth` is real for `|x| > 1`, `ArcSech` on `(0, 1]`, and `ArcCsch` on the real line except `0`. `ArcCoth` inside `(-1, 1)` has imaginary part `-+ Pi/2`. `ArcSech` is purely imaginary on `(1, Infinity)` and has imaginary part `Pi` on `(-Infinity, 0)`. Machine, `N` and MPFR evaluation agree on the side of each cut.
- **Exact values.** `ArcCoth[0] = I Pi/2`, `ArcCoth[+-1] = +-Infinity`, `ArcSech[0] = Infinity`, `ArcSech[1] = 0` and `ArcCsch[0] = ComplexInfinity`. At every infinity `ArcCoth` and `ArcCsch` give `0`, and `ArcSech` gives `I Pi/2`. An exact rational or algebraic number whose `ArcCosh[1/z]` has a closed form gives an exact `ArcSech` (`ArcSech[-2]` is `2 I Pi/3`, `ArcSech[Sqrt[2]]` is `I Pi/4`, `ArcSech[2/Sqrt[3]]` is `I Pi/6`, `ArcSech[-Sqrt[2]]` is `3 I Pi/4`, as in the reference). `ArcCosh[I]` and `ArcSech[I]` stay unevaluated, as they do in the reference (`ArcSinh[I] = I Pi/2`, `ArcTanh[I] = I Pi/4`, `ArcCoth[I] = -I Pi/4`, `ArcCsch[I] = -I Pi/2` are exact in both). Imaginary arguments go to the circular twins: `ArcCoth[I y]` is `-I ArcCot[y]`, and `ArcCsch[I y]` is `-I ArcCsc[y]`.
- **Arbitrary precision.** A real `ArcCoth` argument is computed as `sign(x) log1p(2/(|x| - 1))/2`, and a real `ArcSech` argument with a `log1p` of an uncancelled sum. Neither forms `1/x`, so accuracy is kept next to `x = +-1`.
- **Buffers and Compile.** `ArcCsch` has a real-closed ND kernel. `ArcCoth` and `ArcSech` have escaping kernels that apply the same cut sides. `Compile[]` lowers all three at scalar and array shapes.

```mathematica
In[1]:= {ArcCoth[0], ArcCoth[1], ArcCoth[I], ArcSech[0], ArcSech[2], ArcSech[-2], ArcCsch[0], ArcCsch[2 I], ArcCsch[Infinity]}
Out[1]= {(1/2*I) Pi, Infinity, (-1/4*I) Pi, Infinity, (1/3*I) Pi, (2/3*I) Pi, ComplexInfinity, (-1/6*I) Pi, 0}

In[2]:= N[{ArcCoth[2], ArcSech[1/2], ArcCsch[1]}, 20]
Out[2]= {0.54930614433405484570, 1.3169578969248167086, 0.88137358701954302523}
```

```mathematica
In[1]:= ArcCoth[{-3., -0.5, 0.5, 2.}]
Out[1]= {-0.346574, -0.549306 + 1.5708*I, 0.549306 - 1.5708*I, 0.549306}

In[2]:= ArcSech[{0.5, 1., 2., -0.5}]
Out[2]= {1.31696, 0.0, 0.0 + 1.0472*I, 1.31696 + 3.14159*I}

In[3]:= ArcCsch[Range[0.5, 2., 0.5]]
Out[3]= {1.44364, 0.881374, 0.625145, 0.481212}

In[4]:= {ArcCoth[1. + 1. I], ArcSech[0.5 + 0.5 I], ArcCsch[1. + 1. I]}
Out[4]= {0.402359 - 0.553574*I, 1.06128 - 0.904557*I, 0.530638 - 0.452278*I}
```

```mathematica
In[1]:= {D[ArcCoth[x], x], D[ArcSech[x], x], D[ArcCsch[x], x]}
Out[1]= {1/(1 - x^2), -1/(Sqrt[-1 + 1/x^2] x^2), -1/(Sqrt[1 + 1/x^2] x^2)}
```

## Coth, Sech, Csch

The reciprocal hyperbolic functions: `Coth[z] = Cosh[z]/Sinh[z]`, `Sech[z] = 1/Cosh[z]` and `Csch[z] = 1/Sinh[z]`.

**Features**:
- `Listable`, `NumericFunction`, `Protected`.
- **Special values.** `Coth[0]` and `Csch[0]` are `ComplexInfinity`, and so are `Coth[0.]` and `Csch[0.]`. `Sech[0] = 1`, `Coth[+-Infinity] = +-1`, and `Sech` and `Csch` are `0` at `+-Infinity`.
- **Automatic rewrites**, shared with `Sinh`, `Cosh` and `Tanh` (see Hyperbolic Functions):
  - parity: `Coth` and `Csch` are odd, `Sech` is even;
  - the imaginary-unit bridge: `Coth[I y]` is `-I Cot[y]`, `Sech[I y]` is `Sec[y]`, and `Csch[I y]` is `-I Csc[y]`;
  - the `I Pi/2` quarter-period shifts (`Coth[x + I Pi/2]` is `Tanh[x]`);
  - rational functions of `a` at `Log[a]` (`Coth[Log[2]]` is `5/3`);
  - forward-of-inverse folds (`Coth[ArcTanh[x]]` is `1/x`, `Csch[ArcSinh[x]]` is `1/x`).
- **Range.** A machine `Sech` or `Csch` that underflows a double is promoted to an extended-exponent number (`Sech[800.]` is `7.33575*10^-348`), never `0.`.
- **Buffers and Compile.** Each has a real-closed ND kernel (`1/tanh`, `1/cosh`, `1/sinh`) that is the same expression as the scalar machine helper. `Compile[]` lowers all three at scalar and array shapes, and every surface agrees.

```mathematica
In[1]:= {Coth[0], Coth[Infinity], Coth[I Pi/4], Coth[Log[2]], Sech[0], Sech[I Pi/3], Sech[Log[2]], Csch[I Pi/2], Csch[Log[2]]}
Out[1]= {ComplexInfinity, 1, -I, 5/3, 1, 2, 4/5, -I, 4/3}

In[2]:= {Coth[x + I Pi/2], Sech[2 + I Pi], Coth[ArcTanh[x]], Csch[ArcSinh[x]]}
Out[2]= {Tanh[x], -Sech[2], 1/x, 1/x}

In[3]:= N[{Coth[1], Sech[1], Csch[1]}, 20]
Out[3]= {1.3130352854993313036, 0.64805427366388539957, 0.85091812823932154513}
```

```mathematica
In[1]:= Coth[Range[0.5, 2., 0.5]]
Out[1]= {2.16395, 1.31304, 1.10479, 1.03731}

In[2]:= Sech[Range[0., 2., 0.5]]
Out[2]= {1.0, 0.886819, 0.648054, 0.425096, 0.265802}

In[3]:= {Coth[1. + 1. I], Sech[1. + 1. I], Csch[1. + 1. I]}
Out[3]= {0.868014 - 0.217622*I, 0.498337 - 0.591084*I, 0.303931 - 0.621518*I}

In[4]:= {Sech[800.], Csch[-800.]}
Out[4]= {7.33575*^-348, -7.33575*^-348}
```

```mathematica
In[1]:= {D[Coth[x], x], D[Sech[x], x], D[Csch[x], x]}
Out[1]= {-Csch[x]^2, -Sech[x] Tanh[x], -Coth[x] Csch[x]}

In[2]:= Series[Coth[x], {x, 0, 5}]
Out[2]= 1/x + 1/3 x - 1/45 x^3 + 2/945 x^5 + O[x]^6
```

## Exponential and Logarithmic Functions

`Log[b, b]` is the exact `1` for an exact or symbolic `b` only. An inexact
number is computed like any other pair, so `Log[1.*^308, 1.*^308]` is the
machine `1.` every surface gives (numeric-tower review G9).
- `Exp[z]`: Natural exponential. Canonicalizes `Exp[I*q*Pi]` (rational `q`) to `(-1)^q`, matching the reference — e.g. `Exp[I Pi/5] -> (-1)^(1/5)`, `Exp[I Pi] -> -1`, `Exp[I Pi/2] -> I`. `Power[-1, q]` reduces the half/integer cases itself and leaves irreducible roots intact instead of over-eagerly expanding into trig radicals.
- `Log[z]`: Natural logarithm. For a negative integer `n` (including `BigInt`), rewrites `Log[n]` as `I Pi + Log[-n]` (principal branch). For an exact pure-imaginary argument `Complex[0, b]` with `b` a real numeric, rewrites `Log[b I]` as `Log[Abs[b]] + Sign[b] (I Pi)/2` on the principal branch (e.g. `Log[I] = (I Pi)/2`, `Log[-3 I] = -((I Pi)/2) + Log[3]`); inexact imaginaries fall through to the numeric path. For a negative MPFR real or any `Complex[MPFR, MPFR]`, evaluates `log(hypot) + i atan2` at MPFR precision, with `Log1p[|z|^2 - 1]/2` for the real part near `|z| = 1` (`Log[1 + 10^-20 I]` at 30 digits has `Re = 5.*^-41`, not `0`). `N[E^z, n]` for a complex `z` is one complex `exp`, so `N[Exp[I d], 30]` is right for a 100-digit integer `d`.
- `Log[b, z]`: Logarithm to base `b`. When `b` and `z` are exact positive
  rationals that are integer powers of one common rational, the result is the
  exact rational ratio of those powers: `Log[2, 8] = 3`, `Log[4, 8] = 3/2`,
  `Log[8, 2] = 1/3`, `Log[10, 1/100] = -2`, `Log[1/2, 8] = -3`,
  `Log[10, 10^30] = 30` (BigInts included). A positive machine real `z` in a
  numeric base is the double quotient `log(z)/log(b)`, bit for bit as the
  reference (`Log[10, 0.0081967...] = -2.086359830674748`; v0.6136).
  Otherwise `Log[z]/Log[b]`.

**One machine logarithm on every surface.** At machine precision the scalar
builtin, the packed / visible-`NDArray` kernels (`Log[z]` and `Log[b, z]`) and
the `Compile[]` VM (real and complex opcodes, scalar and rank-1) all call
`mth_log_machine_z` (`src/mth_machine_log.h`): a positive real takes libm
`log(x)`, anything else `clog(z)`. C99 does not require `creal(clog(x + 0 I))`
to equal `log(x)`, and glibc's does not (for `1 < x < 2` it rounds
`log1p((x-1)(x+1))/2`), so before this the interpreter and the ND kernel were
one ulp off the compiled code on Linux, e.g. at `Log[1.0016]`. The answers now
agree bit for bit by construction on any libm; `tests/test_logexp.c`
(`test_log_machine_surfaces_bitexact`) compares every surface against the C
library's `log` over 400 inputs.

**Zero arguments.** `Log` distinguishes exact zero (a directed limit) from
inexact zero (ambiguous direction in floating point), matching the reference:

- `Log[0]` -> `-Infinity`; `Log[b, 0]` -> `-Infinity` when `b` is a
  real-positive numeric with `b > 1` (or one of the known-positive
  symbols `E`, `Pi`), `+Infinity` when `0 < b < 1` (since `Log[b] < 0`).
- `Log[0.]` -> `Indeterminate`; `Log[b, 0.]` -> `Indeterminate` (both
  `+0.0` and `-0.0`).

**Wrong arity.** `Log` with 0, 3, or more arguments emits the standard
reference diagnostic and leaves the call unevaluated:

```
Log[]            -> Log::argt: Log called with 0 arguments; 1 or 2 arguments are expected.
Log[2, 3, 4, 5]  -> Log::argt: Log called with 4 arguments; 1 or 2 arguments are expected.
```

```mathematica
In[1]:= Log[2, 8]
Out[1]= 3

In[2]:= Exp[I * Pi]
Out[2]= -1

In[3]:= Log[-5]
Out[3]= Log[5] + (I) Pi
```

**Power/Log cancellation.** `builtin_power` recognizes a `Log` in the
exponent and strips it:

- `Exp[c Log[a]]               -> a^c`   (since `Log[E] = 1`)
- `Power[base, c Log[base, a]] -> a^c`   (the `Log[base]` denominator cancels)

Internally `Log[b, a]` is represented as `Log[a] * Log[b]^(-1)`, so
`b^Log[b, a] -> a` and `Power[10, 3 Log[10, x]] -> x^3` both fall out of the
same rule. The coefficient `c` may be any (sub-)expression; it is the
product of whatever factors remain after removing the matching `Log[a]`
and (when `base != E`) `Log[base]^(-1)` factors from the exponent.

```mathematica
In[4]:= Exp[b Log[a]]
Out[4]= a^b

In[5]:= b^Log[b, a]
Out[5]= a
```

**Log of a Power with a matching base.** `builtin_log` folds
`Log[E^k] -> k` and `Log[b, b^k] -> k` when the exponent `k` is a real
numeric (integer, bigint, rational, or real) and (for the two-argument
form) `b` is a known-positive value (positive numeric, or a symbol
like `E` / `Pi`). The real-`k` guard keeps us on the principal branch --
for complex `k` the identity `Log[b^k] = k Log[b]` can fail by a
multiple of `2 Pi i`.

```mathematica
In[6]:= Log[E^4]
Out[6]= 4

In[7]:= Log[E^(1/3)]
Out[7]= 1/3

In[8]:= Log[2, 2^(1/3)]
Out[8]= 1/3
```

**Wave 5 (2026-11).** `E^(c1 Log[a1] + ... + rest)`, each `ai` an exact number and `ci` an exact rational, splits to `a1^c1 ... E^rest`: `Exp[Log[2] + Log[3]]` is 6, `Exp[2 + Log[3]]` is `3 E^2`. A Log of a symbolic argument stays in the exponent (`E^(y + Log[x])`): splitting it undoes the exp-log normal form `E^(g Log[f])` that the limit and integration engines build, and they cycled. `Log[1/n]` is `-Log[n]` for an integer `n > 1`. `Log[E^x]` stays for symbolic `x` (the docstring said otherwise).

Exact constants: `Log[E^c]` = `c` for an exact numeric `c` whose imaginary part evaluates to `0` (`Log[E^E]` = `E`, `Log[E^Pi]` = `Pi`); `Log[-c]` = `I Pi + Log[c]` for a negative rational times positive constant factors (`Log[-E]` = `1 + I Pi`, `Log[-2/3]` = `I Pi + Log[2/3]`); `E^(x + I q Pi)` = `(-1)^q E^x` for an integer or half-integer `q` (`Exp[1 + I Pi]` = `-E`, `Exp[x + I Pi/2]` = `I E^x`), and `q` may be a big integer (`Exp[I Pi 10^20]` = `1`; `(-1)^(p/q)` with a big numerator reduces `p` mod `2q`).

## Log10 / Log2

- `Log10[z]` gives the base-10 logarithm of `z`, `Log[10, z]`.
- `Log2[z]` gives the base-2 logarithm of `z`, `Log[2, z]`.

**Features**:
- `Listable`, `NumericFunction`, `Protected`, matching the reference.
- Defined as `Log[10, z]` / `Log[2, z]`, so exact powers of the base are
  exact (`Log10[1000] = 3`, `Log10[1/100] = -2`, `Log2[1/8] = -3`) and a
  symbolic or non-power argument gives the reference's `Log[z]/Log[10]` form.
  Zero, the negative axis, complex and arbitrary-precision arguments follow
  `Log[b, z]` (`Log10[0] = -Infinity`, `Log10[0.] = Indeterminate`,
  `Log10[-1.] = 0. + 1.36438 I`).
- A negative or complex machine argument is `clog(z)/Log[b]` in one rounding,
  the form the packed/NDArray kernels and `Compile[]` use, so the surfaces
  agree bit for bit (`mth_logb_fixed_machine_z`, `src/mth_machine_log.h`).
- A positive machine real is evaluated with libm `log10` / `log2` rather than
  `log(z)/log(b)`, so an exact power stays exact: `Log10[1000.]` is `3.`, not
  `2.9999999999999996`.
- **Exact powers by bit scan** (v0.476). An exact integer `b^k` or `1/b^k` is
  recognised directly (base 2: one popcount; base 10: the trailing-zero count k
  and one comparison with 10^k), so `Log2[2^1000] = 1000` costs 0.6 µs where the
  general `Log[b, z]` power detection cost ~0.24 ms (Log2 of 2^k for k ≤ 10⁴: 2.37 s
  → 6.5 ms, the reference 0.11 s).
- **Limits** (v0.476): `Log2[Infinity] = Log2[ComplexInfinity] = Infinity`,
  `Log2[Indeterminate] = Indeterminate` (the quotient form left `Infinity/Log[2]`),
  and the same for `Log10`. `Log[ComplexInfinity]` is now `Infinity` and
  `Log[Indeterminate]` is `Indeterminate`.
- **Precision tracking** of an arbitrary-precision argument does not use the
  condition number (`Log2[3.`30]` carries 30.1 digits where the reference says
  30.04); this is the general big-float precision model, not specific to `Log2`.
- **Fast paths.** Each has an escaping NDArray kernel (libm `log10`/`log2` on
  the positive axis, `clog(z)/Log[b]` elsewhere, promoting to complex only
  when an element leaves the real axis), so `Log10` threads over a visible
  `NDArray[...]` and a packed real array stays packed. A float64 buffer tries
  the real arm over the whole buffer first and only takes the complex route
  when an element is ≤ 0 (v0.476: packed `Log2` of 10⁶ reals 3.4 ms → 1.4 ms,
  the reference 1.2 ms; `Log10` 3.3 → 2.0 ms). Both lower in
  `Compile[]` (hence auto-compile) at scalar and rank-1 array shape; the
  scalar lowering bails to the interpreter off the positive axis.

```mathematica
In[1]:= Log10[100]
Out[1]= 2

In[2]:= Log10[2.]
Out[2]= 0.30103

In[3]:= Log10[x]
Out[3]= Log[x]/Log[10]

In[4]:= Log10[1/1000]
Out[4]= -3

In[5]:= Log2[1024]
Out[5]= 10

In[6]:= Log2[{1., 2., 8.}]
Out[6]= {0.0, 1.0, 3.0}
```

## Trig / inverse-trig and hyperbolic / inverse-hyperbolic cancellation

`builtin_sin`, `builtin_cos`, ..., `builtin_csc` and their hyperbolic
counterparts fold the direct forward-of-inverse identities:

- `Sin[ArcSin[x]]   -> x`,  `Cos[ArcCos[x]]   -> x`, ...
- `Sinh[ArcSinh[x]] -> x`,  `Cosh[ArcCosh[x]] -> x`, ...

These hold identically over the complex numbers because each `ArcF` is a
right inverse of `F` by construction. The opposite direction
(`ArcSin[Sin[x]]`, etc.) is *not* folded: it only reduces to `x` on each
function's principal domain.

The two-argument form `ArcTan[x, y]` is deliberately excluded from the
`Tan[ArcTan[...]]` rule -- `Tan[ArcTan[x, y]] = y/x`, not a single
variable -- so `Tan[ArcTan[3, 4]]` stays unevaluated.

```mathematica
In[9]:= Sin[ArcSin[x^2 + 1]]
Out[9]= 1 + x^2

In[10]:= Tanh[ArcTanh[z]]
Out[10]= z

In[11]:= ArcSin[Sin[x]]
Out[11]= ArcSin[Sin[x]]
```

### Singular special values

`ArcTanh` and `ArcCoth` have poles at `±1`, and Mathilda evaluates them to the
corresponding directed infinities (matching the reference):

```mathematica
In[12]:= ArcTanh[1]
Out[12]= Infinity

In[13]:= ArcTanh[-1]
Out[13]= -Infinity

In[14]:= ArcCoth[1]
Out[14]= Infinity
```

The negative cases are reached through the odd-function fold
(`ArcTanh[-1] -> -ArcTanh[1] -> -Infinity`). These closed-form values let the
definite integrator (`Integrate`, Newton–Leibniz) detect that an antiderivative
such as `-ArcTanh[x]` blows up at an interior pole, so a divergent integral like
`Integrate[1/(x^2-1), {x, -Infinity, Infinity}]` correctly warns
`Integrate::idiv` and returns unevaluated instead of a spurious finite value.

### Values at Infinity

The inverse-trig functions fold at `±Infinity` (reference-faithful), so that both
top-level evaluation and `Limit` return closed forms:

```mathematica
In[15]:= ArcTan[Infinity]
Out[15]= Pi/2

In[16]:= ArcCot[-Infinity]
Out[16]= 0

In[17]:= ArcSec[Infinity]
Out[17]= Pi/2
```

`ArcTan[±Infinity] = ±Pi/2`, `ArcCot[±Infinity] = 0` (odd), `ArcSec[±Infinity] =
Pi/2`, `ArcCsc[Infinity] = 0`; negative arguments are reached through the
odd/`Pi`-minus fold. The circular functions `Sin`, `Cos`, `Tan`, … stay
unevaluated at real infinities (they oscillate). See `Limit` in the calculus
reference for how these feed the compose-at-infinity rule.

`ArcTan` also resolves *directionless* and *directed* infinities:
`ArcTan[ComplexInfinity] = Indeterminate` (the approach direction is unknown),
while `ArcTan[DirectedInfinity[d]] = ±Pi/2` picks the sign from the quadrant of
`d` — `Re[d] > 0 -> Pi/2`, `Re[d] < 0 -> -Pi/2`, and on the imaginary axis by
the sign of `Im[d]` (so `ArcTan[DirectedInfinity[I Sqrt[2]]] = Pi/2`). This is
what lets `Limit[2 ArcTan[Sqrt[(1 + x)/(1 - x)]], x -> 1]` reach `Pi` via the
compose-at-infinity rule.

The **reciprocal** inverse functions reduce as `f[z] = g[1/z]`, and `1/z -> 0`
for *every* flavour of infinity (`Infinity`, `-Infinity`, `ComplexInfinity`,
`DirectedInfinity[_]`), so each returns its value at `0` for any of them —
direction cannot matter:

| Function | value at any infinity | via |
|----------|----------------------|-----|
| `ArcCot`  | `0`      | `ArcTan[1/z] -> ArcTan[0]`  |
| `ArcSec`  | `Pi/2`   | `ArcCos[1/z] -> ArcCos[0]`  |
| `ArcCsc`  | `0`      | `ArcSin[1/z] -> ArcSin[0]`  |
| `ArcCoth` | `0`      | `ArcTanh[1/z] -> ArcTanh[0]` |
| `ArcCsch` | `0`      | `ArcSinh[1/z] -> ArcSinh[0]` |
| `ArcSech` | `I Pi/2` | `ArcCosh[1/z] -> ArcCosh[0]` |

The **primary** functions grow without bound, so a directionless argument maps
to `ComplexInfinity`: `ArcSin[ComplexInfinity]`, `ArcCos[ComplexInfinity]`,
`ArcSinh[ComplexInfinity]`, `ArcCosh[ComplexInfinity]`. Finally
`ArcTanh[Infinity] = -I Pi/2` and `ArcTanh[-Infinity] = I Pi/2`; `ArcTanh` at
`ComplexInfinity`/`DirectedInfinity` stays unevaluated because the value
(`∓ I Pi/2`) depends on the direction of approach.

**v0.6035.** All 36 compositions `f[g[x]]` of the six circular functions and their inverses evaluate to their principal-branch algebraic forms, e.g. `Csc[ArcSin[u]] -> 1/u`, `Sec[ArcTan[u]] -> Sqrt[1 + u^2]`, `Sin[ArcCot[u]] -> 1/(Sqrt[1 + 1/u^2] u)`, `Cos[ArcSec[u]] -> 1/u`. ArcCot, ArcSec and ArcCsc are ArcTan, ArcCos and ArcSin at `1/x`.

**Wave 5 (2026-11).** `Coth`, `Sech`, `Csch` of `ArcSinh`/`ArcCosh`/`ArcTanh` are the reciprocals of `Tanh`, `Cosh`, `Sinh` of the same call (`Csch[ArcSinh[x]]` is `1/x`). The inverse-trig tables compare canonical (evaluated) values, so `ArcTan[1 - Sqrt[2]]` is `-Pi/8` and `ArcCos[(1 + Sqrt[5])/4]` is `Pi/5`; `ArcSin`/`ArcCos` also know the odd multiples of `Pi/8` (`ArcCos[Sqrt[2 + Sqrt[2]]/2]` is `Pi/8`; `Cos[Pi/8]` itself stays, as in the reference). `ArcTan[x, y]` of exact reals without a closed form is `ArcTan[y/x]` plus the quadrant offset (`ArcTan[-1, 2]` is `Pi - ArcTan[2]`).

## TrigToExp
Converts trigonometric and hyperbolic functions in `expr` to exponentials.
- `TrigToExp[expr]`

**Features**:
- `Listable`, `Protected`.
- Operates on both circular and hyperbolic functions, and their inverses.
- Rewrites recursively, including trig heads nested inside the *argument* of an
  outer trig head — e.g. `TrigToExp[Sin[Cos[x]]]` exponentializes the inner
  `Cos[x]` as well, matching the reference semantics.
- Automatically threads over lists, equations, inequalities, and logic functions.

```mathematica
In[1]:= TrigToExp[Cos[x]]
Out[1]= 1/2 E^(-I x) + 1/2 E^(I x)

In[2]:= TrigToExp[ArcSin[x]]
Out[2]= -I Log[I x + Sqrt[1 - x^2]]

In[3]:= TrigToExp[{Sin[x], Cos[x], Tan[x]}]
Out[3]= {(-1/2*I) E^((I) x) + (1/2*I) E^((-I) x), 1/2 E^((-I) x) + 1/2 E^((I) x), (-I) E^((I) x)/(E^((-I) x) + E^((I) x)) + (I) E^((-I) x)/(E^((-I) x) + E^((I) x))}
```

A wrong argument count prints TrigToExp::argx (ExpToTrig likewise).

## ExpToTrig

An expression with no exponential or logarithm to convert is returned as
given (no `Together`/`Cancel`/`Expand` normal form); a root of unity `(-1)^r`
becomes `Cos[Pi r] + I Sin[Pi r]` (`ExpToTrig[E^(I Pi/3)]` is
`1/2 + I Sqrt[3]/2`); the log-difference rules
`Log[a + I b] - Log[a - I b] -> 2 I ArcTan[b/a]` (and the `ArcTanh` analogue)
fire only for a provably positive `a`, where they hold.
Converts exponentials in `expr` to trigonometric or hyperbolic functions.
- `ExpToTrig[expr]`

**Features**:
- `Listable`, `Protected`.
- Tries when possible to give results that do not involve explicit complex numbers.
- ExpToTrig is natively the inverse of `TrigToExp`.
- Automatically threads over lists, equations, inequalities, and logic functions.

```mathematica
In[1]:= ExpToTrig[Exp[I x]]
Out[1]= Cos[x] + I Sin[x]

In[2]:= ExpToTrig[Log[1 + I x] - Log[1 - I x]]
Out[2]= 2 I ArcTan[x]

In[3]:= ExpToTrig[Exp[I x] == -1]
Out[3]= Cos[x] + I Sin[x] == -1
```

The log differences also match under a common coefficient, which is how TrigToExp writes ArcTan and ArcTanh: ExpToTrig[TrigToExp[ArcTan[x]]] = ArcTan[x], ExpToTrig[TrigToExp[ArcTanh[x]]] = ArcTanh[x].

## TrigExpand
Expands trigonometric functions in `expr` by splitting up sums and integer
multiples that appear in arguments of circular and hyperbolic trigonometric
functions.
- `TrigExpand[expr]`

**Features**:
- `Listable`, `Protected`.
- Operates on both circular (`Sin`, `Cos`, `Tan`, `Cot`, `Sec`, `Csc`) and
  hyperbolic (`Sinh`, `Cosh`, `Tanh`, `Coth`, `Sech`, `Csch`) functions.
- Applies angle-addition formulas to `Sin[a + b + …]`, `Cos[a + b + …]`,
  `Sinh[a + b + …]`, `Cosh[a + b + …]` to a fixed point.
- Applies multiple-angle reductions to `Sin[n x]`, `Cos[n x]`, `Sinh[n x]`,
  `Cosh[n x]` for integer `n` in closed form, the imaginary and real parts of
  `(Cos[x] + I Sin[x])^n` (de Moivre; `n/2 + 1` terms):
  `Sin[n x] = Sum[(-1)^k Binomial[n, 2k+1] Cos[x]^(n-2k-1) Sin[x]^(2k+1), {k, 0, ...}]`,
  and the hyperbolic pair without the signs.  (Until 2026-11-28 a one-step
  recursion rewrote both `Sin[(n-1) x]` and `Cos[(n-1) x]`, a `2^n`-node tree:
  `TrigExpand[Sin[14 t]]` took 1.3 s, `Sin[30 t]` did not finish, and neither did
  `Simplify[3 Cos[30 t] + 5 Sin[30 t]]`, which tries `TrigExpand`.)
- `Tan`, `Cot`, `Sec`, `Csc` (and `Tanh`, `Coth`, `Sech`, `Csch`) with sum or
  integer-multiple arguments are rewritten as ratios of `Sin`/`Cos`
  (resp. `Sinh`/`Cosh`) and then expanded.
- Expands everywhere in the expression, denominators and other negative
  powers included: `TrigExpand[1/(2 + Cos[2 x])]` is
  `1/(2 + Cos[x]^2 - Sin[x]^2)`.  (Until 2026-11-28 it stopped at the first
  reciprocal: the rule list carried trig-of-inverse-trig rules such as
  `Csc[ArcSin[x_]] -> 1/x`, whose left-hand sides the evaluator rewrote to
  `1/x_` -- a rule matching every reciprocal.  Those compositions are reduced
  by the evaluator itself, and the rules now keep their left-hand sides
  unevaluated.)
- Distributes products over sums via `Expand` so the result is a flat sum of
  monomials.
- Applies the Pythagorean identities `Sin[x]^2 + Cos[x]^2 -> 1` and
  `Cosh[x]^2 - Sinh[x]^2 -> 1` as a final reduction pass, including powers of
  both identities for any integer `n >= 1`:
    - `Sin[n x]^2 + Cos[n x]^2` expands to `(Sin[x]^2 + Cos[x]^2)^n` and
      collapses to `1` via a Factor-based reduction.
    - `Cosh[n x]^2 - Sinh[n x]^2` factors as
      `(Cosh[x] + Sinh[x])^n (Cosh[x] - Sinh[x])^n` and collapses to `1`.
  Negated and scalar-weighted forms (e.g. `-Sin[n x]^2 - Cos[n x]^2`,
  `-5 (Sin[n x]^2 + Cos[n x]^2)`, `Sinh[n x]^2 - Cosh[n x]^2`) collapse to the
  expected signed constant — the Pythagorean rules match both possible signs
  that `Factor` may emerge with and allow an arbitrary remainder of factors in
  the surrounding `Times`. Expressions that contain a denominator (any
  `Power[_, negative_Integer]` subterm) skip the Factor pass so that canonical
  forms such as `(2 Cos[x] Sin[x])/(Cos[x]^2 - Sin[x]^2)` are preserved.
  Inputs without a Pythagorean-eligible squared structure (no pair
  `Sin[a]^k`/`Cos[a]^k` or `Sinh[a]^k`/`Cosh[a]^k` with the same argument and
  `k >= 2`) likewise skip the Factor pass; the multivariate polynomials that
  multi-angle expansions such as `TrigExpand[Sin[2 x + 3 y]]` produce would
  otherwise make `Factor` prohibitively slow without yielding any collapse.
  The Factor pass is also skipped when the expanded form contains more than
  two distinct squared trigonometric atoms (e.g. `Cos[x]^2`, `Sin[x]^2`,
  `Cos[y]^2`, `Sin[y]^2` together): even if a Pythagorean pair is structurally
  present, `Factor` on the resulting dense multivariate polynomial stalls
  without producing a useful collapse.
- Automatically threads over lists (via `Listable`), as well as equations,
  inequalities (`Equal`, `Unequal`, `Less`, `LessEqual`, `Greater`,
  `GreaterEqual`, `SameQ`, `UnsameQ`), and logic functions (`And`, `Or`,
  `Not`, `Xor`, `Implies`).

```mathematica
In[1]:= TrigExpand[Sin[2 x]]
Out[1]= 2 Cos[x] Sin[x]

In[2]:= TrigExpand[Sin[x + y]]
Out[2]= Cos[x] Sin[y] + Cos[y] Sin[x]

In[3]:= TrigExpand[Sin[3 x]]
Out[3]= 3 Cos[x]^2 Sin[x] - Sin[x]^3

In[4]:= TrigExpand[Cos[x + y + z]]
Out[4]= -Cos[x] Sin[y] Sin[z] - Cos[y] Sin[x] Sin[z] - Cos[z] Sin[x] Sin[y] + Cos[x] Cos[y] Cos[z]

In[5]:= TrigExpand[Sin[x]^2 + Cos[x]^2]
Out[5]= 1

In[5b]:= TrigExpand[Sin[4 x]^2 + Cos[4 x]^2]
Out[5b]= 1

In[6]:= TrigExpand[Sinh[4 x]]
Out[6]= 4 Cosh[x] Sinh[x]^3 + 4 Cosh[x]^3 Sinh[x]

In[7]:= TrigExpand[Cosh[x - y]]
Out[7]= -Sinh[x] Sinh[y] + Cosh[x] Cosh[y]

In[8]:= TrigExpand[Tanh[2 t]]
Out[8]= (2 Cosh[t] Sinh[t])/(Cosh[t]^2 + Sinh[t]^2)

In[9]:= TrigExpand[{Tan[2 x], Sinh[x + y]}]
Out[9]= {(2 Cos[x] Sin[x])/(Cos[x]^2 - Sin[x]^2), Cosh[x] Sinh[y] + Cosh[y] Sinh[x]}

In[10]:= TrigExpand[1 < Cos[x + y] < 2]
Out[10]= 1 < -Sin[x] Sin[y] + Cos[x] Cos[y] < 2
```

Hold, HoldForm and HoldComplete subexpressions are left untouched by TrigExpand, TrigFactor and TrigReduce (TrigExpand[Hold[Sin[2 x]]] = Hold[Sin[2 x]]; before, a half-applied rule Hold[Sin[(2 - 1) x] ...] leaked).

## TrigFactor

Sum-to-product: `TrigFactor[Sin[x] + Sin[y]]` is
`2 Cos[x/2 - y/2] Sin[x/2 + y/2]` (and the `Sin - Sin`, `Cos + Cos`,
`Cos - Cos` forms); `(1 - Sin[x]) (1 + Sin[x])` collapses to `Cos[x]^2`, so
`TrigFactor[Sec[x]^2 - Tan[x]^2]` is `1`. A form in a single Sin/Cos pair is
factored up to degree 12.
Factors trigonometric functions in `expr`. Broadly the functional inverse of
`TrigExpand`: combines sums of trigonometric products into angle-sum forms,
collapses Pythagorean identities (both circular and hyperbolic), recognises
the reverse of the double-angle identities, and factors polynomial structure
over the trigonometric atoms.
- `TrigFactor[expr]`

**Features**:
- `Listable`, `Protected`.
- Operates on both circular (`Sin`, `Cos`, `Tan`, `Cot`, `Sec`, `Csc`) and
  hyperbolic (`Sinh`, `Cosh`, `Tanh`, `Coth`, `Sech`, `Csch`) functions.
- Pipeline:
  1. Rewrite reciprocal heads (`Tan`, `Cot`, `Sec`, `Csc`, and their
     hyperbolic analogs) as `Sin`/`Cos`/`Sinh`/`Cosh` ratios so that `Factor`
     sees the full polynomial structure.
  2. Combine into a single rational via `Together`.
  3. Run `Factor` on the resulting rational; trigonometric atoms are treated
     as independent polynomial variables. The `Factor` pass is skipped when
     the post-`Together` form contains more than two distinct squared
     trigonometric atoms (e.g. `Sin[x]^2`, `Cos[x]^2`, `Sinh[y]^2`,
     `Cosh[y]^2` together): on such dense multivariate polynomials Factor's
     trial-division loop stalls without producing a useful factorization, and
     the identity rules in step 4 still match Pythagorean structure that
     survives in the post-`Together` factored form (e.g.
     `(Sin[x]^2 + Cos[x]^2)(Cosh[y]^2 - Sinh[y]^2)` collapses directly to
     `1` via the `Times`-context Pythagorean rules).
  4. Apply identity collapse rules via `ReplaceRepeated`: Pythagorean
     identities (`Sin^2 + Cos^2 -> 1`, `Cosh^2 - Sinh^2 -> 1`, with and
     without arbitrary coefficients), reverse angle-addition
     (`Sin[a]Cos[b] ± Cos[a]Sin[b] -> Sin[a ± b]`,
     `Cos[a]Cos[b] ± Sin[a]Sin[b] -> Cos[a ∓ b]`, and hyperbolic analogs),
     reverse double-angle (`2 Sin Cos -> Sin[2x]`,
     `Cos^2 - Sin^2 -> Cos[2x]`, `Cosh^2 + Sinh^2 -> Cosh[2x]`), and
     factored-form variants such as `(Cos - Sin)(Cos + Sin) -> Cos[2x]`,
     `(Cosh - 1)(Cosh + 1) -> Sinh^2`, and
     `(Cosh - Sinh)(Cosh + Sinh) -> 1` that arise naturally from `Factor`.
  5. Restore `Tan`/`Cot`/`Sec`/`Csc` (and hyperbolic analogs) from the
     `Sin`/`Cos` ratio form so reciprocal heads survive the round-trip.
- Two paths are tried: the primary pipeline (preserves angle-sum structure)
  and a fallback that `TrigExpand`s the argument first (catches
  cancellations that only become visible after the angle-sum is expanded,
  e.g. `Cos[x + y] + Sin[x] Sin[y] -> Cos[x] Cos[y]`). The fallback runs
  only when the primary pipeline leaves the expression unchanged, so
  structurally productive inputs (e.g. `Sin[x + y]^2 + Tan[x + y]`) avoid
  the expensive expanded-rational path. The final result is the smaller of
  the two by leaf count; ties favour the primary pipeline.
- Automatically threads over lists (via `Listable`), as well as equations,
  inequalities (`Equal`, `Unequal`, `Less`, `LessEqual`, `Greater`,
  `GreaterEqual`, `SameQ`, `UnsameQ`), and logic functions (`And`, `Or`,
  `Not`, `Xor`, `Implies`).

```mathematica
In[1]:= TrigFactor[Sin[x]^2 + Cos[x]^2]
Out[1]= 1

In[2]:= TrigFactor[Cosh[x]^2 - Sinh[x]^2]
Out[2]= 1

In[3]:= TrigFactor[2 Sin[x] Cos[x]]
Out[3]= Sin[2 x]

In[4]:= TrigFactor[Cos[x]^2 - Sin[x]^2]
Out[4]= Cos[2 x]

In[5]:= TrigFactor[Sin[a] Cos[b] + Cos[a] Sin[b]]
Out[5]= Sin[a + b]

In[6]:= TrigFactor[Cos[a] Cos[b] + Sin[a] Sin[b]]
Out[6]= Cos[a - b]

In[7]:= TrigFactor[Sin[x]^2 + Tan[x]^2]
Out[7]= Tan[x]^2 (1 + Cos[x]^2)

In[8]:= TrigFactor[Cosh[x]^2 - Cosh[x]^4]
Out[8]= -Cosh[x]^2 Sinh[x]^2

In[9]:= TrigFactor[Sin[x+y]^2 + Tan[x+y]]
Out[9]= Tan[x + y] (1 + Cos[x + y] Sin[x + y])

In[10]:= TrigFactor[Cos[x + y] + Sin[x] Sin[y]]
Out[10]= Cos[x] Cos[y]

In[11]:= TrigFactor[Cos[x]^4 - Sin[x]^4]
Out[11]= Cos[2 x]

In[12]:= TrigFactor[{Sin[x]^2 + Cos[x]^2, 2 Sinh[x] Cosh[x]}]
Out[12]= {1, Sinh[2 x]}

In[13]:= TrigFactor[Sin[x]^2 + Cos[x]^2 == 1]
Out[13]= True
```

## TrigReduce

`TrigReduce[expr]` rewrites products and integer powers of single-argument
trigonometric functions in `expr` in terms of trigonometric functions with
combined arguments. It is the inverse-of-`TrigExpand` direction for the
product/power identities: given a trigonometric polynomial, `TrigReduce`
typically yields a linear expression involving trigonometric functions
with more complicated arguments.

- `TrigReduce[expr]`

**Features**:
- Applies the classical product-to-sum identities (Sin·Cos, Sin·Sin,
  Cos·Cos, plus the four hyperbolic analogues) and the power-reduction
  identities (Sin² → (1 − Cos[2x])/2, etc., extended recursively to
  any positive integer power).
- Operates on both circular and hyperbolic functions; rewrites
  `Tan`/`Cot`/`Sec`/`Csc` (and the hyperbolic reciprocals) as `Sin`/`Cos`
  ratios before reduction, then restores the reciprocal head where the
  result has the matching shape.
- Recognises angle-addition forms produced after `Together`
  (`Sin[a]·Cos[b] + Cos[a]·Sin[b] → Sin[a + b]` and analogues), with
  sign variants and hyperbolic counterparts.
- Includes a sign-cancellation pass for the `Sin[a − b] + Sin[b − a] = 0`
  shape that arises when the product-to-sum rules bind asymmetrically;
  the same pass handles the corresponding `Cos`/`Sinh`/`Cosh` parities.
- Applies an `Expand`/`Together` cleanup at the end so trivial outer
  fractions (`1/2 (2 X + 2 Y)`) flatten while genuine rationals
  (`(3 − 4 Cos[2 x] + Cos[4 x])/2`) survive in normalised form.
- Memoised through the same `FactorMemo` mechanism used by
  `TrigExpand`/`TrigFactor`/`TrigToExp`, so repeated invocations during
  `Simplify` candidate-set search amortise.
- `Listable`, plus explicit threading over `Equal`, `Unequal`, `Less`,
  `LessEqual`, `Greater`, `GreaterEqual`, `SameQ`, `UnsameQ`, `And`,
  `Or`, `Not`, `Xor`, `Implies` (mirrors `TrigExpand` / `TrigFactor`).
- Idempotent on already-reduced inputs and a no-op on non-trig
  expressions or single trig calls of compound arguments.

```mathematica
In[1]:= TrigReduce[2 Cos[x]^2]
Out[1]= 1 + Cos[2 x]

In[2]:= TrigReduce[2 Sin[x] Cos[y]]
Out[2]= Sin[x + y] + Sin[x - y]

In[3]:= TrigReduce[2 Cosh[x] Cosh[y]]
Out[3]= Cosh[x + y] + Cosh[x - y]

In[4]:= TrigReduce[Sin[a] (Cos[b] - Sin[b]) + Cos[a] (Sin[b] + Cos[b])]
Out[4]= Cos[a + b] + Sin[a + b]

In[5]:= TrigReduce[Tan[x] + Tan[y]]
Out[5]= Sec[x] Sec[y] Sin[x + y]

In[6]:= TrigReduce[Coth[x] + Coth[y]]
Out[6]= Csch[x] Csch[y] Sinh[x + y]

In[7]:= TrigReduce[Sin[x]^4]
Out[7]= 1/8 (3 - 4 Cos[2 x] + Cos[4 x])

In[8]:= TrigReduce[2 Sin[x + y] Cos[x - y]]
Out[8]= Sin[2 x] + Sin[2 y]

In[9]:= TrigReduce[{Tan[x] + Cot[y], Tanh[x] - Coth[y]}]
Out[9]= {Cos[x - y] Csc[y] Sec[x], -Cosh[x - y] Csch[y] Sech[x]}

In[10]:= TrigReduce[4 Sin[x]^4 == 1 && 2 Cos[x]^2 >= 1]
Out[10]= 1/2 (3 - 4 Cos[2 x] + Cos[4 x]) == 1 && 1 + Cos[2 x] >= 1
```

`TrigReduce` is also offered as a `Simplify` transform: when the search
sees an angle-addition expansion such as
`Sin[a] (Cos[b] − Sin[b]) + Cos[a] (Sin[b] + Cos[b])`, the reduced form
`Cos[a + b] + Sin[a + b]` has fewer leaves and the score-gate selects
it.

## Piecewise and Rounding Functions
`Floor`, `Ceiling`, `Round`, `IntegerPart`, `FractionalPart`.

An exact numeric quantity whose value is complex rounds part by part, certified
by two agreeing precisions as for a real one: `Ceiling[Pi + I E]` is `4 + 3 I`,
`Floor[Sqrt[-2]]` is `I`, `Round[(-3)^(2/3)]` is `-1 + 2 I`.

**Features**:
- `Listable`.
- Applied component-wise to `Complex` numbers.
- `Round` rounds to the nearest even integer for ties.
- A machine real whose result lies beyond ±2^63 gives the exact integer value of
  the double (`Floor[5.*^19]` → `50000000000000000000`), the same as an
  arbitrary-precision argument. The packed, `NDArray` and `Compile` forms agree. In
  compiled code an out-of-range result falls back to the interpreter, and a
  compiled `Round` also rounds ties to even.
- `Floor[x, a]` returns the greatest multiple of `a` $\le x$.
- **Exact real numeric arguments** that no leaf branch resolves (e.g. `Pi`, `E`, surds, and products such as `10000000 3^(2/3)` or `25000000000000000000 Pi`) are numericalized to MPFR at increasing precision and reduced to the exact integer. The result is only accepted once two successive precisions (starting at 256 bits, doubling to a 65536-bit cap) agree on the integer — an interval-style certification that never returns a wrong answer; a value that cannot be certified (or is not a pure real number) is left unevaluated. For `FractionalPart` the answer is kept exact as `x - IntegerPart[x]` (matching the reference).
- **Exact complex numeric arguments** (`Round[Sqrt[2] + I Pi]`, `Round[I Sqrt[2]]`,
  `Floor[E + I Pi]`) act on the real and imaginary parts separately, each certified
  by the real path: `1 + 3 I`, `I`, `2 + 3 I`.

**Symbolic simplifications** (`Floor`, `Ceiling`, `Round` only -- `IntegerPart` and `FractionalPart` are excluded):

*Sign extraction* -- pulls a leading `-1` out through the rounding head, swapping `Floor`/`Ceiling` (and leaving `Round` unchanged):
- `Floor[-x]   :> -Ceiling[x]`
- `Ceiling[-x] :> -Floor[x]`
- `Round[-x]   :> -Round[x]`

The trigger is `expr_is_superficially_negative`, so `Floor[-2 x]` and `Ceiling[-3 x y]` reduce as well.

*Idempotency / composition* -- the inner expression is already an integer, so the outer rounding is a no-op:
- `Floor[Floor[x]]   :> Floor[x]`
- `Ceiling[Ceiling[x]] :> Ceiling[x]`
- `Round[Round[x]]   :> Round[x]`
- `Floor[Ceiling[x]] :> Ceiling[x]`
- `Ceiling[Floor[x]] :> Floor[x]`
- `Floor[Round[x]]   :> Round[x]`
- `Ceiling[Round[x]] :> Round[x]`
- `Round[Floor[x]]   :> Floor[x]`
- `Round[Ceiling[x]] :> Ceiling[x]`

These rules compose under fixed-point evaluation, so e.g. `Ceiling[Floor[Ceiling[x]]] -> Ceiling[x]`, and `Floor[-x] + Ceiling[x] -> 0`.

```mathematica
In[1]:= Round[2.5]
Out[1]= 2

In[2]:= Round[3.5]
Out[2]= 4

In[3]:= Floor[-x] + Ceiling[x]
Out[3]= 0

In[4]:= Ceiling[Floor[Ceiling[x]]]
Out[4]= Ceiling[x]

In[5]:= Round[10000000*3^(2/3)]
Out[5]= 20800838

In[6]:= Round[25000000000000000000 Pi]
Out[6]= 78539816339744830962

In[7]:= FractionalPart[10000000*3^(2/3)]
Out[7]= -20800838 + 10000000 3^(2/3)
```

- **Exact non-real numeric arguments** (`Sqrt[2] + I Pi`, `Sqrt[-2]`) act on the real
  and imaginary parts, split exactly by `Re` / `Im`: `IntegerPart[Sqrt[2] + I Pi]` is
  `1 + 3 I`, as for a `Complex` literal. Floor, Ceiling, Round and FractionalPart alike.

## UnitTriangle, HeavisideLambda, HeavisidePi

`UnitTriangle[x]` (and the same function `HeavisideLambda[x]`) is the triangle
pulse `Max[0, 1 - Abs[x]]`; `HeavisidePi[x]` is the open box, `1` for
`Abs[x] < 1/2` and `0` for `Abs[x] > 1/2`, with no value at the jump points
`x = -1/2, 1/2` (left unevaluated for an exact `1/2` and a machine `0.5`
alike; `UnitBox` is the closed box).  The multi-argument forms are products.

**Features**:
- `Listable`, `NumericFunction`, `Orderless`, `Protected`: numeric at numeric
  arguments, so `NumericQ`, `N` and `NIntegrate` treat them as functions.
- `UnitTriangle` carries the argument's exactness (`UnitTriangle[1/2]` is
  `1/2`, `UnitTriangle[0.25]` is `0.75`); `HeavisidePi` is the exact Integer
  `0` or `1`.  Non-real and undecidable arguments are left unevaluated.
- **Fast paths.** One machine helper per function (`src/piecewise.c`) is the
  scalar path, the NDArray / packed kernel (`UnitTriangle` real-closed like
  `Ramp`; `HeavisidePi` narrowing like `UnitBox`, with an int64 arm) and the
  `Compile[]` lowering (scalar and rank-1).  `HeavisidePi`'s helper declines
  at `|x| == 1/2`: the packed array then answers on the List path, and a
  compiled call falls back to the interpreter (the generic narrowing opcode
  `OP_KERN_RI`), so every surface leaves that element unevaluated.
- `Integrate` rewrites them into `UnitStep` / `Ramp` / `Abs` (Piecewise
  method); `NIntegrate` splits at their kinks and jumps.

```mathematica
In[1]:= NIntegrate[UnitTriangle[x] Cos[x], {x, -2, 2}]
Out[1]= 0.919395
```

**Two-argument forms on every surface.** `UnitTriangle[x, y]`,
`HeavisideLambda[x, y]` and `HeavisidePi[x, y]` (the products of the
one-argument values) have binary kernels and `Compile[]` lowerings (HeavisidePi
through the narrowing `KERN2_RI` / `KERN2_II` opcodes). A machine-real call is
the product of the machine values, as the kernels compute it: `UnitTriangle[0.3,
1]` is `0.` (it was the exact 0 of the zero factor, which no buffer can carry);
`HeavisidePi[0.5, 2.]` is still 0 (a zero factor decides the product even when
another sits on a jump).

## UnitBox

`UnitBox[x]` is the rectangular pulse (box) function: `1` for
$-\frac{1}{2} \le x \le \frac{1}{2}$ and `0` otherwise. The boundary is closed
at both endpoints, matching the `UnitStep[0] = 1` convention below.

**Features**:
- `Listable`, `NumericFunction`, `Orderless`, `Protected`, matching
  the reference. `Orderless` reflects the variadic multidimensional box
  (`UnitBox[x, y, ...]`, like `UnitStep`). The multi-argument form is the
  product of the one-argument boxes (`UnitBox[0.2, -0.5] = 1`,
  `UnitBox[x, 2] = 0`, `UnitBox[x, y]` stays); a machine-real call folds the
  machine box, which is what its binary narrowing kernel (packed / `NDArray`) and
  `Compile[]` (`KERN2_RI` / `KERN2_II`) compute.
- The result is **always exact** -- an integer `0` or `1` -- for real numeric
  input, including `Real`/`MPFR` arguments.
- Implemented by reusing `UnitStep`'s sign classifier twice, on `x + 1/2` and
  `1/2 - x`: `x` is in range iff neither shifted value is negative. **Exact
  symbolic real arguments** (`Pi`, `Sqrt[2]`, ...) are therefore resolved by
  the same numerical certification `UnitStep` and `Ramp` use.
- Non-real arguments (a `Complex` with non-zero imaginary part) and
  unresolved symbolic arguments are left unevaluated.
- **Fast paths.** `UnitBox` has a narrowing NDArray kernel (`1` iff
  `-1/2 <= x <= 1/2`, an exact integer, real→int and int→int arms like
  `UnitStep`/`Sign`/`Floor`), so it threads over a visible `NDArray[...]` and
  reads a packed buffer directly; it is on the `AWARE` / `INT64_OK` lists in
  `src/pack.c`, and a packed or int64 array stays packed and exact. It also
  lowers in `Compile[]` (and therefore auto-compiles), scalar and rank-1 array,
  as `(x >= -1/2) (x <= 1/2)` typed as an Integer. The scalar interpreter path
  still reuses `UnitStep`'s sign classifier for exact symbolic-real
  certification.
- Does **not** thread through `Interval` in this version: `Floor`/`Ceiling`
  are the only piecewise functions here that do, because `Interval`
  threading only supports monotone functions, and `UnitBox` (a two-sided box)
  isn't one.

```mathematica
In[1]:= UnitBox[0]
Out[1]= 1

In[2]:= UnitBox[1/2]
Out[2]= 1

In[3]:= UnitBox[-1/2]
Out[3]= 1

In[4]:= UnitBox[0.6]
Out[4]= 0

In[5]:= UnitBox[{-1, -0.5, 0, 0.5, 1}]
Out[5]= {0, 1, 1, 1, 0}

In[6]:= UnitBox[Pi]
Out[6]= 0

In[7]:= UnitBox[x]
Out[7]= UnitBox[x]
```

Integrate takes UnitBox[u] as UnitStep[u + 1/2] - UnitStep[u - 1/2] (equal almost everywhere): Integrate[UnitBox[x], {x, -1, 1}] = 1.

## Unitize

`Unitize[x]` is `0` when `x` is zero and `1` for any other number.
`Unitize[x, dx]` is `0` when `Abs[x] < dx` and `1` otherwise.

**Features**:
- `Listable`, `Protected`.
- The result is **always the exact Integer** `0` or `1`, whatever the
  argument: Integer, Rational, Real, arbitrary-precision, Complex
  (`Unitize[1 + I]` is `1`, `Unitize[0. + 0. I]` is `0`), so
  `Unitize[{1., 0.}]` is `{1, 0}`. `-0.` and an arbitrary-precision zero
  are zero. `Infinity`, `-Infinity` and `ComplexInfinity` give `1`;
  `Indeterminate` is left unevaluated.
- **Closed-form numeric arguments** (`Pi`, `Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]`,
  `Sin[1]^2 + Cos[1]^2 - 1`) are decided by the same exact / certified-numeric
  zero test `Equal` uses on numeric constants (`zero_test_decide`); an
  undecided test leaves the call unevaluated. Symbolic arguments stay
  unevaluated.
- **Threshold form.** `dx` must be a positive real (exact, machine,
  arbitrary-precision, or a closed-form constant such as `Pi`); a numeric
  `dx <= 0` issues `Unitize::post` ("The threshold `dx` should be positive.")
  and leaves the call unevaluated, as do a symbolic, complex or infinite `dx`.
  Exact operands compare exactly (`Unitize[-3, 3]` is `1`,
  `Unitize[Pi - 355/113, 1/10^9]` is `1`); `x` complex compares its modulus
  (`Unitize[1 + I, 2]` is `0`). Wrong arity issues `Unitize::argt`.
- **Fast paths.** The machine arithmetic lives in four helpers in
  `src/piecewise.c` (`unitize_machine_r/_i/_tol_r/_tol_i`) that are at once the
  scalar builtin's machine path and the narrowing NDArray kernels (`NDKU_Unitize`
  real→int and int→int; `NDKB_Unitize` with a broadcast threshold), so a machine
  scalar, an unpacked List, a packed List, a visible `NDArray` and a
  `SparseArray` (whose value buffer threads through the same kernel) agree bit
  for bit. `Unitize` is on `INT64_OK` in `src/pack.c`: a packed float64 or int64
  buffer maps to a packed int64 buffer. An int64 buffer with a **Real**
  threshold, a complex buffer, a NaN, or a non-positive threshold declines and
  the List path answers (and issues `Unitize::post` per element).
- **Compile.** Lowers at scalar (`_Integer`, `_Real`, `_Complex`) and rank-1
  array shapes, typed Integer: `Unitize[x]` as `x != 0` (modulus for complex),
  `Unitize[x, dx]` as `Abs[x] >= dx` (`x >= dx || x <= -dx` for two machine
  integers, so `-2^63` cannot overflow an `Abs`), an array argument through the
  same narrowing kernels. A run-time threshold `<= 0` hands the call back to the
  interpreter (`OP_FAIL`), which issues `Unitize::post`.

```
In[1]:= Unitize[{0, 1/2, 2.5, 0., -0., 1 + I, 0. + 0. I}]
Out[1]= {0, 1, 1, 0, 0, 1, 0}

In[2]:= Unitize[0.001, 0.01]
Out[2]= 0

In[3]:= Unitize[{0.5, 2.}, 1]
Out[3]= {0, 1}

In[4]:= Unitize[Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]]
Out[4]= 0

In[5]:= Unitize[Pi, 4]
Out[5]= 0

In[6]:= Unitize[1, 0]
Unitize::post: The threshold 0 should be positive.
Out[6]= Unitize[1, 0]

In[7]:= Unitize[x]
Out[7]= Unitize[x]
```

## UnitStep

`UnitStep[x]` is the unit step (Heaviside) function: `0` for $x < 0$ and `1`
for $x \ge 0$. The value at zero is `1`.

`UnitStep[x1, x2, ...]` is the multidimensional unit step, equal to `1` only
when none of the `xi` are negative, and `0` otherwise (it behaves as the
product of the per-argument `UnitStep[xi]`). `UnitStep[]` is `1`.

**Features**:
- `Listable`, `NumericFunction`, `Orderless`, `Protected`.
- The result is **always exact** -- an integer `0` or `1` -- for real numeric
  input, including `Real`/`MPFR` arguments (e.g. `UnitStep[{-1.6, 3.2}]` gives
  `{0, 1}`).
- **Exact symbolic real arguments** (`Pi`, `Sqrt[2]`, `E - 3`, ...) are
  resolved by the certified sign `Positive` uses: a rigorous ball evaluation,
  else an MPFR-resolved comparison or the exact zero test. This separates tight
  cases such as `Sqrt[2] - 99/70` ($\approx -6.4\times10^{-5}$) from zero
  without ever guessing, and recognises an exact zero:
  `UnitStep[Sqrt[5 + 2 Sqrt[6]] - Sqrt[2] - Sqrt[3]]` is `1` (UnitStep#1; the
  old agreement of two MPFR precisions took rounding noise for a sign). An
  argument whose sign cannot be certified is left unevaluated.
- Non-real arguments (a `Complex` with non-zero imaginary part) and unresolved
  symbolic arguments are left unevaluated. In a multidimensional call the
  proven-non-negative arguments are dropped (they contribute a factor of `1`),
  so e.g. `UnitStep[1, x]` reduces to `UnitStep[x]`.

**Derivative** -- via the product rule, each argument contributes
`Piecewise[{{Indeterminate, xi == 0}}, 0]`:

```mathematica
In[1]:= UnitStep[0]
Out[1]= 1

In[2]:= UnitStep[1, Pi, 5.3]
Out[2]= 1

In[3]:= UnitStep[{-1.6, 3.200000000000}]
Out[3]= {0, 1}

In[4]:= UnitStep[Sqrt[2] - 99/70]
Out[4]= 0

In[5]:= D[UnitStep[x], x]
Out[5]= Piecewise[{{Indeterminate, x == 0}}, 0]

In[6]:= D[UnitStep[x, y, z], z]
Out[6]= UnitStep[x, y] Piecewise[{{Indeterminate, z == 0}}, 0]
```

## Ramp

`D[Ramp[x], x]` is `Piecewise[{{0, x < 0}, {1, x > 0}}, Indeterminate]`, and a
definite `Integrate` splits at the kink (`Integrate[Ramp[x], {x, -1, 2}]` is 2).

`Ramp[x]` is the positive part of `x`: `x` for $x \ge 0$ and `0` for $x < 0$.
It is the standard spelling of a rectified linear unit, and the vectorised form
`Ramp[list]` is how array code writes one.

**Features**:
- `Listable`, `NumericFunction`, `Protected`.
- The zero returned for a negative argument carries the **argument's own
  exactness**: `Ramp[-1.]` is `0.` and `Ramp[-3]` is the exact `0`. A `Real`
  list therefore maps to a `Real` list and an integer list to an integer one,
  with no mixed-head result -- unlike `Clip`, which returns the *bound* at a
  clipped position and so can put an exact `Integer` into a machine-real answer.
- **Exact symbolic real arguments** are resolved by the same numerical
  certification `UnitStep` uses, so `Ramp[Sqrt[2] - 1]` gives `-1 + Sqrt[2]`
  and `Ramp[1 - Sqrt[2]]` gives `0`.
- Non-real arguments (a `Complex` with non-zero imaginary part) and symbolic
  arguments whose sign cannot be certified are left unevaluated.
- A packed list of `Real`s is handled by a threaded buffer kernel (see
  [`packed-arrays.md`](packed-arrays.md)); an integer buffer materialises, which
  changes speed and not the answer.

```mathematica
In[1]:= Ramp[{-1., 0., 2.5}]
Out[1]= {0., 0., 2.5}

In[2]:= Ramp[{-3, 0, 4}]
Out[2]= {0, 0, 4}

In[3]:= Ramp[{-1/2, 3/4}]
Out[3]= {0, 3/4}

In[4]:= Ramp[1 - Sqrt[2]]
Out[4]= 0

In[5]:= Ramp[1. + 2. I]
Out[5]= Ramp[1. + 2. I]
```

## Chop

`Chop[expr]` replaces approximate real numbers in `expr` whose absolute
value is below `10^-10` by the exact integer `0`.

`Chop[expr, delta]` uses `|delta|` as the threshold instead of the
default.

**Features**:
- `Protected`.
- Walks the entire expression tree, so small real-valued subterms inside
  arbitrary heads, lists, and held forms are all chopped.
- Exact numbers (`Integer`, BigInt, `Rational`, symbolic constants) and
  symbolic input pass through untouched.
- `delta` may be any real numeric quantity — `Integer`, `Real`,
  `Rational[n, d]`, BigInt, `MPFR` (when `USE_MPFR=1`), or a symbolic constant
  such as `Pi/10^6` (numericalized to a machine real); its absolute value is the
  effective tolerance. A complex or symbolic `delta` leaves the call
  unevaluated.
- **Packed/NDArray fast path** (packed-aware): a machine buffer is scanned and
  kept untouched when nothing chops (the common cleanup call); a chopping rank-1
  buffer builds the exact mixed `{…, 0, …}` result in one pass, else it degrades
  to the list path. See [packed arrays](packed-arrays.md).
- **`Compile[]`/auto-compilation**: `Chop[x]` / `Chop[x, δ]` lower to the
  branchless `x * (Abs[x] >= |δ|)`, returning a machine `0.` where the
  interpreter gives the exact `Integer 0`; a machine integer is the identity.
  `δ` is any real scalar operand: a machine literal, an exact one (`10^-6`,
  `1/1000`, `Pi/10^6` — folded to a machine constant), or a runtime argument.
  A rank-1 array maps the scalar lowering over the buffer.

**Complex handling**.  `Complex[re, im]` whose components are both
machine reals is the "machine complex" case and gets the reference's
special treatment:

| `re` below tolerance | `im` below tolerance | result |
|----------------------|----------------------|--------|
| yes                  | yes                  | exact integer `0` |
| no                   | yes                  | `re` (Complex wrapper dropped, machine real survives) |
| yes                  | no                   | `Complex[0., im]` &mdash; the real part is the machine zero `0.0`, not an exact `0`, preserving the machine-complex shape |
| no                   | no                   | unchanged |

When `Complex[re, im]` has at least one exact component (e.g.
`Complex[1, 1.*^-12]`), Chop recurses into each part normally: a tiny
`Real` becomes the exact integer `0`, and `builtin_complex` then
collapses `Complex[r, 0]` to `r` on the next evaluator pass.

```mathematica
In[1]:= Chop[Exp[N[Range[4] Pi I]]]
Out[1]= {-1., 1., -1., 1.}

In[2]:= Chop[N[Pi] - Rationalize[N[Pi], 10^-12]] === 0
Out[2]= True

In[3]:= Chop[N[Pi] - Rationalize[N[Pi], 10^-12], 10^-14] === 0
Out[3]= False

In[4]:= Chop[10.^-12 + 2. I]
Out[4]= 0. + 2. I

In[5]:= Chop[2. + 10.^-12 I]
Out[5]= 2.
```

## Clip

When `x` and a bound are both exact and agree to double resolution, the
comparison is made exactly: `Clip[10^20 + 1, {0, 10^20}]` is `10^20`.

`Clip[x]` clamps a numeric value to the closed interval `[-1, 1]`.

`Clip[x, {min, max}]` clamps to `[min, max]`.

`Clip[x, {min, max}, {vmin, vmax}]` returns `vmin` when `x < min`,
`vmax` when `x > max`, and `x` otherwise.  The replacement values
need not be numeric.

**Features**:
- `NumericFunction`, `Protected`.
- Threads over a `List` in the first argument: `Clip[{x1, x2, ...}, ...]`
  maps Clip element-wise over the list.  The `{min, max}` and
  `{vmin, vmax}` configuration lists are explicitly **not** threaded
  over -- threading is implemented inside the builtin (not via the
  `Listable` attribute) so the bounds and replacement lists stay intact.
- Symbolic numeric constants (`Pi`, `E`, etc.) are numericalized via
  `N` only to decide which side of the interval `x` lies on; the
  original symbolic `x` is returned when `min <= x <= max`, never
  the numeric approximation.
- `Infinity` and `-Infinity` are handled directly: `Clip[Infinity]`
  yields `vmax` (or the default `1`), `Clip[-Infinity]` yields `vmin`.
- An **infinite bound** means "no limit on that side":
  `Clip[x, {0., Infinity}]` is the positive part and `Clip[x, {-Infinity, 1.}]`
  caps from above only. An infinite bound is never attained, so it cannot put
  its own head into the answer and the result keeps the input's exactness --
  `Clip[{-2., 0.5, 3.}, {0., Infinity}]` is `{0., 0.5, 3.}`, all `Real`. A
  *finite exact* bound beside `Real` data still returns that exact bound where
  it clips (`Clip[{-2., 0.5}, {0, Infinity}]` gives `{0, 0.5}`), which is why
  the two are gated separately on the packed path.
- **Packed/NDArray fast path** (packed-aware): `Real` bounds stay on the buffer;
  against an exact bound a three-way scan keeps a buffer when nothing clips (the
  `Real` input) or when **everything** clips to a finite exact-`Integer` bound (a
  uniform `int64` buffer), and degrades to the list path only for a mixture. See
  [packed arrays](packed-arrays.md).
- **`Compile[]`/auto-compilation**: `Clip[x]` (default bounds) and
  `Clip[x, {lo, hi}]` (`Real` bounds) lower to `Min[Max[x, lo], hi]` → `Real`.
- Complex (non-real) input emits a one-shot `Clip::ncompl` warning and
  the call stays unevaluated.  Use `Re[z]`, `Im[z]` to clip the parts
  separately.
- Symbolic input for which the position cannot be decided
  numerically (e.g. `Clip[a]`) stays unevaluated so user-supplied
  rules can intercept it.

```mathematica
In[1]:= Clip[7.5]
Out[1]= 1

In[2]:= Clip[-5/2, {-2, 2}]
Out[2]= -2

In[3]:= Clip[Pi, {-9, 7}, {11, 28}]
Out[3]= Pi

In[4]:= Clip[{-2, 0, 2}]
Out[4]= {-1, 0, 1}

In[5]:= Clip[Infinity]
Out[5]= 1

In[6]:= Clip[2 - 3 I]
Clip::ncompl: Symbolic or noncomplex numerical arguments are expected.
Out[6]= Clip[2 - 3 I]

In[7]:= Clip[Re[2 - 3 I]] + Clip[Im[2 - 3 I]] I
Out[7]= 1 - I

In[8]:= N[Clip[1/11, {1/7, 5}], 50]
Out[8]= 0.14285714285714285714285714285714285714285714285714
```


## Rationalize

`Rationalize[x]` converts each approximate number in `x` to a nearby rational
`p/q` from its continued fraction, but only when the convergent is a genuine
match (below); otherwise the number is left alone. `Rationalize[x, dx]` gives
the rational with the smallest denominator within `dx` of `x`.
`Rationalize[x, 0]` converts any approximate number to the first convergent of
its exact value within `2^-precision |x|`.

**Features**:
- `Protected`. Threads over the structure of `x` (`Plus`, `Times`, `Complex`,
  lists, ...); held forms are not entered. In the tolerance and zero forms a
  numeric quantity (`Pi`, `Sqrt[2]`, `Exp[Sqrt[2]]`) is numericalised and
  converted as a unit.
- **Exact arithmetic throughout** (v0.6178). A machine or arbitrary-precision
  number is a dyadic rational `m 2^e`, and every mode works on that exact value
  in GMP rationals, so nothing rounds:
  - every magnitude is handled, from subnormals to `1.*^308`; in the tolerance
    and zero forms a number whose unit in the last place is at least 1 is an
    integer and is returned exactly;
  - an arbitrary-precision number keeps its own precision:
    `Rationalize[N[Pi, 30], 0]` is within `2 10^-30` of `Pi`;
  - the tolerance may be any exact or approximate number, bignum denominators
    included (`Rationalize[N[Pi, 30], 10^-20]`). When it is finer than a machine
    number resolves, a numeric quantity is numericalised at enough precision to
    meet it (`Rationalize[Sqrt[2], 10^-30]`);
  - exact numbers are converted exactly in the tolerance form
    (`Rationalize[10^30 + 1, 1/2]`) and unchanged otherwise.
- **No tolerance** (2026-12, measured on the reference kernel: it agrees on all
  962 probes, machine numbers with 1 to 9 decimals, random doubles, magnitudes
  `1e-20` to `1e12`, and 20, 30 and 50 digit numbers). The convergents `p/q`
  of the exact value are walked and the first one that passes all three tests
  is taken, with `prec` the precision in bits (53, or `d log2 10` for `d`
  digits):
  1. `|p/q - x| < 10^-4 / q^2`;
  2. `|p/q - x| < 2^(12 - prec) |x|`: `p/q` agrees with `x` to all but its
     last 12 bits. A rational that is merely close is not what the digits of
     `x` say: `Rationalize[1.23456789]` stays (the convergent `100/81` passes
     test 1 only), as do `Rationalize[1.0000001]` and `Rationalize[0.333333]`,
     and `Rationalize[0.142857]` is `142857/1000000`, not `1/7`;
  3. `q^2 |x| <= 2^(prec - 15)`, the noise threshold: past it a "match" is an
     artefact of the last bits. So `N[Pi]` and `1.*^12` are left alone,
     `1.*^11` and `2.^38` become integers, and `N[1234567/7654321, 40]` is
     recovered while its machine value is not.
  Before 2026-12 only test 1 applied, with a looser threshold and the integer
  convergent always eligible (`Rationalize[1.23456789]` was `100/81`,
  `Rationalize[1.*^12]` was `1000000000000`).
- **`dx = 0`.** The first convergent of the exact value within `2^-prec |x|`:
  `Rationalize[1.000000001, 0]` is `999999918/999999917`,
  `Rationalize[N[E], 0]` is `325368125/119696244`. The reference always answers
  a convergent; this bound reproduces 96% of its machine answers and 94 of 98
  arbitrary-precision ones, the rest differing in which of two neighbouring
  convergents, both within an ulp, is taken. (Before 2026-12 the answer was the
  simplest rational inside the rounding interval, often an intermediate
  fraction such as `999999808/999999807`.)
- **Known difference, `dx > 0` with negative `x`.** The reference's answer for
  a negative `x` is not the negative of its answer for `-x`
  (`Rationalize[-0.3231, 1/100]` is `-8/25`, `Rationalize[0.3231, 1/100]` is
  `6/19`), and for some small tolerances it returns the `dx = 0` answer rather
  than the smallest denominator. No rule reproducing this was found, so
  Mathilda keeps the smallest denominator, symmetric in the sign.
- A non-numeric or negative tolerance leaves the call unevaluated.

```mathematica
In[1]:= Rationalize[6.75]
Out[1]= 27/4

In[2]:= Rationalize[N[Pi]]
Out[2]= 3.14159

In[3]:= Rationalize[N[Pi], 0]
Out[3]= 245850922/78256779

In[4]:= Rationalize[Pi, 1/100]
Out[4]= 22/7

In[5]:= Rationalize[1.2 + 6.7 x]
Out[5]= 6/5 + (67 x)/10

In[6]:= N[Pi - Rationalize[N[Pi, 30], 0], 5]
Out[6]= -1.4066*10^-30

In[7]:= Rationalize[1.*^20, 0]
Out[7]= 100000000000000000000

In[8]:= {Rationalize[1.23456789], Rationalize[0.142857], Rationalize[1.000000001, 0]}
Out[8]= {1.23457, 142857/1000000, 999999918/999999917}
```

## Special values at poles and infinities (audit Wave 3, S11)

The `Indeterminate`/infinity semantics shared by every `NumericFunction` (the
special-value table, the direction-reading `Abs`/`Re`/`Im`/`Sign`/`Arg`/`Conjugate`,
and inexact poles answering the exact call's infinity) are described under
**Indeterminate and the infinities as arguments** in `arithmetic.md`. The per-head
rules added with it:

- `Log[0``10]`, `Log10[0``10]`, `Log2[0``10]`: an arbitrary-precision zero is the same
  fuzzy zero as `0.`, so `Indeterminate` (it was `Overflow[]`).
- `Log[0, 0]` and `Log[1, 1]` are the forms `Log[0]/Log[0]` and `0/0`: `Indeterminate`
  with the messages of that quotient (the `Log[b, b] = 1` rule no longer applies at
  `b = 0, 1`). `Log[1, z]` is `ComplexInfinity`.
- `Log10` and `Log2` of any infinity are `Infinity`.
- At an exact `0`: `ArcSec[0]`, `ArcCsc[0]` and `ArcCsch[0]` are `ComplexInfinity`,
  `ArcSech[0]` is `Infinity` (the real part of `Log[2/z]` grows, the imaginary part
  stays bounded) and `ArcCoth[0]` is the principal value `I Pi/2` (as `ArcCoth[0.]`).
- `ArcTan[0, 0]` is `Indeterminate` with `ArcTan::indet`.
- At an inexact pole the exact call's value is taken: `Cot[0.]`, `Csc[0.`20]`,
  `Coth[0.]`, `Csch[0.]` are `ComplexInfinity`; `ArcTanh[1.]` is `Infinity`,
  `ArcTanh[-1.]` `-Infinity`, `ArcCot[1. I]` `-I Infinity` -- never `Overflow[]`.
- `0^(I b)` for a real nonzero `b` has no limit: `Indeterminate` with `Power::indet`.


## Haversine, InverseHaversine
- `Haversine[z]` is `Sin[z/2]^2` (computed that way, not as `(1 - Cos[z])/2`, so small `z` keeps
  its digits); `InverseHaversine[z]` is `2 ArcSin[Sqrt[z]]`. `Haversine[Pi/3]` is `1/4`,
  `InverseHaversine[1/2]` is `Pi/2`; `Haversine[1]` stays unevaluated. The machine kernels are
  real and complex for `Haversine`, real on `[0, 1]` for `InverseHaversine` (complex values go
  through the template). `Listable`, `NumericFunction`, `Protected`.
- Surfaces: the raw-double helper in `src/special_functions/sf_extra.c` is the scalar path for machine arguments, the packed / `NDArray` element kernel (on `AWARE`) and the `Compile[]` lowering; other inexact arguments (MPFR working precision, or where the helper declines) evaluate the defining template, which is also the `WorkingPrecision -> n` lowering (`compile_mgd_special.c`). Exact arguments are kept only when the template closes; otherwise the call stays unevaluated.

## Gudermannian, InverseGudermannian
- `Gudermannian[z]` is `2 ArcTan[Tanh[z/2]]` (`ArcTan[Sinh[z]]` on the real line),
  `Gudermannian[Infinity]` is `Pi/2`; `InverseGudermannian[z]` is `2 ArcTanh[Tan[z/2]]`. Real
  machine kernels (`|z| < Pi/2` for the inverse); complex arguments use the template.
  `Listable`, `NumericFunction`, `Protected`.
