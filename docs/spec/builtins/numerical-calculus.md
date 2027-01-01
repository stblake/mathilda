# Numerical Calculus

Numerical (as opposed to symbolic) calculus routines: the numerical derivative
`ND`, numerical integration `NIntegrate`, numerical summation `NSum`, numerical
products `NProduct`, numerical limits `NLimit`, the numerical series expansion
`NSeries`, the numerical residue `NResidue`, the numerical differential-
equation solvers `NDSolve` and `NDSolveValue` (with finite elements for elliptic problems on a region,
and the eigenvalue solvers `NDEigenvalues` / `NDEigensystem`), Gauss–Legendre rules `GaussianQuadratureWeights`,
and adaptive sampling into an interpolant, `FunctionInterpolation`. They return machine-precision
or arbitrary-precision (MPFR) numbers, and several succeed on inputs that the
symbolic engine cannot close — essential singularities, non-elementary
integrands, slowly-convergent or alternating sums, and limits with no closed
form. Each routine is built on a shared kernel library (adaptive Gauss–Kronrod
quadrature, double-exponential quadrature, Levin/oscillatory schemes, cubature,
Monte-Carlo, sequence acceleration, and contour integration) under
`src/numerical_calculus/`.

These functions complement the symbolic [`calculus`](calculus.md) routines
(`D`, `Integrate`, `Limit`, `Sum`) and [`power series`](power-series.md)
(`Series`): use the symbolic form when a closed form is wanted and the numerical
form when only a number is needed or the symbolic engine gives up.

### Accuracy control (shared)

Most of these routines share a common accuracy contract set by two options.
`AccuracyGoal` (default `MachinePrecision`) is the absolute-error target in
decimal digits and `PrecisionGoal` (default `Automatic`) the relative-error
target; a result is accepted once the estimated error meets the combined
tolerance `10^-AccuracyGoal + |x|·10^-PrecisionGoal`. `MachinePrecision` and
`Automatic` both track `WorkingPrecision` — about two digits below it, so a high
`WorkingPrecision` reaches full precision rather than a fixed 16 digits — and
`Infinity` disables the corresponding term. Refinement grows adaptively up to
each routine's resource cap; if the goal still cannot be met a `Head::accgl`
warning is written to stderr and the best approximation is returned (never
`$Failed` or an unevaluated form; `NIntegrate` names the reason where one is
known -- `ncvb`, `maxp`, `eincr`, `slwcon`, see its Messages). `NIntegrate`'s `accgl` tests (and states)
the goal its rules were actually asked for: an `Automatic` `PrecisionGoal` is
half the machine digits (`10^-7.98`) at machine precision and
`WorkingPrecision - 2` at arbitrary precision, and an `Automatic`
`AccuracyGoal` adds no absolute term (the warning used to test an unconverged
run against `WorkingPrecision - 2`: it fired on results that had met their
goal and printed a tolerance of `~1e-14 |I|`). `NDSolve` uses the same two options but
resolves `Automatic` to `WorkingPrecision/2` (see its section).

## NResidue

Numerical residue by contour integration.  `NResidue[expr, {z, z0}]`
estimates the residue of `expr` at `z = z0` -- the coefficient of
`(z - z0)^-1` in the Laurent expansion -- by integrating around a small
circle in the complex plane.  Implemented natively in C in
`src/numerical_calculus/`: the reusable periodic-trapezoidal contour core
lives in `quadrature.{c,h}`, the builtin in `nresidue.{c,h}`.  Attribute:
`Protected`.

Unlike the symbolic `Residue` (which needs a power series at `z0`),
`NResidue` works for **essential singularities** such as `Exp[1/x]` and
`Sin[1/x]`.  It cannot tell a tiny spurious residual from a true zero --
`Chop` the result when needed -- and returns an incorrect value if the
contour encloses another singularity or crosses a branch cut.

### Method

The residue equals the Cauchy integral over the circle of radius `r`:

```
Res(f, z0) = (1/2 pi i) oint f dz = (r/N) sum_{k=0}^{N-1} f(z0 + r e^{i th_k}) e^{i th_k},  th_k = 2 pi k / N.
```

The integrand is 2*pi*-periodic and analytic in *theta*, so the periodic
trapezoidal rule converges geometrically (Trefethen & Weideman, *SIAM
Review* 2014).  The engine doubles `N` (reusing samples) until
`|S_{2N} - S_N|` meets the precision goal, applies Aitken/Shanks
extrapolation to the doubling sequence, and runs at machine precision or,
when `WorkingPrecision` requests it, in MPFR complex arithmetic.

### Forms

- `NResidue[expr, {z, z0}]` -- residue of `expr` near `z = z0`.
- `NResidue[{e1, e2, ...}, {z, z0}]` -- threads element-wise over the
  first argument (manual threading; `NResidue` is deliberately **not**
  `Listable`, so the `{z, z0}` spec is never split).

### Options

| Option | Default | Meaning |
|--------|---------|---------|
| `Radius`           | `1/100`         | Contour radius, or `Automatic` for an adaptive (Fornberg/Bornemann-style) search that favours fast-converging radii. |
| `WorkingPrecision` | `MachinePrecision` | Machine doubles, or MPFR at the requested decimal precision. |
| `AccuracyGoal`     | `MachinePrecision` | Absolute-error target (digits); combines with PrecisionGoal as 10^-a + \|x\|10^-p.  Automatic/MachinePrecision track WorkingPrecision; Infinity disables. |
| `PrecisionGoal`    | `Automatic`     | Relative-error target (digits) in the same combined tolerance. |
| `MaxRecursion`     | `10`            | Maximum number of `N`-doublings. |
| `Method`           | `Trapezoidal`   | Only the trapezoidal rule is implemented. |

### Beyond the reference's NResidue

- `Radius -> Automatic` removes the manual radius tuning the reference
  implementation requires (its own `Exp[1/x]` example fails until you
  guess `Radius -> 1`).
- A relative-jump / decay-rate diagnostic flags a branch cut that
  **crosses** the contour (`NResidue::bcut`) instead of silently returning
  garbage.  A cut lying entirely *inside* the disk (e.g.
  `Sqrt[x-1] Sqrt[x+1]` on `Radius -> 2`, where the integrand is analytic
  on the circle) is undetectable on the contour and returns the same value
  as the reference.
- Aitken/Shanks extrapolation plus a reported error estimate.

### Diagnostics (stderr)

| Tag                | Triggered when |
|--------------------|----------------|
| `NResidue::ivar`   | Second argument is not a `{z, z0}` list, or the variable is not a symbol. |
| `NResidue::nnum`   | `z0` is not numeric, or `expr` did not evaluate to a number on the contour. |
| `NResidue::ncvi`   | Did not converge to the precision goal within `MaxRecursion` (the best estimate is still returned). |
| `NResidue::bcut`   | The integrand appears non-analytic on the contour (a branch-cut crossing); the result is unreliable. |
| `NResidue::badopt` / `NResidue::badmeth` | Invalid option value / unsupported `Method`. |

### Examples

```mathematica
In[1]:= NResidue[1/x, {x, 0}]
Out[1]= 1.

In[2]:= NResidue[Sin[1/(10 x)], {x, 0}] // Chop
Out[2]= 0.1

In[3]:= NResidue[1/(1.7 - 2.7 z + z^2), {z, 1.}] // Chop
Out[3]= -1.42857

In[4]:= NResidue[Exp[1/x], {x, 0}, Radius -> 1] // Chop
Out[4]= 1.

In[5]:= NResidue[{Exp[1/x], Sin[1/x], Cos[1/x]}, {x, 0}, Radius -> 1] // Chop
Out[5]= {1., 1., 0}

In[6]:= NResidue[1/x + 1/(x + 0.005), {x, 0}, Radius -> 0.001] // Chop
Out[6]= 1.

In[7]:= NResidue[Exp[1/x], {x, 0}, Radius -> Automatic] // Chop
Out[7]= 1.

In[8]:= 10! NResidue[Zeta[x]/x^11, {x, 0}, Radius -> 1/2, WorkingPrecision -> 30]
Out[8]= -3.6287999994567658842202915*10^6   (= Derivative[10][Zeta][0])
```


## ND

**Wave 6.** The default goals steer the adaptive refinement of the tableau, but
`ND::accgl` is issued only for an `AccuracyGoal` or `PrecisionGoal` the caller
set: `ND[Cos[x]^3, {x, 2}, 0]` is `-3.` (to ~1e-10) with no message.  A goal
spelled out at its registered default (`AccuracyGoal -> MachinePrecision`,
`PrecisionGoal -> Automatic`) is not one the caller set: it is the plain call,
message for message.

Numerical derivative.  `ND[expr, x, x0]` gives a numerical approximation to
the derivative of `expr` with respect to `x` at `x = x0`; `ND[expr, {x, n},
x0]` gives the `n`-th derivative.  Implemented natively in C in
`src/numerical_calculus/nderiv.{c,h}`.  Attribute: `Protected`.  Like
`NResidue`, `ND` cannot tell a tiny spurious residual from a true zero --
`Chop` when needed.

### Methods

**`Method -> EulerSum`** (default).  Richardson (Romberg/Neville)
extrapolation of the `n`-th **forward** finite difference taken along the
complex direction `Scale = s`:

```
D(h) = (1/(s h)^n) sum_{k=0}^n (-1)^{n-k} C(n,k) f(x0 + k s h),   h_i = 2^-i,
T(i,0) = D(h_i),   T(i,j) = T(i,j-1) + (T(i,j-1) - T(i-1,j-1)) / (2^j - 1),
result = T(Terms-1, Terms-1).
```

The forward (one-sided) stencil along `s` is what produces directional and
one-sided derivatives -- the left/right derivatives of `Abs`, and complex
directions such as `Scale -> 1 + I`.  Because a forward difference has an
error expansion in *all* powers of `h`, the Richardson denominator is
`2^j - 1` (not the `4^j - 1` of a central stencil).  EulerSum samples only
along `s`, so it works for **non-analytic** `expr` (e.g. `Re[Cos[I y]]`).  It
requires an integer order `n >= 0` and, for high-order derivatives, fights
subtractive cancellation via higher `WorkingPrecision` and more `Terms`.

**`Method -> NIntegrate`**.  Cauchy's integral formula, evaluated by reusing
`NResidue`:

```
f^(n)(x0) = n! Res_{z=x0} f(z)/(z - x0)^(n+1)
          = Gamma(n+1) * NResidue[expr/(x-x0)^(n+1), {x, x0}, Radius -> Scale].
```

`Scale` is the contour radius (default `1`).  `Gamma(n+1)` in place of `n!`
lets the order be **fractional or complex** (e.g. `ND[x, {x, -1/2}, 1]` =
`4/(3 Sqrt[Pi])`).  This method requires `expr` to be **analytic** near `x0`
and silently returns the derivative of the analytic continuation otherwise
(so `Re[Cos[I y]]` gives a wrong answer -- use EulerSum there).

### Forms and options

- `ND[expr, x, x0]` -- first derivative at `x0` (equivalent to `{x, 1}`).
- `ND[expr, {x, n}, x0]` -- `n`-th derivative.
- `ND[{e1, e2, ...}, x, x0]` -- threads element-wise over the first argument
  (manual threading; `ND` is deliberately **not** `Listable`, which would
  split the `{x, n}` spec).

| Option | Default | Meaning |
|--------|---------|---------|
| `Method` | `EulerSum` | `EulerSum` or `NIntegrate`. |
| `Scale` | `1` | EulerSum: step size / complex direction.  NIntegrate: contour radius.  `Automatic` reads as `1`. |
| `Terms` | `7` | EulerSum extrapolation depth. |
| `WorkingPrecision` | `MachinePrecision` | machine `double` or, for a digit count, MPFR. |
| `AccuracyGoal` | `MachinePrecision` | Absolute-error target (digits); combines with PrecisionGoal as 10^-a + \|x\|10^-p.  Automatic/MachinePrecision track WorkingPrecision; Infinity disables. |
| `PrecisionGoal` | `Automatic` | Relative-error target (digits) in the same combined tolerance. |
| `MaxRecursion` | `10` | max contour refinements (NIntegrate). |

| Message | When |
|---------|------|
| `ND::ivar` | The second argument is not `x` or `{x, n}` with `x` a symbol. |
| `ND::nnum` | `x0`/`Scale` is not numeric, or `expr` did not evaluate to a number at a sample point. |
| `ND::ord`  | `Method -> EulerSum` was given a non-integer order (use `NIntegrate`). |
| `ND::badscl` | `Scale` did not evaluate to a nonzero number. |
| `ND::badopt` / `ND::badmeth` | Invalid option value / unsupported `Method`. |

### Examples

```mathematica
In[1]:= ND[Exp[x], x, 1]
Out[1]= 2.71828

In[2]:= ND[Cos[x]^3, {x, 2}, 0]
Out[2]= -3.

In[3]:= ND[Sin[x], x, Pi I]
Out[3]= 11.592 + 1.32527*10^-10 I

In[4]:= ND[{Exp[x], Sin[x]}, x, 1]
Out[4]= {2.71828, 0.540302}

In[5]:= ND[Re[Cos[I y]], y, 1]          (* non-analytic: use EulerSum *)
Out[5]= 1.1752

In[6]:= ND[Abs[x], {x, 1}, 0, Scale -> 1 + I]
Out[6]= 0.707107 - 0.707107 I

In[7]:= ND[Sin[100 x], x, 0, Scale -> 1/100]
Out[7]= 100.

In[8]:= ND[Exp[x^2], {x, 4}, 0, Method -> NIntegrate]
Out[8]= 12. - 3.3723*10^-15 I

In[9]:= ND[x, {x, -1/2}, 1, Method -> NIntegrate]   (* = 4/(3 Sqrt[Pi]) *)
Out[9]= 0.752253

In[10]:= ND[Sin[x^2], {x, 3}, 1, Terms -> 20, WorkingPrecision -> 40]
Out[10]= -14.420070264639875819037588981065446865125
```

**Wave 5 (2026-11).** An order above 1000 is `ND::ord` (it was truncated to `int`).

## NSeries

Numerical Taylor/Laurent series.  `NSeries[f, {x, x0, n}]` gives a numerical
approximation to the series expansion of `f` about `x = x0`, including the
terms `(x - x0)^-n` through `(x - x0)^n`, as a `SeriesData` object.
Implemented natively in C in `src/numerical_calculus/nseries.{c,h}`.
Attribute: `Protected`.

The order `n` must be a machine integer `0 <= n <= 2^24`: the method samples at
least `4 n` points, and a larger order is refused with `NSeries::ivar`, the call
staying unevaluated (audit NSeries#1, v0.6708; `2^31` used to wrap to a negative
`int` and overrun the sample buffer).

Unlike the symbolic `Series` (which needs a power series at `x0`), `NSeries`
needs only to **sample `f` numerically**, so it works for functions whose
coefficients have no closed form and for **Laurent expansions about essential
singularities** such as `Sin[x + 1/x]`.  It cannot tell a tiny spurious
residual from a true zero -- `Chop` the result when needed -- and returns an
incorrect value if the disk centred at `x0` contains a branch cut of `f`.
For a Laurent result, the `SeriesData` neglects higher-order poles.

### Method

`f` is sampled at `N` equispaced points on a circle of radius `r` centred at
`x0`, and a discrete Fourier transform of the samples recovers the Laurent
coefficients via Cauchy's integral formula (Lyness & Sande, 1971;
Bornemann, *FoCM* 2011):

```
z_j = x0 + r e^{2 pi i j / N},  j = 0 .. N-1,
c_k = (1/N) sum_j f(z_j) e^{-2 pi i j k / N},     (DFT of the samples)
a_e = c_{e mod N} * r^{-e}        for e = -n .. n  (coeff of (x-x0)^e).
```

The upper-half DFT bins (`k = N - m`) supply the **negative**-power
coefficients, so one transform yields both the principal part and the
analytic part; this is exact when `f` is analytic on an annulus containing
the circle.  The sample count is a power of two with an oversampling margin,
`N = 2^{ceil(log2 n) + 2}`.  That base count alone does not reach round-off:
the leading aliased term is `a_{e+N} r^N`, so for `Exp[x]` at `n = 2`
(`N = 8`, `r = 1`) the `x^-2` coefficient reads `a_6 = 1/720 ~ 1.4e-3` and the
`x^0` coefficient is off by `a_8 = 1/8! ~ 2.5e-5` in the first pass.  The
default `PrecisionGoal`/`AccuracyGoal` refinement doubles `N` until successive
estimates agree, which is what brings the coefficients to round-off; with both
goals set to `Infinity` that refinement is off and the base-count error stands
(`NSeries[Exp[x], {x, 0, 2}, PrecisionGoal -> Infinity, AccuracyGoal ->
Infinity]` has errors ~`1e-3` in its negative-power coefficients).  A direct `O(N^2)` DFT is used (no FFT dependency): `N` is
small and each sample requires a full symbolic evaluation of `f`, which
dominates the runtime.  The same path serves machine (`double _Complex`) and
arbitrary-precision (MPFR) computations.

### Result

`SeriesData[x, x0, {a_-n, ..., a_n}, -n, n+1, 1]` -- the coefficient list runs
from exponent `-n` upward, with an `O[(x-x0)^{n+1}]` term.  Coefficients are
real (`Real`/MPFR) when their imaginary part is exactly zero, else
`Complex[re, im]`.

### Options

| Option | Default | Meaning |
|--------|---------|---------|
| `Radius`           | `1`             | Radius of the sampled circle; picks the annulus within which a Laurent series converges. |
| `WorkingPrecision` | `MachinePrecision` | Machine doubles, or MPFR at the requested decimal precision (also shrinks spurious imaginary residuals). |
| `AccuracyGoal`     | `MachinePrecision` | Absolute-error target (digits); combines with PrecisionGoal as 10^-a + \|x\|10^-p.  Automatic/MachinePrecision track WorkingPrecision; Infinity disables. |
| `PrecisionGoal`    | `Automatic`     | Relative-error target (digits) in the same combined tolerance. |

### Diagnostics (stderr)

| Tag              | Triggered when |
|------------------|----------------|
| `NSeries::ivar`  | Second argument is not a `{x, x0, n}` list, the variable is not a symbol, or `n` is not a non-negative integer. |
| `NSeries::nnum`  | `x0` is not numeric, or `f` did not evaluate to a number on the contour. |
| `NSeries::badopt`| Invalid option value or unrecognised option. |

### Examples

```mathematica
In[1]:= NSeries[Exp[x], {x, 0, 5}] // Chop
Out[1]= 1. + x + 0.5 x^2 + 0.166667 x^3 + 0.0416667 x^4 + 0.00833333 x^5 + O[x]^6

In[2]:= NSeries[Exp[x], {x, I, 5}] // Chop
Out[2]= (0.540302 + 0.841471 I) + (0.540302 + 0.841471 I) (x - I) + ... + O[x - I]^6

In[3]:= NSeries[Sin[x + 1/x], {x, 0, 10}] // Chop
Out[3]= 2.49234*10^-6/x^9 - 0.000174944/x^7 + ... + 0.576725/x + 0.576725 x - ... + O[x]^11

In[4]:= NSeries[1/((1 + x) (3 + x)), {x, 0, 10}, Radius -> 5] // Chop
Out[4]= 9841./x^10 - 3280./x^9 + 1093./x^8 - 364./x^7 + 121./x^6 - 40./x^5 + 13./x^4 - 4./x^3 + 1/x^2 + O[x]^11

In[5]:= NSeries[Exp[x], {x, 0, 5}, WorkingPrecision -> 30] // Chop
Out[5]= 1. + x + 0.5 x^2 + 0.16666666666666666... x^3 + ... + O[x]^6
```

### Notes

- Unlike the reference's `NSeries` (whose documented count is
  `2^{ceil(log2 n) + 1}`), Mathilda oversamples by `+2` for a wider
  anti-aliasing margin.
- `Series[Sin[x + 1/x], {x, 0, 10}]` returns unevaluated (no power series at
  the essential singularity); `NSeries` recovers the Laurent expansion.


## NLimit

Numerical limit.  `NLimit[expr, z -> z0]` numerically finds the limiting value
of `expr` as `z` approaches `z0`.  Implemented natively in C in
`src/numerical_calculus/nlimit.{c,h}`.  Attribute: `Protected`.  Like the other
numerical-calculus builtins, `NLimit` cannot tell a tiny spurious residual from
a true zero -- `Chop` the result when needed.

`NLimit` constructs a geometric sequence of sample points approaching `z0` and
recovers the limit by sequence acceleration:

- **Finite `z0`:** samples `z_k = z0 - d * Scale * 2^-k`, where `d` is the
  (unit) `Direction` vector.  The points lie on the `-d` side of `z0`, so one
  moves *along* `d` to reach it.
- **Infinite `z0`** (`Infinity`, `-Infinity`, `I Infinity`,
  `DirectedInfinity[d]`, `ComplexInfinity`): samples march outward on the
  point's ray from the origin, `z_k = u * Scale * 2^k`.

### Methods

- **`Automatic`** (default) -- runs Richardson/Romberg, Wynn's epsilon
  (at every admissible degree) and Levin's u-transform, and returns the estimate
  whose internal convergence residual is smallest.  Richardson's fixed `2^j - 1`
  denominators can only annihilate an integer-power (analytic) error tail; a
  geometric or fractional-power tail -- e.g. the `sqrt(step)` imaginary part of
  `2 ArcTan[Sqrt[(1+x)/(1-x)]]` as `x -> 1` from larger values -- defeats it but
  is captured by Wynn's epsilon.  Selecting by best self-consistency keeps
  Richardson's accuracy on smooth limits while gaining Wynn's on branch-point /
  algebraic approaches, so this case now returns a real `Pi` (imaginary residual
  `~3e-14` at the default `Terms -> 13`) instead of the spurious `Pi + 0.08 I`
  that plain Richardson produced.  Levin's u-transform is
  admitted only when the sample increments are contracting, so a divergent
  sequence cannot let it collapse to a spurious value.
- **`EulerSum`** -- Richardson / Romberg extrapolation of the sample sequence,
  using the all-powers denominator `2^j - 1` (the same convention as `ND`'s
  `EulerSum`).  Best for smooth power-series approaches; depth is set by `Terms`.
- **`SequenceLimit`** -- Wynn's epsilon algorithm (iterated Shanks transform).
  Exact in one step for a geometric / exponential tail; the number of
  iterations is `WynnDegree` (which needs at least `2(WynnDegree + 1)` terms).
  The estimate is read from the `ε_{2·WynnDegree}` column at the entry that best
  agrees with its neighbour (avoiding the roundoff-amplified bottom corner).
- **`"Levin"`** -- Levin's nonlinear transformation of the sample sequence,
  driven by remainder estimates `ω_i` built from the sample increments
  `a_i = S_i − S_{i-1}`.  `"Levin"`/`"LevinU"` use `ω_i = (β+i) a_i` (the
  u-transform, `β = 1`), `"LevinT"` uses `ω_i = a_i`, `"LevinV"` uses
  `ω_i = a_i a_{i+1}/(a_i − a_{i+1})`.  Strong on logarithmically /
  algebraically convergent approaches.

Every setting is also callable as a head of its own — `NLimit`EulerSum[f,
z -> z0]` is exactly `NLimit[f, z -> z0, Method -> "EulerSum"]` — so a method
can be named without threading an option through:

| Head | Method setting |
|------|----------------|
| `NLimit`Automatic` | `Automatic` |
| `NLimit`EulerSum` | `EulerSum` |
| `NLimit`SequenceLimit` | `SequenceLimit` |
| `NLimit`Levin` | `"Levin"` (≡ `"LevinU"`) |
| `NLimit`LevinU` / `NLimit`LevinT` / `NLimit`LevinV` | the u / t / v remainder estimate |

Each head has its own `Information` string.  The two positional arguments and
every other option (`Direction`, `Scale`, `Terms`, `WynnDegree`,
`WorkingPrecision`) are forwarded untouched; a `Method` option is dropped,
since the head already names the method.  Attributes are
`{Protected}`.

### Options

| Option | Default | Meaning |
|--------|---------|---------|
| `Method` | `Automatic` | `Automatic` (best of Richardson / Wynn / Levin-u), `EulerSum`, `SequenceLimit`, or `"Levin"` / `"LevinU"` / `"LevinT"` / `"LevinV"`. |
| `WorkingPrecision` | `MachinePrecision` | `MachinePrecision`, or digits → MPFR. |
| `Direction` | `Automatic` (≡ `-1`) | complex approach vector for finite `z0`; also Limit's `"FromAbove"` (≡ `-1`) and `"FromBelow"` (≡ `1`). |
| `Scale` | `Automatic` | initial step (finite) / distance from origin (infinite); `Automatic` is `1`.  Left at `Automatic`, a ladder whose starting samples hit a singularity unrelated to the limit (`Sqrt[x^2]/(x + x^2)` at `x = -1` on the way to 0) is retried up to three times on a ladder shrunk by φ = 0.618…, which shares no point with any dyadic ladder.  An explicit `Scale` is used as given. |
| `Terms` | `13` | *starting* number of sample points / extrapolation depth, grown adaptively to meet `AccuracyGoal`.  This, not `WorkingPrecision`, sets the accuracy on a branch-point / fractional-power approach: 13 samples resolve such a tail to ~12 machine digits, where the historical `7` reached only ~3. |
| `WynnDegree` | `1` | `SequenceLimit` iterations. |
| `AccuracyGoal` | `MachinePrecision` | Absolute-error target (digits); combines with PrecisionGoal as 10^-a + \|x\|10^-p.  Automatic/MachinePrecision track WorkingPrecision; Infinity disables. |
| `PrecisionGoal` | `Automatic` | Relative-error target (digits) in the same combined tolerance. |

`Direction -> Automatic` (`-1`) approaches a finite point from larger values;
`Direction -> 1` from smaller; complex rays such as `-Exp[225 Degree I]` select
an arbitrary direction in the complex plane (essential for path-dependent
limits and branch cuts).

### Robustness

Two independent gates, each returning the form unevaluated when it fires.

**Oscillatory divergence (`NLimit::osc`).**  A sequence acceleration returns a
number for *any* input, including a sequence with no limit at all, so before
trusting one `NLimit` checks that the oscillation envelope decays -- the
property that distinguishes `Sin[x]/x` (limit `0`) from `x Sin[x]` (no limit).
The check runs in two stages:

1. *Screen.*  Count the direction reversals of the sample increments
   `S_k − S_{k-1}`.  Monotone and smoothly-converging samples score zero and
   skip stage 2, so an ordinary limit costs exactly what it did before.
2. *Envelope.*  Over the default `Terms -> 13` sampling window a decaying and a
   non-decaying envelope are still indistinguishable, so the diagnosis uses its own
   much wider ladder: 20 octaves sampled twice, at `Scale 2^k` and
   `Scale φ 2^k` with `φ = (Sqrt[5] - 1)/2`.  The φ offset both doubles the
   resolution and breaks the power-of-two aliasing that would otherwise hide a
   function like `Sin[Pi x]`.  Let `env` be the ratio of the largest
   **increment** `|f(z_i) - f(z_{i-1})|` over the half of the ladder nearest the
   limit point to the largest over the half furthest from it.  A verdict of
   `env > 0.6` refuses the limit.  Increments below 256 ulps of the sample scale
   count as zero.  The envelope used to be read off `|f|` itself.  That tends to
   `|L|` for any convergent sequence with a non-zero limit, so a near-constant
   sequence whose roundoff-level increments happened to reverse was refused as
   oscillatory: `Sqrt[-x]/Sqrt[x]` (identically `I` from above), and
   `Sqrt[x^2]/x` at `x -> -3` (v0.6162).  What has to decay is the deviation
   from the limit.  An exactly constant sequence has zero increments, and the
   gate abstains on it.

The verdict is therefore a property of the expression, not of `Terms`, `Scale`
or `Method`.  It catches growing envelopes (`x Sin[x]`, `Sqrt[x] Sin[x]`,
`Log[x] Sin[x]`), bounded ones (`Sin[x]`, `Cos[1/x]` as `x -> 0`,
`Sin[x] Sin[x^2]`), and oscillations too slow for the sampling window to see at
all (`Sin[Log[x]]`).  Oscillations whose envelope *does* decay keep their limit:
`Sin[x]/x`, `Sin[x]/Sqrt[x]`, `Sin[x]/x^2`, `Exp[-x] Sin[x]`.

Two known blind spots.  An envelope decaying slower than about `x^(-1/10)`
across the diagnostic window cannot be told from a non-decaying one, and is
refused -- the safer of the two errors.  And a function sampled exactly on its
own zeros (`Sin[Pi x]`, whose samples at `x = 2^k` all vanish) presents no
reversal for the screen to see.

**Noise (`NLimit::noise`).**  The last two extrapolates are compared against the
*sample scale* (the largest `|S_k|`).  A divergent or non-settling sequence --
e.g. a power-law approach to infinity like `NLimit[1/x, x -> 0]` -- is returned
unevaluated.  A bounded but only roughly-resolved limit is returned rather than
refused, matching the reference.

### Beyond / unlike the reference's NLimit

- `EulerSum` is implemented as Richardson/Romberg extrapolation (consistent
  with `ND`), not Euler series summation; results agree on smooth cases.
- Some sequences that make the reference's `EulerSum` fail (e.g.
  `NLimit[Tanh[x], x -> Infinity]` at the default `Terms`) succeed here because
  Richardson does not divide by a vanishing Euler ratio.

### Messages

| Message | When |
|---------|------|
| `NLimit::osc` | The sampled values oscillate with a non-decaying envelope, so no limit exists. |
| `NLimit::noise` | Cannot recognise a limiting value (divergent / noisy sequence). |
| `NLimit::notnum` | `expr` not numerical at a sample point, or the point/Direction/Scale is not numerical. |
| `NLimit::ndterm` | Not enough `Terms` for the chosen `Method`. |
| `NLimit::badopt` / `NLimit::badmeth` | Invalid option value / unsupported `Method`. |

### Examples

```mathematica
In[1]:= NLimit[Sin[x]/x, x -> 0]
Out[1]= 1.

In[2]:= NLimit[(1 + 1/n)^n, n -> Infinity]
Out[2]= 2.71828

In[3]:= NLimit[(1 + I/x)^x, x -> Infinity]
Out[3]= 0.540302 + 0.841471 I

In[4]:= NLimit[Tanh[Pi x]/(1 + x^2), x -> I] // Chop
Out[4]= -1.5708 I

In[5]:= NLimit[(10^x - 1)/x, x -> 0, Terms -> 10, Method -> SequenceLimit]
Out[5]= 2.30259                                   (= Log[10])

In[6]:= NLimit[z + Conjugate[z]/z, z -> 0, Direction -> -I] // Chop
Out[6]= -1.

In[7]:= NLimit[Tan[z], z -> Infinity I, Method -> SequenceLimit] // Chop
Out[7]= 1. I

In[8]:= NLimit[(2^x - 1)/x, x -> 0, WorkingPrecision -> 30, Terms -> 14]
Out[8]= 0.693147180559945309417232121458   (= Log[2])

In[9]:= NLimit[1/x, x -> 0]
        NLimit::noise: Cannot recognize a limiting value. ...
Out[9]= NLimit[1/x, x -> 0]

In[10]:= NLimit[Sin[x]/x, x -> 0, Method -> "Levin"]
Out[10]= 1.                                (Levin's u-transform; "LevinT"/"LevinV" select the t/v variants)

In[11]:= NLimit[x Sin[x], x -> Infinity]
         NLimit::osc: The sampled values oscillate with a non-decaying envelope; ...
Out[11]= NLimit[x Sin[x], x -> Infinity]

In[12]:= NLimit[Sin[x]/x, x -> Infinity]  (* same oscillation, decaying envelope *)
Out[12]= 1.42034*^-14
```

**Decaying oscillation** (Wave 6). When the reversal screen fires and the
envelope decays, the extrapolators -- which model a regular asymptotic tail --
are not used (they gave `-0.000155` with a claimed error of `2e-7` here). The
ladder is followed on toward the limit point until two successive increments
are within the goal; the last sample is the value.

**Wave 5 (2026-11).** A second argument that is not `z -> z0` is `NLimit::lim`; `Scale -> 0` and `Direction -> 0` are `NLimit::badopt`.

## NSum

**Adversarial review (2026-12-29, S-H2).** An algebraic summand that is a
ratio of huge quantities stops evaluating long before the far tail: `4^k` and
`Gamma[k]` leave even the MPFR exponent range near `k = 10^8`.  The Euler–
Maclaurin tail integral then lost the mass beyond its last finite sample:
`N[Sum[4^k/(k^2 Binomial[2k, k]), {k, 1, Infinity}]]` was 1.5e-4 below
`Pi^2/2` after 6 s, and `NSum[Gamma[k + 1/2]/(k Gamma[k + 1]), {k, 1,
Infinity}, WorkingPrecision -> 30]` was wrong in the fourth digit after 97 s.
The machine rule now splits the tail on a decade ladder that ends where the
samples die and extrapolates the splits (Aitken, with the next extrapolation as
the error); the MPFR rule splits it on a ratio-2 ladder and removes the
geometric components of the split error with Wynn's epsilon.  Both examples are
now exact to the working precision: about 40 ms at machine precision, 2.5 s
at 30 digits for the `Gamma` quotient (most of it the contour derivatives), and
15 s at 30 digits for the `Binomial` form, which previously never returned (a
`Binomial` of MPFR arguments near `2^(2^29)` asked `lgamma` for 5e8 bits; past
`2^16384` it now declines).  A noisy summand no longer drives the tail
quadrature to its subdivision cap (12,000 samples), and the far-tail probe of a
compiled summand no longer prints `General::ovfl`.

**Wave 6.** An inner range that is finite but depends on the outer index
(`NSum[f, {i, 1, Infinity}, {j, 1, i}]`) is first closed by the symbolic `Sum`
(five seconds at most, quietly): when it closes (`HarmonicNumber[i, 2]/i^2` for
`1/(i j)^2`), that smooth summand takes the ordinary path, so the example gives
`1.89407` = `(Zeta[2]^2 + Zeta[4])/2` (it was `1.89037` with `NSum::accgl`).

**Audit wave 4.** An inner sum whose range depends on the outer index is not extrapolated by Euler-Maclaurin (the outer summand is a function of the integer index only).


Numerical summation.  `NSum[f, {i, imin, imax}]` gives a numerical
approximation to the sum of `f` for `i` running from `imin` to `imax` (which
may be `Infinity`).  Implemented natively in C in
`src/numerical_calculus/nsum.{c,h}`.  Attributes: `HoldAll, Protected` -- the
summand and the iterator bounds are held, and the index is `Block`-localised.
Like the other numerical-calculus builtins, `NSum` cannot tell a tiny spurious
residual from a true zero -- `Chop` when needed.

### Forms

- `NSum[f, {i, imin, imax}]` -- sum with unit step (`{i, imax}` means
  `imin = 1`).
- `NSum[f, {n}]` -- `Floor[n]` numeric copies of `f`, each evaluated once, by
  the `Sum[f, {n}]` convention (v0.6511): `NSum[1/2, {4}]` is `2.0` and
  `NSum[1, {Pi}]` is `3.0`. A non-real `n`, or a symbol (a numeric sum has no
  indefinite form), gives `NSum::itraw` and the call stays unevaluated. The
  reference rejects every `{n}` with `::itraw`; Mathilda follows its own `Sum`.
- `NSum[f, {i, imin, imax, di}]` -- step `di`; terms are reindexed to
  `x_k = imin + k di`.
- `NSum[f, {i, -Infinity, imax}]` and `NSum[f, {i, -Infinity, Infinity}]` --
  an infinite lower bound is reflected onto the upper half-line
  (`Sum_{n <= b} f(n) = Sum_{m >= -b} f(-m)`; the doubly infinite sum is
  `Sum_{n >= 0} f(n) + Sum_{m >= 1} f(-m)`): `NSum[1/(n^2 + 1), {n, -Infinity,
  Infinity}]` is `Pi Coth[Pi]`.  A step other than 1 from `-Infinity`, or a
  lower bound of `+Infinity`, stays unevaluated.
- `NSum[f, {i, ...}, {j, ...}, ...]` -- multidimensional sum; an inner bound
  may depend on an outer index (e.g. `{k, 1, n}`), handled by making the outer
  summand an inner `NSum`.

### Methods

The terms are reindexed to `k = 0, 1, 2, …`; the head terms (`NSumTerms`, default
15) are always summed explicitly, after which the tail is approximated.

- **`EulerMaclaurin`** (alias `Integrate`) -- explicit head terms plus the
  Euler–Maclaurin tail
  `(1/di) ∫_N^∞ f dx + f(N)/2 − Σ_{j≥1} B_{2j}/(2j)! · di^{2j-1} f^(2j-1)(N)`,
  with `N = imin + max(NSumTerms, settle)·di` (the head extends through any late
  peak so the tail integral starts in the monotone region).  The tail integral
  uses a self-contained **double-exponential (exp-sinh)** quadrature
  (`dequad.{c,h}`) whose tolerance and depth scale with `WorkingPrecision`.
  At machine precision a summand that decays as a power law `C x^-p` gets a
  **split tail** instead: `∫_N^X` by adaptive Gauss–Kronrod on a logarithmic
  abscissa, plus the analytic remainder `X f(X)/(p - 1)` from the local exponent
  `p = -log2(f(2X)/f(X))`, at the largest `X` (ladder `N·10^(8j)`) where the power
  law is verified; the same split one rung lower gives the error estimate.  With
  `p` near 1 the remainder is far from negligible at any `X` a double can hold
  (`1/(n^Pi + n^2 + n^Sqrt[2] + 1)^(1/3)`: `p = Pi/3`), which exp-sinh lost
  silently; it is now summed to full machine precision.  When the summand is
  not a power law but is still non-negligible at the farthest reachable point
  (`1/(n Log[n]^2)`), the tail is integrated after one or two **logarithmic
  substitutions** `x = e^t`, `x = e^(e^t)` (the integrand becomes
  `f(E_d(t)) E_d(t)…E_1(t)`, `1/t^2` for both `1/(x Log[x]^2)` and
  `1/(x Log[x] Log[Log[x]]^2)`), with the summand sampled at MPFR precision so
  that `x` may reach `2^(2^30)`, and the same power-law split applied in `t` on a
  ladder until two successive splits agree; their difference is the error
  estimate.  The `WorkingPrecision` path takes this route when the summand still
  carries mass at `x = 2^(2^29)` (it used to refine exp-sinh without end); that
  far probe is skipped for a sign-alternating summand, whose continuous extension
  `(-1)^x` would need `Pi` to `2^29` bits there.  When
  no depth settles, the remaining mass enters the error estimate and
  `NSum::accgl` is issued (e.g. `1/Log[n] - 1/Log[n+1]`, whose continuous
  extension cancels to nothing at the huge `x` the tail needs).  The
  derivative corrections are **hybrid**: symbolic `D` + `BernoulliB` while the
  derivative tree stays small (robust, and the original path for simple
  summands), switching to **numerical contour (circle-DFT) derivatives** once it
  balloons — so composite summands like `Log[1 + 1/n^2]` no longer truncate
  early.  An oscillatory (sign-alternating) extension stays on the symbolic path
  (its contour DFT is ill-conditioned).  At arbitrary precision the summand is
  evaluated with guard digits so near-1 cancellation (e.g. `Log[1 + 1/x^2]`)
  does not eat into the result.  Best for monotone, slowly-converging series.
- **`AlternatingSigns`** -- the Cohen–Villegas–Zagier (2000) algorithm: a single
  pass over `n` terms with Chebyshev weights `d_n = ((3+√8)^n + (3+√8)^{-n})/2`
  delivering ≈ `2.54 n` bits.  The state of the art for alternating series.
- **`WynnEpsilon`** (alias `SequenceLimit`) -- Wynn's epsilon algorithm applied
  to the partial sums (shared with `NLimit` via `seqaccel.{c,h}`).  General
  fallback; excellent for alternating / geometric tails, weak on monotone ones.
  A **saturated** sequence -- partial sums already constant to the target
  precision, as a super-geometric summand leaves them (`Exp[-k^2]`, an
  integer-only `Exp[-BesselJZero[0, n]^2 t]` eigen-series) -- has nothing for
  the epsilon (or Levin) table to divide by and made the transform report
  `NSum::ncvg` for a sum known exactly.  When the transform fails and the last
  three differences are below the target's resolution, the last partial sum is
  returned, with the largest of those differences as its error.
- **`"Levin"`** (`"LevinU"` / `"LevinT"` / `"LevinV"`) -- Levin's nonlinear
  transformation of the partial sums (shared kernel in `seqaccel.{c,h}`), with
  remainder estimates `ω_k` built from the terms `a_k`: u uses `(β+k) a_k`
  (`β = 1`), t uses `a_k`, v uses `a_k a_{k+1}/(a_k − a_{k+1})`.  Reaches full
  `WorkingPrecision` on smoothly-convergent series (e.g. `Σ 1/n²`).
- **Phase splitting** (part of `Automatic`, for a single infinite iterator) --
  a summand with a linear phase (`Sin[a n]`, `Cos[a n]`, `(-1)^n`, `E^(I a n)`,
  `b^n` with `|b| = 1`) is rewritten by `TrigToExp` + `Expand` as
  `Σ_j F_j(n) e^(λ_j n)` with each `F_j` phase-free, and the terms are grouped by
  `λ_j`.  With `Λ = λ di` reduced to `μ`, `Im μ ∈ [0, 2π)` (so an aliased
  frequency `a > 2π` is handled exactly): a group with `Im μ = 0` joins a
  non-oscillatory remainder summed by the ordinary methods; `μ = iπ`
  (alternating) uses Cohen–Villegas–Zagier; any other group uses the
  **Abel–Plana formula with the contour rotated onto the imaginary axis**,
  `Σ_k e^(μk) f(k) = f(0)/2 + i ∫_0^∞ [e^(iμy) f(iy) − e^(−iμy−2πy) f(−iy)]/(1 − e^(−2πy)) dy`,
  whose kernels decay exponentially however slowly the amplitude does
  (`Sin[n]/n`, `Cos[n]/Sqrt[n]`, `Sin[n]/Log[n+1]`).  A real summand's conjugate
  groups are summed once.  Sixteen head terms are summed directly first, and the
  oscillatory part is recomputed from a second base (32 terms); the difference
  of the two exact identities is the error estimate, which also exposes a
  summand that is not analytic where the formula needs it.  An undamped phase
  with a non-decaying amplitude (`Sin[n]`) is left to the ordinary dispatch.
  This also catches alternating sums the numeric sign probe misses because the
  first term is zero (`(-1)^n Log[n]/n`).  **Bessel factors** `BesselJ[ν, c n + d]`,
  `BesselY[ν, c n + d]` (`c > 0`) carry a hidden phase and are split the same way
  through the scaled Hankel functions, `J = (e^(iz) S₁ + e^(−iz) S₂)/2`, with
  `S₁,₂` evaluated on the rotated contour through `BesselK` (no `J + iY`
  cancellation): `Σ_{n≥1} BesselJ[0, n] = 1/2`, `Σ BesselJ[1, n]/n = 3/4`.
- **Dirichlet series** (part of `Automatic`, infinite iterator, unit step, lower
  bound a positive integer) -- a summand `g(n)/n^s` with `g` an arithmetic
  function (`DivisorSigma`, `EulerPhi`, `MoebiusMu`, `LiouvilleLambda`,
  `MangoldtLambda` (`-ζ'(s)/ζ(s)`), and the
  powers/`Abs` `Sum` knows) is not smooth in `n`, so no tail model applies; its
  Dirichlet generating function (`Σ d(n)/n^s = ζ(s)²`, `Σ φ(n)/n^s = ζ(s−1)/ζ(s)`,
  `Σ σ_a(n)/n^s = ζ(s)ζ(s−a)`, ...) is taken from `Sum` at the working precision,
  less the head terms below the lower bound; the identity is used only where the
  series converges absolutely (`Re s > σ_a`).
- **Prime-indexed summands** (part of `Automatic`, infinite iterator, unit step,
  lower bound a positive integer `<= 2*10^5`) -- a summand `g(Prime[k])` in which
  `k` occurs only inside `Prime[k]` has no smooth extension in `k` and an
  arithmetic tail no partial-sum transform models (`NSum[1/Prime[k]^2, ...]` was
  `0.452219` with `NSum::accgl`; `P(2) = 0.4522474200410654985...`).  The head
  `k <= K` (`K = max(imin - 1, 168)`, i.e. the primes up to 997) is summed exactly
  and the tail through the prime zeta function of the primes above `p_K`,
  `P_K(s) = Σ_n μ(n)/n log(ζ(n s) Π_{p <= p_K}(1 - p^-ns))`, whose `n`-th term is
  `~p_(K+1)^(-n s)` (~10 s bits per term).  `g` is read either as `Σ c_j p^(-s_j)`
  (after `Expand`; numeric `c_j`, any real `s_j > 1`: `Prime[k]^-1.5`,
  `3/Prime[k]^2 + I/Prime[k]^4`; a factor `Log[p]^m`, integer `m >= 1`, takes the
  `m`-th derivative, `Σ_{p > p_K} Log[p]^m p^-s = (-1)^m P_K^(m)(s)`, from the same
  Möbius series differentiated term by term with arb's Taylor jet of `ζ`:
  `NSum[Log[Prime[k]]/Prime[k]^2, ...] = -P'(2) = 0.4930911093687644...`), or,
  failing that, through its `Series` in
  `t = 1/p` (every exponent `> 1`: `1/(Prime[k]^2 - 1)`, `-Log[1 - 1/Prime[k]^2] =
  Log[ζ(2)]`), whose truncation is measured against `g(p_(K+1))` -- the largest
  `t` of the tail -- to the target precision, declining otherwise.  A divergent
  exponent (`s <= 1`), a symbolic one, or `k` outside `Prime[k]` (`k/Prime[k]^3`)
  leaves the summand to the integer-only route below.  Machine and
  `WorkingPrecision -> n` alike (the tail at `2 B + 40` bits).
- **Direct summation of rapidly decaying summands** (part of `Automatic`, any
  infinite iterator, tried before the phase split and the method probe) -- a
  summand whose terms fall at least geometrically (an eigen-series
  `Exp[-(2k+1)^2 Pi^2 t]`, `Sech[(2k+1) Pi a]`, `x^k/k!` past its peak) needs no
  series model: the terms are summed at the working precision until the
  geometric bound on the tail, from the observed decay rate, is below
  `2^-(B+8) |S|` at the target's `B` bits.  It is a trial, not a classifier:
  the decay rate is read on a two-term envelope over a 4-term window (an
  isolated zero term, `Sin[j Pi/2]`, does not read as infinite decay); a
  summand may rise to a peak (at most 64 terms) and settle (`2 peak + 16`
  terms) before the rate must reach 0.5 bits per term (ratio `<= 2^-1/2`), and
  once reached it must hold, so a fast head over a slow tail
  (`2^-k + 10^-30/k^2`) is abandoned when the slow part surfaces.  Any
  abandonment -- slow decay, a non-numeric term, two consecutive zeros, the term
  cap -- falls through silently to the methods below.  At `WorkingPrecision`
  the terms are evaluated at the target plus 48 guard bits (the extrapolators
  need the doubled working precision; a plain sum loses only its measured
  cancellation `log2(max|t_k|/|S|)`, and is redone at the full working
  precision when that exceeds 24 bits).  This took the SIAM eigen-series
  `NSum[..., WorkingPrecision -> 60]` from 0.12 s (C8, through the phase split
  and two CVZ passes) and a timeout (C10) to 0.1-1 ms.
- **Inner sums of a multidimensional `NSum`** are compiled with the active outer
  indices they mention as extra parameters: the inner summand of
  `NSum[f, {j, ...}, {k, ...}]` depends on `j`, which is fixed for a whole inner
  sum but only a symbol when the inner summand is compiled, and the arbitrary
  precision compiler does not fold globals -- the inner sums were interpreted.
- **`Automatic`** (default) -- probes the first terms, and (when the head is not
  already monotone) a geometric far-tail ladder that locates a late peak or
  sustained growth far beyond the head window.  Chooses `AlternatingSigns` for a
  strictly alternating decreasing summand (the sign test compares signs, not the
  sign of the product of adjacent terms, which underflows to `-0.` on a series of
  exponentially small terms and made `(-1)^k Sech[5 (2k+1) Pi]` look
  non-alternating), `EulerMaclaurin` for a monotone /
  late-settling tail, else `WynnEpsilon` -- with Levin's u-transform as a purely
  additive last resort when Wynn does not converge (an existing Wynn result is
  never replaced).  The far-tail ladder also drives convergence verification, so
  a summand that merely peaks late (e.g. `1/(1 + (k-20)^2)`) is no longer
  mistaken for divergent.  **Euler–Maclaurin is gated on a continuity probe:**
  because EM samples the summand on a continuous tail integral and a complex
  derivative contour, an *integer-only* summand — `1/Prime[n]`, `PartitionsP[n]`,
  anything that rejects a fractional argument — cannot use it (every off-integer
  sample fails, emitting messages and forcing a fallback).  Such a summand is
  detected by evaluating it at two non-integer index points and routed straight
  to partial-sum extrapolation, with the head-term count raised (to 100) so an
  irregular, slowly-converging tail is well seeded (a prime-indexed summand
  `g(Prime[k])` is summed exactly first, by the prime-zeta route above).  Because such partial sums carry an irregular arithmetic
  remainder, the extrapolation's own last-step difference is not an error
  estimate: the sum is extrapolated from two head lengths (N and 2N) and the
  accuracy-goal test sees their difference, so an inaccurate result comes with a
  truthful `NSum::accgl`.  Per-sample messages from these internal trial
  evaluations are muted throughout.
- **Step functions of the index and digit-length summands** (`nsum_blocks.c`).
  A summand written through `Round[n]` (or `Floor`, `Ceiling`) passes the
  continuity probe but is a staircase off the integers, so Euler–Maclaurin
  summed the jumps: `1/Round[n]^2` gave 1.62533 (π²/6 = 1.64493) and
  `Σ 1/(n IntegerLength[n]^2)` 3.32572 (4.32597), with no warning.  A summand
  whose magnitude equals its integer value's at `k ± 1/4` and `k ± 2/5` for five
  `k` spread over several octaves is now treated as integer-only (magnitudes, so
  a sign `(-1)^n`, whose continuation has modulus 1, does not hide the
  staircase), and so is an integer-only summand whose head repeats a magnitude
  in at least half of its consecutive pairs (*plateaus*: `IntegerLength[n]`,
  which has no value off the integers).  An integer-only *alternating* summand
  no longer goes to Cohen–Villegas–Zagier, whose moment-sequence model a
  staircase or a kink at every digit length is not: `(-1)^n/IntegerLength[n]`
  was −0.75, `(-1)^n/BitLength[n]` −0.899269 and `(-1)^n/(n IntegerLength[n])`
  −0.719391 (the sums are −1, −1 and −0.720272917554751845719…).  An integer-only summand with an integer lower bound
  and unit step (Automatic method) goes first to an **integer-series engine**
  that reads the structure of the head (128 terms, widened to 1100 when it shows
  breakpoints or the terms are cheap) from the cubic extrapolation of
  `log|a_n|` from each side:
  - *smooth* (one law, constant or strictly alternating sign): Levin's
    u-transform from the best of several starts (a direct head below the start;
    several degrees per start; error = the larger of the transform's last step
    and its stability factor `Σ|w_j/ω_j| / |Σ w_j/ω_j|` times the data error,
    widened to any irreconcilable disagreement between starts).  `1/Round[n]^2`
    and `Σ 1/BesselJZero[0, n]^2 = 1/4` come out to machine precision;
  - *blocked* (smooth on `[b^(k-1)+c, b^k+c)`, jumps — or a sign flip — exactly
    at every resolvable `b^j + c`, integer `b ≥ 2`, `|c| ≤ 2`, at least two
    breakpoints): the sum becomes the series of block sums, each by
    Euler–Maclaurin on the block (integral in `log n` by Gauss–Legendre over a
    local Lagrange interpolant of the integer samples, widths chosen from the
    `((q/2)!)²/x^q` bound; endpoint derivatives from finite differences), so a
    block of 10^40 terms costs a few dozen samples.  When the terms are
    `(-1)^n G(n)` with `G` blocked (the sign is read with `(-1)^n` divided out
    when that leaves fewer changes), a block is summed by **Boole's formula**,
    `Σ_{A}^{E} (-1)^n G(n) = (-1)^A F(A) + (-1)^E (G(E) − F(E))` with
    `F = G/2 − Σ_j (4^j − 1) B_2j/(2j)! G^(2j−1)`: no integral, only the two
    endpoint stencils, whose differences come from the iterated difference
    table so that a constant block cancels to an exact 0 (a level of six exact
    zeros is settled).  The block series is summed
    by the same engine, recursively (a level may itself be blocked); its terms
    carry the Levin guard bits (`tb + L + 16`) because the transform amplifies
    their errors, and its first start is placed past the block sums' `b^-k`
    Euler–Maclaurin transient.  Indices are bounded at 60000 bits; a level the
    budget cuts short is closed by a geometric tail (charged in full) or a
    power-law bound — unbounded when the decay exponent is ≤ 1.2, in which case
    the value is returned claiming no digits (error = |value|).  A verified block
    structure is never overridden by the Wynn estimate;
  - *rough* (prime gaps, divisor counts, a sign change off the breakpoints such
    as `(-1)^n/f(BitLength[n])`): declined, and the two-length Wynn estimate
    above stands (when both run, the smaller honest error wins);
  - *staircase* (the summand is `f(n, s(n))` with one staircase atom
    `s = Floor/Ceiling/IntegerPart/Round[g]` of an increasing `g`, `f` smooth
    in `n`): tried when the terms show no geometric structure.  The blocks are
    the level sets of `s`; the breakpoints `start(k) = min{n : s(n) ≥ k}` come
    from `g`'s inverse (Solve, checked at a sample point) — `Ceiling[g⁻¹(k)]`,
    `Floor[g⁻¹(k−1)] + 1` for `Ceiling`, `Ceiling[g⁻¹(k − 1/2)]` for `Round` —
    and are then corrected by evaluating `s` exactly at the neighbouring
    integers, so `s(start − 1) < k ≤ s(start)` always holds: squares for
    `Floor[Sqrt[n]]`, cubes for `Floor[n^(1/3)]`, `3k` for `Floor[n/3]`,
    `Ceiling[E^k]` for `Floor[Log[n]]`.  The head must agree (jumps and sign
    changes only on those breakpoints, smooth between them), and the blocks are
    summed by the machinery above.  An inexact inverse (`Ceiling[E^k]`) puts a
    rounding transient `~1/start(k)` into the block sums; the block series is
    started past it, and declined when that is beyond 4000 terms.  An
    alternating summand on such breakpoints is declined: its Boole block sums
    depend on the parities of `Ceiling[E^k]`, which follow no law.
    `(-1)^n/Floor[Sqrt[n]]`, `(-1)^n/Floor[n^(1/3)]`, `(-1)^n/Ceiling[Sqrt[n]]`
    are −Log[2] to any precision, `(-1)^n/Round[Sqrt[n]]` is 0,
    `1/Floor[n^(1/3)]^4` is `Σ_k (3k² + 3k + 1)/k⁴`; a summand that varies
    between the steps is integer-only too (it is not left to Euler–Maclaurin or
    the alternating accelerator): `(-1)^n/(n Floor[Sqrt[n]])` is −0.7554469177
    (it was −0.756069, silently), `1/(n^2 Floor[Sqrt[n]])` 1.4737174342257,
    `1/(n Floor[Log[n]]^2)` from 3 1.7366585258577.  A staircase the engine
    still declines — `(-1)^n/Floor[Log[n]]`, `(-1)^n/Floor[Sqrt[2 n]]`, or a
    summand vanishing between its steps (the paired
    `−1/IntegerLength[2m−1] + 1/IntegerLength[2m]`, −0.666667 for −1) — has no
    partial-sum model either, and is declined with `NSum::conv`, unless the
    arithmetic tail model (`PrimePi[k]`) checks the Wynn estimate.

  **Term test on witness subsequences.**  Before any extrapolation (with
  `VerifyConvergence`), a summand holding a digit or arithmetic head of the
  index is tested along the subsequences where that head's value is known:
  `n = d b^t` for `DigitCount[n, b, e]` (value 1, `t` or 0),
  `IntegerLength[n, b]` (`t + 1`) and `BitLength[n]` (`b = 2`); `n = m t + r`
  for `Mod[n, m]` (`r`); the primes for `PrimeOmega`, `PrimeNu`,
  `DivisorSigma[k, n]`, `EulerPhi`, `MoebiusMu`, `LiouvilleLambda`,
  `MangoldtLambda` (1, 1, `1 + p^k`, `p − 1`, −1, −1, `Log[p]`).  With the
  sign factors `(-1)^e` dropped, a nonzero `Limit` of `|a|` along one of them
  proves divergence: `NSum::div`.  `(-1)^n/DigitCount[n, 2, 1]` (±1 at every
  power of 2; it was 3.24 with `NSum::accgl`), `1/DigitCount[n, 2, 1]^2`,
  `(-1)^n Mod[n, 3]` (it was 0.), `(-1)^n/PrimeOmega[n]` and
  `(-1)^n/DivisorSigma[0, n]` are `NSum::div`.  When no limit is found the
  term is sampled far out on the same subsequences (`n` to `2^100`, primes to
  `10^16`); one on which it is not seen to decay declines the sum with
  `NSum::conv`.

  **Periodic coefficients, by residue class.**  A summand whose index enters
  through periodic atoms -- `Mod[P(n), q]`, `JacobiSymbol[P(n), q]`,
  `DirichletCharacter[q, j, P(n)]`, or a root-of-unity power / trigonometric
  function of rational frequency inside another function -- is summed by
  residue class modulo the least common period `m` of its atoms (proved, then
  checked on three periods): with every atom fixed at its value on the class,
  `H(j) = Σ_r f(n0 + (m j + r) d)` is an ordinary smooth summand.  When every
  class is a power `c (a j + b)^-s` of a linear form, the value is the
  `Sum`Periodic` Hurwitz closed form (`Re s > 1`, or `Re s > 0` when the
  leading coefficients cancel; the regularised digamma sum at `s = 1`), at the
  requested precision; otherwise `H` is summed by the smooth machinery (as one
  fraction when rational).  Grouping is built only after each class's terms
  are shown to tend to 0, and the convergence test reads the same
  decomposition.  `(-1)^n Mod[n, 3]/n` is `(Sqrt[3] Pi - 9 Log[2])/9 =
  -0.0885473924818727` (it was -0.0889026 with `NSum::accgl`),
  `(Mod[n, 3] - 1)/n` is 0.2470062503 (it was 0.2294945, no warning),
  `KroneckerDelta[Mod[n, 3], 1]/n^2` is `PolyGamma[1, 1/3]/9` (it was 1.109
  with `NSum::accgl`), `JacobiSymbol[n, 7]/n` is `Pi/Sqrt[7]`; `Mod[n, 3]/n`
  (it was 3.72) and `Mod[n, 3]/Sqrt[n]` are `NSum::div`.

  Σ `1/(n IntegerLength[n]^2)`, `1/(n BitLength[n]^2)`, `1/(n IntegerLength[n]!)`,
  `(-1)^BitLength[n]/(n BitLength[n])` are exact to the target at machine
  precision and `WorkingPrecision -> 60`, and so are the alternating
  `(-1)^n/IntegerLength[n]` (−1), `(-1)^n/Floor[Log[2, n]]` from 2 (0),
  `(-1)^n/(n BitLength[n])`, `(-1)^n/(n^2 IntegerLength[n])` and
  `(-1)^n IntegerLength[n]/n` (checked against `Σ_d (T(b^(d−1)) − T(b^d))/d`,
  `T(a) = Σ_{n≥a} (-1)^n/n` in `PolyGamma`); `1/f(n)` with `f(n) = n f(d(n))^2` gets
  7 digits with a bracketing `NSum::accgl`.  Self-similar summands nested past
  any reachable index (Putnam 2002 A6, `f(n) = n f(BitLength[n])`) return with
  an `NSum::accgl` error that brackets the true sum.

### Finite ranges

A finite sum has an exact answer, so it is never extrapolated (v0.6513; through
v0.6511 a span of more than ~30 terms was the difference of two extrapolated
infinite tails whenever the head terms looked non-increasing, and both tails of
`1/k` diverge: `NSum[1/k, {k, 1, 10^6}]` was `3.81593` and `NSum[1, {k, 1,
10^5}]` failed with `NSum::ncvg`).  `Method` and `NSumTerms` do not apply to a
finite range.  In order:

1. **Direct, compensated.** Up to 4·10^6 terms when the summand compiles (the
   compiled program serves each term with its arguments prepared once, ~30–70 ns
   a term), or 10^5 terms when it is interpreted (~1.5 µs a term) or at
   `WorkingPrecision` (compiled MPFR where possible). Machine terms are added
   with Neumaier's compensated sum, real and imaginary parts separately, so the
   rounding error does not grow with the count; the MPFR sum runs at the guarded
   working precision.
2. **Finite Euler–Maclaurin, verified** (machine precision, beyond the direct
   budget, for a summand that extends off the integers):
   `Σ = (1/h)∫ f + (f(a) + f(b))/2 + Σ_j B_2j/(2j)! h^(2j-1) (f^(2j-1)(b) − f^(2j-1)(a))`,
   with the integral by adaptive Gauss–Kronrod (on `log x` when the range keeps
   one sign) and the derivatives at **both** ends from circle-DFT Taylor
   coefficients. Before it is tried, the summand must pass a smoothness probe on
   48 log- and linear-spaced points: the off-grid midpoint `f(x + h/2)` must
   match the mean of its neighbours to 5%, which rejects aliased extensions
   (`Cos[2 Pi k]`, `(-1)^k`), sawtooth forms and unit-width peaks at a probe.
   The sum is then computed twice: once with a 64-term head and 16-term tail
   summed directly, and once with a 160-term head, a 48-term tail and a 64-term
   window at the largest probed term summed directly between two
   Euler–Maclaurin blocks. It is accepted only when the two agree to
   `max(tolerance, 1e-12 |S|)` and to `1e-10 |S|` whatever the goal.
   `NSum[1/k, {k, 1, 10^8}]` takes ~2 ms and agrees with `HarmonicNumber[10^8]`
   to the last digit.
3. **Direct again** when the check fails, up to 10^8 compiled terms (~5 s) or
   2·10^6 interpreted ones. `Sin[k]/k`, `(-1)^k/k`, `Cos[2 Pi k]/k` and
   `1/(1 + (k - 5·10^6 - 1/3)^2)` over `{k, 1, 10^7}` land here and are exact.
4. **Beyond that,** the best value is returned with `NSum::accgl` when the two
   Euler–Maclaurin estimates agree to `1e-8`; otherwise the call stays
   unevaluated with `NSum::nsum` (`NSum[1/Prime[k], {k, 1, 10^9}]`).

A negative step sums the same points from the far end. The limits of any
sampling method apply to step 2: a feature narrower than the probe spacing and
missed by both splits is invisible to it, so a summand with an isolated spike
over a span past the direct budget is best split at the spike.

### Options

| Option | Default | Meaning |
|--------|---------|---------|
| `Method` | `Automatic` | `Automatic`, `EulerMaclaurin`, `AlternatingSigns`, `WynnEpsilon`, `"Levin"` / `"LevinU"` / `"LevinT"` / `"LevinV"`. |
| `WorkingPrecision` | `MachinePrecision` | `MachinePrecision`, or digits → MPFR. |
| `NSumTerms` | `15` | head terms summed explicitly before extrapolation. |
| `NSumExtraTerms` | auto | length of the Wynn partial-sum sequence. |
| `WynnDegree` | `1` | `WynnEpsilon` iterations. |
| `VerifyConvergence` | `True` | convergence test of infinite sums (symbolic, then the numeric profile); `False` skips it. |
| `AccuracyGoal` / `PrecisionGoal` | `MachinePrecision` / `Automatic` | absolute / relative error targets in the combined tolerance (see intro). |

### Convergence

For infinite sums `VerifyConvergence -> True` decides convergence **before**
anything is extrapolated, in two stages.

**Symbolically, at a symbolic index** (`ns_smooth_convergence`).  The summand is
evaluated with the index shadowed (under a 1 s CPU budget, messages muted and
invisible to `Check[]`) and handed to the tests `Sum` itself uses
(`sum_series_convergence` in `src/sum/sum_converge.c`): the ratio test with
Raabe's test, the p-test and Bertrand's test on the growth `k^a Log[k]^b`, the
term test, Leibniz for a monotone `(-1)^k` term, and a sum by its terms.  A
summand they cannot read as written, such as a difference whose leading orders
cancel (`Sqrt[k + 1] - Sqrt[k]`), is read by its leading asymptotic term from
`Series[f, {k, Infinity, 4}]` (limit comparison).  `1/k`, `1/(k Log[k])`,
`1/Sqrt[k]`, `Log[1 + 1/k]`, `Sqrt[k + 1] - Sqrt[k]` and
`Gamma[k + 1/2]/Gamma[k + 1]` give `NSum::div` and `ComplexInfinity`
(`NSum[1/k, ...]` used to return `4.82` with only `NSum::accgl`); `(-1)^k/k`,
`1/k^1.0001` and `1/(k Log[k]^2)` are proven convergent and summed.  The cost
on an ordinary convergent sum is one symbolic evaluation and a growth walk
(~0.2 ms).  Arithmetic summands are decided by comparison instead (below).

**Numerically**, when the symbolic stage cannot decide: a tail ratio test on
the far-tail ladder; terms still clearly growing (`|a_{k+1}/a_k| > 1`) give
`NSum::div` and `ComplexInfinity`.  That test is blind to ratios → 1: at the
convergence boundary convergence is undecidable from finitely many samples
(the Cauchy-condensation terms of the divergent `Σ 1/(n ln n)` are numerically
indistinguishable from those of the convergent `Σ 1/n^1.1`).  So a summand the
symbolic tests cannot read either (an unknown head, an oscillation in the
boundary band, an exponent within rounding of `1` such as `Log[k]/k^(1 + 10^-13)`;
a pure p-series `1/k^(1 + 10^-13)` takes the Hurwitz closed form below)
returns its extrapolated value, with `NSum::accgl` / `NSum::ncvg` when the
extrapolation has not stabilised.  The symbolic stage never gives a false
divergence: an order within rounding of a threshold is undecided, not the
threshold.

**Generalised p-series** are not extrapolated at all.  A summand that is a
finite sum of terms `c (a k + b)^-s` (`c` free of `k`, `a`, `b` real, `Re s >
1`, every base positive on the range) is the closed form
`Σ c (a d)^-s HurwitzZeta[s, (a imin + b)/(a d)]`, evaluated with
`log2(1/|s - 1|)` extra bits (the digits the pole cancels) and rounded to the
working precision.  `NSum[1/k^(1 + 10^-13), {k, 1, Infinity}]` is
`1.0000000000000578*^13` (`Zeta[1 + 10^-13]`); it was `4.81596` with
`NSum::accgl`, since a tail decaying like `k^(-10^-13)` is a constant to every
sampled model.  `NSum[1/(2 k + 1)^3, {k, 0, Infinity}]` is `7 Zeta[3]/8`.
The shape `c (a k + b)^-s` is read by the same matcher as `Sum`Hurwitz`
(`sum_power_of_linear`).

**Internal probes are silent.** Every sample OFF the summation lattice
`imin + k di` (the continuity and step-function tests at `imin + 1/2`, the
term-noise derivative, the Euler–Maclaurin nodes) is a probe: its messages are
neither printed nor seen by `Check[]`. `NSum[1/(n IntegerLength[n]^2), {n, 1,
Infinity}]` printed `IntegerLength::int` for `IntegerLength[1.5]`, and `Check`
returned its failure branch for the correct value `4.32597084672048487...`
(= `Σ_d (ψ(10^d) - ψ(10^(d-1)))/d^2`, checked to 30 digits). A message at a
lattice term is the user's and still reaches `Check`
(`NSum[1/(n IntegerLength[n]^2), {n, 1/2, Infinity}]`).

**Summands that vanish at the integers.** `Sin[Pi k]` is exactly `0` at every
integer, but its machine value there is the rounding of `Pi k`, which grows like
`k eps`.  When every sampled term is below `1e-10` of the summand's size at
`k + 1/2`, `Simplify[f, k ∈ Integers]` (2 s CPU budget, silent) is asked, and a
proof of `0` gives the sum `0.`: `NSum[Sin[Pi k], {k, 1, Infinity}]` is `0.` (it
was `NSum::div` and `ComplexInfinity`).  Each term of a `Plus` summand is asked
separately and the vanishing ones are dropped before anything samples the
continuous extension (`NSum[Sin[Pi k] + 1/k^2, ...]` is `Pi^2/6`; it was
`1.6253`).  The numerical growth test also discounts rounding noise: a far term
below `64 eps (|x| |f'(x)| + |f(x)|)` is not growth.

**A `(-1)^k` inside a nonlinear function of the term** (`Log[1 + (-1)^k/k]`) is
summed over consecutive pairs `f(k0 + 2 m d) + f(k0 + (2 m + 1) d)`, in which
every sign `c^(a k + b)` with `c^a = -1` is fixed, so the pair is smooth in `m`.
Grouping leaves a convergent sum unchanged; it runs only after the divergence
tests.  The alternating accelerator models the magnitudes as a smooth sequence,
which these are not (`|t_2m| = |t_(2m+1)|`): `NSum[Log[1 + (-1)^k/k], {k, 2,
Infinity}]` is `0` (it was `0.0246`).  A sign that only multiplies the term
(`(-1)^k/k`) keeps the alternating-series methods.

`VerifyConvergence -> False` skips both stages and returns the formal
accelerated value (e.g. `NSum[2^i, {i,0,Infinity}]` gives the Shanks value
`-1`).

### Arithmetic summands

A summand built from `Prime[k]`, `PrimePi[k]`, `EulerPhi[k]`, `DivisorSigma[a, k]`
(real `a`), `MangoldtLambda[k]`, `PrimeOmega[k]`, `PrimeNu[k]`, `MoebiusMu[k]` or
`LiouvilleLambda[k]` that no closed form above takes (the Dirichlet series, the
prime-zeta route) has its convergence **decided before anything is extrapolated**,
by comparison with a smooth series whose verdict comes from `Sum`'s growth test
(absolute convergence, the term test, or the divergence of a one-signed series):

- `Prime[k] ~ k Log[k]` and `PrimePi[k] ~ k/Log[k]` are substituted (limit
  comparison): `1/Prime[k]` (`Σ 1/p`) diverges, `1/(Prime[k] Log[Prime[k]])`
  (`~ 1/(k Log[k]^2)`) and `1/(Prime[k] Log[Prime[k]]^2)` converge;
- a nonnegative `A(k)` with a known summatory asymptotic, as one factor `A(k) h(k)`
  of a power-log weight `h`, is replaced by its mean value (partial summation):
  `EulerPhi -> k`, `DivisorSigma[a, .] -> k^a` (`a > 0`), `Log[k]` (`a = 0`), `1`
  (`a < 0`), `MangoldtLambda -> 1`, so `EulerPhi[k]/k^2` and `DivisorSigma[0, k]/k`
  diverge and `DivisorSigma[0, k]/(k Log[k]^3)` converges;
- `PrimeOmega` and `PrimeNu` are bounded by `1 <= A <= Log[k]/Log[2]`;
- `MoebiusMu` / `LiouvilleLambda` times `h ~ k^a Log[k]^b`: convergent for
  `a <= -1` (for `a = -1` by the prime number theorem with its error term),
  divergent for `a > -1/2` and for `a = -1/2, b >= 0`; `-1 < a < -1/2` is the
  Riemann hypothesis and stays undecided.

A proven divergence gives `NSum::div` and `ComplexInfinity`.  An undecided one
(`MoebiusMu[k]/k^(3/4)`, an arithmetic head with another argument, two in one
term) gives `NSum::conv` and the call stays unevaluated: a partial-sum
extrapolation of a non-smooth summand is no evidence of convergence.
`VerifyConvergence -> False` skips the test.  (`NSum[1/Prime[k], ...]` used to
return `2.41` with only `NSum::accgl`.)

**Inverse powers of `Log[p]`.**  A prime summand `c p^-s Log[p]^-m` (integer
`1 <= m <= 4`, real `s >= 1`; `s = 1` converges for every `m >= 1`) is summed
exactly by the prime-zeta route: the tail is an integral of the prime zeta
tail, `Σ_{p > p_K} p^-s Log[p]^-m = 1/(m-1)! ∫_s^∞ (t - s)^(m-1) P_K(t) dt`, with
`P_K` written through `log ζ` by Möbius inversion, the Euler factors of the head
primes integrated in closed form and `log ζ` by Clenshaw–Curtis (the pole at
`t = 1` subtracted analytically).  `NSum[1/(Prime[k] Log[Prime[k]]), {k, 1,
Infinity}]` is `1.636616323351261` (`1.63661632335126086856965800392` at
`WorkingPrecision -> 30`, 1 s); it was `1.519` with a stated error of `0.013`.

**Honest error of an extrapolated arithmetic sum.**  A summand no closed form
takes (`1/(Prime[k] Log[k]^2)`, `1/(k Log[Prime[k]]^2)`) is extrapolated, and
the disagreement of two extrapolations describes the transform, not the sum:
on a tail like `1/Log[k]^2` both are biased alike.  For a summand in
`Prime[k]` / `PrimePi[k]` the error is checked against an independent
estimate: the first 2000 terms summed plus the tail of the prime number
theorem's second-order model (`Prime[k] ~ k (Log[k] + Log[Log[k]] - 1)`,
`PrimePi[k] ~ k/(Log[k] - 1)`) integrated; the model's uncertainty is measured
against the first-order forms.  When the two estimates differ by more than
that, the difference is the error reported.  `NSum[1/(Prime[k] Log[k]^2), {k,
2, Infinity}]` is `1.1024` with an error of `0.011` (the sum is `1.11336`; the
error claimed was `0.0029`).

### Messages

| Message | When |
|---------|------|
| `NSum::div`  | The sum does not appear to converge (returns `ComplexInfinity`). |
| `NSum::conv` | The convergence of an arithmetic summand could not be established; unevaluated. |
| `NSum::ncvg` | The extrapolation did not converge (try more `NSumExtraTerms` or higher `WorkingPrecision`). |
| `NSum::nnum` | The summand did not evaluate to a number at a term. |
| `NSum::badopt` | Invalid option value. |

### Examples

```mathematica
In[1]:= NSum[(-5)^i/i!, {i, 0, Infinity}, NSumTerms -> 25] - Exp[-5]
Out[1]= 1.4*10^-15

In[2]:= NSum[1/i^2, {i, 1, Infinity}] - Pi^2/6 // N
Out[2]= 2.2*10^-16

In[3]:= NSum[1/n^(11/10), {n, 1, Infinity}, WorkingPrecision -> 40] - Zeta[11/10]
Out[3]= -2.78*10^-27

In[4]:= NSum[(-1)^x/(1 + (x - 12)^2), {x, 0, Infinity}, Method -> "AlternatingSigns", WorkingPrecision -> 30]
Out[4]= 0.275193859413953039568971561592

In[5]:= NSum[1/2^i, {i, 0, Infinity, 2}]
Out[5]= 1.33333                                    (= 4/3)

In[6]:= NSum[Log[x]/x^(2 + 2 I), {x, 1, Infinity}]
Out[6]= -0.182175 - 0.136618 I

In[7]:= NSum[1/i^2, {i, 100, 10^6}]
Out[7]= 0.0100492

In[8]:= NSum[(-1)^n (2/n)^k/k^2, {n, 2, Infinity}, {k, 1, n}]
Out[8]= 0.770188

In[9]:= NSum[2^i, {i, 0, Infinity}]
        NSum::div: the sum does not appear to converge
Out[9]= ComplexInfinity

In[10]:= NSum[1/n^2, {n, 1, Infinity}, Method -> "Levin", WorkingPrecision -> 30]
Out[10]= 1.644934066848226436472415166646   (= Pi^2/6; Levin reaches full precision on smooth series)
```

### Resolved limitations

Three `NSum` deficiencies surfaced while validating `NProduct` have been fixed
(2026-06-14):

1. **Peaked / late-settling summands** (was false divergence).  A geometric
   far-tail ladder now sees structure beyond the head probe, so a summand that
   peaks late (e.g. `NSum[1/(1+(k-20)^2), {k, 0, Infinity}]` ≈ 3.10462) is summed
   correctly and never mistaken for divergent — while genuinely divergent series
   (`2^k`) are still flagged.
2. **Accuracy at high `WorkingPrecision`** (was an EM ceiling).  Scaling the
   tail-integral tolerance to `WorkingPrecision`, computing the correction series
   from numerical contour derivatives once symbolic `D` balloons, and evaluating
   the summand with guard digits now reach the requested precision on composite
   summands: `NSum[Log[1+1/n^2], …, WP -> 35]` and
   `NSum[Log[E^(-1/(2n))(1+1/(2n))], …, WP -> 35]` give ~33–34 correct digits
   (were ~8–12).

### Remaining limitation

**Nested mixed alternating + smooth summands.**  An infinite-*outer*
multidimensional **product** whose log-summand is alternating with a smooth
(non-alternating) tail — `NProduct[1+(-1)^n (2/n)^k/k^2, {n,2,Infinity},
{k,1,n}]` ≈ 0.607 vs the true ≈ 0.564 — is not summed to high accuracy by any
single classical accelerator (Euler–Maclaurin, Wynn, or Cohen–Villegas–Zagier
each miss it).  The routing is correct (no invalid EM, no hang); the residual
~few-percent error is inherent to the extrapolation.  Infinite-outer
multidimensional **sums** (`NSum[(-1)^n (2/n)^k/k^2, {n,2,Infinity},
{k,1,Infinity}]` ≈ 1.14434, `{k,1,n}` ≈ 0.770188) and all finite ranges are
accurate.

**Wave 5 (2026-11).** The inner `NSum` of a multidimensional sum, evaluated while an outer index is still symbolic, stays unevaluated quietly (no `NSum::nnum`).

## NProduct

Numerical multiplication.  `NProduct[f, {i, imin, imax}]` gives a numerical
approximation to the product of `f` for `i` from `imin` to `imax` (which may be
`Infinity`); `NProduct[f, {i, imin, imax, di}]` uses step `di`, and
`NProduct[f, {i,…}, {j,…}, …]` is multidimensional (an inner bound may depend on
an outer index). `NProduct[f, {n}]` is `Floor[n]` numeric factors, by the
`Product[f, {n}]` convention (v0.6511): `NProduct[2, {3}]` is `8.0`. Anything
else gives `NProduct::itraw`.  Implemented in `src/numerical_calculus/nprod.{c,h}`.
Attributes: `HoldAll, Protected`.

A factor that is numerically 0 among the leading factors (the first 1024 of an
infinite product, up to 100000 of a finite one) makes the product `0.`:
`NProduct[k - 3, {k, 1, 5}]` and `NProduct[1 - 1/k^2, {k, 1, Infinity}]` are
`0.` (the log-sum below cannot represent `Log[0]`).

Per Keiper (1992) the product is evaluated as `Exp[NSum[Log[f], …]]`, reusing
the full NSum engine: Euler-Maclaurin (`Method -> "EulerMaclaurin"`, default for
monotone factors), Wynn epsilon (`Method -> "WynnEpsilon"`), automatic method
selection, MPFR working precision, the finite-range engine (direct
compensated summation, then verified finite Euler–Maclaurin; see NSum's
"Finite ranges" — `NProduct[1 + 1/k^2, {k, 1, 10^6}]` is `3.6760742343009`,
it was `3.6760779` through v0.6511), and the
convergence test (factors are checked for `-> 1`; a divergent product such as
`∏(1+2^i)` returns `ComplexInfinity`).  Options: `Method`, `WorkingPrecision`,
`NProductFactors` (leading factors taken explicitly, default 15),
`NProductExtraFactors`, `WynnDegree`, `VerifyConvergence`, `AccuracyGoal`,
`PrecisionGoal`.  On the arbitrary-precision path NProduct carries guard digits
because `Exp` turns the exponent's absolute error into the product's relative
error.

**Infinite products sum a cancellation-free logarithm.** A convergent product
has factors `f = 1 + g` with `g -> 0`, and `Log[f]` in floating point keeps
only the digits of `g` that survive `1 + g` (an exact `0` once `g < 1e-16`).
For an infinite range NProduct therefore sums `2 ArcTanh[g/(2 + g)]`, which
equals `Log[1 + g]` on the principal branch, with `g = f - 1` formed
symbolically (over a common denominator when the `1` does not cancel by itself).
The Euler–Maclaurin derivatives are taken of the equal `Log[f]`, so they stay
compact. A factor `E^h` sums `h`. That form is singular at a factor of exactly
`-1`. When the leading factors (probed until 16 in a row have `|g| < 1/2`)
include one, they are multiplied out directly and the sum starts after them.
`NProduct[1 + 1/k^2, {k, 10^6 + 1, Infinity}]` is `1.000001`
(`1 + 9.9999999999967e-7`). It was `1 + 8e-11` with `NSum::ncvg` through
v0.6513. Messages from the internal sum carry the `NProduct` head, and
`ncvg` names `NProductExtraFactors`.

**The term test comes first.** A factor must tend to `1`.  From the factor's
growth (`product_term_test`, `src/sum/sum_converge.c`): `|f|` tending to
`Infinity` or to a limit above `1` gives `NProduct::div` and `ComplexInfinity`;
a limit below `1` gives `0.`; an alternating factor with `|f| -> 1`
(`(-1)^k (1 + 1/k^2)`, factors `-> ±1` in turn, so the partial products keep
flipping sign) gives `NProduct::div` and stays unevaluated.
`NProduct[(-1)^k 2, {k, 1, Infinity}]` is `ComplexInfinity` with
`NProduct::div` (it was a meaningless complex number with only
`NProduct::accgl`).  `Product`'s own convergence gate uses the same test.

**Alternating factors are paired.** A factor with a sign of period 2
(`(-1)^k`) is multiplied over consecutive pairs `f(k0 + 2 m d) f(k0 + (2 m + 1)
d)`, signs fixed (see NSum).  Once the factors tend to `1` the paired product
has the same limit, and it is smooth in `m`.  `NProduct[1 + (-1)^k/k, {k, 2,
Infinity}]` is `1.` (it was `1.02488`; each pair `(1 + 1/(2m))(1 - 1/(2m+1))` is
exactly `1`), `NProduct[1 + (-1)^k/k^2, {k, 2, Infinity}]` is `Sinh[Pi/2]/2`,
and `NProduct[1 + (-1)^(k + 1)/(2 k), {k, 1, Infinity}]` is
`Sqrt[Pi]/Gamma[3/4]^2`.

**Divergence is read by its sign.**  The log-sum's convergence is decided by
NSum's tests (above, symbolic and arithmetic), and a divergent one by the
**direction** of `Σ Log|f|`: the leading coefficient `C` of the term's growth
`C k^a Log[k]^b` (`sum_divergence_direction`, by `Limit`), or, for an
arithmetic summand, that of its comparison model, or, for a log-sum still
growing far out, the sign of its far terms.
- `-Infinity`: the product tends to `0` and IS `0.`, with no message:
  `NProduct[1 - 1/Prime[k], {k, 1, Infinity}]` (`Σ Log[1 - 1/p] = -∞`; it was
  `ComplexInfinity` with `NProduct::div`), `NProduct[1 - 1/(k + 1), ...]`,
  `NProduct[1 - 1/(2 k), ...]`, `NProduct[1/k!, ...]` (these returned numbers
  with `NProduct::accgl`).
- `+Infinity`: `NProduct::div` and `ComplexInfinity` (`∏(1 + 1/k)`,
  `∏(1 + 1/Prime[k])`, `∏(1 + 2^k)`).
- no readable direction (an oscillating or complex leading term,
  `∏(1 + I/Sqrt[k])`): `NProduct::div`, and the call stays unevaluated.
Before the log-sum, the factor itself goes through `Product`'s test
(`product_convergence`), which also sees `Σ g^2`: `NProduct[1 + (-1)^k/Sqrt[k],
{k, 2, Infinity}]` (`Σ g` converges, `Σ g^2` diverges) is `0.`.
`VerifyConvergence -> False` skips all of these.  NProduct may leave a harmless
`+0. I` residue on products of real negative factors.

### Examples

```mathematica
In[1]:= NProduct[1 - 1/n^2, {n, 2, Infinity}]
Out[1]= 0.5

In[2]:= NProduct[(n^2)/(n^2 - 1), {n, 2, Infinity}]
Out[2]= 2.0

In[3]:= NProduct[1 + 1/n^2, {n, 1, Infinity}]
Out[3]= 3.67608
```

`In[1]` is the telescoping product `∏(1−1/n²) = 1/2`; `In[2]` is its reciprocal,
`2`; `In[3]` is `Sinh[Pi]/Pi ≈ 3.67608`.

**Wave 5 (2026-11).** A finite machine-precision product of at most 10^5 factors multiplies its factors (`NProduct[2, {3}]` is `8.`).

## NIntegrate

### One-dimensional rules: peaks, singular endpoints, lattice jumps

- **`MinRecursion -> m`** starts the adaptive Gauss-Kronrod rule from `2^m` equal
  panels (capped at `2^16`), every one sampled before any refinement, and the
  double-exponential rules (tanh-sinh, exp-sinh, sinh-sinh) give no convergence
  verdict before step `2^-m`.  (It used to raise the maximum subdivision count.)
  `NIntegrate[Exp[-10^6 (x - 0.123456)^2], {x, 0, 10}, MinRecursion -> 5]` is
  `0.00177245`.
- **`NIntegrate::izero`**: when every sample of the rules is exactly 0 the value
  `0.` is returned with "Integral and error estimates are 0 on all integration
  subregions. Try increasing the value of the MinRecursion option. If value of
  integral may be 0, specify a finite value for the AccuracyGoal option."  Not
  emitted for an integrand free of the variable (`NIntegrate[0, {x, 0, 1}]`) or
  under an explicit finite `AccuracyGoal`.  Before it is emitted, a finite range
  is re-sampled from `2^6`, `2^9` and `2^12` equal panels and an infinite one has
  `|f|` probed on a log grid of offsets `10^-6 .. 10^8`; any non-zero sample makes
  that the answer's starting point instead.
- **Narrow peaks** read off the integrand -- `E^q` with `q` a quadratic of
  negative leading coefficient (or the maxima of `E^p`, `p` a polynomial of degree
  3..24), a Lorentzian `q^-k`, `Sech` / `Cosh^-k` of a linear argument -- seed the
  Gauss-Kronrod partition with the centre and a geometric ladder of offsets
  (`2w, 16w, 128w, ...`) on a finite range, and split an infinite range at the
  peak (each tail an exp-sinh half line started there).
  `NIntegrate[Exp[-(x - 100)^2], {x, -Infinity, Infinity}]` is `Sqrt[Pi]` (it was
  `0.`, silently).
- **Algebraic and logarithmic endpoint singularities** at an endpoint `c != 0`
  (`(p(x))^alpha`, `Log[p(x)]`, `p` or `Abs[p]` a polynomial vanishing at `c`) are
  integrated in the offset `t = |x - c|` with every polynomial base re-expanded
  about `c` (`1 - (1 - t)^2 = 2 t - t^2`), so the rules reach the singular point
  itself; both ends singular: split at the midpoint.  At machine precision the
  range is also split at the interior real roots of such bases (`Log[x]` on
  `[-1, 1]`).  The tanh-sinh range extends to where the endpoint offset leaves
  the double range (`|t| <= 6.2`): `x^-0.9` on `[0, 1]` takes 275 samples to
  15.8 digits (it took 8727 to 8), `1/Sqrt[1 - x^2]` on `[-1, 1]` is `Pi` to the
  last bit.
- **Lattice heads**: the jumps of `Floor`, `Ceiling`, `Round`, `IntegerPart`,
  `FractionalPart`, `Mod` and `Quotient` of any argument, and of `UnitStep`,
  `HeavisideTheta`, `Sign`, `Abs`, `Ramp`, `Boole`, `If` and `Piecewise` of a
  non-polynomial argument, are found numerically (the argument sampled on 1024
  cells, each crossing bisected to the last bit) and the range is split there, in
  every build; at `WorkingPrecision` the levels of a polynomial argument are exact
  roots.  `NIntegrate[Floor[1/x], {x, 1/100, 1}]` (99 jumps) is
  `HarmonicNumber[100] - 1` to machine precision (it had 3 digits);
  `NIntegrate[UnitStep[Sin[x]], {x, 0, 10}]` is `2 Pi`.
- **Monotone phases on a half line**: `A(x) K(g(x))` (`K` = `Sin` or `Cos`) on
  `[a, Infinity)` with `g` non-linear, monotone and unbounded (`E^x`, `x^2 + x`,
  `Sinh[x]`) is integrated in the phase `u = g(x)` -- the inverse from `Solve`,
  verified numerically at `a + 10^-2 .. a + 10^4` -- as a Fourier integral of
  frequency 1.  `NIntegrate[Sin[Exp[x]], {x, 0, Infinity}]` is
  `Pi/2 - SinIntegral[1]` in 2 ms (it ran without end).
- **Half-line evaluation budget**: a sample beyond `10^3 (1 + |a|)` of the start
  that costs over 50 ms and 100 times the first sample sets a horizon no later
  sample passes, and the machine half-line cascade stops after 30 s with
  `NIntegrate::slwcon`; its internal samples are muted (no `General::unfl`).
- **Damped Fourier integrals**: a linear-phase integrand the Ooura-Mori rule does
  not settle (`Cos[1000 x] Exp[-x]` on `[0, Infinity)`) is contour-rotated at once,
  with machine-precision rays when no Bessel factor is involved: 1.2 ms (916 ms
  and `General::unfl` before).
- **Algebraic tails**: a non-oscillatory half-line integrand the cascade cannot
  settle is retried in `s = Log[x]` (symbolically, so `(E^s)^-1.01 E^s` is
  `E^(-0.01 s)`): `NIntegrate[1/x^1.01, {x, 1, Infinity}]` is `100.` (`99.91` with
  `NIntegrate::accgl` before).
- **The same offset substitution at `WorkingPrecision`** when the singular
  endpoint is exact: its double (an integer or a dyadic rational) or an exact
  rational limit (`1/7`): `NIntegrate[1/Sqrt[1 - x^2], {x, -1, 1},
  WorkingPrecision -> 40]` is correct to 40 places (32 before, labelled 40),
  `1/Sqrt[x - 1/7]` on `[1/7, 10/37]` too (29 before).  The far end of the
  offset range is carried exactly (the spec node it stands for, or the dyadic
  split point), not as `c ± len` with `len` a double: the
  `Hypergeometric2F1` continuation integral on `[10/37, 1]` had a relative
  error `1.7×10^-17` under a 40-digit label.  A machine `0.` sample (a complex
  power at its endpoint) no longer lowers the precision a run reports.
- **The pieces of a real range split at its kinks and singular points**
  (`1/Sqrt[Abs[x - 0.3]]`, `{x, 0, 0.3, 1}`) sample through the compiled
  integrand, as the unsplit range does: 1.2 ms became 0.16 ms (0.09 ms with the
  split point given).
- **Divergent integrals are reported, never given their finite part**: the
  Gauss-Kronrod extrapolation is rejected when the totals grow one way (at
  least doubling over the last four bisections) and the extrapolated value
  disagrees with them in sign or by more than a factor 100 (QUADPACK's
  divergence test); a pole at a nonzero endpoint is integrated in the offset,
  so its growth shows.  `NIntegrate[1/x^2, {x, 0, 1}]` is a large value with a
  warning (it was `-1.`, silently; `1/x^1.5` was `-2.`, `1/x^3` was `0.`).
- **Even and odd integrands** (`f(-x)` evaluating exactly to `f(x)` or
  `-f(x)`, after a two-point numeric screen) on a symmetric range: twice the
  half, or `0.` once the half converges.  On the whole line the half line then
  takes the half-line rules: `Cos[2 x]/(1 + x^2)` on `(-Infinity, Infinity)` is
  15 places in 0.5 ms (10 places in 64 ms before).
- **Oscillatory half lines at `WorkingPrecision`**: Ooura-Mori and the lobe
  rule are asked for the working precision less 2 places under an Automatic
  `PrecisionGoal` (the extra places cost a level or a few lobes), and
  Ooura-Mori's growth extrapolation is capped at 1.5 per level:
  `Sin[x]/x`, `Sin[x^2]` and `Cos[x]/(1 + x^2)` on `[0, Infinity)` at
  `WorkingPrecision -> 30` are correct to 30 places (20, 20, 18 before).
  The MPFR half-line cascade's internal samples are silent (`General::unfl`).
- The machine finite rule stays the 7-15 Gauss-Kronrod pair: the 10-21 pair
  saves ~20% of the samples on smooth integrands, but its single first panel
  accepted a wrong value for `Cos[10^4 x^2]` on `[0, 1]`.

### Regions: `NIntegrate[f, {x, y, …} ∈ reg]`

`NIntegrate[f, {x, y, ...} ∈ reg]` (also `Element[{x, y}, reg]`, and `x ∈ reg` for a
one-dimensional region) integrates over a region; `NIntegrate[1, {x, y} ∈ reg]` is
the region's measure (area, volume, arc length or surface area), and agrees with
`RegionMeasure[reg]`. The region is lowered once, at setup, into a few ordinary
iterated integrals over boxes (`src/numerical_calculus/nint_region.c`):

  ∫_reg f dμ = Σ_i c_i ∫_box_i f(φ_i(t)) J_i(t) dt,

with φ_i a map onto (part of) the region, J_i its measure density (|det Dφ|, or the
Gram factor `Sqrt[Det[Transpose[Dφ].Dφ]]` for a curve or surface) and c_i an exact
multiplier (−1 for a polygon hole). Each piece is an ordinary `NIntegrate` call with
the user's options, so `WorkingPrecision`, `PrecisionGoal`, `Method` and the goal
warnings apply unchanged, and nothing symbolic happens at sample time. The integration
variables (and the parameters of a `ParametricRegion` / `ImplicitRegion`) are
localised while the region is evaluated and lowered, so a global `x = 5` does not
leak into it.

| region | lowering |
|---|---|
| `Rectangle[]`, `Rectangle[{a, b}]`, `Rectangle[p, q]`; `Cuboid[]`, `Cuboid[p]`, `Cuboid[p, q]` (any dimension); `Interval[{a, b}, ...]` (1-D, infinite ends allowed) | the box itself; a zero-width box is `NIntegrate::regdeg` |
| `Disk[c, r]`, `Disk[c, {a, b}]` (ellipse), sectors `Disk[c, r, {θ1, θ2}]`; `Annulus[c, {r1, r2}(, {θ1, θ2})]` | polar coordinates `x = c + a ρ Cos θ`, measure `a b ρ`: the boundary is a coordinate line, so a smooth integrand stays smooth and a centre singularity (`1/Sqrt[x^2 + y^2]`) is removed. Sector angles follow `RegionMeasure` (reversed angles name the same sector, a span past 2π covers it once; the parametric angle for an ellipse) |
| `Ball[c, r]` in any dimension (1-D: an interval, 2-D: polar), `Ellipsoid[c, {r1, ...}]` | hyperspherical coordinates (in 3-D `z = ρ cos φ`), measure `ρ^(n-1) Π sin^(n-1-k) φ_k` times the semi-axes |
| `Triangle[]`, `Triangle[{p1, p2, p3}]`, `Simplex[{p0, ..., pk}]`, `Simplex[n]`, `Tetrahedron[{p1, ..., p4}]` | the affine map of the unit simplex, collapsed onto the unit cube by the Stroud conical product (`u_1 = t_1`, `u_j = t_j Π_{i<j} (1 - t_i)`, Jacobian `Π (1 - t_i)^(k-i)`): a polynomial stays a polynomial. A simplex of lower dimension than the space (a triangle in 3-D, a segment) is a surface/curve with the Gram factor |
| `Polygon[pts]` (convex or simple non-convex, either orientation), `Polygon[{pts1, pts2, ...}]`, `Polygon[outer -> {holes}]`, a planar polygon in 3-D | ear-clipping triangulation, one simplex piece per triangle; holes subtract (c = −1). A self-intersecting polygon is `NIntegrate::reg` |
| `Parallelogram[p, {v1, v2}]`, `Parallelepiped[p, {v1, ..., vk}]` | the affine image of the unit cube |
| `Hexahedron[{p1, ..., p8}]`, `Prism[{p1, ..., p6}]`, `Pyramid[{p1, ..., p5}]` | the trilinear (isoparametric) map of the unit cube, with the prism's and pyramid's vertices collapsed: exact for planar faces; measure `|det J|` |
| `ParametricRegion[{f1, ..., fn}, {{u, a, b}, ...}]` (bounds may depend on earlier parameters) | its own parametrisation with `|Det[D f]|` (full dimension) or `Sqrt[Det[Transpose[D f].D f]]` (a curve or surface), differentiated once |
| `ImplicitRegion[cond, {x, ...}]` (variables may carry ranges `{x, a, b}`), `RegionUnion`, `RegionIntersection`, `RegionDifference` | `Reduce[cond, vars, Reals]` (internal probe, 20 s budget, cached) gives a cylindrical decomposition; each cell is a dependent-bound iterated integral (`1 <= x^2 + y^2 <= 4` becomes three cells). A union of members whose bounding boxes are pairwise disjoint is the sum of the members' own pieces. When `Reduce` gives no cells (a transcendental condition), `f Boole[cond]` is integrated over a known bounding box (the ranges of `ImplicitRegion`'s variables, or the members' boxes); with no box known: `NIntegrate::regbd`. An equation (`x^2 + y^2 == 1`) is a curve: `NIntegrate::reg` |
| `Circle[c, r(, {θ1, θ2})]`, `Circle[c, {a, b}]`; `Line[{p1, ...}]`, `Line[{{...}, {...}}]`; `Sphere[c, r]` (any dimension ≥ 2) | arc length (`r dθ`, or `Sqrt[a^2 Sin^2 + b^2 Cos^2]` on an ellipse), per segment, surface measure `r^(n-1) Π sin^(n-1-k) φ_k` |
| `RegionBoundary[reg]` of a full `Disk`/ellipse, a circular sector (arc and two radii), `Annulus`, `Ball`, `Rectangle`, `Cuboid` (six faces), `Triangle`, `Polygon` (with holes), `Parallelogram`, a 3-D `Simplex`/`Tetrahedron` (four faces) | the boundary as the curves or surfaces above |

The region spec may sit among ordinary iterators (`NIntegrate[f, {x, y} ∈ Disk[], {z, 0, x^2}]`;
an iterator after the region may depend on its variables). One region spec per call.

Messages (the call stays unevaluated):

| message | when |
|---|---|
| `NIntegrate::reg` | an unknown or malformed region (`MeshRegion`, `Tetrahedron[]`, a non-numeric or negative radius), a self-intersecting polygon, an implicit equation, repeated variables, two region specs; a finite-element solution (`NDSolveValue` over a region) integrated over a region whose bounding box is not inside its mesh's (it would extrapolate the interpolant: `sq[x, y]` from `Rectangle[]` over `Disk[]` ran for minutes; inside the mesh, `Disk[{1/2, 1/2}, 1/4]`, it is integrated in 0.7 s) |
| `NIntegrate::regdim` | the region's space has a different dimension from the number of variables (`{x, y, z} ∈ Disk[]`) |
| `NIntegrate::regdeg` | a degenerate region (`Rectangle[{0, 0}, {0, 1}]`, collinear triangle vertices, a flat hexahedron) |
| `NIntegrate::regbd` | an implicit region that `Reduce` cannot decompose, with no bounding box |
| `NIntegrate::regi` | a piece integral stayed unevaluated without its own message (`NIntegrate[1, {x, y} ∈ ImplicitRegion[x > y, {x, y}]]` diverges) |

`NIntegrate[Exp[-x^2 - y^2], {x, y} ∈ Disk[]]` is `π(1 - 1/e)` to 16 digits in 0.3 ms;
`NIntegrate[1, {x, y} ∈ ImplicitRegion[1 <= x^2 + y^2 <= 4, {x, y}]]` is `3π` in 19 ms
(the `Reduce` call); `NIntegrate[Exp[-x^2 - y^2 - z^2], {x, y, z} ∈ Ball[], WorkingPrecision -> 30]`
has 30 correct digits.

**Wave 6.** A `WorkingPrecision` below machine precision (`WorkingPrecision -> 10`)
computes at machine precision and returns the result at the requested precision:
`Precision[NIntegrate[Exp[x], {x, 0, 1}, WorkingPrecision -> 10]]` is `10.`.

**Audit wave 4.** A Boole/UnitStep integrand in one dimension is integrated as the piecewise function it is, with its jump locations as Exclusions (`NIntegrate[Boole[x < 1/3], {x, 0, 1}]` is 1/3 to machine precision); in several dimensions it takes the nested rule with its jumps as breakpoints (see the table below).


**Bessel and multi-frequency integrands on a half line (machine precision)**:
an integrand on `[a, Infinity)` with a `BesselJ` / `BesselY` factor of a
linear argument -- typically a product such as `BesselJ[mu, a x] BesselJ[nu, b x]`,
which carries several frequencies at once -- is integrated by rotating each
Hankel group off the real axis at ~24-digit MPFR precision (the
WorkingPrecision contour rotation), before exp-sinh; a product of circular
functions of several frequencies takes the same route after exp-sinh fails.
`BesselI` of a real-linear argument is accepted in the rotated amplitude
(`BesselI[nu, x/5] BesselK[nu, x/5] BesselJ[...]`). The zero-to-zero + Wynn
fallback summed these mixtures to wrong limits:
`NIntegrate[BesselJ[7/4, 7/4 x] BesselJ[3/4, 7/4 x], {x, 0, Infinity}]` was
`0.6305` (true `2/7`).

Numerical integration.  `NIntegrate[f, {x, xmin, xmax}]` approximates
∫ f dx; `NIntegrate[f, {x,…}, {y,…}, …]` is multidimensional — adaptive
Genz-Malik cubature over a constant rectangular box, or iterated 1D quadrature
when an inner bound depends on an outer variable (or is infinite/complex).
Implemented in
`src/numerical_calculus/nint.{c,h}` with the rule kernels `gkadapt`
(Gauss-Kronrod), `denint` (tanh-sinh / sinh-sinh), `dequad` (exp-sinh, shared
with NSum), `oscint` (oscillatory: integrate-between-the-zeros + Wynn epsilon,
machine and MPFR), `oscde` (Ooura–Mori double-exponential rule for semi-infinite
Fourier integrals), `cubature` (adaptive Genz-Malik multidimensional cubature),
and `mcint` (Monte-Carlo).  Attributes:
`HoldAll, Protected`.  The integration variable is `Block`-localised and the
integrand evaluated/numericalised at each sample point.

**Mesh functions over their region.** When the evaluated integrand involves
finite element solutions (`InterpolatingFunction`s over one mesh, from `NDSolve`
over a region or `NDEigensystem`) and the integration domain is that mesh's
region — `NIntegrate[f, {x, y} ∈ reg]`, or `{x, a, b}, {y, c, d}` when the region is
that rectangle — the integral is taken element by element with the degree-6
triangle rule on the (isoparametric) elements, the integrand evaluated at all
quadrature points in one batch: exact for the quadratic function itself. The
adaptive cubature otherwise spends its budget on the kinks between elements
(6.8 s and `::accgl` against 0.16 s on a 30 000-element mesh). Any other
region specification takes the region path below.
A one-dimensional `NIntegrate[f, {t, a, b}]` of such functions applied along a
path (`s[1, y]`, `s[r Cos[p], r Sin[p]]`) is cut at the path's element crossings
and integrated piece by piece with Gauss–Legendre (see
[Finite elements](#finite-elements-ndeigenvalues-ndeigensystem-ndsolve-over-a-region)).

The integrand is first evaluated symbolically, with the variables unbound, and
the evaluated form is integrated — except when that evaluation swells it (more
than 16 times the leaves of the integrand as written, and over 256) while the
integrand as written has a numeric value at interior points of the ranges: the
written form is then sampled.  Symbolic evaluation expands
`LaguerreL[1000, r E^(I phi)]` or `LegendreP[200, x]^2` into polynomials whose
terms cancel catastrophically at every sample point, where the unexpanded
function is evaluated pointwise by its stable recurrence:
`NIntegrate[LegendreP[200, x]^2, {x, -1, 1}]` is `2/401` and the
argument-principle count of the zeros of `L_1000` inside `|z| = 3940` is 999.
A held `D[...]` has no value at a number, so its evaluated form is used.

### Method selection (`Method -> Automatic`)

| Region / integrand | Engine |
|--------------------|--------|
| finite real, smooth | globally-adaptive Gauss-Kronrod (G7-K15, QUADPACK nodes and weights at full double precision — at 15 significant digits the Kronrod weights summed to `2 - 6e-15`, a `3e-15` relative error in every integral) with QAGS Wynn extrapolation; the final value is re-summed over the panels with Neumaier's compensated sum (the running total had taken one rounding per bisection) |
| finite real, integrable endpoint singularity (`x^alpha`, `Log`, a hidden square root such as `ArcSin[1 - Sin[x]]` at `0`) | the Gauss-Kronrod run's singularity handler: a panel at an end of the range that is still the worst after 4 halvings (`(b-a)/16`), whose last halving gained less than a factor 20, is integrated by tanh-sinh instead of being halved again — once per endpoint, kept only when it converges and agrees with the Kronrod value within the panel's error estimate. Bisecting such an end to the goal stopped ~3 digits beyond it (11 of 15 on `(1 - x^4)^(1/4)`, `Sqrt[x]`); the double-exponential panel brings the result to machine precision (≤ 1 ulp on those) at a few hundred samples. An under-resolved oscillation running into an end (`Exp[x + Sin[Exp[Exp[x + 1/3]]]]` on `[-1, 1]`) takes the same panel, deliberately: 13 digits become 15 for ~40% more samples. When Gauss-Kronrod does not converge, the cascade falls back to tanh-sinh over the whole range |
| arbitrary `WorkingPrecision` (> machine), finite real | at the target precision + guard bits (MPFR): a power-law endpoint is mapped away, a boundary layer is split into graded Clenshaw-Curtis pieces, an integrand analytic on the interval is taken by a bounded Clenshaw-Curtis probe (N <= 128, kept only when converged to every target digit), Levin collocation goes first only over at least 4 periods, a narrow peak, near-pole or endpoint scale feature takes the recentred double-exponential rule (below); an integrand smooth at both ends (values and difference quotients bounded over eight decades towards each end) then takes the globally adaptive Gauss-Kronrod strategy by bisection only, to the working precision's depth, within 40 000 samples and stopped when its error stops halving (v0.7479, issue #271: an interior jump or kink it was not told of, a black box or an inner `NIntegrate`, which tanh-sinh refines only algebraically), else tanh-sinh. An explicit `AccuracyGoal` reaches every MPFR rule: the relative tolerance is loosened to `10^-AccuracyGoal / L1`, with `L1` a machine-precision Gauss-Legendre estimate of the integral of `\|f\|` |
| machine precision, integrand leaves the double range in the bulk of the interval (e.g. `x^x^x` on `[1, 6]` reaches 2.7e36305; a Laurent polynomial on the unit circle whose powers give `Overflow[]`) | the machine pass is discarded and the integral re-run on the MPFR path at machine-equivalent precision (53 bits + guard); the result is a 53-bit Real, the representation machine arithmetic itself uses beyond 1.8e308.  A sample within 1e-10 of the span from an endpoint (an endpoint singularity) does not trigger this. |
| arbitrary `WorkingPrecision`, finite real, removable endpoint singularity (e.g. `(E^x - 1 - x)/x^2` at 0) | a sample within `2^-20` of the span of an endpoint is re-evaluated with the abscissa widened by the bits its cancellation eats (checked by agreement at doubled extra precision); an endpoint found free of cancellation is not checked again. The re-evaluation uses the integrand as given (not the copy whose exact constants were numericalized once at the working precision) with every inexact number widened exactly, since a number holds the arithmetic it enters to its own precision. When a part of the integrand still caps the precision (a machine number), the sample's noise is measured by re-evaluating at 12 fewer bits: a sample with next to no digit left is declined (the tail is truncated there), and the error a kept noisy sample leaves lowers the precision of the result, with `NIntegrate::precw`. The re-evaluations are internal probes: their messages are neither printed nor seen by `Check`, and a node whose raised-precision value is not a number (an endpoint known only to the working precision, a `FindRoot` root, leaves a deep node outside the integrand's domain) is declined at the first such value instead of doubling the precision up to 16384 extra bits -- the SIAM D7 area at 60 digits, `Surd` of `Sqrt[-Log[g[y]]]` between such roots, 0.61 s -> 0.19 s |
| finite real, any precision, a piecewise head with a polynomial argument (`Abs`, `Sign`, `Ramp`, `UnitStep`, `HeavisideTheta`, `UnitBox`, `HeavisidePi`, `UnitTriangle`, `HeavisideLambda`, `Clip`, `Max`/`Min`, `Boole` and `Piecewise` conditions) | the real roots inside the range of each kink / jump argument (`u`, `u -+ 1/2`, `u -+ 1`, the `Clip` bounds, pairwise `Max`/`Min` differences, the relations of a condition) are exact breakpoints, at machine precision too: the adaptive rule would only bisect towards them (`HeavisideTheta[x - 1/3] Cos[x]` on `[-2, 2]` was off by `8.5e-11`, now `0.` to rounding), and every piece is analytic. `NIntegrate[UnitTriangle[x] Cos[x], {x, -2, 2}]` is `2 - 2 Cos[1]` (it was `NIntegrate::inumr`: `UnitTriangle` had no numeric value) |
| infinite real range (half line or whole line), a piecewise head with a polynomial argument, or Exclusions points | the range is cut at the real roots of the kink / jump arguments (exact) and at the Exclusions points, and each piece is integrated as a `NIntegrate` of its own, so the finite pieces get the splitting above and the outer ones have no interior jump left (the half-line rules map the range onto a finite one and know no interior point: `Exp[-x] Boole[x < 2]` on `[0, ∞)` was `0.8646474` with `NIntegrate::slwcon`, now `1 - E^-2` to 16 digits). A piece on which the integrand vanishes does not report `NIntegrate::izero` for the whole |
| machine precision, finite real, a piecewise-linear interpolant (`InterpolatingFunction` of `InterpolationOrder` 0 or 1, e.g. a Daubechies `WaveletPhi[w, x]`, at a linear argument) | the interpolant's grid points inside the range become breakpoints; each piece is a polynomial of the interpolant's order, integrated exactly (`NIntegrate[WaveletPhi[DaubechiesWavelet[2], x], {x, 0, 3}]` is `1.`; over the whole support it was `0.999874`, the Gauss–Kronrod error estimate under-reporting the 769 kinks a thousandfold). Up to 16384 breakpoints; a higher-order interpolant is not split |
| arbitrary `WorkingPrecision`, finite real, interior non-analytic point (`Log[Abs[x^2 - 2]]`, `Abs[x - 1/3]`, `Sqrt[Abs[x^3 - 2]]`) | the real roots inside the range of every polynomial argument of `Log`, `Abs` and non-integer / negative powers become exact breakpoints (`Sqrt[2]`, `Root` objects) |
| machine precision, integrand far below 1 in size | the default `AccuracyGoal` floor (`10^-MachinePrecision`) is taken relative to the integrand's scale (max `|f|` over seven interior points × range length) when that scale is below 1, so a 1e-54 integrand is integrated to its `PrecisionGoal` instead of stopping at the first panel; an explicit `AccuracyGoal` is absolute |
| semi-infinite / doubly-infinite | exp-sinh / sinh-sinh; at `WorkingPrecision` a narrow or off-centre peak on `[a, oo)` takes the recentred double-exponential rule (below) |
| `WorkingPrecision`, `[a, oo)`, a finite sum of linear-phase groups (several frequencies, `BesselJ`/`BesselY` factors: `BesselJ[0, x] Cos[x/2]`) | contour rotation: beyond a base point `X0` each group `A(x) e^(λx)` with `Im λ ≠ 0` is integrated on the ray `X0 + i sign(Im λ) t` (exponential decay, exp-sinh); `[a, X0]` is an ordinary finite integral.  Applied only when every amplitude is provably analytic in the swept quarter plane (sums, products, `BesselK` of a linear argument, powers/logs of constants or polynomials, `X0` right of every polynomial root) |
| semi-infinite Fourier `∫_0^∞ amp·{Sin\|Cos}(ω x) dx`, `amp` itself non-oscillatory | Ooura–Mori double-exponential rule (nodes land on the oscillation's zeros), at machine precision and at any `WorkingPrecision` — hundreds of digits in a few thousand samples; a power-law phase `A(x) Sin[c x^n]` reaches it through the phase variable `t = c x^n` |
| oscillatory (many periods / slow tail), general | integrate between zeros + Wynn epsilon (finite: half-period panels; MPFR-accelerated at high `WorkingPrecision`) |
| doubly-infinite, non-decaying oscillation (e.g. `Exp[I x^2]`, `Cos[x^2]`) | split at 0, each half integrated between the zeros + Wynn epsilon (sinh-sinh fallback) |
| oscillatory endpoint singularity (e.g. `Cos[Log[x]/x]/x` at 0, `Sin[1/(x (1 - x))]` at both ends, `Sin[1/(2 - x)]/(2 - x)` at the upper end) | detected first and numerically (the real or imaginary part changes sign ≥ 10 times on a 32-point log-uniform grid of distances in both `10^-6..10^-4` and `10^-11..10^-9` of the span; an unbounded phase gives random signs there, so a shell that ends with 3–9 changes — ~3% of genuine oscillations, never a smooth integrand — is re-sampled on a 128-point grid and accepted at 31 changes, which keeps the miss rate below 1e-8 where the single grid silently fell back to Gauss–Kronrod for ~3% of the parameters of `x^a Sin[a/(2 - x)]` — an oscillation of fixed frequency is smooth on the deep shell, rounding noise of a removable singularity has no sign changes on the shallow one; a probe whose samples grow costlier toward the endpoint — the trend, not the level, so a flatly slow integrand with a 60-digit parameter is still probed — or leave the double range stops), then the exponential endpoint map `x = a + (b−a)e^{−t}` onto a half line (both ends singular: split at the midpoint, each half mapped at its own end), integrated between the (accelerating) zeros + Wynn epsilon (at machine precision asked for three digits beyond the goal, to at most 1e-13: 12 digits at the default goal; an extrapolation step at the tolerance must be reproduced by the next lobe's, since a coincidental agreement at seven lobes left `x^3.14 Sin[3.14/(2 - x)]` 7e-5 off; the first lobe, which starts at the range's other endpoint and may carry an integrable singularity there — `x^0.14` at 0 — gets the full adaptive Gauss–Kronrod rule with extrapolation). A real breakpoint list (`{x, 0, 1, 2}`) integrates each piece on the plain real axis, so the rule applies there too. Its verdict is final: the non-oscillatory rules under-sample the oscillation and can settle on a wrong value, so they are not tried after it. At `WorkingPrecision` the zeros are located at machine precision (on the compiled machine twin of the integrand: every MPFR constant replaced by its double) and refined to the working precision by the secant method in MPFR, keeping the best iterate at the samples' noise floor (an integrand with a 60-digit parameter carries fewer bits than the working precision) (a double zero leaves `~f' d^2` in every partial sum, which floored a 50-digit extrapolation at 33 digits), each lobe is integrated by Clenshaw–Curtis to nearly the working precision (tanh-sinh for a non-smooth lobe), and the extrapolation degree is capped at one per two target digits. An extrapolation that does not settle is returned with `NIntegrate::accgl`, never replaced (a `WorkingPrecision` run always issues its shortfall warning; it used to be withheld whenever a machine-precision geometry sample had left the double range) |
| oscillatory endpoint singularity whose phase outgrows the double range (`Cos[Exp[1/x]]` on `[0, 1]`: the phase is past `1e308` inside `x < 1/709`, `x Cos[Exp[1/x^2]]`, `Sin[Exp[1/(1 - x)]]/(1 - x)`) | when the oscillation probe gives up at an endpoint (its samples leave the double range — read off the compiled double program's overflow flag, so no sample is evaluated as a 10^1000-sized number) and the integrand is `amp(x) K(g(x))`, `K` one of `Cos`, `Sin`, `Exp[I .]`, with a closed-form `g'`, a non-oscillating amplitude, and a phase monotone and unbounded there: the phase itself becomes the coordinate, `∫ amp K(g) dx = ∫_{v0}^∞ amp(x(v)) K(±v)/|g'(x(v))| dv` — a Fourier integral with equally spaced zeros on a half line (for `Cos[Exp[1/x]]`, `Cos[u]/(u Log[u]^2)` on `[E^2, ∞)`), integrated between the zeros + Wynn epsilon; the inverse `x(v)` is computed numerically, by Newton's method on the distance to the endpoint safeguarded by a bracket, so no form of the phase is needed. The split point `x0` (half, an eighth or a sixty-fourth of the span from the endpoint) is where `g'` keeps one sign on 48 halvings toward the endpoint and the phase leaves the double range or passes `10^4` lobes; the rest `[x0, b]` takes the ordinary cascade. At `WorkingPrecision` the lobe geometry is the machine map's and each sample inverts the phase at the working precision by Newton's method from the machine inverse. `Cos[Exp[1/x]]`: 13 digits in ~7 ms (1 digit in 8 s before), 52 digits in ~2 s at `WorkingPrecision -> 60` (no answer before) |
| multidimensional, constant rectangular box (2 ≤ d ≤ 5) | adaptive Genz-Malik cubature (degree-7 / degree-5 error); at machine precision with the Automatic `PrecisionGoal` it is asked for two digits beyond the goal once its refinement goes deep (a region narrower than `2^-12` of the box on some axis): at a singularity its error estimate tracks the true error closely, while on a smooth integrand it is far above it and the result overshoots the goal anyway, at unchanged cost |
| machine precision, d ≤ 3, integrable point singularity at a box vertex whose formula cancels there (a lattice Green's function `(1 - c)/((1 - c)^2 + s^2)`, `c = (Cos[k1] + Cos[k2])/2`, where `1 - c` is exactly 0 in doubles within `1e-8` of the corner) | vertex guard: a sample within the vertex's zone (relative, every coordinate) is re-evaluated at 128-bit MPFR when that vertex cancels — probed once per vertex (when a sample first comes within `2^-8`) at depth `2^-26` on the diagonal by comparing the double and the MPFR sample, so a smooth corner costs two samples. The zone is sized to the goal: it is where the double sample's relative error exceeds a tolerance τ, found by probing depths `2^-4 .. 2^-17` along two directions, never smaller than `2^-17`. τ is `10^4` × the tolerance for the cubature (whose regions average a sample's error; at the default goal this is the old fixed `2^-17` zone) and 10 × the goal for the iterated rule (every inner integral is asked for the goal, so its samples need it pointwise): ~`10^-3` at `PrecisionGoal -> 12` |
| machine precision, cubature not converged | with d ≤ 3 the cubature stops early when it cannot finish: at each doubling of its samples once deep (past 20000), the error's reduction exponent over the last two doublings is extrapolated to the tolerance, and a forecast beyond the budget ends the run (at a vertex singularity the Genz-Malik error falls only ×8 per doubling in 2-D, ×4 in 3-D, so a 12-digit goal would have burnt its 10^6 samples and been thrown away). Then the box is split at the point the refinement piled up on (snapped to the coarsest dyadic point of each range near it — within `1e-4`, four widths of the smallest region, or `2^-(L+8)` for a point of level `L`, since a run stopped early piles up farther from the point; the `0` of `[-Pi, Pi]`), so a singular point on a face becomes a vertex of every piece; each piece takes the cubature with the vertex guard (and the forecast), then the iterated rule. A point already at a vertex goes straight to the iterated rule. The iterated rule (2-D and 3-D) is nested QUADPACK QAGS — QK21 panels, bisection of the worst interval, Wynn's epsilon algorithm on the totals each time the large intervals are bisected down to the small-interval width (a faithful `dqagse`/`dqelg` port, as scipy's `dblquad`/`tplquad` use) — every level in C on the compiled sampler and asked for a tenth of the goal. An inner integral QAGS misses is retried by the plain adaptive Gauss–Kronrod rule (QAGS reads bisections that change nothing as roundoff and stops, which is also what an interior peak narrower than its nodes looks like: the ridge `s = 0` leaving the singular point into the box); one that still misses counts against the result by its excess error times the outer volume it stands for, and a miss beyond the goal ends the iterated rule at once. When the retry does not converge after a run the forecast stopped, the unhurried path (the cubature to its budget, then the retry) runs too and the better result is kept. Its bisection stops at the extrapolated level instead of going onto the singular point, which keeps the guard's MPFR samples few. A retry is kept when it converged or has the smaller error. Lattice return probabilities (SIAM problem 6 and relatives) at `PrecisionGoal -> 12`: 13–15 digits, the 2-D corner integrals in ~30–80 ms (3.4 s and 12 digits at the edge before), the face-split one in ~0.2 s (1.6 s), Watson's 3-D integral in ~1.7 s, converged (10 digits and `NIntegrate::accgl` before); at the default goal the face-split one gives 13 digits in 50 ms (10 digits and `NIntegrate::accgl`, 0.26 s) |
| multidimensional, machine precision, variable-dependent bounds (and infinite constant boxes up to 3-D) | the nested rule in C (`nint_nest.c`): the integrand compiled once as a d-variable program, every bound once as a program in the outer variables, QUADPACK QAGS at every level (each asked for a tenth of the goal). A half line is mapped by `c + t/(1-t)` (the whole line split at 0); a finite panel of an outer level by `3u^2 - 2u^3`, which makes the square-root ends of a curved bound or a region smooth; an inner level's absolute floor is the goal times its largest Jacobian-weighted integral. The triangle `x y` takes 26 µs (scipy `dblquad` 196 µs), the tetrahedron 0.64 ms (scipy `tplquad` 4.1 ms; 867 ms before), `1/(1 + r^2)^2` on ℝ³ 0.8 s and 14 digits (a timeout before). A half-line integral that does not settle (`NIntegrate[1, {x, -Infinity, Infinity}, {y, -Infinity, x}]`) warns `NIntegrate::ncvb` (the integral may be divergent). It declines (to the iterated path below) when a bound depends on a later variable, at `WorkingPrecision`, with `Exclusions`, or past its sample budget (4×10^7, `MaxPoints`) |
| multidimensional, constant box, integrand a product of factors in disjoint variable sets (`Exp[-(x1^2 + ... + x10^2)]`, `1/((1 + x^2)(1 + y^2))`, `Exp[x + y]`; a power `c^(t1 + ... + tn)` is split) | the product of the lower-dimensional integrals, each a `NIntegrate` of its own with the call's options: `Exp[-Total[x^2]]` on ℝ^10 is `π^5` to 15 digits (unevaluated before), and `WorkingPrecision` boxes of this kind take the 1-D MPFR rules (`Exp[-x - y - z]` at 30 digits: 1.7 ms, 3.6 s before) |
| multidimensional, `Boole`/`UnitStep` region (any condition) | the nested rule with the jumps as breakpoints: each boundary `l == r` is placed on its innermost variable; a polynomial boundary (degree ≤ 8) has its coefficients compiled and its real roots found exactly at every outer node, any other is scanned for sign changes; a polynomial boundary is projected one level out (its discriminant, its values on the range ends, its leading coefficient, its resultants with the level's other boundaries), so every level integrates smooth pieces. `Boole[x^2 + y^2 <= 1]` on the square is `π` to 16 digits in 1 ms (2 digits, no message, before), the 4-D ball `π^2/2` to 16 digits. Up to 4 dimensions over a constant box (any dimension with dependent bounds); above, randomised QMC with its honest error and a warning when it misses the goal. At `WorkingPrecision` a constant-box region is computed at machine precision with `NIntegrate::precw` |
| multidimensional, machine precision, any other piecewise integrand: `If`, `Piecewise`, `Which` conditions, `HeavisideTheta`, `Sign`, `Abs`, `Ramp`, `Max`/`Min`, `Clip`, `UnitBox`, `UnitTriangle`, and the lattice heads `Floor`, `Ceiling`, `Round`, `IntegerPart`, `FractionalPart`, `Mod`, `Quotient` of the variables (issue #159) | the same nested rule with the jumps and kinks as breakpoints (the automatic `"SymbolicPiecewiseSubdivision"`; `False` turns it off). A lattice head contributes the level sets `u = off + k period` of every level its argument reaches on the region (read off an interval enclosure of `u`, the dependent ranges enclosed through their outer variables), each a polynomial boundary when `u` is; beyond 16 levels, or when `u` has no finite enclosure, the sign changes of `Sin[Pi (u - off)/period]` are scanned. `NIntegrate[If[z < x + y, 1, 0], {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]` is `0.8333333333333334` in 6 ms (it was `0.83668` with `NIntegrate::accgl` after 6 s: the Genz-Malik cubature cannot follow a jump across a plane no subregion boundary lies on). Up to 4 dimensions over a constant box, any dimension with dependent bounds; above 4 the smooth path keeps it. The 79-case battery `benchmarks/275-nintegrate-piecewise` records it |
| multidimensional, arbitrary `WorkingPrecision`, a piecewise integrand (the heads above, and `Boole`/`UnitStep` over dependent bounds) (issue #307) | never the cubature, whose error estimate does not see a jump across a manifold, whatever the goal (`If[x + y <= 2, 1, 0]` at `AccuracyGoal -> 3` came back 0.533692 for 0.5325, silently). The iterated MPFR rules instead, the outer axis split at the projection of the jump manifolds onto it, the cylindrical decomposition's projection applied one variable at a time: each boundary's values on the inner range's ends, its leading coefficient, its discriminant and its resultants with the level's other boundaries (polynomial boundaries up to degree 8; a transcendental one contributes its range-end values). The inner integrals split at their own jumps, and the recursion repeats the projection at every level. The pieces of a split range are run to the goal on the whole, an absolute floor of the relative goal times the largest piece so far, not to relative digits of themselves. A piece next to a jump known only to the working precision holds a rounding sliver of the other side. A jump 1e-15 from an end is kept at `WorkingPrecision` (the exact split's interior test and its root screen used fixed machine margins). `NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y <= 2, 1, 0], {x, 0, 2}, {y, 0, 1}, WorkingPrecision -> 20]` is `0.53250000000000000000` in 0.08 s (46 s before). Each inner integral of an iterated `WorkingPrecision` integral (piecewise or not) is run to an absolute error floor, its share of the outer goal: 0.1 × the outer relative tolerance × a machine L1 estimate of the outer integral, over the outer range's length (the outer rule's weights sum to that length, so the inner errors add at most a tenth of the outer goal; an enclosing level's floor is passed on the same way). An inner integral worth nothing next to the outer total no longer chases relative digits of itself (issue #315): `NIntegrate[If[x^2 + y^2 <= 1, 1, 0], {x, -1, 1}, {y, -1, 1}, WorkingPrecision -> 20]` is `3.1415926535897932385` in 2 s (over 15 min before), and over `{x, 0, 1}, {y, 0, 1}` `0.78539816339744830962` in 0.4 s (~300 s, with 13 correct digits) |
| multidimensional, constant box, 6 ≤ d ≤ 15 | the cubature with each region's error scaled by the decay of its embedded rules (`|R7 - R5| / |R5 - R3|`, at least `1e-2`; the plain estimate is that of the degree-5 rule), asked for a digit beyond the goal, 2×10^6 samples; randomised QMC (16 digitally shifted Sobol' replicas, error three standard errors) when the cubature does not finish, the smaller error winning. `(a + ... + g)^2` in 6-D is `9.5` (9.46 before). Above 15 dimensions, randomised QMC alone |
| multidimensional, variable-dependent / infinite bounds (what the nested rule declines) | iterated 1D quadrature; at `WorkingPrecision` the outer rule's machine-precision geometry samples (oscillation and feature probes, lobe zeros) evaluate the inner integral at machine precision, its precision options dropped (each used to be a whole inner integral at the working precision: 27% of a 2-D lattice Green's function at `WorkingPrecision -> 30`) |
| 2-D box, an axis whose phase turns through two periods or more | two-dimensional Levin (a smooth `Sin[x y]` on the unit box no longer takes it: 2.6 s → 0.2 ms) |
| complex `xmin`/`xmax` or extra nodes | straight-line / piecewise-linear contour; complex ∞ gives a ray |

#### Methods

| `Method` | what runs |
|---|---|
| `Automatic` | the cascade above |
| `"GlobalAdaptive"` | adaptive strategy (below) with `"GaussKronrodRule"` panels |
| `"LocalAdaptive"` | local adaptive strategy (below) with `"GaussKronrodRule"` panels |
| `"GaussKronrodRule"`, `"LobattoKronrodRule"`, `"ClenshawCurtisRule"` | that panel rule under `"GlobalAdaptive"`; sub-option `"Points"`.  At `WorkingPrecision` these, the two strategies and `"DoubleExponential"` get the piecewise split of the range and the iterated integral's projection split (symbolic preprocessing; the rule integrates each piece): before, each bisected towards every jump at 20 digits and an iterated piecewise integral never finished (issue #316) |
| `{"GlobalAdaptive" \| "LocalAdaptive", Method -> rule, opts}` | the strategy with `rule` = `"GaussKronrodRule"`, `"LobattoKronrodRule"`, `"ClenshawCurtisRule"`, `"NewtonCotesRule"` or `Automatic` (`{rule, "Points" -> n}` allowed); any other `Method` here is `NIntegrate::method` |
| `"DoubleExponential"` | tanh-sinh / exp-sinh / sinh-sinh |
| `"DoubleExponentialOscillatory"` | the Ooura–Mori rule for `amp(x) Sin\|Cos[w x + c]` on a half line or the whole line (split at 0): a phase offset is split into a sine and a cosine part, `w < 0` is reflected; `amp` must not oscillate |
| `"ExtrapolatingOscillatory"` | integration between the zeros of the oscillation with Wynn's epsilon on the partial sums, on a half line or the whole line (at machine precision asked for two digits beyond the goal: the epsilon table's estimate runs optimistic) |
| `"Trapezoidal"`, `"TrapezoidalRule"`, `"RiemannRule"`, `"NewtonCotesRule"` | the equally-spaced fixed rules (below) |
| `"LevinRule"`, `"OscillatorySingularity"`, `"PrincipalValue"` | below |
| `"MonteCarlo"`, `"QuasiMonteCarlo"`, `"AdaptiveMonteCarlo"`, `"AdaptiveQuasiMonteCarlo"`, `"MultiPeriodic"`, `"DuffyCoordinates"`, `"MultidimensionalRule"`, `"CartesianRule"` | multidimensional (below) |
| `{"SymbolicPreprocessing", opts}` | the `Automatic` cascade with its symbolic preprocessing steps switched: `"EvenOddSubdivision"` (folding a symmetric range onto its half for an even or odd integrand), `"SymbolicPiecewiseSubdivision"` (splitting at the kinks and jumps of piecewise and lattice heads and at interior singular points), `"OscillatorySelection"` (the oscillatory rules: phase substitution, Ooura–Mori, contour rotation and shift, Levin collocation, the lobe sums), each `True` (default) or `False`; `Method -> m` runs `m` instead of `Automatic` (the steps belong to `Automatic`, so a named `m` runs as given); `"SymbolicProcessing"` accepted |
| `{"UnitCubeRescaling", opts}` | every range mapped onto `[0, 1]` (`[a, b]`: `a + (b - a) t`; `[a, ∞)`: `a + t/(1 - t)`; `(-∞, b]`: `b - (1 - t)/t`; `(-∞, ∞)`: `(2t - 1)/(t (1 - t))`, with the Jacobian, the orientation kept), then `Method -> m` (default `Automatic`) on the cube; `"FunctionalRangeChange" -> True` (default) also rescales a bound that depends on an outer variable, `False` keeps it as written (in the rescaled outer variables); a region specification is integrated as given; nesting it in itself is `NIntegrate::method` |

A preprocessor's unknown sub-option is `NIntegrate::optx`, a value that is not
`True`/`False` `NIntegrate::badopt`, and the call stays unevaluated.

**Divergent oscillatory integrals.** Every oscillatory rule of an infinite
range -- the lobe sums under Wynn's epsilon, the Ooura–Mori rule, the contour
rotation, the phase substitution -- returns a regularised (Abel) value when the
integral diverges: `Sqrt[x] Sin[x]` on `[0, ∞)` came back `0.6267`
(`Γ(3/2) sin(3π/4)`) and `Sin[x]` `1.`, silently.  A one-dimensional
oscillatory integrand on an infinite range is therefore screened first: a pair
of adjacent half-period integrals is measured at `a + c 4^j` (`j = 1..8`, `c`
the half-period at `a`, each located with its local half-period so a chirp such
as `Sin[x^2]` is followed), and the log-log slope of their magnitude over the
last four is fitted.  An improper integral converges only if these tend to 0;
when the slope is above `-0.01` (`x^p Sin[x]` for `p ≥ 0`, `Log[x] Sin[x]`,
`E^(x/10) Cos[x]`, `x Cos[x^2]`, `x^2 Sin[x^2]`, `Sqrt[x] BesselJ[0, x]`) the
rules still run, at machine precision whatever the `WorkingPrecision`, with
their messages muted, and the estimate is returned with `NIntegrate::slwcon`
saying the integral appears to be divergent (a value that is not a finite
number leaves the call unevaluated with the same message).  Conditionally
convergent integrals keep their accuracy: `Sin[x]/x`, `Sin[x]/Sqrt[x]`,
`Sin[x^2]`, `Sqrt[x] Sin[x^2]`, `Sin[x]/Log[x + 2]`, `BesselJ[0, x] BesselJ[1, x]`,
`Sin[x] Log[x]/x` to 15 digits, and to 30 at `WorkingPrecision -> 30`.  The
screen costs about 0.1 ms.

**Gaussian Fourier integrals on the line.** `P(x) E^q(x) Cos|Sin[w x + φ]`
with `P` a real polynomial and `q` a real quadratic of negative leading
coefficient `a` is the real (imaginary) part of the integral of an entire
function that decays in the whole strip, so its line is moved to the saddle,
`Im x = -w/(2a)`, where the phase is constant: `Cos[x] E^(-x^2/100)` on ℝ,
`Sqrt[100 π] e^-25 = 2.5×10^-10` from an integrand of size 1, was a silent
`1.7×10^-10`; it is now correct to 15 digits (30 at `WorkingPrecision -> 30`).

**Oscillatory integrands on the line at `WorkingPrecision`** are integrated as
two half lines (the half-line oscillatory rules apply to each): `Cos[x]/(1 + x^2)`
and `Sin[x]/x` at `WorkingPrecision -> 30` took 12-17 s and missed the goal;
they take under 0.1 s to 30 digits.

Where `"DoubleExponentialOscillatory"` or `"ExtrapolatingOscillatory"` does not
apply (a finite range, no `Sin`/`Cos` kernel of a linear phase, an oscillating
amplitude) or does not converge, the integral is computed by the `Automatic`
rules, as `"LevinRule"` falls back.  A recognised but not implemented method
(`"MultipanelRule"`, ...) emits `NIntegrate::method` and returns unevaluated.
`"OscillatorySingularity"` forces the exponential endpoint-map +
integrate-between-the-zeros engine on the detected singular endpoint(s) (both
are tried when neither is detected singular).

The multidimensional methods: `"MonteCarlo"` (pseudo-random), `"QuasiMonteCarlo"`
(randomised Sobol' points: 16 random digital shifts, the error three standard errors of
their mean), `"AdaptiveMonteCarlo"` / `"AdaptiveQuasiMonteCarlo"` (global adaptive
bisection of the box: each region sampled by 512 pseudo-random points or 8 shifted
Sobol' replicas, the region of largest error split along the axis whose halves have the
smallest summed spread), all with a 2-digit default goal and `NIntegrate::maxp` (with the
error estimate) when they miss it; `"MultiPeriodic"` (randomly shifted rank-1 Korobov
lattices for an integrand periodic on the box, the usual goal); `"DuffyCoordinates"`
(the box split into d pyramids at the vertex where the integrand grows fastest, each
mapped onto the cube by Duffy's map, `1/Sqrt[x^2 + y^2]` on the unit square to 12
digits); `"MultidimensionalRule"` (the Genz–Malik cubature alone); `"CartesianRule"` (the
nested Gauss–Kronrod rule). Infinite ranges are mapped onto finite ones for all of them.
The Monte-Carlo and lattice rules sample in machine precision: under
`WorkingPrecision` they warn `NIntegrate::precw` and return the machine result.

#### Rules and strategies (`"GlobalAdaptive"`, `"LocalAdaptive"`, the `...Rule` methods)

A strategy integrates panels with an interpolatory rule and its embedded rule;
a panel's error is the difference of the two (scaled as in QUADPACK at machine
precision).  The rules are built for any order from the Legendre polynomials and
cached (`src/numerical_calculus/nrule.c`):

| rule | `"Points" -> n` | nodes | exact to degree | embedded rule |
|---|---|---|---|---|
| `"GaussKronrodRule"` | 1–50 | `2n + 1` (n Gauss + n+1 Kronrod) | `3n + 1` (`3n + 2`, n odd) | n-point Gauss, `2n - 1` |
| `"LobattoKronrodRule"` | 2–50 | `2n - 1` (n Lobatto incl. both ends + n-1 Kronrod) | `3n - 3` (`3n - 2`, n odd) | n-point Lobatto, `2n - 3` |
| `"ClenshawCurtisRule"` | 3–257 (even n raised to n + 1) | n Chebyshev extreme points | n | every other node |
| `"NewtonCotesRule"` (as a strategy's rule) | 3–21 (odd) | n equally spaced incl. both ends | n | every other node |

`"Points" -> Automatic` is 5 at machine precision (Newton–Cotes 5); at
`WorkingPrecision -> d` the Gauss-type rules take about `d/3 + 2` points and
Clenshaw–Curtis `d + 1` (a fixed-order rule needs ever more panels per digit).
Sub-options (an unknown one is `NIntegrate::optx`, a bad value
`NIntegrate::badopt`; both leave the call unevaluated):

| sub-option | default | meaning |
|---|---|---|
| `Method` | `"GaussKronrodRule"` | the panel rule (strategies only) |
| `"SingularityHandler"` | `Automatic` | applied to a panel that touches an end of the range once it has been split `"SingularityDepth"` times: `"IMT"` maps it by `x = p + L e^(1 - 1/t)` from the singular end (every derivative vanishes at `t = 0`), `"SidiSin"` by Sidi's `x = p + L psi(t)`, `psi' = (8/3) sin^4(pi t)` (both ends; formed from the nearer end, with the series of `psi` near 0, so the distance to the end keeps its digits), each then integrated by the strategy's own rule two digits beyond the goal; `"DoubleExponential"` is tanh-sinh with the abscissae formed from the nearer end; `Automatic` is `"IMT"`, then `"DoubleExponential"`; `None` is bisection only. A handler that does not converge leaves the panel to bisection |
| `"SingularityDepth"` | 4 | bisections before the handler; `Infinity`: never |
| `"MaxErrorIncreases"` | 400 | `"GlobalAdaptive"`: the number of refinements after which the summed error estimate may have grown before the run stops with `NIntegrate::eincr` (and its estimate); `Infinity`: no limit |
| `"Partitioning"` | 2 | a refined panel is split into this many equal parts (2–64) |
| `"SymbolicProcessing"` | — | accepted and ignored |

`MaxRecursion` bounds the bisections of one panel (`0`: the single panel, so
`NIntegrate[x^17, {x, 0, 1}, Method -> {"GaussKronrodRule", "Points" -> 5},
MaxRecursion -> 0]` is exact); under `Automatic` the global strategy may refine
until it has spent about 16000 samples (at least 800 refinements), the local one
until depth 30.  `MinRecursion -> m` starts from `2^m` equal panels; `MaxPoints`
caps the samples.  `"LocalAdaptive"` accepts a panel once its error is below its
width's share of the tolerance, which is taken from the rule's estimate over the
whole range.  An infinite range is mapped onto a finite one (`x = a + t/(1 - t)`,
or `x = t/(1 - t^2)` on the whole line) and its end left to the handler.

At machine precision, a singular end other than 0 cannot be approached closer
than an ulp of the end, and the sliver below it can hold a visible share of the
integral (`(1 - x)^(-2/3)` on `[0, 1]`: `1.2e-5`).  When a handled panel's
sliver, `|f|` at the nearest double times its width, is not negligible against
the panel, the machine pass is re-run at machine-equivalent MPFR precision (as
for a sample beyond the double range), where the distance to the end keeps its
digits: `NIntegrate[x^(-1/3) (1 - x)^(-2/3), {x, 0, 1}, Method -> "GlobalAdaptive"]`
is `Gamma[1/3] Gamma[2/3]` to 13 digits.

#### WorkingPrecision on complex contours, rays and principal values

A complex segment `z0 -> z1` is integrated in MPFR as the affine image of
`[0, 1]` (Clenshaw–Curtis while it converges geometrically, else tanh-sinh), a
complex ray `z0 + dir s` as the image of the half line (exp-sinh), with the map's
nodes and direction taken from the iterator at the working precision (`Exp[I Pi/3]`
is not its double); the real segments of a mixed contour keep the MPFR real-axis
engine.  The far tail of a ray (`|s| > 2^10`), where a decaying integrand
underflows even MPFR's exponent range, is sampled without its messages.  The
principal value folds `f(c + t) + f(c - t)` about each pole in MPFR with both
abscissae formed exactly and the pole carried to the precision each node needs:
an exact pole (an iterator node or an `Exclusions` point, `1/3`) is
re-numericalised at that precision, since at the working precision alone it
stands `2^-bits` off the pole the interpreter evaluates (the principal value of
`1/(x - 1/3)` on `[0, 1]` came out `-2.3` for `Log[2]`).  The pieces clear of the
pole are integrated first and set the symmetric piece's absolute tolerance (the
symmetric piece of an odd integrand is 0, which a relative test never
certifies).  At machine precision the principal value now reports a piece that
did not converge (`NIntegrate::accgl`).
#### Levin collocation (`"LevinRule"`)

For a highly oscillatory integrand of the form `f(x)·{Cos[g]|Sin[g]|Exp[I g]}`
(amplitude `f` slowly varying, kernel oscillating rapidly), `"LevinRule"` uses
Levin's collocation method: it solves the ODE `p'(x) + i g'(x) p(x) = f(x)` in a
Chebyshev basis at Chebyshev–Gauss–Lobatto nodes — a small dense complex linear
system — so the integral becomes the boundary term `p(b)e^{i g(b)} − p(a)e^{i g(a)}`
(`Cos`/`Sin` kernels take the real/imaginary part).  Accuracy **improves** with
the oscillation rate, the opposite of ordinary quadrature: e.g.
`NIntegrate[Cos[100000 x], {x,0,1}]` is resolved exactly where Gauss–Kronrod
cannot.  The phase derivative `g'` is obtained symbolically (`D`); the order is
doubled until two estimates agree.  It runs at machine and arbitrary
`WorkingPrecision` (an in-house complex-MPFR collocation solve).  When the
integrand is not of Levin form, the phase is singular at an endpoint (e.g.
`Sin[1/x]` at 0), or the oscillation is too weak (an ill-conditioned collocation
matrix), it falls back to the ordinary oscillatory cascade.  Automatic selects
it for a detected oscillatory kernel that the smooth rules fail to resolve.

**Multivariate Levin.**  Over a constant rectangular box, an oscillatory axis is
reduced by collocation so the inner integral becomes a single linear solve
rather than a nested adaptive quadrature, and the remaining axis is integrated
by the ordinary 1-D cascade — each of its samples costing one inner solve.  This
makes a separable oscillatory product such as
`NIntegrate[Sin[1/x] Cos[1000 y], {x,0,1}, {y,0,1}, Method -> "LevinRule"]`
tractable.  When the reduction axis's phase derivative is independent of the
outer variable the collocation matrix is factored once and re-used across outer
samples.  (Two-dimensional; higher dimensions fall through to cubature /
iterated quadrature.)

#### Semi-infinite Fourier integrals (Ooura–Mori DE)

A semi-infinite oscillatory integral `∫_0^∞ amp(x)·{Sin[ω x]|Cos[ω x]} dx` with a
slowly-decaying amplitude (e.g. `x Sin[x]/(x²+4)`, `Sin[x]/x`) defeats exp-sinh —
its tail never decays monotonically — and integrate-between-the-zeros needs one
quadrature panel *per half-period*, which is ruinous at high `WorkingPrecision`
(each panel demands full precision, so hundreds of digits cost hundreds of
thousands of samples).  Automatic instead recognises the aligned Fourier form and
applies the **Ooura–Mori double-exponential rule** (`oscde`): the substitution
`x = (M/ω) φ(t)`, `φ(t) = t/(1 − exp(−2t − α(1−e^{−t}) − β(e^t−1)))`, `M = π/h`,
sends the abscissae `ω x(kh) → kπ` onto the oscillation's zeros double
exponentially, so the offset trapezoidal rule reaches hundreds of digits in a few
thousand samples (reference: Ooura & Mori, *J. Comput. Appl. Math.* 112, 1999).
The abscissa scale `M = π/h` is formed in MPFR — a double-rounded `M` would floor
`sin(x_k)` at ~1e-16 in the tail and cap accuracy at machine precision.  The rule
fires only for a zero-offset linear phase from the lower limit 0 (sine nodes on
`kπ/ω`, cosine on `(k+½)π/ω`); a misaligned phase, a complex-exponential kernel,
or a non-zero lower limit falls back to the integrate-between-the-zeros engine.

#### Equally-spaced composite rules

`"RiemannRule"`, `"TrapezoidalRule"` and `"NewtonCotesRule"` are the fixed
uniform-sampling Newton–Cotes family (these sample the interval *endpoints*,
unlike Gauss–Kronrod, so a non-numeric endpoint aborts the rule).  Each refines
by panel doubling until `PrecisionGoal` / `AccuracyGoal` is met (bounded by
`MaxRecursion` / `MaxPoints`), at machine **and** arbitrary `WorkingPrecision`.
They take Method sub-options in the `Method -> {"rule", "opt" -> val, …}` form:

| Rule | Sub-option | Values (default) |
|------|-----------|------------------|
| `"RiemannRule"` | `"Type"` | `"Left"` (default), `"Right"`, `"Midpoint"` |
| `"TrapezoidalRule"` | `"RombergQuadrature"` | `True` (default; Richardson/Romberg extrapolation) or `False` (plain piecewise-linear) |
| `"NewtonCotesRule"` | `"Points"` | `2` trapezoid, `3` Simpson (default), `4` Simpson-3/8, `5` Boole |

The Riemann rectangle rules are first order (midpoint second order) and are not
extrapolated; Trapezoidal and Newton–Cotes drive a Romberg table by default.

Refinement starts from 4 panels (blocks, for Newton–Cotes) and the first
convergence test compares 4 with 8: from 1 and 2 panels two coarse levels can
agree by aliasing alone (`Sin[x]^2` on `[0, 2 Pi]` samples only its zeros).
`MaxRecursion -> r` allows `2^(r+3)` panels; Automatic allows `2^20` (`2^24` for
the Riemann rules).  The trapezoidal levels are nested, so each doubling
evaluates only the new midpoints.

`"Trapezoidal"` is the plain nested trapezoidal rule, doubled until two
successive levels agree to `PrecisionGoal` — the method for a periodic integrand
over a whole period, where it converges exponentially and is exact once the node
count exceeds the degree of a trigonometric polynomial.  It does not build a
Romberg table (which would only mix the aliased coarse levels into the answer);
`Method -> {"Trapezoidal", "RombergQuadrature" -> True}` restores it.  E.g. the
coefficient of `x^3000` in a degree-6000 polynomial as a 400-digit contour
integral, `Im[NIntegrate[p/x^3001 I x /. x -> E^(I phi), {phi, 0, 2 Pi},
Method -> "Trapezoidal", WorkingPrecision -> 400, PrecisionGoal -> 16,
MaxRecursion -> 10]]/(2 Pi)`, converges at 8192 panels to the exact integer coefficient (checked to 80 digits).

### Arbitrary-precision drivers

The MPFR tanh-sinh, exp-sinh, sinh-sinh and equally-spaced drivers judge their
tails and level-to-level convergence on log2 magnitudes (or directly in MPFR),
never through doubles, so an integrand anywhere in MPFR's exponent range is
handled (through doubles a term beyond 1.8e308 was `Inf`, and `Inf <= reltol Inf`
passed the convergence test at the first comparison).  The double-exponential
tail cuts wait until a side has been significant — its largest term, seeded with
the shared `t = 0` term, has reached a tenth of the level maximum — so a side
that starts at a deep zero and climbs (`(1 + Cos[x])^2000` on `[0, 2 Pi]`, zero of
order 4000 at the centre) is not cut before its own bulk.  Endpoints are taken
at the working precision from the iterator as written (`2 Pi`, not its double),
and a `{x, x0, x1, …}` list of real nodes runs each segment on the MPFR path.
This holds for a nested exact endpoint too (`Log[2 + Sqrt[3]]`, `Sqrt[2 +
Sqrt[2]]`, `Pi/Sqrt[3]`, `E^(1/3)`), for intermediate breakpoints, reflected
ranges and the finite end of an infinite range: the node is recognised by
either its correctly rounded double or its machine value, which for a nested
constant can differ by an ulp (the machine `Log[2 + Sqrt[3]]` rounds `2 +
Sqrt[3]` first) -- missing it used to integrate over the machine endpoint and
label the 16-digit result with the working precision.  An exact endpoint that
has no value at the working precision (an `N` rule giving only a machine
number) rounds the result to the endpoint's precision, with
`NIntegrate::precw`; an inexact endpoint (`1.1`) is taken as its binary value,
as `N` takes it, without a message.

**The precision of the integrand (issue #316).**  A `WorkingPrecision` above
the precision of the integrand's own numbers -- a machine number written in it
(`Exp[0.3 x]`), or bound to a parameter of it (`y = 2.^-34` in
`If[x + y > 2, 0, 1]`), or an arbitrary-precision number of fewer digits
(`N[1/3, 25]` at `WorkingPrecision -> 40`) -- runs the integral at that
precision, with `NIntegrate::precw` ("The precision of the argument function
(...) is less than WorkingPrecision (n); the integral is computed at machine
precision."), and the result carries it: a machine number for a machine
parameter, an MPFR number of 25 digits for a 25-digit one.  The integral is
known no better than its least precise input, so the arbitrary-precision rules
would spend their effort on digits that do not exist.  It was also wrong: the
exact split put the jump of `If[x + y > 2, 0, 1]` where Solve puts it, while
the sampled integrand flips where the machine sum `x + y` rounds past 2; the
piece past the split held a sliver of the other side's value as wide as the
machine rounding unit, the rules refined it for 3.8 s, and the result was
`2.9*10^-14` from `2 - 2^-34`, against the 16 digits its message claimed.  Now
it is the machine integral, exact to the last place, in 0.3 ms.  The limits of
integration are not counted (an inexact limit is its binary value, as above).
The reference pads the machine numbers (`SetPrecision`) and labels the result
with the `WorkingPrecision` after the same message; here the label is the
precision the inputs support.  The options of an `NIntegrate` written in the
integrand are settings, not inputs, and do not count.

**Nested integrals at `WorkingPrecision` (issue #316).**  A machine-precision
sample of a `WorkingPrecision` integrand -- the outer rule's golden-section
and endpoint probes, its oscillation, singularity and smoothness detectors,
the numeric check, the L1 magnitude probes -- is a probe, never a value the
result is made of.  An `NIntegrate` evaluated for one (the inner integral of an
iterated integral, an `NIntegrate` written in the integrand, one behind a
`_?NumericQ` function) runs at machine precision with the machine defaults and
no diagnostic refinement (the all-zero re-partition behind `izero`).  The
issue's y-outer order, `NIntegrate[(9/10) x^2 y (3 - x - y) If[x + y > 2, 0, 1],
{y, 0, 1}, {x, 0, 2}, WorkingPrecision -> 20, AccuracyGoal -> 3]`, ran 63
probes each a full 20-digit inner integral (one of them, at `y = 2.^-34`, 10 s
alone): 11 s, now 0.07 s, as fast as the (x, y) order.  An `NIntegrate` whose
integrand is an `NIntegrate` with the same options,
`NIntegrate[NIntegrate[g, {y, c, d}, opts], {x, a, b}, opts]` (or `c` times
one, `c` free of the inner variables), is the iterated integral
`NIntegrate[g, {x, a, b}, {y, c, d}, opts]` and is run as one, so its outer
axes are split at the projections of `g`'s jumps (three explicit levels of
`If[x + y + z > 1, 0, 1]` never finished; 1.9 s).  It is not folded when the
options differ, when an inner variable is also an outer one or appears in an
outer limit.  The endpoint cancellation guard is off for an inner integral (it
is computed at its own `WorkingPrecision` whatever the abscissa's precision, so
the guard's widened re-evaluations never agreed).  The pieces of a split range
are run to the floor of the whole, whose scale is now the sum of the machine
L1 estimates of every piece (not the widest piece, which may be worth nothing),
and the final tanh-sinh rule takes that floor as an absolute tolerance: a piece
worth nothing that holds a rounding sliver of the jump at its end
(`x = 1/2 + 2^-40` in `x y If[x + y > 3/2, 0, 1]`) ran every level, 8 s at
`WorkingPrecision -> 26` and not at 24 or 30.  The Automatic cascade's
bisection stage also needs a second difference that does not grow into an end
(an outer integrand `~ x^(3/2)` where an inner breakpoint leaves the range,
`Abs[x - y^2]` with x outer, bisected 1500 inner integrals; tanh-sinh takes
160).  A jump closer to a nonzero end than that end's double rounding unit is
not split (the piece endpoints are doubles), which limits
`NIntegrate[Abs[x - y^2], {x, 0, 1}, {y, 0, 1}, WorkingPrecision -> 50]` to
about 45 digits.

The tanh-sinh levels are nested (each halving evaluates only the new odd
nodes) and a level is accepted on the quadratic-convergence estimate
`d_L^2/d_(L-1)` once the level differences shrink.  Two levels without a bit of
progress end the run (a noise floor): an integrand whose values carry fewer
digits than `WorkingPrecision` (machine numbers inside a `WorkingPrecision -> 25`
run) returns at the accuracy its values support, with `NIntegrate::precw`.

#### Endpoint boundary layers

An integrand that climbs by many orders of magnitude into one endpoint
(`x^x^x` on `[1, 6]` gains 36000 decades, almost all within `1e-5` of `x = 6`) is
graded at WorkingPrecision: from the midpoint the distance to the endpoint is
divided by 16 while `log2|f|` keeps rising by more than 4 per step, and each such
point is a breakpoint.  The pieces are integrated from the endpoint inwards by
nested Clenshaw–Curtis (33–257 Chebyshev points, tables shared by the pieces;
tanh-sinh for a piece still too steep), each later piece only to an absolute
tolerance set by the running total.  100 digits of `x^x^x` on `[1, 6]` take about
1150 samples.  A rise that stays constant step after step is a power law
`|x - c|^p`, `p <= -1`, cut off at a small distance (the near-pole
`1/(eps^2 + x^2)`), not a layer: only a rise that keeps shrinking (by 4x a step
on average) is graded, and the near-pole goes to the recentred rule below.

#### Narrow peaks and near-poles at WorkingPrecision

Exp-sinh and tanh-sinh are trapezoidal sums in `t` after `y = W sinh t`, where
`y` is a log variable of the range (`log(x - a)` on `[a, oo)`, `W = Pi/2`;
`log((x - a)/(b - x))` on `[a, b]`, `W = Pi`).  They resolve `y` on a scale of
about `sqrt(y^2 + W^2) h`, so a feature of width `w` at `y0` needs
`h ~ w/|y0|`: 10^4 samples for the peak of `E^(-x^2 - 10^6/x^2)` (width 1% of its
abscissa), and no convergence at all for a Lorentzian `1/((x - 100)^2 + 10^-6)`
on `[0, oo)` (0.59 relative error after 20 s).  The recentred rule centres the
same map on the feature, `y = y0 + w sinh v`, and sums in `v`; the feature then
has width ~1 and the sum converges double-exponentially with `h ~ 1/8`.

`(y0, w)` come from the log mass `log|f(x(y)) x'(y)|` on a coarse grid in `y`
(23 points on the half line; 33 on a finite range, reaching distances
`e^-(bits log 2)` from the endpoints), whose three highest interior local
maxima are refined by golden-section search until the bracket lies within half
a bit of the top; the one of largest mass wins and `w` comes from the
curvature there.  It is used only when it carries the mass the grid sees (an
oscillatory integrand, with a lobe everywhere, is declined) and when centring
gains at least 4x in step over the standard rule.  When one recentring has not
settled by `h = 1/32` the feature shares the range with another (two
Lorentzians): the range is split at it (a broad scale feature at an endpoint
is cut off `e^4` further in instead) and each piece is done the same way, up to
8 pieces; a piece without a feature takes the standard rule.  At 40 digits:
`E^(-x^2 - 10^6/x^2)` on `[0, oo)` 310 samples (was ~10^4), `x^1000 E^-x`
337, `1/(10^-20 + x^2)` on `[0, 1]` ~250 (was 1916), a Lorentzian of width
`10^-8` inside `[0, 1]` a few hundred (did not converge).

#### Strong algebraic endpoint singularities

`f ~ C |x - a|^p` with `-1 < p < -1/2` keeps a share `~d^(1+p)` of its integral
within `d` of the endpoint — for `x^(-999/1000) E^-x` on `[0, 1]` half of it below
`x = 10^-301` — out of reach of any rule that samples `x`.  When `log|f|` has the
same slope in `log|x - a|` at three distances (read in MPFR), the map
`x = a + span u^(1/(1+p))` makes the integrand regular in `u`; next to a non-zero
endpoint the abscissa carries the extra bits that keep its distance to the
endpoint exact.  At machine precision an integral whose mass lies below the
double range (`1022 (1 + p) < 60`) is handed to that MPFR path at
machine-equivalent precision.

#### Power-law phases

`A(x) K(c x^n)` with `K` = `Sin` or `Cos` oscillates ever faster toward `x = 0`
(`n < 0`, e.g. `Sin[1/x]` on `[0, 1]`) or toward infinity (`n > 1`, e.g. `Sin[x^3]`
on `[0, Infinity]`).  It is integrated in the phase `t = c x^n`: a
frequency-1 half-line Fourier integral of `A((t/c)^(1/n)) (t/c)^(1/n)/(|n| t)`
from `t0` (`c b^n` for `n < 0`; for `n > 1` the first lobe up to
`(Pi/c)^(1/n)` stays in `x`, where the integrand is smooth, and `t0 = Pi`), with
`K(t0 + s)` expanded into its `Cos[s]` and `Sin[s]` parts so the half-line Fourier
rules (Ooura–Mori at WorkingPrecision) apply.
(the reference's same-named methods plug these as *local* rules into the adaptive
strategy, so its crude-`PrecisionGoal` values come from non-uniform subdivision;
the values here are the well-defined uniform-composite estimates.)

### Forms and features

- `NIntegrate[f, {x, x0, x1, …, xk}]` — splits at the interior nodes (handles
  singularities there) or, with complex nodes, integrates a piecewise-linear
  contour in the complex plane.
- `NIntegrate[f, {x, a, b}, Exclusions -> {p1, …}]` or `Exclusions -> (g==0)`
  — splits the domain at the given points / equation roots (best-effort via
  `Solve` for the equation form).
- `Method -> "PrincipalValue"` with `Exclusions`, or with the poles given as the
  interior points of a real range `{x, a, s1, ..., b}` — Cauchy principal value
  via the symmetric mirror rule about each simple pole:
  `NIntegrate[1/x, {x, -1, 0, 2}, Method -> "PrincipalValue"]` is `Log[2]`.
- A `List` (vector/matrix) integrand threads element-wise.

Option values are evaluated (`PrecisionGoal -> i` with `i = 1`), except `Method`,
`Exclusions` and `EvaluationMonitor`.  An integrand with no numeric value at two
interior points of a finite range stays unevaluated with `NIntegrate::inumr`.

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | a method name, or `{"name", "sub" -> v, ...}`; see Method selection |
| `WorkingPrecision` | `MachinePrecision` | digits of the arithmetic; above machine precision the MPFR rules run with 64 guard bits |
| `PrecisionGoal` | `Automatic` | relative-error digits: 8 at machine precision, `WorkingPrecision - 2` above it |
| `AccuracyGoal` | `MachinePrecision` | absolute-error digits (the floor is rescaled to the integrand's size unless given) |
| `MaxRecursion` | `Automatic` | the subdivision budget: `2^n` Gauss-Kronrod bisections, `n` double-exponential levels |
| `MinRecursion` | `0` | `m`: the Gauss-Kronrod rule starts from `2^m` equal panels, the double-exponential rules give no verdict before step `2^-m` |
| `MaxPoints` | `Automatic` | the integrand-evaluation budget (Gauss-Kronrod, the fixed rules, cubature, Monte Carlo) |
| `Exclusions` | `None` | points or equations to split at; `None` and `Automatic` both keep the automatic splitting at the integrand's singular and piecewise points |
| `Compiled` | `Automatic` | `False` samples through the interpreter everywhere (machine, MPFR, cubature, Monte Carlo); `True`/`Automatic` compile where the integrand compiles |
| `EvaluationMonitor` | `None` | an expression evaluated after every integrand sample, with the integration variables bound to the sample point |

**An explicit budget is the user's.** When `MaxPoints` or an explicit
`MaxRecursion` runs out, the one-dimensional cascade does not continue with the
fallback rules (each of which would spend past it): the run returns the estimate
it has, with `NIntegrate::maxp` or `NIntegrate::ncvb`.
`NIntegrate[x^(-0.9), {x, 0, 1}, MaxPoints -> 50]` was a silent `9.99999` from a
fallback rule that ignored the budget; it is now the Gauss-Kronrod estimate with
`maxp`.

**`EvaluationMonitor`.** Called once for every evaluation of the integrand at a
sample point, on every path (finite and infinite ranges, contours, principal
values, cubature, Monte Carlo, iterated integrals, `WorkingPrecision`), with the
variables bound to that point -- including the few probes NIntegrate itself makes
to choose a rule (the numeric check of the integrand, the oscillation probes), so
the monitor sees every point the integrand was evaluated at.  An iterated integral
reports its innermost samples, with every variable bound, never its outer axis
alone.  `Sow`, counters and `Print` work in it; a `Throw` or `Abort[]` from it
leaves the call -- on every rule, including the half-line and oscillatory ones that
sample under NIntegrate's own arithmetic mute (an infinite range lost the `Throw`,
returned `0.` and reported `NIntegrate::izero` until 2026-12-23) -- with no
`NIntegrate::inumr` / `izero` about the samples it stopped; its own messages reach
`Check`.  A monitored call samples in the
interpreter (it implies `Compiled -> False`) and skips the power-law phase
substitution, which would bind a different variable.  An `NIntegrate` in the
integrand without the option does not report to an enclosing monitor.

```mathematica
In[1]:= Module[{c = 0}, {NIntegrate[Exp[x], {x, 0, 1}, EvaluationMonitor :> c++], c}]
Out[1]= {1.71828, 23}

In[2]:= Length[Reap[NIntegrate[x y, {x, 0, 1}, {y, 0, 1}, EvaluationMonitor :> Sow[{x, y}]]][[2, 1]]]
Out[2]= 17
```

**Sampling noise.** The messages raised while the integrand is evaluated at a
sample point (`General::unfl` from `Exp[-x^2]` far out on a half line, say) are
hidden from `Quiet` and `Check` alike, as the compiled samplers never raise them:
`Compiled -> False` gives the compiled answer and no message.

**`WorkingPrecision` results carry their digits.** An `Automatic`
`PrecisionGoal` at `WorkingPrecision -> w` is `w - 2`, so a converged run has
(nearly) all the digits it is labelled with; at `w - 10` the half-line Fourier
rule stopped at ~20 of 30 labelled digits (`Sin[x]/x`, `Sin[x^2]`,
`Cos[x]/(1 + x^2)` on `[0, Infinity)`; now exact to the label at 20, 30 and 50
digits).  The named strategies and rules (`"GlobalAdaptive"`, `"GaussKronrodRule"`,
...) keep `WorkingPrecision - 10` under `Automatic`: pushed further their deep
panels lose digits.  A run on machine-number samples carries the samples'
precision, with `precw`.  A run that stops short of its goal keeps the
`WorkingPrecision` label and says so with its message, which states the error
estimate: the rules' estimates are no guide to the digits a result has (an exact
15-point Kronrod value of `x^20` carries a Gauss-difference estimate of 4 digits),
so rounding the result to them would destroy correct digits.
`PrecisionGoal` above the working precision (14 digits at machine precision)
gives `NIntegrate::precw` and the run aims for what the precision can deliver.

### Messages

| Tag | When | Result |
|---|---|---|
| `optx` | an option NIntegrate does not know (`Foo -> 1`), or a Method sub-option the method does not take | unevaluated |
| `method` | a `Method` value that names no method (`Method -> 123`, a sub-option list entry that is not a rule, a strategy's nested Method that is not a panel rule), or a recognised method with no implementation | unevaluated |
| `badopt` | an option or Method sub-option value of the wrong kind (`MaxPoints -> 0`, `Compiled -> 7`, `"Points" -> 1`) | unevaluated |
| `nlim` | a limit that is not a number or an infinity once evaluated: `x = a is not a valid limit of integration.` (a limit naming its own variable included; a limit naming another integration variable is a dependent bound) | unevaluated |
| `dupv` | a variable integrated over twice (`{x, 0, 1}, {x, 0, 1}`) | unevaluated |
| `itraw` / `itform` | a raw object in the variable's place (`{1, 0, 1}`) / an argument that is not an iterator | unevaluated |
| `inumr` | the integrand has no numeric value at interior points | unevaluated |
| `ncvb` | Gauss-Kronrod reached its subdivision budget (`MaxRecursion`, or the Automatic cap): `... after n recursive bisections in x near {x} = {p}`, with the estimate and its error | best estimate |
| `maxp` | the `MaxPoints` budget ran out (Gauss-Kronrod, fixed rules, cubature, Monte Carlo) | best estimate |
| `eincr` | the subdivision budget ran out with the global error rising at more than half of the bisections (a divergent `1/x` on `[0, 1]` rises at every one), or `"GlobalAdaptive"`'s error estimate grew more than its `"MaxErrorIncreases"` times | best estimate |
| `idiv` | an exact algebraic integrand (built from x, rationals, `Plus`, `Times`, `Power` with rational exponents) over a finite exact real range that the convergence certificate (`integrate_conv_certify`) proves divergent: a non-integrable interior pole or endpoint. The adaptive rule's extrapolation settled on a finite number with no message (`x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4)` on `[1, 2]`, a simple pole at `(4/3)^(1/4)`, gave 0.46116). `N` of an unevaluated `Integrate` proved divergent is not handed to `NIntegrate` at all (unreleased, review R3 D12) | best estimate |
| `slwcon` | a one-dimensional rule stopped short without reaching any budget (a singularity, an oscillation), or the 30 s evaluation budget of the machine half-line cascade ran out; or the half-period integrals of an oscillatory integrand on an infinite range do not decrease (the integral appears to be divergent; the estimate is not a value of the integral) | best estimate (unevaluated when it is not a finite number) |
| `izero` | every sample of the rules was exactly 0 (after the finite-range re-partition to 2^12 panels, or the infinite-range log probe, found nothing); not for an integrand free of the variable or under an explicit finite `AccuracyGoal` | `0.` |
| `accgl` | any other shortfall (a multidimensional rule, an MPFR result beyond the double range), stating the error and the tolerance | best estimate |
| `precw` | `PrecisionGoal` beyond the working precision; numbers in the integrand, or integrand values, carrying fewer digits than `WorkingPrecision` (once per call); an endpoint or cancellation the working precision could not resolve | the result, at the precision it has |
| `mc` | Monte Carlo without a constant finite box | unevaluated |

Every message goes through the message funnel: `Quiet[...]` silences it and
`Check[...]` takes its failure branch; the messages of an inner integral of an
iterated integral are not the user's and are muted.  `Method -> "PrincipalValue"`
reports the status of its Gauss-Kronrod pieces (it used to discard it, and a
non-numeric piece added 0); unknown method names, as before, give `method`.

### Limitations

Monte-Carlo paths are machine precision (high `WorkingPrecision` applies to
real ranges, complex contours, rays and principal values).  An
endpoint the driver introduces itself (an `Exclusions` split point) is taken to
machine precision.  An integrand that symbolic evaluation expands into an
ill-conditioned form (e.g. `LaguerreL[1000, 3940 E^(I phi)]`, which evaluates to
its explicit degree-1000 polynomial in `E^(I phi)`, losing ~250 digits to
cancellation at each sample) is sampled in that form; no precision-loss
detection raises the sample precision.  The oscillatory zero finder
tracks a drifting local period (the lobe step adapts to the last zero-to-zero
gap), so an *endpoint* chirp is handled via the `"OscillatorySingularity"`
transform; an *interior* chirp such as `Sin[x^2]` over a wide finite range is not
specially transformed.

### Examples

```mathematica
In[1]:= NIntegrate[Cos[x], {x, 0, Pi/2}]
Out[1]= 1.0

In[2]:= NIntegrate[Exp[-x^2], {x, 0, Infinity}]
Out[2]= 0.886227

In[3]:= NIntegrate[1/Sqrt[x], {x, 0, 1}]
Out[3]= 2.0

In[4]:= NIntegrate[Sin[x]/x, {x, 0, Infinity}]
Out[4]= 1.5708

In[5]:= NIntegrate[Exp[-x^2 - y^2], {x, -Infinity, Infinity}, {y, -Infinity, Infinity}]
Out[5]= 3.14159
```

`In[2]` is the Gaussian integral `√π/2`; `In[3]` has an inverse-square-root
endpoint singularity; `In[4]` is the Dirichlet integral `π/2`; `In[5]` is the
two-dimensional Gaussian, `π`.

## GaussianQuadratureWeights

`GaussianQuadratureWeights[n, a, b]` gives the `n`-point Gauss–Legendre rule
on `[a, b]` as a list of `{xi, wi}` pairs with the nodes increasing, at machine
precision; `GaussianQuadratureWeights[n, a, b, prec]` gives it with every node
and weight correct to `prec` digits. `Sum[wi f[xi]]` integrates every
polynomial of degree `<= 2n - 1` exactly. `Mathilda`` context (the name comes
from a legacy quadrature package). Attributes: `{Protected}`.

**Method.** Newton's method on the Legendre three-term recurrence, from
Tricomi's asymptotic initial guesses, for the zeros in `(0, 1)`; the rule is
mirrored, so it is exactly symmetric. Weights `2/((1 - x^2) P_n'(x)^2)`. Each
rule costs `O(n^2)`: `n = 1000` at machine precision takes about 5 ms.

- *Machine precision*: the weight is taken from the last Newton step by a
  first-order expansion, so it belongs to the unrounded zero rather than to
  its 53-bit rounding (which near the ends would cost ~1e-11 relative at
  `n = 1000`); weights agree with a 30-digit rule to ~5e-13 relative, nodes
  to 1 ulp.
- *`prec` digits*: the double nodes seed MPFR Newton at `prec` digits plus
  `32 + 3 log2 n` guard bits (recurrence rounding grows like `n`; a node error
  is amplified by up to `~n^2` in the outer weights), then the rule is mapped
  to `[a, b]` and rounded once.

`GaussianQuadratureError[n, f, a, b]` gives the error term of the rule,
`Integrate[f, {x, a, b}] - Sum[wi f[xi]] = (b - a)^(2n+1) (n!)^4/((2n + 1) ((2n)!)^3) f^(2n)(xi)`,
as `c Derivative[2n][f]`, the derivative taken at an unspecified point of
`(a, b)`.

```
In[1]:= GaussianQuadratureWeights[3, -1, 1, 20]
Out[1]= {{-0.774596669241483377037, 0.555555555555555555555}, {0.0, 0.88888888888888888889}, {0.774596669241483377037, 0.555555555555555555555}}

In[2]:= GaussianQuadratureError[3, f, a, b]
Out[2]= 1/2016000 (-a + b)^7 Derivative[6][f]
```

Surfaces: not element-wise over numbers (it builds a rule from an integer
order), so it has no NDArray kernel or `Compile[]` lowering; a machine rule is
an `n x 2` real List, which packs.

## FunctionInterpolation

`FunctionInterpolation[expr, {x, xmin, xmax}]` samples `expr` at numeric `x`
and returns an [`InterpolatingFunction`](functional-programming.md) that
approximates it on `[xmin, xmax]`; `FunctionInterpolation[expr, {x, ...}, {y,
...}, ...]` interpolates on a tensor-product grid. Attributes: `{HoldAll,
Protected}` — `expr` is re-evaluated at every sample with the variables
Block-localised to numbers, so an inner `NIntegrate[..., {y, 0, 1}]`, a
`Module`, or a variable with a global value all work.

| Option | Default | Meaning |
|--------|---------|---------|
| `InterpolationOrder` | `3` | order of the piecewise interpolant (1–20) |
| `InterpolationPoints` | `11` | initial points per dimension (integer or one per dimension; at least order + 2) |
| `InterpolationPrecision` | `Automatic` | precision of the stored values and sample coordinates; `Automatic`/`MachinePrecision` = machine reals |
| `AccuracyGoal` | `Automatic` | `Automatic` = `Infinity` (no absolute criterion) |
| `PrecisionGoal` | `Automatic` | `Automatic` = half the `InterpolationPrecision` (8 at machine precision) |
| `MaxRecursion` | `6` | refinement passes |

`SetOptions[FunctionInterpolation, ...]` changes the defaults.

**Algorithm.** Each dimension starts from a uniform grid. A refinement pass
estimates the interpolation error in every grid interval *without new
samples*: along each grid line, the `(k+1)`-th divided difference over the
`k + 2` points centred on the interval times the nodal polynomial of the
`k + 1` points nearest its midpoint — the leading term of the order-`k`
interpolation error there. An interval whose estimate exceeds
`max(10^-AccuracyGoal, 10^-PrecisionGoal |f|)` on any grid line through it is
bisected, and passes repeat until every interval meets the goals or
`MaxRecursion` passes are made. Above machine precision the estimate is
computed in MPFR, so goals beyond 16 digits are measurable. The object is built
by `Interpolation[data, InterpolationOrder -> k]`, so evaluation, derivatives
and property queries (`f["Grid"]`, `f["InterpolationOrder"]`, ...) are those
of `InterpolatingFunction`.

A sample that is not a real number emits `FunctionInterpolation::nreal` and
leaves the call unevaluated; so do a non-real or empty range and malformed
option values.

```
In[1]:= f = FunctionInterpolation[NIntegrate[Exp[x y], {y, 0, 1}], {x, 0, 1}];
In[2]:= {f[0.3], (Exp[0.3] - 1)/0.3}
Out[2]= {1.16196, 1.16196}

In[3]:= g = FunctionInterpolation[Exp[x], {x, 0, 1}, InterpolationPrecision -> 30,
          PrecisionGoal -> 25, InterpolationOrder -> 8];
In[4]:= g[1/3] - Exp[1/3]     (* ~ 1e-29 *)
```

Surfaces: returns an `InterpolatingFunction` object from held symbolic input,
so there is no packed/NDArray or `Compile[]` form.

## NRoots

Numerical roots of a univariate polynomial equation.
`NRoots[lhs == rhs, var]` returns a disjunction of equations
`var==r1 || var==r2 || …` approximating **every** root of `lhs - rhs` in `var`.
A root of multiplicity `k` appears as `k` identical equations; a degree-1
polynomial yields a single bare equation (no `Or`). A numerically vacuous
equation collapses first: `NRoots[1==0, x]` → `False`, `NRoots[1==1, x]` → `True`;
an equation free of `var` that is not numeric (`NRoots[y^2 == 1, x]`) gives
`NRoots::nnum` and stays unevaluated.  Noise components are chopped relative
to the root scale (Cauchy's lower bound on the nonzero roots), not to 1, for
exact and inexact coefficients alike, so small distinct roots survive:
`NRoots[10^20 x^2 - 1 == 0, x]` is `x == -1.*^-10 || x == 1.*^-10`, and
`NSolve[1.*^200 x^2 - 1.*^-200 == 0, x]` is `{{x -> -1.*^-200}, {x -> 1.*^-200}}`.
A machine-precision root outside the normal double range is the 53-bit MPFR of
its value: `NSolve[10^400 x - 1 == 0, x]` is `{{x -> 1.*^-400}}`, not `0.`.

**Multiple roots.** Exact input carries exact multiplicities (the squarefree
decomposition below), so nothing is merged that is not identical:
`NRoots[(x-1)^2 - 10^-20 == 0, x]` keeps `0.9999999999` and `1.0000000001`.
For *inexact* input a group of `m` roots is reported as an `m`-fold root at the
group mean when it is isolated (every other root more than 3 times the group's
radius away) and the polynomial has an `m`-fold root there within its backward
error: `|p^(k)(c)/k!| <= K eps sum_j binom(j,k) |a_j| |c|^(j-k)` for `k < m`,
with `eps = 2^-b` for the narrowest input precision `b` and `K = 2(n+1)`.  The
mean of a cluster is well conditioned where its members are not:
`NRoots[Expand[(x - 1.1)^5] == 0, x]` is five copies of `1.1` (the members of
the exact dyadic polynomial scatter by `~eps^(1/5)`), likewise
`Expand[(x - 1.1)^20]`, `Expand[(x^2 + 1.)^3]` and complex clusters.  Inexact
input is solved to at least its own precision, so the mean of a 30-digit
cluster is good to the input's digits.  Noise in a component of an inexact
root is judged by that root's forward error (`K eps` times its condition);
for a certified exact root only a component below the target precision is
noise (`1.7*^-9 - 51.74 I` keeps its real part).

A **binomial** `a x^m + b` is solved in closed form, `|b/a|^(1/m)` times the
`m`-th roots of `-b/a`'s direction, from MPFR's correctly rounded root and
sine/cosine (roots on an axis exactly on it): `NSolve[x^1000 - 1 == 0, x]`
takes 9 ms, `x^2000 - 3` 27 ms.

Implemented in `src/numerical_roots/nroots.{c,h}` (orchestration +
CompanionMatrix), `nroots_aberth.{c,h}` (Aberth–Ehrlich + Bini initialization +
shared `ncpx` polynomial helpers), and `nroots_jt.{c,h}` (Jenkins–Traub).
Attribute: `Protected`. Real and complex coefficients are handled at machine and
arbitrary precision; all numeric work is MPFR complex (the `ncpx` toolkit). The
coefficients are extracted symbolically (`Expand` + `get_all_coeffs_expanded`),
numericalized to a complex MPFR coefficient array, a trailing `x^m` factor is
deflated to `m` exact zero roots, and the reduced polynomial is dispatched to the
selected engine. **Exact integer-coefficient polynomials are first squarefree-
decomposed** (Yun's algorithm on the integer polynomial): each squarefree factor
is solved separately — well-conditioned — and its roots emitted with the factor's
multiplicity. This keeps high powers such as `(x^2-2)^30` exact and fast, where
solving the expanded degree-60 polynomial directly would be catastrophically
ill-conditioned.
An exact **quadratic** (including one with machine coefficients, which are exact
dyadic rationals) skips the squarefree / Aberth machinery: its roots come in closed
form from the exact integer discriminant, the square root taken 64 bits above the
working precision and the roots formed without cancellation (`q = -(b + sgn(b)
Sqrt[D])/2`, `q/a`, `c/q`; a complex pair or the double root otherwise), so each
is certified to the target by construction.
Rational coefficients are cleared of denominators first, so they take the same
exact path (the squarefree decomposition is FLINT's when built with it).

**Exact polynomials are solved at a per-root adaptive precision**
(`nroots_adaptive.c`), because the monomial expansion of a high-degree
polynomial can cancel far beyond any fixed working precision: for
`LaguerreL[1000, x]` the terms `|c_k x^k|` reach `10^1118` where `|L_1000|` is
`~10^856`, and mid-spectrum the cancellation is ~470 digits. Each evaluation
carries a rounding-error bound (`sum |c_k| |x|^k`), and a root is accepted only
when the bound places the true root within the target precision; the
evaluation precision is raised per root, as far as that root's own cancellation
requires. Real roots are found first, largest to smallest, by Laguerre's method
with the found roots divided out implicitly — globally and monotonically
convergent while every remaining root is real (orthogonal polynomials, Wilkinson
polynomials), each next search starting from a safe Newton bound or the
extrapolated root sequence. The walk stops at the first sign of a non-real root
and Aberth completes the rest with the found roots held fixed: a double
phase, then a compensated phase, then per-root MPFR precision for whatever is
left.  The polynomial is first scaled, `x = 2^s y` with the power of two that
minimises the spread of the coefficient exponents (re-centred on the
Newton-polygon radii when those leave `2^+-800`), which is exact.  When the
scaled coefficients fit one double exponent range, the double phase evaluates
in plain doubles, forward for `|z| <= 1` and on the reversed polynomial in
`1/z` beyond, so no term exceeds 1 (otherwise in DPE, a double mantissa with a
separate exponent).  The compensated phase then certifies most roots without
MPFR: one or two Aberth steps from a double-double iterate, `p` by compensated
Horner (an error `~n^2 u^2 sum |c_k| |z|^k`, as if in twice the precision).  A
step certifies only through the Newton quotient `p/p'` (a small Aberth step can
also mean an iterate crowded by others).  Dense integer polynomials of degree
200 / 400 / 800 take 0.005 / 0.016 / 0.063 s (were 0.035 / 0.13 / 0.50).
Root radii beyond `2^+-800` of each other fall back to the fixed-precision
Aberth engine, whose starting radii and convergence tests are relative at
every scale (`10^-1000 x^3 + x - 1` has roots `1`, `+-10^500 I`). `NSolve[LaguerreL[1000, x] == 0, x,
WorkingPrecision -> 50]` takes a few seconds (it did not finish in 600 s), all
1000 roots real and correct to 50 digits; the machine-precision call returns
correct doubles rather than overflowing. Results are then noise-chopped, conjugate-symmetrized (for real
polynomials), clustered so multiple roots print identically, canonically ordered
(reals ascending, then complex by Re, then |Im|, negative Im first), and rounded
to the target precision.

**Lacunary polynomials** take a sparse path in the same engine. First every
polynomial `q(x^g)`, `g` the gcd of the exponents, is solved as `q` of degree
`n/g` and its roots' `g`-th roots taken (`x^5000 - 3 x^2500 + 1` is a
quadratic). Then a cost model picks the evaluation: with `t` nonzero terms,
sparse Horner `b <- b z^gap + c_j` costs `W = sum_j (log2 gap_j + 1) + 2t`
complex products against `n` dense Horner steps; sparse is chosen below
`W/n = 1/2` (measured end to end, the two break even at `W/n ~ 0.6-0.7`), so
dense input never takes it. Every value carries its own exponent (DPE,
double-double with exponent, MPFR), so `|z|^n` neither overflows nor
underflows, and the same pass gives `z p'(z)`. The error bound is derived for
binary powering: a term passes through every power below it, so
`|p~ - p| <= 1.01 K u sum_j |c_j| |z|^e_j` with
`K = 4 sum_j (m_j + 1) + (t - 1) + 2`, `m_j` the products of the `j`-th power
(16 and 3 in place of 4 and 1 for double-double, `u^2 = 2^-106`); every
certification test uses it where the dense bound was. In sparse mode each root
is found by plain Newton (double, then double-double, then MPFR as needed) from
its Newton-polygon edge binomial's root (modulus `|c_a/c_b|^(1/dk)`, angle
`(arg(-c_a/c_b) + 2 pi k)/dk`), and the run is certified afterwards: the disc
`D(z, n (|p| + E_p)/(|p'| - E_p'))` holds a root of `p`, so pairwise disjoint
discs hold pairwise different roots (an `O(n log n)` sweep). Roots whose discs
meet, or whose Newton run did not certify, restart from their edge point in
the Aberth phases with the certified roots fixed. `x^1000 + x + 1` takes
0.005 s (was 0.094 s), `x^2000 + 7 x^999 + 3` 0.013 s, `x^10000 + x^37 - 2`
0.06 s (0.25 s at `WorkingPrecision -> 30`), every root within 1 ulp.
`Internal`NRootsEngineStats[]` counts dense and sparse solves, Newton-certified
and Aberth roots and gcd reductions; `Internal`SetNRootsEvaluationPath` forces a
path (a test hook). The conjugate pairing and the inexact-input condition
estimate also run in `O(n log n)` / `O(t)` per root (both were `O(n^2)`, most
of the time at degree `10^4`).

**Complex coefficients** run through the same adaptive engine. Gaussian
rational, machine and arbitrary-precision complex coefficients are taken at
their exact (dyadic) value and cleared of denominators to Gaussian integers
`re_k + i im_k`; the double, double-double and MPFR phases evaluate complex
coefficients by complex Horner (compensated: the imaginary coefficient sum is
one more error-free transformation, the bound one bit wider) or by the sparse
evaluator, with the same Newton-quotient certification, exponent scaling and
Newton-polygon starts on `|c_k|`. A polynomial that is real up to a unit
(`c_k conj(c_m)` real for all `k`: purely imaginary coefficients, `(1 + 2 I)`
times a real polynomial, zero imaginary parts) is solved as the real polynomial
`Re(c_k conj c_m)`, with exactly conjugate pairs. The engine's certificates
assume simple roots, so the polynomial is first shown squarefree modulo a prime
`P = 1 (mod 4)` (where `i` is a square root of `-1`; the reduction keeps the
degree, so a squarefree image means a nonzero discriminant over `Q(i)`); one
that fails at three primes is decomposed over `Q(i)` by FLINT's squarefree
factorisation in the number field, and its factors' roots are emitted with
their multiplicities (`Expand[(x - I)^3 (x + 2 - I)^2 (x - 5)]` gives `I` three
times exactly). The LAPACK companion matrix (`zgeev`) is kept only as the
fallback for an engine decline (root radii beyond `2^+-800` of each other) and,
without FLINT, for a non-squarefree exact complex polynomial. Random dense
Gaussian-integer polynomials of degree 200 / 400 / 800 take 0.010 / 0.042 /
0.12 s (degree 200 was 0.27 s), every root within 2 ulp of a 60-digit solve;
`x^10000 + (2 + I) x^37 - 2 I` takes 0.17 s.

`TimeConstrained` and `MemoryConstrained` reach every engine loop (the
adaptive double, double-double and MPFR phases, the real walk, the Aberth
phases, sparse Newton, the complex path, the fixed-precision Aberth and
Jenkins-Traub engines, and the O(n^2) post-processing estimates): the engines
count work and read the deadline every ~2^18 flops, run abort-protected (the
asynchronous backstop never unwinds through them), and on a stop return and
free everything; the call gives `$Aborted`. `TimeConstrained[NRoots[p == 0, x,
PrecisionGoal -> 60], 0.2]` for a dense degree-20000 `p` returns after 0.21 s.

### Methods (`Method -> …`)

| Method | Algorithm |
|--------|-----------|
| `Automatic` (= `"Aberth"`) | Aberth–Ehrlich simultaneous iteration; cubic convergence, all roots at once, Bini circle initialization from the Newton polygon of `(k, log\|a_k\|)`. |
| `"Aberth"` | as above. |
| `"CompanionMatrix"` | Eigenvalues of the Frobenius companion matrix. Real coefficients use the existing real MPFR QR (`eigen_all_eigenvalues_real_mpfr`) directly; complex coefficients use the `C^{n×n}→R^{2n×2n}` real embedding, with genuine roots selected by residual and multiplicities read from `p` by repeated synthetic division. |
| `"JenkinsTraub"` | The three-stage shifted-deflation algorithm (CPOLY, ACM TOMS 419), used for real and complex coefficients alike; one root per deflation, polished against the original polynomial. The real-arithmetic RPOLY (TOMS 493) is a speed/storage optimization that yields identical roots and is folded into the complex path. |

All three methods agree to tolerance on the same polynomials. Aberth is the
default: it is precision- and complex-agnostic and returns clustered multiple
roots directly.

Options: `Method`, `AccuracyGoal` (default `MachinePrecision`; the absolute
residual a returned root must meet, combined with `PrecisionGoal` as
10^-a + |x|10^-p — a root exceeding the goal triggers an `NRoots::accgl`
warning), `PrecisionGoal` (`Automatic` ⇒ machine precision; a digit
count selects arbitrary precision via MPFR), `MaxIterations` (caps the Aberth
sweep; `Automatic` ⇒ `100 + 20·degree`), `StepMonitor` (accepted for
compatibility). `Options[NRoots]` lists exactly these five, with `StepMonitor ->
None`; it listed a `WorkingPrecision` the parser never read (as the reference has
none), so `NRoots[p, x, WorkingPrecision -> MachinePrecision]` stayed
unevaluated. Diagnostics: `NRoots::neqn` (not an equation),
`NRoots::ivar` (variable not a symbol), `NRoots::npoly` (not polynomial in the
variable), `NRoots::nnum` (non-numeric coefficient), `NRoots::bdmtd` (unknown
method), `NRoots::conv` (a method did not converge).

### Limitations

The complex-coefficient `"CompanionMatrix"` path uses the real `2n` embedding,
which cannot distinguish a complex-coefficient polynomial having a conjugate pair
of roots with *unequal* multiplicities (a measure-zero case); the root values are
still correct. For such inputs use `"Aberth"` or `"JenkinsTraub"`. `StepMonitor`
is accepted but not invoked per step.

### Examples

```mathematica
In[1]:= NRoots[1 + 2 x + 3 x^2 + 4 x^3 == 0, x]
Out[1]= x == -0.60583 || x == -0.0720852 - 0.638327 I || x == -0.0720852 + 0.638327 I

In[2]:= NRoots[x^2 - 2 == 0, x]
Out[2]= x == -1.41421 || x == 1.41421

In[3]:= NRoots[x^2 + 1 == 0, x]
Out[3]= x == -I || x == I

In[4]:= NRoots[(x - 1)^3 == 0, x]
Out[4]= x == 1. || x == 1. || x == 1.

In[5]:= NRoots[x^2 - (3 + 4 I) == 0, x]
Out[5]= x == -2. - I || x == 2. + I

In[6]:= NRoots[x^2 - 2 == 0, x, PrecisionGoal -> 30]
Out[6]= x == -1.414213562373095048801688724209 || x == 1.414213562373095048801688724209
```

`In[1]` is the documentation example (one real root and a conjugate pair);
`In[4]` shows multiplicity as repeated equations; `In[5]` solves a
complex-coefficient equation (`x = ±(2 + I)`); `In[6]` returns 30-digit roots.

**Wave 5 (2026-11).** Argument count and option names are checked (`NRoots::argr`, `::optx`).

## NSolve

**Audit wave 4.** The integer parameters `C[k]` of a periodic family stay exact.


Numerical solutions of an equation or system of equations.
`NSolve[expr, vars]` returns approximate solutions as a list of
replacement-rule lists; `NSolve[expr, vars, Reals]` restricts to real
solutions (the default domain is the complexes). `vars` may be a single
symbol or a list, and `NSolve[{e1, e2, …}, vars]` is the conjunction
`e1 && e2 && …`. A working precision may be given via `WorkingPrecision` or as
a trailing positional argument (`NSolve[poly, x, Reals, 30]`); with no
variable list, `NSolve[expr]` collects the variable. Results: `{}` no
solutions, `{{x->s,…},…}` the solutions, `{{}}` the universal solution. For a
single variable, roots are repeated by multiplicity.  A disjunction
`e1 || e2 || …` is the union of the branches' solutions (duplicates removed):
`NSolve[x^2 == 1 || x == 3, x]` is `{{x -> -1.}, {x -> 1.}, {x -> 3.}}`.

Implemented in `src/numerical_roots/nsolve.{c}` (dispatcher),
`nsolve_system.{c,h}` (the polynomial-system engine) and
`nsolve_constraints.{c,h}` (constraints, below). Attribute: `Protected`.

### Real solutions of elementary-function systems (v0.7493, issue #277)

Over `Reals`, a system that the polynomial engines do not take is solved by
interval branch-and-prune (`src/numerical_roots/nsolve_bnp.{c,h}`), before
Solve. The residuals compile to a native tape that encloses each residual and
its gradient over a box of machine intervals. The arithmetic is outward-rounded
with forward-mode interval automatic differentiation, and covers `+ - * /`,
integer and real powers, `Exp`, `Log`, `Sqrt`, `Sin` … `Csc`, `ArcSin`,
`ArcCos`, `ArcTan`, `ArcCot`, `ArcSec`, `ArcCsc`, `Sinh` … `Csch`, `ArcSinh` …
`ArcCsch`, `Abs`, `CubeRoot`, `Surd`, and `ProductLog` (branches 0 and -1;
`LambertW` evaluates to it). Arguments are clipped to the real domain of `Log`,
`Sqrt`, `ArcSin`, …, and a box wholly outside a domain holds no solution; a
box whose evaluation was clipped is never certified by Krawczyk (the theorem
needs the function defined on the whole box), so a root next to a domain edge
is isolated from the edge first. There is no fixed search box (since the NSolve
review, items 4–5): the region is the whole machine line in every variable,
bisected in the compact coordinate `t = asinh(x)`, cut down by the constraints'
bounds. An enclosure that leaves the double range keeps an enclosure of
`log|value|` (log-magnitude arithmetic), so `E^x` against `x^3` is decided at
`x = 10^200` as well as at `x = 10`, and `NSolve[Log[x] == 40, x, Reals]` is
`{{x -> 2.35385*^17}}`. A box is:

- discarded when some residual's enclosure excludes 0, or a constraint is
  certainly violated on it. The test uses the natural extension and the
  mean-value form; sign certificates keep an underflowed but strictly
  positive bound (`E^x` on `x <= -746`) away from 0.
- proven to hold exactly one root when the Krawczyk image
  `K(X) = m - Y F(m) + (I - Y J(X)) (X - m)` lies in its interior, with
  `Y ≈ mid(J(X))^-1` inverted after row equilibration. The root is then
  polished by Newton and its certificate tightened to a box of the size of the
  last Newton step.
- discarded when `K(X)` misses `X`, and otherwise pruned to `K(X) ∩ X`, then
  bisected.

**Finite or infinite.** By Khovanskii's theorem a system of exponentials,
logarithms, powers, arctangents, … and circular functions of *bounded*
arguments has finitely many non-degenerate real roots on a bounded region; so
infinitely many isolated real roots need a circular function whose argument is
unbounded on the solution region — at infinity (`Tan[x] == x`) or at a pole of
the argument (`x Sin[1/x] == x^2` at 0). The search first surveys the region:
a box that is not excluded and has such an argument (its enclosure reaches
±Infinity, the compactification's boundary read as Infinity) is split until it
is excluded, free of the oscillation, or cannot be split. One that cannot be
split means the solution set is infinite (or beyond what doubles can isolate),
and NSolve does not return a partial list: Solve is tried (`Sin[x] == 0` gives
a family over an integer parameter, as the reference does), and otherwise
NSolve stays unevaluated with `NSolve::infsol`. With `MaxRoots -> k` the
oscillating region is skipped and at most `k` true roots come back. Otherwise
the search runs to completion — no box or root budget, only
`TimeConstrained` / `MemoryConstrained` polling — so
`NSolve[Sin[x] == x/10000, x, Reals]` returns all 6367 roots (0.07–0.13 s).

**Singular roots and tolerances.** Every tolerance is scale-free: "zero within
roundoff" is `|f(x)| <= 4 (E(x) + sum_j |df/dx_j| ulp(x_j))` with `E` the
first-order rounding-error bound of the evaluation at `x` (Higham §3.3,
propagated through products relatively, so `(E^x - 1)^2` near 0 is still
resolved) and the second term the rounding of `x` itself (no double lies on
`y == x - 2 Pi`, so `Sin[x] - Sin[y]` is at best ~`4e-16` there; without it
the tangential root `(Pi, -Pi)` of `Sin[x] == Sin[y], x^2 + y^2 == 2 Pi^2`
never counted as a zero and the search split the band about it to the last
ulp, issue #318); Newton's line search descends the Euclidean norm of `F`,
which the Newton direction always decreases; a circular function of an
argument beyond `2^54` (ulp 4 > Pi) aliases and its roots cannot be isolated
in doubles, so the survey reads it as unbounded oscillation unless Krawczyk
decides the box (`E^x Sin[y] == 0 && x == y^2` gives `NSolve::infsol`
instead of enumerating `10^154` roots; `x == 10^200 + Sin[x]/10^300` is still
solved); boxes are minimal at a few ulps; two
roots are one when one lies in the other's certified box; an extra equation of
an over-determined system must have an enclosure holding 0 on the certified
box. Undecided boxes — zero within roundoff over the whole box, or inside the
roundoff blob of a zero Newton converged to (the blob is measured along the
smallest singular direction of `J`) — are merged into clusters, and a cluster
counts only with a certificate:

- one variable: Rolle. When `f^(K)` has no zero on the cluster, the roots of
  `f^(j+1)` cut it into pieces on which `f^(j)` is monotone; each piece holds
  a root of `f^(j)` exactly when the signs at its ends differ (bisection to the
  last bit), and a root of `f^(j+1)` is a (multiple) root of `f^(j)` when
  `f^(j)`'s enclosure there holds 0. That is complete for the cluster:
  `Exp[x] == 1 + x + x^2/2 + x^3/6` gives `{{x -> 0.}}` (it gave 16 points),
  and `Sin[x] == 1` is located at the root of `Cos`, to the last bit.
- several variables: isosingular deflation (Hauenstein–Wampler) — the minors
  bordering a nonsingular block of the Jacobian are appended until it has full
  rank at the point, and the deflated system is searched on the cluster's box.
- a pole (`Tan[x] - x` at `Pi/2`) is told from a root by the reciprocal over a
  common denominator being bounded there.

A cluster that cannot be certified leaves NSolve unevaluated with
`NSolve::nsing` (a non-isolated set such as `Abs[x] == x`, or a singularity
beyond machine arithmetic) — never a silently kept or dropped point.

**Negative bases.** `b^g` with a variable exponent is real for `b < 0` only at
integer `g` (the principal value, as `FunctionDomain[x^x, x]` says). It is
solved in three branches: `b > 0`; `b < 0` with `(-b)^g` and the equation
`Sin[Pi g/2] == 0`; `b < 0` with `-(-b)^g` and `Cos[Pi g/2] == 0`. So
`NSolve[x^x == 1/4, x, Reals]` is `{{x -> -2.}}` and `NSolve[(-2)^x == -8, x, Reals]`
is `{{x -> 3.}}`. A constant base is evaluated with `pow`, exact at integers.

**Constraints.** With constraints over the reals (or with every variable in
an inequality), the search runs with them: affine bounds give the initial
box, every inequality prunes, and the answer is filtered with the constraint
tolerance rule below. `NSolve[Tan[x] == x && 0 < x < 20, x, Reals]` is the
five positive roots (the triple root at 0 is exactly 0, so `0 < x` drops it),
`NSolve[Sin[1/x] == 0 && 1/100 < x < 1, x, Reals]` the 31 roots `1/(k Pi)`.
The FindRoot grid seeder is no longer used over the reals (it remains, as a
sample, for transcendental equations over the complexes).

`WorkingPrecision` polishes each certified root with `FindRoot` on the square
system that certified it — its rows of an over-determined system, or the
derivative / deflated system of a singular root — so an over-determined system
at 30 digits returns 30-digit numbers without `FindRoot::systno`.

`NSolve[{x Exp[x^2] == 2 y, y Exp[y^2] == 2 x}, {x, y}, Reals]` is
`{{x -> -0.832555, y -> -0.832555}, {x -> 0., y -> 0.}, {x -> 0.832555, y -> 0.832555}}`
(±`Sqrt[Log[2]]`) in about 1 ms; before, it stayed unevaluated.
`Sin[x y] == 1/2` on `x^2 + 4 y^2 == 5` gives its eight real solutions, where
Solve gave families over an integer parameter. The extraneous-root filter of
the Solve path also compares the residual with the scale of its terms
(relative once that passes 1), so `NSolve[{E^x == 10^100 y, y == 1}, {x, y}, Reals]`
is `{{x -> 230.259, y -> 1.}}` and no longer `{}`.

### Transcendental systems with no domain (issue #318)

With no domain (or `Complexes`), a system the polynomial engines do not take
and that is transcendental (a variable inside `Exp`, `Log`, a trig or
hyperbolic function, or a variable exponent) no longer goes to Solve alone.
Solve inverts each function on its principal branch, so its answer was a
sample chosen by branch cuts: `NSolve[{x E^y == 1, x + y == 2}, {x, y}]` lost
the real root `{3.14619, -1.14619}` on ProductLog's branch -1, and
`NSolve[{Sin[x] == y, x^2 + y^2 == 1}, {x, y}]` stayed unevaluated.  Now:

1. Solve runs first, as a probe, its messages held back; if it took no
   principal branch its answer is complete (a finite set, or the `C[k]`
   families of `E^x == -1` and `Sin[x] == 0`) and is returned as before;
2. otherwise the certified branch-and-prune search above finds every real
   root (with a box budget of 2^18 on this path: a decline or an exhausted
   budget gives the old answer, Solve's with `Solve::ifun`, or the univariate
   grid seeder's);
3. the answer is then every real root, followed by non-real roots up to a
   total of 16 (`MaxRoots` when given), nearest the origin first: Newton from
   Solve's principal-branch roots and from a fixed sequence of complex
   starting points, each root **certified** by the Krawczyk test on the
   realified system (`x = a + I b`, real and imaginary parts by
   `ComplexExpand`) on a box of relative width `1e-6`, or, where the
   realification holds `Arg` (`Log`, `Sqrt` of a complex argument), by its
   residual relative to the scale of its terms. A system with real
   coefficients gives conjugate pairs;
4. an infinite or unresolved real set with no complete Solve answer leaves
   NSolve unevaluated with `NSolve::infsol` / `NSolve::nsing`.

`Solve::ifun` is not reported on this path: the real roots are complete and
proven, and the complex part is a selection of what is in general an infinite
set, as for the univariate grid seeder. A system outside the interval tape
(special functions, parameters) keeps the old behaviour. Implemented in
`src/numerical_roots/nsolve_trans.{c,h}`; design and later stages in
`docs/design/nsolve_transcendental_systems.md`.

```
NSolve[{x E^y == 1, x + y == 2}, {x, y}]
  {{x -> 0.158594, y -> 1.84141}, {x -> 3.14619, y -> -1.14619},
   {x -> 4.13108 - 7.34144 I, y -> -2.13108 + 7.34144 I}, ...}     (16 solutions)
NSolve[x E^x == -1/4, x]
  {{x -> -2.15329}, {x -> -0.357403}, {x -> -3.48973 - 7.41405 I}, ...}
```

### Constraints: inequations, inequalities, domains, logic (issue #226)

A system may carry, besides its equations, constraints that cut the solution
set down: `a != b` (and `Unequal[a, b, c, …]`, pairwise distinct), `<`, `<=`,
`>`, `>=` including chains (`0 < x <= 1`, `Inequality[…]`),
`Element[x, Reals | Integers | Complexes]` / `Element[{x, y}, …]`,
`NotElement[…]`, given in a list, with `&&`, or mixed. Logical structure below
the conjunction — `x^2 == 1 && (x > 0 || x < -5)`, `Implies`, `Xor`,
`Equivalent`, a `Not` of a compound — is put in disjunctive normal form with
`LogicalExpand` and each disjunct solved; the answer is their union.

| Input | Output |
|-------|--------|
| `NSolve[{x^2 + y^2 == 5, x == y, x > 0}, {x, y}]` | `{{x -> 1.58114, y -> 1.58114}}` |
| `NSolve[{x^2 + y^2 == 5, x == y, x > 10}, {x, y}]` | `{}` |
| `NSolve[{x^2 + y^2 == 5, x == y, x != y}, {x, y}]` | `{}` |
| `NSolve[{x^2 + y^2 + z^2 == 14, x + y + z == 6, x y z == 6, x < y < z}, {x, y, z}]` | `{{x -> 1., y -> 2., z -> 3.}}` |
| `NSolve[{x^4 + 1 == 0, Im[x] > 0}, x]` | the two roots in the upper half plane |
| `NSolve[x^2 == 1 && (x > 0 \|\| x < -5), x]` | `{{x -> 1.}}` |
| `NSolve[Sin[x] == 0 && 0 < x < 10, x]` | `{{x -> 3.14159}, {x -> 6.28319}, {x -> 9.42478}}` |

**Method.** The constraints are split off and compiled once into a numeric
predicate: each side is numericalised and lowered to a postfix program over
complex doubles (`Plus`, `Times`, `Power`, `Sqrt`, `Exp`, `Log`, the circular
and hyperbolic functions, `Abs`, `Re`, `Im`), so deciding a solution costs a
few dozen flops with no evaluator call; a side with another head is
substituted and numericalised for that side only. The equations alone go to
the numeric engines (`NRoots`, the eigenvalue / elimination system engines)
and their finite solution set is filtered; `MaxRoots` counts the solutions
that pass. When the engines decline (non-polynomial, positive-dimensional),
`Solve` is given the whole system, constraints included, and its numericalised
answer is filtered again; a univariate transcendental equation is grid-seeded
with the predicate deciding which roots count. At `WorkingPrecision` above
machine precision every comparison is formed by the evaluator at that
precision.

**Semantics.** A variable occurring algebraically in an inequality is real
(and both sides must be real); below `Re`, `Im`, `Abs`, `Arg`, `Conjugate` it
stays complex. A variable a constraint shows real is reported with its real
part.

**Tolerance.** With `p` the working precision in bits, `tol = 2^(-p/2)`
(machine: about `1.5*10^-8`, the tolerance the system engine already uses to
call a root real; a double root is accurate to about that) and `S` the largest
magnitude of any value in the solution being decided, values `a`, `b` are
equal when `|a - b| <= tol max(|a|, |b|, S)`; a value `v` is real when
`|Im v| <= tol max(|v|, S)` and an integer when it is real and within the same
bound of `Round[v]`. So `a < b` needs `b - a` above the bound, `a <= b` keeps a
root computed a rounding error outside its boundary (`x^2 == 0 && x >= 0`
keeps both zeros, `x^2 == 0 && x > 0` gives `{}`), and `a != b` removes
numerically coincident values. The bound is relative to the solution, not to
1 and not to the whole solution set, so tiny roots are decided correctly
(`x^2 == 10^-20 && x > 0` gives `{{x -> 1.*10^-10}}`, and
`(x - 10^6) (x - 10^-3) == 0 && x > 0` keeps both roots), while a coordinate
that should be zero, computed at rounding level beside the others, is zero.

**Never dropped.** A constraint that cannot be decided at a numeric solution —
it holds a symbol other than the variables (`x > a`), an unsupported domain
(`Element[x, Rationals]`), or a function with no numeric value — leaves the
whole system to `Solve`; if that declines, `NSolve` stays unevaluated with
`NSolve::ncon`. A system of constraints with no equation
(`NSolve[x^2 + y^2 < 1, {x, y}]`) has an open (or empty) solution set, not
isolated points: unevaluated with `NSolve::ineqs` (over `Integers`, `Solve`
still enumerates it). A pole of a constraint at a solution (`1/x > 0` at
`x = 0`) fails there, silently.

**Cost.** A system without constraints pays one structural walk of its
top-level conjunction. With constraints, the univariate case now runs `NRoots`
plus the filter instead of the symbolic solver — `NSolve[p == 0 && x > 0, x]`
for a degree-50 integer polynomial went from 36.8 ms to 3.2 ms (degree 200:
148 ms to 44 ms), the same as the unconstrained call; on a degree-6 call the
split, compile and filter together are about 2.5% of the profile.
The dispatcher routes each input to the most specific method:

| Input | Method |
|-------|--------|
| Univariate polynomial | `NRoots` (multiplicity repeated; `Reals` discards complex roots). |
| Square polynomial system with no solutions at infinity | **Total-degree homotopy continuation**. When the top-degree forms of `f_1 .. f_n` have only the trivial common zero, Bezout's theorem gives exactly `prod deg f_i` solutions with multiplicity, all finite. The test is exact and cheap: a Gröbner basis of the top forms modulo the prime `2^61 - 1` is zero-dimensional (a zero resultant over Q stays zero mod p, so a pass is never wrong). Every path of `H = (1-t) γ (x_i^d_i - 1) + t f` (random `γ`) is tracked in double precision (RK4 predictor, Newton corrector, adaptive step), its endpoint Newton-polished on `f` and verified; the answer is complete when the distinct endpoints number `prod deg f_i`. Paths that failed or collided are re-tracked with tighter tolerances while a round gains solutions; a shortfall (a multiple root) hands over to the eigenvalue engine. No Gröbner basis and no exact arithmetic: Katsura-9 (512 solutions) 0.37 s, quads-8 (256) 0.26 s. `WorkingPrecision -> n` refines every endpoint by Newton at `n` digits. |
| Square polynomial system with solutions at infinity | **Polyhedral (BKK) homotopy** (`src/numerical_roots/nsolve_polyhedral.c`). The Bezout number overcounts, so the engine tracks one path per unit of **mixed volume** MV of the Newton polytopes (Bernstein's bound on the isolated solutions in the torus, exact for generic coefficients). The count is taken in `(C*)^n` when no solution can have a zero coordinate (every `f_i` has a constant term, or for each `x_k` some `f_i` is a nonzero constant at `x_k = 0`), else the origin is added to every support (the Li–Wang shift) and MV bounds the solutions in `C^n`. Mixed cells come from a random integer lifting by depth-first enumeration over the lower edges, with a pairwise relation table, a dynamic level order and a one-point look-ahead; feasibility is a warm-started phase-1 simplex on the Farkas system, and a subtree is pruned only when the Farkas vector of the final basis is re-solved and checked **exactly** (Bareiss in exact doubles / int64 / GMP), so floating point can never lose a cell. A leaf is decided exactly; a degenerate lifting (a point exactly on a cell's face) is redrawn. Each cell's binomial start system is solved through a column Hermite normal form (GMP). Stage 1 tracks the lifted homotopy `Σ c_a x^a t^w(a)` (random unit `c_a`) in `v = -log(-log t)`, which spreads terms with very different exponents evenly; stage 2 tracks `(1-s) γ G + s F` to the target. RK4 predictor with error-based step control, Newton corrector, Newton polish and residual verification. **Completeness** is by count: the endpoints include every isolated solution with its multiplicity, so MV pairwise-distinct verified solutions are all of them. Anything short (a diverging path, a cluster that persists, a multiple root, `MV = 0`) is not returned: the certified Gröbner engine below decides. The engine is skipped when MV cannot be below the Bezout number (every Newton polytope a full simplex `d_i Δ`, or the computed MV equal to it). eco-10 (256 solutions, Bezout 13122) 0.46 s, eco-12 (1024) 6.2 s; cyclic-7 (924) 0.56 s; a random sparse 5-variable system with MV 1087, 0.18 s. |
| Any other zero-dimensional polynomial system, and every shortfall of the homotopies | **Eigenvalue / multiplication-matrix** (Möller–Stetter): the certified reduced DRL basis over Q (FLINT) gives the quotient ring `Q[x]/I` and its standard monomials; the multiplication matrices are built in **floating point** by the border recursion `NF(x_w m'') = Σ a_j NF(x_w b_j)` from the basis (double for LAPACK, MPFR for the rescue), not by exact normal forms over Q. Eigenvectors of multiplication by a random linear form seed each solution, coordinates read off as `(M_{x_i} v)[j]/v[j]`, then **Newton-polished on the original equations** (an over-determined system on a random square-up, verified on every equation) and verified by a relative residual. Every isolated solution is returned, with multiplicity: the quotient dimension is the count; LAPACK attempts with fresh linear forms are merged while they add solutions, then MPFR attempts at doubling precision. There is **no cap on the quotient dimension** (the old `NSYS_MAX_DIM = 256` sent cyclic-7 to `Solve`, which returned `{}`): cyclic-7 gives all 924 solutions in 4.3 s. **Multiple solutions** are exact in count and accurate to the working precision on every LAPACK: an `m`-fold solution is an `m`-fold eigenvalue, which a backward error `ε` scatters (with its eigenvectors) by `ε^(1/m)`, often into a spurious complex-conjugate pair, so no clustering tolerance can tell a double root from two simple ones `10^-9` apart. The split is decided **exactly** instead: `charpoly(M_l) = Π (z - l(p))^mult(p)`, so its squarefree decomposition gives how many solutions have each multiplicity. It is computed mod a prime near `2^31` (the border recursion in `F_p`, a Hessenberg characteristic polynomial, Yun's algorithm; two trials, the finer profile kept, since bad luck can only merge factors), on demand when a computed spectrum has a near-coincidence. The spectrum is then split into clusters of exactly those sizes, each isolated (no other eigenvalue within 4× its radius), and each cluster gives one representative from **cluster means**: the mean of a cluster's eigenvalues is a trace over its invariant subspace, accurate to `O(ε)`, and `x_v(p)` is the cluster mean of `M_{x_v}` (or `(mean M_{l+s x_v} − mean M_l)/s` when points share `x_v`). A real solution's cluster is closed under conjugation, so its representative is exactly real. No Newton step is taken there (it converges only linearly at a singular root); the representative is accepted when its residual verifies and its scaled Jacobian is singular. For a higher `WorkingPrecision` the clusters are taken from the MPFR eigenvalues at the working precision. With the clusters taken, every other candidate is simple and must also have a negligible Newton correction (a seed between two solutions `10^-10` apart has a tiny residual but is no root); within an MPFR attempt two candidates count as one point only to `2^-(wp/2)`, and an attempt that alone accounts for every eigenvalue replaces the merged set, so close simple solutions stay distinct. The homotopies hand over to this engine when two endpoints lie within `2^-10` (relative), or within `2^-4` with both Jacobians singular, since a multiple solution's scattered endpoints would otherwise pass as distinct. `NSolve[{(x - 1)^3 == 0, y == x^2}, {x, y}]` gives `(1, 1)` three times to `10^-15` (it was `1.0000015 ∓ 2.6*^-6 I` and `0.999997`); across a 48-system corpus (multiplicities 2–6, complex multiple roots, 2–4 variables, constraint boundaries, near-multiple roots `10^-6` and `10^-10` apart) every coordinate is within `5*^-14` at machine precision and `10^-25` at `WorkingPrecision -> 30`, and a deliberate relative perturbation `η` of every matrix entry moves the answers by `O(η)`, not `O(η^(1/m))`. |
| Positive-dimensional polynomial system | **Witness points**: `NSolve::infsolns` ("Infinite solution set has dimension at least d. Returning intersection of solutions with `a . x` == 1."), and the solutions of the system with that random hyperplane added, repeated until zero-dimensional (`RandomSeeding` seeds the hyperplane). Cyclic-4 gives the 4 points of its degree-4 curve on the slice; lower-dimensional components are not sampled, as in the reference. |
| Linear / underdetermined / radical / inverse-function | `Solve`, numericalized to the working precision (underdetermined systems give a parametric family; inconsistent give `{}`). |
| Univariate non-polynomial Solve cannot reduce | **FindRoot grid-seeding** (best-effort, a finite sample). |

Solutions are found at the working precision (machine by default, MPFR
otherwise); integer, real, and complex coefficients are all supported, with
solutions over the complexes. Candidate solutions are verified by residual
(controlled by `VerifySolutions`).

For the `Solve` fallback specifically, every numericalized root is re-checked
against the original equation: radical substitution (`t = x^(1/q)`,
`x = t^q`) can introduce extraneous roots that `Solve` does not always discharge
symbolically, so a candidate whose residual numericalizes clearly away from
zero is dropped, and under `Reals` a manifestly complex root is dropped too
(`NSolve[Sqrt[x] + 3 x^(1/3) == 5, x]` → `{{x -> 1.80863}}`, not the two
extraneous complex roots `Solve` reports). Solutions that do not numericalize
(symbolic, or `ConditionalExpression` families with free parameters) are kept;
but a result that should have become numeric and did not -- a parameter-free
`Root` that `N` could not evaluate, an `Overflow[]`, `Indeterminate` -- is not
an answer: the call stays unevaluated with `NSolve::nsmet` instead of
returning it, or the empty list a filter would make of it.

Guards prevent run-away inputs: a univariate polynomial whose roots cannot all
be held in memory (one rule per root, checked against physical memory and
`MemoryConstrained`, e.g. `x^(10^30) - 2 x + 3`) is left unevaluated with an
`NSolve::deg` message. Any representable degree is solved:
`x^1000000 - 2 x + 3` returns its million roots in about 7 s, and
`TimeConstrained` stops it promptly (until v0.7509 a fixed limit of 10000
refused it); and a radical exponent whose denominator-LCM exceeds the radical
solver's cap (e.g. `x^(123451/67890)`) makes the `Solve` radical path bail
instead of building an astronomically high-degree polynomial — `NSolve` then
falls back to grid-seeding for any real roots.

Options: `MaxRoots` (cap on the count), `Method`
(`Automatic | "EndomorphismMatrix" | "Homotopy" | "Symbolic"`),
`WorkingPrecision`, `AccuracyGoal` (default `MachinePrecision`) and
`PrecisionGoal` (default `Automatic`) — the absolute / relative residual a
solution must meet in the combined tolerance — `VerifySolutions`,
`RandomSeeding` (seeds the generic linear form, the homotopies' `γ`, the
lifting and start coefficients, and the slicing hyperplanes). `Automatic` and
`"Homotopy"` use the total-degree homotopy for a square system with no
solutions at infinity, the polyhedral homotopy for one with solutions at
infinity whose mixed volume is below its Bezout number, and the eigenvalue
engine elsewhere and as the fallback; `"EndomorphismMatrix"` forces the
eigenvalue engine. The four methods agree on the same solution set.

Engine choice, measured (2026-12-28, loaded 8-core machine): the top-form
Gröbner test that selects the total-degree route stays first because it is
cheap for dense systems, where computing the mixed volume is not (quads-8:
26 s of cell enumeration, against 0.28 s for the whole total-degree solve).
For eco-n and cyclic-n the polyhedral engine beats the eigenvalue engine by
8-9x on eco-10 and cyclic-7 (3.5 s -> 0.46 s and 5.1 s -> 0.56 s in one session) and past 160x from eco-11 on.
Systems with fully dense Newton polytopes skip the mixed volume altogether.

Timings (seconds, loaded machine; the reference in parentheses): Katsura-7/8/9
0.06 / 0.15 / 0.41 (0.30 / 1.02 / 10.3); quads-6/7/8 0.03 / 0.10 / 0.31
(0.05 / 0.19 / 0.59); eco-8/9/10 0.05 / 0.17 / 0.46 (1.24 / 1.9 / 3.2),
eco-11/12 1.3 / 6.2 (the eigenvalue engine: over 200 s); cyclic-6/7 0.06 /
0.56 (0.93 / 11.7, which finds 914 of the 924 solutions).

### Beyond / unlike the reference's NSolve

The supported envelope is polynomial and linear systems plus the
`Solve`/`FindRoot` fallbacks. Not yet handled (the input is left unevaluated
or routed to a fallback rather than guessed): real-algebraic solving of strict
inequalities with no equation (a positive-dimensional real set; no CAD
sampling); `MaxRoots -> Infinity` symbolic root families;
quantified systems (`Exists`); bounded-region holomorphic / special-function
solving; and full transcendental completeness (grid-seeding samples a bounded
region only). Constraints are decided on the finite solution set of the
equations (see above), so an underdetermined system with constraints is
left to `Solve`. A deficient system -- mixed volume above the number of
finite solutions -- is handed from the polyhedral engine to the eigenvalue
engine even when every missing path visibly diverges, since a numerical
divergence verdict is not a proof; for a large quotient (a random sparse
6-variable system with MV 7191 and 7188 finite roots) that fallback is slow.

### Examples

```mathematica
In[1]:= NSolve[x^5 - 2 x + 3 == 0, x, Reals]
Out[1]= {{x -> -1.42361}}

In[2]:= NSolve[{x^2 + y^2 == 1, x^3 - y^3 == 2}, {x, y}]
Out[2]= {{x -> -1.09791 + 0.839887 I, y -> 1.09791 + 0.839887 I}, … (6 solutions)}

In[3]:= NSolve[{x^2 + y^3 == 1, 2 x + 3 y == 4}, {x, y}, Reals]
Out[3]= {{x -> 7.93641, y -> -3.95761}}

In[4]:= NSolve[x + 2 y + 3 z == 4 && 3 x + 4 y + 5 z == 6 && 6 x + 7 y + 8 z == 0, {x, y, z}]
Out[4]= {}

In[5]:= NSolve[E^x - x == 7, x, Reals]
Out[5]= {{x -> -6.99909}, {x -> 2.22154}}

In[6]:= NSolve[{x^2 + y^2 == 1, x^3 - y^3 == 2}, {x, y}, WorkingPrecision -> 25]
Out[6]= {{x -> -1.097911672722823576416400 + 0.839886921615659203622803 I, …}, …}
```

`In[2]` is the global solver returning all six complex solutions;
`In[4]` is an inconsistent linear system; `In[5]` uses FindRoot grid-seeding
for a transcendental equation Solve cannot reduce.

**Wave 5 (2026-11).** A polynomial with a symbolic coefficient goes to the symbolic solver without the internal `NRoots::nnum`; the transcendental grid seeds run quietly (only verified roots are kept).

## NDSolve

**Wave 6.** *Vector-valued unknowns*: an initial condition `y[x0] == {c1, ..., cn}`
makes `y` a vector unknown; it is solved through components (`y'[x] == m.y[x]`
threads into `n` scalar equations) and returned as
`y -> Function[{t}, {if1[t], ..., ifn[t]}]`, so `y[1] /. sol` is the vector.
A matrix (or any rectangular array) initial condition, `Y[0] == IdentityMatrix[2]`,
is the same with `Times @@ Dimensions` components in row-major order (the layout
`OrthogonalProjection`'s `"Dimensions" -> {n, p}` reads); `Y[t]` is the array.
*Periodic events*: `WhenEvent[Mod[u, p] == c, ...]` (numeric `p > 0`, `0 <= c < p`)
follows `Mod[u - c + p/2, p] - p/2`, which changes sign continuously at every
`u = c + k p` (`Mod[t, 1] == 0` never changed sign and never fired). At
`WorkingPrecision -> p` the event time and state handed to the actions carry `p`
digits, not the integrator's guard width.

**Audit wave 4.** `eqn1 && eqn2 && ...` is accepted as the equation list (NDSolve and NDSolveValue).


`NDSolve[eqns, u, {x, xmin, xmax}]` finds a numerical solution to the ordinary
differential equations `eqns` for the function `u` with independent variable `x`
on `xmin ≤ x ≤ xmax`, returning a list of rules
`{{u -> InterpolatingFunction[...]}}`. The `InterpolatingFunction` can be applied
(`u[x0]`) and differentiated (`u'[x0]`).

- `NDSolve[eqns, {u1, u2, ...}, {x, xmin, xmax}]` — a coupled system.
- `NDSolve[eqns, u[x], {x, xmin, xmax}]` — gives `u[x] -> InterpolatingFunction[...][x]`.
- **Unlisted unknowns.** Every function the equations differentiate is an
  unknown, listed or not: `NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1,
  y[0] == 0}, x, {t, 0, 1}]` solves for `x` and `y` and returns only
  `{{x -> InterpolatingFunction[...]}}`, as the reference does. (The unlisted
  `y` used to be an unknown symbol in the right-hand side, `NDSolve::nrnum`, or
  its initial values were taken for boundary conditions.)
- **Boundary-value problems.** When the conditions are not all plain initial
  values `f^(k)[a] == v` at one point — they sit at two or more points
  (`u[0] == 0, u'[1] == 0`), couple state entries (`u[0] + u'[0] == 1`,
  `u[0] == u[1]`), or give one entry twice — the problem is solved by
  **shooting** (`src/internal/NDSolveBVP.m`, loaded on first use): the state at
  `xmin` not fixed by a plain condition there is unknown; each trial value is
  integrated as an IVP by NDSolve itself (so `WorkingPrecision`, `PrecisionGoal`
  and `Method` apply to every shot), and Newton's method with a forward-difference
  Jacobian and step halving drives the remaining conditions to zero. A linear
  problem converges in one step. Newton aims at the working precision; if the
  relative residual misses the square root of the `PrecisionGoal` tolerance the
  solution is still returned with `NDSolve::berr`. A condition count that does not
  match the system's order is `NDSolve::bvdim`; a failed shot or singular Jacobian
  is `NDSolve::bvfail` (both unevaluated). A nonlinear problem with several
  solutions gives the one reached from the zero initial guess (Bratu: the lower
  branch). Until v0.6378 such a system was silently read as an IVP at the last
  condition's point with every condition taken as an initial value there
  (`-u'' == E^(2x), u[0] == 0, u'[1] == 0` gave `u(1) = 0`, not `2.0973`).
- **Events.** `WhenEvent[event, action]` items among `eqns` are events; see
  *Events (WhenEvent)* below.
- A range `{x, a, b}` with `a > b` is the interval `[b, a]` (it used to be left
  unevaluated).
- `NDSolve[eqns, u, {t, tmin, tmax}, {x, xmin, xmax}]` — a partial differential
  equation over a rectangular region (method of lines); see below.
- `NDSolve[eqns, u, {t, tmin, tmax}, {x, xmin, xmax}, {y, ymin, ymax}]` — a PDE
  in two spatial dimensions, giving a 3-D `InterpolatingFunction` `u[t, x, y]`.

Attributes: `Protected` (and the same for every `NDSolve`Method` builtin).
The arguments are evaluated before NDSolve reads them, so the equations, the
dependent variables and the range may come from symbols or expressions:
`ode = {y'[x] == z[x], z'[x] == -y[x], y[0] == 0, z[0] == 1};
NDSolve[ode, {y, z}, {x, 0, 2}]`. (NDSolve used to be `HoldAll`, which
left `ode` an unevaluated symbol: `NDSolve::nodeqs`.) As a consequence, a
global value of the independent or a dependent variable is substituted before
NDSolve sees the equations; use fresh names or `Block`.

Equations are stated with derivatives (`u'[x]`, `u''[x]`, i.e. `Derivative`, not
`Dt`). Higher-order equations are automatically reduced to a first-order system
(state `[u, u', …, u^(n-1)]`); the ODEs must be solvable (linearly) for the
highest derivative. Initial conditions `u[x0] == c`, `u'[x0] == c`, … supply the
starting state; there must be enough to determine the solution.

### Architecture

Two-way modularity under `src/numerical_calculus/ndsolve*`:

1. **Problem class** — a user problem is compiled into a first-order reduced
   system `dY/dt = f(t, Y)` (`NdProblem`). ODE IVPs, evolution PDEs (by the
   method of lines, `ndsolve_mol.c` / `ndsolve_molvec.c`, and finite elements),
   DAEs (`ndsolve_dae.c`), delay equations (`ndsolve_delay.c`) and BVPs
   (`ndsolve_bvp.c`) are supported; see the subsections below.
2. **Method** — each integrator is a self-contained module exposing an
   `NdStepper` single-step vtable; a shared adaptive driver owns the time loop,
   error-controlled step-size selection (WRMS norm, Hairer starting step),
   rejection, monitors, and dense output. Every method is reachable both as
   `Method -> "Name"` and as the standalone builtin `NDSolve`Name[...]`.

The symbolic right-hand side is evaluated at numeric points by Block-localizing
the reduced-state symbols and the independent variable (the NIntegrate binding
pattern); implicit steppers reuse a symbolic/finite-difference Jacobian and a
dense Gaussian-elimination solve (the FindRoot pattern). Output is built as
Hermite rows `{{t_i}, y_i, y'_i, y''_i, y'''_i}` fed to `Interpolation`: the
higher node derivatives are exact functions of the node state, obtained by
Taylor-mode automatic differentiation of the right-hand side
(`ndsolve_taylor.c`), so the solution between nodes is a degree-7 Hermite
interpolant whose error is the node error rather than a cubic's `O(h^4)`
(`y' == -y` at the default goals: 1.5e-7 between nodes as a cubic, 9e-10 now;
the derivative of `y'' == -y` over `[0, 20]`: 5.8e-6, now 2.3e-8). An RHS
outside the differentiator's vocabulary (see **Arbitrary precision**), a
complex-valued system, or `InterpolationOrder -> 3` keeps the cubic
`{{t_i}, y_i, y'_i}` rows.

### Methods

| Method | Order | Kind |
|---|---|---|
| `"ExplicitEuler"` | 1 | explicit, fixed |
| `"ExplicitMidpoint"` | 2 | explicit, fixed |
| `"RK4"` | 4 | classical Runge–Kutta, fixed |
| `"ExplicitRungeKutta"` / `"DOPRI5"` | 5(4) | **adaptive embedded (Automatic default)** |
| `"BackwardEuler"` | 1 | implicit (Newton), A-stable |
| `"ImplicitTrapezoid"` | 2 | implicit (Newton), A-stable |
| `"BDF"` | 1–5 | **adaptive, variable-order** backward-differentiation multistep (stiff) |
| `"Adams"` | 2 | **adaptive** Adams predictor–corrector (PECE) multistep |

The fixed and implicit one-step methods are driven with step-doubling error
control so accuracy goals are honoured. The two multistep methods (**BDF**,
**Adams**) are **adaptive variable-step**: each step forms an explicit predictor
of the same order as the corrector, and the predictor–corrector difference is a
free Milne local-error estimate that drives step accept/reject (WRMS norm ≤ 1),
just like the one-step adaptive pair. **BDF is additionally variable-order
(1–5)** — the stiff workhorse (the LSODE/CVODE family). Its coefficients are the
exact derivatives of the Lagrange interpolant on the actual nonuniform mesh
(so any step ratio and order is exact); the order ramps up while the higher
differences keep decaying and is pulled back where they do not (advection /
near-imaginary spectra, where high-order BDF is unstable); and between changes
the step and order are held constant for a run of steps so the mesh stays uniform
(BDF is zero-stable at every order ≤ 6 on a uniform mesh). It also recovers from a
diverging Newton iteration by halving the step and dropping order toward the
L-stable backward Euler — the key to solving stiff problems with **incompatible
initial/boundary corners** (e.g. the discontinuous-corner heat equation), which
fixed-step BDF could not. High order means tight tolerances are reached in far
fewer steps (a decaying test at `PrecisionGoal`/`AccuracyGoal` 10 uses ~300 steps
where an order-2 method needs thousands). The default `Automatic` method is the
adaptive Dormand–Prince 5(4) pair — the same algorithm as MATLAB's **ode45** —
and it uses the FSAL (first-same-as-last) property so the last stage of an
accepted step becomes both the node slope and the next step's first stage: **~6
function evaluations per accepted step**, matching ode45's cost. (ode23 is the
Bogacki–Shampine 3(2) pair; comparable low-order adaptive behaviour is obtained
here at cruder accuracy goals.)

### Options

`Method`, `WorkingPrecision` (machine default; higher selects the MPFR
integrator), `AccuracyGoal`/`PrecisionGoal` (Automatic = WorkingPrecision/2;
an omitted `AccuracyGoal` is `MachinePrecision` at machine precision and
WorkingPrecision/2 above it, so a small-valued solution keeps the working
precision's digits: the forward-integrated Airy `Ai(8) = 4.7e-8` at
`WorkingPrecision -> 50` is correct to 14 digits, where a fixed machine
absolute floor left 7),
`MaxSteps` (default 10000), `MaxStepSize`, `MaxStepFraction` (1/10),
`StartingStepSize`, `InterpolationOrder` (Automatic = degree 7 at machine
precision, `2K+1` at higher precision; `3` keeps the cubic Hermite),
`StepMonitor`, `EvaluationMonitor`.

`Options[NDSolve]` returns the full default list; the `Automatic` sentinels
above are what the solver resolves internally when an option is omitted.

### Arbitrary precision (`WorkingPrecision -> n`)

With `WorkingPrecision` above `MachinePrecision`, all of the following are
MPFR numbers at the working precision plus 64 guard bits:

- the state, `t` and the step `h`;
- every method coefficient (exact rationals, or roots computed at the working precision);
- the right-hand side and the Jacobian;
- the Newton iterations and the linear solves;
- the tolerances `10^-PrecisionGoal` and `10^-AccuracyGoal`. A goal of 320 digits works,
  although `10^-320` is not a double.

Only the step-size heuristics and the O(1) error ratios are doubles. The goals default to
`WorkingPrecision/2`, as in the reference.

**Right-hand side.** It is evaluated without the interpreter, through one of these, in
order:

1. A flattened, CSE-shared operation tape. It covers `+`, `*`, powers, `Exp`, `Log`, the
   trigonometric and hyperbolic functions, `ArcTan`, `Abs`, `Max` and `Min`.
2. One compiled arbitrary-precision program per component (`Compile[]`'s MPFR subset).
3. The interpreter, for an `EvaluationMonitor` or an RHS outside the compilable subset.

The Jacobian is `D[f_i, y_j]` and `D[f_i, t]`, taken symbolically once and evaluated by the
same tiers. When the right-hand side cannot be differentiated symbolically, MPFR forward
differences are used.

**Methods.** `Method` is honoured by name, with its sub-options:

| Method | At WorkingPrecision n |
|---|---|
| `Automatic` (also given explicitly) | Taylor series when the RHS is in the tape vocabulary, else `"Extrapolation"`. The Taylor order is the work optimum ln(1/tol)/2, about 1.15 x the goal digits and up to 160. The step comes from the last two terms. Dense output is degree-31 Hermite, with interior nodes from the step's own series when the order exceeds 31. For systems of up to ~5 equations, a stiffness test runs every 200 steps: it asks whether a Radau IIA step 100 times longer meets the goal, and if so Radau IIA takes over |
| `"Taylor"` | the Taylor-series integrator (`NDSolve::mptaylor` and Extrapolation when the RHS is outside its vocabulary) |
| `"ExplicitRungeKutta"` | exact embedded pairs by `"DifferenceOrder"`: 2 Heun-Euler 2(1), 3 Bogacki-Shampine 3(2), 4 classical RK4 (step doubling), 5 Dormand-Prince 5(4), 6-7 Fehlberg 7(8), 8 (the default here) Fehlberg 8(7) |
| `"ExplicitEuler"`, `"ExplicitMidpoint"`, `"ExplicitModifiedMidpoint"`, `"RK4"`, `"RungeKutta"` | that tableau, error-controlled by step doubling |
| `"RK23"`, `"RK45"`/`"Dopri5"`, `"DOP853"`/`"Dop853"` | Bogacki-Shampine 3(2), Dormand-Prince 5(4) (FSAL), and Fehlberg 8(7) (DOP853's coefficients are irrational and published to 30 digits only) |
| `"Extrapolation"` | `Method ->` `"ExplicitModifiedMidpoint"` (default; Gragg-Bulirsch-Stoer, `n_j = 2j`), `"ExplicitMidpoint"`, `"ExplicitEuler"`, `"LinearlyImplicitEuler"` (SEULEX), `"LinearlyImplicitMidpoint"` / `"LinearlyImplicitModifiedMidpoint"` (Bader-Deuflhard); ODEX order/step control with up to ~0.75 x goal digits columns; `"MaxDifferenceOrder"` |
| `"LinearlyImplicitEuler"`, `"LinearlyImplicitMidpoint"`, `"LinearlyImplicitModifiedMidpoint"` | that base, extrapolated |
| `"ImplicitRungeKutta"` | `"Coefficients" ->` `"ImplicitRungeKuttaGaussCoefficients"` (default), `"...RadauIACoefficients"`, `"...RadauIIACoefficients"`, `"...LobattoIIIACoefficients"`, `"...LobattoIIIBCoefficients"`, `"...LobattoIIICCoefficients"`; any `"DifferenceOrder"` (Automatic: about 0.6 x goal digits + 4). Nodes are polished Legendre roots and A, b solve the simplifying assumptions at the working precision; there is simplified Newton with the MPFR matrix I - h A (x) J, and step-doubling error control (full-order estimate) |
| `"BackwardEuler"`, `"ImplicitMidpoint"`, `"ImplicitTrapezoid"`, `"Radau"` | Radau IIA s = 1, Gauss s = 1, Lobatto IIIA s = 2, Radau IIA s = 3 (order 5) |
| `"BDF"`, `"NDF"`, `"IDA"` | variable-order (1-5) BDF with an MPFR Newton iteration and LU (symbolic MPFR Jacobian) |
| `"StiffnessSwitching"`, `"LSODA"`, `"VODE"` | the Automatic driver: Taylor series, switching to Radau IIA when the series becomes stability-limited. Without the tape, Radau IIA throughout |
| `"Adams"` | variable-step, variable-order (1-12) Adams-Bashforth-Moulton PECE. The weights are integrals of the Lagrange basis on the actual nodes, by Bjorck-Pereyra in MPFR. Dense output and events use the corrector's interpolant |
| `"EventLocator"`, `"DoubleStep"`, `"FixedStep"` | their `Method` sub-method |
| `"SymplecticPartitionedRungeKutta"` | separable `q' = F(t, p)`, `p' = G(t, q)`: the Stormer-Verlet step composed by triple jumps, `S(g1 h) S(g0 h) S(g1 h)` with `g1 = 1/(2 - 2^(1/(2k+1)))`. Any even `"DifferenceOrder"` (Automatic: about half the goal digits, at least 4); the coefficients are computed in MPFR, so energy is conserved to the working precision. `"PositionVariables"` names q (default: the unknowns of second-order equations). Fixed step: `StartingStepSize`, or one chosen at the start from the order-p local error. A non-separable system is declined (`NDSolve::mpsprk`) |
| `"Projection"`, `"OrthogonalProjection"`, `"Splitting"`, `"Composition"`, `"LocallyExact"`, `"Shooting"`, `"Chasing"`, `"Collocation"`, `"FiniteElement"`, `"IndexReduction"`, `"ZVODE"` | declined: `NDSolve::mpmeth`, and the call stays unevaluated |

**Dense output.** When the RHS is in the tape vocabulary, every node carries its exact
derivatives `y'', ..., y^(K)`, computed by Taylor-mode automatic differentiation. K is about
half the method's order, at most 15. The InterpolatingFunction is then a two-point Hermite
interpolant of degree 2K+1. It is as accurate between the nodes as at them: 19 digits on a
20-digit goal, for every method.

When the RHS is outside the tape vocabulary, the nodes carry `y` and `y'` only. The
values at the nodes keep full precision, but between nodes the interpolant is cubic.

**Events.** `WhenEvent` works with every method. It is located on the method's own step,
re-integrated to the trial point, so to the working precision.

**Messages.**

| Message | Meaning |
|---|---|
| `NDSolve::mpmeth` | a method that has no arbitrary-precision implementation |
| `NDSolve::mptaylor` | the RHS is outside the Taylor vocabulary |
| `NDSolve::mpord` | an ExplicitRungeKutta `"DifferenceOrder"` (6, or 9 and above) with no exact pair; the next available pair is used |
| `NDSolve::mpsprk` | SymplecticPartitionedRungeKutta on a system that is not separable |

### Events (WhenEvent)

`WhenEvent[event, action]` (attributes `HoldAll`, `Protected`; inert on its
own) given among the equations of an ODE initial-value problem runs `action`
whenever `event` occurs during the integration.

- **Events.** `lhs == rhs` fires on a zero crossing of `lhs - rhs` in either
  direction -- a sign change across a jump of `lhs - rhs` is not a crossing
  (`Mod[t, 1] == 1/2` fires at the half-integers only); an inequality (`a > b`, `a >= b`, `a < b`, `a <= b`) fires when it
  becomes `True`; any other condition fires when it becomes `True` (located by
  bisection); a list of events adds one event per element with the same
  actions. The state forms `u[t]`, `u'[t]`, … and the highest derivative (via
  its equation) may appear. An event that holds at the initial point does not
  fire there; a condition that is not numeric at the initial point is
  `NDSolve::evnum` (the event is then inactive).
- **Actions.** `"StopIntegration"` ends the solution's domain at the event
  (`ifun["Domain"]` reports the truncated interval); `"RemoveEvent"` disarms
  the event; a state reset `u'[t] -> expr` (or a list of resets; every
  right-hand side sees the pre-event state) restarts the integration from the
  event with the new state, and the `InterpolatingFunction` carries the jump as
  a repeated abscissa (left value, then right value), as in the reference; any
  other expression is evaluated at the event with `t` and the state bound
  (`Sow[t]`, `a = u[t]`, `Print[...]`); `{action, ...}` runs several.
  `"CrossDiscontinuity"` / `"RestartIntegration"` are accepted (every event
  already restarts the step). A malformed reset is `NDSolve::wevrs`.
- **Location accuracy.** After every accepted step the event functions are
  evaluated at the new node; when one changes, the event time is found by a
  safeguarded Illinois (modified regula falsi) iteration on the event function
  along the step, where the state at an interior time `s` comes from the
  integrator itself: a one-step re-integration of the method from the step's
  start (DOPRI5, RK4, the other one-step methods, MPFR DOPRI5/RK4 — local
  error below the accepted step's), the step's own Taylor series (MPFR Taylor
  integrator), the corrector polynomial (BDF, machine and MPFR) or the step's
  Hermite cubic (Adams). The event time is therefore as accurate as the
  solution: `y' == y, y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]` ends
  at `Log[2]` to `2e-13` at `PrecisionGoal -> 12`, and to `1e-38` at
  `WorkingPrecision -> 40, PrecisionGoal -> 35`. Every integration loop (one-
  step, BDF, Adams; MPFR DOPRI5/RK4, BDF, Taylor and its Runge–Kutta crossing
  of a series singularity) runs it, forward and backward. Event functions are
  compiled (`autocompile`, machine and MPFR) when possible.
- **Not supported:** events in PDEs, boundary-value problems
  (`NDSolve::bvev`), complex-valued ODEs (`NDSolve::cev`) and DAEs
  (`NDSolve::daev`). Discrete variables and the `WhenEvent` options are
  covered under *Events: further options* below.

Before `WhenEvent` was implemented such an item was silently ignored and the solution ran to
the end of the range: a wrong answer for every first-passage time (SIAM
100-digit problems D12/D13, experiments 187/188/217/218).

```mathematica
In[1]:= (y /. First[NDSolve[{y'[t] == y[t], y[0] == 1,
           WhenEvent[y[t] == 2, "StopIntegration"]}, y, {t, 0, 5}]])["Domain"]
Out[1]= {{0., 0.693147}}
In[2]:= Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0,
           WhenEvent[y[t] == 0, Sow[t]]}, y, {t, 0, 10}]][[2]]
Out[2]= {{1.5708, 4.71239, 7.85398}}
In[3]:= NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0,
           WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}, y, {t, 0, 2}]  (* bouncing ball *)
```

### Partial differential equations (method of lines)

(An elliptic problem on a region — `NDSolve[eqns, u, {x, y} ∈ reg]` — is solved by
finite elements instead; see [Finite elements](#finite-elements-ndeigenvalues-ndeigensystem-ndsolve-over-a-region).)

`NDSolve[eqns, u, {t, tmin, tmax}, {x, xmin, xmax}]` solves a PDE over a
rectangular region by the **method of lines**: the spatial operator is
discretized on a uniform grid (Fornberg finite-difference weights, `ndsolve_stencil.c`),
turning the PDE into the large first-order ODE system the time integrator above
already solves. The result is a **2-D `InterpolatingFunction`** over `(t, x)`,
applied as `u[t, x]`. Stencils are central where they fit and one-sided of the
same order near a boundary; `DifferenceOrder` (default 4) selects the accuracy —
error is `O(h^DifferenceOrder)`. Any spatial derivative order is handled.

**The vectorised engine (`ndsolve_molvec.c`).** At machine precision every
method-of-lines problem goes first to an engine that keeps the PDE as one
compiled program per dependent function: the equation is solved once for each
function's highest time derivative, `G_k(t, x, y, u_l, ∂u_l, ...)`, and `G_k`
runs over whole grid arrays (an affine `G_k` with constant coefficients — heat,
wave, advection — as a plain axpy). The spatial derivatives are applied
numerically along each axis to the full node line, whose boundary values are
eliminated from the boundary conditions at every evaluation. The state is
node-major (all functions and time levels of a node together), so a 1-D
Jacobian is banded and a 2-D one block-banded. The Jacobian has the exact
structure `J = Σ_s diag(∂G/∂arg_s) E_s`: the linear spatial operators `E_s`
(boundary elimination included) are recovered once by grouped probing, the
pointwise partials by central differences in argument space. Implicit steppers
solve `(I − cJ)` by a sparse LU (UMFPACK when linked, else a reverse
Cuthill–McKee band LU) kept while `c` stays within 30% of the coefficient it
was built with; the Jacobian is refreshed only when Newton fails to converge.
`NDSolve`MethodOfLinesStatistics[]` reports the counters of the last solve
(`"Vectorized"`, `"RHSEvaluations"`, `"JacobianEvaluations"`,
`"Factorizations"`, `"NewtonIterations"`, `"Probes"`, `"Points"`,
`"Unknowns"`, `"JacobianNonzeros"`, `"RHSKind"`). The symbolic per-node
builders described below remain for `WorkingPrecision` above machine
precision, complex-valued PDEs, `Compiled -> False`, an `EvaluationMonitor`,
and the upwind schemes (`"DifferenceOrder" -> 1`, `"Upwind"`,
`"LaxFriedrichs"`).

Scope of the engine: one or two spatial dimensions; any number of dependent
functions, each of temporal order 1 or 2; spatial derivatives up to order 8
along each axis and mixed derivatives (`u_xy`) in 2-D; boundary conditions
`a u + b u_n + r == 0` (Dirichlet, Neumann, Robin) whose coefficients may
depend on `t` and on the tangential coordinate, periodic axes (in 2-D too), and
a free (outflow) end on an axis where every derivative is first order
(`u_t + u_x == 0` with only the inflow condition).

**`"SpatialDiscretization" -> {"TensorProductGrid", ...}` sub-options.**
- `"DifferenceOrder" -> n` — Fornberg finite differences of order `n` (default
  4); `"DifferenceOrder" -> "Pseudospectral"` — Chebyshev–Gauss–Lobatto nodes
  with barycentric spectral differentiation on a non-periodic axis, Fourier
  differentiation on a periodic one. Without `"MinPoints"` the spectral grid is
  the coarsest `2^k + 1` (from 17) on which the Chebyshev/Fourier coefficient
  tail of the initial data is below the tolerance, up to `"MaxPoints"` (257 in
  1-D, 65 per axis in 2-D).
- `"Coordinates" -> {{x1, ..., xn}}` (`{{x...}, {y...}}` in 2-D) — the grid
  itself: finite differences on the given, possibly non-uniform, nodes, which
  must start and end at the interval ends.
- `"MinPoints"`, `"MaxPoints"`, `"DifferenceOrder"` may be lists, one entry
  per spatial axis. The automatic finite-difference grid of a 2-D problem is
  chosen along `x` from three transverse lines (at most 129 points per axis).
- The time integrator is `Method -> {"MethodOfLines", Method -> name, ...}` (or
  a separate `Method -> name` beside the `MethodOfLines` list); parabolic
  problems default to `"BDF"`, others to the explicit default.

**Messages.** `NDSolve::ibcinc` — "Warning: boundary and initial conditions
are inconsistent." — when the initial data violate a boundary condition at the
initial time (the solve continues: the boundary nodes take the boundary
values); `NDSolve::eerr` from the automatic grid as before.

**Measured.** Spatial order (error ratio on grid doubling, heat equation):
Dirichlet 2.00 / 4.98 / 6.76 for `"DifferenceOrder"` 2 / 4 / 6, Neumann 2 / 4.9,
Robin 2.0 / 3.9, periodic 4.0; Chebyshev, 17 nodes, 1.1·10⁻¹¹; Fourier, 32
modes, 1.8·10⁻¹¹. Against the scipy method-of-lines baseline (numpy finite
differences + `solve_ivp(BDF, jac_sparsity)`, the same discretisation) and the
reference: see `benchmarks/ndsolve/mol/README.md`.

The front-end lives in `ndsolve_mol.c` (registered as the controller
`` NDSolve`MethodOfLines ``, reachable via `Method -> "MethodOfLines"`). It
solves the PDE symbolically for its highest temporal derivative, then per grid
node substitutes the finite-difference stencils and the node coordinate into that
expression — so variable-coefficient and **nonlinear** PDEs in one spatial
dimension work through the same Block-localized sampler, with no extra machinery.
Because every accepted time node carries the whole spatial vector, the solution
is a complete tensor grid handed to the multidimensional `Interpolation` builtin.

**Independent variables in any order.** The variables may be written in any
order, in the ranges and in the unknown's arguments alike:
`NDSolve[{D[u[x, t], t] == D[u[x, t], {x, 2}], u[x, 0] == f[x], u[0, t] == 0,
u[1, t] == 0}, u, {x, 0, 1}, {t, 0, 1}]` is the same problem as the `u[t, x]`
spelling. The **temporal variable** is the one whose conditions are all posed at
a single value (the initial instant); each spatial variable carries conditions
at both ends of its interval (or a periodicity pair). When that does not single
out one variable the first range is temporal. The problem is solved in the
canonical `(t, x[, y])` order and the answer tabulated back in the user's
argument order, so the `InterpolatingFunction` is applied — and differentiated,
`Derivative[1, 0][sol][x, t]` being `d/dx` — exactly as the unknown was written,
and its `"Domain"` lists the ranges in that order. (Before, any order other
than `u[t, x]` with the time range first said `NDSolve::pdeic` and stayed
unevaluated, even for smooth data.)

**Compiled operator (efficiency).** When the discretized system is linear —
`dU/dt = A·U + s(t)` with a constant matrix — the front-end (`ndsolve_operator.c`)
compiles the numeric banded `A` and forcing `s(t)`, so the RHS is a
matrix–vector product (no per-call symbolic evaluation) and the Jacobian is
exactly `A` (free). These kernels use **BLAS/LAPACK** (Accelerate on macOS,
system BLAS/LAPACK elsewhere; scalar fallback without `USE_LAPACK`): the matvec
is `cblas_dgbmv`/`cblas_dgemv`, and the implicit iteration matrix `I − hθA` is
**LU-factored once per Newton solve** (constant Jacobian) and back-substituted
per iteration — a pivoted **banded** factor (`dgbtrf`/`dgbtrs`, `O(d·bw)`) for
the narrow FD structure, a pivoted dense factor for wide bands. Nonlinear
(symbolic-Jacobian) stiff problems detect the band and use the same banded
factor per iteration. Measured ~10× on stiff coupled grids over the previous
per-iteration dense refactorization; `Compiled -> False` forces the symbolic
sampler (identical results).

**Nonlinear RHS compiler.** When the operator does not apply (a nonlinear or
non-affine RHS), each reduced component is compiled once into a numeric
stack-machine program (`ndsolve_compile.c`) so the stepper evaluates the RHS as
bytecode over the state vector — no symbol binding, no `Expr` copy, no
`numericalize` per call. The Jacobian is then formed by Curtis–Powell–Reid
**colored finite differences** over the bytecode (`O(bandwidth)` evaluations for
a banded discretization). Any construct the VM does not support makes the
compile bail and the symbolic sampler takes over (an `EvaluationMonitor` also
forces the symbolic path). Measured ~8× on an explicit shallow-water dam break
and >100× on a stiff nonlinear-diffusion grid (the colored-FD Jacobian replaces
the per-entry symbolic Jacobian). Nonlinear ODEs share this path.

**Stiffness auto-selection:** parabolic problems (a diffusion term with
first-order time evolution) default to `"BDF"` when no time-integration method
is given.

Currently supported: one spatial dimension; one dependent function; temporal
order 1 (parabolic — heat, advection–diffusion, reaction–diffusion, Burgers) and
2 (hyperbolic — wave); arbitrary spatial derivative order; boundary conditions —
**Dirichlet** `u[t,x0]==g`, **Neumann** `Derivative[0,1][u][t,x0]==g`, **Robin**
`a u[t,x0] + b Derivative[0,1][u][t,x0]==g`, and **Periodic** `u[t,xmin]==u[t,xmax]`
(all constant or time-dependent); arbitrary-order (Fornberg) stencils via
`DifferenceOrder`; machine precision. Neumann/Robin edges are eliminated with a
one-sided finite-difference of the same order; periodic domains use cyclic
stencils. The grid and stencil are set with
`Method -> {"MethodOfLines", "SpatialDiscretization" -> {"TensorProductGrid", "MinPoints" -> n, "DifferenceOrder" -> q}}`.
**Without `MinPoints` the 1-D grid is chosen from the initial data**: the coarsest
of the nested grids `24·2^k + 1` (from 25 points) on which the degree-`q - 1`
interpolant of each initial function, from the `q` nodes around every cell
midpoint, matches the function there to the time tolerance
(`10^-PrecisionGoal · max|u0| + 10^-AccuracyGoal`, floored at `10^-13`), up to
`"MaxPoints"` (by default 1537 at machine precision; above it 25, the default
grid, since the arbitrary-precision integrator is explicit and its cost on a
parabolic problem grows as the cube of the points). Smooth data stop
early (`Sin[π x]`: 193 points); a kink, a jump or boundary-incompatible data run to
`MaxPoints`, and data the finest grid still misses by more than 10× the tolerance
get `NDSolve::eerr` (the scaled spatial error estimate and the point count, in
the reference's wording). For a parabolic problem whose data the automatic grid
gave up on, the solution at the end of the interval is checked too (each odd node
against the cubic through its even neighbours): if diffusion has not smoothed it
onto the grid by then (estimate above 1000× the tolerance), the whole solution is
the grid's, not the equation's, and `NDSolve` returns unevaluated after a second
`NDSolve::eerr` at the final time instead of a solution a `FindRoot` downstream
would turn into a wrong number. SIAM D16 (Daubechies data, the crossing at
`t ≈ 5·10⁻⁷`, a diffusion length of a third of the spacing) had returned a
crossing time 2× wrong; the grid length of the discrete solution there converges
to the true 5.4 only slowly (5.474, 5.452, 5.439 at 769, 1537, 3073 points), so
it is a genuine resolution limit. `MinPoints` or `MaxPoints` given by the user
skip the check. A node next to a **jump** of the initial data (a cell whose change
dominates its neighbours' and survives bisection to a few ulps) takes the data's
mean over its cell, with the jump located inside it, instead of the point value —
point sampling knows a jump's position only to a cell, an `O(h)` error in every
mode, the cell mean makes it `O(h²)` as for a kink (machine precision; the
arbitrary-precision path samples exact data at exact nodes). On the SIAM holdout
heat family (crossing times of `u(1/2, t)` or of the graph length): hat data
2 → 6 digits, a jump 0 → 6, the Daubechies `φ₂` problem at `t ≈ 5·10⁻³` 0 → 3. The
solution's `InterpolatingFunction` is assembled straight from the packed samples
(5× faster on a 1537 × 2000 solution). BDF steps down to `16 ε (|t| + 10⁻⁶ span)`,
not an absolute `16 ε`: a fine grid on a jump opens with steps of `10⁻¹⁵`.
Diffusion-dominated (stiff) problems should use `Method -> "BDF"` (auto-selected
for parabolic problems). **Two spatial dimensions** are also supported on a
rectangle — `NDSolve[eqns, u, {t,..}, {x,..}, {y,..}]` — with general linear
boundary conditions (**Dirichlet** `u[t,x0,y]==g`, **Neumann**
`Derivative[0,1,0][u][t,x0,y]==g`, **Robin** `a u + b u_x + r == 0`, and their
`y`-edge analogues) on each of the four edges and unmixed spatial derivatives
(2-D heat, wave, advection–diffusion); the result is a 3-D
`InterpolatingFunction` `u[t,x,y]`. As in 1-D, each Neumann/Robin boundary node
is eliminated into the interior stencils via a one-sided first-derivative
formula; corners resolve through the transverse edge.

**Coupled systems of 1-D PDEs.** `NDSolve[eqns, {u1, u2, ...}, {t,..}, {x,..}]`
solves a coupled system in one spatial dimension: each dependent function is
discretized on its own block of interior unknowns within one global first-order
ODE vector, and each function's per-node right-hand side substitutes the
stencils/node-values of *every* function, so coupling terms — `(h u)_x`,
`u u_x`, `g h_x`, cross-diffusion/reaction — resolve. The result is one
`InterpolatingFunction` per function: `{{u1 -> if1, u2 -> if2, ...}}`. Each
function may be temporal order 1 or 2 (mixed within a system), and each evolution
equation must be solvable for exactly one function's highest temporal derivative
(no coupled mass matrix). Per-function Dirichlet/Neumann/Robin or periodic BCs
plus full initial data are required. Parabolic systems auto-select `BDF`;
first-order hyperbolic systems (e.g. **shallow water** `{h_t+(h u)_x==0,
u_t+u u_x+g h_x==0}`) keep the explicit default. A system missing a condition, a
coupled mass matrix, a complex-valued system, or a 2-D system stays unevaluated
with a diagnostic. Navier–Stokes (incompressible) is **not** supported — it needs
a pressure/divergence-free constraint (a DAE) the method-of-lines driver lacks.

**Upwind schemes for advective terms** (opt-in; centered Fornberg is the
default). Two first-order schemes stabilize hyperbolic/advection-dominated
problems that centered high-order stencils would ring on:
- **Donor-cell upwind** (scalar) — `"DifferenceOrder" -> 1` or `"Upwind" -> True`
  in the `SpatialDiscretization` list. The first-derivative stencil is biased by
  the sign of the local advection speed (`wind = -∂G/∂u_x`), evaluated per node
  so the upwind direction follows a state-dependent (nonlinear) wind at runtime.
  Monotone and non-oscillatory; first-order accurate and convergent.
- **Lax–Friedrichs viscosity** (systems and scalar) — `"LaxFriedrichs" -> True`
  (or `"DifferenceOrder" -> 1` on a system, where donor-cell's per-characteristic
  wind is ill-defined). Adds grid-scaled artificial dissipation to purely
  hyperbolic equations; robust for nonlinear systems such as a dam break.

**Complex-valued PDEs (Schrödinger).** When the solved RHS carries the imaginary
unit (e.g. `I D[u[t,x],t] == -D[u[t,x],{x,2}]`), the front-end **realifies** the
system — each complex unknown is split into interleaved (Re, Im) real unknowns
via `ComplexExpand` — and returns the solution as
`u -> Function[{t,x}, ifRe[t,x] + I ifIm[t,x]]` (two real `InterpolatingFunction`s),
so `u[t,x]` evaluates to a complex number. The realified system is real and
linear, so the compiled operator still applies. Verified against the exact
semi-discrete Schrödinger eigenmode and by norm conservation (`Σ|ψ|²` drifts
~1e-10 under a potential well).

**Arbitrary precision.** `WorkingPrecision -> p` (p > machine) runs the MPFR
integrator on the discretized system, giving an MPFR-valued 2-D
`InterpolatingFunction` (1-D PDEs). The semi-discrete system is then **exact**:
the grid spacing `(xmax - xmin)/(n - 1)`, the node coordinates and the
finite-difference weights are exact rationals (the weights on integer offsets
are recovered exactly from their double values), and the initial values are
the initial condition at the exact nodes, numericalized at the working
precision — so the only errors are the spatial truncation and the time
integration. (With double weights the stencil of a constant vector was
`~1e-13/h^2` rather than 0: a spatially uniform blow-up came out 13 digits right
at any precision.) With the Automatic method the time integrator is the
**Taylor-series** method whenever the right-hand side is in its vocabulary
(polynomial and elementary nonlinearities), else explicit Runge-Kutta or the
MPFR variable-order BDF (`Method -> "BDF"`); the BDF, formerly the default for
parabolic problems at arbitrary precision, ran for minutes at
`WorkingPrecision -> 30` and returned nothing at 50 and above. A run that ends
early says `NDSolve::ndsz` / `NDSolve::mxst` as at machine precision. Example:
`u_t = u_xx + u + u^2`, `u(0, x) = 1`, zero Neumann ends, is spatially constant
and blows up at `Log[2]`; at `WorkingPrecision -> 60` the solution's domain ends
within `5e-33` of it (the default `PrecisionGoal` is half the working
precision). Achievable precision at interior query points is bounded by the
cubic-Hermite interpolation (query at MPFR node abscissae for full precision).

Adaptive-implicit stepping (variable-step variable-order BDF with Newton-failure
recovery) handles the incompatible IC/BC corners that previously diverged.
Remaining (deferred): periodic BCs and mixed spatial derivatives in 2-D (a
periodic coupling `u[t,xmin,y]==u[t,xmax,y]` is detected and reported rather than
mis-solved).

### Method names

`Method -> "Name"` or `Method -> {"Name", subopts...}` takes either a time-stepper from the registry (`nd_lookup_stepper`) or one of the problem-class methods below. Each class has its own method table in `ndsolve.c` (`ND_METHOD_TABLE`).

| Class | Methods |
|---|---|
| boundary-value | `"Shooting"`, `"Chasing"`, `"Collocation"` |
| differential-algebraic | `"IDA"`, `"IndexReduction"` |
| controller | `"EventLocator"` |
| PDE | `"MethodOfLines"`, `"FiniteElement"` |

Any other name is `NDSolve::bdmtd`, as in the reference, and the call stays unevaluated. Before, it ran the default method after a warning.

`Method -> {"IndexReduction" -> Automatic}` is a list of sub-options with no method name; it means the Automatic method with those sub-options.

### Option checks

The option values the reference rejects leave the call unevaluated, each with the reference's message:

| Message | Option | Rejected values |
|---|---|---|
| `NDSolve::precg`, `NDSolve::accg` | `PrecisionGoal`, `AccuracyGoal` | anything other than Automatic, Infinity, MachinePrecision or a number |
| `NDSolve::ioppf` | `MaxSteps` | anything other than Automatic, Infinity or an integer of at least 1 |
| `NDSolve::ioppf` | `MaxStepSize` | anything other than Automatic, Infinity or a positive number |
| `NDSolve::ioppf` | `StartingStepSize` | anything other than Automatic or a positive number |
| `NDSolve::ioppf` | `MaxStepFraction` | anything other than Infinity or a number in (0, 1] |
| `NDSolve::wprec` | `WorkingPrecision` | anything other than MachinePrecision or a positive number |

The number of conditions must equal the total differential order of the system; otherwise the call is `NDSolve::ndnco`.

If a function in the right-hand side is neither defined nor an unknown, the call is `NDSolve::underdet` ("more dependent variables than equations").

If the derivative is not numeric at the initial point, the call is `NDSolve::ndnum`.

`AccuracyGoal -> Automatic` is MachinePrecision at machine precision and `WorkingPrecision/2` above it (see *Options*). The differential-algebraic solver uses `WorkingPrecision/2` at machine precision too: an absolute goal of 1e-16 is below the rounding error of its Newton iteration.

### Monitors

The bodies of `StepMonitor` and `EvaluationMonitor` see `t`, `u[t]`, `u'[t]` and so on, bound to the current point. Before, they saw neither, because the compiled right-hand side binds nothing.

A `Throw` or `Abort[]` raised by a monitor, by the right-hand side, or by a `WhenEvent` action unwinds the whole NDSolve call:

```
Catch[NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1},
              StepMonitor :> If[t > 0.5, Throw[t]]]]
```

gives the first step time past 0.5. Before, the `Throw` was swallowed and the solution was returned.

### Differential-algebraic equations (Method "IDA")

**When the solver is used.** NDSolve uses the differential-algebraic solver in any of these cases:
- an unknown appears in the equations but is never differentiated (`x'[t] == -x[t] + y[t], x[t] + y[t] == 1`; `NDSolveValue` finds `y` itself);
- `Method -> "IDA"` is given;
- the method has `"IndexReduction"` as a sub-option;
- an equation is not linear in its highest derivative and cannot be solved for it.

**The problem it solves.** The system is written as n residuals `F(t, Y, Y') = 0`. The state Y holds u, u', …, u^(m-1) for every unknown, or u alone for an algebraic unknown.

**The integration scheme** is that of IDA:
- a variable-order (1–5), variable-step BDF;
- Y' at t_{n+1} is the derivative of the interpolant through the last k+1 points on the actual mesh;
- modified Newton solves `F(t, Y, α₀Y + β) = 0`, using the exact Jacobian `∂F/∂Y + α₀ ∂F/∂Y'`, compiled entry by entry;
- the error estimate is the predictor–corrector difference times the method's error constant;
- the order is chosen from the scaled divided differences for orders k−1, k and k+1.

**Initial values.** The given initial values are made consistent first, as IDA's `YA_YDP_INIT` does: the algebraic components and the derivatives of the differential ones are computed from F(t0) = 0 by damped Newton. If a value that was given has to change, NDSolve issues `NDSolve::ivres`, as the reference does.

**Higher index.** A system whose iteration matrix is singular at the start has index above 1 and gives `NDSolve::ndsdtc`. With `Method -> {"IndexReduction" -> Automatic}`, an equation that contains no derivative and no algebraic unknown (the pendulum's `x^2 + y^2 == 1`) is handled like this:
1. It is replaced by its time derivative until the result involves a derivative.
2. The original equation and each intermediate derivative are kept as invariants.
3. After every step, the state is projected back onto those invariants by Gauss–Newton steps with the minimum-norm correction. This is the reference's `"ConstraintMethod" -> "Projection"`.

**Accuracy.**

| Problem | Result |
|---|---|
| Robertson DAE to t = 4e5 (`AccuracyGoal -> 14`) | relative error 8e-8, 4 ms |
| Index-3 pendulum at t = 10 | error 1.5e-7; the constraint holds to 1e-15 |

The error tracks the goals: PrecisionGoal 4, 6, 8, 10 and 12 gives errors of 5e-4, 8e-6, 1.5e-7, 4e-9 and 1.4e-10.

**Not supported.** WhenEvent in a differential-algebraic system (`NDSolve::daev`).

### Implicit ODEs

An equation that is not linear in its highest derivative is first solved for that derivative. Each branch that is real at the initial point becomes its own problem, and NDSolve returns one solution per branch.

`y'[t]^2 + y[t]^2 == 1, y[0] == 0` gives the two solutions `-Sin` and `Sin`. `NDSolveValue` returns the first, with `NDSolveValue::ndsvb`.

When the equation cannot be solved for the derivative (`y' + Sin[y'] == y`), NDSolve issues `NDSolve::ntdvdae` and uses the differential-algebraic solver.

### Delay-differential equations

`y'[t] == f[t, y[t], y[t - τ1], ..., y'[t - τk]]` is solved by the method of steps, for constant delays τ > 0.

**History.** The history is given as `y[t /; t <= t0] == phi[t]`. A plain `y[t0] == c` is the constant history c, with `NDSolve::ihist`.

**Evaluating a delayed term.** Each delayed term is an extra input of the compiled right-hand side. Its value depends on where `t - τ` falls:
- at or before t0, it is the history (or its derivative);
- after t0, it is the cubic Hermite interpolant of the solution so far, from its values and slopes. So a neutral term `y'[t - τ]` reads the slope.

**Steps.**
- No step is longer than the smallest delay.
- Every step ends on the next breakpoint `t0 + Σ nᵢ τᵢ`, since the solution's derivatives jump there.

As a result, `y' == -y[t - 1], y[t /; t <= 0] == 1` is exact to 1e-16 (y(3) = −1/6).

**Not supported:**
- delays that depend on t or on the solution (`y[t/2]`, `NDSolve::cdelay`);
- backward integration;
- WorkingPrecision above machine precision: the integration runs at machine precision, with `NDSolve::ndde`.

### Boundary-value methods

Conditions at the two ends of the interval can be solved by three methods:

| Method | What it does | Restrictions |
|---|---|---|
| `"Collocation"` | scipy's `solve_bvp` (Kierzenka–Shampine; see below) | two-point conditions; machine precision |
| `"Chasing"` | Abramov's stable transfer of conditions (see below) | linear problems with separated conditions |
| `"Shooting"` | `src/internal/NDSolveBVP.m`, as before | none |

**Collocation** (as in scipy's `solve_bvp`):
- the C1 cubic of 3-stage Lobatto IIIA collocation (4th order) on a mesh;
- damped Newton on the global system, using a banded LU when each condition reads one end only;
- a Sherman–Morrison–Woodbury correction for conditions that couple both ends (periodic ones);
- mesh refinement until the RMS of `(S' − f(x, S))/(1 + |f|)`, by 5-point Lobatto quadrature, is below 10^-PrecisionGoal on every interval.

**Chasing** (Abramov's transfer of conditions):
- the conditions at each end are carried across the interval with orthonormalized rows, by `U' = −U A + (U A Uᵀ) U` and `v' = U g + (U A Uᵀ) v`;
- the backward sweep lands on every node of the forward sweep;
- at each node, the solution is the solution of `[U_a; U_b] y = [v_a; v_b]`;
- a nonlinear problem is `NDSolve::bvlin`.

**Shooting** passes the `"Method"` sub-option of `Method -> {"Shooting", "Method" -> m}` on to its shots. `"StartingInitialConditions" -> {u'[a] == c, ...}` sets the first shot's unknown initial values; the others start at 0. For example, `y'[0] == 10` gives the upper branch of the Bratu problem, 4.0914673, as the reference does. A shot whose sensitivity needs more digits than the working precision has is `NDSolve::bvill`, and the call stays unevaluated. For `y'' == 400 y` on [0, 10], shooting used to meet the conditions with rounding noise and return y(5) = 6e27 without a message. The reference returns 2.9e70 with `berr`.

**Automatic** uses Collocation at machine precision. It falls back to shooting when a condition sits at an interior point, or when collocation fails. Above machine precision, Automatic is shooting.

The answers of the three methods, on y'' = −y with y(0) = 0 and y(π/2) = 1:
- Collocation: error 3e-12;
- Chasing: error 2e-10;
- Shooting: error 7e-10.

### Events: further options

**Sign changes inside a step.** By default, an event is also found where its function changes sign between a step's ends, when the two end values have the same sign. The function is sampled on the step's cubic Hermite interpolant, and a sign change is confirmed on the integrator's own states before it is located. This finds all 15 zeros of `Sin[50 t]` on [0, 1]; the reference finds 5 and scipy's `solve_ivp` finds 1. The same check runs on the first step after an event fires.

**WhenEvent options:**
- `"DetectionMethod"`: Automatic, `"Interpolation"` and `"Derivative"` sample the interpolant; `"Sign"` compares the step's ends only.
- `"LocationMethod"`: Automatic and `"Brent"` use the safeguarded Illinois iteration to the working precision; `"LinearInterpolation"` uses one secant step; `"StepBegin"` and `"StepEnd"` use the step's start or end.
- `"IntegrateEvent"` and `"Priority"` are accepted.

**EventLocator.** `Method -> {"EventLocator", "Event" -> e, "Direction" -> d, "EventAction" :> a, "Method" -> m}` is the reference's event controller. It is equivalent to `WhenEvent[c, a]` with the sub-method m:
- Direction 0 gives `c = (e == 0)`;
- Direction 1 gives `c = (e > 0)`;
- Direction −1 gives `c = (e < 0)`.

The default action, and `Throw[_, "StopIntegration"]`, is `"StopIntegration"`.

**DiscreteVariables.** `DiscreteVariables -> {a, ...}` makes each listed variable a state with `a' == 0`, reset by events (`WhenEvent[t == 1/2, a[t] -> -1]`). Its InterpolatingFunction is piecewise constant.

### Discontinuity processing

A right-hand side that contains a function which switches along a surface `g(t, y) = 0` is not
smooth there, and an error-controlled integrator that steps across the surface fights the kink. Where
the field points into the surface from both sides the solution should slide along it; an integrator
that does not know this chatters across it with ever smaller steps. `y'[t] == -Sign[y[t] - 1/2],
y[0] == 1` used to stop with `NDSolve::ndsz` at `t = 0.5` under every method (Automatic first
handed the chattering to BDF as "stiff"), and `y[2]` extrapolated to `-9.9*^24`.

By default, NDSolve processes these functions (`src/numerical_calculus/ndsolve_discont.c`), as the
reference does:

- **What is a switching function.** `Sign`, `UnitStep`, `HeavisideTheta`, `Boole`, `If`
  (three arguments), `Piecewise`, `Which` (with a final `True` clause), and the comparisons
  (`Less`, `Greater`, `LessEqual`, `GreaterEqual`, `Positive`, `Negative`, `NonNegative`,
  `NonPositive`, `Inequality`, with `And`/`Or`/`Not`/`Xor`) in their conditions; the
  integer-valued `Floor`, `Ceiling`, `Round` (also with a step argument), and through them
  `IntegerPart`, `FractionalPart`, `Mod` and `Quotient` (modulus free of `t` and the state); and
  the functions whose derivative switches, `Abs`, `Ramp`, `Max`, `Min` and `Clip`. A function whose
  argument is free of `t` and the state (`Sign[Pi - 3]`) is not a switch. `Equal`/`Unequal`
  conditions (a surface of measure zero) are left as they are.
- **Frozen branches.** Each switching surface gets a discrete branch variable, a state component
  with zero derivative (as the reference's `NDSolve`s$nnn` discrete variables): `Sign[g] -> 2 w - 1`,
  `UnitStep[g] -> w`, `Abs[g] -> (2 w - 1) g`, `Max[a, b] -> b + w (a - b)`,
  `If[c, a, b] -> B a + (1 - B) b` with `B` the 0/1 arithmetic of the condition, `Floor[g] -> n`.
  Uses of one surface share one variable (`g > 0` and `g < 0` are `w` and `1 - w`). Between
  switches the right-hand side is smooth, so every method keeps its order and its step, and the
  compiled, Taylor-tape and BLAS fast paths all apply (the branch variables are ordinary state
  components to them).
- **Crossing.** Each surface is an internal event of the WhenEvent layer, located on the step's
  frozen branch, whose analytic continuation past the surface makes the location as accurate as
  the solution. A frozen branch gives the step-size control no reason to slow down near a surface,
  so a step may span several crossings (`Sign[Sin[50 t]]` with steps of 0.3): the surface function
  is marched along the step's cubic Hermite interpolant, each sample no farther than half the
  distance to zero its slope and curvature predict, and a sign change found there is confirmed on
  the method's own states. The event resets the branch and the step restarts there (every
  integration loop, explicit, stiff, multistep and MPFR, already restarts at a WhenEvent reset); the
  `InterpolatingFunction` carries the switch as a repeated abscissa with the two one-sided slopes.
  A surface in `t` alone (`UnitStep[t - 1]`, `Floor[t]`, `Piecewise` in `t`) is located to the
  rounding of `t`. A switch exactly at the end of the range makes no repeated node there.
- **Sliding (Filippov).** If at a crossing the field points into the surface from both sides
  (`dg/dt < 0` with the branch on the `g > 0` side and `> 0` with the other, along the direction of
  integration), the solution slides along the surface: a sliding flag (a second discrete component)
  replaces the branch value by its equivalent value `sigma = G(lo) / (G(lo) - G(hi))`, where `G(v)`
  is `dg/dt` with the branch at `v`, which makes the field the convex combination of the two
  one-sided fields that is tangent to the surface. For a field affine in the branch (every use above
  but a nonlinear one such as `Exp[Sign[g]]`) that is the switch's equivalent value: `Sign -> 0`
  for `y' == -Sign[y - 1/2]`, `Sign -> -10 x` for the stuck Coulomb oscillator `x'' == -x -
  Sign[x']/10`; any other field slides on `If[m > 1/2, f(lo) + (sigma - lo)(f(hi) - f(lo)), f]`,
  the Filippov combination itself. Sliding ends when `sigma` reaches a branch value, i.e. when the
  field on that side turns away from the surface (`x' == -Sign[x] + y` leaves `x = 0` when `y`
  reaches 1). On the surface at the initial point the field decides: `y' == -Sign[y], y[0] == 0`
  slides (`y = 0`), `y' == Sign[y], y[0] == 0` leaves on the side the field points to (`y = t`).
- **Events and resets.** After any event every switch is reconciled with the post-event state: a
  WhenEvent reset that jumps across a surface (the bouncing ball `y'' == -9.8 - 0.1 y' Abs[y']`,
  whose reset flips the sign of `y'` and with it the branch of `Abs[y']`) gets the new branch at
  once, and a surface met at the same time as a WhenEvent (`WhenEvent[t == 1, ...]` with
  `UnitStep[t - 1]`) gets its branch from the field's direction.
- **Where a frozen branch cannot be continued.** A frozen branch is evaluated up to one step past
  its surface before the event is located, so a switch is frozen only where every enclosing
  function is defined for all real arguments (sums, products, integer powers, constant bases, `Exp`,
  `Sin`, `Cos`, `Sinh`, `Cosh`, `Tanh`, `ArcTan`); under any other head it stays live, as without
  processing. `Max[p, 0]^(3/2)` frozen to `p^(3/2)` would be complex just past `p = 0`, as would
  `Sqrt[Abs[y]]` frozen to `Sqrt[y]`.
- **A branch that cannot be continued.** When a branch of an `If`/`Piecewise`/`Which` is not
  defined beyond its surface (it contains `Sqrt`, `Log`, a negative or fractional power, ...: only
  sums, products, natural powers, `Exp`, `Sin`, `Cos`, `Sinh`, `Cosh`, `Tanh`, `ArcTan` and `Abs`
  count as safe), the right-hand side keeps the live choice (`If[y > 0, -Sqrt[y], 0]` stays an
  `If` on `y > 0`); the surface is still an event, so sliding is still detected.
  `y' == If[y > 0, -Sqrt[y], 0], y[0] == 1` gives `y = (1 - t/2)^2` to `t = 2` and `0` after it
  (the reference: `y[3] = 0.25`, the frozen branch continued past the surface).
- **Scope.** ODE initial-value problems at machine and arbitrary precision (`WorkingPrecision`), with
  every method; boundary-value problems through their shooting IVPs; `ParametricNDSolve`. Not:
  delay equations, complex-valued ODEs, DAEs, the method of lines (their right-hand sides are left
  as they are). The reduced state grows by one component per surface and one per surface that can
  slide; their error estimates are zero, so the WRMS norm is taken over a few more components.
- **Option.** `Method -> {"DiscontinuityProcessing" -> False}` (also with a method:
  `Method -> {"BDF", "DiscontinuityProcessing" -> False}`, or `{Automatic, ...}`) turns it off: the
  right-hand side is integrated as given. The rule is taken out of the sub-options the
  time integrator reads, so no method rejects it.
- **Statistics.** `NDSolve`DiscontinuityStatistics[]` gives `<|"Switches" -> ..., "Crossings" -> ...,
  "SlidingModes" -> ..., "Reconciliations" -> ...|>` for the last initial-value solve.

| Problem | Mathilda | the reference | processing off |
|---|---|---|---|
| `y' == -Sign[y - 1/2]`, `y[2]` | `0.5` exactly, 13 steps | `0.5`, 16 steps | `ndsz` at 0.5, `-9.9*^24` |
| Coulomb `x'' == -x - Sign[x']/10`, `x[20]` | `1.5*^-8` (exact 0), 198 steps | `9.9*^-9`, 223 steps | `4.3*^12` |
| relay `x'' == -Sign[x]`, `x[10]` | error `3*^-14` | error `1e-11` | error `4*^-6` |
| `Sign[Sin[50 t]]`, `y[3]` | error `2*^-15` | (see benchmarks) | error `0.25` |
| `If[y > 0, -Sqrt[y], 0]`, `y[3]` | `-3*^-24` (exact 0) | `0.25` | — |
| Coulomb at `WorkingPrecision -> 30`, `x[5]` | error `1.3*^-18`, 20 steps | | error `8*^-5`, 247207 steps |

### ParametricNDSolve, ParametricNDSolveValue

`ParametricNDSolveValue[eqns, expr, {t, t0, t1}, pars]` gives a ParametricFunction pf. `pars` is `{p1, ...}` or `{{p1, lo, hi}, ...}`.

- `pf[v1, ...]` is the NDSolveValue at those parameter values.
- A non-numeric argument leaves the application unevaluated.
- `ParametricNDSolve[eqns, u | {u, ...}, ...]` gives `{u -> pf}`, with one rule per function; `pf[v]` is then the InterpolatingFunction.
- Every NDSolve option and PDE ranges are accepted.

**Sensitivities.** `Derivative[0, ..., 1, ..., 0][pf]` is the sensitivity d expr/d pj. It comes from the forward variational equations: every unknown u gains a companion s_u = du/dpj, from d/dε of each equation with u → u + ε s_u and pj → pj + ε. The augmented system is solved once, so the sensitivity is as accurate as the solution itself. For `y' == a y` the error of `pf'[2]` is 2.6e-8; the reference's is 2.4e-5.

Only first derivatives are supported, and a system with a WhenEvent leaves the derivative unevaluated.

### Compilation

The machine right-hand side compiles in more cases than before:
- **Integer-valued components** (`If`, `Piecewise`, `Which`, `Sign`, Boolean tests) are compiled as `0. + f`. Before, they sent the whole right-hand side to the interpreter.
- **Numeric user functions** with one DownValue `g[x_?NumericQ] := body` (or `x_`, `x_Real`, `?NumberQ`) are inlined for the compiler. The compiled program only ever calls them with numbers.
- **A vector right-hand side that `Plus` threaded early**, such as `-m.y[t] + {Sin[t], Cos[t]}` (which evaluates to `{Sin[t] - m.y[t], ...}`), is repaired in the vector rewrite.

`NDSolve`CompileStatistics[]` reports how many right-hand sides ran compiled and how many fell back to the interpreter (`{"Compiled" -> n, "Interpreted" -> m}`); `["Reset"]` zeroes the counts. The one cliff left on the benchmark probe (`benchmarks/ndsolve/core/cliffs.m`) is `Clip`, which has no lowering in `Compile[]`.

### Automatic at machine precision

`Method -> Automatic` is `ExplicitRungeKutta` with the pair the precision goal calls for, on
the method's own controller (`StepSizeRatioBounds` `{1/8, 4}`). The pairs and thresholds come
from the work-precision sweep in `benchmarks/ndsolve/rk` (README, "Automatic"): at each goal, the
pair that spends the fewest evaluations for the error it reaches.

| result built from | `PrecisionGoal` < threshold | ≥ threshold |
|---|---|---|
| Taylor node derivatives (RHS in the tape vocabulary; the usual case) | Verner 6(5), below 4 | Verner 9(8), safety factor 0.8, from 4 |
| `InterpolationOrder -> All` | Dormand–Prince 5(4), below 6 | DOP853, from 6 |
| cubic Hermite (delay equations, complex systems, RHS outside the tape, `InterpolationOrder <= 3`) | Dormand–Prince 5(4) | Dormand–Prince 5(4) |

- **Defaults.** `PrecisionGoal` 8 and `AccuracyGoal -> MachinePrecision` select Verner 9(8).
- **Order reported.** `` NDSolve`ExplicitStatistics[] `` gives the order chosen as `"DifferenceOrder"`.
- **The old default.** It is still available as `Method -> "DOPRI5"`.
- **Against the old default.** At the default goal, Automatic takes 3-5x fewer steps and 1.1-1.9x
  fewer evaluations, with errors 12-720x smaller. At goal 13 it takes 4-6x fewer evaluations.
  - Arenstorf orbit at goal 10: 794 steps and 4777 evaluations before, 152 steps and 2733
    evaluations now.
- **Events.** A pair with no continuous extension (the Verner pairs) locates an event by
  re-stepping from the step's start. That is exact to the pair's order.

**Node derivatives of high-order methods.** A method of order 6 or more stores five Taylor
derivatives at each node of its result, giving degree-11 Hermite pieces. Methods below order 6
store three (degree 7). This costs no evaluations. With three, the long steps of an order-9 pair
lost up to 50x between the nodes: on y' = y cos t at goal 8, the error was 9.2e-7 between nodes
and 1.7e-8 at them. With five, it is 1.7e-8 everywhere. This applies to the named pairs too
(DOP853, Verner 6-9, Extrapolation).

**Starting step.** Hairer's estimate scales by the initial state. A component that starts at 0
under the default machine-precision AccuracyGoal can push the estimate below the rounding floor
of t. The explicit driver now starts from that floor instead of stopping with `NDSolve::ndsz` at
t = 0, which happened with every pair, for example on the Arenstorf orbit at `PrecisionGoal -> 3`.

### Stiff and multistep methods

Every method below runs in one time loop (`src/numerical_calculus/ndsolve_stiff_driver.c`)
that owns both integration directions, `MaxSteps`, `WhenEvent` (located through each
method's own dense output), `StepMonitor`, the solution table and method switching. Work
counts of the last machine-precision solve are available from
``Internal`NDSolveStatistics[]`` (steps, rejected steps, RHS / Jacobian evaluations, LU
factorisations, linear solves, Newton iterations, method switches, Jacobian kind).

| `Method ->` | Algorithm | Sub-options |
|---|---|---|
| `"ImplicitRungeKutta"` | Implicit Runge–Kutta of any order: Gauss, RadauIA, RadauIIA, LobattoIIIA/B/C | `"Coefficients"` (default `"ImplicitRungeKuttaGaussCoefficients"`), `"DifferenceOrder"` (default 10; 5 for RadauIIA), `"ImplicitSolver" -> "Newton" \| "FixedPoint"`, `"NewtonTolerance"`, `"MaxIterations"` |
| `"Radau"` | RadauIIA, 3 stages, order 5 (RADAU5 / scipy Radau) | as `"ImplicitRungeKutta"` |
| `"BackwardEuler"`, `"ImplicitMidpoint"`, `"ImplicitTrapezoid"` | the one-stage RadauIIA, one-stage Gauss and two-stage LobattoIIIA methods, adaptive | |
| `"BDF"` | variable-order (1–5) BDF, quasi-constant step with interpolated history (ode15s / scipy BDF design) | `"MaxDifferenceOrder"` (5), `"NDF" -> True` (numerical differentiation formulas, = scipy's BDF) |
| `"NDF"` | `{"BDF", "NDF" -> True}` | |
| `"Adams"` | variable-order (1–12) Adams–Moulton in variable-coefficient Nordsieck form (CVODE/VODE), functional iteration | `"MaxDifferenceOrder"` (12) |
| `"VODE"`, `"ZVODE"` | variable-coefficient Nordsieck BDF (orders 1–5, modified Newton) or Adams (scipy `ode` `vode`/`zvode`); a complex system runs in its real form | `"Method" -> "BDF"` (default) \| `"Adams"`, `"MaxDifferenceOrder"` |
| `"LSODA"`, `"odeint"` | Petzold's LSODA: LSODE Nordsieck Adams (1–12) ↔ BDF (1–5) with automatic stiffness switching | `"MaxDifferenceOrder"`, `"MaxStiffDifferenceOrder"` |
| `"StiffnessSwitching"` | explicit Runge–Kutta (DOPRI5) ↔ stiff method, switching on a stability-limited step and back | `Method -> {nonstiff, stiff}`; stiff one of `"BDF"` (default), `"Radau"`, `"ImplicitRungeKutta"`, `"Extrapolation"`, a linearly implicit method |
| `"LinearlyImplicitEuler"`, `"LinearlyImplicitMidpoint"`, `"LinearlyImplicitModifiedMidpoint"` | linearly implicit (Rosenbrock-type) base methods: one LU per step, no Newton; alone, at their own order with a step-doubling estimate | `"StabilityTest"` (True) |
| `{"Extrapolation", Method -> "LinearlyImplicit…"}` | extrapolation of the linearly implicit methods: SEULEX (Euler, harmonic sequence) and SODEX (Bader–Deuflhard midpoint, sequence 2, 6, 10, 14, 22, …), Hairer's order/step control | `"MaxDifferenceOrder"` (columns), `"StabilityTest"` |

**Jacobian.** The structural sparsity of df/dy is read off the reduced right-hand sides.
Each structural non-zero is differentiated symbolically and compiled (constant entries need
no program); a system whose pattern is narrow (the method of lines) is stored and factored
as a band. Beyond 1500 structural non-zeros, or when an entry cannot be differentiated or
compiled, the Jacobian is formed by band-coloured forward differences (or the shared
CPR-coloured differences) over the compiled right-hand side. A compiled linear operator
supplies its constant matrix.

**Linear algebra and reuse.** Iteration matrices are (a + i b) I − J, factored by LAPACK
(dgetrf/dgbtrf, zgetrf/zgbtrf) when present, an in-house partial-pivoting LU otherwise. An
implicit Runge–Kutta method is decoupled through the eigen-decomposition of A⁻¹ (cached per
family and stage count): one real LU per real eigenvalue, one complex LU per conjugate pair.
Factors are kept while the step is unchanged and Jacobians while Newton converges (Radau:
refreshed only when the convergence rate exceeds 10⁻³; BDF: only when Newton fails with an
old one; Nordsieck engines: every 20 steps or on failure, LU while h l₀ changes < 30 %). So
LU factorisations and Jacobians are far fewer than steps.

**Error control.** Implicit Runge–Kutta: the embedded estimate g₀ h f(y₀) + Σ eⱼ h Fⱼ
filtered through (I − h g₀ J)⁻¹ (RADAU5's filter, same factor as the Newton iteration),
recomputed with f(y₀ + err) after a rejection; Gustafsson's predictive controller. BDF:
error constant × the corrector difference, order chosen from orders q−1, q, q+1 every
q + 1 steps. Nordsieck engines: LSODE / CVODE tests.

**Automatic.** At machine precision the default method is `ExplicitRungeKutta`, with the pair
the precision goal calls for (below), and a stiffness watchdog. A nonlinear power iteration
estimates the spectral radius ρ of df/dy, at the cost of one extra RHS evaluation per check. It
checks every step for the first 40 steps, then every 4th step. When h ρ exceeds the explicit
stability boundary on the last 8 checks, the rest of the interval is handed to BDF. Non-stiff
problems never switch. Robertson, Van der Pol with μ = 10⁶, HIRES, Oregonator and E5 switch
within a few dozen steps.

**Dense output.** A solution computed (even in part) by a stiff method is interpolated by
cubic Hermite polynomials through the nodes: the Taylor node derivatives used for non-stiff
solutions are amplified by the stiff eigenvalues and are not used.

**Exact coefficient tables.** ``NDSolve`ImplicitRungeKuttaGaussCoefficients[p, prec]`` and
the five other families (`…RadauIACoefficients`, `…RadauIIACoefficients`,
`…LobattoIIIACoefficients`, `…LobattoIIIBCoefficients`, `…LobattoIIICCoefficients`) give
`{A, b, c}` for the member of order p (s = ⌈p/2⌉ stages for Gauss and Radau, ⌈p/2⌉ + 1 for
Lobatto, as the reference): exact for `prec = Infinity` (rationals and radicals, `Root`
objects where the node polynomial is not solvable), machine numbers for
`MachinePrecision`, prec-digit numbers otherwise (nodes by Newton's method on the Legendre
combination at the working precision, conditions B(s), C(s) / D(s) solved at that
precision).

### Problems with their own numerics (method of lines, finite elements)
The vectorised method of lines and the finite-element time integration hand NDSolve
their own right-hand side and their own sparse Jacobian. Every time integrator applies
to them, the stiff family included (BDF, NDF, Radau, ImplicitRungeKutta in every
family, LSODA, VODE, Adams, the linearly implicit methods, StiffnessSwitching), with
its own step control and its own Jacobian and LU reuse. The classic implicit steppers
that used to stand in for these problems are gone.

The iteration matrix is factored according to its pattern:

- **Narrow pattern** (a 1-D grid with Dirichlet, Neumann or Robin ends): a band LU.
- **Wider pattern** (a periodic grid, a 2-D grid, a mesh): a sparse factor.
  - A symmetric positive definite matrix whose unknowns lie in the plane (finite
    elements at a real shift) gets the nested-dissection Cholesky.
  - Otherwise UMFPACK, when it is linked.
  - Otherwise a band LU after a reverse Cuthill-McKee renumbering.
- **Real and complex shifts** are both supported, so Radau and the implicit Runge-Kutta
  families run on these problems.

**Finite elements** are given in mass-matrix form, B y' = g(t, y), and the matrix
factored is a B - dg/dy. The dense M^-1 K is never formed.

- **First order**, m1 M U' + K U = F: B = m1 M.
- **Second order**: y = (U, V), B = diag(I, m2 M). The integrators factor the Schur
  complement on V, a^2 m2 M + a m1 M + K. This matrix is half the size, and symmetric
  positive definite at a real shift.
- **Internal`NDSolveStatistics[]** reports "Jacobian" -> "Sparse" for the method of
  lines and "SparseMass" for finite elements.

**Defaults:**

- **A MethodOfLines spec without an inner Method.** Method -> {"MethodOfLines",
  "SpatialDiscretization" -> ...} with no inner Method is Automatic, and the stiffness
  watchdog is armed.

- **AccuracyGoal.** For a PDE (the method of lines and finite elements), AccuracyGoal ->
  Automatic is WorkingPrecision/2, the reference's Automatic. It is not the
  machine-precision floor that the ODE front end uses by default.
  - **Why.** A grid function has components at rounding level: the tails of a soliton,
    a decayed mode. An absolute floor of 1e-16 demands relative accuracy on that noise.
    KdV on 1537 points took 8615 Radau steps for the answer that 252 steps give.
  - **The spatial grid** is still chosen with the front end's goals, so the grid is the
    same as before.
- **Time integrator.** The method of lines keeps its choice of time integrator: BDF for
  a parabolic problem, and Automatic (explicit, with the stiffness watchdog) otherwise.
  Finite elements default to BDF at first order and to the explicit default at second
  order.

### Automatic: the stiffness watchdog (addition)
**The eigenvalue estimate.** The watchdog estimates the dominant eigenvalue from two
consecutive power-iteration checks. The fit J^2 v0 = alpha J v0 + beta v0 is the
characteristic polynomial of the dominant mode or modes: a complex pair has |lambda| =
sqrt(-beta) and Re lambda = alpha/2. Unlike the Rayleigh quotient, this estimate holds
for a non-normal Jacobian; for example, u'' = -w^2 u has J = [[0, 1], [-w^2, 0]].

**When a step counts as stiff.** A step is stability-limited in any of three cases:

- h|lambda| exceeds the real-axis boundary, about 3.
- A real decaying mode is far past its decay time: h|lambda| > 1.5 with Re lambda <
  -|lambda|/2.
- **(New)** The dominant mode lies near the imaginary axis (|Re lambda| < |lambda|/2),
  h|lambda| > 0.25, and the mode is much faster than the solution moves: |lambda| >
  50 |f|/|y|.
  - This is the case of dispersive semi-discretisations (KdV's u_xxx) and of
    oscillatory modes that are never excited.
  - The explicit pairs are stable only to h|lambda| ~ 1 on the imaginary axis; for
    Dormand-Prince 5(4), |R(iy)| > 1 past y ~ 0.95.
  - A plain oscillator, where |lambda| ~ |f|/|y|, is never flagged.

**The stiff method.** When the watchdog fires, it hands over to Radau if the dominant
spectrum is oscillatory (Radau is A-stable; BDF of order 3 to 5 is unstable near the
imaginary axis), and to BDF otherwise. Internal`NDSolveStatistics[] reports "Method" ->
"Automatic/Radau" or "Automatic/BDF". StiffnessSwitching with its default stiff method
makes the same choice at its switch.

**Examples:**

- **KdV, the dispersive case.** u_t + 6 u u_x + u_xxx = 0, u(0, x) = 2 Sech[x]^2,
  periodic on [-15, 15], at default settings. It switches to Radau after a few dozen
  explicit steps and finishes in about 260 steps in total (0.36 s). Before, it ran
  441,595 explicit steps without finishing in 120 s.
  - The answer, u(1, 2) = 0.1413018, matches the exact 2 Sech[-2]^2 = 0.1413016.
  - The reference's default answer is 0.1417811. Its grid has 441 points against
    Mathilda's 1537, and the reference's Automatic for this problem is LSODA (731
    steps).
- **The stiff oscillator.** u'' + 10^6 u = Cos[t], started on the slow solution, switches
  to Radau. Before, it took 247,923 explicit steps.

### Explicit methods (machine precision)

All explicit one-step methods share one driver (`src/numerical_calculus/ndsolve_rk.c`):
error-controlled steps on the WRMS norm of the embedded estimate, scaled by
`10^-AccuracyGoal + 10^-PrecisionGoal |y|` (the larger of |y| at the two ends of the
step, as scipy does); a PI controller, `fac = s err^(-k1/(q+1)) err_prev^(k2/(q+1))`,
clamped to `StepSizeRatioBounds` (default `{1/8, 4}`, no growth right after a rejection). The
scipy names `RK23`, `RK45` and `DOP853` use scipy's bounds `[0.2, 10]`, so their steps match
scipy's. `DOPRI5` keeps the historical `[0.2, 5]` of the old Automatic default.
`MaxSteps` counts accepted steps; `MaxStepSize`, `MaxStepFraction` (1/10 of the interval)
and `StartingStepSize` as for every method. The step lands exactly on the interval end.
`StepMonitor` is evaluated with `t` and the solution (`y[t]`, `y'[t]`, ...) bound to the
accepted step.

| Method | What it is |
|---|---|
| `"ExplicitRungeKutta"` | embedded pairs by `"DifferenceOrder"`: 1 Euler with the Heun estimate, 2 Heun-Euler 2(1), 3 Bogacki-Shampine 3(2) (scipy `RK23`), 4 a 4(3) pair, 5 Dormand-Prince 5(4) (scipy `RK45`), 6 Verner 6(5), 7 Verner 7(6), 8 Hairer's DOP853 8(5,3) (scipy `DOP853`), 9 Verner 9(8). `Automatic`: chosen from the precision goal as the reference does (4 up to `PrecisionGoal` 5, 7 at 6-7, 9 from the default 8 up) |
| `"RK23"`, `"RK45"` / `"Dopri5"` / `"DOPRI5"`, `"DOP853"` / `"Dop853"` | the same pairs under scipy's and the `ode` class's names (Mathilda extensions) |
| `"ExplicitEuler"`, `"ExplicitMidpoint"`, `"ExplicitModifiedMidpoint"`, `"RK4"` | fixed-step maps (Gragg's modified midpoint with its smoothing step: 3 evaluations a step). With `StartingStepSize -> h` they take exactly that step; without one they are made adaptive by step doubling (Mathilda extension; the reference takes a heuristic constant step) |
| `"Extrapolation"` | Gragg-Bulirsch-Stoer extrapolation with ODEX order and step control. `Method ->` `"ExplicitModifiedMidpoint"` (default; extrapolation in h^2), `"ExplicitEuler"`, `"ExplicitMidpoint"` or any fixed-step map (in h). `"ExtrapolationSequence" ->` `Automatic` (2, 4, 6, ... for the midpoint rule; 1, 2, 3, ... otherwise), `"Harmonic"`, `"Romberg"`, `"Bulirsch"`, or an increasing list (even for the midpoint rule; `NDSolve::exseq` otherwise). `"MaxDifferenceOrder"`, `"MinDifferenceOrder"`, `"StartingDifferenceOrder"`, `"StepSizeRatioBounds"`, `"StepSizeSafetyFactors"`. The linearly implicit sub-methods belong to the stiff integrators |
| `"DoubleStep"` | Richardson step doubling of a fixed-step `Method` (required: `NDSolve::nosubmtd`); `"LocalExtrapolation" -> True` (default) propagates the extrapolated value |
| `"Projection"` | after every step of `Method` (default `"ExplicitRungeKutta"`) the state is projected orthogonally onto `{g(y) = g(y0)}` for `"Invariants" -> {g1, ...}` (simplified Newton on `G G^T`, G the invariants' gradient; compiled); `"MaxIterations"` |
| `"OrthogonalProjection"` | after every step the `"Dimensions" -> {n, p}` matrix solution is replaced by its polar factor (the nearest matrix with orthonormal columns; Newton-Schulz) |
| `"SymplecticPartitionedRungeKutta"` | for separable Hamiltonians, `"PositionVariables" -> {q1[t], ...}` (default: the functions of second-order equations). `"DifferenceOrder"` 1 (symplectic Euler), 2 (Störmer-Verlet), 3 (Ruth), 4, 6, 8, 10 (symmetric compositions of Störmer-Verlet with 5, 11, 19 and 35 stages); the reference's coefficient tables, kick first. Constant step: `StartingStepSize`, else `tol^(1/(p+1))`. `Automatic` order from the precision goal (8 at the default) |
| `"Composition"` | `Method -> {m1, ...}`; one sub-method raised to `"DifferenceOrder"` 4, 6, 8, 10 by a symmetric composition (it must be symmetric of order 2: `{"SymplecticPartitionedRungeKutta", "DifferenceOrder" -> 2}`; `NDSolve::cord` otherwise), or `"Coefficients" -> {g1, ...}` (or a function f[p, prec]) step fractions |
| `"Splitting"` | `"Equations" -> {eqs1, eqs2, ...}` (each a list `u'[t] == rhs_k` of the pieces of the vector field; a component a piece omits does not move), `Method -> {m1, m2, ...}` one per piece. Two pieces: Lie (1, 1); three (A B A): Strang (1/2, 1, 1/2), raised to `"DifferenceOrder"` 4.. by composition; or `"Coefficients"` |
| `"LocallyExact"` | the exact flow of the system linearised at the step start, `y + h phi1(h J) f` (an exact compiled Jacobian, exp of the bordered matrix); exact on linear constant-coefficient systems |

Sub-options of `"ExplicitRungeKutta"`: `"DifferenceOrder"`, `"EmbeddedDifferenceOrder"`
(the pair's own; for DOP853 also 5), `"StepSizeControlParameters" -> {k1, k2}` (default
`{1, 0}`, the elementary controller), `"StepSizeRatioBounds" -> {rmin, rmax}`,
`"StepSizeSafetyFactors" -> {s1, s2}` (s1 is the safety factor, default 9/10),
`"StiffnessTest" -> True` (Hairer's test: h|lambda| estimated from the last two stages at
c = 1; after 15 steps beyond the pair's real stability boundary the integration stops with
`NDSolve::ndstf`; `Automatic` is off), and `"Coefficients" -> f`, where
`f[p, MachinePrecision]` gives `{A, b, c, e}` in the layout of
``NDSolve`EmbeddedExplicitRungeKuttaCoefficients[p, prec]`` (A by rows 2..s, c from c2,
e = b - bhat). An unknown sub-option is `NDSolve::moptx`, and the call stays unevaluated.

**Dense output.** RK23, RK45 and DOP853 carry their own continuous extensions (cubic,
Shampine's quartic, Hairer's degree 7 from three extra stages). `WhenEvent` reads the event
time off them. With `InterpolationOrder -> All`, or when the right-hand side is outside the
Taylor tape's vocabulary (so the result would otherwise be a cubic Hermite interpolant),
each step adds an interior node from them.

**Coefficients.** ``NDSolve`EmbeddedExplicitRungeKuttaCoefficients[p, Infinity]`` gives the
pair exactly (rationals; `Sqrt[6]` in the Verner 9(8) nodes), and `MachinePrecision` gives
machine numbers. Every pair except DOP853, whose coefficients exist only in decimals, is
stored exactly in `src/numerical_calculus/ndsolve_rk_tableau.c`. That file is generated by
`benchmarks/ndsolve/rk/gen/gen.py`, which checks every Butcher order condition (and the
embedded order's) in exact arithmetic first.

``NDSolve`ExplicitStatistics[]`` gives the accepted steps, rejected steps and
right-hand-side evaluations of the last explicit run (a Mathilda extension). It also gives
`"RightHandSide"`, which says how the right-hand side was evaluated:
- `"Compiled"`: `Compile[]` programs;
- `"LinearOperator"`: a constant-coefficient system of 32 or more equations, by one
  banded BLAS product;
- `"Interpreted"`: the evaluator (an `EvaluationMonitor`, or a construct the compiler
  lacks).

**Against scipy.** At the same tolerance the same pair takes the same steps: on the harmonic
oscillator over [0, 10] at rtol = atol = 1e-8, RK23 takes 1136 steps (scipy 1136), RK45 94
(94) and DOP853 17 (17), with the same end-point errors. On the Arenstorf orbit DOP853 takes
106 (106). Each step is 10-100 times cheaper, because the RHS is compiled.

### Beyond / unlike the reference's NDSolve

Supported: ODE initial-value problems — scalar, systems, and higher-order,
including **complex-valued** ODEs (via realification: each complex unknown is
split into interleaved Re/Im real unknowns and the solution recombines to
`u -> Function[{x}, ifRe[x] + I ifIm[x]]`, integrated at machine precision) and
initial conditions posed at an **interior** point `x0 != xmin` (the driver
integrates both forward to `xmax` and backward to `xmin`) — plus 1-D and 2-D
evolution PDEs by the method of lines (above), at machine (PDEs) or arbitrary
(ODEs) precision, and ODE boundary-value problems by shooting (above). Event location is
`WhenEvent` (above). Not yet handled (deferred, with the `NdProblem`/`NdStepper`
seams in place): DAEs, and the controller methods (`"Projection"`, `"Splitting"`,
`"Composition"`, `"Extrapolation"`, symplectic integrators).
`"StiffnessSwitching"` currently maps to `"BDF"`. BDF is adaptive variable-step
variable-order (1–5); Adams is adaptive variable-step but capped at order 2. When
`MaxSteps` is exhausted the partial `InterpolatingFunction` is returned with an
`NDSolve::mxst` warning; querying it beyond the reached domain additionally emits
`InterpolatingFunction::dmval` (extrapolation), as in the reference.
- `Method -> "Collocation"` is scipy's `solve_bvp` (the reference has no such method name).
- `Method -> "IDA"` also solves an explicit ODE.
- Automatic two-point BVPs use collocation, where the reference uses Chasing or Shooting.
- For scipy's `solve_ivp` features:
  - events with `terminal` are `"StopIntegration"`;
  - events with `direction` are the inequality forms (`e > 0` for +1, `e < 0` for −1) or EventLocator's `"Direction"`;
  - `dense_output` is the InterpolatingFunction, which evaluates 1e6 packed points in 0.32 s (scipy 0.41 s, the reference 3.5 s);
  - `t_eval` is the InterpolatingFunction applied to a packed vector of times.
- scipy names accepted as methods: `"Radau"`, `"NDF"`, `"VODE"`, `"ZVODE"`, `"odeint"`
  (and `"BDF"`, `"LSODA"`, which the reference also has).
- `"LobattoIIIA"` and `"LobattoIIIB"` coefficients work (the reference refuses them for
  `"ImplicitRungeKutta"` with `NDSolve`ImplicitRungeKutta::cmsing`): the Newton iteration
  runs on the invertible implicit block of A, the explicit stage is evaluated directly.
- `"ImplicitRungeKutta"` default order is 10 (Gauss, 5 stages); the reference's `Automatic`
  order is not documented.
- `"BackwardEuler"`, `"ImplicitMidpoint"`, `"ImplicitTrapezoid"` are adaptive (embedded
  filtered estimate); the reference has no top-level methods of these names.
- `"StiffnessSwitching"`'s non-stiff side is the explicit Runge–Kutta pair and its default
  stiff side BDF (the reference pairs explicit and linearly implicit extrapolation).
- ``Internal`NDSolveStatistics[]`` has no reference counterpart.
- `Method -> "Taylor"`: an arbitrary-order Taylor-series integrator with exact node
  derivatives. The reference has no such method. Mathilda uses it as its Automatic
  high-precision method.
- The scipy names `"RK23"`, `"RK45"`, `"Dopri5"`, `"DOP853"`, `"Dop853"`, `"Radau"`,
  `"LSODA"`, `"VODE"` and `"NDF"` are accepted at arbitrary precision, as above.
- At arbitrary precision `"DOP853"` is the exact Fehlberg 8(7) pair, not Hairer's 8(5,3).
- At arbitrary precision `"SymplecticPartitionedRungeKutta"` uses triple-jump compositions
  of Stormer-Verlet, not the reference's tabulated coefficient sets. They are exact at
  every precision and available at every even order.
- At arbitrary precision `"ExplicitRungeKutta"` defaults to order 8. The reference uses a
  9(8) pair, which has no exact table here.
- scipy names `"RK23"`, `"RK45"`, `"DOP853"` and the `ode` class's `"Dopri5"`, `"Dop853"`.
- ExplicitRungeKutta orders 3, 5 and 8 are Bogacki-Shampine, Dormand-Prince and DOP853, so
  step counts match scipy's. The reference uses its own 3(2) pair with radical coefficients,
  a Bogacki-Shampine 5(4), and a Verner 8(7). `DifferenceOrder -> 1` is accepted (the
  reference: `NDSolve::cstruct`).
- `StiffnessTest` `Automatic` is off. The reference's test stops the Arenstorf orbit at
  tolerance 1e-4 as "stiff".
- Fixed-step maps without `StartingStepSize` are error-controlled by step doubling.
- `"ExtrapolationSequence"` also accepts `"Harmonic"`, `"Romberg"` and `"Bulirsch"`.
- `Composition` and `Splitting` accept a numeric list of step fractions as `"Coefficients"`.
- The reference's Automatic at machine precision is LSODA (Adams / BDF). `NDSolve`ProcessEquations` and the state's
  `"MethodData"` show `NDSolve`LSODA`, with an Adams order of 3 at goal 3 rising to 8 at goal 10. Mathilda's Automatic is
  an explicit Runge–Kutta pair chosen by the goal, with a stiffness watchdog that switches to BDF. On the non-stiff
  benchmark set at the same goals, it is 10-1000x more accurate than the reference's Automatic. It spends more
  evaluations at loose goals and fewer at tight ones.
- **Discontinuity processing** also freezes `Abs`, `Max`, `Min`, `Clip` and `Ramp` (the reference
  leaves them in the right-hand side: they are continuous, only their derivative switches), so the
  integrator keeps its order across their kinks; and a branch undefined beyond its surface keeps
  the live choice instead of being continued (the reference gives `y[3] = 0.25` for
  `y' == If[y > 0, -Sqrt[y], 0], y[0] == 1`; the solution is 0). `NDSolve`DiscontinuityStatistics[]`
  is a Mathilda extension.
- **KdV accuracy.** On the default KdV, Mathilda's answer is exact to 2e-7 and the
  reference's is off by 4.8e-4, because the automatic spatial grids differ (1537 points
  against 441).
- **BDF on dispersive problems.** BDF (like scipy's BDF) needs very small steps here:
  KdV at 441 points takes 19,758 steps, against scipy's 24,199. Radau takes 271 steps,
  against scipy's 272. Under Automatic, the watchdog chooses Radau for such problems.

### Examples

```mathematica
In[1]:= sol = NDSolve[{y'[x] == -y[x], y[0] == 1}, y, {x, 0, 5}];
        y[1] /. sol
Out[1]= {0.367879}                          (* = E^-1 *)

In[2]:= NDSolve[{y''[x] + y[x] == 0, y[0] == 1, y'[0] == 0}, y, {x, 0, 6}];
        y[3.0] /. %                          (* = Cos[3] *)
Out[2]= {-0.989992}

In[3]:= NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0},
                {x, y}, {t, 0, 6}]           (* circle: {Cos t, -Sin t} *)

In[4]:= NDSolve[{y'[x] == -1000 (y[x] - Cos[x]) - Sin[x], y[0] == 1},
                y, {x, 0, 3}, Method -> "BackwardEuler"]     (* stiff *)

In[5]:= NDSolve[{y'[x] == y[x], y[0] == 1}, y, {x, 0, 1},
                WorkingPrecision -> 30, PrecisionGoal -> 22, MaxSteps -> 200000]

In[6]:= (* heat equation u_t = u_xx, Dirichlet, method of lines *)
        sol = NDSolve[{D[u[t, x], t] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x],
                       u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 0.05}, {x, 0, 1},
                      Method -> "BDF"];
        u[0.05, 0.5] /. sol                 (* ~ E^(-Pi^2 0.05) Sin[Pi/2] *)
Out[6]= {0.612973}

In[7]:= (* wave equation u_tt = u_xx (default adaptive DOPRI5) *)
        NDSolve[{D[u[t, x], {t, 2}] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x],
                 Derivative[1, 0][u][0, x] == 0, u[t, 0] == 0, u[t, 1] == 0},
                u, {t, 0, 0.5}, {x, 0, 1}]
```

**Wave 5 (2026-11).** Exhausting `MaxSteps` is `NDSolve::mxst` (with the point reached); a non-numeric endpoint is `::ndnl`, a non-numeric initial value `::ndinnt`; `::ndsz` names the point. An end that a fixed step or an event restart leaves an ulp short of the endpoint is snapped onto it, so `u[xmax]` does not extrapolate.

## NDSolveValue

`NDSolveValue[eqns, expr, {x, xmin, xmax}, opts]` solves the differential
equations as `NDSolve` does and gives `expr` with the solution substituted.
The unknowns are every function the equations differentiate
(`Derivative[...][u][...]`, in order of appearance; `WhenEvent` items are not
equations), so `expr` may be the function itself or any expression in it:

```mathematica
In[1]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}]
Out[1]= 2.71828
In[2]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y, {x, 0, 1}]     (* InterpolatingFunction *)
In[3]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, {y[1], y'[1]}, {x, 0, 1}]
Out[3]= {2.71828, 2.71828}
```

Every `NDSolve` form is accepted — systems, boundary-value problems, `WhenEvent`
(`NDSolveValue[{..., WhenEvent[y[t] == 2, "StopIntegration"]}, y["Domain"], ...]`),
PDE ranges `{t, ...}, {x, ...}`, and all `NDSolve` options (`Options[NDSolveValue]`
is `Options[NDSolve]`). When `NDSolve` stays unevaluated so does `NDSolveValue`;
equations with no derivative at all are `NDSolveValue::dvnf`. Attributes:
`Protected`.

**Wave 5 (2026-11).** Diagnostics of the underlying solve are issued under `NDSolveValue`.

## Finite elements: NDEigenvalues, NDEigensystem, NDSolve over a region

Elliptic problems on a planar region are solved by the **finite element
method** (`src/numerical_calculus/fem.c`, `fem_mesh.c`, `fem_chol.c`):

```mathematica
NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]},
              u[x, y], {x, y} ∈ reg, n]               (* the n smallest eigenvalues *)
NDEigensystem[{op, DirichletCondition[...]}, u[x, y], {x, y} ∈ reg, n]
                                                     (* {{λ1, ..., λn}, {f1, ..., fn}} *)
NDSolve[{op == f + NeumannValue[g, pred], DirichletCondition[u[x, y] == h, pred]},
        u, {x, y} ∈ reg, opts]                        (* {{u -> InterpolatingFunction[...]}} *)
```

**Operator.** Any linear second-order operator
`op u = -∇·(c ∇u) + b·∇u + d u` with a constant positive definite `c` (from the
coefficients of `u_xx`, `u_xy`, `u_yy`) and `b`, `d`, the source `f` arbitrary
functions of `x`, `y`: `-Laplacian[u[x, y], {x, y}] + V[x, y] u[x, y]`,
`-Laplacian[u] + D[u[x, y], x]`, ... `Laplacian[u[x, y], {x, y}] == f` is read as
`-Laplacian[u] == -f`. A nonlinear equation, a variable second-order
coefficient, or a NeumannValue in an eigenvalue operator stays unevaluated with
`::femfail` naming the reason.

**Regions.** `Rectangle`, `Polygon` (convex or not; a closing repeat of the
first vertex is ignored), `Triangle`, `Disk[c, r]` and its sectors
`Disk[c, r, {θ1, θ2}]`, `Annulus[c, {r1, r2}]` and annular sectors. Curved
boundaries are resolved exactly: the midside nodes of boundary edges lie on the
circle (isoparametric quadratic elements).

**Boundary conditions.** `DirichletCondition[u[x, y] == h, pred]` fixes `u` at
every boundary **node** where `pred` (a function of `x`, `y`; `True` for the
whole boundary) holds, **and at the end vertices of every boundary edge whose
midside node satisfies it** — the condition holds on the closure of the boundary
part, so a strict predicate such as `y < b - 10^-9` (every side but `y = b`) still
fixes the corners `(0, b)`, `(1, b)` of the Dirichlet sides. Fixing only the nodes
where `pred` holds left those corners free, a sliver of natural boundary on each
Dirichlet side that cost the SIAM holdout problems hd14.6/hd14.10 all but 2–3
digits. Several conditions may be given; the first true one wins (nodes first,
then edge closures in the order the conditions are given).
`NeumannValue[g, pred]` in the equation contributes the boundary flux
`n·(c ∇u) = g` on the boundary edges whose midpoint satisfies `pred`; `g` may be
linear in `u` (a Robin condition, `NeumannValue[2 - u[x, y], x == 1]`). Every
other boundary edge has the natural zero-flux condition, so an operator with no
`DirichletCondition` at all gives the Neumann spectrum (`0, π², π², ...` on the
unit square). An eigenvalue problem needs homogeneous Dirichlet values.

**Mesh.** Delaunay refinement (Ruppert's algorithm with concentric-shell
segment splitting): the boundary vertices are triangulated, boundary segments
split until every one is a mesh edge with an empty diametral circle (arcs at
their mid-angle), and triangles larger than the cell measure or with a
circumradius/shortest-edge ratio above √2 (every angle ≥ 20.7°) refined at their
circumcentres. The largest triangle area is `MaxCellMeasure`, given as
`Method -> {"PDEDiscretization" -> {"FiniteElement", {"MeshOptions" -> {"MaxCellMeasure" -> a}}}}`
(the reference's form for `NDEigensystem`) or
`Method -> {"FiniteElement", "MeshOptions" -> {"MaxCellMeasure" -> a}}` (its
`NDSolve` form); either is found anywhere in the options, as is
`"MaxBoundaryCellMeasure"` (the longest boundary edge). The default is
`area/1500`. **Singular corners are graded**: at a re-entrant corner (interior
angle `ω > π`, solution `~ r^(π/ω)`) and at a corner where a Dirichlet edge meets
a natural one (`~ r^(π/(2ω))`), the area limit falls as `(r/R)^(2 - λ)` within the
shorter adjacent edge `R` (half of it at a mixed corner), keeping the angle bound,
which restores the `h^4` eigenvalue rate of a smooth
problem (an L-shape's `λ1` converges as `h^(4/3)` on a uniform mesh: 2e-6 against
4e-3 at `MaxCellMeasure -> 1/1000`).

**Discretization and solvers.** Quadratic (P2) Lagrange triangles; the
stiffness, mass and load integrals by the degree-6, 12-point Dunavant rule (the
fields `b`, `d`, `f` are evaluated at all quadrature points in one batch,
compiled when possible), boundary terms by 5-point Gauss–Legendre. A symmetric
system is factored by a sparse Cholesky with a geometric **nested-dissection**
ordering (`fem_chol.c`: `nnz(L) = O(n log n)`, `O(n^1.5)` work — 10^5 unknowns in
about a second without SuiteSparse); a nonsymmetric one (advection) by the
sparse LU of `SparseArray` linear algebra. Eigenvalues: shift-and-invert Krylov
iteration (ARPACK or the native Krylov–Schur) on `(K - σM)⁻¹M` with `σ = 0`
(`σ < 0` when no node is fixed), each eigenvalue then refined as the Rayleigh
quotient `x·K·x / x·M·x`; returned in increasing order.

**Richardson extrapolation of the eigenvalues.** `NDEigenvalues` and
`NDEigensystem` solve on a hierarchy of three nested meshes — a Delaunay mesh of
cell measure `16a` and its two uniform refinements (every quadratic triangle split
into four through its six nodes, the new midside nodes by the parent's quadratic
map, on a curved side on the circle through the side's three nodes;
`fem_mesh_refine`), the finest of measure `a` (`MaxCellMeasure`, by default
`area/6000`) — and Romberg-extrapolate each eigenvalue on the error exponents 4
and 5. Measured on the square, the error ratios of successive levels are 15.25,
15.63, 15.82 → 16 (the `h⁵` term halving), and the table takes `λ₁` from 5e-7 to
3e-12 relative at `MaxCellMeasure -> 2·10⁻⁴`. Conforming nested spaces give
`λ_coarse ≥ λ_fine ≥ λ` index by index (min-max), so the sorted lists pair; only
the finest levels whose values decrease, each within 5% of the next, enter the
table, and an eigenvalue without such a pair keeps its finest value. At a
singular corner (`C h^p`, `p < 4`) the table still shrinks the error. A boundary
with many short sides (the Koch prefractal) forces the coarse mesh far below the
requested size, and there the eigenvalue is not in the asymptotic range either
(the error is set by re-entrant corners at every scale): a coarse mesh with more
than 8× the elements its cell measure asks for (a graded L-shape has 2×, Koch
level 5 84×) gives way to the plain mesh of the requested size, unextrapolated —
the extrapolated hierarchy had cost Koch level 5 6× the time (16 s) for no digit.
Otherwise the refinements are cut so the finest level stays within 4× the
elements of a plain mesh. The eigenfunctions are those of the finest level.
`Method -> {"FiniteElement", "Extrapolation" -> False}` solves on one Delaunay mesh
of the requested size (default `area/1500`), as before.

**Results.** Eigenfunctions are normalized to unit `L²` norm with a positive
mean; `NDEigensystem[..., u[x, y], ...]` gives `InterpolatingFunction[...][x, y]`,
`NDEigensystem[..., u, ...]` the function objects. The `InterpolatingFunction`
of a mesh, `InterpolatingFunction[domain, NDSolve`FEM`MeshFunction[mesh, values]]`,
evaluates by locating the point in its triangle (a bucket grid over the elements,
the isoparametric map inverted by Newton's method on curved elements; a Newton
that has not converged — a point several elements away, where the quadratic map
folds — falls back to the affine estimate instead of claiming the point); it
accepts numbers or equal-length vectors of coordinates, `Derivative[i, j]` of
total order up to 2 (up to 1 on curved elements), and the properties
`"Domain"`, `"Coordinates"`, `"ValuesOnGrid"`, `"ElementMesh"`. A point outside
the mesh is extrapolated from the nearest element with
`InterpolatingFunction::femdmval`. `NIntegrate` of an expression in such
functions over their own region (`{x, y} ∈ reg`, or the ranges of a rectangle)
integrates element by element with the same rule — exact for the quadratic
function itself, where the adaptive cubature fought the kinks between elements
(0.16 s against 6.8 s on a 30 000-element mesh). A **one-dimensional**
`NIntegrate[f, {t, a, b}]` whose integrand applies such functions at points that
move with `t` — along a side (`s[1, y]`), a diagonal, a circle
(`s[r Cos[p], r Sin[p]]`) — cuts `[a, b]` where the path crosses an element edge
and applies 10-point Gauss–Legendre on each piece. A piece is kink-free when the
element of an inner point holds both its ends (pairwise sharing is not enough:
points on mesh vertices share elements pairwise around fans); pieces are split
off-centre, so the splits do not land on vertices (a mesher halving an arc puts
them at the dyadic points of a uniform parametrisation), and a breakpoint goes
where the element changes between consecutive kink-free pieces. Exact to
rounding for a quadratic function on a straight path (4.7e-14 against 1 for
`∫₀¹ s(1, y) dy`); on the inner boundary circle of an annulus it agrees with the
adaptive rule and a 400 000-point trapezoid sum to 1e-15; 1–6 ms, and the same at any
`WorkingPrecision` — where the adaptive rule had chased the kinks until the
benchmark's 90 s timeout (SIAM holdout hd14.6/hd14.10 at `WorkingPrecision -> 60`).
A mesh function applied to a scalar and a vector coordinate broadcasts the scalar.

**Precision.** Machine precision. As in the reference, `WorkingPrecision` is not
an option of `NDEigenvalues`/`NDEigensystem` (`::woptx`, then computed at machine
precision); `NDSolve` over a region computes at machine precision whatever its
`WorkingPrecision`.

**Accuracy and speed** (default settings, relative errors against closed forms,
times including the meshes): extrapolated, square `λ₄` 1.1e-10 (0.43 s), disk
`λ₁` 1.1e-10 (0.37 s), quarter disk `λ₁` 1.2e-10, equilateral triangle `λ₄` 5e-12,
annulus `1/2 < r < 1` `λ₁` 3e-9, L-shape `λ₃` 6e-10 and its singular `λ₁` 3.9e-7
(1.4 s); on the SIAM holdout eigenvalue family 4–6 digits → 7–11. With
`"Extrapolation" -> False`: square `λ1` 4.7e-7 (0.06 s; the reference's default
8.5e-7 in 0.38 s), disk `λ1` 3e-7 (7e-6), equilateral triangle `λ4` 1e-5 (4.9e-4),
annulus `1/2 < r < 1` `λ1` 1.1e-5 (5.3e-4), L-shape `λ1` 8.3e-7 (2.4e-3). SIAM
Problem 14 (pentagon, mixed conditions, `MaxCellMeasure -> 10^-4`):
`α = -2.46283472` (truth -2.46283475604), about 8 digits in 12 s (the reference 3 digits in 16 s). Koch snowflake level 5: 39.3724
in 1.8 s (its 3072 sides force the mesh: plain, unextrapolated), 0.024 from the fractal's 39.34855 (the reference's
default: 0.052 in 2.1 s); the level-5 polygon's own eigenvalue is about 39.370,
so the remaining gap is the prefractal, not the discretization.

Attributes: `NDEigenvalues`, `NDEigensystem`, `DirichletCondition`,
`NeumannValue`: `Protected`. `Options[NDEigenvalues]` =
`{DependentVariables -> Automatic, Method -> Automatic}`.

**Wave 5 (2026-11).** The eigenvalues are sorted ascending again after Richardson extrapolation (which could swap a near-degenerate pair), the eigenfunctions permuted with them.


### Finite elements in one dimension and in time

**Intervals.** `NDSolve[eqs, u, {x} ∈ Line[{{a}, {b}}]]` (or
`Interval[{a, b}]`), `NDSolve[eqs, u, {x, a, b}, Method -> "FiniteElement"]`,
and for an evolution equation `NDSolve[eqs, u, {t, t0, t1}, {x} ∈ Line[...]]`
or `NDSolve[eqs, u, {t, t0, t1}, {x, a, b}, Method -> {"MethodOfLines",
"SpatialDiscretization" -> {"FiniteElement"}}]` (also the reference's
`"PDEDiscretization" -> {"MethodOfLines", "SpatialDiscretization" ->
{"FiniteElement"}}`) solve the linear second-order problem

    m2 u_tt + m1 u_t + a2(x) u_xx + a1(x) u_x + a0(x) u + r(t, x)
        + s NeumannValue[g, pred] == 0

(`m1 = m2 = 0`: a boundary-value problem — Poisson, Helmholtz,
reaction–diffusion) by Lagrange elements on a uniform mesh (`src/numerical_calculus/fem1d.c`):
`"MeshOrder" -> 1 | 2` (default 2), `"MaxCellMeasure" -> h` the element length
(default `(b − a)/100`), both under `"MeshOptions"`. Weak form
`∫ −a2 u′v′ + (a1 − a2′) u′v + a0 u v`, 5-point Gauss–Legendre per element.
End conditions: Dirichlet (`u[t, a] == g(t)`, `DirichletCondition[u[x] == g,
pred]`), Neumann (`Derivative[0, 1][u][t, a] == g`, `NeumannValue[g, pred]`, the
flux `n·(c u′)` with the outward normal), Robin (`α u + β u′ + ρ == 0`, or a
`NeumannValue` linear in `u`); an end with none is natural (zero flux). The
answer is an `InterpolatingFunction` over the nodes (and the accepted times).

**Evolution equations on a region.** `NDSolve[{eq, u[t0, x, y] == u0,
(Derivative[1, 0, 0][u][t0, x, y] == v0,) DirichletCondition[u[t, x, y] == h, pred]},
u, {t, t0, t1}, {x, y} ∈ reg]` for `m1 u_t (+ m2 u_tt) + op u == f(t, x, y) +
NeumannValue[...]` with the elliptic operators of the section above
(constant `m1`, `m2`; the operator's coefficients independent of `t`; the
source, Neumann values and Dirichlet values may depend on `t`). The P2 mesh and
assembly are the elliptic solver's; a time-dependent Dirichlet value enters
through the free–fixed couplings of `K` and `M` (with its time derivatives).
The answer is an `InterpolatingFunction` over `(t, x, y)`: the element
interpolant in space at the accepted steps, cubic Hermite in `t` with the
stored time derivatives; `Derivative[1, 0, 0]` and the spatial derivatives
apply.

**Time integration (`fem_time.c`).** The semi-discrete system `m2 M U'' + m1 M U′
+ K U = F(t)` goes to the shared steppers: the right-hand side applies `M⁻¹`
(one sparse Cholesky, factored once); the implicit Newton step is the exact
structured solve `(m1 M + cK) δ = m1 M G` (first order) or `((m2 + c m1) M +
c²K) δV = m2 M G_V − cK G_U`, `δU = G_U + c δV` (second order), with the factor
reused while `c` stays within 30%. First-order problems default to `"BDF"`,
second-order to the explicit default; `Method -> name` chooses another.

**Accuracy** (closed forms): 1-D Poisson 2·10⁻¹⁴, reaction–diffusion 2.5·10⁻¹²
(P2) / 1.9·10⁻⁶ (P1, 100 elements), heat 6·10⁻⁹, wave 1.3·10⁻⁸; on the unit
square heat 1.1·10⁻⁷ and wave 1.3·10⁻⁶ at the default mesh (the reference's
default heat answer is 8·10⁻⁵ off), a Bessel mode on the disk 4·10⁻⁷.

**Linear triangles.** `"MeshOptions" -> {"MeshOrder" -> 1}` (under
`Method -> {"FiniteElement", ...}`) uses the linear basis on the vertices of the
same mesh, steady and evolving; each midside node of the answer is the mean of
its edge's ends, so the result is the P1 interpolant (measured order 2.1 against
P2's ~3 on a smooth Poisson problem).

**Not yet:** quadrilateral elements, 3-D regions, nonlinear equations under
finite elements (the reference's `FiniteElement` linearises them), systems of
PDEs under finite elements, operator coefficients depending on `t`, and linear
triangles in `NDEigenvalues`/`NDEigensystem`.

<!-- "Beyond / unlike the reference's NDSolve" additions -->
- The vectorised method of lines takes 2-D systems, 2-D periodic axes and
  mixed spatial derivatives, any `"DifferenceOrder"`, `"Pseudospectral"`
  (Chebyshev and Fourier) and `"Coordinates"` grids, and reports its counters
  through `NDSolve`MethodOfLinesStatistics[]` (a Mathilda extension).

## FindMinimum / FindMaximum

**Wave 6.** A one-dimensional search still descending at the edge of the
objective's real domain (`Sqrt[x]` from `x = 1`) brackets the minimum by its last
two real points instead of failing with `FindMinimum::nlnum`; a value whose
imaginary part dominates is outside the domain, not a rounding residue, and
Brent's result is clamped into the bracket. `FindMinimum[Sqrt[x], {x, 1}]` ends
at `x >= 0` with a consistent value (and `FindMinimum::cvmit`).

**Audit wave 4.** An objective free of the variables is its own minimum at the start; contradictory bounds are `FindMinimum::nsol` and stay unevaluated.


Iterative local optimisation.  Implemented natively in C in
`src/numerical_calculus/findmin.c`.  Both have `HoldAll, Protected` attributes and use
`Block`-style local binding of the search variables.  `FindMaximum[f, ...]`
is a thin wrapper around `FindMinimum[-f, ...]` that negates the
objective value before returning.

### Forms

- `FindMinimum[f, {x, x0}]` -- 1D from a single start (default Brent).
- `FindMinimum[f, {x, x0, x1}]` -- derivative-free Brent using `x0` and `x1`
  as the **first two values** of `x` (the reference's two-start form), not as
  bounds: if an interior golden-section point of `[x0, x1]` lies below both
  ends the interval is the initial bracket, otherwise the bracket is expanded
  downhill from the lower end and the search may leave the interval
  (`FindMinimum[x Cos[x], {x, 5, 8}]` returns `{-9.47729, {x -> 9.52933}}`).
- `FindMinimum[f, {x, xstart, xmin, xmax}]` -- bracket Brent on `[xmin, xmax]`.
- `FindMinimum[f, {{x, x0}, {y, y0}, ...}]` -- n-D from a user start.
- `FindMinimum[f, {x, x0}, {y, y0}, ...]` -- the older form with the
  specifications as separate arguments; read as the list form above (as
  `FindRoot` does), for `FindMaximum` too, with options after them.
- `FindMinimum[f, {x, y, ...}]` -- n-D auto-start at 1 for each variable
  (matches the reference; avoids the common saddle-at-origin trap for
  oscillatory objectives like `Sin[x] Sin[2 y]` whose gradient vanishes
  at the origin).
- `FindMinimum[{f, cons}, vars]` -- constrained minimisation; as with
  `NMinimize`, `{f, c1, c2, ...}` treats every trailing element as a
  constraint (implicitly `And`-ed).
- **Indexed variables** `v[k]` are accepted, like `NMinimize`: a list of
  accessors `{v[1], v[2], …}`, a held generator `Table[v[i], {i, 1, n}]`, or inner
  specs `{{v[1], x0}, …}`.  Each accessor is rewritten to a fresh scalar symbol so
  the whole solver (bindings, auto-compilation, result rules) applies unchanged,
  and the result is reported over the original `v[k]`
  (`FindMinimum[Sum[(v[i]-i)^2, {i,1,3}], Table[v[i], {i,1,3}]]` →
  `{0., {v[1]->1., v[2]->2., v[3]->3.}}`).  The objective is compiled over the
  fresh symbols, so an indexed problem runs at the same speed as the explicit one.
- **Constraints run compiled too.** At `MachinePrecision` the general
  constraints and their gradient components are compiled once, along with the
  objective, and the penalty / augmented-Lagrangian path evaluates them on the
  register machine (a numeric gradient component is read directly). Before
  this, every constraint and every component of its gradient went through the
  interpreter at every point. `NMinimize`'s local polish used that path, so a
  20-variable portfolio problem with 41 linear constraints took 17 s instead of
  0.5 s. Like the objective, they stay interpreted when an `EvaluationMonitor`
  is set (`FindMinimum`) or at a higher `WorkingPrecision`.
- **Kinks.** For the gradient, the solvers differentiate over the reals:
  `Abs'[u]` is `Sign[u]` (and `Sign[0] = 0`, a subgradient at the kink) and
  `Sign'[u]` is `0`. `D` itself keeps `Derivative[1][Abs][u]`, which is right
  over the complexes, so it is unchanged everywhere else. But it is a number
  at no point, so an `Abs` term used to send the whole gradient to finite
  differences.

Although `FindMinimum` is `HoldAll`, only the **variables** stay held: the
starting values, the bounds of `{x, xstart, xmin, xmax}`, and the values of
`Method`, `WorkingPrecision`, `MaxIterations`, `AccuracyGoal` and
`PrecisionGoal` are evaluated, as in the reference. So
`Table[FindMinimum[x Cos[x], {x, s}], {s, {2, 7}}]` starts from `x = 2` and
`x = 7` (a symbol in the second slot that carries a value, or a numeric
constant such as `Pi`, is a starting value, never a second variable), and a
symbol bound to a whole spec list (`vars = {{x, 1}, {y, 2}}`) is resolved.
`Gradient` and the monitors stay held.
- `FindMaximum[...]` -- same forms; maximises `f` (equivalent to negating
  the objective and the f-value of the result).

### Output

`{f_min, {var1 -> v1, ..., varN -> vN}}` -- a 2-element list whose first
element is the function value and whose second is the rule list for the
optimising variable assignments.

At `WorkingPrecision -> p` both the value and the coordinates are `p`-digit
numbers (`Precision[First[FindMinimum[(t - 1)^2 + 1, {t, 0},
WorkingPrecision -> 30]]]` is `30.`). The
display drops trailing zeros of every arbitrary-precision number, so that value
prints as `1.0`; `N[1, 30]` prints the same way.

At `WorkingPrecision -> p` the objective and each component of its symbolic
gradient are compiled once at `p` digits (the arbitrary-precision `Compile`
subset, any number of variables) and every point is evaluated by the register
machine, not by binding the variables and re-walking the expression (which
re-numericalized every exact constant, `Cos[Pi (3 - Sqrt[5])]`, at every point).
A body outside the compilable subset, a point whose compiled value is not
finite, and any run with an `EvaluationMonitor` use the interpreter. The
21-variable 12-point Thomson problem at 60 digits: 1.27 s -> 0.22 s; the
141-variable 72-point one finishes in 43 s (it hit a 120 s cap).

The starting values of `{x, x0}` / `{x, x0, x1}` may be any numeric quantity
(`{p, -1/10, 1/10}`, `{x, Pi/9, Pi/5}`): a numeric expression is a starting
value, never an indexed variable `v[k]`. (The held `-1/10` is
`Times[-1, Power[10, -1]]`; read as an accessor it turned the spec into three
variables.)

### Method dispatch

| Spec                  | Default method |
|-----------------------|----------------|
| n = 1, no constraint  | Brent          |
| n = 1 with constraints | QuasiNewton (projected for a box; SQP / augmented Lagrangian for general constraints) |
| n >= 2                | QuasiNewton (BFGS) |
| n >= 2, unconstrained sum of squares, machine precision | LevenbergMarquardt, then the gradient polish (a templated sum of more than 2000 squares: LM's answer) |
| `{x, x0, x1}` (1D)    | Brent (two-start bracket search) |
| `{{x, x0, x1}, {y, y0, y1}, ...}` | Powell (principal axis, derivative-free, at machine or working precision; no general constraint) |

**Scale-invariant quasi-Newton** (second audit, 2026-12-23).  The BFGS line
search is the strong-Wolfe bracketing search shared with L-BFGS-B: it tries the
quasi-Newton unit step, **expands** a step that is still descending steeply and
closes a bracket by safeguarded cubic interpolation, relative to the bracket's
own size.  The first step, with no curvature yet, starts at `1/|g|`; the first
curvature pair rescales `H0 = I` to `(s.y/y.y) I` (Nocedal & Wright (6.20)).
The old Armijo backtracking capped every step at `|a d| <= 1`, so
`(x - 1.*^6)^2 + (y - 1)^2` ran out of iterations (`cvmit`), the 1e3- and
1e5-scaled exponential least squares stopped far from the minimum, and the
1e8-scaled one stopped at its start with `lstol`.  Convergence is the gradient
test `|grad f| < 10^-AccuracyGoal`, or a quasi-Newton step of a few ulps in
every coordinate (the gradient of `1.*^20 ((x - 3)^2 + (y - 4)^2)` cannot reach
`1e-8` at most representable points), or the reference's step test
`|s_i| <= max(10^-a, 10^-p |x_i|)` when the gradient moves `f` by less than
`10^-p |f|` across that tolerance box (a finite-difference gradient at its
floor).  A short step with a large gradient is not convergence: an
ill-conditioned crawl continues, and ends in `lstol` or `cvmit`, as the
reference's QuasiNewton does.  A correct answer carries no message, so
`Check[FindMinimum[...], $Failed]` keeps it.  A line search whose expansions
grow the step a billion-fold with `f` still falling reports the objective as
unbounded (`FindMinimum::cvmit`) instead of iterating to overflow.  The
augmented-Lagrangian inner solves keep the capped Armijo search: an expanding
step lets the first penalty round jump to a stationary point of the penalty.

**Automatic on a sum of squares is Levenberg-Marquardt**, as in the reference
(whose `Automatic` and `"LevenbergMarquardt"` take the same evaluations there):
the quasi-Newton model of `Total[(a Exp[b xs] - 1.*^8 2. Exp[0.3 xs])^2]` has a
Hessian of condition ~1e18 and cannot converge (the reference's own
QuasiNewton stops at `b -> 0.3945` with `lstol`, and so does ours), while LM
gives `{a -> 2.*^8, b -> 0.3}`.  LM's point then gets the gradient polish, so
Rosenbrock is `{0., {x -> 1., y -> 1.}}` to the last bit.  Not taken for one
variable (Brent), the two-start form, a user `Gradient`, a `WorkingPrecision`,
or a sum of more than 2000 squares that is not one residual template.

**Long sums of squares.** A sum built from data, such as
`Total[(a Exp[b xs] - ys)^2]` over `10^5` points, reaches FindMinimum as `10^5`
residual expressions that differ only in their numbers.
- `find_fit_lm_residuals` anti-unifies them: the first residual, with every
  numeric leaf that varies across them replaced by a data symbol, is the
  template, and the varying leaves become data columns.
- The residual vector is then an ordinary FindFit model over those columns,
  compiled once.
- Any structural difference declines (a term that vanishes at one data point,
  at most 64 varying leaves), and then the residuals are taken one by one.
- A long templated sum under Automatic returns LM's answer without the
  gradient polish, which would evaluate the whole interpreted sum again.
- Machine precision only: a WorkingPrecision refines over the residuals' own
  numbers.

On `10^5` points, LM went from 12.4 s to 0.13 s and Automatic from 47.7 s to
0.5 s (the reference: 13 s for both). The start-value check (`nrnum`)
is deferred on the LM path, which evaluates the residuals itself; an explicit
`"QuasiNewton"` on such a sum still evaluates and differentiates it whole (50 s;
the reference 16 s).

**Two-start accuracy.** Powell's Brent line searches stop on the bracket width
only; an absolute test `|phi| < 10^-AccuracyGoal` stopped every line search of
an objective whose minimum value is 0 once it fell below `1e-8`, so
`FindMinimum[(x - 3)^2 + (y + 1)^2, {{x, 0, 1}, {y, 0, 1}}]` ended at
`y -> -0.99997899`.  It is now `-0.9999999999999999`.

**Disjunctive constraints.** A constraint with `Or`, `Xor`, `Nand`, `Nor`,
`Implies`, `Equivalent` or `Not` is put in disjunctive normal form
(`LogicalExpand`); each branch, a conjunction, is solved from the same start and
the feasible branch with the lowest objective is the answer (at most 32
branches; more is `FindMinimum::nimpl`).
`FindMinimum[{(a - 2)^2 + (b - 0.3)^2, Xor[a > 2.5, b > 0.35]}, {a, b}]` is
`{0.0025, {a -> 2., b -> 0.35}}`.  `FindMinimum[{f}, vars]` (and
`FindMaximum`) is the objective `f` with no constraints.

**Method sub-options** (as the reference documents them; any other is
`FindMinimum::moptx` and the call stays unevaluated):

| Method | Sub-options |
|---|---|
| `"QuasiNewton"` | `"StepMemory" -> m`: the limited-memory BFGS with `m` pairs (machine precision); `"StepControl"` |
| `"Newton"` | `"Hessian" -> h` (an `n x n` matrix in the variables, held and evaluated per point like `Gradient`; else `FindMinimum::hess`); `"StepControl" -> "TrustRegion"`: the exact-Hessian (More-Sorensen) trust region |
| `"ConjugateGradient"` | `"StepControl" -> "LineSearch"` only (else `FindMinimum::scone`, unevaluated); `"Method" -> "PolakRibiere"` (the update implemented; another is said and PR used) |
| `"Gradient"` | `"StepControl" -> "LineSearch"` only |

`"StepControl" -> "TrustRegion"` with the quasi-Newton, or `None`, is not
implemented: `FindMinimum::stepc` says so and the line search runs.
`"InteriorPoint"` runs SQP (`"SLSQP"`): there is no interior-point code, and SQP
is the existing method closest to it (box and general constraints taken
directly, the same KKT point).  `"LinearProgramming"` and
`"QuadraticProgramming"` are `FindMinimum::nimpl`.  An unknown method is
`FindMinimum::bdmtd` (the reference's tag; was `badmeth`), and a non-list
positional argument after the variables `FindMinimum::ivar`.

**One variable with constraints** (2026-12-23). Brent knows a box only as the
bracket it closes in on and cannot take a general constraint, so a constrained
one-variable problem goes to the n-variable constrained machinery like any
other: `FindMinimum[{(x-3)^2, x <= 1}, {x, 5}]` is `{4., {x -> 1.}}` (Brent had
returned `x -> 3.`, searching outside the one-sided box it started outside),
`x >= 1` on `Exp[x]` is `x -> 1.` (was `0.75`), and `2 x <= 2`, `x^2 <= 1` are
accepted (were `FindMinimum::nimpl`).  An explicit `Method -> "Brent"` starts its
bracket inside the box, and the `{x, xstart, xmin, xmax}` form, which keeps
Brent, snaps onto a bound it ends within a few tolerances of, at machine and
working precision.

**Bounds at `WorkingPrecision`** (2026-12-23). A box bound given exactly
(`b <= 1/10`, `{b, 0, 0, 1/10}`) is held at the working precision: the MPFR
paths clamp to the bound itself, rounded into the box, not to its double
(`0.1000000000000000055...`, which violates `b <= 1/10` at 30 digits).  The
MPFR quasi-Newton converges on the projected gradient (a coordinate on a bound
whose gradient pushes outward is held there), so a minimum on a bound no longer
ends in `FindMinimum::lstol`.  Its final gradient polish holds every coordinate
that sits on a bound and polishes the others (it used to be skipped there, so
the free coordinates kept half the working digits: `FindMinimum[{(x-2)^2 +
Exp[y] - 3 y + x y, x <= 1}, {{x, 0}, {y, 0}}, WorkingPrecision -> 30]` had
`y -> Log[2]` to 16 digits, now 35), and it is undone if it would leave the box.

Methods overridable via `Method -> "Brent" | "Newton" | "QuasiNewton"
| "Gradient" | "ConjugateGradient" | "LBFGSB" | "Powell" | "NelderMead" | "TNC" | "SLSQP"
| "COBYLA" | "COBYQA" | "NewtonCG" | "Dogleg" | "TrustNCG" | "TrustExact"
| "TrustKrylov"`.  `"Gradient"` (alias `"SteepestDescent"`) is steepest descent:
`x <- P(x - a grad f)` with the strong-Wolfe step of the L-BFGS-B search along
the box-masked negative gradient, the next initial step carried over from the
last (`a_prev (g.d)_prev / (g.d)`); it converges linearly and so meets
`MaxIterations` (`cvmit`) on badly scaled problems, as steepest descent must.
General constraints go through the augmented-Lagrangian wrapper; at a higher
`WorkingPrecision` it falls back to QuasiNewton with `FindMinimum::nimpl`.
`"LevenbergMarquardt"` (alias `"GaussNewton"`) takes an objective that is a sum
of squares `Σ c_i e_i^2` (`c_i >= 0`; a `Plus` of squares after evaluation, so
`Total[(model - y)^2]` and `Dot[r, r]` qualify). It minimises the residual
vector `{Sqrt[c_i] e_i}` with FindFit's Levenberg-Marquardt core:
- a compiled residual and symbolic Jacobian;
- box projection and monitors;
- at a `WorkingPrecision`, Gauss-Newton refinement by `LeastSquares` at that
  precision. On the exponential fit, the MPFR quasi-Newton stopped about 1e-12
  away with `lstol`.

Any other objective is `FindMinimum::lmnsq`, and general constraints are
`FindMinimum::lmcons`; both run QuasiNewton instead.  Brent
is golden-section search with parabolic interpolation (derivative-free),
QuasiNewton is BFGS with the strong-Wolfe line search described above (box
bounds cap the step at the nearest face; the augmented-Lagrangian inner solves
keep Armijo backtracking), ConjugateGradient
is Polak-Ribière+ with a strong-Wolfe line search (`c2 = 0.1`, seeded by the
Nocedal-Wright initial step) and Powell's orthogonality restart (the
penalty-wrapped and box-bounded solves keep the projected Armijo search), Newton uses the symbolic Hessian (via
repeated `D[]`) with modified-Cholesky safeguarding, TNC is a Hessian-free
truncated Newton (see below), and Powell and NelderMead are the two
derivative-free multivariate methods (see below).  The gradient methods
default to a symbolic gradient (`D[f, x_i]` per variable) with a
central-difference fallback; override via `Gradient -> {dfdx1, dfdx2,
...}`.  For `FindMaximum` the gradient given is that of `f` (it is negated for
the internal minimisation of `-f`).  Powell and NelderMead use no gradient at all.

`"LBFGSB"` (aliases `"LBFGS"`, `"LimitedMemoryBFGS"`; a Mathilda extension —
the reference exposes no such method name) is **limited-memory BFGS with bound
constraints**.  It keeps only the `m = 10` most recent correction pairs and
forms the search direction by the Nocedal two-loop recursion at `O(m·n)` cost,
so it scales to large `n` where the full-memory QuasiNewton's dense `n×n`
inverse-Hessian is `O(n²)` in both memory and per-step work.  The line search
tries the quasi-Newton unit step first (with expansion, to follow curved
valleys); box constraints are honoured by an active-set projection (a
coordinate resting on a face with the gradient pushing outward is fixed and the
free variables optimise in the reduced subspace), reaching the same optima as a
reference L-BFGS-B.  General (non-box) constraints route through the same
augmented-Lagrangian wrapper as the other methods.  References: Byrd, Lu,
Nocedal & Zhu 1995, with the Morales–Nocedal 2011 correction.

`"Powell"` (alias `"PrincipalAxis"`, the reference's name for the same
derivative-free conjugate-direction family) minimises **using function
values only** — no gradient, analytic or finite-difference — so it is the
method for non-smooth, noisy, or black-box objectives the gradient methods
cannot handle.  Each cycle does a 1-D minimisation (the same Brent
parabolic-interpolation line search as `"Brent"`, restricted to
`phi(t) = f(p + t d)`) along each of `n` directions, then replaces the
direction of largest decrease with the averaged cycle step when Powell's
parabolic test accepts it — building up conjugate directions so that
successive cycles converge super-linearly on smooth quadratics.  When a cycle
makes no progress the direction set is replaced by a deterministic
pseudo-random **rotated orthonormal basis** and one more cycle is run
(the restart Brent's PRAXIS uses); only a cycle that also fails in the new
basis is accepted as convergence.  On a smooth objective that costs one
confirming sweep; on a **non-smooth** one it is what lets the method leave a
kink, where every axis-aligned direction is flat or uphill:
`FindMinimum[Abs[x-1] + Abs[y+2] + Abs[x-y], {{x,3},{y,3}}, Method -> "Powell"]`
now reaches the minimum `3` instead of stopping at the start (`7`), and
`Max[Abs[x], Abs[y]] + 0.3 Abs[x-y] + 0.3` from `(1, 1)` reaches `0.3`.
Direction-set methods carry no convergence guarantee on non-smooth problems
(a kink whose descent cone is narrower than every ray of several rotated bases
can still stop it), so treat the result as a good local estimate, and
`"COBYLA"` as the alternative when constraints are involved.  The
replace-direction test, direction cycling, and extrapolated point match
SciPy's `minimize(method="Powell")`, so the two agree on the minimiser to
rounding.  **Box bounds** are honoured by clamping each line search to the
feasible `t`-interval (SciPy added bounded Powell in 1.5); general
(non-box) constraints are **not** supported — they emit `FindMinimum::nimpl`
(SciPy's Powell has no constrained form either).  The objective still rides
the compiled fast path at `MachinePrecision` (Powell, value-only across
thousands of evaluations, is its single biggest beneficiary);
at `WorkingPrecision > MachinePrecision` the same method runs in MPFR (see
*Arbitrary-precision convergence*).  `n == 1` delegates to the exact `"Brent"`
path.  Reference:
Powell 1964; Press et al., *Numerical Recipes*, §10.5.

`"NelderMead"` is the Nelder & Mead (1965) **downhill simplex**: `n+1`
vertices reflected, expanded, contracted and shrunk toward the best, using
function values only.  It is the LOCAL simplex from a single start (matching
SciPy's `minimize(method="Nelder-Mead")`), distinct from the restarted,
box-sampling simplex the global `NMinimize` driver uses.  Standard
non-adaptive coefficients `rho/chi/psi/sigma = 1/2/0.5/0.5` (SciPy's
default), initial simplex perturbing each coordinate by 5% (or `0.00025` for
a zero coordinate), so the two agree on the minimiser.  Like Powell it is
derivative-free, rides the compiled objective at `MachinePrecision`, honours
box bounds by projecting every candidate vertex, rejects general
constraints (`FindMinimum::nimpl`), falls back to `QuasiNewton` above
machine precision, and delegates `n == 1` to `"Brent"`.  Nelder-Mead is
strong on **smooth** black-box objectives but famously **weak on
non-smooth** ones -- the simplex can converge to a non-stationary point
(McKinnon 1998) -- so `"Powell"` is the better derivative-free choice for a
non-smooth objective.  Reference: Nelder & Mead 1965.

`"TNC"` (alias `"TruncatedNewton"`, a Mathilda extension -- the reference has
no such method name) is **Nash's truncated Newton with bound constraints**,
and it is **Hessian-free**: each outer iteration approximately solves the
Newton system `H·p = -g` by an inner **conjugate-gradient** loop that
accesses the Hessian only through **Hessian-vector products**
`Hv ≈ (∇f(x+h·v) - ∇f(x))/h` -- finite differences of the (exact, compiled)
gradient -- so the Hessian is never formed.  The inner CG is truncated on
non-positive curvature, on the inexact-Newton forcing sequence
`||r|| ≤ min(0.5, √||g||)·||g||` (giving ~order-1.5 superlinear convergence
near the optimum), or at `min(50, n)` inner iterations.  Box bounds use the
same active-set projection as `"LBFGSB"` (masked gradient,
projected-gradient KKT test, `alpha_max` face cap, strong-Wolfe line
search).  **Where it wins:** large-`n`, bound-constrained, ill-conditioned
problems -- it uses *true* Newton curvature at `O(n)` memory, so it scales
where `"Newton"` would build an `O(n²)` symbolic Hessian, and converges in
fewer outer iterations than `"LBFGSB"`'s low-rank quasi-Newton model.
Mathilda's exact compiled gradient is what makes the finite-difference Hv
both cheap and accurate.  It does **not** win at small `n` (full `"Newton"`
is fine) or on cheap-gradient, well-conditioned problems (`"LBFGSB"`'s one
gradient per iteration is cheaper).  Unlike `"Powell"`/`"NelderMead"`, TNC
is gradient-based, so **general (non-box) constraints route through the
augmented-Lagrangian penalty wrapper** like the other gradient methods.  The
inner CG uses an identity preconditioner (a diagonal preconditioner, which
would let the inner-iteration cap drop toward SciPy's `n/2`, is a future
refinement); `WorkingPrecision > MachinePrecision` falls back to
`QuasiNewton`.  Matches SciPy's `minimize(method="TNC")` on the box-only
case.  References: Nash 1984; Dembo & Steihaug 1983; Nocedal & Wright ch. 7.

`"SLSQP"` (alias `"SequentialQuadraticProgramming"`, a Mathilda extension --
the reference has no such method name) is **Han-Powell sequential quadratic
programming**, the method for smooth **constrained** problems (equality +
inequality + bounds).  Each outer iteration replaces `f` by a quadratic model
`½ dᵀB d + ∇fᵀd` -- where `B` is a BFGS approximation to the Hessian of the
**Lagrangian** kept positive-definite by **Powell's (1978) damping** -- and
each constraint by its linearisation, then solves the resulting **QP** for the
step `d` with a **Goldfarb-Idnani dual active-set** solver built on the same
Cholesky primitive as `"Newton"` (a dual method needs no feasible start, which
matters because SQP iterates are routinely infeasible w.r.t. the
linearisation).  The step is accepted by an **L1 exact-penalty merit** line
search whose penalties are driven above the QP multipliers by Powell's rule, so
`d` is always a descent direction; an inconsistent linearisation is repaired by
Kraft's slack relaxation.  Unlike every other gradient method, SLSQP consumes
**general (non-box) constraints DIRECTLY through the QP** rather than the
augmented-Lagrangian penalty wrapper, so it reaches the true constrained
optimum with **accurate constraint satisfaction and super-linear local
convergence** -- e.g. the corner problem `FindMinimum[{x + y, 3 x + 2 y >= 7 &&
x >= 0 && y >= 0}, ...]` lands exactly on `{7/3, 0}` where the penalty method
stops once merely feasible, and HS71 reaches `17.014`.  With no constraints it
degrades gracefully to a damped-BFGS line-search solve; equalities, box bounds
and inequalities may be mixed freely.  The objective and its exact gradient
ride the compiled fast path; `WorkingPrecision > MachinePrecision` falls back to
`QuasiNewton`.  The objective is **scaled** by `1/|∇f(x0)|_∞` (when that is
below `10^-2`, capped at `10^8`) so `B = I` and the stationarity test see an O(1)
gradient -- unscaled, a compliance of `6·10^-4` over 64 design cells made no
progress in 500 iterations.  A **black-box** objective (no symbolic gradient)
is differenced **forward** (step `sqrt(eps)·max(1, |x|)`, backwards at an upper
bound; `n + 1` samples an iteration) until the steps shrink below `10^-4` of
`|x|`, then **central** for the final iterations.  Matches SciPy's `minimize(method="SLSQP")` on the optimiser to
rounding (experiment `68-slsqp-constrained`), winning on the harder constrained
problems where the compiled gradient pays off (HS71 ~17×) and losing on large
trivial-objective QPs where the dense active-set QP linear algebra dominates
(an incremental/warm-started QP is the future refinement).  References: Kraft
1988; Powell 1978; Goldfarb & Idnani 1983; Nocedal & Wright ch. 18.

`"COBYLA"` (Powell's Constrained Optimization BY Linear Approximation; a
Mathilda extension -- the reference has no such method name) is the
**derivative-free** method for **constrained** problems, and the FIRST
derivative-free method here to accept general (non-box) constraints -- `"Powell"`
and `"NelderMead"` reject them, and every gradient method needs a derivative --
so it is the method for **non-smooth / noisy / black-box objectives WITH
constraints**.  Each iteration models `f` and every constraint by a linear
approximation and solves a trust-region subproblem: (stage 1) minimise the worst
constraint violation, then (stage 2) minimise the linear objective model while
holding that minimum violation.  Here the linear models are recovered by
**central differences** on a coordinate cross of the current trust radius --
central (not forward) differences are what let it handle a **kink**, where the
two-sided slope of `|t|` at `t=0` reads `0` (correct) rather than a spurious
`±1` -- and the two-stage LP is solved by the same dual active-set QP as
`"SLSQP"` (`fm_slsqp_activeset`).  Stage 2 carries the regulariser
`(sigma/2)||d||^2` with `sigma = ||a_f|| / Delta`, re-scaled until the step
reaches the radius, which makes the unconstrained step the **Euclidean**
trust-region step `-Delta a_f/||a_f||` of Powell's method (a pure LP put every
step on a corner of the inf-norm box -- sign descent -- and zigzagged across
curved valleys).  As in Powell's later codes and PRIMA, two radii are kept:
the **resolution** `rho` (difference spacing and step floor), which only
decreases toward `rhoend`, and the **trust radius** `Delta >= rho`, updated from
the ratio of actual to predicted merit reduction (`0.1 / 0.7` thresholds,
`x0.5 / x2` factors); `rho` is refined only when a step fails with
`Delta = rho`.  (A single radius halved on every rejected trial used to cut the
step to `2e-3` within 15 iterations on Rosenbrock, which then stopped at
`f = 2.02` after 500 iterations.)  It reaches the same constrained optimum as
reference COBYLA.  Step acceptance uses Powell's
L-infinity exact-penalty merit `Phi = f + mu*max_i max(0, c_i)` with his PARMU
update.  **Equalities** `h==0` are handled by splitting into `h<=0` and `-h<=0`
(so this is strictly more capable than SciPy's inequality-only COBYLA); **box
bounds** enter as ordinary linear inequalities.  It converges to `~rhoend =
10^-PrecisionGoal` accuracy (a trust radius, not a gradient test), and its
**linear** models make it a first-order method: on a strongly curved valley it
is slow (Rosenbrock from `(-1.2, 1)`: `f = 0.077` at the default 500
iterations, `1e-8` after 10000) and reports `FindMinimum::cvmit` when the
iteration budget runs out -- that limitation is exactly what `"COBYQA"`
addresses with quadratic models.  The objective and constraints ride
the compiled fast path; `WorkingPrecision > MachinePrecision` falls back to
`QuasiNewton`; `n == 1` with no general constraints delegates to `"Brent"`.
Matches SciPy's `minimize(method="COBYLA")` on the optimiser (experiment
`69-cobyla-constrained`), 40-200x faster (compiled objective/constraint
evaluations vs SciPy's Python-callback evaluations, the same win as `"Powell"`).
Reference: Powell 1994.

`"COBYQA"` (Constrained Optimization BY Quadratic Approximations; a Mathilda
extension) is the **derivative-free** analogue of `"SLSQP"`: a trust-region SQP
that, unlike `"COBYLA"`'s *linear* models, builds a full **quadratic** model of
`f` and of every constraint -- so it captures curvature, converging tighter on
smooth problems and **navigating curved valleys that COBYLA cannot** (it drives
Rosenbrock to machine precision where `"COBYLA"` stalls near `f ~ 10^-3`), and it
handles equality + inequality + bounds **natively** (equalities are not split).
Each iteration builds the quadratic models by finite differences on a structured
stencil of side `Delta` -- the coordinate cross `x0 +/- Delta e_i` gives the
gradient and the diagonal Hessian, the corners `x0 + Delta(e_i + e_j)` the
off-diagonal Hessian, a fully-determined quadratic per function in closed form (a
minimum-Frobenius-norm 2n+1-point model is the eval-efficiency refinement) -- then
takes a Byrd-Omojokun trust-region SQP step realised as a single inf-norm box
trust-region QP handed to the same dual active-set solver as `"SLSQP"`, with the
Lagrangian-Hessian model `B = H_f + sum lambda_k H_{c_k}`.  Steps are accepted by
an L1 exact-penalty merit with Powell's penalty update; the trust radius `Delta`
doubles as the stencil scale (grown on a good step, halved on a poor one,
terminating at `Delta = 10^-PrecisionGoal`).  The objective and constraints ride
the compiled fast path; `WorkingPrecision > MachinePrecision` falls back to
`QuasiNewton`; `n == 1` with no general constraints delegates to `"Brent"`.
Matches SciPy's `minimize(method="COBYQA")` on the optimiser (experiment
`70-cobyqa-constrained`), 30-390x faster (SciPy's COBYQA is a pure-Python
implementation, so the compiled-evaluation advantage is even larger than for
COBYLA).  References: Ragonneau & Zhang 2023; Conn, Gould & Toint 2000.

#### Trust-region / truncated-Newton family (unconstrained)

The five methods `"NewtonCG"`, `"Dogleg"`, `"TrustNCG"`, `"TrustExact"`, and
`"TrustKrylov"` mirror the corresponding `scipy.optimize.minimize` methods
(`"Newton-CG"`, `"dogleg"`, `"trust-ncg"`, `"trust-exact"`, `"trust-krylov"` —
each accepted as an alias). All five are **unconstrained** in SciPy, so — like
`"Powell"`/`"NelderMead"` — they reject general (non-box) constraints
(`FindMinimum::nimpl`) and ignore box bounds with a diagnostic; `n == 1` still
runs the general machinery (no `"Brent"` delegation when requested explicitly);
`WorkingPrecision > MachinePrecision` falls back to `QuasiNewton`. Four of them
share one trust-region driver (initial radius Δ₀ = 1, Δmax = 1000, accept when
the actual/predicted reduction ratio ρ > 0.15, shrink by ¼ when ρ < ¼, expand by
2 on a boundary step) and differ only in how the subproblem
`min_{‖p‖≤Δ} g·p + ½ pᵀBp` is solved.

- `"NewtonCG"` (alias `"Newton-CG"`) is a **line-search** truncated Newton: an
  inner CG loop solves `Bp = -g` with the Eisenstat–Walker forcing sequence and
  negative-curvature truncation, then a unit-step-first Wolfe line search. Uses
  Hessian-vector products only (finite differences of the exact compiled
  gradient) — Hessian-free, scales to large `n`.
- `"Dogleg"` (alias `"dogleg"`) is the **Powell dogleg** trust region: it builds
  the dense Hessian and blends the Cauchy and Newton points along the dogleg
  path. When the model Hessian is not positive definite it falls back to the
  steepest-descent-to-boundary step (where SciPy's dogleg raises), so it stays
  robust on convex/near-convex problems. Reference: Powell 1970.
- `"TrustNCG"` (aliases `"trust-ncg"`, `"TrustRegionNewtonCG"`) is the
  **Steihaug–Toint** truncated CG: it solves the subproblem with CG using
  Hessian-vector products, stopping at the boundary on negative curvature or when
  the step leaves the ball. Hessian-free. Reference: Steihaug 1983.
- `"TrustExact"` (alias `"trust-exact"`) solves the subproblem **nearly exactly**
  by the Moré–Sorensen algorithm on the dense Hessian: it iterates the Levenberg
  shift λ so `(B+λI)` is positive semidefinite and `‖p(λ)‖ ≈ Δ`, with a dedicated
  hard-case branch (`g ⟂` the least eigenvector). Handles indefinite Hessians
  that dogleg cannot. Reference: Moré & Sorensen 1983.
- `"TrustKrylov"` (alias `"trust-krylov"`) is **GLTR**: it Lanczos-tridiagonalizes
  the Hessian in the Krylov space of the gradient (Hessian-vector products, full
  re-orthogonalization) and solves the small tridiagonal subproblem exactly
  (reusing the Moré–Sorensen solver), which recovers the least-eigenvector
  component and so handles the indefinite/hard case. Hessian-free. Reference:
  Gould, Lucidi, Roma & Toint 1999.

`"NewtonCG"`, `"TrustNCG"`, and `"TrustKrylov"` never form the Hessian (only
Hessian-vector products), so they scale to large `n`; `"Dogleg"` and
`"TrustExact"` form the dense Hessian (symbolic via `D[]`, else finite-differenced
from the gradient). All ride the compiled fast path at `MachinePrecision` and
match SciPy's optimiser to benchmark tolerance (experiments `71-newton-cg`,
`72-dogleg`, `73-trust-ncg`, `74-trust-exact`, `75-trust-krylov`).

### Constraints

Inside the `{f, cons}` form, `cons` is a boolean tree of comparisons:

- `Less / LessEqual / Greater / GreaterEqual` between a bare iteration
  variable and a numeric constant become **box constraints** (enforced
  by per-step projection).
- With `Method -> Automatic` and **every general constraint linear** (its
  gradient free of the variables), the problem goes to the **SQP** solver
  (`"SLSQP"`): the QP's linearised constraints are then the constraints
  themselves, so one quasi-Newton solve replaces the penalty rounds below
  (the 64-cell optimal-design compliance, a `LinearSolve` black box under box
  bounds and a sum constraint: 6000 evaluations, 24 s, 13 digits, where the
  penalty path took ~56000 and 488 s).  A run that fails or ends infeasible
  is discarded silently and the penalty path runs from the original start.
- At `WorkingPrecision > MachinePrecision`, general constraints -- **linear
  or nonlinear** -- with box bounds are supported in two phases.  The machine
  solve (SQP for linear constraints, the penalty wrapper below otherwise, at
  8-digit goals) finds the point and its active set: bounds within `10^-7` of
  the solution, every equality, the tight inequalities.  At the working
  precision **Newton's method on the KKT system** of that set then solves
  `∇f + Σ λ_k ∇c_k = 0` on the free coordinates together with `c_k = 0` on
  the active rows, in the free coordinates and one multiplier per row.  The
  Lagrangian Hessian is a difference Hessian of *values*, taken once
  (`m(m+1)/2 + m + 1` evaluations, increment `(|x|+1) 2^(-p/3)`) and again
  only after a step that cut the residual less than `2^10`-fold; gradients
  are symbolic or 5-point differences.  The Newton system is solved with
  complete pivoting, truncated at rank, minimum-norm: a compliance
  `F.K(c)^-1.F` has a Hessian of rank at most the node count, so its
  minimisers form a manifold, only the minimum value is unique, and an
  untruncated step runs `10^8` along the flat directions.  Each iteration
  takes the first of a rising ladder of rank tolerances
  (`2^(-p/4)` ... `2^(-p/24)` of the Hessian's size) whose step cuts the
  residual fourfold, rejecting a step that leaves the box.  The KKT point is
  then checked -- a free coordinate outside its box is pinned, a violated
  inactive inequality activated, an active inequality or pinned bound whose
  multiplier has the wrong sign released (pinned multipliers by one-sided
  differences into the box) -- and the solve repeated from the machine point.
  Where that fails (a vertex solution, every coordinate on a bound, leaves
  the multipliers to sign conditions alone) linear constraints fall back to
  exact elimination: each independent active row is solved (`Solve`) for one
  pivot variable, the bound variables pinned, and the reduced problem
  minimised by the MPFR quasi-Newton.  Only when both fail is the machine
  solution returned, with `FindMinimum::nimpl`.  The 36-cell high-contrast
  design at 60 digits: all 60 digits in 9 s (the elimination path: 19 digits
  in 85 s); `x + y` over the unit disc, `x y` on a circle, HS071 at
  `WorkingPrecision -> 40`: the working precision.
- Other inequalities (`g(x) <= 0`) and equalities (`h(x) == 0`) feed a
  **PHR augmented-Lagrangian** wrapper around the inner solver.  Each
  outer round minimises `f + Σ_k [λ_k·c_k + μ·c_k²]` (with the standard
  Rockafellar shift for inactive inequalities) via BFGS/CG/Newton, then
  updates the multipliers `λ_k ← λ_k + 2μ·c_k` (clamped to 0 below for
  inequalities); μ starts at 1 and ramps ×10 (max 9 rounds).  The
  matching gradient is `∇f + Σ_k a_k·∇c_k` with active value
  `a_k = λ_k + 2μ·c_k`; each constraint gradient is symbolic at setup and
  falls back to central differences (step `cbrt(eps)·max(1, |x|)`, which
  balances truncation against rounding/objective noise; the former `10^-7` was
  the forward-difference step and amplified the noise of an NIntegrate
  objective: argmax of `Int_0^oo x^a e^-x sin x dx` 7 -> 9 digits).  The multipliers let a *moderate* μ
  reach the constraint surface instead of relying on μ→∞, which is
  ill-conditioned and previously could not restore feasibility on a
  nonlinear/bilinear equality.  With every `λ_k = 0` the terms reduce
  exactly to the classical quadratic penalty, so an unconstrained or
  linear-only problem is unchanged.  A drift rescue returns the best
  feasible iterate seen across the schedule if the final round drifts
  infeasible.  **Objective scaling:** the rounds minimise `s f + ...` with
  `s = 1/|∇f(x0)|_∞` (capped at 1e8) when that gradient is below 1e-2, so the
  μ = 1 start and the absolute gradient goal see an O(1) objective.  A
  small-scale objective under an equality, from a feasible start (the D19
  compliance, ~6e-4 over designs of size 50), was dominated by the penalty
  from the first round, barely moved, looked "stabilised and feasible", and
  came back as the start point.
- **Region constraints** `Element[{x, y, ...}, reg]` (`FindMinimum` and
  `NMinimize` alike) become the region's inequalities: `Disk[]`, `Disk[c]`,
  `Disk[c, r]`, `Disk[c, {rx, ry}]`, `Ball[...]` in any dimension,
  `Rectangle`, `Cuboid`, `Interval[{a, b}]` for a scalar, a `Triangle` or
  convex `Polygon` (one half-plane per edge), and any region `RegionMember`
  states as inequalities.  `Element[x, Reals]` says nothing.  A non-convex
  polygon and other domains (`x ∈ Integers` in FindMinimum) emit
  `FindMinimum::nimpl`.  Disjunctions (`Or`, `Xor`, ...) are solved branch by
  branch (see above).
- `Method -> "PrincipalAxis"`, `"NelderMead"` and the trust-region family take
  a box but no general constraint: `FindMinimum::ucmtd` ("Method -> m can only
  be used for unconstrained problems."), unevaluated, as in the reference.

The penalty wrapper converges from feasible *or* infeasible starting
points on smooth nonlinear constraints (linear/quadratic inequalities,
linear/quadratic equalities, intersections thereof).  At very high μ
the inner solver may exit early on line-search exhaustion; the outer
loop's feasibility check is authoritative, and only emits a diagnostic
(`FindMinimum::infeas`) when the final iterate genuinely fails the
constraint tolerance (1e-12).

### Options

| Option              | Default        | Effect |
|---------------------|----------------|--------|
| `Method`            | `Automatic`    | `"Brent"`, `"QuasiNewton"`, `"ConjugateGradient"`, `"Gradient"`, `"Newton"`, `"LevenbergMarquardt"`, `"LBFGSB"`, `"Powell"` (alias `"PrincipalAxis"`), `"NelderMead"`, `"TNC"` (alias `"TruncatedNewton"`), or `Automatic` (also spelled `"Automatic"`). `"Gradient"` is steepest descent as the spectral projected gradient (Barzilai-Borwein step lengths, nonmonotone Armijo acceptance over the last 10 values, a line minimisation for the first step): the exponential fit `a Exp[b x]` from `{1, 1}` converges in ~60 iterations where exact line searches zigzagged to `cvmit` at `a = 1.353`. |
| `WorkingPrecision`  | `MachinePrecision` | `MachinePrecision`, `Automatic` (machine precision), or a digit count (>= ~16 routes through MPFR).  Machine numbers the objective, constraints, `Gradient` or `"Hessian"` reach -- written in them or through a symbol's value (`c = 0.1; FindMinimum[(x - c)^2 + .., WorkingPrecision -> 30]`) -- are `FindMinimum::precw` ("The precision of the argument function (f) is less than WorkingPrecision (30.).", once per call) and are extended to the working precision (`SetPrecision`) before the search, as in the reference: the search had run at machine precision and tagged a 9-digit answer with 30.  Lifts the 1D `Brent` and the n-D `QuasiNewton`, `Newton`, `ConjugateGradient` and `PrincipalAxis` (`Powell`) iterations into MPFR at the requested precision so the result `{f_min, {x -> ...}}` carries MPFR leaves with that many digits.  The other explicit methods (`"Gradient"`, `"LBFGSB"`, `"NelderMead"`, `"TNC"`, `"SLSQP"`, `"COBYLA"`, `"COBYQA"`, the trust-region family) fall back at MPFR to `QuasiNewton` with a `FindMinimum::nimpl` diagnostic; general (non-box) constraints, linear or nonlinear, are solved at machine precision and refined at the working precision by Newton on the KKT system of the active set (see *Constraints*). See *Arbitrary-precision convergence* below. |
| `MaxIterations`     | `Automatic` (500) | Iteration limit on the inner loop; `Infinity` removes it (the search then stops only on its goals or when no step makes progress). Every local method emits `FindMinimum::cvmit` ("Failed to converge to the requested accuracy or precision within n iterations.") when its main loop reaches the limit before meeting the goals, and still returns the best iterate; the message routes through the funnel, so `Quiet` silences it and `Check` sees it.  Inner solves of the penalty wrapper and of `NMinimize`'s polish stay silent. |
| `AccuracyGoal`      | `Automatic`    | Digit count `n` ⇒ stop when `\|grad\| < 10^{-n}`. `Infinity` disables. `Automatic` resolves to `WorkingPrecision/2`.  A pair `{a1, a2}` (the reference's goals for the value and the position) uses the looser. |
| `PrecisionGoal`     | `Automatic`    | Digit count `n` ⇒ stop when `\|step\| < \|x\| * 10^{-n}`. |
| `Gradient`          | `Automatic`    | Explicit `{dfdx1, ..., dfdxN}` overrides the symbolic gradient. |
| `StepMonitor`       | `None`         | A held expression evaluated after each step. |
| `Compiled`          | `Automatic`    | `False`: the objective, gradient and constraints are evaluated by the interpreter only (no bytecode, no MPFR programs); `True` / `Automatic` compile when they can (the default). |
| `PerformanceGoal`   | `:> $PerformanceGoal` | Accepted, as the reference lists it; the search is the same. |
| `EvaluationMonitor` | `None`         | A held expression evaluated each time `f` (or any partial) is evaluated. Setting it disables the compiled fast path below (the monitor fires from the interpreter), so it trades speed for the trace. A `Throw` or `Abort[]` raised by either monitor, or by the objective itself, unwinds the call (`Catch[FindMinimum[x^2, {x, 1}, EvaluationMonitor :> Throw["t"]]]` is `"t"`); after it no further user code runs and no convergence message is issued. |

### Evaluation (auto-compilation)

At `MachinePrecision` (the default) the objective **and its exact symbolic
gradient** are lowered to bytecode once over the variables (`compile_expr`, the
same compiler `Compile[]` uses) and evaluated on the register machine at every
trial point, instead of the interpreter (`expr_copy` + one `OwnValue` install
per variable + `evaluate` + `numericalize`). The gradient is the *same*
`∂f/∂x_i` — compiled, not finite-differenced — so the result is unchanged; only
the evaluation engine differs. This is what makes the QuasiNewton / Conjugate
Gradient / Newton loop fast (its cost is dominated by the per-iteration
gradient), and the 1-D Brent path benefits from the compiled value evals. A
user-supplied `Gradient` is compiled the same way; a component `Compile` cannot
lower falls back to the interpreter per component, and a non-finite compiled
result falls back per point — a pure speedup. Typical gains: 1-D transcendental
~3×, 2-D Rosenbrock ~4×, 6-D Rosenbrock ~1.9×. `WorkingPrecision >
MachinePrecision` keeps the exact MPFR interpreter path, and setting
`EvaluationMonitor` disables the fast path so the monitor still fires per
evaluation.

### Diagnostics (stderr)

| Tag                  | Triggered when |
|----------------------|----------------|
| `FindMinimum::argt`    | Wrong arg count. |
| `FindMinimum::ivar`    | Malformed variable spec. |
| `FindMinimum::vecvar`  | Vector-valued variable (deferred). |
| `FindMinimum::badmeth` | Unknown `Method` value. |
| `FindMinimum::badopt`  | Unknown option name or invalid value. |
| `FindMinimum::nimpl`   | Method, constraint shape, or domain restriction not yet supported. |
| `FindMinimum::nlnum`   | `f`, gradient, or constraint did not evaluate to a number. |
| `FindMinimum::nrnum`   | The objective is not a real number at the start: symbolic, or complex (`Sqrt[x]` at `x = -1`, a complex weight).  A long value is shown as a skeleton (`a + <<2998>> + b`), not whole. |
| `FindMinimum::nrlnum`  | The residuals of a sum of squares are not real numbers at the start (complex data `Total[(a Exp[b xs] - (ys + 0.1 I))^2]`, a free symbol); unevaluated, as in the reference. |
| `FindMinimum::precw`   | A machine number in the problem at a `WorkingPrecision` (see *Options*). |
| `FindMinimum::fmgz`    | The objective's value at the start is past the machine range (`FindMinimum[Exp[x], {x, 1000}]`): the result is that arbitrary-precision value at the start, as in the reference.  A trial point that overflows (a value or gradient past the machine range) is a bad point, never the double `inf`: it had leaked into the result (`{inf, {x -> 7.4*^8}}`) and steered `(Exp[800. b] - 1.)^2` to `b = 465163`. |
| `FindMinimum::ucmtd`   | A general constraint with a method that takes none. |
| `FindMinimum::cvmit`   | Inner-loop `MaxIterations` exhausted. |
| `FindMinimum::lstol`   | "The line search decreased the step size to within the tolerance specified by AccuracyGoal and PrecisionGoal but was unable to find a sufficient decrease in the function. You may need more than MachinePrecision digits of working precision to meet these tolerances."  Not issued when the quasi-Newton step that failed is already inside the goals (`max(10^-AccuracyGoal, 10^-PrecisionGoal \|x_i\|)` in every coordinate): that point is converged.  A 3000-term objective written as `Sum[..]`, `r . r`, `Total[..] + 5` or `Log[Total[..]]` reached the minimiser and still reported `lstol`, because its value carries ~1e-13 of rounding. |
| `FindMinimum::dsing`   | Hessian non-positive-definite (Newton). |
| `FindMinimum::infeas`  | Penalty outer loop could not satisfy all constraints. |

### Arbitrary-precision convergence

At `WorkingPrecision -> p` the MPFR QuasiNewton iteration (also NMinimize's
refinement and FindMaximum) converges to nearly the working precision in the
**argmin**, not just in the minimum value:

- **Gradient polish.** After the goals are met (or the line search can no
  longer resolve a decrease of `f`), up to 8 quasi-Newton steps on the
  gradient, `x <- x - H g` with BFGS updates, each accepted only when it
  reduces `|grad|` without raising `f` above its resolution. An `f`-based line
  search cannot resolve `x` beyond half the digits of `f` (`f(x* + d) - f(x*) ~
  |d|^2`); the gradient vanishes linearly, so these steps keep converging.
  Thomson's 5-point energy at `WorkingPrecision -> 60` is now right to 60
  digits (12 before).
- **Line search.** The projected Armijo rule `f(P(x + a d)) <= f0 + c1
  g.(P(x + a d) - x)`; it used to demand a relative decrease of `10^-12`, which
  no step can give within ~`10^-6` of the minimiser, so every MPFR solve
  stopped there with `FindMinimum::lstol`.
- **Curvature.** A BFGS update is skipped only when `s.y <= 2^-p |s| |y|`
  (it was an absolute `10^-12`, which dropped every update once `|s| < 10^-6`).
- **Black-box gradients.** Without a symbolic gradient the central difference
  uses `h = (|x| + 1) 2^(-p/3)` (gradient to `2^(-2p/3)`, was `10^(-p/2)`:
  half the digits), and the polish a 9-point order-8 difference (gradient to
  `2^(-8p/9)`; the former order-4 difference, `2^(-4p/5)`, held the argmax of a
  `WorkingPrecision -> 60` black box to 46-49 digits with every value good to
  60).  Its step `max(|x_i|, 1) 2^(-p/9)` assumes a unit scale; the polish
  measures the truncation error from the differences at `h` and `h/2` and
  shrinks the step per coordinate to balance it against rounding (a function
  with poles at distance 1/2 went from 49 to 56 digits).  The difference
  Hessian that seeds the 1-D polish uses central differences (its error only
  slows the Newton steps), and the polish stops without a further trial once
  `|grad|` is at the rounding level of the differences.
- **Machine precision.** The same final polish (`fm_polish_min`, Newton steps
  on the symbolic gradient or a 5-point order-4 difference, seeded with a
  central-difference Hessian, each step kept only when it stays strictly
  inside the box, lowers `|grad|` and does not raise `f`) runs after
  `"QuasiNewton"`, `"Newton"`, `"ConjugateGradient"`, `"Brent"` and every
  `NMinimize` method on an unconstrained or box-interior optimum of up to 10
  variables.  Their stopping tests compare values of `f`, which resolve the
  minimiser only to ~`Sqrt[$MachineEpsilon]`: the argmin of
  `NIntegrate[Exp[-x] Cos[a Sqrt[x]], {x, 0, Infinity}]` came back `5e-8` off
  (7 digits); now 12.  An optimum on a bound, a general constraint, an integer
  variable or a non-smooth objective (`Max[...]`, where no step lowers
  `|grad|`) is returned as the solver left it.
- **NMinimize.** The MPFR refinement differentiated the objective while the
  variables were still bound to the global search's last point, so the
  gradient was identically 0 and the machine minimiser came back labelled with
  60 digits; it now refines (C4 at 60 digits: 15 -> 58 correct digits).
  Its global search and machine polish run at machine precision (compiled,
  machine goals) whatever the `WorkingPrecision`; only the refinement is MPFR.
  They used to evaluate every trial point in MPFR through the interpreter
  (C4: 1.27 s -> 0.05 s).
- **Newton, ConjugateGradient, PrincipalAxis at MPFR** (2026-12-23). The named
  method runs at the working precision -- no `FindMinimum::nimpl`, no fallback
  to the quasi-Newton method:
  - `"Newton"` (`fm_run_newton_mpfr`): the exact Hessian (the symbolic `D`
    matrix, or the `"Hessian"` sub-option), its upper triangle served by MPFR
    programs like the gradient; a difference Hessian of the gradient only when
    it does not evaluate to real numbers.  A Hessian that is not positive
    definite is shifted by `tau I` (`tau = 10^-3`, doubled) until its Cholesky
    factorisation succeeds -- the machine method's modification -- binding
    bounds are held in the reduced system, and the line search is the MPFR
    projected Armijo search; the polish is seeded with the exact inverse
    Hessian, so the last steps are Newton's.
  - `"ConjugateGradient"` (`fm_run_cg_mpfr`): Polak-Ribière+ with the
    strong-Wolfe search (`c2 = 0.1`, Nocedal-Wright initial step, Powell's
    restart) in MPFR, the projected Armijo search and an `n`-periodic restart
    on a box -- as at machine precision.
  - `"PrincipalAxis"` / `"Powell"` (`fm_run_powell_mpfr`): the machine method's
    direction set, line bracket, replace-direction test and rotated-basis
    restarts, its line minimiser the 1-D method's MPFR Brent
    (`fm_brent_core_mpfr`, bracket-width test only).  The search is
    derivative-free; its final polish uses the symbolic gradient when there is
    one and differences of `f` otherwise.  One variable (`{x, x0, x1}`
    included) is the MPFR Brent search; `{{x, x0, x1}, ...}` with `Automatic`
    is this method at a `WorkingPrecision` too.
  Each ends with the gradient polish, which takes them from the half digits
  their value-based searches resolve to the working precision.  Against mpmath
  at 30 and 50 digits (Rosenbrock, `(x^2 - 2)^2`, `Exp[x] - 2 x`, the box
  problem above, a smooth 5-variable problem) every method gives the minimiser
  to 35+/53+ digits, in 0.05-7 ms (30 digits) and 0.06-19 ms (50 digits).
- **1-D (Brent) at MPFR.** Brent's search compares values of `f`, so it
  locates `x` to half the working digits; it is followed by the gradient
  polish, seeded with the inverse of a difference second derivative.
- **Exact starting values.** `{a, 46/100}` starts the MPFR iteration at
  `46/100` itself, not at the double `0.46000000000000000222`.

### Examples

```mathematica
In[1]:= FindMinimum[(x - 3)^2 + 1, {x, 0}]
Out[1]= {1.0, {x -> 3.0}}

In[2]:= FindMinimum[x Cos[x], {x, 2}]
Out[2]= {-3.28837, {x -> 3.42562}}

In[3]:= FindMinimum[x Cos[x], {x, 7, 1, 15}]
Out[3]= {-9.47729, {x -> 9.52933}}

In[4]:= FindMinimum[Sin[x] Sin[2 y], {{x, 2}, {y, 2}}]
Out[4]= {-1.0, {x -> 1.5708, y -> 2.35619}}

In[5]:= FindMinimum[{x Cos[x], 1 <= x && x <= 15}, {x, 7}]
Out[5]= {-9.47729, {x -> 9.52933}}

(* Chained `lo <= x <= hi` parses as an Inequality[...] node; FindMinimum
   walks its (value, op, value) triples and registers each as a box bound. *)
In[5b]:= FindMaximum[{x Cos[x], 1 <= x <= 15}, {x, 7}]
Out[5b]= {6.36096, {x -> 6.4373}}

In[6]:= FindMinimum[(1-x)^2 + 100 (y-x^2)^2, {{x, 0}, {y, 0}}]
Out[6]= {0.0, {x -> 1.0, y -> 1.0}}

In[7]:= FindMaximum[Cos[x], {x, 0}]
Out[7]= {1.0, {x -> 0.0}}

In[8]:= FindMinimum[(x - 3)^2, {x, 0}, Method -> "ConjugateGradient"]
Out[8]= {0.0, {x -> 3.0}}

(* Arbitrary precision via WorkingPrecision: the 1D Brent and n-D BFGS
   iterations both run in MPFR at the requested precision and the
   returned `{f_min, {x -> ...}}` carries MPFR leaves with that many
   digits. *)
In[9]:= FindMinimum[(x - Pi)^2, {x, 0}, WorkingPrecision -> 50]
Out[9]= {0.0, {x -> 3.1415926535897932384626433832795028841971693993751}}

In[10]:= FindMinimum[x Cos[x], {x, 2}, WorkingPrecision -> 80]
Out[10]= {-3.2883713955908964865125964571235283975158511553846230554230811211040811736596049,
         {x -> 3.42561845948172814647771386218545617769640923939753965919739613085112431446169}}
```

**Wave 5 (2026-11).** An objective that is not a number at the start (`f[x]`, `a x^2`) is `::nrnum`; a variable named twice is `::dupv`; a bracket search still descending after its expansion (unbounded below) is `::cvmit`, with the last iterate returned.

## FindFit

`FindFit[data, expr, pars, vars]` finds numerical values of the parameters
`pars` that make `expr`, a function of the variables `vars`, the best fit to
`data`. It returns `{p1 -> v1, ...}`. Issue #237. Lives in `src/find_fit.c`; the
option model, data reader and linear solver are Fit's (`src/fit.h`).

### Forms

- `FindFit[data, expr, pars, vars]`
- `FindFit[data, {expr, cons}, pars, vars]`: subject to the parameter
  constraints `cons`, which may be equations, inequalities, or logical
  combinations. `{expr, c1, c2, ...}` is the same.
- `FindFit[data, exprspec, pars, vars, "prop" | {"prop1", ...}]`: a property.
- `data` is `{f1, f2, ...}` (coordinates `1, 2, ...`) or
  `{{x1, y1, ..., f1}, ...}` with one coordinate per variable. It may be a
  `List`, a packed `List`, or a visible `NDArray` of rank 1 or 2 with an
  integer or real dtype; all three give the same answer. Exact data is fitted
  in machine numbers.
- A parameter is written in one of four ways:
  - `p`: starts at `1`.
  - `{p, p0}`: starts at `p0`.
  - `{p, p0, p1}`: starts at `p0`.
  - `{p, p0, lo, hi}`: starts at `p0` and is kept in `[lo, hi]`.

  The forms mix freely. Indexed parameters `c[1], c[2]` are allowed.
- `vars` is a symbol or a list of symbols.

### Properties

| Property | Value |
|---|---|
| `"BestFitParameters"` | the rules; the default result |
| `"BestFit"` | `expr /. rules` |
| `"Function"` | `Function[{vars}, expr /. rules]` |
| `"Coordinates"` | the data coordinates |
| `"Response"` | the data response |
| `"PredictedResponse"` | the model at the coordinates |
| `"FitResiduals"` | prediction minus response, as Fit's (the reference's Fit sign) |

The numeric vectors are packed `List`s for a List or packed input, and visible
`NDArray`s for an `NDArray` input. At a `WorkingPrecision` they are at that
precision. The names follow `Fit`'s properties, which `FindFit` shares.

### How it solves (the first arm that applies)

1. **Linear in the parameters.** This is the case when every `D[expr, p]` is
   free of every parameter.
   - The model is `f0 + Σ p_j f_j` and the fit is exactly `Fit`'s problem:
     `fit_coefficients` builds the design matrix `f_j(x_i)` column-wise on
     packed buffers and solves `y - f0` with every norm and regularization
     `Fit` supports.
   - The answer is the global optimum, whatever the start values, and is exact
     under `WorkingPrecision -> Infinity`.
   - `FindFit[d, c0 + c1 x + c2 x^2, ...]` is `Fit[d, {1, x, x^2}, x]` to the
     last digit.
2. **Least squares** (2-norm, no constraint other than parameter bounds,
   regularization absent or quadratic). This is Levenberg–Marquardt.
   - Each iteration forms `J'J` and `J'r` in one sweep over the Jacobian and
     solves the damped `k x k` system by Cholesky, with Nielsen's damping
     update.
   - The damping is scaled by the CURRENT column norms (Marquardt), not
     MINPACK's running maximum.
   - The convergence test is scale-invariant: `‖D δ‖ ≤ 10^-PG ‖D p‖ +
     10^-AG ‖y‖` in that scaling, so a fit to data at 1e-12 or 1e6 gives the
     same shape parameters as at 1. Before this, a parameter near 1e-8 met an
     absolute tolerance at once, and a maximum kept from the start froze the
     others. That gave `{2.52, -0.233, 0.415}` for
     `a (1 + b x + c x^2)` at y ~ 1e-8, against `{1.0002, 1.9995, 0.49996}`.
   - When the column-scaled Gram matrix is ill-conditioned (reciprocal
     condition `< 1e-10`), that iteration uses a Householder QR of `J`, which
     does not square the condition number.
   - Bounds freeze a parameter held on its bound and project the step. Bounds
     can come from `{p, p0, lo, hi}` (±Infinity allowed) or from constraints
     that are only simple bounds on single parameters (`a <= 1`,
     `0 < b < 0.29`, and conjunctions of those). Each bound is kept EXACT, so
     at a `WorkingPrecision` the refinement clamps at the bound's own value:
     `b <= 1/10` holds to every digit, where it had held only to the double
     0.1.
   - A quadratic regularizer is appended to the residual as `Sqrt[λ] G p`.
   - A final step below the goals is accepted when `‖r‖²` does not rise beyond
     its rounding (`~ eps ‖y‖ ‖r‖`). `F` changes as the square of the step, so
     rejecting that step threw away the last ~1e-9 of the parameters.
3. **Convex non-smooth objectives** (1-norm, Huber, deadzone data; LASSO /
   TotalVariation with quadratic regularizers) without constraints. These use
   iteratively reweighted least squares over the compiled, weighted LM
   (`fit_convex.h`).
   - The weights are `ρ'(t)/2t`, with the kink smoothed by ε and ε tightened
     once each level settles.
   - A deadzone term is split exactly as
     `Max[0, |t| - α] = |t - α|/2 + |t + α|/2 - α`, which is one weighted row
     with a shift.
   - It finishes with sequential linear programming. The residuals are
     linearised, the exact active-set polish runs (with a local vertex search
     for piecewise-linear objectives), and each step is kept only if the true
     objective drops.
   - A 1-norm fit at 10^4 points takes 0.1 s; the explicit objective took
     7.1 s. It also works for a model that only evaluates at numbers
     (`f[x_?NumericQ]`).
   - `Method -> "Newton"` on these objectives gets `FindFit::nsmooth` and
     this solver.
4. **Everything else** goes to `FindMinimum` or `NMinimize`: a max-norm or user
   norm function, a user regularizer, general constraints, an explicit
   FindMinimum method, or `Method -> NMinimize`.
   - **Smooth objectives** get an opaque objective
     `Internal`FindFitObjective[id, p1, ...]`, evaluated here on the residual
     buffer, and an exact gradient `Internal`FindFitGradient[id, j, ...]`: `J'`
     times the derivative of the norm, plus the symbolic gradient of the
     regularizer. Neither is a per-point symbolic sum, which made
     `FindMinimum[Total[(model - y)^2], ...]` cost 2.4–5.5 s on 10^5 points
     (its symbolic gradient alone was 1.6 million leaves).
   - **Non-smooth objectives** (the max-norm, or a user `normf`, penalty or
     regularizer with a kink head: Abs, Max, Clip, Ramp, If, ...) are written
     out explicitly, so FindMinimum sees and handles the `Abs` / `Max` kinks.
     Under `Method -> Automatic` a NelderMead polish then decides, and the
     lower objective wins. A gradient search on its own stopped on a kink
     (1-norm 0.4181 against the optimum 0.4175).
   - **The max-norm** (up to 5000 points) is solved as its epigraph,
     `min t + R(p)` subject to `-t <= r_i(p) <= t`, which is smooth: with a
     Tikhonov term every search on `Max[Abs[r]]` had stopped 0.16% above the
     optimum. Unregularized and unconstrained, a **Remez finish** follows:
     Newton on the k + 1 largest residuals held at `±h`, which reaches exact
     equioscillation (a maximum residual of `0.05000000000000` where the
     epigraph solve alone left `0.0500012`).
   - **Constraints in every arm.** A single-parameter bound (`b <= 1`, a box
     `{b, 0, -5, 1}`) is projected in the least-squares arm and passed to
     every other arm as a constraint (FindMinimum's two-sided box, or an
     inequality; NMinimize gets both).
   - **A disjunctive constraint** (`a > 1 || b > 2`, and `Xor` / `Nand` /
     `Nor` / `Not` / `Implies` after `LogicalExpand` to disjunctive normal
     form) goes to NMinimize.
   - **`Method -> "Newton"`** on a sum of squares is Gauss–Newton, i.e. the
     least-squares arm. On any other smooth objective it gets the explicit
     objective, which can be differentiated twice.
   - **A gradient method on a non-smooth objective** (`"LevenbergMarquardt"`,
     `"Newton"`, `"QuasiNewton"`, `"ConjugateGradient"`, `"Gradient"`, and
     every FindMinimum method but the derivative-free `"NelderMead"`,
     `"Powell"`, `"PrincipalAxis"`, `"Brent"`, `"COBYLA"`, `"COBYQA"`):
     `FindFit::nsmooth`, then the `Automatic` route above. Those methods stop
     on a kink: Newton on a max-norm fit ended at a maximum residual of 1.95
     against 0.05.

**Scaling.** Levenberg-Marquardt is invariant to scaling the residual vector
and the parameters, and FindFit keeps its arithmetic in range accordingly:
- Data far outside `[1e-100, 1e100]` has its residuals scaled by a power of
  two (at 1e-200 the sum of squares underflowed to 0 and the start point came
  back unchanged; at 1e200 it overflowed).
- Jacobian columns of very different sizes are equilibrated before `J'J` is
  formed.

**Complex data** with a model linear in the parameters (and no constraints,
options or properties) is Fit's complex least squares:
`FindFit[{{0, 1. + I}, {1, 2. + 2 I}, {2, 3. + 3 I}}, a + b x, {a, b}, x]` is
`{a -> 1. + 1. I, b -> 1. + 1. I}`. A complex-valued linear model on real data
(`a Log[-1 - x]`) also gets its complex answer, as in the reference.

**The residual and Jacobian** are evaluated in the cheapest tier that works:

1. A program compiled with the variables as rank-1 machine arrays.
2. A scalar program run over the points.
3. The interpreter with the variables bound to packed columns.
4. The interpreter point by point.

The Jacobian columns are `D[expr, p_j]`, or the `Gradient` option, or central
differences (for `Gradient -> "FiniteDifference"`, or when `D` does not reduce
to numbers, as for an opaque `f[x_?NumericQ]`). **Expensive subexpressions
shared** by the model and its derivative columns are compiled once and cached
at the last parameter point. For `a E^(-k x) + c` that is `E^(-k x)`. An
accepted trial point then hands its transcendentals to the Jacobian, so an
iteration costs one `Exp` pass instead of three.

**WorkingPrecision** above machine precision solves at machine precision first,
then refines:

- Arms 1–2 take Gauss–Newton steps, each solved by `LeastSquares` at the
  working precision, over the data realised from the user's original values
  (exact data keeps every digit). The steps are **projected**: a parameter on
  its bound whose step points out of the box is held there, and its column is
  dropped from that solve. Clamping after a full step had left `a = 0.624996`
  for `5/8` with `b <= 1/2` active. A model that evaluates only on numbers
  (`f[a_?NumericQ, x_?NumericQ]`) is evaluated point by point, its Jacobian
  by central differences at the working precision.
- Arm 3 runs FindMinimum's arbitrary-precision path on the explicit objective.
- A non-smooth objective cannot be refined by that smooth method, so it keeps
  the machine answer with `FindFit::nsmooth` rather than show 30 digits of
  which most are wrong.

### Options

| Option | Default | Notes |
|---|---|---|
| `AccuracyGoal`, `PrecisionGoal` | `Automatic` (= WorkingPrecision/2) | step `‖D δ‖ ≤ 10^-PG ‖D p‖ + 10^-AG ‖y‖` (scale-invariant), and the relative decrease of `‖r‖²`; the WorkingPrecision refinement aims at the working precision itself |
| `MaxIterations` | `Automatic` (= 500) | `Infinity` allowed; `FindFit::cvmit` when reached, with the best point |
| `Method` | `Automatic` | see below |
| `Gradient` | `Automatic` | `{∂expr/∂p1, ...}` or `"FiniteDifference"` |
| `EvaluationMonitor`, `StepMonitor` | `None` | evaluated with the parameters bound to numbers |
| `WorkingPrecision` | `Automatic` | machine, or the precision of MPFR data; `n`; `Infinity` (linear models only) |
| `NormFunction` | `Norm` | as for `Fit` |
| `FitRegularization` | `None` | as for `Fit` |

`Method` accepts these values:

- `Automatic`: the arms above.
- `"LevenbergMarquardt"`: the least-squares arm, even for a linear model.
  `"GaussNewton"` is accepted as an alias.
- `"Newton"`.
- `NMinimize` or `"NMinimize"`, or `{"NMinimize", Method -> m}` to pass
  NMinimize a method.
- `"QuasiNewton"`, `"ConjugateGradient"`, `"PrincipalAxis"`, and every other
  `FindMinimum` method name: FindMinimum with that method.

### Messages

| Message | Cause |
|---|---|
| `FindFit::fitd` | the data is not a rectangular array of real numbers (complex data with a model that is not linear in the parameters included) |
| `FindFit::fdss` | the number of coordinates does not match the number of variables |
| `FindFit::fitp` | a bad, repeated or empty parameter specification, a parameter that is also a variable, or one that is not a free symbol (`Pi`, a symbol with a value) |
| `FindFit::fitc` | a constraint in a symbol that is not a parameter (the variable, a typo) |
| `FindFit::ivar` | a variable that is neither a symbol nor indexed (`t[1]` is a variable), or a non-symbol in the parameter list: `{a, Pi}` and `{a, 1}` are lists of two parameters, as in the reference, not one spec |
| `FindFit::argrx`, `FindFit::nonopt`, `FindFit::optx` | arguments or options |
| `FindFit::prop` | an unknown property |
| `FindFit::nrnum` | the model is not real at the starting values |
| `FindFit::cvmit` | `MaxIterations` reached |
| `FindFit::lstol` | no decrease of the residual available above the goals |
| `FindFit::nsmooth` | a non-smooth fit kept at machine precision, or a gradient method on a non-smooth objective (solved by the non-smooth route instead) |
| `FindFit::wprec`, `FindFit::norm`, `FindFit::reg` | option values |

A `Throw` or `Abort[]` from a monitor or from the model itself unwinds FindFit:
`Catch[FindFit[..., EvaluationMonitor :> Throw[v]]]` is `v`, and no message
follows the unwind.

Messages from FindMinimum and NMinimize carry the `FindFit` head. Everything
routes through `mth_message`, so `Quiet` and `Check` see it. A malformed call
stays unevaluated.

### Performance

Measured against scipy `curve_fit` (numpy 2, MINPACK) and wolframscript
`FindFit`, all on the same machine (re-measured at v0.7384, after both
adversarial rounds; Mathilda's large-n numbers are within noise of v0.7374's
when both are timed back to back):

| Problem | Mathilda | scipy | wolframscript |
|---|---|---|---|
| `a Exp[b x]`, 9 points | 78 µs | 288 µs | 500 µs |
| `a x^2 + b x + c`, 9 points | 21 µs | 236 µs | 183 µs |
| `a Exp[-k x] + c`, 10^5 points | 28 ms | 29 ms (analytic jac) | 119 ms |
| `a Exp[-k x] + c`, 10^6 points | 142 ms | 485 ms | 1.86 s |
| `A Sin[w t + p]`, 10^5 points | 32 ms | — | 138 ms |

FindMinimum on the same data written as a sum of squares,
`Total[(a Exp[b xs] - ys)^2]` with 10^5 points, is 0.13 s with
`"LevenbergMarquardt"` and 0.5 s with Automatic (the reference: 13 s each), through
the residual templates above.

The profile that led here also found `E^x` on a packed array taking the
interpreter's element-by-element path, ~70× slower than `Exp`. It now uses
`Exp`'s buffer kernel and is bit-identical to `Exp[x]`. In compiled code
`E^x` lowers as `Exp[x]`, 2.5× faster than `pow`.

### Examples

```mathematica
In[1]:= d = Table[{x, 2. Exp[0.3 x] + 0.05 (-1)^x}, {x, 0, 8}];
In[2]:= FindFit[d, a Exp[b x], {a, b}, x]
Out[2]= {a -> 1.99743, b -> 0.300281}

In[3]:= FindFit[{1, 4, 9.2, 15.8}, a x^2 + c, {a, c}, x]
Out[3]= {a -> 0.989147, c -> 0.0813953}

In[4]:= FindFit[Table[{t, 1.5 Sin[2. t + 0.4]}, {t, 0., 3., 0.25}],
                A Sin[w t + p], {{A, 1}, {w, 1.8}, {p, 0}}, t]
Out[4]= {A -> 1.5, w -> 2.0, p -> 0.4}

In[5]:= FindFit[d, {a Exp[b x], 0 < b < 0.29}, {a, b}, x]
Out[5]= {a -> 2.14183, b -> 0.29}

In[6]:= FindFit[d, a Exp[b x], {a, b}, x, NormFunction -> (Norm[#, Infinity] &)]
Out[6]= {a -> 2.0, b -> 0.3}

In[7]:= FindFit[d, a Exp[b x], {a, b}, x, WorkingPrecision -> 30]
Out[7]= {a -> 1.9974328293012756333528457991, b -> 0.30028050275104368607220671137}

In[8]:= FindFit[{1, 3, 5, 8}, a + b x, {a, b}, x, WorkingPrecision -> Infinity]
Out[8]= {a -> -3/2, b -> 23/10}

In[9]:= FindFit[d, a Exp[b x], {a, b}, x, {"BestFit", "FitResiduals"}]
Out[9]= {1.99743 E^(0.300281 x), {-0.0525672, 0.0472911, -0.0526353, ...}}
```

## NMinimize / NMaximize

Numerical **global** optimisation.  Implemented natively in C in
`src/numerical_calculus/findmin.c`, layered on the `FindMinimum` machinery (it reuses the same
`Block`-style variable binding, `{f, cons}` constraint parsing, penalty/BFGS
local solvers, MPFR path, and result construction).  Both are `Protected` but
**not** `HoldAll` (matching the reference's `Attributes[NMinimize] == {Protected}`);
their variables must be unbound symbols, and an assigned optimization variable
makes the call return unevaluated with `NMinimize::ivar`.  `NMaximize[f, ...]` is a thin wrapper around
`NMinimize[-f, ...]` that negates the objective value before returning.

Where `FindMinimum` descends from a single start point to the nearest local
minimum, `NMinimize` runs a stochastic global search over a bounded region and
then polishes the best point with the exact local solver.

The search region always lies inside the box constraints: a `{x, xmin, xmax}`
interval only seeds the search and is dropped where it contradicts a bound
(`NMinimize[{x^2, x > 5}, {x, 0, 1}]` is `{25., {x -> 5.}}`), a degenerate box
`x >= 3 && x <= 3` is not widened, and an integer variable's bounds round
inward (`x <= 7.5` allows at most 7).  When the best point of an unbounded
integer coordinate sits on the edge of the search region, the region is grown
and the search repeated (`(x - 50)^2` over the integers finds `x -> 50`).  An
objective that is never a real number at any sampled point (`a x - x^2` with a
free `a`) gives `NMinimize::nnum` / `NMaximize::nnum` and stays unevaluated.

**The default region is a start region, not a bound** (second audit,
2026-12-23).  A coordinate with no box bound or interval hint is sampled in
`[-10, 10]` (an open side of a one-sided box, 20 beyond the bound), but its
polish is free, and the quasi-Newton polish now travels (its step was capped at
1 per iteration: `Abs[x - 777.7]` answered `x -> 210`, `Log[1 + (x - 1.*^4)^2]`
the non-stationary `x -> 10.04`).  When the polished best point leaves its
region, or a widened region improves the best value, the soft sides of the
region are widened to 10x the distance of the best point and the search is
re-run, up to four times: `Cos[x/100] + (x/5000 - 1)^2` reaches the global
minimum `-0.99669384` at `x -> 4712.62`, `Abs[x - 500] + Abs[y + 400]` is `0`.

**Unbounded problems** are `NMinimize::ubnd` ("The problem is unbounded.") and
`{-Infinity, {x -> Indeterminate, ...}}` (`NMaximize`: `{Infinity, ...}`), as in
the reference: when the polish's line search finds the objective falling
without bound, when the best point still escapes after the last widening or
keeps moving out at the region's own scale (`x + y^2`), or when a feasible polish
ends where the double grid is coarser than 0.1 (`|x| > 1e15`) still descending
along the way it came (`{x - y, x + y == 1}`, which the penalty polish used to
leave infeasible: `NMinimize::nsol`).  `NMinimize[x, x]` was `{-210., ...}`.  A
constrained polish whose penalty schedule ends infeasible is retried by SQP from
the same start (kept only on a Deb improvement).  An unbounded integer
coordinate now gives the same `{-Infinity, ...}` result (it stayed
unevaluated).

**Constraints with other connectives.** `Xor`, `Nand`, `Nor`, `Implies`,
`Equivalent` and `Not` are put in disjunctive normal form (`LogicalExpand`), whose
`Or` the search handles as a disjunction; `{f}` is the objective with no
constraints.  An unknown method is `NMinimize::bdmtd` (was `::nimpl`).

### Minimax objectives (`Max[p_1, ..., p_m]`)

An objective that evaluates to `Max` of two or more smooth pieces -- a discrete
best-approximation problem `Max[Abs[f(x_k) - p(x_k; c)]]`, or `Norm[v,
Infinity]` (which evaluates to that form) -- is non-smooth exactly at its
minimum, where several pieces tie; the quasi-Newton polish stalls there a few
digits short (the SIAM problem 5 discrete minimax, 128 complex moduli over 8
coefficients: 7.6 digits).  After the global search (no general constraints,
continuous variables) the best point is re-solved in **epigraph form**
`min t s.t. p_k <= t` by the SQP solver (`"SLSQP"`), with every constraint and
gradient compiled: a real `Abs[e]` piece (`ComplexExpand[Im[e]] == 0`) becomes
`±e - t <= 0`, a complex one `Sqrt[Re[e]^2 + Im[e]^2] - t <= 0` (convex for `e`
affine; the squared form `q - t^2` puts negative curvature on `t` and the SQP
zig-zagged), any other smooth piece `p - t <= 0`.  The pieces within a relative
gap of the maximum then form an **active set**, and Newton's method (Gauss-Newton
when more pieces tie than there are unknowns `n + 1`) on `piece_k = t` (`q_k =
t^2` for a modulus) solves it -- in 53-bit MPFR for a machine result, at the
working precision for `WorkingPrecision > MachinePrecision`.  When FEWER pieces
tie than there are unknowns -- a real function on a conjugate-symmetric point
set fitted with complex coefficients -- those equations are under-determined,
and Newton runs on the full KKT system in `(x, t, λ)` instead
(`Σ λ_a ∇F_a = 0`, `1 + Σ λ_a ∂F_a/∂t = 0`, `F_a = 0`; the Hessians of the
active pieces differentiated on first use).  The gap is widened
over `1e-10 .. 1e-4` until a set solves; an over-full set is retried with one or
two pieces dropped (the Remez exchange).  The answer is **certified**, never
trusted: zero residual on the set, no piece above `t` at the refined point, and
in the square case non-negative KKT multipliers (`J^T λ = -e_t`); otherwise the
previous answer (BFGS, or the MPFR quasi-Newton) stands.  The variables are
taken real.  Results: SIAM C5 14 digits / 1.5 s (scipy differential_evolution
11 digits / 19 s), at 60 digits 50 / 1.8 s (was a timeout); the ten holdout
discrete-minimax problems 13-15 digits at machine precision and 50 at 60
digits (scipy 11-12; was 7-10 digits, and 3 of the 60-digit rows timed out).
`FindMinimum` (`Method -> Automatic`, no general constraints) takes the
same epigraph solve from its start point, and the same Newton refinement at
`WorkingPrecision`.

### Forms

- `NMinimize[f, x]` -- global minimum with respect to one variable.
- `NMinimize[f, {x, y, ...}]` -- global minimum over several variables.
- `NMinimize[{f, cons}, vars]` -- constrained global minimum.  `cons` may be
  a single constraint, an `And[...]` of constraints, or — as the reference
  allows — additional list elements `{f, c1, c2, ...}` that are implicitly
  `And`-ed.
- `NMaximize[...]` -- same forms; maximises `f`.

Variables may be given bare (`x`), as a starting interval (`{x, xmin, xmax}`,
used to seed the search region), with an integer domain
(`Element[x, Integers]`, in the variable list or the constraints), or as
**indexed variables** `x[i]`.  Because the arguments are evaluated normally
(`NMinimize` is not `HoldAll`), a generator that produces the variable list —
`Table[x[i], {i, 1, n}]`, `Array[x, n]` — has already expanded to the concrete
list `{x[1], ..., x[n]}` when the driver runs (an unevaluated generator that
still reaches it is expanded once with the variable head localized); a
`Table[...]` constraint list is treated as an implicit `And`.  For the same
reason starting intervals and bounds written with iterator variables
(`Table[NMinimize[{(x-a)^2, -5 <= x <= 5}, x], {a, {1, 2}}]`) evaluate.
Indexed variables are internally rewritten to fresh scalar symbols for the
search and mapped back in the result, so `Rule`s come back keyed by the
original `x[i]`.  This makes the standard `n`-dimensional benchmarks (e.g. the
Rosenbrock valley `Sum[100 (x[i+1]-x[i]^2)^2 + (1-x[i])^2, {i, 1, n-1}]` over
`Table[x[i], {i, 1, n}]`) express directly.

The problem and the variable spec may also be supplied through a bound symbol —
`prob = {f, cons}; vars = Table[x[i], {i, 1, n}]; NMinimize[prob, vars]`. Such
a symbol is resolved (with the variable heads localized) so its `{f, cons}`
list or variable list is exposed and then handled
exactly as if written inline; a genuinely unbound symbol stays a single
optimization variable (`NMinimize[f, x]`).  (Ordinary evaluation already
resolves such symbols before the driver runs; the driver's own resolution is a
defensive fallback for a symbol that reaches it unevaluated.)

### Output

`{f_min, {var1 -> v1, ...}}`.  Integer-domain variables come back as exact
integers.  If the feasible set is empty, the result is
`{Infinity, {var1 -> Indeterminate, ...}}`.

### Constraints and domains

Constraints are the same relational/boolean forms `FindMinimum` accepts:
`==`, `<`, `<=`, `>`, `>=`, chained inequalities, and their `And`
combinations — plus disjunctive `Or` combinations, which `FindMinimum` does not
accept (see below).  Bare-variable inequalities against a constant become **box
constraints** (used both to bound the search region and to project during the
local polish); other inequalities and equalities are handled with **Deb's
feasibility rules** during the global search (a feasible point always beats an
infeasible one; among feasible points the smaller objective wins; among
infeasible points the smaller total violation wins) and with the
quadratic-penalty local solver during the polish.  Integer variables
(`Element[x, Integers]`) are searched on the integer lattice and refined by
integer coordinate descent.  A domain declaration may name **several variables
at once**, written either as `Element[x | y, Integers]` (Alternatives) or
`Element[{x, y}, Integers]` (List); each named variable gets the domain, exactly
as the reference does.  The declaration is accepted in the variable list or the
constraints, and every member must be one of the optimization variables (a
declaration on any other symbol is left in place and rejected as unenforceable).

**Disjunctive (`Or`) constraints.**  A constraint `c1 || c2 || ...`, at the top
level or nested inside an `And`, is feasible when **at least one** branch holds.
Each branch may itself be a single comparison, a chained inequality, or an `And`
of those.  A disjunction is scored by its **minimum-branch penalty** — the
smallest of the branches' squared-violation penalties, which is `0` exactly when
some branch is satisfied — so Deb's feasibility rules select it during the global
search with no extra weighting.  The derivative-free global engines
(DifferentialEvolution / SimulatedAnnealing / NelderMead / RandomSearch) consume
the non-smooth `min` directly; the smooth local polish folds in each
disjunction's currently-active (minimum-penalty) branch so it refines *within*
the feasible region the point already occupies, and the post-polish feasibility
gate keeps the reported point feasible.  For example,
`NMinimize[{(x^2+y-11)^2+(x+y^2-7)^2, (x-3)^2+(y-2)^2<=0.1 || (x+2.8)^2+(y+3.1)^2<=0.1}, {x, y}]`
returns the Himmelblau minimum `0` at `(3, 2)`, the branch that contains it, and
`NMinimize[{x^2, x<=-2 || x>=2}, x]` returns `4` at `x = ±2` — the branch
boundary, not the infeasible `x = 0` in the gap between branches.  (`FindMinimum`,
whose gradient penalty method requires a smooth penalty, solves each branch of
the disjunctive normal form separately and keeps the best feasible one.)

For a **mixed-integer** problem whose feasible region lies outside the default
`±10` search span, the polish adds a continuous-relaxation recovery step: it
solves the continuous relaxation (the integer variables relaxed to reals, every
coordinate free of the sampling region) to locate the basin, rounds the integer
coordinates, then refines the continuous coordinates with the integers pinned.
The relaxed point is adopted only when it is a Deb-improvement, so it can never
worsen the region-confined result.  This lets e.g.
`NMinimize[{(x-15)^2 + (y-3)^2, Element[y, Integers]}, {x, y}]` recover the
optimum at `(15, 3)` even though `x = 15` is far outside the sampling box.

**Adaptive region expansion.**  When the default `±10` sampling region contains
no feasible point at all — common when the feasible set's location is implied by
nonlinear constraints rather than stated as variable bounds — the fully-unbounded
coordinates are grown by successive powers of ten (up to `±10^5`) and the search
is retried, so the feasible region is found instead of reporting
`{Infinity, ...}`.  Only fully-unbounded coordinates grow; a coordinate carrying
a box bound or a starting-interval hint keeps its resolved region.  The first
attempt is the base region with the base seed, so a problem already feasible
there is solved identically to before; expansion triggers only to rescue
infeasibility and stops at the smallest region that yields feasibility (so it
does not drift into far basins).  Thus
`NMinimize[{(x-50)^2 + (y-40)^2, x + y >= 80}, {x, y}]`, whose feasible set lies
wholly outside `±10`, returns the optimum `(50, 40)`, while a genuinely
infeasible problem (e.g. `x^2 + 1 <= 0`) still returns `{Infinity, ...}`.

A problem that is genuinely **unbounded below** returns whatever feasible point
the (bounded) search settles on; supplying explicit variable bounds (as the
standard engineering MINLP benchmarks do) both bounds the objective and pins the
intended optimum.  For instance the pressure-vessel MINLP written without its
non-negativity bounds is unbounded below (its true global minimum is a large-
negative non-physical point), so it returns a feasible point rather than the
textbook physical optimum until the standard bounds
`1 <= x1, x2 <= 99 && 10 <= x3, x4 <= 240` are added.

**Integer coordinates on an unbounded side** whose best point sits on the edge
of the search region widen that side geometrically (ten times the region's
width, up to sixteen times, to the end of the double integer grid at 2^53)
and the search is re-run; still on the edge after the last widening is
`NMinimize::ubnd` with `{-Infinity, {x -> Indeterminate}}`.  The former
additive growth reached only ~1.1e5: `NMinimize[{(x - 10^6 - 0.3)^2,
Element[x, Integers]}, x]` was `::ubnd`; it is `{0.09, {x -> 1000000}}`.

**Region constraints** `Element[{x, y, ...}, reg]` become the region's
inequalities (`Disk`, `Ball`, `Rectangle`, `Cuboid`, `Interval`, `Triangle`, a
convex `Polygon`, and any region `RegionMember` writes as inequalities): the
reference's `NMinimize[{x + y, {x, y} ∈ Disk[]}, {x, y}]` is `-Sqrt[2]`.

**WorkingPrecision with machine numbers.**  NMinimize evaluates its arguments,
so a machine number the objective reaches (a literal, or a symbol's value) is
in it already; the refinement at the working precision used it and reported a
value right to 17 digits as 30.  Now `NMinimize::precw` ("The precision of the
argument function (f) is less than WorkingPrecision (30).", once) and the
refinement runs with those numbers extended to the working precision, as the
reference does; the global search keeps the machine objective.

Not yet supported (emit `NMinimize::nimpl` and abstain / fall back): vector and
matrix variables (`Vectors[n, dom]`, `Matrices`), a non-convex polygon and other
geometric regions without an inequality form,
`VectorGreaterEqual`, domains other than
`Integers`/`Reals`, and disjunctive (`Or`) constraints or integer domains at
`WorkingPrecision > MachinePrecision`.

### Methods

| `Method ->` | Engine |
|-------------|--------|
| `Automatic` | `"DifferentialEvolution"`, tuned for robustness (scipy-style): Latin-hypercube population initialisation, current-to-best/1 mutation, a per-generation dithered scaling factor `F ~ U[0.5, 1.0]`, a `15·d` population, best-of-`4` independent runs (distinct seeds, keep the best), and a dimension-scaled budget (see below). These apply only under `Automatic`; naming the method explicitly keeps the plain configuration below bit-for-bit. Deterministic for a fixed `"RandomSeed"` |
| `"DifferentialEvolution"` | DE/rand/1/bin with Deb feasibility selection, fixed `F`, `10·d` population (default) |
| `"NelderMead"` | downhill-simplex; each restart's vertex polished into its basin minimum, deepest kept |
| `"RandomSearch"` | multiple random starts, each refined by the local solver, best local minimum kept |
| `"SimulatedAnnealing"` | Metropolis search with geometric cooling |
| `"SHGO"` | Simplicial Homology Global Optimization: sample the box, build a graph, start one local search per minimizer-pool vertex (see below) |
| `"DualAnnealing"` | Generalized Simulated Annealing: a heavy-tailed visiting distribution and a generalized Metropolis rule with reannealing, plus a local search after each Markov chain (see below) |
| `"DIRECT"` | DIviding RECTangles: a deterministic Lipschitzian search that normalizes the box to the unit hypercube and repeatedly subdivides the "potentially optimal" cells; no derivatives, no random seed (see below) |
| `"BasinHopping"` | Monte-Carlo minimization: perturb → local-minimize ("quench") → Metropolis-accept on the minimized energies, with an adaptive step size (see below) |

`"DifferentialEvolution"` keeps every trial point inside the box by *bounce-back*
reinitialisation — a mutant that overshoots a bound is redrawn at random between
its base vector and the violated bound — rather than clamping to the bound.
Clamping would pile members onto the wall, collapse that coordinate's mutation
differentials to zero, and strand the search there whenever a box-constrained
optimum lies in the interior (e.g. the Schwefel function, optimum at
`x_i = 420.97` inside `[-500, 500]`).

On a continuous problem the local polish is a **multi-start** over the final
population, not a single refinement of the global best: the best `Min[2·d, 50]`
*distinct* members (deduplicated by basin) are each polished into their basin
minimum and the deepest is kept. Polishing only the single best strands DE in
whichever basin that one member occupied, so a larger population or a shorter run
— both of which leave the population less converged — could report a *worse*
optimum; ranking basins by their minima instead makes the result improve, not
degrade, with `"SearchPoints"`. On Griewank-10 over `[-600, 600]` the plain
`Method -> "DifferentialEvolution"` reaches the global `0` (the reference reports
`~0.175`). `"PostProcess" -> False` disables it and returns the raw global best;
mixed-integer problems keep the single driver polish so their integer-descent cost
is unchanged.

All four multi-start engines share this principle: **polish each independent
start into its basin minimum and keep the deepest, ranking by local minima rather
than by the raw search point that found the basin.** `"RandomSearch"` always did
(one local solve per start). `"SimulatedAnnealing"` polishes each of its
`Min[2·d, 50]` chains, `"NelderMead"` each of its `Min[2·d, 20]` restarts, and
`"DifferentialEvolution"` the distinct members of its final population. The one
engine this cannot rescue is `"RandomSearch"` itself: with no global move, pure
multi-start local search only finds basins a random start lands near, so on a box
far wider than the optimum's basin (Griewank over `[-600, 600]`, where the central
bowl is `~10⁻¹¹` of the 10-D volume) no attainable start count reaches it —
`"DifferentialEvolution"` / `"SimulatedAnnealing"` are the engines for that shape.

**Automatic vs. explicit `"DifferentialEvolution"` — the default budget.**
The DE *population* is Storn & Price's `10·d` clamped to `[15, 200]`, the same
whether `"DifferentialEvolution"` is named explicitly or selected via
`Method -> Automatic` — the textbook default, so high-dimensional problems get the
population DE actually needs (a 20-D problem runs 200 members, not the 40 the
explicit form was previously clamped to). The two differ only in the *generation*
budget: `Method -> Automatic` (i.e. no `Method`) scales it with dimension, `150·d`
generations, where the explicit form keeps a flat `100`. Deceptive multimodal
landscapes (e.g. the 10-D Michalewicz function, whose `Sin[...]^20` ridges are
near-flat elsewhere so the local post-polish cannot rescue a weak basin) need far
more search than the flat budget provides; the larger automatic default lets the
plain call reach a good basin. This costs nothing on easy problems — the
convergence early-break stops each run as soon as the feasible sub-population
collapses to tolerance, so low-dimensional and convex problems finish in the same
time as before. Naming `"DifferentialEvolution"` explicitly (or supplying your own
`SearchPoints` / `MaxIterations`) selects the flat generation budget; the search
still uses a fixed default PRNG seed, so a seeded run stays reproducible.

A method may carry sub-options as a list, e.g.
`Method -> {"DifferentialEvolution", "SearchPoints" -> 30,
"ScalingFactor" -> 0.6, "CrossProbability" -> 0.9, "RandomSeed" -> 7}`.
The search uses a deterministic PRNG with a fixed default seed, so results are
reproducible; `"RandomSeed"` overrides it.

Recognised sub-options:

| Sub-option | Applies to | Meaning |
|------------|-----------|---------|
| `"SearchPoints" -> n` | DE, NelderMead (restarts), RandomSearch (starts), SimulatedAnnealing (restarts), SHGO (sampling points), DualAnnealing (independent chains), BasinHopping (independent multi-start runs) | population / restart / start / sample / chain / run count, honored verbatim (NelderMead and RandomSearch were silently capped at 20 / 40 before; an explicit value is now always run). Automatic defaults: DE population `Clip[10·d, {15, 200}]` (Storn & Price's 10n) under an explicit `"DifferentialEvolution"`, and the larger `Clip[15·d, {20, 300}]` (scipy's `popsize·d`) under `Method -> Automatic`; SimulatedAnnealing `Min[Max[2·d, 12], 50]` annealing chains; NelderMead `Min[2·d, 20]` simplex restarts; RandomSearch `Clip[8·d, {4, 40}]` starts; SHGO `100` sample points (scipy's `n`); DualAnnealing `1` chain (scipy's single-run default) and BasinHopping `2` independent chains (scipy runs 1; see the BasinHopping reliability note) |
| `"SamplingMethod" -> m` | SHGO | `"Simplicial"` (default), `"Sobol"`, or `"Halton"` — how the box is sampled and its connectivity graph built (see below). An unknown value warns (`NMinimize::sopt`) and keeps `"Simplicial"` |
| `"Iterations" -> k` | SHGO | sampling/refinement rounds (scipy's `iters`, default 1); each round grows the complex and re-pools, stopping early once no new local minimum appears. A positive integer, or `Automatic`/`None` for the default; an invalid value warns (`NMinimize::sopt`) |
| `"VisitingParameter" -> qv` | DualAnnealing | Tsallis visiting-distribution shape `q_v` (scipy's `visit`, default 2.62); `q_v → 1` is Gaussian (classical SA), 2 is Cauchy (fast SA), `> 2` gives the heavy tails of GSA. A real in `(1, 3]`; an out-of-range or non-real value warns (`NMinimize::sopt`) and keeps 2.62 |
| `"AcceptanceParameter" -> qa` | DualAnnealing | generalized-Metropolis acceptance shape `q_a` (scipy's `accept`, default -5); more negative means a smaller uphill-acceptance probability. A real in `[-1e4, -5]`; an invalid value warns (`NMinimize::sopt`) and keeps -5 |
| `"InitialTemperature" -> T0` | DualAnnealing | initial (and post-reanneal) visiting temperature (default 5230); a positive real, else warns (`NMinimize::sopt`) and keeps 5230 |
| `"RestartTemperatureRatio" -> r` | DualAnnealing | reanneal (reset the temperature to `T0`) once the visiting temperature falls below `T0 · r` (default `2·10⁻⁵`); a real in `(0, 1)`, else warns (`NMinimize::sopt`) |
| `"LocalSearch" -> b` | DualAnnealing | run the local search after each Markov chain (scipy's `no_local_search` inverted; default `True`). `True`/`False`, or `Automatic`/`None` for the default; else warns (`NMinimize::sopt`). `False` leaves pure Generalized Simulated Annealing (the final `"PostProcess"` polish still applies unless it too is off) |
| `"LocallyBiased" -> b` | DIRECT | `True` (default) is DIRECT-L (Gablonsky & Kelley), biased toward the incumbent — fewer evaluations when there are few local minima; `False` is the original unbiased DIRECT (Jones et al.), better on landscapes with many minima (scipy's `locally_biased`). `True`/`False`, or `Automatic`/`None` for the default; else warns (`NMinimize::sopt`) |
| `"Epsilon" -> e` | DIRECT | potentially-optimal slack (scipy's `eps`, default `10⁻⁴`): the minimum relative improvement a cell must promise over the incumbent to be subdivided. A nonnegative real; else warns (`NMinimize::sopt`) |
| `"MaxFunctionEvaluations" -> m` | DIRECT | objective-evaluation budget (scipy's `maxfun`); a positive integer, or `Automatic`/`None` for the default `1000·n` (capped at `2·10⁷`); else warns (`NMinimize::sopt`) |
| `"MaxIterations" -> k` | DIRECT | division-round budget (scipy's `maxiter`, default 1000); a positive integer, or `Automatic`/`None` for the default; else warns (`NMinimize::sopt`) |
| `"VolumeTolerance" -> v` | DIRECT | stop once the incumbent cell's volume, as a fraction of the box, drops below this (scipy's `vol_tol`, default `10⁻¹⁶`); a real in `[0, 1)`, else warns (`NMinimize::sopt`) |
| `"LengthTolerance" -> l` | DIRECT | stop once the incumbent cell's normalized size (half diagonal for unbiased DIRECT, half the longest side for DIRECT-L) drops below this (scipy's `len_tol`, default `10⁻⁶`); a real in `[0, 1)`, else warns (`NMinimize::sopt`) |
| `"MinValue" -> f*` | DIRECT | a known global-minimum value enabling an early stop when the incumbent gets within `"MinValueTolerance"` of it (scipy's `f_min`); a finite real, or `Automatic`/`None` to disable (the default). An invalid value warns (`NMinimize::sopt`) |
| `"MinValueTolerance" -> rt` | DIRECT | relative tolerance for the `"MinValue"` early stop (scipy's `f_min_rtol`, default `10⁻⁴`); a real in `[0, 1)`, else warns (`NMinimize::sopt`) |
| `"Temperature" -> T` | BasinHopping | Metropolis temperature (scipy's `T`, default 1.0): a hop that raises the quenched energy by `ΔE` is accepted with probability `Exp[-ΔE/T]`. A positive real, else warns (`NMinimize::sopt`) and keeps 1.0 |
| `"StepSize" -> s` | BasinHopping | initial random-displacement half-width — each coordinate is perturbed by a uniform draw in `[-s, s]` (scipy's `stepsize`, default 0.5). A positive real, else warns (`NMinimize::sopt`) and keeps 0.5 |
| `"StepInterval" -> k` | BasinHopping | hops between step-size adaptations (scipy's `interval`, default 50); a positive integer, or `Automatic`/`None` for the default; else warns (`NMinimize::sopt`) |
| `"TargetAcceptanceRate" -> r` | BasinHopping | the acceptance rate the step-size adaptation aims for (scipy's `target_accept_rate`, default 0.5): above it the step grows (escape a basin), below it the step shrinks. A real in `(0, 1)`, else warns (`NMinimize::sopt`) |
| `"StepFactor" -> a` | BasinHopping | multiplicative step-size adjustment factor (scipy's `stepwise_factor`, default 0.9): the step is divided by `a` to grow or multiplied by `a` to shrink. A real in `(0, 1)`, else warns (`NMinimize::sopt`) |
| `"SuccessIterations" -> m` | BasinHopping | stop a run once the global best has not improved for `m` consecutive hops (scipy's `niter_success`); a positive integer enables it, `Automatic`/`None` disable it (the default); else warns (`NMinimize::sopt`) |
| `"ScalingFactor" -> F` | DifferentialEvolution | DE differential weight (default 0.6); a real in `(0, 2]`, an out-of-range or non-real value warns (`NMinimize::sopt`) and falls back to the default. Pinning `F` also turns off the per-generation dithering the `Method -> Automatic` path otherwise applies |
| `"CrossProbability" -> cr` | DifferentialEvolution | DE crossover probability (default 0.9); a real in `[0, 1]`, an out-of-range or non-real value warns (`NMinimize::sopt`) and falls back to the default |
| `"PerturbationScale" -> s` | SimulatedAnnealing | multiplies the trial-step size (default 1.0); a positive real, an invalid value warns (`NMinimize::sopt`) and falls back to 1.0 |
| `"LevelIterations" -> L` | SimulatedAnnealing | trial moves at each temperature level, so the per-chain budget is `MaxIterations · L` (default 50, the previous fixed multiplier). An explicit value is honored verbatim — past the automatic aggregate cap, like `"SearchPoints"`. A positive integer, or `Automatic`/`None` for the default; an invalid value warns (`NMinimize::sopt`) and falls back to Automatic |
| `"BoltzmannExponent" -> f` | SimulatedAnnealing | acceptance-probability exponent for an uphill move: `f[i, df, f0]` (1-based iteration `i`, objective increase `df`, current value `f0`) sets the probability `Exp[f[i, df, f0]]`. `Automatic`/`None` keep the built-in cooling exponent `-df/(T·s)`, where `s` is a per-chain estimate of the objective scale (mean `|Δφ|` of a short start-point probe) so the acceptance temperature tracks the objective's magnitude; an invalid value warns (`NMinimize::bexp`) and falls back to Automatic |
| `"ReflectRatio" -> r` | NelderMead | simplex reflection coefficient (default 1) |
| `"ExpandRatio" -> e` | NelderMead | simplex expansion coefficient (default 2) |
| `"ContractRatio" -> c` | NelderMead | simplex contraction coefficient (default 0.5) |
| `"ShrinkRatio" -> s` | NelderMead | simplex shrink coefficient (default 0.5) |
| `"Tolerance" -> t` | DifferentialEvolution, NelderMead | objective-spread convergence threshold — the DE population's feasible-member spread, or the NelderMead simplex; overrides the AccuracyGoal/PrecisionGoal-derived default |
| `"InitialPoints" -> {{x1,…},…}` | DifferentialEvolution, NelderMead | seed the initial DE population / NelderMead simplex. For DE the leading population members are set from the list (each a length-`d` real point, projected into the box, integer coordinates rounded) and the rest are random; a malformed point ends the seeding. For NelderMead the initial simplex is seeded (extra points ignored, fewer are filled by perturbation; malformed → random start) |
| `"PostProcess" -> v` | all | final exact local polish. `True`/`Automatic`/a named method (`"InteriorPoint"`, `"FindMinimum"`, `"KKT"`, `{"…", opts}`) → on; `False`/`None` → off |
| `"PenaltyFunction" -> f` | all | function applied to each constraint's violation when scoring infeasible points. `Automatic`/`None` keep the built-in squared penalty; a pure function or function symbol (`#^2 &`, `(10 #) &`, `Sqrt`, …) replaces it |
| `"RandomSeed" -> s` | all | override the default PRNG seed |

Sub-options are scoped to the selected method (the second column above lists each
option's owning method(s)). A key that is unrecognised, or that belongs to a
different method than the one chosen, is dropped with a warning
(`NMinimize::optx`) rather than silently accepted-and-ignored — e.g. passing
DualAnnealing's `"VisitingParameter"` to `"SHGO"`, a misspelled/scipy-style name,
or `MaxIterations` (a top-level option, not a Method sub-option) each warn and are
ignored. This mirrors how top-level options already report an unrecognised name.
`"PostProcess"`
defaults to on: the global best is refined by the exact local optimizer (and,
for continuous box/unconstrained problems at `WorkingPrecision > MachinePrecision`,
by an MPFR BFGS step; with general constraints by Newton on the KKT system of the
machine active set). The machine minimiser is usually already within
`AccuracyGoal`, so the MPFR BFGS converges before any update; its polish then
takes the difference Hessian (the identity's gradient steps overshoot, and
`NMinimize[(x - Sqrt[2])^2 + 1, x, WorkingPrecision -> 30]` returned the double
`1.41421356237309514547...` as 30 digits until 2026-12-23).  The KKT Newton takes
one further step past its convergence test, kept only if it lowers the residual,
so a constrained refinement reaches the working precision (it stopped about a
quarter of the digits short).  `MaxIterations -> Infinity` is accepted and keeps
each method's own budget and stopping rule (the global stages are budgeted
searches that a literal unbounded schedule would never end); a `Throw` or
`Abort[]` from `EvaluationMonitor` / `StepMonitor` or the objective unwinds the
call. It accepts the full reference value set — `True`,
`Automatic`, or a named local method as a string (`"InteriorPoint"`,
`"FindMinimum"`, `"KKT"`, …) or `{"method", opts…}` turn the polish on; `False`
or `None` turn it off. Mathilda has a single `FindMinimum`-style local polish
(BFGS for continuous/box problems, a quadratic-penalty solver for general
constraints) that already picks the right inner solver, so a named method
enables post-processing rather than selecting a distinct algorithm; an
unrecognised value warns (`NMinimize::pmeth`) and falls back to `Automatic`.

`"InitialPoints"` seeds the NelderMead simplex, which matters for functions with
a narrow basin in a broad flat region — the Easom function
`-Cos[x] Cos[y] Exp[-((x-π)² + (y-π)²)]` is ≈0 everywhere except a spike of depth
−1 at `(π, π)`, so an undirected search over a large box rarely samples it.
NelderMead's convergence test additionally requires the simplex to be
geometrically small (not merely flat in objective value) before it stops, so a
simplex sitting on the plateau keeps contracting toward its centroid instead of
declaring victory immediately — enough to slide into the spike when the seed
points bracket it. With `"InitialPoints" -> {{-50,-50},{50,50},{10,10}}` (centroid
≈ `(π,π)`) NMinimize returns `{-1., {x -> π, y -> π}}`.

`"PenaltyFunction"` sets how infeasible points are scored during the global
search. By default (`Automatic`) a *general* (non-box) constraint contributes the
square of its violation — `Max[0, g]²` for an inequality `g ≤ 0`, `h²` for an
equality `h == 0` — and box bounds are handled by projection, not penalty. A
supplied function `f` replaces the square: a violated constraint contributes
`f[violation]`, so `Automatic` is exactly `#^2 &`. This affects only the
feasibility scoring used by the global search (Deb's rules, and the NelderMead /
SimulatedAnnealing penalized objective); the final local polish keeps the
differentiable squared penalty its analytic gradient assumes. A satisfied
inequality always contributes 0, so the feasibility test is unchanged; an invalid
value (a number, a string) warns (`NMinimize::penf`) and falls back to
`Automatic`. On a box-only problem the option is inert (there are no general
constraints to penalize).

`"SimulatedAnnealing"` honors four of its own sub-options.
`"SearchPoints" -> K` runs `K` independent annealing chains from random starts
and keeps the best local minimum (default `Automatic = Min[Max[2·d, 12], 50]`).
The `2·d` scaling follows the reference, but a rugged, many-basin landscape in low
dimension (Eggholder, Schwefel, Griewank, ...) has far more basins than `2·d = 4`
starts can cover, so a floor of 12 independent starts is what makes the reported
optimum reliably the global one there rather than luck-of-the-trajectory; a
bounded aggregate iteration budget is shared across the chains so a large `K`
stays fast. Each chain's best raw point is polished into its basin minimum before
the chains are ranked — as `"RandomSearch"` does per restart — so the reported
optimum *improves* monotonically with `"SearchPoints"` (ranking by random-walk
lows, which need not sit in the deepest basin, does not).
`"LevelIterations" -> L` sets the number of trial moves at each temperature
level, so a chain's total iteration budget is `MaxIterations · L` (default 50 —
the value the fixed multiplier used to hard-code, so an unset option reproduces
the previous schedule exactly). A larger `L` anneals each chain longer; it is
honored verbatim, past the automatic aggregate cap, since the caller has asked
for that budget. `"PerturbationScale" -> s` multiplies the size of the random
trial step (default 1.0) — a small scale keeps the walk local, a large one
explores more widely. `"BoltzmannExponent" -> f` replaces the Metropolis
acceptance exponent
for an uphill move: the point is accepted with probability `Exp[f[i, df, f0]]`,
where `i` is the (1-based) iteration, `df ≥ 0` the objective increase, and `f0`
the current objective; `Automatic`/`None` keep the built-in cooling exponent
`-df/(T·s)`. The temperature scale `s` is measured once per chain from a short
probe of trial steps at the start point (its mean `|Δφ|`): without it the fixed
`T ∈ [1e-4, 1]` sits far below an objective ranging over hundreds, every uphill
move is rejected, and the "anneal" degenerates into greedy descent from the start
point — so only many restarts, never the walk itself, ever crossed a ridge. The
probe draws from its own PRNG, so the annealing walk's stream is untouched and a
seeded `"SearchPoints" -> 1` chain follows exactly the trajectory it would
without the probe. A downhill move is always accepted, as usual. `"PostProcess"
-> False` skips the per-chain polish and returns the global raw best. On the
strongly-multimodal Griewank function `Sum[x[i]²/4000] - Product[Cos[x[i]/√i]] +
1` over `[-600, 600]^d`, the default multi-chain SimulatedAnnealing reaches
`~0.015` for `d = 10`, below the reference's `~0.175` on the same problem; on the
2-D Eggholder over `[-512, 512]²` it reaches the global `-959.64`, below
the reference's default `-935.34`.

#### SHGO — Simplicial Homology Global Optimization

`Method -> {"SHGO", …}` mirrors [`scipy.optimize.shgo`][shgo] (Endres, Sandrock &
Focke, *A simplicial homology algorithm for Lipschitz optimisation*, J. Glob.
Optim. 72 (2018) 181–217). Rather than many blind restarts, SHGO **samples the
bounded box, builds a graph on the samples, and starts one local search only from
each "minimizer pool" vertex** — a sampled point that is better (by Deb's
feasibility rules) than every one of its graph neighbours. Each pool vertex sits
in a distinct locally-convex sub-domain (the discrete sub-level-set homology
construction), so a handful of well-placed local searches reach every basin, and
the number of distinct local minima found (the homology group order) gives a
principled stopping criterion under refinement. Requires a bounded box; unbounded
coordinates fall back to the default `±10` sampling region.

`"SamplingMethod"` chooses how the box is sampled and how the graph is built:

- **`"Simplicial"`** (default) — the exact 1-skeleton of the Freudenthal/Kuhn
  triangulation of the box (its `2^d` corners plus the triangulation's diagonal
  edges), refined by longest-edge bisection until `"SearchPoints"` vertices are
  reached. This is the convergence-guaranteed variant and is best for low
  dimension; above 7 variables (`2^d` corners becomes impractical) it falls back
  to `"Sobol"`, warning once (`NMinimize::shgodim`).
- **`"Sobol"` / `"Halton"`** — a low-discrepancy point set (a Sobol′ sequence with
  Joe–Kuo direction numbers, or a Halton radical-inverse set), digitally/
  fractionally shifted by `"RandomSeed"`. Their connectivity is an adaptive
  **k-nearest-neighbour graph** (`k ≈ 2d + 1`, matching the simplex-vertex degree).

> **Fidelity note.** For the QMC methods this k-NN graph is a deliberate,
> documented approximation of scipy's Delaunay-based connectivity: it yields the
> same minimizer pool character and seeds the same local searches, and the
> returned optimum is validated against `scipy.optimize.shgo` in
> `benchmarks/79-shgo/` — only the internal graph construction differs (Mathilda
> ships no Delaunay triangulation). `"Simplicial"` is exact.

The local search reuses the same exact local optimizer as the other engines
(BFGS for continuous/box problems, the augmented-Lagrangian penalty solver for
general constraints, integer descent for `Element[·, Integers]`), so constrained
and mixed-integer problems are handled with no SHGO-specific code.
`"Iterations" -> k` grows the complex and re-pools `k` times, stopping early once
no new local minimum appears; `"PostProcess" -> False` returns the best raw pool
vertex with no local polish. The sampling is deterministic (a fixed default
`"RandomSeed"`), so results are reproducible.

```mathematica
(* Deceptive Eggholder — the simplicial corner coverage lands the global basin *)
NMinimize[{-(y + 47) Sin[Sqrt[Abs[y + x/2 + 47]]] - x Sin[Sqrt[Abs[x - (y + 47)]]],
           -512 <= x <= 512 && -512 <= y <= 512}, {x, y},
          Method -> {"SHGO", "SamplingMethod" -> "Simplicial"}]
(* -> {-959.633, {x -> 512., y -> 404.312}} *)

(* Cross-in-tray has four global minima; more sample points resolve them *)
NMinimize[{-0.0001 (Abs[Sin[x] Sin[y] Exp[Abs[100 - Sqrt[x^2 + y^2]/Pi]]] + 1)^0.1,
           -10 <= x <= 10 && -10 <= y <= 10}, {x, y},
          Method -> {"SHGO", "SearchPoints" -> 500}]
(* -> {-2.06261, {x -> -1.34941, y -> 1.34941}}  (one of four symmetric minima) *)

(* Constrained (Mishra's Bird on a disk) — the pool + augmented-Lagrangian polish *)
NMinimize[{Sin[y] Exp[(1 - Cos[x])^2] + Cos[x] Exp[(1 - Sin[y])^2] + (x - y)^2,
           (x + 5)^2 + (y + 5)^2 < 25}, {x, y},
          Method -> {"SHGO", "SamplingMethod" -> "Sobol", "SearchPoints" -> 300}]
(* -> {-106.765, {x -> -3.13025, y -> -1.58214}} *)
```

Against `scipy.optimize.shgo` on eight standard bounded multimodal benchmarks
(`benchmarks/79-shgo`, same sampling method and sample count on both sides),
Mathilda reaches the same global on every case and is **7×–100× faster on 7 of 8**
(e.g. Styblinski–Tang-4D 1.1 ms vs 123 ms; Rastrigin-3D 0.70 ms vs 37 ms). The
one slower case is Shubert (2.3×): its ≈18 global minima produce a large
minimizer pool, so Mathilda runs proportionally more local searches — the honest
cost of pool completeness on a densely-multimodal surface.

[shgo]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.shgo.html

#### DualAnnealing — Dual Annealing (generalized simulated annealing)

`Method -> {"DualAnnealing", …}` mirrors [`scipy.optimize.dual_annealing`][dualannealing],
which implements **Generalized Simulated Annealing** (Tsallis & Stariolo,
*Generalized simulated annealing*, Physica A 233 (1996) 395–406; Xiang, Sun, Fan
& Gong, Phys. Lett. A 233 (1997) 216–220). It is "dual" because it couples a
global annealing walk with a local search:

- The **visiting distribution** draws each trial jump from a Tsallis
  *q*-generalized Cauchy–Lorentz distribution whose scale is set by the visiting
  temperature. The shape `"VisitingParameter"` `q_v` controls the tails: `q_v → 1`
  is Gaussian (classical SA), `q_v = 2` is Cauchy (fast SA), and the default
  `q_v = 2.62` gives heavy tails, so an occasional long jump escapes a deep basin
  even when the walk has cooled. Jumps larger than a tail limit are folded back
  into the box, so a hot chain samples the box near-uniformly.
- Uphill moves are accepted by a **generalized Metropolis rule** with shape
  `"AcceptanceParameter"` `q_a` (default -5) on an acceptance temperature that
  falls faster than the visiting temperature.
- The visiting temperature follows the GSA cooling schedule and **reanneals** —
  resets to `"InitialTemperature"` `T0` — once it drops below
  `T0 · "RestartTemperatureRatio"`, so a single chain keeps exploring across the
  whole `MaxIterations` budget.
- After each Markov chain a **local search** refines the incumbent (disable it
  with `"LocalSearch" -> False` for pure GSA).

The local search reuses the same exact local optimizer as the other engines
(BFGS for continuous/box problems, the augmented-Lagrangian penalty solver for
general constraints, integer descent for `Element[·, Integers]`), so box, general
constraints, and mixed-integer domains all work with no Dual-Annealing-specific
code. `"SearchPoints" -> K` runs `K` independent chains and keeps the Deb-best
(default `1`, matching scipy's single chain); `MaxIterations` is the per-chain
temperature-step budget (default 1000). Requires a bounded box; unbounded
coordinates use the default `±10` region. The walk is deterministic for a fixed
`"RandomSeed"`.

> **Fidelity note.** The visiting and acceptance distributions, cooling schedule,
> and reannealing reproduce scipy's algorithm exactly (the precomputed
> distribution constants agree to machine precision). The one deliberate
> difference is the local search: where scipy calls L-BFGS-B (box) or SLSQP,
> Mathilda reuses its own BFGS / augmented-Lagrangian / integer-descent polish, so
> general-constraint and integer handling follow Mathilda's conventions rather
> than scipy's — and, unlike `scipy.optimize.dual_annealing` (which is box-only),
> this lets `Method -> {"DualAnnealing"}` solve inequality-, equality-, and
> disjunctively-constrained problems. On sharp-needle functions (the Bukin ridge,
> a narrow Gaussian well) both implementations are approximate; on the broader
> deceptive functions Mathilda reaches a strictly deeper basin than scipy at a
> matched seed (Eggholder, drop-wave, Griewank-5, modified-Ackley-10 — see
> `benchmarks/82-dual-annealing-testbed`).

```mathematica
(* Deceptive Schwefel — the heavy-tailed visiting distribution escapes the
   near-boundary global basin at (420.97, 420.97) *)
NMinimize[{837.9658 - x Sin[Sqrt[Abs[x]]] - y Sin[Sqrt[Abs[y]]],
           -500 <= x <= 500 && -500 <= y <= 500}, {x, y},
          Method -> {"DualAnnealing"}]
(* -> {2.54551*^-5, {x -> 420.969, y -> 420.969}} *)

(* Smooth but ill-conditioned Rosenbrock valley *)
NMinimize[{100 (y - x^2)^2 + (1 - x)^2, -5 <= x <= 5 && -5 <= y <= 5}, {x, y},
          Method -> {"DualAnnealing", "VisitingParameter" -> 2.62}]
(* -> {~0., {x -> 1., y -> 1.}} *)

(* Constrained — the per-chain augmented-Lagrangian polish handles x + 2 y >= 4 *)
NMinimize[{x^2 + y^2, x + 2 y >= 4 && -5 <= x <= 5 && -5 <= y <= 5}, {x, y},
          Method -> {"DualAnnealing"}]
(* -> {3.2, {x -> 0.8, y -> 1.6}} *)
```

Against `scipy.optimize.dual_annealing` on nine standard bounded multimodal
benchmarks (`benchmarks/81-dual-annealing`, scipy's default parameters and a
matched seed on both sides), Mathilda reaches the identical global on every case
(0 CHECK-FAIL) and is **~100×–600× faster per solve** (e.g. Himmelblau 0.19 ms vs
112 ms, Ackley-5D 2.3 ms vs 441 ms): its machine-precision objective is
auto-compiled to bytecode, where scipy calls back into Python for every one of
the ~10⁴ evaluations a run needs.

[dualannealing]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.dual_annealing.html

#### DIRECT — DIviding RECTangles

`Method -> "DIRECT"` is the deterministic Lipschitzian global optimizer of
Jones, Perttunen & Stuckman (1993), with the locally-biased variant DIRECT-L of
Gablonsky & Kelley (2001), reproducing the reference `DIRECTv2.04` Fortran
(the algorithm behind [`scipy.optimize.direct`][direct]). It needs no
derivatives and no random seed, and requires only a bounded box.

The search normalizes the box to the unit hypercube `[0,1]ⁿ` and represents each
cell by its center and a per-dimension trisection count (side length `3⁻ᵗ`):

- **Cells are grouped by size.** For DIRECT-L the size class is the number of
  trisections of the longest side; for original DIRECT it is a `k·n + q` key
  (`k` the minimum trisection count, `q` the count of deeper dimensions) that
  maps one-to-one to the cell's half-diagonal. Each class keeps its minimum-value
  cell as the only "potentially optimal" candidate.
- **Each iteration subdivides the potentially-optimal cells** — those on the
  lower-right convex hull of the `(size, value)` class minima that also promise,
  for some rate constant, at least `"Epsilon"` relative improvement over the
  incumbent (`f_j − K̃·d_j ≤ f_min − ε·max(|f_min|, 1)`). The largest cell is
  always potentially optimal, so the search never stalls.
- **A cell is trisected along its longest sides**, sampling `c ± ⅓·(side)` in
  each and dividing so the best children keep the largest sub-cells — biasing
  the next round toward promising regions while still guaranteeing every region
  is refined.
- `"LocallyBiased" -> True` (DIRECT-L, the default) groups only by the longest
  side, biasing toward the incumbent and converging with fewer evaluations when
  there are few minima; `-> False` uses the full-diagonal grouping of the
  original unbiased DIRECT, which spreads the search and is better when there are
  many minima.

Every center is scored with the shared point evaluator (compiled machine-code
objective, integer rounding, constraint penalty), and the incumbent is chosen by
Deb feasibility rules, so box, general-constraint, and mixed-integer problems all
work with no DIRECT-specific code. The engine returns the raw DIRECT incumbent;
the global best is then polished with the exact local optimizer (BFGS /
augmented-Lagrangian / integer descent) unless `"PostProcess" -> False`. The
search stops on `"MaxFunctionEvaluations"` (default `1000·n`), `"MaxIterations"`
(default 1000), the `"VolumeTolerance"` / `"LengthTolerance"` cell-size limits,
or `"MinValue"` proximity. Unbounded coordinates use the default `±10` region.

> **Fidelity note.** The unit-cube normalization, the `thirds`/level size
> tables, the convex-hull potentially-optimal selection, and the longest-side
> trisection reproduce `DIRECTv2.04` / `scipy.optimize.direct`; on the shared
> non-global basin of Rosenbrock-10D the two raw implementations agree to
> `~8.7916` (`benchmarks/84-direct-testbed`, case 08). The one deliberate
> difference is the local polish: scipy's `direct` has none, whereas Mathilda
> applies its own BFGS / augmented-Lagrangian / integer-descent polish after the
> search (disable it with `"PostProcess" -> False` for a raw comparison) — and,
> unlike `scipy.optimize.direct` (which is box-only), this lets
> `Method -> "DIRECT"` solve inequality-, equality-, and disjunctively-
> constrained and mixed-integer problems. On deceptive high-dimensional
> functions DIRECT is weak (both implementations miss Rosenbrock-10D's global
> and diverge on Schwefel-10D); `"DifferentialEvolution"` / `"DualAnnealing"`
> are the engines for that shape.

```mathematica
(* Rastrigin — DIRECT samples cell centers, so the origin global is found fast *)
NMinimize[{20 + x^2 - 10 Cos[2 Pi x] + y^2 - 10 Cos[2 Pi y],
           -5.12 <= x <= 5.12 && -5.12 <= y <= 5.12}, {x, y},
          Method -> "DIRECT"]
(* -> {0., {x -> 0., y -> 0.}} *)

(* Branin — three global minima at 0.397887; the unbiased variant spreads wider *)
NMinimize[{(y - 5.1/(4 Pi^2) x^2 + 5/Pi x - 6)^2 + 10 (1 - 1/(8 Pi)) Cos[x] + 10,
           -5 <= x <= 10 && 0 <= y <= 15}, {x, y},
          Method -> {"DIRECT", "LocallyBiased" -> False}]
(* -> {0.397887, {x -> ..., y -> ...}} *)

(* Constrained — general constraints via the penalty + augmented-Lagrangian polish
   (scipy.optimize.direct cannot take constraints at all) *)
NMinimize[{x + y, x^2 + y^2 <= 9}, {x, y}, Method -> "DIRECT"]
(* -> {-4.242641, {x -> -2.12132, y -> -2.12132}} *)
```

Against `scipy.optimize.direct` on nine standard bounded multimodal benchmarks
(`benchmarks/83-direct`, scipy's default parameters, raw-vs-raw with
`"PostProcess" -> False` on both sides so it is the same algorithm), Mathilda
reaches the identical basin on every case (0 CHECK-FAIL) and is **AHEAD on all
nine — ~1.5×–20× faster per solve** (Ackley-2D 0.40 ms vs 3.4 ms, Styblinski-Tang
0.96 ms vs 19.5 ms, Himmelblau 0.75 ms vs 1.1 ms): its machine-precision
objective is auto-compiled to bytecode, where scipy's C DIRECT still calls back
into Python for every evaluation. The `benchmarks/84-direct-testbed` sweep runs
the whole `tests/test_nminimize.c` corpus through DIRECT: its 18-case box-bounded
race is 0 CHECK-FAIL and 15 of 18 AHEAD (up to ~11× on the origin-centred high-D
globals), the three losses being objective-evaluation cost rather than the
algorithm (two cheap few-hundred-eval objectives, and the `Round`-heavy Katsuura
whose objective does not take the compiled fast path). Its README additionally
records the non-raceable corpus — 16 constrained / equality / disjunctive /
small-integer problems `Method -> "DIRECT"` solves but `scipy.optimize.direct`
(box-only) cannot express, and the high-D-equality and combinatorial problems
that are beyond DIRECT in either system.

[direct]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.direct.html

#### BasinHopping — Monte-Carlo minimization

`Method -> {"BasinHopping", …}` mirrors [`scipy.optimize.basinhopping`][basinhopping],
the Monte-Carlo minimization of Wales & Doye (*Global optimization by basin-hopping
and the lowest energy structures of Lennard-Jones clusters*, J. Phys. Chem. A 101
(1997) 5111–5116). Each **hop** is a random displacement of the current point
followed by a full **local minimization** (the "quench"), and the Metropolis
accept/reject compares the two *locally-minimized* energies rather than the raw
objective — so the walk moves on the coarse-grained landscape of basin floors
instead of the rugged surface, which is what makes it strong on funnel-shaped
multimodal problems. One step:

1. Perturb: `x_trial = x_cur + Uniform(-s, s)` per coordinate (step size `s` =
   `"StepSize"`, default 0.5), clipped to the box.
2. Quench: locally minimize `x_trial` to `(f, violation)`.
3. Accept by a **Metropolis rule** on the penalized energy with temperature `T` =
   `"Temperature"` (default 1): always downhill, else with probability
   `Exp[-ΔE/T]`.
4. Every `"StepInterval"` hops (default 50), **adapt the step size** toward
   `"TargetAcceptanceRate"` (default 0.5): if the running acceptance rate is too
   high the step grows (`s /= "StepFactor"`, default 0.9 — escape a basin), else it
   shrinks.

5. **Return to the best.** After 5 consecutive hops that did not improve the
   best minimum, the walk restarts from that best minimum (Wales' GMIN "reset";
   at `T -> 0` it is Leary's monotonic basin hopping). The walk still explores
   uphill between resets. scipy has no reset.

The lowest quenched point ever seen (by Deb's feasibility rules) is reported.
`"SearchPoints" -> K` runs `K` independent multi-start hops and keeps the Deb-best
(default `2`; scipy runs one); `MaxIterations` is the hop count
(default 100 = scipy's `niter`); `"SuccessIterations" -> m` stops a run once the
best stalls for `m` hops (scipy's `niter_success`). The quench reuses the same exact
local optimizers as the other engines (BFGS for continuous/box problems, the
augmented-Lagrangian penalty solver for general constraints, integer descent for
`Element[·, Integers]`), so box, general constraints, and mixed-integer domains all
work with no Basin-Hopping-specific code. One difference: the continuous quench is
the **step-capped** BFGS (Armijo backtracking, `|α d| ≤ 1`), which stays in the
basin it starts in, not the expanding strong-Wolfe search the final polish uses
(that one may travel across basins, which is what a polish wants and what
blurs a quench: under it 3-D Rastrigin missed the global minimum on 4 of 480
seeded runs, against none with the step-capped quench). Requires a bounded box; unbounded
coordinates use the default `±10` region. The walk is deterministic for a fixed
`"RandomSeed"`.

> **Reliability note.** With scipy's defaults alone (one chain, no reset), 3-D
> Rastrigin reached its global minimum for only ~91% of seeds (918 / 1000; scipy's
> own `basinhopping` with BFGS: 86 / 100), and *which* seeds failed depended on
> the last bits of libm's `cos`: at T = 1 the walk accepts a unit rise with
> probability `e^-1`, drifts uphill and spends the 100-hop budget re-descending,
> so a pinned `"RandomSeed"` ended one basin short (`f = 0.995`) on glibc and not
> on macOS. With the return-to-best restart and two default chains it is 999 /
> 1000 seeds (5-D: 68 / 100 -> 99 / 100), unchanged under a 1e-13 perturbation of
> the objective; the default run costs twice the hops.
>
> **Fidelity note.** The perturbation, the adaptive step size, and the Metropolis
> rule reproduce scipy's algorithm exactly; the return-to-best restart and the
> two default chains are the deliberate additions above. The other deliberate
> difference is the quench: where scipy calls L-BFGS-B, Mathilda reuses its own BFGS /
> augmented-Lagrangian / integer-descent polish. Because that polish is a
> well-behaved *local* minimizer — it does not overshoot across a basin boundary on
> its first step, as L-BFGS-B sometimes does — a single Mathilda run crosses
> widely-separated basins only through the random displacement, so on genuinely
> multi-basin problems it is more seed-sensitive than scipy's single run
> (increasing `MaxIterations` does not help; use `"SearchPoints" -> K` for
> robustness). Conversely, unlike `scipy.optimize.basinhopping` (which is box-only),
> Mathilda's quench handles inequality, equality, disjunctive, and integer
> constraints, and on some funnel landscapes (e.g. Rastrigin) the adaptive-step walk
> reaches the global where scipy's single run stalls in a ring minimum. See
> `benchmarks/85-basin-hopping`.

```mathematica
(* Rastrigin — the adaptive-step hops walk in toward the origin global *)
NMinimize[{20 + x^2 - 10 Cos[2 Pi x] + y^2 - 10 Cos[2 Pi y],
           -5.12 <= x <= 5.12 && -5.12 <= y <= 5.12}, {x, y},
          Method -> {"BasinHopping"}]
(* -> {0., {x -> 0., y -> 0.}} *)

(* Multi-basin Styblinski-Tang — multi-start makes the conservative quench robust *)
NMinimize[{(x^4 - 16 x^2 + 5 x + y^4 - 16 y^2 + 5 y)/2, -5 <= x <= 5 && -5 <= y <= 5},
          {x, y}, Method -> {"BasinHopping", "SearchPoints" -> 6}]
(* -> {-78.3320, {x -> -2.90353, y -> -2.90353}} *)

(* Constrained — the quench's augmented-Lagrangian polish handles x + 2 y >= 4
   (scipy.optimize.basinhopping cannot take constraints) *)
NMinimize[{x^2 + y^2, x + 2 y >= 4 && -5 <= x <= 5 && -5 <= y <= 5}, {x, y},
          Method -> {"BasinHopping"}]
(* -> {3.2, {x -> 0.8, y -> 1.6}} *)
```

Against `scipy.optimize.basinhopping` on eight standard bounded multimodal
benchmarks (`benchmarks/85-basin-hopping`, scipy's default parameters and a matched
seed on both sides), Mathilda reaches the identical global on every case (0
CHECK-FAIL) and is **faster per solve** — both do ~100 local minimizations, but
Mathilda's machine-precision objective is auto-compiled to bytecode where scipy
calls back into Python for every evaluation.

[basinhopping]: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.basinhopping.html

### Options

| Option | Default | Meaning |
|--------|---------|---------|
| `Method` | `Automatic` | global-search selector (see above) |
| `WorkingPrecision` | `MachinePrecision` | MPFR refinement of continuous problems: the quasi-Newton without general constraints; with them (linear or nonlinear, not `Or`), Newton on the KKT system of the machine point's active set, as `FindMinimum` does (`NMinimize::nimpl` and the machine answer when it fails) |
| `MaxIterations` | `Automatic` | DE generation cap: `150·d` under `Method -> Automatic`, `100` under explicit `"DifferentialEvolution"`; an explicit value overrides both |
| `AccuracyGoal` / `PrecisionGoal` | `Automatic` | convergence tolerances |
| `EvaluationMonitor` | `None` | `:> body` run on every objective evaluation |
| `StepMonitor` | `None` | `:> body` |

### Evaluation (auto-compilation and message quieting)

At `MachinePrecision` (the default) the global search evaluates the objective —
and each general constraint — at hundreds to thousands of trial points, so
`NMinimize` **auto-compiles** them to bytecode over the search variables once
(`compile_expr`, the same lowering `Compile[]` and NDSolve's RHS use) and runs
the register machine per point instead of the interpreter (`expr_copy` +
`evaluate` + `numericalize`). A body with a construct that cannot be compiled
stays on the interpreter, and every per-point call falls back to the interpreter
on a domain or non-finite result, so the compiled path is a pure speedup with no
change in answer. Example: the 10-D Rosenbrock over `Table[x[i], {i, 1, 10}]`
runs ~11× faster than the interpreter path. At `WorkingPrecision >
MachinePrecision` the exact MPFR interpreter path is used.

The same compiled objective also drives the **local polish** — the exact
solver that refines each candidate — not just the global-search scoring. The
polish's objective values, line searches, and gradient (taken by finite
differences off the compiled objective) all run on the register machine, with
the interpreter as fallback. This matters most for `"RandomSearch"`, which runs
one local solve per `SearchPoints`: a 20-variable `Sum[Abs[x[i]], {i, 1, 20}]`
with `"SearchPoints" -> 1000` went from ~25 s to ~0.5 s (same optimum). Every
method benefits (`DifferentialEvolution` and `NelderMead` also polish), so the
compiled program is now the single evaluation substrate across the whole
machine-precision optimizer.

Expected numeric-domain diagnostics raised while probing the function — e.g.
`Power::infy` from a `1/0` in a gradient term on a non-differentiable ridge
(Bukin N.6, `100 Sqrt[Abs[x2 - 0.01 x1^2]] + ...`) — are **quieted** during the
search: a non-finite value is treated as a bad point and steered away from, so
the messages are noise. This matches the reference, which quiets `NMinimize`'s
internal evaluation. (The same applies to `FindMinimum` / `FindMaximum`, which
share the point-evaluation path.)

### Examples

```
In[1]:= NMinimize[x^4 - 3 x^2 - x, x]
Out[1]= {-3.51391, {x -> 1.30084}}

In[2]:= NMinimize[{x + y, x^2 + y^2 <= 9}, {x, y}]
Out[2]= {-4.24264, {x -> -2.12132, y -> -2.12132}}

In[3]:= NMinimize[{x + 2 y, x^2 + 2 y^2 <= 3, x + y == 2, x >= 1}, {x, y}]
Out[3]= {2.33333, {x -> 1.66667, y -> 0.33333}}

In[4]:= NMinimize[{x + y, x + 2 y >= 3, x >= -2},
          {Element[x, Integers], Element[y, Integers]}]
Out[4]= {1, {x -> -1, y -> 2}}

In[5]:= NMinimize[{x, x > 2 && x < 1}, x]
Out[5]= {Infinity, {x -> Indeterminate}}

In[6]:= NMaximize[{x + y, x^2 + y^2 <= 1}, {x, y}]
Out[6]= {1.41421, {x -> 0.70710, y -> 0.70711}}
```

## FindArgMin / FindMinValue / FindArgMax / FindMaxValue / NArgMin / NMinValue / NArgMax / NMaxValue

The position and value parts of the four optimisers, as heads of their own
(`src/numerical_calculus/findmin_argvalue.c`).  Each is a thin wrapper: it hands
a copy of its call to the `FindMinimum` / `FindMaximum` / `NMinimize` /
`NMaximize` driver, which runs under the wrapper's name (so every message the
engine emits carries `FindArgMin`, `NMinValue`, ...), and takes the result
`{value, {x -> x*, ...}}` apart.  When the engine fails the call stays
unevaluated.

| Head | Same as | Returns |
|------|---------|---------|
| `FindArgMin[args]` | `FindMinimum[args]` | `{x*, y*, ...}`, always a list (`{2.}` for one variable) |
| `FindMinValue[args]` | `FindMinimum[args]` | the minimum value |
| `FindArgMax[args]` | `FindMaximum[args]` | `{x*, y*, ...}`, always a list |
| `FindMaxValue[args]` | `FindMaximum[args]` | the maximum value |
| `NArgMin[f, vars]`, `NArgMin[f, cons, vars]` | `NMinimize[f, vars]`, `NMinimize[{f, cons}, vars]` | `x*` for a single variable, `{x*, y*, ...}` for a list of variables |
| `NMinValue[...]` | `NMinimize[...]` | the minimum value |
| `NArgMax[...]` | `NMaximize[...]` | as `NArgMin` |
| `NMaxValue[...]` | `NMaximize[...]` | the maximum value |

**Forms.** `FindArgMin` & co. take every variable specification of
`FindMinimum` (`{x, x0}`, `{{x, x0}, {y, y0}}`, `{x, y}`, `x`, `{x, x0, x1}`,
`{x, x0, xmin, xmax}`, several specs as separate arguments) and `{f, cons}`
constraints.  `NArgMin` & co. take two or three positional arguments:
`NArgMin[f, vars]`, `NArgMin[{f, cons}, vars]`, and `NArgMin[f, cons, vars]`
(the constraints as their own argument; a list of constraints is spliced, so
`NArgMin[f, {c1, c2}, x]` is `NMinimize[{f, c1, c2}, x]`).  An integer
variable is a constraint, `Element[x, Integers]`:
`NArgMin[(x - 2.3)^2, Element[x, Integers], x]` is `2`.  A list equation
`{x, y} == {1, 2}` in the objective or the constraint argument is threaded, as
in `NMinimize`.

**Attributes.** `FindArgMin`, `FindMinValue`, `FindArgMax`, `FindMaxValue`:
`{HoldAll, Protected}` (as `FindMinimum`: `{x, x0}` must not evaluate, and a
global value of `x` does not leak in).  `NArgMin`, `NMinValue`, `NArgMax`,
`NMaxValue`: `{Protected}` (as `NMinimize`).

**Options.** The reference's lists, in its order:

- `Options[FindArgMin]` (= `FindMinValue`, `FindArgMax`, `FindMaxValue`):
  `{AccuracyGoal -> Automatic, Compiled -> Automatic, EvaluationMonitor -> None,
  Gradient -> Automatic, MaxIterations -> Automatic, Method -> Automatic,
  PerformanceGoal :> $PerformanceGoal, PrecisionGoal -> Automatic,
  StepMonitor -> None, WorkingPrecision -> MachinePrecision}`.
- `Options[NArgMin]` (= `NMinValue`, `NArgMax`, `NMaxValue`):
  `{AccuracyGoal -> Automatic, EvaluationMonitor -> None, MaxIterations -> Automatic,
  Method -> Automatic, PrecisionGoal -> Automatic, StepMonitor -> None,
  WorkingPrecision -> MachinePrecision}`.

Every option is passed through to the engine unchanged; `SetOptions` on a
wrapper reaches the engine too.

**Messages.** The argument count is checked before any search:
`FindArgMin[f]` is `FindArgMin::argmu` ("called with 1 argument; 2 or more
arguments are expected"), `FindArgMin[]` `::argm`, `NArgMin[f]` `::argtu`
("2 or 3 arguments are expected"), `NArgMin[]` `::argt`, a fourth positional
argument (or a third after a `{f, cons}` objective) `::nonopt`, and an unknown
option name `::optx` (`NArgMin[..., Compiled -> True]` included: the global
heads take no `Compiled`).  The engine's own messages (`bdmtd`, `cvmit`,
`lstol`, `nsol`, `ubnd`, `ivar`, ...) carry the wrapper's head.

**No optimum.** An unbounded problem gives `NArgMin[x, x]` = `Indeterminate`
and `NMinValue[x, x]` = `-Infinity` with `::ubnd`; an infeasible one gives
`Indeterminate` and `Infinity` with `::nsol` (the rule value and the optimum
of the `NMinimize` result).  `FindArgMin[x, {x, 0}]` returns the last point of
the local search, a one-element list, with the engine's convergence message
under `FindArgMin`.

```
In[1]:= {FindArgMin[(x - 2)^2, {x, 0}], FindMinValue[(x - 2)^2 + 1, {x, 0}],
         NArgMin[(x - 2)^2, x], NArgMin[(x - 2)^2, {x}], NMaxValue[-(x - 2)^2 + 1, x]}
Out[1]= {{2.}, 1., 2., {2.}, 1.}

In[2]:= FindArgMin[(x - 2)^2 + (y - 1)^2, {{x, 0}, {y, 0}}]
Out[2]= {2., 1.}

In[3]:= FindMinValue[(x - 2)^2 + 1, {x, 0}, WorkingPrecision -> 20]
Out[3]= 1.0000000000000000000

In[4]:= NArgMin[(x - 2)^2, x <= 1, x]
Out[4]= 1.

In[5]:= NArgMin[(x - 2.3)^2 + (y - 1.6)^2, Element[x | y, Integers], {x, y}]
Out[5]= {2, 2}

In[6]:= NMinValue[x, x]
NMinValue::ubnd: The problem is unbounded.
Out[6]= -Infinity
```

## Audit wave 4 notes

- **NMaximize.** An infeasible problem is `NMaximize::nsol` with `{-Infinity, {x -> Indeterminate}}` (`NMinimize` gives `+Infinity`).

## NDEigenvalues

`NDEigenvalues[{op, DirichletCondition[...], ...}, u[x, y], {x, y} ∈ reg, n]`
gives the `n` smallest eigenvalues of the linear second-order operator `op` on
the planar region `reg`, in increasing order, using quadratic finite elements
(`src/numerical_calculus/fem.c`). It shares the pipeline of `NDEigensystem`, with
the same regions, mesh options, Richardson extrapolation over three nested
meshes, and machine precision. See
[Finite elements](#finite-elements-ndeigenvalues-ndeigensystem-ndsolve-over-a-region)
for the method. Attributes: `Protected`. Options: `DependentVariables`, `Method`.

- Boundary parts with no `DirichletCondition` have the natural zero-flux
  condition, so a bare operator gives the Neumann spectrum.
- The Dirichlet values must be homogeneous, and the operator may not contain a
  `NeumannValue`. Otherwise the call stays unevaluated with `NDEigenvalues::femfail`.
- `Method -> {"FiniteElement", "Extrapolation" -> False}` solves on one mesh.

```mathematica
In[1]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} ∈ Rectangle[{0, 0}, {Pi, Pi}], 4], 0.001]
Out[1]= {2.0, 5.0, 5.0, 8.0}

In[2]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}]}, u[x, y], {x, y} ∈ Rectangle[], 3], 0.001]
Out[2]= {0.0, 9.87, 9.87}

In[3]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, True]}, u[x, y], {x, y} ∈ Disk[], 1], 0.001]
Out[3]= {5.783}
```

## DirichletCondition

`DirichletCondition[u[x, y] == h, pred]` is an inert boundary condition read
by `NDSolve`, `NDSolveValue`, `NDEigenvalues` and `NDEigensystem` over a region
(`fem_read_dirichlet` in `src/numerical_calculus/fem.c`). It fixes `u = h` at
every boundary node where `pred` (a predicate in `x`, `y`; `True` for the whole
boundary) holds, and at the end vertices of every boundary edge whose midside
node satisfies it. So the condition holds on the closure of the selected
boundary part. When several conditions are given, the first one that holds wins.
One side must be `u[x, y]` itself and the other side must be free of `u`. A
malformed condition raises `::femfail` under the calling solver. Eigenvalue problems need `h = 0`.
Attributes: `Protected`.

```mathematica
In[1]:= Round[NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 0, DirichletCondition[u[x, y] == x, True]}, u, {x, y} ∈ Rectangle[]][0.3, 0.7], 0.0001]
Out[1]= 0.3

In[2]:= Round[NDEigenvalues[{-Laplacian[u[x, y], {x, y}], DirichletCondition[u[x, y] == 0, x == 0]}, u[x, y], {x, y} ∈ Rectangle[], 2], 0.001]
Out[2]= {2.467, 12.337}
```

## NeumannValue

`NeumannValue[g, pred]` is an inert flux term written on the right-hand side
of a finite-element `NDSolve` equation, `op u == f + NeumannValue[g, pred]`. It
imposes `n·(c ∇u) = g` on the boundary edges whose midpoint satisfies `pred`.
Each such edge contributes `∫ g v` to the weak form, integrated by 5-point
Gauss–Legendre. `g` may be linear in `u`, which gives a Robin condition. Boundary
edges with neither a `NeumannValue` nor a `DirichletCondition` have zero flux. A
`NeumannValue` in an eigenvalue operator, a `g` nonlinear in `u`, or a
non-constant factor in front of the term is `::femfail`. Attributes: `Protected`.

```mathematica
In[1]:= s = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[1, x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} ∈ Rectangle[]]; Round[{s[1, 0.5], s[0.5, 0.5]}, 0.0001]
Out[1]= {1.0, 0.5}

In[2]:= r = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == NeumannValue[2 - u[x, y], x == 1], DirichletCondition[u[x, y] == 0, x == 0]}, u, {x, y} ∈ Rectangle[]]; Round[r[1, 0.5], 0.0001]
Out[2]= 1.0
```

## WhenEvent

`WhenEvent[event, action]` is an inert event specification, with attributes
`HoldAll` and `Protected`. Given among the equations of an ODE initial-value
problem in `NDSolve` or `NDSolveValue`, it runs `action` whenever `event` occurs
(`src/numerical_calculus/ndsolve_events.c`). The full semantics, covering event
kinds, actions, location accuracy and what is not supported, are under
*Events (WhenEvent)* in the `NDSolve` section above. In brief:

- `lhs == rhs` fires on a zero crossing in either direction. An inequality, or
  any other condition, fires when it becomes `True`. `Mod[u, p] == c` does not
  fire at the wrap-around jump.
- The actions are `"StopIntegration"`, `"RemoveEvent"`, a state reset
  `u[t] -> expr` or a list of resets, and any other expression evaluated at the
  event with `t` and the state bound.

```mathematica
In[1]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y["Domain"], {t, 0, 5}]
Out[1]= {{0.0, 0.693147}}

In[2]:= Round[Reap[NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, {y'[t] -> -0.9 y'[t], Sow[t]}]}, y, {t, 0, 2}]][[2, 1]], 0.0001]
Out[2]= {0.4518, 1.2649, 1.9968}

In[3]:= Round[Reap[NDSolve[{y'[t] == 1, y[0] == 0, WhenEvent[Mod[t, 1] == 1/2, Sow[t]]}, y, {t, 0, 3}]][[2, 1]], 0.0001]
Out[3]= {0.5, 1.5, 2.5}
```
