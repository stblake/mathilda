# LaplaceTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LaplaceTransform[f, t, s]`**

gives the one-sided Laplace transform Integrate\[f E^(-s t), {t, 0, Infinity}\] of f as a function of s. Linear; threads over lists; an exponential factor E^(a t) shifts s -\> s - a. LaplaceTransform\[f, t, s, Assumptions -\> a\] uses the assumptions a.

## Examples (20)

Every input below was run against the current Mathilda build and its output recorded.

### Worked examples (7)

```mathematica
In[1]:= Sin[b t]
Out[1]= Sin[b t]

In[2]:= Abs[Sin[t]]
Out[2]= Abs[Sin[t]]

In[3]:= Ceiling[t] - Floor[t]
Out[3]= Ceiling[t] - Floor[t]

In[4]:= Sin[t/2 - Floor[t/2]]
Out[4]= Sin[1/2 t - Floor[1/2 t]]

In[5]:= Sin[t - Floor[t]]
Out[5]= Sin[t - Floor[t]]

In[6]:= Floor[(t + 1)/2]
Out[6]= Floor[1/2 (1 + t)]

In[7]:= Sum[(-1)^k UnitStep[t - k], {k, 0, Infinity}]
Out[7]= Sum[(-1)^k UnitStep[t - k], {k, 0, Infinity}]
```

### Applications (13)

A power

```mathematica
In[8]:= LaplaceTransform[t^3, t, s]
Out[8]= 6/s^4
```

An exponential factor shifts s

```mathematica
In[9]:= LaplaceTransform[E^(-2 t) Cos[3 t], t, s]
Out[9]= (2 + s)/(9 + (2 + s)^2)
```

A list is transformed element by element

```mathematica
In[10]:= LaplaceTransform[{1, Sin[a t], Cosh[t]}, t, s]
Out[10]= {1/s, a/(a^2 + s^2), s/(-1 + s^2)}
```

A special function, through the integral

```mathematica
In[11]:= LaplaceTransform[BesselJ[0, t], t, s]
Out[11]= 1/Sqrt[1 + s^2]
```

An impulse at time 2

```mathematica
In[12]:= LaplaceTransform[DiracDelta[t - 2], t, s]
Out[12]= E^(-2 s)
```

A delay gives an exponential factor

```mathematica
In[13]:= Simplify[LaplaceTransform[HeavisideTheta[t - 1] (t - 1), t, s]]
Out[13]= 1/(E^s s^2)
```

The derivative rule, with the initial values

```mathematica
In[14]:= LaplaceTransform[y''[t], t, s]
Out[14]= s^2 LaplaceTransform[y[t], t, s] - s y[0] - Derivative[1][y][0]
```

Rules for an unspecified function

```mathematica
In[15]:= LaplaceTransform[t f[t], t, s]
Out[15]= -D[LaplaceTransform[f[t], t, s], s]
```

A staircase, by summing over the steps

```mathematica
In[16]:= LaplaceTransform[Floor[t], t, s]
Out[16]= 1/((-1 + E^s) s)
```

The value at a number

```mathematica
In[17]:= LaplaceTransform[t^2, t, 3]
Out[17]= 2/27
```

```mathematica
In[18]:= LaplaceTransform[t^n, t, s, Assumptions -> n > 0]
Out[18]= s^(-1 - n) Gamma[1 + n]
```

Application: y'' + y = t with zero initial values

```mathematica
In[19]:= eq = LaplaceTransform[y''[t] + y[t] - t, t, s] /. {LaplaceTransform[y[t], t, s] -> Y, y[0] -> 0, y'[0] -> 0}
Out[19]= -1/s^2 + Y + s^2 Y
```

Solve for the transform and go back

```mathematica
In[20]:= InverseLaplaceTransform[Y /. First[Solve[eq == 0, Y]], s, t]
Out[20]= t - Sin[t]
```

## Implementation notes

**Algorithm.** `builtin_laplace_transform` calls `lt_transform`, which applies these steps in order:

1. Lists and sums are transformed term by term, and factors without `t` are taken out. `Cosh` and `Sinh` are written as exponentials.
2. A factor `E^(a t)` is removed and `s` replaced by `s - a`.
3. Derivatives of an undefined function use `s^n F(s) - s^(n-1) f(0) - ...` (`lt_derivative`). Further rules cover `t^n g(t)`, `f(a t)`, delayed steps, convolution integrals and `DiracDelta`.
4. Periodic and step functions (`Floor`, `Mod`, `SquareWave`, `Abs[Sin[t]]`, ...) go to `LTPeriodic` in `src/internal/Transforms.m`. It integrates over one period and sums a geometric series.
5. Everything else is the defining integral, given to `Integrate` with `s > 0` and the user's assumptions. A condition in the answer is used for simplification and then dropped.

For a numeric `s` the transform is found with a symbol first. The point is then compared with the region of convergence recorded on the way (`lt_roc_add`).

**Data structures.** Plain expressions. A transform that is not known is kept as an unevaluated `LaplaceTransform`.

**Complexity / limits.** The cost is mostly that of `Integrate` in step 5. All steps are exact; there is no numerical method. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [HeavisideTheta](../../special-functions/HeavisideTheta/), [Floor](../../arithmetic/Floor/), [Ceiling](../../arithmetic/Ceiling/), [Round](../../arithmetic/Round/), [IntegerPart](../../arithmetic/IntegerPart/), [FractionalPart](../../arithmetic/FractionalPart/), [Mod](../../arithmetic/Mod/)

- Source: [`src/calculus/laplace.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/laplace.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_integrate_gr132.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_gr132.c)
- Tests: [`tests/test_osp_famous.c`](https://github.com/stblake/mathilda/blob/main/tests/test_osp_famous.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `Assumptions` | none | conditions on parameters, for example `n > 0`, used when the defining integral is evaluated |

`Assumptions` must be the fourth argument. Other options leave the call unevaluated.

### Notes

`LaplaceTransform[f, t, s]` is the one-sided transform `Integrate[f E^(-s t), {t, 0, Infinity}]`. The result is the function of `s` that the integral gives where it converges, without a condition on `s`.

A transform that cannot be found stays unevaluated; constant factors and sums are still taken apart. `t` must be a symbol, and `s` a symbol or a value. At a number where the integral diverges the call stays unevaluated.

See also: `InverseLaplaceTransform`, `FourierTransform`, `DSolve`.
