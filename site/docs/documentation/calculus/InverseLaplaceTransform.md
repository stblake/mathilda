# InverseLaplaceTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseLaplaceTransform[F, s, t]`**

gives the inverse Laplace transform f(t) of F(s): rational F by residues; a table of standard pairs (s^-nu, Log\[s\]/s, E^(-k Sqrt\[s\]) forms, 1/Sqrt\[s^2 + a^2\], 1/(Sqrt\[s\] + a), E^(-a/s)/s^(nu+1), ...) reached through shifts F(s - a), scalings F(c s), delays E^(-c s) and geometric series of delays (periodic F/(1 -+ E^(-T s)), written with Floor), differentiation and integration in s and convolution products. Other F stay unevaluated.

**`InverseLaplaceTransform[F, {s1, s2, ...}, {t1, t2, ...}]`**

gives the multivariate inverse transform. A list F is threaded over; the option Assumptions is honoured.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

A rational function

```mathematica
In[1]:= InverseLaplaceTransform[1/(s^2 + 4), s, t]
Out[1]= 1/2 Sin[2 t]
```

A list is inverted element by element

```mathematica
In[2]:= InverseLaplaceTransform[{1/s^3, 1/(s - a), s/(s^2 + b^2)}, s, t]
Out[2]= {1/2 t^2, E^(a t), Cos[b t]}
```

Simple and double poles

```mathematica
In[3]:= InverseLaplaceTransform[(s + 3)/((s + 1) (s + 2)^2), s, t]
Out[3]= -(2 - 2 E^t + t)/E^(2 t)
```

An exponential factor is a delay

```mathematica
In[4]:= InverseLaplaceTransform[E^(-2 s)/s^2, s, t]
Out[4]= (-2 + t) HeavisideTheta[-2 + t]
```

A function that does not vanish at infinity contains an impulse

```mathematica
In[5]:= InverseLaplaceTransform[s/(s + 1), s, t]
Out[5]= -E^(-t) + DiracDelta[t]
```

Entries of the table

```mathematica
In[6]:= InverseLaplaceTransform[1/Sqrt[s], s, t]
Out[6]= 1/(Sqrt[Pi] Sqrt[t])
```

```mathematica
In[7]:= InverseLaplaceTransform[1/Sqrt[s^2 + 1], s, t]
Out[7]= BesselJ[0, t]
```

By differentiation in s

```mathematica
In[8]:= InverseLaplaceTransform[Log[1 + 1/s], s, t]
Out[8]= -(-1 + E^(-t))/t
```

The assumption removes the condition on k

```mathematica
In[9]:= InverseLaplaceTransform[E^(-k Sqrt[s]), s, t, Assumptions -> k > 0]
Out[9]= k/(2 E^(k^2/(4 t)) Sqrt[Pi] t^(3/2))
```

Two variables

```mathematica
In[10]:= InverseLaplaceTransform[1/(s1^2 s2), {s1, s2}, {t1, t2}]
Out[10]= t1
```

Application: the step response of a damped oscillator

```mathematica
In[11]:= InverseLaplaceTransform[1/(s (s^2 + 2 s + 5)), s, t]
Out[11]= 1/5 - Cos[2 t]/(5 E^t) - Sin[2 t]/(10 E^t)
```

The forward transform gives the input back

```mathematica
In[12]:= LaplaceTransform[InverseLaplaceTransform[1/(s^2 + 4), s, t], t, s]
Out[12]= 1/(4 + s^2)
```

## Implementation notes

**Algorithm.** `builtin_inverselaplacetransform` (`src/calculus/transforms_extra.c`) checks the arguments and calls the program `ILT` of `src/internal/Transforms.m`, which is loaded on first use. `iltSum` splits `F` into terms and `iltTerm` tries, in this order:

1. a factor `E^(-c s)` as a delay, and `1/(1 - E^(-T s))` as a periodic series (`geomILT`);
2. a rational function by the sum of the residues of `F E^(s t)`, in real form; its polynomial part gives derivatives of `DiracDelta`;
3. a table of standard pairs (powers, `Log[s]/s`, exponentials of `Sqrt[s]`, Bessel and error function forms), after shifting and scaling the argument;
4. differentiation in `s`, for logarithms and arc tangents;
5. a factor `1/s` as an integral from 0 to `t`;
6. a product of two invertible factors as a convolution integral.

The derivative of an undefined function of `s` gives a power of `-t`. Several variables are inverted one after another.

**Data structures.** Plain expressions and rewrite rules.

**Complexity / limits.** The recursion is at most a few levels deep. An integral that `Integrate` cannot close, or a denominator whose roots cannot be found, leaves the call unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Assumptions](../../expression-information/Assumptions/), [$Assumptions](../../simplification/$Assumptions/), [ConditionalExpression](../../control-flow/ConditionalExpression/), [DiracDelta](../../special-functions/DiracDelta/), [HeavisideTheta](../../special-functions/HeavisideTheta/), [D](../../calculus/D/), [Sum](../../calculus/Sum/), [Floor](../../arithmetic/Floor/)

- Source: [`src/internal/Transforms.m`](https://github.com/stblake/mathilda/blob/main/src/internal/Transforms.m)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `Assumptions` | `$Assumptions` | conditions on parameters, for example `k > 0`; they are added to `$Assumptions` during the computation |

Other rules given as options are accepted and have no effect.

### Notes

`InverseLaplaceTransform[F, s, t]` gives the function of `t`, for `t > 0`, whose Laplace transform is `F`. Terms with a delay contain `HeavisideTheta`, and terms that do not vanish for large `s` contain `DiracDelta` and its derivatives.

The result is exact. An `F` outside the methods stays unevaluated; there is no numerical inversion. If the validity depends on the sign of a parameter that is not known, the result is a `ConditionalExpression`.

See also: `LaplaceTransform`, `InverseFourierTransform`, `Residue`.
