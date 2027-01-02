# InverseFourierTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseFourierTransform[F, w, t]`**

gives Sqrt\[|b|/(2 Pi)^(1 + a)\] Integrate\[F E^(-I b w t), {w, -Infinity, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}).

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

This Gaussian is its own transform

```mathematica
In[1]:= InverseFourierTransform[E^(-w^2/2), w, t]
Out[1]= E^(-1/2 t^2)
```

By residues

```mathematica
In[2]:= InverseFourierTransform[1/(1 + w^2), w, t]
Out[2]= Sqrt[Pi]/(Sqrt[2] E^Abs[t])
```

One frequency is a complex wave

```mathematica
In[3]:= InverseFourierTransform[DiracDelta[w - 2], w, t]
Out[3]= E^(-(2*I) t)/(Sqrt[2] Sqrt[Pi])
```

A band limited signal

```mathematica
In[4]:= InverseFourierTransform[UnitBox[w/2], w, t]
Out[4]= (Sqrt[2] Sinc[t])/Sqrt[Pi]
```

A Sinc comes from a rectangular pulse

```mathematica
In[5]:= InverseFourierTransform[Sinc[w], w, t]
Out[5]= (Sqrt[Pi] (Sign[1 - t] + Sign[1 + t]))/(2 Sqrt[2])
```

The factor is now 1/(2 Pi) and the kernel E^(I w t)

```mathematica
In[6]:= InverseFourierTransform[2/(1 + w^2), w, t, FourierParameters -> {1, -1}]
Out[6]= E^(-Abs[t])
```

The derivative rule

```mathematica
In[7]:= InverseFourierTransform[F'[w], w, t]
Out[7]= I t InverseFourierTransform[F[w], w, t]
```

Back to the function

```mathematica
In[8]:= InverseFourierTransform[FourierTransform[t E^(-t^2), t, w], w, t]
Out[8]= t/E^t^2
```

A phase factor shifts the result

```mathematica
In[9]:= InverseFourierTransform[E^(-c w^2 - I w x0), w, x]
Out[9]= E^(-x^2/(4 c) - (x x0)/(2 c) - x0^2/(4 c))/Sqrt[2 c]
```

Application: the heat equation, where each frequency k decays as E^(-k^2 t)

```mathematica
In[10]:= InverseFourierTransform[FourierTransform[E^(-x^2/2), x, k] E^(-k^2 t), k, x]
Out[10]= 1/(E^(x^2/(2 + 4 t)) Sqrt[1 + 2 t])
```

## Implementation notes

**Algorithm.** `builtin_inversefouriertransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind `-1`. This reads `FourierParameters` and calls the program `FT` of `src/internal/Transforms.m`. The inverse uses the same engine `ftG` as the forward transform, evaluated at `-b t` in place of `b w`, with the factor `Sqrt[Abs[b]/(2 Pi)^(1 + a)]`.

`ftG` splits sums, writes `Sin` and `Cos` as exponentials, and reads every term as an exponential times a power times a core. Cores are Gaussians, two-sided and one-sided exponentials, pulse functions, `DiracDelta`, `Sign`, and rational functions, which are done by residues. An exponential factor shifts the result and a power of `w` becomes a derivative.

If the rules fail, the defining integral is given to `Integrate`. A condition in its answer is accepted only when it holds at three sample points.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FourierTransform](../../calculus/FourierTransform/), [FourierSinTransform](../../calculus/FourierSinTransform/), [FourierCosTransform](../../calculus/FourierCosTransform/), [InverseFourierSinTransform](../../calculus/InverseFourierSinTransform/), [InverseFourierCosTransform](../../calculus/InverseFourierCosTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/internal/Transforms.m`](https://github.com/stblake/mathilda/blob/main/src/internal/Transforms.m)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention |

With `{a, b}` the result is `Sqrt[Abs[b]/(2 Pi)^(1 + a)] Integrate[F E^(-I b w t), {w, -Infinity, Infinity}]`. Use the same pair as in `FourierTransform`; `{1, -1}` and `{0, -2 Pi}` are the other common choices. Other option names are ignored.

### Notes

`InverseFourierTransform[F, w, t]` gives the function of `t` whose Fourier transform is `F`. With the default parameters it differs from `FourierTransform` only in the sign of the exponent.

An `F` that neither the rules nor `Integrate` can handle leaves the call unevaluated. For sampled data use `InverseFourier`.

See also: `FourierTransform`, `InverseFourierCosTransform`, `InverseLaplaceTransform`.
