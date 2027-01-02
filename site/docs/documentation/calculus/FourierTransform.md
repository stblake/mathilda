# FourierTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FourierTransform[f, t, w]`**

gives the Fourier transform Sqrt\[|b|/(2 Pi)^(1 - a)\] Integrate\[f E^(I b w t), {t, -Infinity, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}): a table of standard pairs with the shift, scaling, modulation and differentiation rules, else Integrate.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

A Gaussian gives a Gaussian

```mathematica
In[1]:= FourierTransform[E^(-t^2), t, w]
Out[1]= 1/(Sqrt[2] E^(1/4 w^2))
```

```mathematica
In[2]:= FourierTransform[E^(-Abs[t]), t, w]
Out[2]= Sqrt[2]/(Sqrt[Pi] (1 + w^2))
```

A rectangular pulse

```mathematica
In[3]:= FourierTransform[UnitBox[t], t, w]
Out[3]= Sinc[1/2 w]/(Sqrt[2] Sqrt[Pi])
```

A rational function, by residues

```mathematica
In[4]:= FourierTransform[1/(1 + t^2), t, w]
Out[4]= Sqrt[Pi]/(Sqrt[2] E^Abs[w])
```

A constant gives a delta function

```mathematica
In[5]:= FourierTransform[1, t, w]
Out[5]= Sqrt[2] Sqrt[Pi] DiracDelta[w]
```

Two spectral lines

```mathematica
In[6]:= FourierTransform[Cos[3 t], t, w]
Out[6]= (Sqrt[Pi] DiracDelta[-3 + w])/Sqrt[2] + (Sqrt[Pi] DiracDelta[3 + w])/Sqrt[2]
```

No factor in front, and E^(-I w t) in the integral

```mathematica
In[7]:= FourierTransform[E^(-t^2), t, w, FourierParameters -> {1, -1}]
Out[7]= Sqrt[Pi]/E^(1/4 w^2)
```

Ordinary frequency: this Gaussian is its own transform

```mathematica
In[8]:= FourierTransform[E^(-Pi t^2), t, f, FourierParameters -> {0, -2 Pi}]
Out[8]= E^(-f^2 Pi)
```

The derivative rule for an unspecified function

```mathematica
In[9]:= FourierTransform[x'[t], t, w]
Out[9]= -I w FourierTransform[x[t], t, w]
```

A decay that starts at time 0

```mathematica
In[10]:= FourierTransform[HeavisideTheta[t] E^(-2 t), t, w]
Out[10]= 1/(Sqrt[2] Sqrt[Pi] (2 - I w))
```

The inverse gives the function back

```mathematica
In[11]:= InverseFourierTransform[FourierTransform[E^(-Abs[t]), t, w], w, t]
Out[11]= E^(-Abs[t])
```

With the default parameters the energy is the same on both sides

```mathematica
In[12]:= Integrate[FourierTransform[E^(-t^2), t, w]^2, {w, -Infinity, Infinity}] == Integrate[E^(-2 t^2), {t, -Infinity, Infinity}]
Out[12]= True
```

## Implementation notes

**Algorithm.** `fourier` in `src/calculus/transforms_extra.c` reads `FourierParameters` and calls the program `FT` of `src/internal/Transforms.m`, which is loaded on first use. Every transform is reduced to the one with parameters `{0, 1}`, computed by `ftG`:

- sums are split, constants taken out, and `Sin` and `Cos` written as exponentials;
- each term is read as an exponential times `t^n` times a core; the exponential shifts the frequency and `t^n` becomes `n` derivatives (`ftTerm`);
- the core is a Gaussian, `E^(-a Abs[t])` with or without `Sign[t]`, a one-sided exponential, or one of `UnitBox`, `UnitTriangle`, `Sinc`, `DiracDelta`, `HeavisideTheta`, `Sign`, `Abs` of a linear argument (`ftCore`);
- a rational core is done by residues, with half of each simple real pole for the principal value; its polynomial part gives derivatives of `DiracDelta` (`ftRational`).

If this fails, the defining integral is given to `Integrate`. A condition in its answer is accepted only if it holds at three sample frequencies.

**Data structures.** Plain expressions and rewrite rules.

**Complexity / limits.** The rules are fast; the fallback costs what `Integrate` costs. The second argument must be a symbol. Multiple variables are not supported. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [InverseFourierTransform](../../calculus/InverseFourierTransform/), [FourierSinTransform](../../calculus/FourierSinTransform/), [FourierCosTransform](../../calculus/FourierCosTransform/), [InverseFourierSinTransform](../../calculus/InverseFourierSinTransform/), [InverseFourierCosTransform](../../calculus/InverseFourierCosTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/internal/Transforms.m`](https://github.com/stblake/mathilda/blob/main/src/internal/Transforms.m)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention |

With `{a, b}` the transform is `Sqrt[Abs[b]/(2 Pi)^(1 - a)] Integrate[f E^(I b w t), {t, -Infinity, Infinity}]`. Common choices:

| value | used in | transform |
|---|---|---|
| `{0, 1}` | default | factor `1/Sqrt[2 Pi]`, kernel `E^(I w t)` |
| `{1, -1}` | mathematics, systems | factor 1, kernel `E^(-I w t)` |
| `{-1, 1}` | some physics texts | factor `1/(2 Pi)`, kernel `E^(I w t)` |
| `{0, -2 Pi}` | signal processing | factor 1, kernel `E^(-2 Pi I w t)` |

Use the same pair in the forward and the inverse transform. Other option names are ignored.

### Notes

The result may contain `DiracDelta`, `Sign`, `HeavisideTheta` and `Abs`. A function with a simple pole on the real axis is integrated as a principal value. If neither the rules nor `Integrate` can do the integral, the call stays unevaluated.

For a list of sampled data use `Fourier`, the discrete transform.

See also: `InverseFourierTransform`, `FourierCosTransform`, `FourierSinTransform`, `LaplaceTransform`.
