# FourierCosTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FourierCosTransform[f, t, w]`**

gives Sqrt\[|b|/(2 Pi)^(1 - a)\] 2 Integrate\[f Cos\[b w t\], {t, 0, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The half-line integral of f Cos[w t], times Sqrt[2/Pi]

```mathematica
In[1]:= FourierCosTransform[E^(-t), t, w]
Out[1]= Sqrt[2]/(Sqrt[Pi] (1 + w^2))
```

```mathematica
In[2]:= FourierCosTransform[E^(-t^2), t, w]
Out[2]= 1/(Sqrt[2] E^(1/4 w^2))
```

A rational function

```mathematica
In[3]:= FourierCosTransform[1/(1 + t^2), t, w]
Out[3]= Sqrt[Pi]/(Sqrt[2] E^Abs[w])
```

A pulse from 0 to 1

```mathematica
In[4]:= FourierCosTransform[UnitBox[t/2], t, w]
Out[4]= (Sqrt[2] Sin[w])/(Sqrt[Pi] w)
```

This function is its own cosine transform for w > 0

```mathematica
In[5]:= FourierCosTransform[1/Sqrt[t], t, w]
Out[5]= 1/Sqrt[Abs[w]]
```

The factor is 2

```mathematica
In[6]:= FourierCosTransform[E^(-t), t, w, FourierParameters -> {1, 1}]
Out[6]= 2/(1 + w^2)
```

The definition with the default parameters

```mathematica
In[7]:= Sqrt[2/Pi] Integrate[E^(-t) Cos[w t], {t, 0, Infinity}, Assumptions -> w > 0]
Out[7]= Sqrt[2/Pi]/(1 + w^2)
```

For an even function it equals the Fourier transform

```mathematica
In[8]:= FourierCosTransform[E^(-Abs[t]), t, w] == FourierTransform[E^(-Abs[t]), t, w]
Out[8]= True
```

The inverse gives the even continuation

```mathematica
In[9]:= InverseFourierCosTransform[FourierCosTransform[E^(-t), t, w], w, t]
Out[9]= E^(-Abs[t])
```

## Implementation notes

**Algorithm.** `builtin_fouriercostransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind 2, which calls the program `FT` of `src/internal/Transforms.m`. The function is continued to negative `t` as an even function by `evenExt`: `f` itself if it is even already, otherwise `f` with `t` replaced by `Abs[t]`. The full Fourier transform of this continuation, computed by `ftG`, is the cosine transform up to the factor.

`ftG` works by rules for Gaussians, exponentials of `Abs[t]`, pulse functions and `DiracDelta`, and by residues for rational functions, together with the shift, modulation and multiplication rules.

If the rules fail, `2 f Cos[b w t]` is integrated over `{0, Infinity}` by `Integrate` for real `w`. A condition in the answer is accepted only when it holds at the frequencies 1/3, 7/5 and 11/4, so such a result is meant for `w > 0`.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FourierTransform](../../calculus/FourierTransform/), [InverseFourierTransform](../../calculus/InverseFourierTransform/), [FourierSinTransform](../../calculus/FourierSinTransform/), [InverseFourierSinTransform](../../calculus/InverseFourierSinTransform/), [InverseFourierCosTransform](../../calculus/InverseFourierCosTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/internal/Transforms.m`](https://github.com/stblake/mathilda/blob/main/src/internal/Transforms.m)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention |

With `{a, b}` the transform is `2 Sqrt[Abs[b]/(2 Pi)^(1 - a)] Integrate[f Cos[b w t], {t, 0, Infinity}]`. For the default this factor is `Sqrt[2/Pi]`. Other option names are ignored.

### Notes

Only the values of `f` for `t > 0` are used. The cosine transform suits problems on a half line where the derivative is given at 0; the sine transform suits those where the value is given at 0.

A function that neither the rules nor `Integrate` can handle leaves the call unevaluated. `FourierDCT` is the discrete version for lists.

See also: `FourierSinTransform`, `InverseFourierCosTransform`, `FourierTransform`.
