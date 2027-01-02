# FourierSinTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FourierSinTransform[f, t, w]`**

gives Sqrt\[|b|/(2 Pi)^(1 - a)\] 2 Integrate\[f Sin\[b w t\], {t, 0, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The half-line integral of f Sin[w t], times Sqrt[2/Pi]

```mathematica
In[1]:= FourierSinTransform[E^(-t), t, w]
Out[1]= (Sqrt[2] w)/(Sqrt[Pi] (1 + w^2))
```

```mathematica
In[2]:= FourierSinTransform[t E^(-t^2), t, w]
Out[2]= w/(2 Sqrt[2] E^(1/4 w^2))
```

For w > 0 the constant Sqrt[Pi/2]

```mathematica
In[3]:= FourierSinTransform[1/t, t, w]
Out[3]= (Sqrt[Pi] Sign[w])/Sqrt[2]
```

A rational function

```mathematica
In[4]:= FourierSinTransform[t/(1 + t^2), t, w]
Out[4]= (Sqrt[Pi] Sign[w])/(Sqrt[2] E^Abs[w])
```

```mathematica
In[5]:= FourierSinTransform[t E^(-2 t), t, w]
Out[5]= (4 Sqrt[2] w)/(Sqrt[Pi] (4 + w^2)^2)
```

The factor is 2

```mathematica
In[6]:= FourierSinTransform[E^(-t), t, w, FourierParameters -> {1, 1}]
Out[6]= (2 w)/(1 + w^2)
```

The definition with the default parameters

```mathematica
In[7]:= Sqrt[2/Pi] Integrate[E^(-t) Sin[w t], {t, 0, Infinity}, Assumptions -> w > 0]
Out[7]= (Sqrt[2/Pi] w)/(1 + w^2)
```

For an odd function the Fourier transform is I times the sine transform

```mathematica
In[8]:= FourierTransform[t E^(-t^2), t, w]/FourierSinTransform[t E^(-t^2), t, w]
Out[8]= I
```

The inverse gives the odd continuation

```mathematica
In[9]:= InverseFourierSinTransform[FourierSinTransform[E^(-t), t, w], w, t]
Out[9]= Sign[t]/E^Abs[t]
```

## Implementation notes

**Algorithm.** `builtin_fouriersintransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind 3, which calls the program `FT` of `src/internal/Transforms.m`. The function is continued to negative `t` as an odd function by `oddExt`: `f` itself if it is odd already, otherwise `Sign[t] f(Abs[t])`. The full Fourier transform of this continuation, computed by `ftG` and divided by `I`, is the sine transform up to the factor.

`ftG` works by rules for Gaussians, exponentials of `Abs[t]` with `Sign[t]`, pulse functions and `DiracDelta`, and by residues for rational functions, where a pole at 0 is taken as a principal value.

If the rules fail, `2 f Sin[b w t]` is integrated over `{0, Infinity}` by `Integrate` for real `w`. A condition in the answer is accepted only when it holds at the frequencies 1/3, 7/5 and 11/4.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FourierTransform](../../calculus/FourierTransform/), [InverseFourierTransform](../../calculus/InverseFourierTransform/), [FourierCosTransform](../../calculus/FourierCosTransform/), [InverseFourierSinTransform](../../calculus/InverseFourierSinTransform/), [InverseFourierCosTransform](../../calculus/InverseFourierCosTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/internal/Transforms.m`](https://github.com/stblake/mathilda/blob/main/src/internal/Transforms.m)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention |

With `{a, b}` the transform is `2 Sqrt[Abs[b]/(2 Pi)^(1 - a)] Integrate[f Sin[b w t], {t, 0, Infinity}]`. For the default this factor is `Sqrt[2/Pi]`. Other option names are ignored.

### Notes

Only the values of `f` for `t > 0` are used. The sine transform suits problems on a half line where the value of the solution is given at 0.

A function that neither the rules nor `Integrate` can handle leaves the call unevaluated. `FourierDST` is the discrete version for lists.

See also: `FourierCosTransform`, `InverseFourierSinTransform`, `FourierTransform`.
