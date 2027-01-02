# InverseFourierSinTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseFourierSinTransform[F, w, t]`**

gives Sqrt\[|b|/(2 Pi)^(1 + a)\] 2 Integrate\[F Sin\[b w t\], {w, 0, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}).

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A rational spectrum

```mathematica
In[1]:= InverseFourierSinTransform[w/(1 + w^2), w, t]
Out[1]= (Sqrt[Pi] Sign[t])/(Sqrt[2] E^Abs[t])
```

```mathematica
In[2]:= InverseFourierSinTransform[E^(-w), w, t]
Out[2]= (Sqrt[2] t)/(Sqrt[Pi] (1 + t^2))
```

This function is its own sine transform

```mathematica
In[3]:= InverseFourierSinTransform[w E^(-w^2/2), w, t]
Out[3]= t/E^(1/2 t^2)
```

A step: constant for t > 0

```mathematica
In[4]:= InverseFourierSinTransform[1/w, w, t]
Out[4]= (Sqrt[Pi] Sign[t])/Sqrt[2]
```

The factor is 1/Pi

```mathematica
In[5]:= InverseFourierSinTransform[w/(1 + w^2), w, t, FourierParameters -> {1, 1}]
Out[5]= Sign[t]/(2 E^Abs[t])
```

With the default parameters the transform is its own inverse

```mathematica
In[6]:= InverseFourierSinTransform[E^(-w), w, t] == FourierSinTransform[E^(-w), w, t]
Out[6]= True
```

Back to the function

```mathematica
In[7]:= InverseFourierSinTransform[FourierSinTransform[t E^(-t^2), t, w], w, t]
Out[7]= t/E^t^2
```

Application: heat flow on a half line whose end is kept at temperature 0, at time 1

```mathematica
In[8]:= Simplify[InverseFourierSinTransform[FourierSinTransform[x E^(-x^2), x, k] E^(-k^2), k, x]]
Out[8]= x/(5 Sqrt[5] E^(1/5 x^2))
```

## Implementation notes

**Algorithm.** `builtin_inversefouriersintransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind `-3`. The integral is the same as in `FourierSinTransform`; only the factor differs, `(2 Pi)^(1 + a)` in place of `(2 Pi)^(1 - a)`. For `a = 0` the two functions agree.

The program `FT` of `src/internal/Transforms.m` continues `F` to negative `w` as an odd function (`oddExt`), takes the full Fourier transform of the continuation with `ftG` and divides by `I`. `ftG` uses rules for Gaussians and exponentials, and residues for rational functions; a simple pole at 0 is a principal value.

If the rules fail, the half-line integral is given to `Integrate`. A condition in its answer is accepted only when it holds at the three points 1/3, 7/5 and 11/4.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FourierTransform](../../calculus/FourierTransform/), [InverseFourierTransform](../../calculus/InverseFourierTransform/), [FourierSinTransform](../../calculus/FourierSinTransform/), [FourierCosTransform](../../calculus/FourierCosTransform/), [InverseFourierCosTransform](../../calculus/InverseFourierCosTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/internal/Transforms.m`](https://github.com/stblake/mathilda/blob/main/src/internal/Transforms.m)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention; use the same pair as in `FourierSinTransform` |

With `{a, b}` the result is `2 Sqrt[Abs[b]/(2 Pi)^(1 + a)] Integrate[F Sin[b w t], {w, 0, Infinity}]`. Other option names are ignored.

### Notes

`InverseFourierSinTransform[F, w, t]` gives the function whose sine transform is `F`. The result describes the function for `t > 0`; as a formula it is odd in `t`, so `Sign[t]` may appear.

See also: `FourierSinTransform`, `InverseFourierCosTransform`, `InverseFourierTransform`.
