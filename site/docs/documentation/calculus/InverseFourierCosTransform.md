# InverseFourierCosTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseFourierCosTransform[F, w, t]`**

gives Sqrt\[|b|/(2 Pi)^(1 + a)\] 2 Integrate\[F Cos\[b w t\], {w, 0, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}).

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A rational spectrum

```mathematica
In[1]:= InverseFourierCosTransform[1/(1 + w^2), w, t]
Out[1]= Sqrt[Pi]/(Sqrt[2] E^Abs[t])
```

```mathematica
In[2]:= InverseFourierCosTransform[E^(-w), w, t]
Out[2]= Sqrt[2]/(Sqrt[Pi] (1 + t^2))
```

A Gaussian

```mathematica
In[3]:= InverseFourierCosTransform[E^(-w^2/4), w, t]
Out[3]= Sqrt[2]/E^t^2
```

All frequencies up to 1

```mathematica
In[4]:= InverseFourierCosTransform[UnitBox[w/2], w, t]
Out[4]= (Sqrt[2] Sin[t])/(Sqrt[Pi] t)
```

The factor is 1/Pi

```mathematica
In[5]:= InverseFourierCosTransform[1/(1 + w^2), w, t, FourierParameters -> {1, 1}]
Out[5]= 1/(2 E^Abs[t])
```

With the default parameters the transform is its own inverse

```mathematica
In[6]:= InverseFourierCosTransform[E^(-w), w, t] == FourierCosTransform[E^(-w), w, t]
Out[6]= True
```

Back to the function

```mathematica
In[7]:= InverseFourierCosTransform[FourierCosTransform[E^(-t^2), t, w], w, t]
Out[7]= E^(-t^2)
```

Application: heat flow on a half line with an insulated end, at time 1

```mathematica
In[8]:= Simplify[InverseFourierCosTransform[FourierCosTransform[E^(-x^2), x, k] E^(-k^2), k, x]]
Out[8]= 1/(Sqrt[5] E^(1/5 x^2))
```

## Implementation notes

**Algorithm.** `builtin_inversefouriercostransform` calls `fourier` in `src/calculus/transforms_extra.c` with the kind `-2`. The integral is the same as in `FourierCosTransform`; only the factor differs, `(2 Pi)^(1 + a)` in place of `(2 Pi)^(1 - a)`. For `a = 0` the two functions agree.

The program `FT` of `src/internal/Transforms.m` continues `F` to negative `w` as an even function (`evenExt`) and takes the full Fourier transform of the continuation with `ftG`, by rules for Gaussians, exponentials, pulse functions and `DiracDelta`, and by residues for rational functions.

If the rules fail, the half-line integral is given to `Integrate`. A condition in its answer is accepted only when it holds at the three points 1/3, 7/5 and 11/4.

**Data structures.** Plain expressions and rewrite rules, loaded on first use.

**Complexity / limits.** Fast by rules; the fallback costs what `Integrate` costs. The second argument must be a symbol. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FourierTransform](../../calculus/FourierTransform/), [InverseFourierTransform](../../calculus/InverseFourierTransform/), [FourierSinTransform](../../calculus/FourierSinTransform/), [FourierCosTransform](../../calculus/FourierCosTransform/), [InverseFourierSinTransform](../../calculus/InverseFourierSinTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/internal/Transforms.m`](https://github.com/stblake/mathilda/blob/main/src/internal/Transforms.m)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention; use the same pair as in `FourierCosTransform` |

With `{a, b}` the result is `2 Sqrt[Abs[b]/(2 Pi)^(1 + a)] Integrate[F Cos[b w t], {w, 0, Infinity}]`. Other option names are ignored.

### Notes

`InverseFourierCosTransform[F, w, t]` gives the function whose cosine transform is `F`. The result describes the function for `t > 0`; as a formula it is even in `t`, so `Abs[t]` may appear.

See also: `FourierCosTransform`, `InverseFourierSinTransform`, `InverseFourierTransform`.
