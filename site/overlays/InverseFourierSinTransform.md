### Worked examples

```mathematica
In[1]:= InverseFourierSinTransform[w/(1 + w^2), w, t]  (* A rational spectrum *)
In[2]:= InverseFourierSinTransform[E^(-w), w, t]
In[3]:= InverseFourierSinTransform[w E^(-w^2/2), w, t]  (* This function is its own sine transform *)
In[4]:= InverseFourierSinTransform[1/w, w, t]  (* A step: constant for t > 0 *)
```

```mathematica
In[1]:= InverseFourierSinTransform[w/(1 + w^2), w, t, FourierParameters -> {1, 1}]  (* The factor is 1/Pi *)
In[2]:= InverseFourierSinTransform[E^(-w), w, t] == FourierSinTransform[E^(-w), w, t]  (* With the default parameters the transform is its own inverse *)
In[3]:= InverseFourierSinTransform[FourierSinTransform[t E^(-t^2), t, w], w, t]  (* Back to the function *)
In[4]:= Simplify[InverseFourierSinTransform[FourierSinTransform[x E^(-x^2), x, k] E^(-k^2), k, x]]  (* Application: heat flow on a half line whose end is kept at temperature 0, at time 1 *)
```

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention; use the same pair as in `FourierSinTransform` |

With `{a, b}` the result is `2 Sqrt[Abs[b]/(2 Pi)^(1 + a)] Integrate[F Sin[b w t], {w, 0, Infinity}]`. Other option names are ignored.

### Notes

`InverseFourierSinTransform[F, w, t]` gives the function whose sine transform is `F`. The result describes the function for `t > 0`; as a formula it is odd in `t`, so `Sign[t]` may appear.

See also: `FourierSinTransform`, `InverseFourierCosTransform`, `InverseFourierTransform`.
