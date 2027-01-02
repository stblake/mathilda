### Worked examples

```mathematica
In[1]:= InverseFourierCosTransform[1/(1 + w^2), w, t]  (* A rational spectrum *)
In[2]:= InverseFourierCosTransform[E^(-w), w, t]
In[3]:= InverseFourierCosTransform[E^(-w^2/4), w, t]  (* A Gaussian *)
In[4]:= InverseFourierCosTransform[UnitBox[w/2], w, t]  (* All frequencies up to 1 *)
```

```mathematica
In[1]:= InverseFourierCosTransform[1/(1 + w^2), w, t, FourierParameters -> {1, 1}]  (* The factor is 1/Pi *)
In[2]:= InverseFourierCosTransform[E^(-w), w, t] == FourierCosTransform[E^(-w), w, t]  (* With the default parameters the transform is its own inverse *)
In[3]:= InverseFourierCosTransform[FourierCosTransform[E^(-t^2), t, w], w, t]  (* Back to the function *)
In[4]:= Simplify[InverseFourierCosTransform[FourierCosTransform[E^(-x^2), x, k] E^(-k^2), k, x]]  (* Application: heat flow on a half line with an insulated end, at time 1 *)
```

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention; use the same pair as in `FourierCosTransform` |

With `{a, b}` the result is `2 Sqrt[Abs[b]/(2 Pi)^(1 + a)] Integrate[F Cos[b w t], {w, 0, Infinity}]`. Other option names are ignored.

### Notes

`InverseFourierCosTransform[F, w, t]` gives the function whose cosine transform is `F`. The result describes the function for `t > 0`; as a formula it is even in `t`, so `Abs[t]` may appear.

See also: `FourierCosTransform`, `InverseFourierSinTransform`, `InverseFourierTransform`.
