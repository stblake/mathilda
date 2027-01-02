### Worked examples

```mathematica
In[1]:= FourierCosTransform[E^(-t), t, w]  (* The half-line integral of f Cos[w t], times Sqrt[2/Pi] *)
In[2]:= FourierCosTransform[E^(-t^2), t, w]
In[3]:= FourierCosTransform[1/(1 + t^2), t, w]  (* A rational function *)
In[4]:= FourierCosTransform[UnitBox[t/2], t, w]  (* A pulse from 0 to 1 *)
In[5]:= FourierCosTransform[1/Sqrt[t], t, w]  (* This function is its own cosine transform for w > 0 *)
```

```mathematica
In[1]:= FourierCosTransform[E^(-t), t, w, FourierParameters -> {1, 1}]  (* The factor is 2 *)
In[2]:= Sqrt[2/Pi] Integrate[E^(-t) Cos[w t], {t, 0, Infinity}, Assumptions -> w > 0]  (* The definition with the default parameters *)
In[3]:= FourierCosTransform[E^(-Abs[t]), t, w] == FourierTransform[E^(-Abs[t]), t, w]  (* For an even function it equals the Fourier transform *)
In[4]:= InverseFourierCosTransform[FourierCosTransform[E^(-t), t, w], w, t]  (* The inverse gives the even continuation *)
```

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention |

With `{a, b}` the transform is `2 Sqrt[Abs[b]/(2 Pi)^(1 - a)] Integrate[f Cos[b w t], {t, 0, Infinity}]`. For the default this factor is `Sqrt[2/Pi]`. Other option names are ignored.

### Notes

Only the values of `f` for `t > 0` are used. The cosine transform suits problems on a half line where the derivative is given at 0; the sine transform suits those where the value is given at 0.

A function that neither the rules nor `Integrate` can handle leaves the call unevaluated. `FourierDCT` is the discrete version for lists.

See also: `FourierSinTransform`, `InverseFourierCosTransform`, `FourierTransform`.
