### Worked examples

```mathematica
In[1]:= FourierSinTransform[E^(-t), t, w]  (* The half-line integral of f Sin[w t], times Sqrt[2/Pi] *)
In[2]:= FourierSinTransform[t E^(-t^2), t, w]
In[3]:= FourierSinTransform[1/t, t, w]  (* For w > 0 the constant Sqrt[Pi/2] *)
In[4]:= FourierSinTransform[t/(1 + t^2), t, w]  (* A rational function *)
In[5]:= FourierSinTransform[t E^(-2 t), t, w]
```

```mathematica
In[1]:= FourierSinTransform[E^(-t), t, w, FourierParameters -> {1, 1}]  (* The factor is 2 *)
In[2]:= Sqrt[2/Pi] Integrate[E^(-t) Sin[w t], {t, 0, Infinity}, Assumptions -> w > 0]  (* The definition with the default parameters *)
In[3]:= FourierTransform[t E^(-t^2), t, w]/FourierSinTransform[t E^(-t^2), t, w]  (* For an odd function the Fourier transform is I times the sine transform *)
In[4]:= InverseFourierSinTransform[FourierSinTransform[E^(-t), t, w], w, t]  (* The inverse gives the odd continuation *)
```

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention |

With `{a, b}` the transform is `2 Sqrt[Abs[b]/(2 Pi)^(1 - a)] Integrate[f Sin[b w t], {t, 0, Infinity}]`. For the default this factor is `Sqrt[2/Pi]`. Other option names are ignored.

### Notes

Only the values of `f` for `t > 0` are used. The sine transform suits problems on a half line where the value of the solution is given at 0.

A function that neither the rules nor `Integrate` can handle leaves the call unevaluated. `FourierDST` is the discrete version for lists.

See also: `FourierCosTransform`, `InverseFourierSinTransform`, `FourierTransform`.
