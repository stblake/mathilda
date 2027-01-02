### Worked examples

```mathematica
In[1]:= InverseFourierTransform[E^(-w^2/2), w, t]  (* This Gaussian is its own transform *)
In[2]:= InverseFourierTransform[1/(1 + w^2), w, t]  (* By residues *)
In[3]:= InverseFourierTransform[DiracDelta[w - 2], w, t]  (* One frequency is a complex wave *)
In[4]:= InverseFourierTransform[UnitBox[w/2], w, t]  (* A band limited signal *)
In[5]:= InverseFourierTransform[Sinc[w], w, t]  (* A Sinc comes from a rectangular pulse *)
```

```mathematica
In[1]:= InverseFourierTransform[2/(1 + w^2), w, t, FourierParameters -> {1, -1}]  (* The factor is now 1/(2 Pi) and the kernel E^(I w t) *)
In[2]:= InverseFourierTransform[F'[w], w, t]  (* The derivative rule *)
In[3]:= InverseFourierTransform[FourierTransform[t E^(-t^2), t, w], w, t]  (* Back to the function *)
In[4]:= InverseFourierTransform[E^(-c w^2 - I w x0), w, x]  (* A phase factor shifts the result *)
In[5]:= InverseFourierTransform[FourierTransform[E^(-x^2/2), x, k] E^(-k^2 t), k, x]  (* Application: the heat equation, where each frequency k decays as E^(-k^2 t) *)
```

### Options

| option | default | meaning |
|---|---|---|
| `FourierParameters` | `{0, 1}` | a pair `{a, b}` that fixes the convention |

With `{a, b}` the result is `Sqrt[Abs[b]/(2 Pi)^(1 + a)] Integrate[F E^(-I b w t), {w, -Infinity, Infinity}]`. Use the same pair as in `FourierTransform`; `{1, -1}` and `{0, -2 Pi}` are the other common choices. Other option names are ignored.

### Notes

`InverseFourierTransform[F, w, t]` gives the function of `t` whose Fourier transform is `F`. With the default parameters it differs from `FourierTransform` only in the sign of the exponent.

An `F` that neither the rules nor `Integrate` can handle leaves the call unevaluated. For sampled data use `InverseFourier`.

See also: `FourierTransform`, `InverseFourierCosTransform`, `InverseLaplaceTransform`.
