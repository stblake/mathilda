### Worked examples

```mathematica
In[1]:= FourierTransform[E^(-t^2), t, w]  (* A Gaussian gives a Gaussian *)
In[2]:= FourierTransform[E^(-Abs[t]), t, w]
In[3]:= FourierTransform[UnitBox[t], t, w]  (* A rectangular pulse *)
In[4]:= FourierTransform[1/(1 + t^2), t, w]  (* A rational function, by residues *)
In[5]:= FourierTransform[1, t, w]  (* A constant gives a delta function *)
In[6]:= FourierTransform[Cos[3 t], t, w]  (* Two spectral lines *)
```

```mathematica
In[1]:= FourierTransform[E^(-t^2), t, w, FourierParameters -> {1, -1}]  (* No factor in front, and E^(-I w t) in the integral *)
In[2]:= FourierTransform[E^(-Pi t^2), t, f, FourierParameters -> {0, -2 Pi}]  (* Ordinary frequency: this Gaussian is its own transform *)
In[3]:= FourierTransform[x'[t], t, w]  (* The derivative rule for an unspecified function *)
In[4]:= FourierTransform[HeavisideTheta[t] E^(-2 t), t, w]  (* A decay that starts at time 0 *)
```

```mathematica
In[1]:= InverseFourierTransform[FourierTransform[E^(-Abs[t]), t, w], w, t]  (* The inverse gives the function back *)
In[2]:= Integrate[FourierTransform[E^(-t^2), t, w]^2, {w, -Infinity, Infinity}] == Integrate[E^(-2 t^2), {t, -Infinity, Infinity}]  (* With the default parameters the energy is the same on both sides *)
```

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
