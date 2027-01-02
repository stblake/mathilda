### Worked examples

```mathematica
In[1]:= LaplaceTransform[t^3, t, s]  (* A power *)
In[2]:= LaplaceTransform[E^(-2 t) Cos[3 t], t, s]  (* An exponential factor shifts s *)
In[3]:= LaplaceTransform[{1, Sin[a t], Cosh[t]}, t, s]  (* A list is transformed element by element *)
In[4]:= LaplaceTransform[BesselJ[0, t], t, s]  (* A special function, through the integral *)
In[5]:= LaplaceTransform[DiracDelta[t - 2], t, s]  (* An impulse at time 2 *)
In[6]:= Simplify[LaplaceTransform[HeavisideTheta[t - 1] (t - 1), t, s]]  (* A delay gives an exponential factor *)
```

```mathematica
In[1]:= LaplaceTransform[y''[t], t, s]  (* The derivative rule, with the initial values *)
In[2]:= LaplaceTransform[t f[t], t, s]  (* Rules for an unspecified function *)
In[3]:= LaplaceTransform[Floor[t], t, s]  (* A staircase, by summing over the steps *)
In[4]:= LaplaceTransform[t^2, t, 3]  (* The value at a number *)
In[5]:= LaplaceTransform[t^n, t, s, Assumptions -> n > 0]
```

```mathematica
In[1]:= eq = LaplaceTransform[y''[t] + y[t] - t, t, s] /. {LaplaceTransform[y[t], t, s] -> Y, y[0] -> 0, y'[0] -> 0}  (* Application: y'' + y = t with zero initial values *)
In[2]:= InverseLaplaceTransform[Y /. First[Solve[eq == 0, Y]], s, t]  (* Solve for the transform and go back *)
```

### Options

| option | default | meaning |
|---|---|---|
| `Assumptions` | none | conditions on parameters, for example `n > 0`, used when the defining integral is evaluated |

`Assumptions` must be the fourth argument. Other options leave the call unevaluated.

### Notes

`LaplaceTransform[f, t, s]` is the one-sided transform `Integrate[f E^(-s t), {t, 0, Infinity}]`. The result is the function of `s` that the integral gives where it converges, without a condition on `s`.

A transform that cannot be found stays unevaluated; constant factors and sums are still taken apart. `t` must be a symbol, and `s` a symbol or a value. At a number where the integral diverges the call stays unevaluated.

See also: `InverseLaplaceTransform`, `FourierTransform`, `DSolve`.
