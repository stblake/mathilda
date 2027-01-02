### Worked examples

```mathematica
In[1]:= InverseLaplaceTransform[1/(s^2 + 4), s, t]  (* A rational function *)
In[2]:= InverseLaplaceTransform[{1/s^3, 1/(s - a), s/(s^2 + b^2)}, s, t]  (* A list is inverted element by element *)
In[3]:= InverseLaplaceTransform[(s + 3)/((s + 1) (s + 2)^2), s, t]  (* Simple and double poles *)
In[4]:= InverseLaplaceTransform[E^(-2 s)/s^2, s, t]  (* An exponential factor is a delay *)
In[5]:= InverseLaplaceTransform[s/(s + 1), s, t]  (* A function that does not vanish at infinity contains an impulse *)
```

```mathematica
In[1]:= InverseLaplaceTransform[1/Sqrt[s], s, t]  (* Entries of the table *)
In[2]:= InverseLaplaceTransform[1/Sqrt[s^2 + 1], s, t]
In[3]:= InverseLaplaceTransform[Log[1 + 1/s], s, t]  (* By differentiation in s *)
In[4]:= InverseLaplaceTransform[E^(-k Sqrt[s]), s, t, Assumptions -> k > 0]  (* The assumption removes the condition on k *)
In[5]:= InverseLaplaceTransform[1/(s1^2 s2), {s1, s2}, {t1, t2}]  (* Two variables *)
```

```mathematica
In[1]:= InverseLaplaceTransform[1/(s (s^2 + 2 s + 5)), s, t]  (* Application: the step response of a damped oscillator *)
In[2]:= LaplaceTransform[InverseLaplaceTransform[1/(s^2 + 4), s, t], t, s]  (* The forward transform gives the input back *)
```

### Options

| option | default | meaning |
|---|---|---|
| `Assumptions` | `$Assumptions` | conditions on parameters, for example `k > 0`; they are added to `$Assumptions` during the computation |

Other rules given as options are accepted and have no effect.

### Notes

`InverseLaplaceTransform[F, s, t]` gives the function of `t`, for `t > 0`, whose Laplace transform is `F`. Terms with a delay contain `HeavisideTheta`, and terms that do not vanish for large `s` contain `DiracDelta` and its derivatives.

The result is exact. An `F` outside the methods stays unevaluated; there is no numerical inversion. If the validity depends on the sign of a parameter that is not known, the result is a `ConditionalExpression`.

See also: `LaplaceTransform`, `InverseFourierTransform`, `Residue`.
