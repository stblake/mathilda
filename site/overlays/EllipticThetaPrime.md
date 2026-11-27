### Worked examples

```mathematica
In[1]:= EllipticThetaPrime[1, 0, 0]  (* every derivative is 0 at nome 0 *)
```

```mathematica
In[1]:= EllipticThetaPrime[3, 0, q]  (* the derivatives of theta_2, theta_3 and theta_4 vanish at u = 0 *)
```

```mathematica
In[1]:= EllipticThetaPrime[1, 0.3]  (* the two-argument form is the derivative at u = 0 *)
```

```mathematica
In[1]:= N[EllipticThetaPrime[3, 1/3, 1/5], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= EllipticThetaPrime[2, {0., 0.5, 1.0}, 0.3]  (* a machine-real list of u values *)
```

```mathematica
In[1]:= EllipticThetaPrime[4, 0.5 + 0.2 I, 0.3]  (* a complex u *)
```

### Notes

- `EllipticThetaPrime[a, u, q]` is ∂θₐ(u, q)/∂u, the target of `D[EllipticTheta[a, u, q], u]`.
- Values come from the same q-series, differentiated term by term. arb's theta jet is used near |q| = 1.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
