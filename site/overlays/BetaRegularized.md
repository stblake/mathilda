### Worked examples

```mathematica
In[1]:= BetaRegularized[1/2, 2, 3]  (* positive integer parameters give a terminating binomial sum *)
```

```mathematica
In[1]:= BetaRegularized[z, 1, b]  (* the case a = 1 is elementary *)
```

```mathematica
In[1]:= N[BetaRegularized[1/3, 1/2, 5/2], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= BetaRegularized[{0.1, 0.5, 0.9}, 2.5, 3.5]  (* a machine-real list threads through the packed kernel *)
```

```mathematica
In[1]:= BetaRegularized[0.2, 0.5, 2.0, 3.0]  (* the four-argument form is I_z1(a, b) - I_z0(a, b) *)
```

```mathematica
In[1]:= BetaRegularized[0.5 + 0.5 I, 2.0, 3.0]  (* a complex z *)
```

```mathematica
In[1]:= BetaRegularized[0.5, 1.*^6, 1.*^6]  (* huge symmetric parameters still give exactly one half *)
```

```mathematica
In[1]:= D[BetaRegularized[z, a, b], z]  (* the z-derivative is the beta density *)
```

### Notes

- `BetaRegularized[z, a, b]` is I_z(a, b) = `Beta[z, a, b]/Beta[a, b]`, the CDF of the beta distribution for 0 ≤ z ≤ 1.
- Exact rules: a non-positive integer a gives 1, a non-positive integer b gives 0, a = 1 gives 1 − (1 − z)^b, and b = 1 gives z^a − 0^a. Other exact calls stay unevaluated.
- For real 0 ≤ z ≤ 1 and positive a, b, the machine kernel uses a continued fraction. arb takes over inside the same kernel wherever the fraction would lose accuracy, so scalar, packed and `Compile[]` results agree.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
