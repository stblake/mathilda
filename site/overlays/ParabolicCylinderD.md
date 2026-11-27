### Worked examples

```mathematica
In[1]:= ParabolicCylinderD[nu, 0]  (* the value at z = 0 for every order *)
```

```mathematica
In[1]:= ParabolicCylinderD[2, z]  (* an exact integer order stays unevaluated *)
```

```mathematica
In[1]:= FunctionExpand[ParabolicCylinderD[2, z]]  (* expanding gives the Hermite form *)
```

```mathematica
In[1]:= N[ParabolicCylinderD[1/3, 2], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= ParabolicCylinderD[0.5, {-2., 0., 2., 10.}]  (* a machine-real list, decaying along the positive axis *)
```

```mathematica
In[1]:= ParabolicCylinderD[0.5, 1.0 + 1.0 I]  (* a complex argument *)
```

```mathematica
In[1]:= ParabolicCylinderD[-0.5 + 1.0 I, 1.5]  (* a complex order *)
```

```mathematica
In[1]:= ParabolicCylinderD[0.5, 60.]  (* an underflowing value returns as an extended-range real *)
```

### Notes

- `ParabolicCylinderD[nu, z]` is Whittaker's D_ν(z), the solution of w'' + (ν + 1/2 − z²/4) w = 0 that decays as z → +∞. It is entire in both ν and z.
- The machine kernel chooses the Tricomi U form for Re z > 0 and the Kummer M form elsewhere, so neither form cancels. Declines are answered by arb at 53 bits.
- `D[ParabolicCylinderD[nu, z], z] = z/2 ParabolicCylinderD[nu, z] - ParabolicCylinderD[nu + 1, z]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
