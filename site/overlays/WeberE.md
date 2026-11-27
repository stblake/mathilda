### Worked examples

```mathematica
In[1]:= WeberE[0, z]  (* order 0 is minus StruveH *)
```

```mathematica
In[1]:= WeberE[1, z]  (* a positive integer order is a polynomial minus StruveH[n, z] *)
```

```mathematica
In[1]:= WeberE[-3, z] == -WeberE[3, z]  (* negative orders follow WeberE[-n, z] = (-1)^n WeberE[n, z] *)
```

```mathematica
In[1]:= WeberE[1/2, 0]  (* at z = 0 the value is (1 - Cos[nu Pi])/(nu Pi) *)
```

```mathematica
In[1]:= N[WeberE[1/3, 2], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= WeberE[{0.5, 1.5, 2.5}, 1.0]  (* a machine-real list *)
```

```mathematica
In[1]:= WeberE[0.5, 1.0 + 2.0 I]  (* a complex argument *)
```

### Notes

- `WeberE[nu, z]` is (1/π)∫₀^π sin(ν t − z sin t) dt, the companion of `AngerJ`.
- Integer orders reduce exactly to a polynomial in z minus `StruveH[n, z]` (DLMF 11.10.15). Other exact orders stay unevaluated unless `z = 0`.
- `D[WeberE[nu, z], z] = (WeberE[nu-1, z] - WeberE[nu+1, z])/2`.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The packed, `NDArray` and `Compile[]` paths share the machine kernel.
