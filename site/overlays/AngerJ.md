### Worked examples

```mathematica
In[1]:= AngerJ[2, z]  (* an integer order is exactly BesselJ *)
```

```mathematica
In[1]:= AngerJ[1/2, 0]  (* at z = 0 the value is Sin[nu Pi]/(nu Pi) *)
```

```mathematica
In[1]:= AngerJ[nu, 0]  (* a symbolic order keeps the Sinc form *)
```

```mathematica
In[1]:= N[AngerJ[1/3, 2], 30]  (* arbitrary precision through arb's regularized 1F2 *)
```

```mathematica
In[1]:= AngerJ[{0.5, 1.5, 2.5}, 1.0]  (* a machine-real list threads through the packed kernel *)
```

```mathematica
In[1]:= AngerJ[0.5, 1.0 + 2.0 I]  (* a complex argument *)
```

```mathematica
In[1]:= D[AngerJ[nu, z], z]  (* the derivative is a difference of neighbouring orders *)
```

### Notes

- `AngerJ[nu, z]` is (1/π)∫₀^π cos(ν t − z sin t) dt. It coincides with `BesselJ[n, z]` at every integer order and differs from it at non-integer orders.
- Exact non-integer orders with symbolic or nonzero `z` stay unevaluated. `N` gives their values.
- Machine real arguments use a shared `double` kernel, so the scalar, packed, `NDArray` and `Compile[]` results agree. Complex and arbitrary-precision arguments use arb.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `WeberE`, `BesselJ`, `StruveH`.
