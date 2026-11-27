### Worked examples

```mathematica
In[1]:= BitXor[12, 10]  (* 1100 XOR 1010 = 0110 *)
```

```mathematica
In[1]:= BitXor[-6, 3]  (* two's complement: ...11010 XOR 011 = ...11001 *)
```

```mathematica
In[1]:= BitXor[2^70, 2^70 + 9]  (* the shared high bit cancels and the result is a machine integer again *)
```

```mathematica
In[1]:= BitXor[Range[6], 3]  (* threads over a packed list *)
```

```mathematica
In[1]:= BitXor[x, x, y]  (* identical arguments cancel in pairs *)
```

```mathematica
In[1]:= BitXor[1, -1, x]  (* an odd number of -1 arguments is pulled out as BitNot *)
```

```mathematica
In[1]:= CompileDiagnostics[{{n, _Integer}}, BitXor[n, 6]]  (* lowers in Compile[] *)
```

### Notes

- Attributes: `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. `BitXor[]` is `0`.
- Pairs cancel before constants combine, and a `-1` becomes `BitNot`. Any other
  negative constant stays in the call.
- A concrete non-integer such as `2.5` that survives cancellation raises `BitXor::int`
  and the call stays unevaluated. This differs from `BitAnd` and `BitOr`, which leave
  non-integers silently.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitAnd`, `BitOr`, `BitNot`.
