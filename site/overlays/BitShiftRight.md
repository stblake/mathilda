### Worked examples

```mathematica
In[1]:= BitShiftRight[40, 3]  (* drops the three low bits *)
```

```mathematica
In[1]:= BitShiftRight[{-8, -7, -1}, 1]  (* negative integers truncate toward zero *)
```

```mathematica
In[1]:= BitShiftRight[2^100, 90]  (* a bignum shifts down to a machine integer *)
```

```mathematica
In[1]:= {BitShiftRight[7], BitShiftRight[5, -2]}  (* one argument shifts by one place; a negative count shifts left *)
```

```mathematica
In[1]:= BitShiftRight[3 + 5 I, 1]  (* each part of a Gaussian integer shifts *)
```

```mathematica
In[1]:= Developer`PackedArrayQ[BitShiftRight[Range[10, 50, 10], 2]]  (* a packed list stays packed *)
```

```mathematica
In[1]:= CompileDiagnostics[{{n, _Integer}}, BitShiftRight[n, 3]]  (* lowers in Compile[] *)
```

### Notes

- `BitShiftRight[n, k]` equals `BitShiftLeft[n, -k]` for every argument.
- For a negative integer the result truncates toward zero (`-7` shifted by one is `-3`),
  so it is not the two's-complement arithmetic shift, which floors.
- Attributes: `Listable`, `Protected`.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitShiftLeft`, `Quotient`, `IntegerPart`.
