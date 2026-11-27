### Worked examples

```mathematica
In[1]:= BitAnd[12, 10]  (* 1100 AND 1010 = 1000 *)
```

```mathematica
In[1]:= BitAnd[-6, 7]  (* negative integers are read in two's complement: ...11010 AND 111 = 010 *)
```

```mathematica
In[1]:= BitAnd[2^100 + 5, -1 - 2^70]  (* bignums of either sign are exact; the mask clears only bit 70 *)
```

```mathematica
In[1]:= BitAnd[Range[10], 6]  (* threads over a packed list through the int64 kernel *)
```

```mathematica
In[1]:= Developer`PackedArrayQ[BitAnd[Range[10], 6]]  (* the result stays packed *)
```

```mathematica
In[1]:= {BitAnd[3, 5, x], BitAnd[x, y, y, -1], BitAnd[x, 0, y]}  (* integers fold, duplicates collapse, -1 drops and 0 absorbs *)
```

```mathematica
In[1]:= CompileDiagnostics[{{v, _Integer, 1}}, BitAnd[v, 6]]  (* lowers in Compile[] at array shape *)
```

### Notes

- Attributes: `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. `BitAnd[]` is `-1`, the identity for AND.
- Integers have unlimited two's-complement width, so a negative operand has every
  high bit set.
- The symbolic rules are idempotence (`BitAnd[x, x]` is `x`), the identity `-1` and the
  absorbing `0`. A non-integer number is left in the call silently, with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths compute the same int64 `a & b`.
- See also: `BitOr`, `BitXor`, `BitNot`, `BitGet`.
