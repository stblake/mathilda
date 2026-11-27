### Worked examples

```mathematica
In[1]:= BitShiftLeft[5, 3]  (* 5 * 2^3 *)
```

```mathematica
In[1]:= BitShiftLeft[1, 100]  (* grows into a bignum *)
```

```mathematica
In[1]:= {BitShiftLeft[-3, 2], BitShiftLeft[5]}  (* negative integers shift exactly; one argument shifts by one place *)
```

```mathematica
In[1]:= BitShiftLeft[-5, -1]  (* a negative count shifts right, truncating toward zero *)
```

```mathematica
In[1]:= BitShiftLeft[Range[5], 2]  (* threads over a packed list *)
```

```mathematica
In[1]:= BitShiftLeft[1.5, 3]  (* a non-integer is scaled by 2^k *)
```

```mathematica
In[1]:= CompileDiagnostics[{{v, _Integer, 1}}, BitShiftLeft[v, 3]]  (* lowers in Compile[] at array shape *)
```

### Notes

- `BitShiftLeft[n, k]` is `n * 2^k`. With a negative `k` it is `IntegerPart[n / 2^-k]`,
  which truncates toward zero, not toward minus infinity.
- Attributes: `Listable`, `Protected`.
- A non-integer numeric shift count such as `1.5` raises `BitShiftLeft::intm` and stays
  unevaluated. A shift too large for GMP gives `Overflow[]`.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitshiftleft_i64`.
- See also: `BitShiftRight`, `BitLength`.
