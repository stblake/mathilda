### Worked examples

```mathematica
In[1]:= BitGet[42, Range[0, 6]]  (* the binary digits of 42 = 101010, least significant first *)
```

```mathematica
In[1]:= {BitGet[-1, 100], BitGet[-42, 3]}  (* two's complement: every high bit of a negative integer is 1 *)
```

```mathematica
In[1]:= BitGet[2^100, 100]  (* reads a bignum in place *)
```

```mathematica
In[1]:= BitGet[Range[8], 1]  (* threads over a packed list *)
```

```mathematica
In[1]:= BitGet[5, -1]  (* a negative position is left unevaluated *)
```

```mathematica
In[1]:= CompileDiagnostics[{{v, _Integer, 1}}, BitGet[v, 3]]  (* lowers in Compile[] at array shape *)
```

### Notes

- Bit `k` is the coefficient of `2^k`. The answer is always `0` or `1`.
- Attributes: `Listable`, `Protected`.
- A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves
  the call unevaluated with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitget_i64`.
- See also: `BitSet`, `BitClear`, `IntegerDigits`, `BitLength`.
