### Worked examples

```mathematica
In[1]:= BitSet[42, 9]  (* 42 + 2^9 *)
```

```mathematica
In[1]:= BitSet[0, 64]  (* the result grows past int64 into a bignum *)
```

```mathematica
In[1]:= {BitSet[-1, 100], BitSet[-2^64, 63]}  (* a negative n already has its high bits set; a bignum can shrink back to int64 *)
```

```mathematica
In[1]:= BitSet[Range[0, 5], 3]  (* threads over a packed list *)
```

```mathematica
In[1]:= BitSet[5, {0, 1, 2, 3}]  (* or over the bit positions *)
```

```mathematica
In[1]:= BitSet[5, -1]  (* a negative position is left unevaluated *)
```

```mathematica
In[1]:= CompileDiagnostics[{{v, _Integer, 1}}, BitSet[v, 3]]  (* lowers in Compile[] *)
```

### Notes

- Bit `k` is the coefficient of `2^k`, counted from 0 at the right.
- Attributes: `Listable`, `Protected`.
- A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves
  the call unevaluated with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitset_i64`. When the
  answer needs a bignum, each falls back to GMP.
- See also: `BitClear`, `BitGet`, `BitOr`.
