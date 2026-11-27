### Worked examples

```mathematica
In[1]:= BitClear[15, 2]  (* 1111 -> 1011 *)
```

```mathematica
In[1]:= BitClear[5, 100]  (* a non-negative integer has no high bits to clear *)
```

```mathematica
In[1]:= {BitClear[-1, 0], BitClear[-1, 64]}  (* clearing a bit of a negative integer subtracts 2^k, growing it past int64 *)
```

```mathematica
In[1]:= BitClear[2^70 + 1, 70]  (* a bignum demotes to a machine integer *)
```

```mathematica
In[1]:= BitClear[Range[8], 0]  (* rounds each element of a packed list down to even *)
```

```mathematica
In[1]:= CompileDiagnostics[{{n, _Integer}}, BitClear[n, 3]]  (* lowers in Compile[] *)
```

### Notes

- Attributes: `Listable`, `Protected`.
- Negative integers are two's complement with unlimited width, so clearing a high bit of
  a negative integer makes it larger in magnitude.
- A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves
  the call unevaluated with no message, as for `BitSet` and `BitGet`.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitclear_i64`.
- See also: `BitSet`, `BitGet`, `BitAnd`.
