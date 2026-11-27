### Worked examples

```mathematica
In[1]:= BitOr[12, 10]  (* 1100 OR 1010 = 1110 *)
```

```mathematica
In[1]:= BitOr[-8, 3]  (* two's complement: ...11000 OR 011 = ...11011 *)
```

```mathematica
In[1]:= BitOr[2^80, 1]  (* bignum operand *)
```

```mathematica
In[1]:= BitOr[Range[8], 1]  (* sets the low bit of every element of a packed list *)
```

```mathematica
In[1]:= {BitOr[1, 2, x], BitOr[-1, x, 2.5]}  (* integers fold into one constant, and -1 absorbs everything *)
```

```mathematica
In[1]:= CompileDiagnostics[{{n, _Integer}}, BitOr[n, 6]]  (* lowers in Compile[] *)
```

### Notes

- Attributes: `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. `BitOr[]` is `0`.
- Negative integers are read in two's complement with unlimited width.
- The symbolic rules are idempotence, the identity `0` and the absorbing `-1`. A
  non-integer number is left in the call with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitAnd`, `BitXor`, `BitSet`.
