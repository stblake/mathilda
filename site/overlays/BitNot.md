### Worked examples

```mathematica
In[1]:= BitNot[0]  (* all bits on is -1 in two's complement *)
```

```mathematica
In[1]:= BitNot[{5, -5, 2^70}]  (* always -1 - n, for bignums too *)
```

```mathematica
In[1]:= BitNot[-2^63]  (* the int64 complement is total *)
```

```mathematica
In[1]:= BitNot[BitNot[x]]  (* the involution rule *)
```

```mathematica
In[1]:= BitNot[2.5]  (* a non-integer stays unevaluated *)
```

```mathematica
In[1]:= CompileDiagnostics[{{v, _Integer, 1}}, BitNot[v]]  (* lowers in Compile[] at array shape *)
```

### Notes

- `BitNot[n]` equals `-1 - n` for every integer, machine or bignum.
- Attributes: `Listable`, `Protected`.
- A non-integer argument is left unevaluated with no message. A wrong argument count
  raises `BitNot::argx`.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitAnd`, `BitXor`, `BitLength`.
