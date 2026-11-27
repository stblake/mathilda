### Worked examples

```mathematica
In[1]:= Exp[10.^25]  (* past the exponent range of arbitrary-precision numbers *)
```

```mathematica
In[1]:= Exp[800.]  (* a result that only overflows a double is promoted instead *)
```

```mathematica
In[1]:= MachineNumberQ[Exp[800.]]  (* the promoted value is not a machine number *)
```

```mathematica
In[1]:= Check[Exp[10.^25], "overflowed"]  (* the General::ovfl message goes through the message funnel *)
```

```mathematica
In[1]:= {Overflow[] + 1, 2 Overflow[]}  (* arithmetic absorbs it *)
```

```mathematica
In[1]:= {1/Overflow[], Overflow[] Underflow[]}  (* its reciprocal is Underflow[] *)
```

```mathematica
In[1]:= Head[Overflow[]]  (* a zero-argument expression *)
```

### Notes

- `Overflow[]` stands for a number too large for even the extended exponent range of arbitrary-precision numbers. It is announced with `General::ovfl`, which `Quiet` silences and `Check` detects.
- A machine result that only overflows a double is not `Overflow[]`: it is promoted to an extended-exponent number that is not a machine number.
- Arithmetic absorbs it: `Overflow[] + 1`, `2 Overflow[]` and `-Overflow[]` are all `Overflow[]`, so the sign of a negative overflow is lost (`-Exp[10.^25]` gives `Overflow[]`). Its reciprocal is `Underflow[]`, and `Overflow[] Underflow[]` is `Indeterminate`.
- Attributes: `Protected`.
