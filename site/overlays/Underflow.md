### Worked examples

```mathematica
In[1]:= Exp[-10.^10]  (* below the exponent range of arbitrary-precision numbers *)
```

```mathematica
In[1]:= Exp[-800.]  (* a result that only underflows a double is promoted instead *)
```

```mathematica
In[1]:= {Underflow[] == 0, Sign[Underflow[]], Underflow[] > 0}  (* not 0: a tiny positive number *)
```

```mathematica
In[1]:= {3. Underflow[], 1. + Underflow[]}  (* machine arithmetic rounds it to 0. *)
```

```mathematica
In[1]:= {-3 Underflow[], Underflow[]^2, Underflow[] + 1}  (* exact arithmetic keeps it symbolic *)
```

```mathematica
In[1]:= {1/Underflow[], N[Underflow[]]}  (* its reciprocal is Overflow[], and N gives 0. *)
```

```mathematica
In[1]:= Check[Exp[-10.^10], "underflowed"]  (* the General::unfl message goes through the message funnel *)
```

### Notes

- `Underflow[]` stands for a nonzero number too small for the exponent range of arbitrary-precision numbers. It is announced with `General::unfl`. It is not `0`: `Underflow[] == 0` is `False`, and its sign is `1`.
- A machine result that only underflows a double is promoted to an extended-exponent number instead.
- A machine factor or term rounds it away (`3. Underflow[]` is `0.`, `1. + Underflow[]` is `1.`). Exact arithmetic keeps it symbolic and keeps its sign (`-3 Underflow[]` is `-Underflow[]`). `N[Underflow[]]` is `0.`, and `1/Underflow[]` is `Overflow[]`.
- Attributes: `Protected`.
