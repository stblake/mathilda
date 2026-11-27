### Worked examples

```mathematica
In[1]:= {Coth[0], Coth[Infinity], Coth[-Infinity], Coth[I Pi/4], Coth[Log[2]]}  (* special values; Coth of a Log is rational *)
```

```mathematica
In[1]:= N[Coth[1], 30]  (* 30 digits *)
```

```mathematica
In[1]:= Coth[Range[0.5, 2., 0.5]]  (* a packed machine-real list *)
```

```mathematica
In[1]:= Coth[1. + 1. I]  (* a complex argument *)
```

```mathematica
In[1]:= N[Coth[2 + I], 25]  (* a complex argument at 25 digits *)
```

```mathematica
In[1]:= {Coth[x + I Pi/2], Coth[ArcTanh[x]], Coth[ArcCoth[x]]}  (* the quarter-period shift and forward-of-inverse folds *)
```

```mathematica
In[1]:= Series[Coth[x], {x, 0, 5}]  (* the Laurent expansion at the pole *)
```

```mathematica
In[1]:= Simplify[Coth[x]^2 - Csch[x]^2]  (* the hyperbolic Pythagorean identity *)
```

### Notes

- `Coth[z] = Cosh[z]/Sinh[z]` is odd, with poles at `z = k I Pi`. `Coth[0]` and `Coth[0.]` are both `ComplexInfinity`, and `Coth[+-Infinity] = +-1`.
- Automatic rewrites: `Coth[I y] = -I Cot[y]`, the quarter-period shift `Coth[x + I Pi/2] = Tanh[x]`, a multiple of `I Pi` drops out, `Coth[Log[a]] = (a^2 + 1)/(a^2 - 1)`, and forward-of-inverse compositions such as `Coth[ArcTanh[x]] = 1/x`.
- Scalar, packed list, `NDArray` and `Compile[]` evaluate the same `1/tanh(x)` machine expression and agree.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
