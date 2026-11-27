### Worked examples

```mathematica
In[1]:= {Sech[0], Sech[Infinity], Sech[I Pi/3], Sech[Log[2]], Sech[2 + I Pi]}  (* special values and folds *)
```

```mathematica
In[1]:= N[Sech[1], 30]  (* 30 digits *)
```

```mathematica
In[1]:= Sech[Range[0., 2., 0.5]]  (* a packed machine-real list *)
```

```mathematica
In[1]:= Sech[1. + 1. I]  (* a complex argument *)
```

```mathematica
In[1]:= Sech[800.]  (* below the double range the value is promoted, not 0. *)
```

```mathematica
In[1]:= D[Sech[x], x]  (* the derivative *)
```

```mathematica
In[1]:= Simplify[Sech[x]^2 + Tanh[x]^2]  (* the hyperbolic Pythagorean identity *)
```

### Notes

- `Sech[z] = 1/Cosh[z]` is even, with `Sech[0] = 1` and `Sech[+-Infinity] = 0`.
- Automatic rewrites: `Sech[I y] = Sec[y]`, a shift by `I Pi` changes the sign (`Sech[2 + I Pi] = -Sech[2]`), `Sech[Log[a]] = 2 a/(a^2 + 1)`, and `Sech[ArcSech[x]] = x`.
- A machine result below the double range is promoted to an extended-exponent number (`Sech[800.]` is `7.33575*10^-348`), not rounded to `0.`. A magnitude past even that range gives `Underflow[]`.
- Scalar, packed list, `NDArray` and `Compile[]` share one machine helper and agree.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
