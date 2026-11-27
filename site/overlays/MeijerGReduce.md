### Worked examples

```mathematica
In[1]:= MeijerGReduce[Sin[x], x]  (* an argument c x^2 uses the four-argument form with w = x/2 and exponent 1/2 *)
```

```mathematica
In[1]:= MeijerGReduce[Sin[Sqrt[x]], x]  (* a fractional power keeps the three-argument form *)
```

```mathematica
In[1]:= MeijerGReduce[x^2 BesselJ[0, x] + Log[1 + a x], x]  (* sums map term by term, and powers of x stay outside *)
```

```mathematica
In[1]:= MeijerGReduce[E^(2 + 3 x), x]  (* a constant part of an exponent is split off *)
```

```mathematica
In[1]:= MeijerGReduce[(1 - x)^(a - 1) UnitStep[1 - x], x]  (* a binomial times the unit step is a single G *)
```

```mathematica
In[1]:= Activate[MeijerGReduce[BesselK[0, 2 x], x]] /. x -> 0.5  (* activation recovers BesselK[0, 1.] *)
```

```mathematica
In[1]:= Activate[MeijerGReduce[ArcTan[x], x]] - ArcTan[x] /. x -> 0.7  (* a numeric round-trip check *)
```

```mathematica
In[1]:= MeijerGReduce[3 x^2, x]  (* a constant times a power of x is returned unchanged *)
```

### Notes

- `MeijerGReduce[expr, x]` writes `expr` in terms of `Inactive[MeijerG]` for `x > 0`. `Activate` turns the result back into `MeijerG`, which evaluates to the original function there.
- In a product, each transcendental factor becomes its own G function, so a product of two such factors is a product of two G functions, not one fused G.
- The table is the one `Integrate[..., Method -> "Roach"]` decomposes integrands with, so the two cannot drift apart. A factor with no entry is left as it is. When no factor converts (for example `MeijerGReduce[foo[x], x]`) the call stays unevaluated, and so does a non-symbol second argument.
- Attributes: `Protected`.
