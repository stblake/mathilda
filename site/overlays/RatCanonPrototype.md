### Worked examples

```mathematica
In[1]:= RatCanonPrototype[(x^2 - 1)/(x - 1)]  (* Cancels a common factor *)
In[2]:= RatCanonPrototype[1/(x - y) - 1/(x + y)]  (* Combines fractions *)
In[3]:= RatCanonPrototype[x/(x + 1) + 1/(x + 1)]
```

```mathematica
In[1]:= RatCanonPrototype[(E^(2 x) - 1)/(E^x - 1)]  (* The exponential counts as one variable *)
In[2]:= RatCanonPrototype[(Log[x]^2 - 1)/(Log[x] + 1)]  (* So does a logarithm *)
In[3]:= RatCanonPrototype[(f[x]^2 - 1)/(f[x] - 1)]  (* And an undefined function *)
```

```mathematica
In[1]:= RatCanonPrototype[(x - 1)/(Sqrt[x] - 1)]  (* Sqrt[x] and x count as unrelated, so nothing cancels *)
In[2]:= RatCanonNormalize[(x - 1)/(Sqrt[x] - 1)]  (* The full version knows that Sqrt[x]^2 is x *)
In[3]:= RatCanonPrototype[(x + I)/(x^2 + 1)]  (* In the same way the factor x + I is not found *)
```

```mathematica
In[1]:= RatCanonPrototype[Sin[x]^2 + Cos[x]^2]  (* Sines and cosines are not supported: the input is returned *)
```

### Notes

- `RatCanonPrototype[expr]` brings a rational expression in `x`, `E^x`, `Log[x]`, `Sqrt[x]` and similar functions to one reduced fraction.
- Each such function is replaced by a new variable. Relations between them are not used, so the result can keep a common factor.
- Input that the reduction does not accept stays unevaluated: a plain number, machine numbers, an equation, sines and cosines, or a radical of a number such as `1/(1 + Sqrt[2])`.
- It is an internal helper. In ordinary work use `Together`, `Cancel` or `Simplify`.
- See also `RatCanonNormalize`, `Together`, `Cancel`, `Simplify`.
