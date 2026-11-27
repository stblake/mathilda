### Worked examples

```mathematica
In[1]:= CountRoots[x^5 - 3 x + 1, x]  (* real roots *)
```

```mathematica
In[1]:= CountRoots[x^5 - 3 x + 1, {x, 0, 2}]  (* real roots in a closed interval *)
```

```mathematica
In[1]:= CountRoots[(x - 1)^3 (x + 2), x]  (* roots are counted with multiplicity *)
```

```mathematica
In[1]:= CountRoots[x^4 + 1, {x, -1 - I, 1 + I}]  (* complex ends give a rectangle *)
```

```mathematica
In[1]:= CountRoots[x^12 - 1, {x, 0, 1 + I}]  (* 1 and I on the corners, two roots inside *)
```

```mathematica
In[1]:= CountRoots[x^40 - 2 (10 x - 1)^2, {x, 0, 1/5}]  (* two roots 1.4*10^-21 apart, separated exactly *)
```

```mathematica
In[1]:= CountRoots[ChebyshevT[50, x], {x, -1, 1}]  (* all 50 roots in [-1, 1] *)
```

```mathematica
In[1]:= CountRoots[x^2 - Sqrt[2], x]  (* an irrational coefficient: CountRoots::nmet, unevaluated *)
```

### Notes

- `CountRoots[poly, x]` counts real roots with multiplicity. `CountRoots[poly, {x, a, b}]` counts roots in the closed interval `[a, b]` (either end may be infinite), or in the closed rectangle with opposite corners `a` and `b` when either is complex.
- The count is exact. A squarefree decomposition and Sturm sequences handle the real case. In the rectangle case, boundary roots are counted exactly and certified isolating balls count the interior.
- Coefficients must be rational. An approximate coefficient stands for its exact binary value, and Gaussian rationals are allowed for a real count. An irrational coefficient gives `CountRoots::nmet`, and a second variable gives `CountRoots::nuniv`. In both cases the call stays unevaluated.
- The zero polynomial gives `Infinity`.
- Attributes: `Protected`.
