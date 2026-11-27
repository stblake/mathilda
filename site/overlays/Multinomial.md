### Worked examples

```mathematica
In[1]:= Multinomial[2, 3, 4]  (* 9!/(2! 3! 4!) *)
```

```mathematica
In[1]:= Coefficient[(x + y + z)^9, x^2 y^3 z^4]  (* the coefficient in the multinomial expansion *)
```

```mathematica
In[1]:= Multinomial[a, 2]  (* two arguments give Binomial[a + 2, 2], expanded *)
```

```mathematica
In[1]:= Multinomial[2, 3, 4, a]  (* one symbolic argument: a product with one Binomial left *)
```

```mathematica
In[1]:= Multinomial[2, a, b]  (* two symbolic arguments among three or more: unevaluated *)
```

```mathematica
In[1]:= Multinomial[1/2, -1/2]  (* non-integer arguments through Binomial *)
```

```mathematica
In[1]:= Multinomial[2.5, 1.5]  (* machine arguments *)
```

```mathematica
In[1]:= Multinomial[{1, 2, 3}, 2]  (* threads over a list argument *)
```

### Notes

- `Multinomial[n1, n2, ...]` is `(n1 + n2 + ...)!/(n1! n2! ...)`, evaluated as a product of binomials over the partial sums of the sorted arguments. It therefore inherits `Binomial`'s closed forms and pole conventions.
- Exact zeros drop out, and `Multinomial[]` and a single argument give `1`. Two arguments always give `Binomial[n1 + n2, n2]`. Three or more give a product only when at most one argument is symbolic and at most one binomial stays unevaluated. Otherwise the call stays.
- `Compile[]` lowers it at scalar and array shapes. A compiled sum runs in the written order and the interpreter's in sorted order, so a machine answer can differ in the last bit.
- Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.
