### Worked examples

```mathematica
In[1]:= Decompose[x^4 + 6 x^2 + 10, x]
Out[1]= {10 + 6 x + x^2, x^2}
```

```mathematica
In[1]:= Decompose[x^6 + 6 x^4 + 12 x^2 + 8, x]
Out[1]= {8 + 12 x + 6 x^2 + x^3, x^2}
```

```mathematica
In[1]:= Decompose[x^4 + 2 x^3 + 3 x^2 + 2 x + 5, x]
Out[1]= {5 + 2 x + x^2, x + x^2}
```

```mathematica
In[1]:= Decompose[x^6, x]
Out[1]= {x^6}
```

```mathematica
In[5]:= Decompose[(x^2 + x)^4 + 3 (x^2 + x)^2 + 1, x]  (* three layers: the list reads from the outermost polynomial to the innermost *)
In[6]:= Fold[#2 /. x -> #1 &, x, Reverse[{1 + 3 x + x^2, x^2, x + x^2}]] // Expand  (* composing the layers again gives back the expanded polynomial *)
In[7]:= Decompose[x^8 - 1, x]  (* a polynomial in x^8 splits all the way down *)
In[8]:= Decompose[x^4 + x + 1, x]  (* no nontrivial decomposition: the polynomial itself, in a list *)
In[9]:= Decompose[x^4 - 2 x^2 + a, x]  (* symbolic coefficients are allowed *)
In[10]:= Decompose[ChebyshevT[6, x], x]  (* T6 is a cubic in x^2, because T6 is T3 composed with T2 *)
```

### Notes

`Decompose[poly, x]` returns `{p1, p2, ..., pk}` with `poly == p1[p2[...[pk[x]]...]]` and each `pi` of degree at least 2. In `Decompose[x^4 + 6 x^2 + 10, x]` the outer layer is `10 + 6 x + x^2` and the inner layer is `x^2`. The inner layer need not be a power: `x^4 + 2 x^3 + 3 x^2 + 2 x + 5` is a quadratic in `x + x^2`. When the exponents of `x` have a common divisor `d`, the inner layer is taken as `x^d` first, so `x^6` gives `{x^2, x^3}`.

- A polynomial with no nontrivial decomposition, or of degree below 2, is returned as `{poly}`. Every polynomial of prime degree is of this kind.
- The layers are not unique: linear changes of variable can be moved between neighbouring layers.
- A decomposition reduces solving `poly == 0` to solving a chain of lower degree equations.
