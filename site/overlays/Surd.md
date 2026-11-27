### Worked examples

```mathematica
In[1]:= Surd[-32, 5]  (* the real fifth root of a negative number *)
```

```mathematica
In[1]:= Surd[-2, 3]  (* a negative non-perfect power *)
```

```mathematica
In[1]:= Surd[16, 4]  (* an even root of a non-negative number *)
```

```mathematica
In[1]:= Surd[-16, 4]  (* an even root of a negative number is Indeterminate *)
```

```mathematica
In[1]:= Surd[{-32., 243., 1024.}, 5]  (* a machine-real list through the shared kernel *)
```

```mathematica
In[1]:= N[Surd[-3, 7], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= Surd[8, -3]  (* a negative index gives the reciprocal root *)
```

```mathematica
In[1]:= D[Surd[x, 5], x]  (* the derivative *)
```

### Notes

- `Surd[x, n]` is the real n-th root: Sign[x] Abs[x]^(1/n) for odd n, and x^(1/n) for even n with x ≥ 0.
- Messages: `Surd::noneg` for an even root of a negative number (the result is `Indeterminate`), `Surd::indet` for n = 0, `Surd::int` for a non-integer index (the call stays unevaluated), and `Surd::preal` for a non-real x.
- A machine real index with an integer value (`Surd[-8., 3.]`) is accepted, so the scalar result matches the packed and `NDArray` kernels, which see every operand as a double.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `CubeRoot`, `Power`.
