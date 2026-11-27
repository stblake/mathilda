### Worked examples

```mathematica
In[1]:= CForm[x^2 + Sin[y]/3]  (* powers become Power(b,e); a rational coefficient keeps a real denominator *)
```

```mathematica
In[1]:= CForm[a/b + Sqrt[c]]  (* division and Sqrt *)
```

```mathematica
In[1]:= CForm[x == y && z != 2]  (* C relational and logical operators *)
```

```mathematica
In[1]:= CForm[1 + 2 I]  (* complex numbers as Complex(re,im) *)
```

```mathematica
In[1]:= CForm[Exp[-x^2] Cos[2 Pi t]]  (* a negative exponent moves to the denominator *)
```

```mathematica
In[1]:= CForm[{1, 2.5, 3/4}]  (* a lone rational is its machine value; other heads print as calls *)
```

```mathematica
In[1]:= ToString[CForm[x^3]]  (* converting with ToString gives the C text as a string *)
```

```mathematica
In[1]:= Head[CForm[x]]  (* an inert wrapper: the head stays *)
```

### Notes

- `CForm` is an inert display wrapper. The expression is kept and the printer renders it through `fortran_form_string` (`src/print_fortran.c`) in C mode.
- C conventions: `Power(x,2)`, `Complex(re,im)`, `==` `!=` `<` `<=` `>` `>=` `&&` `||` `!`, `a % b` for `Mod` and `a[i]` for `Part`. Every other head prints as `head(arg,...)`.
- Numbers: a lone rational is the nearest double, and a rational coefficient keeps its numerator over a real denominator (`Sin(y)/3.`). Reals use the shortest round-trip digits, with scientific notation from `10^6` up and below `10^-5`.
- `Format[f[...], CForm] := rhs` display rules are honoured. `ToString[e, FormatType -> CForm, PageWidth -> n]` breaks long output into lines.
- Attributes: `Protected`.
