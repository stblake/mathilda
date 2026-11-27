### Worked examples

```mathematica
In[1]:= FortranForm[x^2 + Sin[y]/3]  (* Fortran ** for powers; a rational coefficient keeps a real denominator *)
```

```mathematica
In[1]:= FortranForm[x == y && z < 2]  (* dotted relational and logical operators *)
```

```mathematica
In[1]:= FortranForm[1 + 2 I]  (* complex constants as (re,im) *)
```

```mathematica
In[1]:= FortranForm[10.^6 x]  (* scientific notation from 10^6 up *)
```

```mathematica
In[1]:= FortranForm[x^(1/2) + x^(-1/2)]  (* square roots and their reciprocals use Sqrt *)
```

```mathematica
In[1]:= FortranForm[a/100 + 5 x + Sqrt[y]/z^2]  (* a typical mixed expression *)
```

```mathematica
In[1]:= ToString[Sum[v[k], {k, 7}], FormatType -> FortranForm, PageWidth -> 40]  (* with a page width, long output becomes fixed-form continuation lines *)
```

### Notes

- `FortranForm` is an inert display wrapper rendered by `fortran_form_string` (`src/print_fortran.c`) in Fortran mode. `ToString[FortranForm[e]]` gives the text.
- Fortran conventions: `x**2`, `(re,im)` for complex numbers, `.eq.` `.ne.` `.lt.` `.le.` `.gt.` `.ge.` `.and.` `.or.` `.not.`. Other heads print as `head(arg,...)`, including `List(1,2)`.
- With `PageWidth` set (through `ToString`, or a stream opened with `FormatType -> FortranForm`), the first line starts in column 9 and continuation lines start with `     -`. Sums break after `+` or `-` and argument lists after `,`.
- Attributes: `Protected`.
