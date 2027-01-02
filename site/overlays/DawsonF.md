### Worked examples

```mathematica
In[1]:= DawsonF[1.]
In[2]:= Exp[-1.] NIntegrate[Exp[t^2], {t, 0, 1}]  (* The definition *)
In[3]:= N[DawsonF[1], 30]
In[4]:= {DawsonF[0], DawsonF[Infinity]}
In[5]:= DawsonF[{0.5, 1., 2.}]
In[6]:= DawsonF[100.]  (* About 1/(2 x) for large x, where Erfi alone overflows *)
In[7]:= DawsonF[1. + I]
In[8]:= DawsonF[I]  (* On the imaginary axis it becomes an error function *)
In[9]:= D[DawsonF[x], x]
In[10]:= Series[DawsonF[x], {x, 0, 7}]
In[11]:= FindMaximum[DawsonF[x], {x, 1}]  (* The only maximum for positive x *)
In[12]:= NDSolveValue[{y'[x] == 1 - 2 x y[x], y[0] == 0}, y[2], {x, 0, 2}] - DawsonF[2.] // Chop[#, 10^-5] &  (* It solves this equation *)
```

### Notes

`DawsonF[z]` is Dawson's integral `F(z) = Exp[-z^2] Integrate[Exp[t^2], {t, 0, z}]`, equal to `Sqrt[Pi]/2 Exp[-z^2] Erfi[z]`. It is the function often written `D+(z)`. It is odd and entire.

- The product `Exp[-z^2] Erfi[z]` overflows for large real `z`; `DawsonF` does not.
- It gives the dispersion part of a Gaussian line shape (the imaginary part of the Faddeeva function on the real line is `2/Sqrt[Pi] DawsonF[x]`).
- Exact real arguments other than 0 stay symbolic. At `Infinity` and `-Infinity` the value is 0.
- See also: `Erfi`, `Erf`.
