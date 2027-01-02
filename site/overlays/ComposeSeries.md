### Worked examples

```mathematica
In[1]:= ComposeSeries[Series[Exp[x], {x, 0, 4}], Series[Sin[x], {x, 0, 4}]]
In[2]:= Series[Exp[Sin[x]], {x, 0, 4}]  (* The same expansion, made directly *)
In[3]:= ComposeSeries[Series[Log[x], {x, 1, 3}], Series[Cos[t], {t, 0, 4}]]  (* The inner series starts at the point of the outer one *)
In[4]:= ComposeSeries[Series[Exp[x], {x, 0, 3}], Series[x^2, {x, 0, 5}], Series[Sin[x], {x, 0, 4}]]  (* Three series, the last one innermost *)
In[5]:= ComposeSeries[Series[Sin[x], {x, 0, 5}], Series[ArcSin[x], {x, 0, 5}]]  (* A function and its inverse *)
In[6]:= ComposeSeries[Series[1/(1 - x), {x, 0, 3}], y + y^2 + O[y]^4]  (* Into another variable *)
In[7]:= ComposeSeries[Series[f[x], {x, 0, 2}], Series[x + a x^2, {x, 0, 3}]]  (* Symbolic coefficients *)
In[8]:= ComposeSeries[Series[Sqrt[x], {x, 0, 2}], Series[Sin[x], {x, 0, 5}]]  (* Fractional powers *)
In[9]:= ComposeSeries[Series[1/x, {x, 0, 3}], Series[Sin[x], {x, 0, 5}]]  (* Negative powers *)
In[10]:= Normal[ComposeSeries[Series[Exp[x], {x, 0, 4}], Series[Sin[x], {x, 0, 4}]]]  (* As a polynomial *)
```

### Notes

`ComposeSeries[s1, s2, ...]` substitutes the series `s2` for the variable of `s1`, then `s3` for the variable of the result, and so on. The arguments are series objects, as made by `Series` or with `O`.

- The constant term of the inner series must equal the expansion point of the outer one. Otherwise the composition is not defined as a power series; the call gives a message and stays unevaluated.
- The result is in the variable of the last series. Its order is the highest that both inputs support.
- See also: `InverseSeries`, `Series`, `Normal`, `O`.
