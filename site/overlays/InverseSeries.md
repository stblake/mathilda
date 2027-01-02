### Worked examples

```mathematica
In[1]:= InverseSeries[Series[Sin[x], {x, 0, 7}], y]
In[2]:= Series[ArcSin[y], {y, 0, 7}]  (* The same expansion, made directly *)
In[3]:= InverseSeries[Series[Sin[x], {x, 0, 5}]]  (* Without a second argument the variable is kept *)
In[4]:= InverseSeries[x + a x^2 + b x^3 + O[x]^4, y]  (* The general formula *)
In[5]:= InverseSeries[Series[x Exp[x], {x, 0, 5}], y]  (* The series of ProductLog *)
In[6]:= InverseSeries[Series[Exp[x], {x, 0, 4}], y]  (* About 1, the value at the expansion point *)
In[7]:= InverseSeries[Series[x^2 + x^3, {x, 0, 5}], y]  (* A double zero gives fractional powers *)
In[8]:= ComposeSeries[Series[Tan[x], {x, 0, 5}], InverseSeries[Series[Tan[x], {x, 0, 5}]]]  (* Composition gives the identity *)
In[9]:= InverseSeries[Series[x - e Sin[x], {x, 0, 3}], m]  (* Kepler's equation m = x - e Sin[x] for small m *)
In[10]:= Normal[InverseSeries[Series[x + x^2, {x, 0, 4}], y]] /. y -> 0.1  (* An approximate root of x + x^2 == 0.1 *)
In[11]:= (-1 + Sqrt[1.4])/2
```

### Notes

`InverseSeries[s, y]` gives the series of the inverse function: if `s` is the series of `y = f(x)`, the result is the series of `x` in powers of `y - f(x0)`. `InverseSeries[s]` uses the variable of `s` for the result.

- If the series starts with the linear term, the inverse is an ordinary power series. If it starts with a power `p`, the inverse is a series in the `p`-th root, on the principal branch.
- A series with a pole, such as that of `1/x`, is not inverted and the call stays unevaluated.
- Apply `Normal` before you substitute a number for the variable.
- See also: `ComposeSeries`, `Series`, `InverseFunction`, `O`.
