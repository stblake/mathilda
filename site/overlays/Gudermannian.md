### Worked examples

```mathematica
In[1]:= Gudermannian[1.]
In[2]:= ArcTan[Sinh[1.]]  (* The same value, for a real argument *)
In[3]:= NIntegrate[Sech[t], {t, 0, 1}]  (* The defining integral *)
In[4]:= Gudermannian[0]
In[5]:= Gudermannian[Infinity]  (* The limit at infinity *)
In[6]:= Gudermannian[{-1., 0., 1.}]  (* An odd function *)
In[7]:= N[Gudermannian[1], 30]
In[8]:= Gudermannian[1. + I]
In[9]:= D[Gudermannian[x], x]
In[10]:= N[Gudermannian[ArcSinh[Tan[40 Degree]]]/Degree]  (* Mercator map: the ordinate ArcSinh[Tan[lat]] back to the latitude *)
In[11]:= InverseGudermannian[Gudermannian[0.7]]
```

### Notes

`Gudermannian[z]` is `2 ArcTan[Tanh[z/2]]`. For real `z` it equals `ArcTan[Sinh[z]]` and the integral of `Sech` from 0 to `z`. It relates circular and hyperbolic functions without complex numbers: `Sin[Gudermannian[x]] = Tanh[x]` and `Cos[Gudermannian[x]] = Sech[x]`.

- Real values lie strictly between `-Pi/2` and `Pi/2`.
- An exact nonzero argument such as `Gudermannian[1]` stays symbolic. Use `N` for the value.
- At `Infinity` and `-Infinity` the values are `Pi/2` and `-Pi/2`.
- See also: `InverseGudermannian`, `Sech`.
