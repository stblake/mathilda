### Worked examples

```mathematica
In[1]:= Element[2 + 3 I, Complexes]  (* Test membership *)
In[2]:= Element[7, Complexes]  (* Real numbers belong to the domain *)
In[3]:= Solve[x^3 == 1, x, Complexes]  (* All three cube roots of unity; this is also the default domain *)
In[4]:= Reduce[x^2 == -1, x, Complexes]  (* The solutions that are missing over the real numbers *)
In[5]:= {Solve[x^2 == -1, x, Complexes], Solve[x^2 == -1, x, Reals]}  (* The two domains compared *)
```

### Notes

`Complexes` is the domain of complex numbers, the largest of the numerical domains. It is the default for `Solve` and for symbols without
assumptions, so it is rarely written. An inequality in the input of `Solve` or `Reduce` makes the variables in it real.

The head of a complex number is `Complex`.
