### Worked examples

```mathematica
In[1]:= RootSum[#^3 + # + 1 &, #^2 &]  (* the sum of the squares of the roots, found without the roots *)
In[2]:= RootSum[#^3 - # - 1 &, 1/(z - #) &]  (* any rational function of the root gives an exact result *)
In[3]:= RootSum[#^3 + # + 1 &, Exp[#] &]  (* other functions are kept as a sum over the roots *)
In[4]:= N[RootSum[#^3 + # + 1 &, Exp[#] &]]  (* and can be evaluated numerically *)
In[5]:= int = Integrate[1/(x^3 - x + 1), x]  (* integrals of rational functions are written with RootSum when the roots have no simple form *)
In[6]:= Together[D[int, x]]  (* differentiating gives the integrand back *)
In[7]:= D[RootSum[Function[t, t^3 + t + 1], Function[t, Log[x - t]/t]], x]  (* differentiation acts on the function inside *)
```

### Notes

`RootSum[f, form]` is the sum of `form[r]` over all roots `r` of the polynomial equation
`f[r] == 0`, real and complex. Both arguments are pure functions, or symbols with such
values.

- A rational `form` is summed exactly, for a squarefree polynomial of degree up to 12.
- Otherwise the sum stays symbolic. `N`, or any machine number in `f` or `form`, evaluates it numerically.
- `D` differentiates the function inside.
- For a polynomial of low degree the roots can be written out instead: `Total[form /@ (x /. Solve[f[x] == 0, x])]`.
