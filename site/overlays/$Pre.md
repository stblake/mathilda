### Worked examples

```mathematica
In[1]:= $Pre = Function[e, {HoldForm[e], e}, HoldAll]; $Pre[2 + 3]  (* For the input 2 + 3 the session evaluates this; HoldAll lets the function see the input *)
In[2]:= $Pre = f; $Pre[2 + 3]  (* Without a Hold attribute the input is evaluated first *)
In[3]:= $Pre = Function[e, If[FreeQ[Unevaluated[e], Integrate], e, "no integrals today"], HoldAll]; {$Pre[D[x^2, x]], $Pre[Integrate[x, x]]}  (* A filter that refuses some inputs *)
In[4]:= $Pre =.; $Pre[2 + 3]  (* Without a value it is an inert symbol, and the session skips the step *)
```

### Notes

- If `$Pre` has a value, an interactive session evaluates `$Pre[input]` in place of each parsed input.
- Use a function with the attribute `HoldAll` to work with the input itself. With any other function the input is evaluated before the function sees it, and the effect is that of `$Post`.
- The hook acts only in an interactive session. The examples above therefore write out the call that the session makes. A session that logs its inputs:

```text
In[1]:= $Pre = Function[e, Print["input: ", HoldForm[e]]; e, HoldAll]
Out[1]= Function[e, Print["input: ", e]; e, HoldAll]

In[2]:= 2 + 3
input: 2 + 3
Out[2]= 5

In[3]:= $Pre =.
input: Unset[$Pre]

In[4]:= 2 + 3
Out[4]= 5
```

- The function must evaluate its argument in the end. After `$Pre = Hold` every input comes back held, including `$Pre =.`, and only a new session helps.
