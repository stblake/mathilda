### Worked examples

```mathematica
In[1]:= MemberQ[Attributes[Sin], NumericFunction]  (* Elementary functions have the attribute *)
In[2]:= NumericQ[Sin[1]]  (* Numeric arguments make a numeric value *)
In[3]:= NumericQ[f[1]]  (* Nothing is known about a new symbol *)
In[4]:= SetAttributes[f, NumericFunction]; {NumericQ[f[1]], NumericQ[f[x]]}  (* Declare it; the argument must still be numeric *)
In[5]:= Select[Names["Bessel*"], MemberQ[Attributes[#], NumericFunction] &]  (* Which functions of a family have it? *)
```

### Notes

`NumericFunction` is an attribute. It states that `f[x1, x2, ...]` is a number whenever every `xi`
is a numeric quantity. `NumericQ` relies on it, without computing the value. Give it
to your own function if `N[f[...]]` gives a number for numeric arguments and the function should
be accepted where numeric quantities are required.

It does not make a function evaluate numerically; that needs a definition.
