### Worked examples

```mathematica
In[1]:= NumberQ /@ {3, 2/3, 2.5, 1 + 2 I}  (* Integers, rationals, reals and complex numbers *)
In[2]:= NumberQ[N[Pi, 30]]  (* An arbitrary-precision number *)
In[3]:= NumberQ[Pi]  (* A symbol that stands for a number is not an explicit number *)
In[4]:= NumericQ[Pi]  (* The test for having a numerical value *)
In[5]:= {NumberQ[Sqrt[2]], NumberQ[N[Sqrt[2]]]}  (* The root is symbolic until it is made approximate *)
In[6]:= NumberQ[x]  (* A symbol without a value *)
In[7]:= NumberQ[Infinity]  (* Not a number *)
In[8]:= DeleteCases[{1, a, 2.5, "3", 7/2}, _?NumberQ]  (* Remove the explicit numbers *)
In[9]:= coef[c_?NumberQ x] := c; coef[5 x]  (* Accept only a numerical factor *)
```

### Notes

`NumberQ[expr]` gives `True` if `expr` is an explicit number: an integer, a rational, a
machine or arbitrary-precision real, or a complex number made of these. Constants such as
`Pi` and expressions such as `Sqrt[2]` or `Sin[1]` give `False`. Use `NumericQ` to ask whether
an expression stands for a number.
