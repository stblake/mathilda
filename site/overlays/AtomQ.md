### Worked examples

```mathematica
In[1]:= AtomQ /@ {5, 2.5, x, "text"}  (* Numbers, symbols and strings are atoms *)
In[2]:= AtomQ[1/2]  (* A rational number is an atom although its full form is Rational[1, 2] *)
In[3]:= AtomQ[3 + 4 I]  (* So is a complex number *)
In[4]:= AtomQ[1 + x]  (* A sum has parts *)
In[5]:= AtomQ[{}]  (* An empty list is an expression with head List *)
In[6]:= AtomQ[<|a -> 1|>]  (* An association is an atom *)
In[7]:= leaves[e_] := If[AtomQ[e], {e}, Join @@ (leaves /@ List @@ e)]; leaves[a + b^2 Sin[c]]  (* The stopping test of a recursive walk *)
In[8]:= Cases[{1, x, f[x], "s", x + y}, _?AtomQ]  (* As a pattern test *)
```

### Notes

`AtomQ[expr]` gives `True` if `expr` cannot be divided into subexpressions: a number of any
kind, a symbol, a string or an association. Everything else of the form `f[...]`, lists
included, gives `False`. The argument is evaluated first, so the answer is about its value.
`AtomQ` always gives `True` or `False` for one argument.
