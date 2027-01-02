### Worked examples

```mathematica
In[1]:= {a =!= b, a =!= a}
In[2]:= {x =!= y, x != y}  (* It always decides, where Unequal waits for values *)
In[3]:= {1/2 =!= 0.5, 1/2 != 0.5}  (* The same value but not the same expression *)
In[4]:= "a" =!= a  (* A string is not a symbol *)
In[5]:= {UnsameQ[a, b, c], UnsameQ[a, b, a]}  (* With several arguments all of them must differ from each other *)
In[6]:= DeleteCases[{1, 1., "1"}, e_ /; e =!= 1]  (* Only the exact integer 1 is kept *)
In[7]:= Sin[1]^2 + Cos[1]^2 =!= 1  (* Equal in value, but the sum does not evaluate to 1 *)
In[8]:= {0.3 =!= 0.1 + 0.2, 0.3 =!= 0.3001}  (* Reals that differ in the last bit only are the same *)
In[9]:= toList[e_] := If[Head[e] =!= List, {e}, e]; {toList[5], toList[{5}]}  (* A typical test on the structure *)
In[10]:= UnsameQ[]
In[11]:= Attributes[UnsameQ]
```

### Notes

- `a =!= b` is `UnsameQ[a, b]`, the opposite of `a === b`. It compares the expressions after evaluation and always gives `True` or `False`.
- Use `!=` to ask whether two values differ mathematically, and `=!=` to ask whether two expressions differ in form.
- With fewer than two arguments the result is `True`.
- Attributes: `Protected`.
