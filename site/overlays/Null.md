### Worked examples

```mathematica
In[1]:= {x = 3;, Do[x++, {2}], x}  (* A trailing semicolon and a loop both give Null *)
In[2]:= {If[1 > 2, "yes"], Print["side effect"]}  (* So do an If without a matching branch, and Print *)
In[3]:= FullForm[Hold[a;]]  (* The semicolon adds it *)
In[4]:= {1, , 2}  (* An empty place in a list is read as Null *)
In[5]:= Head[Null]  (* It is an ordinary symbol *)
In[6]:= DeleteCases[{1, Null, 2, Null}, Null]
In[7]:= f[n_] := If[n > 0, n]; Map[f, {3, -1, 4}]  (* A forgotten last branch shows up in the result *)
In[8]:= f[-1] === Null  (* Testing for it *)
In[9]:= Attributes[Null]
```

### Notes

- `Null` is the value of an expression that is evaluated for its effect. An interactive session does not display a result that is `Null`, but `Out[n]` still holds it.
- Inside another expression it is shown like any symbol.
- It is not an empty list and not zero: `Length[{Null}]` is 1 and `Null + 1` stays as it is.
- Attributes: `Protected`.
