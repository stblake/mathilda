### Worked examples

```mathematica
In[1]:= TextString[1/2]  (* a number as text *)
In[2]:= TextString["already text"]  (* a string is returned unchanged *)
In[3]:= TextString[x^2 + 3 x]  (* any expression *)
In[4]:= TextString[{1, 2, 3}]
In[5]:= TextString[{"a", "b"}]  (* strings inside an expression keep their quotes *)
In[6]:= ToString[{"a", "b"}]  (* ToString leaves them out *)
In[7]:= StringLength[TextString[2^64]]  (* count digits *)
In[8]:= StringJoin[Riffle[TextString /@ {1, 2.5, a}, "; "]]  (* join values of different kinds *)
In[9]:= StringTemplate["Result: `1`"][Sqrt[2]]  (* templates use it for the values they insert *)
```

### Notes

`TextString[expr]` gives `expr` as a string, in the one-line form in which it is printed. It takes
exactly one argument and has no options. For control over the form use `ToString`, for example
`ToString[expr, InputForm]` or `ToString[expr, TeXForm]`; for dates use `DateString`.
