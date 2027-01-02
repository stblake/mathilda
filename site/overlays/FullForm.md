### Worked examples

```mathematica
In[1]:= FullForm[a + b]  (* Operators are functions *)
In[2]:= FullForm[x^2 - 1/y]  (* Subtraction and division are stored as Plus, Times and Power *)
In[3]:= FullForm[{1, 1/2, 2 + 3 I}]  (* Lists and numbers *)
In[4]:= FullForm[Hold[x /. a -> b]]  (* A replacement: the rule is its second argument *)
In[5]:= FullForm[Hold[f @@ x; y = 3]]  (* With Hold, see how input is read *)
In[6]:= FullForm[x_Integer /; x > 0]  (* Patterns are ordinary expressions *)
In[7]:= FullForm[#^2 &]  (* A pure function *)
In[8]:= ToString[a - b, FullForm]  (* The full form as a string *)
In[9]:= FullForm["text"]  (* Strings are shown with quotes *)
In[10]:= {FullForm[a + b], a + b}  (* It applies to one part of an expression *)
```

### Notes

`FullForm[expr]` is displayed as the tree of heads and arguments in which Mathilda stores `expr`. It explains
why a pattern does not match: `a/b` is `Times[a, Power[b, -1]]` and not a function of two arguments
named `Divide`. The wrapper affects only the display. Use `Head`, `Part` and `Level` to examine the structure in
a program.

`InputForm` shows an expression as it could be typed, with operators.
