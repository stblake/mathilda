### Worked examples

```mathematica
In[1]:= ToBoxes[x^2]  (* A superscript *)
In[2]:= ToBoxes[1/(x + 1)]  (* A fraction with a row of tokens below *)
In[3]:= ToBoxes[1 + 1]  (* The argument is evaluated; MakeBoxes does not evaluate *)
In[4]:= ToBoxes[{Sqrt[y], f[z]}]  (* Rows, roots and function calls *)
In[5]:= ToBoxes[Sin[x]^2]  (* In StandardForm, the default *)
In[6]:= ToBoxes[Sin[x]^2, TraditionalForm]  (* In traditional notation, inside a FormBox *)
In[7]:= ToBoxes["text"]  (* A string keeps its quotes *)
In[8]:= ToExpression[ToBoxes[(x + 1)/(y - 2)]]  (* Boxes can be read back *)
In[9]:= Cases[ToBoxes[a/b + c/d], _FractionBox, Infinity]  (* Boxes are ordinary expressions *)
In[10]:= Format[vector[x_]] := OverVector[x]; ToBoxes[vector[p]]  (* Format definitions are used *)
In[11]:= MakeExpression[ToBoxes[1. x, KeepExpression -> True]]  (* Store the value with the boxes, so that nothing is lost in reading *)
```

### Options

| option | default | meaning |
|---|---|---|
| `KeepExpression` | `False` | `True`: the boxes also carry the evaluated expression, and reading them gives exactly that expression as long as the boxes have not been edited; `False`: boxes only |

### Notes

`ToBoxes[expr]` gives the two-dimensional layout of the value of `expr` as an expression made of `RowBox`, `SuperscriptBox`, `FractionBox`, `GridBox` and
similar heads. A notebook uses boxes to display formulas. The second argument is `StandardForm` or `TraditionalForm`; another form gives the message
`ToBoxes::boxfmt`.

Use `MakeBoxes` for boxes of an unevaluated expression and for defining the layout of your own functions, and `MakeExpression` or `ToExpression`
to go from boxes to expressions.
