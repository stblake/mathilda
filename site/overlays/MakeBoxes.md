### Worked examples

```mathematica
In[1]:= MakeBoxes[x^2 + 1/y]  (* The layout as nested box expressions; the form is StandardForm *)
In[2]:= MakeBoxes[1 + 1]  (* The argument is not evaluated *)
In[3]:= ToBoxes[1 + 1]  (* ToBoxes evaluates first *)
In[4]:= MakeBoxes[Sin[x], StandardForm]
In[5]:= MakeBoxes[Sin[x], TraditionalForm]  (* The mathematical notation of the same call *)
In[6]:= MakeExpression[MakeBoxes[x^2 + 1/y]]  (* The way back, held *)
In[7]:= MakeExpression[MakeBoxes[MatrixForm[{1, 2}]]]  (* Boxes show a display, so here the MatrixForm wrapper is lost *)
In[8]:= MakeExpression[MakeBoxes[MatrixForm[{1, 2}], KeepExpression -> True]]  (* With this option the input itself is stored and comes back *)
In[9]:= First[MakeBoxes[2 + 3, KeepExpression -> True]]  (* The boxes next to the original expression *)
In[10]:= angle /: MakeBoxes[angle[x_], StandardForm] := RowBox[{"<", MakeBoxes[x, StandardForm], ">"}]; MakeBoxes[angle[a]]  (* A layout of your own for the head angle *)
In[11]:= MakeBoxes[f[angle[b]]]  (* The rule is used wherever angle occurs *)
In[12]:= FormatValues[angle]  (* It is stored with the formatting rules of angle *)
In[13]:= Attributes[MakeBoxes]
```

### Options

| option | default | meaning |
|---|---|---|
| `KeepExpression` | `False` | `True` wraps the boxes in a tagged `InterpretationBox` that also holds the unevaluated input. `MakeExpression` and `ToExpression` then give back exactly that input, as long as the boxes have not been changed. `False` gives the boxes alone. Any other value issues `MakeBoxes::opttf`. |

The option comes last, after the expression or after the form. `SetOptions[MakeBoxes, KeepExpression -> True]` changes the default.

### Notes

- `MakeBoxes[expr]` uses `StandardForm`. `MakeBoxes[expr, form]` takes `StandardForm` or `TraditionalForm`; another form issues `MakeBoxes::boxfmt` and the call stays unevaluated.
- The result is an ordinary expression made of `RowBox`, `SuperscriptBox`, `FractionBox`, `SqrtBox` and similar heads, with strings as leaves.
- `tag /: MakeBoxes[tag[...], form] := boxes` defines the layout of one head. Inside such a rule, call `MakeBoxes` on the parts, as above. The plain text output of a session does not use these rules.
- The stored input is protected by a fingerprint of the boxes. After an edit of the boxes the fingerprint no longer fits, and the boxes are read instead.
- Attributes: `HoldAllComplete`. See also `ToBoxes`, `MakeExpression`, `Format`.
