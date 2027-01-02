### Worked examples

```mathematica
In[1]:= ToBoxes[Row[{a, b}]]  (* Some layouts are described by a name and a list of boxes *)
In[2]:= MakeExpression[TemplateBox[{"n", "k"}, "Binomial"]]  (* A builtin template is read as its function *)
In[3]:= ToBoxes[Binomial[n, k], TraditionalForm]  (* The same template as output *)
In[4]:= ToBoxes[Element[x, Reals]]  (* The name of a domain is a template without arguments *)
In[5]:= MakeExpression[TemplateBox[{"x", "y"}, "pair"]]  (* An unknown name is read as a function *)
In[6]:= MakeExpression[TemplateBox[{"x", "y"}, "pair", InterpretationFunction -> (RowBox[{#1, "+", #2}] &)]]  (* Unless the meaning is given *)
In[7]:= t = TemplateBox[{"a", "b"}, "pair", DisplayFunction -> (RowBox[{#1, "|", #2}] &)]; t[[2]]  (* The name is the second part *)
In[8]:= MakeBoxes[pair[a_, b_], StandardForm] := TemplateBox[{MakeBoxes[a], MakeBoxes[b]}, "pair"]; ToExpression[ToBoxes[pair[1, 2]]]  (* A layout of your own that can be read back *)
```

### Options

| option | meaning |
|---|---|
| `DisplayFunction` | a pure function that gives the boxes to display; `#1`, `#2`, ... are the boxes in the list |
| `InterpretationFunction` | a pure function that gives the boxes to read when the template is used as input |
| `SyntaxForm` | the operator whose precedence the template has in a row |

### Notes

`TemplateBox[{b1, b2, ...}, "tag"]` describes a layout by name. The boxes `bi` are the changeable parts. Builtin tags include `"RowDefault"`,
`"Superscript"`, `"Binomial"`, `"Abs"`, `"Conjugate"`, `"Limit2Arg"` and the names of the number domains. For other tags give the layout with `DisplayFunction`.

The functions in the options are only filled in with the boxes. They are not evaluated, so displaying or reading a box cannot run a program.
