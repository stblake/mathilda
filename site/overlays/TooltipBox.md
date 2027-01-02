### Worked examples

```mathematica
In[1]:= ToBoxes[Tooltip[x, y]]  (* The box that Tooltip produces, with a tag *)
In[2]:= MakeExpression[TooltipBox["x", "\"length in metres\""]]  (* Reading the box gives Tooltip again *)
In[3]:= MakeExpression[TooltipBox["x", "x"]]  (* A label equal to the content is left out *)
In[4]:= MakeExpression[TooltipBox[SuperscriptBox["x", "2"], "\"square\""]]  (* The content can be any boxes *)
In[5]:= TooltipBox["x", "\"label\""][[2]]  (* The label is the second part *)
In[6]:= Cases[ToBoxes[{Tooltip[a, 1], Tooltip[b, 2]}], TooltipBox[c_, l_, ___] :> (c -> l), Infinity]  (* Collect the labels in a layout *)
In[7]:= MakeBoxes[q[v_], StandardForm] := TooltipBox[MakeBoxes[v], "\"a quantity\""]; ToBoxes[q[x^2]]  (* In a layout of your own *)
```

### Notes

`TooltipBox[boxes, label]` is displayed as `boxes`; an interface that supports it shows `label` while the pointer is over them. It is the box form of
`Tooltip[expr, label]`. Both parts are boxes, so a label that is a text has quotes inside the string. Option rules such as
`TooltipStyle -> "TextStyling"` may follow; `ToBoxes` adds this one for text labels.
