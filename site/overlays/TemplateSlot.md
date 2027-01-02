### Worked examples

```mathematica
In[1]:= First[StringTemplate["`1` and `name`"]]  (* what the slots of a template string become *)
In[2]:= First[StringTemplate["`` then ``"]]  (* empty slots are numbered in order *)
In[3]:= TemplateObject[{TemplateSlot[2], TemplateSlot[1]}][a, b]  (* a number picks an argument *)
In[4]:= TemplateObject[{TemplateSlot["x"]}][<|"x" -> 10|>]  (* a string picks a value from an association *)
In[5]:= TemplateObject[{TemplateSlot[1], TemplateSlot[3]}][a]  (* a slot with no value gives an empty string *)
In[6]:= TemplateApply[TemplateObject[{TemplateExpression[TemplateSlot[1] + TemplateSlot[2]]}], {3, 4}]  (* inside a computed part *)
```

### Notes

`TemplateSlot` marks a place in a template that is filled when the template is applied.
`TemplateSlot[n]` is the n-th argument, `TemplateSlot["name"]` the value at the key `"name"` of the
first argument, which must be an association. In a template string the same slots are written
between backquotes, and inside `<* ... *>` as `#n` and `#name`.

Outside a template the expression stays as it is.
