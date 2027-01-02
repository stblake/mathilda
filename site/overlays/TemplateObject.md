### Worked examples

```mathematica
In[1]:= t = StringTemplate["Hi `1`!"]  (* StringTemplate makes one *)
In[2]:= t["Ann"]  (* applied to arguments it gives the filled text *)
In[3]:= First[t]  (* the parts: strings and slots *)
In[4]:= Cases[StringTemplate["`a` and `b` <* #c *>"], TemplateSlot[s_] :> s, Infinity]  (* find the slots a template needs *)
In[5]:= TemplateObject[{"n = ", TemplateSlot[1]}, InsertionFunction -> TextString, CombinerFunction -> StringJoin][42]  (* build one from parts *)
In[6]:= TemplateObject[{f, TemplateSlot[1], TemplateSlot[1]^2}][5]  (* without options the list of filled parts is returned *)
In[7]:= TemplateObject[{TemplateSlot["x"], TemplateExpression[TemplateSlot["x"]^2]}][<|"x" -> 4|>]  (* a computed part *)
In[8]:= TemplateObject[{TemplateSlot[1], TemplateSlot[2]}, CombinerFunction -> Apply[Plus]][3, 4]  (* the pieces need not be text *)
```

### Notes

`TemplateObject[{part, ...}, options]` is a template in its parsed form. The parts are

- `TemplateSlot[n]` or `TemplateSlot["name"]`, replaced by an argument;
- `TemplateExpression[expr]`, evaluated with the arguments put in;
- anything else, which is copied as it is. A slot deeper inside such a part is not filled; use
  `TemplateExpression` for that.

The options are `InsertionFunction` and `CombinerFunction`; a template from `StringTemplate` always
has both. In one you build yourself they have no defaults: without them the values are inserted
unchanged and the list of parts is the result.
