### Worked examples

```mathematica
In[1]:= First[StringTemplate["<* #1 + 1 *>"]]  (* the text between <* and *> becomes a TemplateExpression *)
In[2]:= StringTemplate["`1` has <* StringLength[#1] *> letters"]["seven"]  (* evaluated when the template is applied *)
In[3]:= TemplateObject[{TemplateExpression[2 + 3]}]  (* until then it is held *)
In[4]:= TemplateObject[{TemplateExpression[2 + 3]}][]
In[5]:= StringTemplate["<* If[#n == 1, \"1 file\", ToString[#n] <> \" files\"] *>"] /@ {<|"n" -> 1|>, <|"n" -> 4|>}  (* choose the wording *)
In[6]:= StringTemplate["<* StringRiffle[Map[#^2 &, {1, 2, 3}], \", \"] *>"][]  (* the # of an inner pure function is its own *)
In[7]:= Attributes[TemplateExpression]
```

### Notes

`TemplateExpression[expr]` is the part of a template that computes something. When the template is
applied, each `TemplateSlot` in `expr` is replaced by its argument, the result is evaluated, and the
value is inserted. In a template string it is written `<* expr *>`, with `#`, `#n` and `#name` for
the arguments.

The values are put in before the evaluation, so a list argument can be used as it is, for example in
`Total[#1]`. Code in a template is run, so do not take templates from a source you do not trust.
