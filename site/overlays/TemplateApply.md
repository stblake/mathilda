### Worked examples

```mathematica
In[1]:= TemplateApply["Hello, `1`!", {"Ann"}]  (* a template string and a list of arguments *)
In[2]:= TemplateApply["`a` and `b`", <|"a" -> 1, "b" -> 2|>]  (* an association fills the named slots *)
In[3]:= t = StringTemplate["`1` squared is <* #1^2 *>"]; TemplateApply[t, {12}]  (* a ready-made template *)
In[4]:= TemplateApply[t, 12]  (* a single value need not be in a list *)
In[5]:= TemplateApply[t, {12}] === t[12]  (* the same as applying the template itself *)
In[6]:= TemplateApply["`1`, `2`, `3`", {x, y}]  (* slots without a value are left empty *)
In[7]:= TemplateApply["2 + 2 = <* 2 + 2 *>"]  (* no arguments are needed when there are no slots *)
In[8]:= StringRiffle[TemplateApply["`1`: `2`", #] & /@ {{"a", 1}, {"b", 2}}, "\n"]  (* lines made from rows of data *)
In[9]:= TemplateApply["Sum of `1` is <* Total[#1] *>", {{1, 2, 3}}]  (* wrap a list once more to pass it as one argument *)
```

### Notes

`TemplateApply[template, args]` fills the slots of a template and returns the result, normally a
string. The template is a `TemplateObject`, as made by `StringTemplate`, or a string, which is turned
into one with the default options.

A list as the second argument is spread over the slots `1`, `2`, and so on. Anything else, an
association included, is the single first argument. Named slots read the association; when the
association comes in a list, it must be the first element.

Any other first argument leaves the call unevaluated.
