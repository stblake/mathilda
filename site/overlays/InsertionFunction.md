### Worked examples

```mathematica
In[1]:= StringTemplate["x = `1`"][1/3]  (* the default, TextString, writes the value as text *)
In[2]:= StringTemplate["x = `1`", InsertionFunction -> (ToString[N[#]] &)][1/4]  (* convert to a decimal number first *)
In[3]:= StringTemplate["say `1`", InsertionFunction -> (ToString[#, InputForm] &)]["hi"]  (* keep the quotes of a string *)
In[4]:= StringTemplate["<b>`1`</b>", InsertionFunction -> (StringReplace[#, {"&" -> "&amp;", "<" -> "&lt;"}] &)]["a < b & c"]  (* protect special characters; the literal text is not touched *)
In[5]:= StringTemplate["`1` and <* #1^2 *>", InsertionFunction -> (ToString[#, InputForm] <> "." &)][7]  (* computed values go through it as well *)
```

### Notes

`InsertionFunction` is an option of `StringTemplate` and `TemplateObject`. Its value is a function of
one argument. It is applied to each value that fills a slot and to the value of each `<* ... *>`
part, but not to the literal text of the template.

`StringTemplate` uses `TextString` unless told otherwise: a string goes in unchanged, anything else
as it is printed. The function should return a string. If it does not, `StringJoin` cannot join
the pieces and the result stays a `StringJoin` expression. In a `TemplateObject` written without the
option the values are inserted unchanged.
