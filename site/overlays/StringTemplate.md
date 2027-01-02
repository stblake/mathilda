### Worked examples

```mathematica
In[1]:= StringTemplate["Dear `1`, you owe `2`."]["Ann", 25]  (* numbered slots take the arguments in order *)
In[2]:= StringTemplate["`` + `` is ``"][2, 3, 5]  (* empty slots take the next argument each time *)
In[3]:= t = StringTemplate["`name` lives in `city`."]; t[<|"name" -> "Bo", "city" -> "Oslo"|>]  (* named slots are looked up in an association *)
In[4]:= t /@ {<|"name" -> "Cy", "city" -> "Rome"|>, <|"name" -> "Di", "city" -> "Bern"|>}  (* one template, many records *)
In[5]:= StringTemplate["`1`! = <* #1! *>"][10]  (* a piece between <* and *> is evaluated when the template is used *)
In[6]:= StringTemplate["Area: <* Pi #r^2 *>"][<|"r" -> 3|>]  (* in it #name stands for a named argument *)
In[7]:= StringTemplate["[`1`][`2`]"]["a"]  (* a slot with no value is left empty *)
In[8]:= StringTemplate["x = `1`", InsertionFunction -> (ToString[#, InputForm] &)][{"a", 1/2}]  (* choose how values become text *)
In[9]:= StringTemplate["`1``2`", CombinerFunction -> (StringRiffle[#, "-"] &)]["a", "b"]  (* choose how the pieces are put together *)
In[10]:= StringTemplate["a `1` b"]  (* the value is a TemplateObject, which shows the parts *)
In[11]:= Quiet[StringTemplate[5]]  (* anything but a string stays as it is *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `InsertionFunction` | `TextString` | the function applied to each inserted value; any function of one argument |
| `CombinerFunction` | `StringJoin` | the function applied to the list of finished pieces |
| `MetaInformation` | empty association | any expression; it is stored in the template and not used |

### Notes

The value is a `TemplateObject`. Apply it to arguments, as above, or use `TemplateApply` with a
list of arguments.

- A slot is written between backquotes: `` `2` ``, `` `name` `` or two backquotes with nothing between.
- Named slots need an association as the first argument.
- A backquote without a partner, or a `<*` without `*>`, is ordinary text.
- The result is a string as long as every inserted value is one.
