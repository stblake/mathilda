### Worked examples

```mathematica
In[1]:= square[x_] := x^2; square::usage = "square[x] gives the square of x."; StringSplit[Information[square], "\n"]  (* The usage message, then the definitions *)
In[2]:= StringJoin[Information[square, LongForm -> False], ""]  (* The usage message alone *)
In[3]:= Head[Information[Sin]]  (* The result is a string *)
In[4]:= StringTake[Information[EvenQ, LongForm -> False], 11]  (* The start of the text for a builtin function *)
In[5]:= Take[Information["Bessel*"], 3]  (* A pattern gives the list of matching names *)
In[6]:= Length[Information["*Integrate"]]  (* How many names end in Integrate? *)
In[7]:= cube[x_] := x^3; StringJoin[Information[cube], ""]  (* Without a usage message the definitions are shown *)
In[8]:= StringContainsQ[Information[noSuchName], "No information"]  (* Nothing is known about this symbol *)
```

### Options

| option | default | meaning |
|---|---|---|
| `LongForm` | `True` | `True`: usage, attributes, definitions and options; `False`: the usage message, or the definitions if there is none |

### Notes

In an interactive session type `?name` for the short form and `??name` for the long form.
`?Bessel*` lists the names that match; `*` stands for any characters and `@` for lowercase
letters. The long form ends with the same text that `Definition[name]` shows.

Set the description of your own function with `f::usage = "..."`. The string functions in the examples
are there only to show the text as an ordinary string.
