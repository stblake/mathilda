### Worked examples

```mathematica
In[1]:= $PreRead = (StringReplace[#, "plus" -> "+"] &); $PreRead["3 plus 4"]  (* The session passes each input line to the hook as a string *)
In[2]:= ToExpression[$PreRead["3 plus 4"]]  (* And then parses and evaluates the text that comes back *)
In[3]:= $PreRead = (StringReplace[#, DigitCharacter ~~ "," ~~ DigitCharacter :> "?"] &); $PreRead["1,5 + 2"]  (* String patterns can be used *)
In[4]:= $PreRead = (StringReplace[#, "squared" -> "^2"] &); ToExpression[$PreRead["(1 + 4) squared"]]  (* A private notation *)
In[5]:= $PreRead =.; $PreRead["1 + 1"]  (* Without a value it is an inert symbol, and the session skips the step *)
```

### Notes

- If `$PreRead` has a value, an interactive session applies it to the text of each input before parsing. The function gets one string and must return a string.
- If it returns something else, `$PreRead::strret` is issued and the original text is used. So a wrong value does not lock the session.
- The hook acts only in an interactive session. The examples above therefore write out the steps that the session makes:

```text
In[1]:= $PreRead = (StringReplace[#, "plus" -> "+"] &)
Out[1]= StringReplace[#1, "plus" -> "+"] &

In[2]:= 3 plus 4
Out[2]= 7

In[3]:= $PreRead = 5
Out[3]= 5

In[4]:= 1 + 1
$PreRead::strret: $PreRead returned a non-string value; using original input.
Out[4]= 2
```
