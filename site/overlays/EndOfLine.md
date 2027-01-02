### Worked examples

```mathematica
In[1]:= StringReplace["one\ntwo", EndOfLine -> ";"]  (* add a mark at the end of every line *)
In[2]:= StringCases["a = 1\nb = 2", _ ~~ EndOfLine]  (* the last character of each line *)
In[3]:= StringDelete["x  \ny ", " " .. ~~ EndOfLine]  (* remove trailing spaces *)
In[4]:= StringCases["let x // input\nrun // go", "//" ~~ Shortest[c__] ~~ EndOfLine :> StringTrim[c]]  (* comments that reach to the end of the line *)
In[5]:= StringCount["Yes.\nNo?\nOk.", "." ~~ EndOfLine]  (* lines that end in a full stop *)
```

### Notes

`EndOfLine` matches the empty text before each newline and at the end of the string. It uses up
no characters, and the newline itself is not part of the match.

`_`, `__` and `___` match newlines too, so `__ ~~ EndOfLine` runs on to the end of the last line.
Use `Shortest`, as above, to stop at the first one.
