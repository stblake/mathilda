### Worked examples

```mathematica
In[1]:= StringReplace["one\ntwo", StartOfLine -> "> "]  (* quote every line *)
In[2]:= StringCases["a = 1\nb = 2", StartOfLine ~~ _]  (* the first character of each line *)
In[3]:= StringCount["# a\nx # y\n# b", StartOfLine ~~ "#"]  (* lines that begin with a # *)
In[4]:= StringDelete["  x\n    y", StartOfLine ~~ " " ..]  (* remove the indentation *)
In[5]:= StringCases["id: 7\nname: Bo", StartOfLine ~~ k : LetterCharacter .. ~~ ": " ~~ v : WordCharacter .. :> {k, v}]  (* read a small header *)
```

### Notes

`StartOfLine` matches the empty text at the beginning of the string and after each newline. It
uses up no characters. Lines end with `\n`; in text with Windows line endings the carriage
return stays at the end of the line and does not disturb `StartOfLine`.

After a final newline there is one more, empty, line, and `StartOfLine` matches there too.
