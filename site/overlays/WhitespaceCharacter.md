### Worked examples

```mathematica
In[1]:= StringCount["a  b   c", WhitespaceCharacter]  (* counts every character, five in all *)
In[2]:= StringReplace["a  b", WhitespaceCharacter -> "_"]  (* each space is replaced by itself *)
In[3]:= StringSplit["a  b", WhitespaceCharacter]  (* two separators in a row leave an empty field *)
In[4]:= StringCases["x\ty\nz", WhitespaceCharacter]  (* tabs and newlines match *)
In[5]:= StringFreeQ[{"filename.txt", "my file.txt"}, WhitespaceCharacter]  (* find names that contain a space *)
In[6]:= StringMatchQ[{"f(x)", "f  (x)"}, "f" ~~ WhitespaceCharacter ... ~~ "(x)"]  (* any number of spaces, none included *)
```

### Notes

`WhitespaceCharacter` matches exactly one white space character: a space, a tab, a newline or
another Unicode space. `WhitespaceCharacter ..` is the same as `Whitespace`, and
`WhitespaceCharacter ...` also matches where there is none.
