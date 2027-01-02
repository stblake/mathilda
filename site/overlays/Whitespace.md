### Worked examples

```mathematica
In[1]:= StringReplace["a  b \t c", Whitespace -> " "]  (* each run of white space becomes one space *)
In[2]:= StringSplit["one  two\nthree", Whitespace]  (* the default separator of StringSplit *)
In[3]:= StringTrim["  text \n"] === StringReplace["  text \n", {StartOfString ~~ Whitespace -> "", Whitespace ~~ EndOfString -> ""}]  (* what StringTrim does by default *)
In[4]:= StringCount["a  b   c", Whitespace]  (* counts runs, not characters *)
In[5]:= StringMatchQ[{"key = 5", "key=5"}, "key" ~~ (Whitespace | "") ~~ "=" ~~ ___]  (* optional white space *)
In[6]:= StringPosition["ab  cd", Whitespace, Overlaps -> False]  (* the run from 3 to 4 *)
```

### Notes

`Whitespace` matches one or more white space characters: spaces, tabs, newlines and the other
Unicode spaces. It takes as many as it can. It does not match an empty string; write
`Whitespace | ""` or `WhitespaceCharacter ...` where there may be none. For exactly one
character use `WhitespaceCharacter`.
