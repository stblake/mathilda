### Worked examples

```mathematica
In[1]:= StringReplace["aaa", "a" ~~ EndOfString -> "b"]  (* only the last character can match *)
In[2]:= StringCases["one two three", LetterCharacter .. ~~ EndOfString]  (* the last word *)
In[3]:= StringReplace["report.txt.txt", ".txt" ~~ EndOfString -> ".pdf"]  (* change only the final extension *)
In[4]:= StringReplace["Hello", EndOfString -> "!"]  (* it matches a position, so this inserts text *)
In[5]:= StringReplace["text  ", Whitespace ~~ EndOfString -> ""]  (* remove trailing spaces *)
In[6]:= StringContainsQ["a.m", ".m" ~~ EndOfString] === StringEndsQ["a.m", ".m"]  (* the same test *)
```

### Notes

`EndOfString` matches the empty text after the last character and uses up no characters. Put it
last in a pattern. A newline at the end of the string is an ordinary character, so the position
before it is not the end. `StringMatchQ` always tests the whole string, so it is not needed
there. For the end of every line use `EndOfLine`.
