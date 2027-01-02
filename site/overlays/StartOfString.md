### Worked examples

```mathematica
In[1]:= StringReplace["aaa", StartOfString ~~ "a" -> "b"]  (* only the first character can match *)
In[2]:= StringCases["one two", StartOfString ~~ LetterCharacter ..]  (* the first word *)
In[3]:= StringReplace["unhappy, undo", StartOfString ~~ "un" -> ""]  (* remove a prefix but not the same letters later *)
In[4]:= StringReplace["item", StartOfString -> "- "]  (* it matches a position, so this inserts text *)
In[5]:= StringCases["a1\nb2", StartOfString ~~ _]  (* a new line is not a new string *)
In[6]:= StringContainsQ["Dr. Who", StartOfString ~~ "Dr."] === StringStartsQ["Dr. Who", "Dr."]  (* the same test *)
```

### Notes

`StartOfString` matches the empty text at the very beginning of the string and uses up no
characters. Put it first in a pattern. `StringMatchQ` always tests the whole string, so it is
not needed there. For the beginning of every line use `StartOfLine`.
