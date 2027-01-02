### Worked examples

```mathematica
In[1]:= StringMatchQ["Hello", "hello", IgnoreCase -> True]  (* upper and lower case are treated as equal *)
In[2]:= StringCases["Cat, cat, CAT", "cat", IgnoreCase -> True]  (* the text is returned as it was written *)
In[3]:= StringReplace["Red red", "red" -> "blue", IgnoreCase -> True]  (* the replacement is inserted as given *)
In[4]:= StringPosition["Banana BAN", "ban", IgnoreCase -> True]
In[5]:= StringSplit["1X2x3", "x", IgnoreCase -> True]
In[6]:= StringFreeQ[{"ERROR: disk", "ok"}, "error", IgnoreCase -> True]  (* find lines without a word in any case *)
In[7]:= StringContainsQ["\:00dcBER", "\:00fcber", IgnoreCase -> True]  (* letters outside ASCII are handled too *)
In[8]:= SetOptions[StringCount, IgnoreCase -> True]; StringCount["aAa", "a"]  (* change the default for one function *)
```

### Notes

`IgnoreCase` is an option of the string functions that take a pattern. The default is `False`.

| Value | Meaning |
|---|---|
| `False` | `"a"` and `"A"` are different |
| `True` | a letter matches its other case |

`StringMatchQ`, `StringCases`, `StringCount`, `StringPosition`, `StringReplace`,
`StringReplaceList`, `StringDelete`, `StringSplit`, `StringTrim`, `StringContainsQ`,
`StringFreeQ`, `StringStartsQ` and `StringEndsQ` take it. `Names` and `FileNames` have it as
well; for `FileNames` the default is `Automatic`, which ignores case on macOS and Windows.
