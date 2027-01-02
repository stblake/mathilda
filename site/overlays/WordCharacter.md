### Worked examples

```mathematica
In[1]:= StringCases["R2-D2 & C-3PO", WordCharacter ..]  (* runs of letters and digits *)
In[2]:= StringCases["a_b c", WordCharacter]  (* the underscore is not included *)
In[3]:= StringMatchQ[{"abc123", "abc 123", "abc_123"}, WordCharacter ..]  (* test that a string has letters and digits only *)
In[4]:= StringCases["snake_case_2", (WordCharacter | "_") ..]  (* add the underscore to match identifiers *)
In[5]:= StringCount["It's 5 o'clock.", WordCharacter]  (* count letters and digits *)
In[6]:= StringReplace["a, b; c", Except[WordCharacter] .. -> "-"]  (* turn everything else into one separator *)
```

### Notes

`WordCharacter` matches one letter or digit, of any script. It is the same as
`LetterCharacter | DigitCharacter`, apart from number characters such as superscripts.

`WordBoundary` uses a slightly wider idea of a word, in which the underscore belongs to it:
there is no boundary inside `"a_b"`, although `WordCharacter` does not match the `_`.
