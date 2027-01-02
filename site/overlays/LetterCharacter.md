### Worked examples

```mathematica
In[1]:= StringCases["a1b2c3", LetterCharacter]  (* each letter *)
In[2]:= StringCases["one, two; three!", LetterCharacter ..]  (* runs of letters: the words *)
In[3]:= StringMatchQ[{"abc", "ab1", "a b"}, LetterCharacter ..]  (* test that a string is all letters *)
In[4]:= StringDelete["R2-D2 & C-3PO", Except[LetterCharacter]]  (* keep only the letters *)
In[5]:= StringCases["x1 = y22", LetterCharacter ~~ DigitCharacter ..]  (* a letter followed by digits *)
In[6]:= StringReplace["hello world", WordBoundary ~~ c : LetterCharacter :> ToUpperCase[c]]  (* capitalise each word *)
In[7]:= StringLength /@ StringCases["\:00fcber caf\:00e9", LetterCharacter ..]  (* accented letters are letters too *)
```

### Notes

`LetterCharacter` matches one letter of any alphabet, upper or lower case. Digits, the
underscore, spaces and punctuation are not letters. For one case only use `_?UpperCaseQ` or
`_?LowerCaseQ`; for a fixed range, `CharacterRange["a", "z"]`; for letters and digits
together, `WordCharacter`.
