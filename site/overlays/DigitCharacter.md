### Worked examples

```mathematica
In[1]:= StringCases["Room 101, floor 7", DigitCharacter]  (* each digit by itself *)
In[2]:= StringCases["Room 101, floor 7", DigitCharacter ..]  (* runs of digits *)
In[3]:= StringMatchQ[{"2024", "20x4", ""}, DigitCharacter ..]  (* test that a string is all digits *)
In[4]:= StringReplace["tel 555-0199", DigitCharacter -> "#"]  (* mask the digits *)
In[5]:= StringCases["2024-03-15", Repeated[DigitCharacter, {4}]]  (* groups of exactly four *)
In[6]:= Total[StringCases["3 apples, 12 pears", n : DigitCharacter .. :> ToExpression[n]]]  (* extract whole numbers and add them *)
```

### Notes

`DigitCharacter` matches one decimal digit. Repeat it with `..` to match a whole number. It
accepts the decimal digits of every script in Unicode, not only `0` to `9`; for those alone
use `CharacterRange["0", "9"]` or `_?DigitQ`. For numbers with a sign or a decimal point use
`NumberString`.
