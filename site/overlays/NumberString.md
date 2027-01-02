### Worked examples

```mathematica
In[1]:= StringCases["x = -3.5, y = 12", NumberString]  (* whole and decimal numbers, with a sign *)
In[2]:= StringMatchQ[{"42", "-0.5", ".5", "7.", "1,000", "abc"}, NumberString]  (* what counts as a number *)
In[3]:= ToExpression /@ StringCases["width 2.5 height 4", NumberString]  (* turn the matches into numbers *)
In[4]:= StringReplace["3 eggs, 10 apples", n : NumberString :> ToString[2 ToExpression[n]]]  (* double every number in a text *)
In[5]:= StringCases["T=21C P=1013hPa", k_ ~~ "=" ~~ v : NumberString :> (k -> ToExpression[v])]  (* read names and values *)
In[6]:= StringCases["6.02e23", NumberString]  (* an exponent is not part of the pattern *)
In[7]:= StringCases["10-3", NumberString]  (* a minus sign before a digit is taken as a sign *)
```

### Notes

`NumberString` matches an optional `+` or `-`, then digits with an optional decimal point, or a
point followed by digits. It matches text, so apply `ToExpression` to get a number.

It does not know exponents, thousands separators, fractions or other bases. To accept
numbers like `6.02e23` write
`NumberString ~~ ((("e" | "E") ~~ ("+" | "-" | "") ~~ DigitCharacter ..) | "")`.
