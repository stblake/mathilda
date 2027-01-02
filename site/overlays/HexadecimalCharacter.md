### Worked examples

```mathematica
In[1]:= StringMatchQ[{"ff", "1A2b", "xyz"}, HexadecimalCharacter ..]  (* digits and the letters a to f in either case *)
In[2]:= StringCases["color: #FF8800;", "#" ~~ h : HexadecimalCharacter .. :> h]  (* the digits of a colour code *)
In[3]:= StringCases["#FF8800", h : Repeated[HexadecimalCharacter, {2}] :> FromDigits[h, 16]]  (* its red, green and blue values *)
In[4]:= StringMatchQ["00:1b:44:11:3a:b7", Repeated[HexadecimalCharacter, {2}] ~~ Repeated[":" ~~ Repeated[HexadecimalCharacter, {2}], {5}]]  (* check the form of a hardware address *)
In[5]:= StringDelete["0xDEAD", Except[HexadecimalCharacter]]  (* the x is dropped *)
```

### Notes

`HexadecimalCharacter` matches one of `0`-`9`, `a`-`f`, `A`-`F`. Ordinary words made of these
letters match too: `"bad"` and `"face"` are valid hexadecimal. `FromDigits["ff", 16]` turns the
matched text into a number, and `IntegerString[n, 16]` goes the other way.
