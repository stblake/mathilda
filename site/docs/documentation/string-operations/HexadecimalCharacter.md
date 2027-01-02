# HexadecimalCharacter

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`HexadecimalCharacter`**

A string pattern matching a hexadecimal digit 0-9, a-f, A-F.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Digits and the letters a to f in either case

```mathematica
In[1]:= StringMatchQ[{"ff", "1A2b", "xyz"}, HexadecimalCharacter ..]
Out[1]= {True, True, False}
```

The digits of a colour code

```mathematica
In[2]:= StringCases["color: #FF8800;", "#" ~~ h : HexadecimalCharacter .. :> h]
Out[2]= {"FF8800"}
```

Its red, green and blue values

```mathematica
In[3]:= StringCases["#FF8800", h : Repeated[HexadecimalCharacter, {2}] :> FromDigits[h, 16]]
Out[3]= {255, 136, 0}
```

Check the form of a hardware address

```mathematica
In[4]:= StringMatchQ["00:1b:44:11:3a:b7", Repeated[HexadecimalCharacter, {2}] ~~ Repeated[":" ~~ Repeated[HexadecimalCharacter, {2}], {5}]]
Out[4]= True
```

The x is dropped

```mathematica
In[5]:= StringDelete["0xDEAD", Except[HexadecimalCharacter]]
Out[5]= "0DEAD"
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the class `[[:xdigit:]]`, which stands for the
hexadecimal digits in both cases. `StringCases`, `StringMatchQ`, `StringReplace` and the others
see it only through this translation.

**Limits.** One character for each use; repeat it with `..` or `Repeated`. Both cases are
always accepted, so `IgnoreCase` makes no difference. For lower case only write
`CharacterRange["0", "9"] | CharacterRange["a", "f"]`.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`HexadecimalCharacter` matches one of `0`-`9`, `a`-`f`, `A`-`F`. Ordinary words made of these
letters match too: `"bad"` and `"face"` are valid hexadecimal. `FromDigits["ff", 16]` turns the
matched text into a number, and `IntegerString[n, 16]` goes the other way.
