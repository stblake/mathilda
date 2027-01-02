# DigitCharacter

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`DigitCharacter`**

A string pattern matching a single digit.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Each digit by itself

```mathematica
In[1]:= StringCases["Room 101, floor 7", DigitCharacter]
Out[1]= {"1", "0", "1", "7"}
```

Runs of digits

```mathematica
In[2]:= StringCases["Room 101, floor 7", DigitCharacter ..]
Out[2]= {"101", "7"}
```

Test that a string is all digits

```mathematica
In[3]:= StringMatchQ[{"2024", "20x4", ""}, DigitCharacter ..]
Out[3]= {True, False, False}
```

Mask the digits

```mathematica
In[4]:= StringReplace["tel 555-0199", DigitCharacter -> "#"]
Out[4]= "tel ###-####"
```

Groups of exactly four

```mathematica
In[5]:= StringCases["2024-03-15", Repeated[DigitCharacter, {4}]]
Out[5]= {"2024"}
```

Extract whole numbers and add them

```mathematica
In[6]:= Total[StringCases["3 apples, 12 pears", n : DigitCharacter .. :> ToExpression[n]]]
Out[6]= 15
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that
`StringCases`, `StringMatchQ`, `StringReplace`, `StringSplit` and the other string functions
share. It writes the class `[[:digit:]]`. Patterns are compiled for Unicode character
properties, so the class means the property Nd, every decimal digit of every script.

**Related.** The predicate form `_?DigitQ` is translated to `[0-9]` instead, because `DigitQ`
accepts ASCII digits only. In an ordinary pattern, outside the string functions, the symbol
matches nothing but itself.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`DigitCharacter` matches one decimal digit. Repeat it with `..` to match a whole number. It
accepts the decimal digits of every script in Unicode, not only `0` to `9`; for those alone
use `CharacterRange["0", "9"]` or `_?DigitQ`. For numbers with a sign or a decimal point use
`NumberString`.
