# WordCharacter

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`WordCharacter`**

A string pattern matching a single letter or digit.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Runs of letters and digits

```mathematica
In[1]:= StringCases["R2-D2 & C-3PO", WordCharacter ..]
Out[1]= {"R2", "D2", "C", "3PO"}
```

The underscore is not included

```mathematica
In[2]:= StringCases["a_b c", WordCharacter]
Out[2]= {"a", "b", "c"}
```

Test that a string has letters and digits only

```mathematica
In[3]:= StringMatchQ[{"abc123", "abc 123", "abc_123"}, WordCharacter ..]
Out[3]= {True, False, False}
```

Add the underscore to match identifiers

```mathematica
In[4]:= StringCases["snake_case_2", (WordCharacter | "_") ..]
Out[4]= {"snake_case_2"}
```

Count letters and digits

```mathematica
In[5]:= StringCount["It's 5 o'clock.", WordCharacter]
Out[5]= 10
```

Turn everything else into one separator

```mathematica
In[6]:= StringReplace["a, b; c", Except[WordCharacter] .. -> "-"]
Out[6]= "a-b-c"
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[[:alnum:]]`. Patterns are compiled for Unicode
character properties, so the class covers the properties L (letters) and N (numbers) of every
script.

**Limits.** It is not the class `\w` of regular expressions, which also contains the
underscore. `WordBoundary` is translated to `\b`, which is defined by `\w`, so the two
differ on `_`. To get `\w` itself write `RegularExpression["\\w"]`.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`WordCharacter` matches one letter or digit, of any script. It is the same as
`LetterCharacter | DigitCharacter`, apart from number characters such as superscripts.

`WordBoundary` uses a slightly wider idea of a word, in which the underscore belongs to it:
there is no boundary inside `"a_b"`, although `WordCharacter` does not match the `_`.
