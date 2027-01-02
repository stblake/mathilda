# WhitespaceCharacter

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`WhitespaceCharacter`**

A string pattern matching a single whitespace character.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Counts every character, five in all

```mathematica
In[1]:= StringCount["a  b   c", WhitespaceCharacter]
Out[1]= 5
```

Each space is replaced by itself

```mathematica
In[2]:= StringReplace["a  b", WhitespaceCharacter -> "_"]
Out[2]= "a__b"
```

Two separators in a row leave an empty field

```mathematica
In[3]:= StringSplit["a  b", WhitespaceCharacter]
Out[3]= {"a", "", "b"}
```

Tabs and newlines match

```mathematica
In[4]:= StringCases["x\ty\nz", WhitespaceCharacter]
Out[4]= {"\t", "\n"}
```

Find names that contain a space

```mathematica
In[5]:= StringFreeQ[{"filename.txt", "my file.txt"}, WhitespaceCharacter]
Out[5]= {True, False}
```

Any number of spaces, none included

```mathematica
In[6]:= StringMatchQ[{"f(x)", "f  (x)"}, "f" ~~ WhitespaceCharacter ... ~~ "(x)"]
Out[6]= {True, True}
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `\s`, with no quantifier. Patterns are compiled for
Unicode character properties, so `\s` covers the ASCII blanks (space, tab, line feed, vertical
tab, form feed, carriage return) and the Unicode spaces.

**Limits.** The zero-width characters of Unicode are not white space and do not match. A
Windows line ending is two characters, a carriage return and a line feed, and counts twice.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`WhitespaceCharacter` matches exactly one white space character: a space, a tab, a newline or
another Unicode space. `WhitespaceCharacter ..` is the same as `Whitespace`, and
`WhitespaceCharacter ...` also matches where there is none.
