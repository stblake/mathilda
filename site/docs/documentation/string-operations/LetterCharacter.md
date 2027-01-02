# LetterCharacter

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`LetterCharacter`**

A string pattern matching a single letter.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Each letter

```mathematica
In[1]:= StringCases["a1b2c3", LetterCharacter]
Out[1]= {"a", "b", "c"}
```

Runs of letters: the words

```mathematica
In[2]:= StringCases["one, two; three!", LetterCharacter ..]
Out[2]= {"one", "two", "three"}
```

Test that a string is all letters

```mathematica
In[3]:= StringMatchQ[{"abc", "ab1", "a b"}, LetterCharacter ..]
Out[3]= {True, False, False}
```

Keep only the letters

```mathematica
In[4]:= StringDelete["R2-D2 & C-3PO", Except[LetterCharacter]]
Out[4]= "RDCPO"
```

A letter followed by digits

```mathematica
In[5]:= StringCases["x1 = y22", LetterCharacter ~~ DigitCharacter ..]
Out[5]= {"x1", "y22"}
```

Capitalise each word

```mathematica
In[6]:= StringReplace["hello world", WordBoundary ~~ c : LetterCharacter :> ToUpperCase[c]]
Out[6]= "Hello World"
```

Accented letters are letters too

```mathematica
In[7]:= StringLength /@ StringCases["\:00fcber caf\:00e9", LetterCharacter ..]
Out[7]= {4, 4}
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[[:alpha:]]`. Patterns are compiled for Unicode
character properties, so this is the property L, a letter of any script. `_?LetterQ` is
translated to the same class, and the two therefore accept the same characters.

**Limits.** A letter written as a base letter and a separate combining accent is two
characters, and the accent is not a letter. `IgnoreCase` makes no difference, since both
cases are accepted already.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`LetterCharacter` matches one letter of any alphabet, upper or lower case. Digits, the
underscore, spaces and punctuation are not letters. For one case only use `_?UpperCaseQ` or
`_?LowerCaseQ`; for a fixed range, `CharacterRange["a", "z"]`; for letters and digits
together, `WordCharacter`.
