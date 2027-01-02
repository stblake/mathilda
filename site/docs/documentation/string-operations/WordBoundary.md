# WordBoundary

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`WordBoundary`**

A zero-width string pattern matching a boundary between word and non-word characters.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Both ends of every word

```mathematica
In[1]:= StringReplace["foo bar", WordBoundary -> "|"]
Out[1]= "|foo| |bar|"
```

Replace a whole word only

```mathematica
In[2]:= StringReplace["cat concat", WordBoundary ~~ "cat" ~~ WordBoundary -> "dog"]
Out[2]= "dog concat"
```

Words that begin with "the"

```mathematica
In[3]:= StringCases["the theme of them", WordBoundary ~~ "the" ~~ LetterCharacter ...]
Out[3]= {"the", "theme", "them"}
```

Count a word, not the letter

```mathematica
In[4]:= StringCount["a cat, a hat", WordBoundary ~~ "a" ~~ WordBoundary]
Out[4]= 2
```

The initials

```mathematica
In[5]:= StringCases["New York City", WordBoundary ~~ c : LetterCharacter :> c]
Out[5]= {"N", "Y", "C"}
```

The underscore counts as part of a word

```mathematica
In[6]:= StringCases["x_1 y", WordBoundary ~~ _]
Out[6]= {"x", " ", "y"}
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `\b`. PCRE2 tests the characters on both sides of the
position: exactly one of them must be in the class `\w`, the ends of the subject counting as
characters that are not. Patterns are compiled for Unicode character properties, so letters
with accents belong to words.

**Limits.** `\w` contains the underscore and `WordCharacter` does not, so a run of
`WordCharacter` can end where there is no boundary. There are no rules for particular
languages.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`WordBoundary` matches the empty text between a word character and something else, or at an end
of the string next to a word character. It uses up no characters. Letters, digits and the
underscore are word characters here, so `"x_1"` is one word, while an apostrophe or a hyphen
divides one: `"don't"` has a boundary on each side of the `'`.
