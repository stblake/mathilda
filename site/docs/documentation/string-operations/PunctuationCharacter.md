# PunctuationCharacter

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`PunctuationCharacter`**

A string pattern matching a punctuation character.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Each punctuation character

```mathematica
In[1]:= StringCases["Hi! (ok)", PunctuationCharacter]
Out[1]= {"!", "(", ")"}
```

Remove them all

```mathematica
In[2]:= StringDelete["\"Stop,\" she said.", PunctuationCharacter]
Out[2]= "Stop she said"
```

Split at any of them

```mathematica
In[3]:= StringSplit["red,green;blue", PunctuationCharacter]
Out[3]= {"red", "green", "blue"}
```

ASCII symbols such as + and = count as well

```mathematica
In[4]:= StringCases["a+b=c", PunctuationCharacter]
Out[4]= {"+", "="}
```

Does the text end in punctuation?

```mathematica
In[5]:= StringMatchQ[{"Done.", "Done"}, __ ~~ PunctuationCharacter]
Out[5]= {True, False}
```

```mathematica
In[6]:= StringCount["One. Two! Three?", PunctuationCharacter]
Out[6]= 3
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[[:punct:]]`. Patterns are compiled for Unicode
character properties. The class then contains the property P, punctuation of any script, and
the ASCII characters that have a symbol property S: `$`, `+`, `<`, `=`, `>`, `^`, the backquote,
`|` and `~`.

**Limits.** Symbols outside ASCII, such as a currency or an arrow sign, do not match. One
character for each use; repeat it with `..`.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`PunctuationCharacter` matches one punctuation character: `.`, `,`, `;`, `!`, quotes, brackets,
dashes and so on, and also the symbols of ASCII such as `+`, `$` and `=`. Spaces, letters and
digits do not match. To pick out certain marks only, list them: `"." | "!" | "?"`.
