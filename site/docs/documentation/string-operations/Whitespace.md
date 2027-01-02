# Whitespace

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`Whitespace`**

A string pattern matching a run of whitespace characters.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Each run of white space becomes one space

```mathematica
In[1]:= StringReplace["a  b \t c", Whitespace -> " "]
Out[1]= "a b c"
```

The default separator of StringSplit

```mathematica
In[2]:= StringSplit["one  two\nthree", Whitespace]
Out[2]= {"one", "two", "three"}
```

What StringTrim does by default

```mathematica
In[3]:= StringTrim["  text \n"] === StringReplace["  text \n", {StartOfString ~~ Whitespace -> "", Whitespace ~~ EndOfString -> ""}]
Out[3]= True
```

Counts runs, not characters

```mathematica
In[4]:= StringCount["a  b   c", Whitespace]
Out[4]= 2
```

Optional white space

```mathematica
In[5]:= StringMatchQ[{"key = 5", "key=5"}, "key" ~~ (Whitespace | "") ~~ "=" ~~ ___]
Out[5]= {True, True}
```

The run from 3 to 4

```mathematica
In[6]:= StringPosition["ab  cd", Whitespace, Overlaps -> False]
Out[6]= {{3, 4}}
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `\s+`. Inside `Shortest` the quantifier is written `+?`,
so the match is as short as possible. Patterns are compiled for Unicode character properties,
and `\s` then includes the no-break and other Unicode spaces.

**As a default.** `StringSplit["s"]` (`stringsplit.c`), `StringTrim["s"]` (`stringtrim.c`) and
`StringExtract["s", n]` (`stringextract.c`) build a `Whitespace` pattern themselves when no
pattern is given.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`Whitespace` matches one or more white space characters: spaces, tabs, newlines and the other
Unicode spaces. It takes as many as it can. It does not match an empty string; write
`Whitespace | ""` or `WhitespaceCharacter ...` where there may be none. For exactly one
character use `WhitespaceCharacter`.
