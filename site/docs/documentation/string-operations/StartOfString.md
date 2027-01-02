# StartOfString

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`StartOfString`**

A zero-width string pattern matching the start of the whole string.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Only the first character can match

```mathematica
In[1]:= StringReplace["aaa", StartOfString ~~ "a" -> "b"]
Out[1]= "baa"
```

The first word

```mathematica
In[2]:= StringCases["one two", StartOfString ~~ LetterCharacter ..]
Out[2]= {"one"}
```

Remove a prefix but not the same letters later

```mathematica
In[3]:= StringReplace["unhappy, undo", StartOfString ~~ "un" -> ""]
Out[3]= "happy, undo"
```

It matches a position, so this inserts text

```mathematica
In[4]:= StringReplace["item", StartOfString -> "- "]
Out[4]= "- item"
```

A new line is not a new string

```mathematica
In[5]:= StringCases["a1\nb2", StartOfString ~~ _]
Out[5]= {"a"}
```

The same test

```mathematica
In[6]:= StringContainsQ["Dr. Who", StartOfString ~~ "Dr."] === StringStartsQ["Dr. Who", "Dr."]
Out[6]= True
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the anchor `\A`. This anchor holds at position 0 of the
subject only, whatever the line structure. `StringStartsQ` (`stringcontainsq.c`) is built on
it: the pattern is rewritten to `StartOfString ~~ p` and then searched for as in
`StringContainsQ`.

**Limits.** In a scan with many matches only the first can contain it, because the string
functions search one subject and do not cut it into pieces.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`StartOfString` matches the empty text at the very beginning of the string and uses up no
characters. Put it first in a pattern. `StringMatchQ` always tests the whole string, so it is
not needed there. For the beginning of every line use `StartOfLine`.
