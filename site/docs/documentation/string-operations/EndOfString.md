# EndOfString

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`EndOfString`**

A zero-width string pattern matching the end of the whole string.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Only the last character can match

```mathematica
In[1]:= StringReplace["aaa", "a" ~~ EndOfString -> "b"]
Out[1]= "aab"
```

The last word

```mathematica
In[2]:= StringCases["one two three", LetterCharacter .. ~~ EndOfString]
Out[2]= {"three"}
```

Change only the final extension

```mathematica
In[3]:= StringReplace["report.txt.txt", ".txt" ~~ EndOfString -> ".pdf"]
Out[3]= "report.txt.pdf"
```

It matches a position, so this inserts text

```mathematica
In[4]:= StringReplace["Hello", EndOfString -> "!"]
Out[4]= "Hello!"
```

Remove trailing spaces

```mathematica
In[5]:= StringReplace["text  ", Whitespace ~~ EndOfString -> ""]
Out[5]= "text"
```

The same test

```mathematica
In[6]:= StringContainsQ["a.m", ".m" ~~ EndOfString] === StringEndsQ["a.m", ".m"]
Out[6]= True
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the anchor `\z`. That is the absolute end of the subject.
It differs from `$` and `\Z` of regular expressions, which also hold before a final newline.
`StringEndsQ` (`stringcontainsq.c`) is built on it: the pattern is rewritten to
`p ~~ EndOfString` and then searched for.

**Limits.** A search still starts at the left, so `__ ~~ EndOfString` gives the longest text
that reaches the end, not the shortest.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`EndOfString` matches the empty text after the last character and uses up no characters. Put it
last in a pattern. A newline at the end of the string is an ordinary character, so the position
before it is not the end. `StringMatchQ` always tests the whole string, so it is not needed
there. For the end of every line use `EndOfLine`.
