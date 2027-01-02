# StartOfLine

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`StartOfLine`**

A zero-width string pattern matching the start of a line.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Quote every line

```mathematica
In[1]:= StringReplace["one\ntwo", StartOfLine -> "> "]
Out[1]= "> one\n> two"
```

The first character of each line

```mathematica
In[2]:= StringCases["a = 1\nb = 2", StartOfLine ~~ _]
Out[2]= {"a", "b"}
```

Lines that begin with a #

```mathematica
In[3]:= StringCount["# a\nx # y\n# b", StartOfLine ~~ "#"]
Out[3]= 2
```

Remove the indentation

```mathematica
In[4]:= StringDelete["  x\n    y", StartOfLine ~~ " " ..]
Out[4]= "x\ny"
```

Read a small header

```mathematica
In[5]:= StringCases["id: 7\nname: Bo", StartOfLine ~~ k : LetterCharacter .. ~~ ": " ~~ v : WordCharacter .. :> {k, v}]
Out[5]= {{"id", "7"}, {"name", "Bo"}}
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `(?:\A|(?<=\n))`: the start of the subject, or a place
just after a line feed. It does not use the `^` of regular expressions, whose meaning depends on
an option.

**Limits.** Only the line feed ends a line; a lone carriage return does not. The position after
a final line feed counts as the start of a line, although `^` in multi-line mode excludes it.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`StartOfLine` matches the empty text at the beginning of the string and after each newline. It
uses up no characters. Lines end with `\n`; in text with Windows line endings the carriage
return stays at the end of the line and does not disturb `StartOfLine`.

After a final newline there is one more, empty, line, and `StartOfLine` matches there too.
