# EndOfLine

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`EndOfLine`**

A zero-width string pattern matching the end of a line.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Add a mark at the end of every line

```mathematica
In[1]:= StringReplace["one\ntwo", EndOfLine -> ";"]
Out[1]= "one;\ntwo;"
```

The last character of each line

```mathematica
In[2]:= StringCases["a = 1\nb = 2", _ ~~ EndOfLine]
Out[2]= {"1", "2"}
```

Remove trailing spaces

```mathematica
In[3]:= StringDelete["x  \ny ", " " .. ~~ EndOfLine]
Out[3]= "x\ny"
```

Comments that reach to the end of the line

```mathematica
In[4]:= StringCases["let x // input\nrun // go", "//" ~~ Shortest[c__] ~~ EndOfLine :> StringTrim[c]]
Out[4]= {"input", "go"}
```

Lines that end in a full stop

```mathematica
In[5]:= StringCount["Yes.\nNo?\nOk.", "." ~~ EndOfLine]
Out[5]= 2
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as the lookahead `(?=\n|\z)`: the next character is a line
feed, or the subject ends here. It does not use the `$` of regular expressions, whose meaning
depends on an option.

**Limits.** Only the line feed ends a line. In text with Windows line endings the carriage
return is the last character of the line and comes before the match. A string that ends in a
line feed has two such positions at its end, one before and one after it.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`EndOfLine` matches the empty text before each newline and at the end of the string. It uses up
no characters, and the newline itself is not part of the match.

`_`, `__` and `___` match newlines too, so `__ ~~ EndOfLine` runs on to the end of the last line.
Use `Shortest`, as above, to stop at the first one.
