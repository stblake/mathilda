# StringExpression

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StringExpression[p1, p2, ...]`**

or p1 ~~ p2 ~~ ... Represents a sequence of string patterns to be matched consecutively.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The operator ~~ builds a StringExpression

```mathematica
In[1]:= FullForm["a" ~~ x_ ~~ "b"]
Out[1]= StringExpression["a", Pattern[x, Blank[]], "b"]
```

Neighbouring strings are joined

```mathematica
In[2]:= "a" ~~ "b" ~~ "c"
Out[2]= "abc"
```

Letters, then digits

```mathematica
In[3]:= StringMatchQ["abc123", LetterCharacter .. ~~ DigitCharacter ..]
Out[3]= True
```

Find every place where the sequence occurs

```mathematica
In[4]:= StringCases["a1 b22 c", LetterCharacter ~~ DigitCharacter ..]
Out[4]= {"a1", "b22"}
```

Name the pieces and rearrange them

```mathematica
In[5]:= StringReplace["Smith, Ann", last__ ~~ ", " ~~ first__ :> first <> " " <> last]
Out[5]= "Ann Smith"
```

The same name must match the same text

```mathematica
In[6]:= StringMatchQ[{"abba", "abca"}, x_ ~~ y_ ~~ y_ ~~ x_]
Out[6]= {True, False}
```

A tag and its contents

```mathematica
In[7]:= StringCases["<b>bold</b>", "<" ~~ t : LetterCharacter .. ~~ ">" ~~ s__ ~~ "</" ~~ t_ ~~ ">" :> {t, s}]
Out[7]= {{"b", "bold"}}
```

A result with parts that are not strings is a StringExpression

```mathematica
In[8]:= StringReplace["2+3", d : DigitCharacter :> 10 ToExpression[d]]
Out[8]= 20~~"+"~~30
```

```mathematica
In[9]:= Attributes[StringExpression]
Out[9]= {Flat, OneIdentity, Protected}
```

## Algorithm

regex_init.c - registration of the regular-expression string builtins.

Registers RegularExpression (an inert pattern head) and the regex-aware

```text
string functions.  None are Listable: each hand-threads over a list of
```

subject strings so the pattern/rule argument is never threaded (matching the

```text
StringReplacePart / Replace precedent).  Docstrings live in info.c.
```

Called from core_init() (core.c) immediately after strings_init().

## Implementation notes

**Algorithm.** The evaluator flattens nested calls, as the head is `Flat`. `builtin_stringexpression`
(`src/strings/regex/regex_init.c`) then joins each run of neighbouring literal strings into one, and
returns a plain string when nothing else is left. With no neighbouring strings the expression is
left alone.

As a pattern it is read by `sp_emit`, which translates the whole string pattern to PCRE2
source. Each argument is translated by itself, put in a group, and the groups are written one
after the other. The first use of a pattern name opens a capture group, and a later use of the
same name becomes a reference back to it. `Condition` and `PatternTest` become callouts, at
which the matching engine stops and Mathilda evaluates the test.

`StringReplace` also returns this head when a replacement is not a string (`stringreplace.c`).

**Data structures.** A growing buffer for the source and a table from group numbers to names.

**Complexity / limits.** Translation is linear in the size of the pattern, and compiled patterns are
cached. An argument that is no string pattern makes the calling function report it or stay
unevaluated. Attributes `Flat`, `OneIdentity`, `Protected`.

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_audit_string_operations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_string_operations.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_stringcontainsq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_stringcontainsq.c)
- Tests: [`tests/test_stringfns.c`](https://github.com/stblake/mathilda/blob/main/tests/test_stringfns.c)

## Notes & additional examples

### Notes

`StringExpression[p1, p2, ...]`, written `p1 ~~ p2 ~~ ...`, is a string pattern: the parts must
match one after the other. Each part can be a string, `_` (one character), `__` (one or more),
`___` (any number), a class such as `DigitCharacter`, a position such as `EndOfString`, an
alternative `a | b`, a repetition `p ..`, a named pattern `x : p`, or a `RegularExpression`.

It means something only inside the string functions: `StringMatchQ`, `StringCases`,
`StringReplace`, `StringSplit` and so on. To join strings use `<>` (`StringJoin`), which gives a
string or nothing; `~~` also accepts patterns.
