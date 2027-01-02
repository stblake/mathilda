# StringReplace

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StringReplace["string", patt -> rep]`**

Replaces each non-overlapping match of patt in "string" by rep, with the pattern names of patt bound to the text they matched; a non-string rep makes the result a StringExpression. For a RegularExpression pattern a string rep may use $n and $0.

**`StringReplace["string", {patt1 -> rep1, patt2 -> rep2, ...}]`**

Applies a list of replacement rules; at each position the leftmost match wins, ties broken by rule order.

**`StringReplace[{s1, s2, ...}, rules]`**

Gives the list of results for each of the si.

## Examples (18)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= StringReplace["a13b12c1da32efg", RegularExpression["(\\d+)"] -> "[$1]"]
Out[1]= "a[13]b[12]c[1]da[32]efg"

In[2]:= StringReplace["123 45 6 789", RegularExpression["\\b"] :> "X"]
Out[2]= "X123X X45X X6X X789X"

In[3]:= StringReplace["abc123", a__ ~~ "123" :> a <> "!"]
Out[3]= "abc!"

In[4]:= StringReplace["abc123", x:DigitCharacter :> ToExpression[x]]
Out[4]= "abc"~~1~~2~~3

In[5]:= StringReplace["aaaa", "a" -> "b", 2]
Out[5]= "bbaa"
```

### Applications (13)

Every match is replaced

```mathematica
In[6]:= StringReplace["hello world", "o" -> "0"]
Out[6]= "hell0 w0rld"
```

Several rules; the leftmost match wins at each position

```mathematica
In[7]:= StringReplace["the cat", {"the" -> "a", "cat" -> "dog"}]
Out[7]= "a dog"
```

A named piece of the match is bound into the right-hand side

```mathematica
In[8]:= StringReplace["abc123", a__ ~~ "123" :> a <> "!"]
Out[8]= "abc!"
```

The right-hand side is evaluated per match

```mathematica
In[9]:= StringReplace["2+3=5", d : DigitCharacter :> ToString[2 ToExpression[d]]]
Out[9]= "4+6=10"
```

Non-string values turn the result into a StringExpression

```mathematica
In[10]:= StringReplace["abc123", x : DigitCharacter :> ToExpression[x]]
Out[10]= "abc"~~1~~2~~3
```

With RegularExpression a string on the right is a template for $n

```mathematica
In[11]:= StringReplace["John Smith", RegularExpression["(\\w+) (\\w+)"] -> "$2 $1"]
Out[11]= "Smith John"
```

Outside RegularExpression, $0 is literal text

```mathematica
In[12]:= StringReplace["abc", "b" -> "$0"]
Out[12]= "a$0c"
```

An occurrence limit: only the first two matches

```mathematica
In[13]:= StringReplace["aaaa", "a" -> "b", 2]
Out[13]= "bbaa"
```

Case-insensitive matching

```mathematica
In[14]:= StringReplace["Hello hello", "hello" -> "bye", IgnoreCase -> True]
Out[14]= "bye bye"
```

By default a string on the left is literal text

```mathematica
In[15]:= StringReplace["aaa+b", "a+" -> "x"]
Out[15]= "aaxb"
```

With Automatic it is a regular expression

```mathematica
In[16]:= StringReplace["aaa+b", "a+" -> "x", MetaCharacters -> Automatic]
Out[16]= "x+b"
```

Operator form

```mathematica
In[17]:= StringReplace["x" -> "y"]["xox"]
Out[17]= "yoy"
```

A position matches without using up text, so this inserts

```mathematica
In[18]:= StringReplace["one\ntwo", StartOfLine -> "> "]
Out[18]= "> one\n> two"
```

## Algorithm

stringreplace.c - StringReplace[subject, rule | {rules...}]

Replaces every non-overlapping match of a rule's pattern by its right-hand

```text
side, scanning left to right; unmatched text is copied verbatim.  Pattern
```

names in the LHS are bound to the text they matched and substituted into the RHS (regex_rule_eval_rhs); a non-string value turns the result into a

```text
StringExpression.  For a RegularExpression pattern a string RHS may use
```

$0/$1... for the whole match and capture groups. With several rules, at each position the leftmost match wins, ties broken by

```text
rule order.  A list of subjects threads.
```

## Implementation notes

**Algorithm.** `builtin_stringreplace` goes through `sr_dispatch`, which `StringDelete` and `StringReplaceList` share. `sr_args` reads the options `IgnoreCase` and `MetaCharacters`, first from `Options[StringReplace]` and then from the call, and the optional limit `n` (an integer `>= 0` or `Infinity`). With `MetaCharacters -> Automatic`, `meta_auto_rules` wraps every plain string on the left of a rule in `RegularExpression`. The rules are compiled by `regex_rules_build_opts`; every one must have a right-hand side, or the call stays unevaluated. `sr_scalar` then walks the subject with a `RegexCursor`. `regex_cursor_next` returns the leftmost match over all rules, ties going to rule order. The text before the match is copied and the match replaced by `regex_rule_eval_rhs`. For a `RegularExpression` a string on the right is a `$0`/`$n` template. Otherwise each pattern name is bound to the text it matched, the values are substituted with `replace_bindings`, and the result is evaluated. After a match of no characters one character is copied and the scan goes on. Once `n` replacements are done, the rest is copied.

**Data structures.** An `SrOut` accumulator: a text buffer, plus an array of pieces that is used only once a replacement is not a string; the result is then a `StringExpression`. Compiled rule sets come from a cache of 64 entries keyed by the pattern and the compile flags. The `RegexCursor` keeps the next match of each rule, so a scan does not search again from the start for every rule.

**Complexity / limits.** One pass from left to right. Matching is done by PCRE2 with Unicode properties. Translated patterns let the blanks match newlines; a `RegularExpression` keeps the ordinary meaning of `.`. `Condition` and `PatternTest` run as callouts and can make the match backtrack. Custom metacharacter sets are not supported. A list of subjects threads; an element that is not a string gives `strse`. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [StringCases](../../string-operations/StringCases/), [RegularExpression](../../string-operations/RegularExpression/), [StringExpression](../../string-operations/StringExpression/), [Protected](../../expression-information/Protected/)

- Source: [`src/strings/regex/stringreplace.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/stringreplace.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_audit_string_operations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_string_operations.c)
- Tests: [`tests/test_dialog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dialog.c)
- Tests: [`tests/test_import_url.c`](https://github.com/stblake/mathilda/blob/main/tests/test_import_url.c)
- Tests: [`tests/test_lean_certify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_certify.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `IgnoreCase` | `False` | `True` treats upper and lower case letters as equal |
| `MetaCharacters` | `None` | how a plain string on the left of a rule is read; see below |

Values of `MetaCharacters`:

- `None`: the string is literal text, so `"a+"` matches only the two characters `a+`.
- `Automatic`: the string is read as a regular expression, as if it were written
  `RegularExpression["a+"]`; `$1` on the right then stands for the first group.
- A string of length 3 or a list of three strings is a valid value, but custom sets of
  metacharacters are not supported, and the call stays unevaluated.
- Anything else gives the message `StringReplace::meta`.

### Notes

- `StringReplace` scans left to right and replaces each non-overlapping match with the right-hand
  side of its rule, copying the text in between. Ties go to the order of the rules.
- Names on the left (`x : p`, `x_`, `x__`) are bound to the text they matched and substituted
  into the right-hand side before it is evaluated. Use `:>` when the right-hand side has to
  wait for these values.
- When a replacement is not a string, the result is a `StringExpression` of the pieces.
  `Sequence[...]` values splice in.
- `StringReplace[s, rules, n]` replaces at most `n` matches.
- A subject that is not a string or a list of strings gives `StringReplace::strse` and stays
  unevaluated. A list of subjects threads.
- See also: `StringReplaceList`, `StringDelete`, `StringCases`, `StringSplit`,
  `RegularExpression`.
