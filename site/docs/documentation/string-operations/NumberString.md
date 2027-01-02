# NumberString

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`NumberString`**

A string pattern matching a signed integer or decimal number.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Whole and decimal numbers, with a sign

```mathematica
In[1]:= StringCases["x = -3.5, y = 12", NumberString]
Out[1]= {"-3.5", "12"}
```

What counts as a number

```mathematica
In[2]:= StringMatchQ[{"42", "-0.5", ".5", "7.", "1,000", "abc"}, NumberString]
Out[2]= {True, True, True, True, False, False}
```

Turn the matches into numbers

```mathematica
In[3]:= ToExpression /@ StringCases["width 2.5 height 4", NumberString]
Out[3]= {2.5, 4}
```

Double every number in a text

```mathematica
In[4]:= StringReplace["3 eggs, 10 apples", n : NumberString :> ToString[2 ToExpression[n]]]
Out[4]= "6 eggs, 20 apples"
```

Read names and values

```mathematica
In[5]:= StringCases["T=21C P=1013hPa", k_ ~~ "=" ~~ v : NumberString :> (k -> ToExpression[v])]
Out[5]= {"T" -> 21, "P" -> 1013}
```

An exponent is not part of the pattern

```mathematica
In[6]:= StringCases["6.02e23", NumberString]
Out[6]= {"6.02", "23"}
```

A minus sign before a digit is taken as a sign

```mathematica
In[7]:= StringCases["10-3", NumberString]
Out[7]= {"10", "-3"}
```

## Implementation notes

**What it is.** An inert, `Protected` symbol, registered by `register_inert` in
`src/strings/regex/regex_init.c`. It has no value and no builtin.

**Who reads it.** `sp_emit`, the translator from string patterns to PCRE2 source that the
string functions share, writes it as `[+-]?(?:\d+\.?\d*|\.\d+)`: an optional sign, then either
digits with an optional point and more digits, or a point and digits.

**Limits.** The quantifiers are greedy, also inside `Shortest`. Nothing is checked about the
characters around the match, so the number in `"a12"` is found, and `"1.2.3"` gives `"1.2"` and
`".3"`. Patterns are compiled for Unicode character properties, so `\d` accepts decimal digits
of other scripts.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/string_pattern.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/string_pattern.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`NumberString` matches an optional `+` or `-`, then digits with an optional decimal point, or a
point followed by digits. It matches text, so apply `ToExpression` to get a number.

It does not know exponents, thousands separators, fractions or other bases. To accept
numbers like `6.02e23` write
`NumberString ~~ ((("e" | "E") ~~ ("+" | "-" | "") ~~ DigitCharacter ..) | "")`.
