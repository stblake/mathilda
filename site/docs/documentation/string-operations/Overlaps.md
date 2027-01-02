# Overlaps

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Overlaps`**

is an option of string functions such as StringCases, StringCount and StringPosition. Overlaps -\> True also finds matches that share characters with an earlier one.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Without the option the search goes on after each match

```mathematica
In[1]:= StringCases["abababa", "aba"]
Out[1]= {"aba", "aba"}
```

Matches may share characters

```mathematica
In[2]:= StringCases["abababa", "aba", Overlaps -> True]
Out[2]= {"aba", "aba", "aba"}
```

One match, the first found, from each starting point

```mathematica
In[3]:= StringCases["abc", __, Overlaps -> True]
Out[3]= {"abc", "bc", "c"}
```

Every substring that matches

```mathematica
In[4]:= StringCases["abc", __, Overlaps -> All]
Out[4]= {"abc", "ab", "a", "bc", "b", "c"}
```

```mathematica
In[5]:= StringCount["aaaa", "aa", Overlaps -> #] & /@ {False, True}
Out[5]= {2, 3}
```

StringPosition allows overlaps unless told not to

```mathematica
In[6]:= StringPosition["abababa", "aba", Overlaps -> False]
Out[6]= {{1, 3}, {5, 7}}
```

All palindromes inside a word

```mathematica
In[7]:= Select[StringCases["racecar", __, Overlaps -> All], StringLength[#] > 1 && # === StringReverse[#] &]
Out[7]= {"racecar", "aceca", "cec"}
```

## Implementation notes

**What it is.** An option name: an inert, `Protected` symbol registered in
`src/strings/regex/regex_init.c`. `register_scan_options` there sets the defaults, `False` for
`StringCases` and `StringCount` and `True` for `StringPosition`.

**Who reads it.** `builtin_stringcases`, `builtin_stringcount` and `builtin_stringposition` read it
with `regex_match_opt`, which turns the value into one of three modes: `All` into
`REGEX_OV_ALL`, `False` into `REGEX_OV_FALSE`, and anything else into `REGEX_OV_TRUE`. The
shared scanner uses the mode to choose where to look next. For `All` the rules are compiled with
anchors, and each candidate substring is tested as a whole.

**Limits.** `StringReplace`, `StringSplit` and the predicates do not take the option, because
overlapping matches have no meaning for them.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/regex_common.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/regex_common.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`Overlaps` is an option of `StringCases`, `StringCount` and `StringPosition`.

| Value | Meaning |
|---|---|
| `False` | the next search starts where the last match ended |
| `True` | the next search starts one character after the last match began, so each starting point gives at most one match |
| `All` | every matching substring of every length is given |

The default is `False` for `StringCases` and `StringCount` and `True` for `StringPosition`.
`All` tests every pair of start and end points; a string of `n` characters has `n(n + 1)/2`, so
keep the string short.
