# IgnoreCase

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IgnoreCase`**

is an option of string functions such as StringMatchQ and StringReplace. IgnoreCase -\> True treats lowercase and uppercase letters as the same.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Upper and lower case are treated as equal

```mathematica
In[1]:= StringMatchQ["Hello", "hello", IgnoreCase -> True]
Out[1]= True
```

The text is returned as it was written

```mathematica
In[2]:= StringCases["Cat, cat, CAT", "cat", IgnoreCase -> True]
Out[2]= {"Cat", "cat", "CAT"}
```

The replacement is inserted as given

```mathematica
In[3]:= StringReplace["Red red", "red" -> "blue", IgnoreCase -> True]
Out[3]= "blue blue"
```

```mathematica
In[4]:= StringPosition["Banana BAN", "ban", IgnoreCase -> True]
Out[4]= {{1, 3}, {8, 10}}

In[5]:= StringSplit["1X2x3", "x", IgnoreCase -> True]
Out[5]= {"1", "2", "3"}
```

Find lines without a word in any case

```mathematica
In[6]:= StringFreeQ[{"ERROR: disk", "ok"}, "error", IgnoreCase -> True]
Out[6]= {False, True}
```

Letters outside ASCII are handled too

```mathematica
In[7]:= StringContainsQ["\:00dcBER", "\:00fcber", IgnoreCase -> True]
Out[7]= True
```

Change the default for one function

```mathematica
In[8]:= SetOptions[StringCount, IgnoreCase -> True]; StringCount["aAa", "a"]
Out[8]= 3
```

## Implementation notes

**What it is.** An option name: an inert, `Protected` symbol registered in
`src/strings/regex/regex_init.c`, where each string function also gets its default
`IgnoreCase -> False`.

**Who reads it.** Each string function reads first its registered options and then the rules at
the end of the call, both with `regex_match_opt`. The value `True` sets a flag; any other value
clears it. The flag is passed to the function that compiles the pattern as `REGEX_CASELESS`, and
PCRE2 then compares letters without regard to case by the Unicode case tables. The flag is part
of the key of the compiled-pattern cache.

`builtin_names` in `src/names.c` and `FileNames` in `src/files.c` read the option for themselves.

**Limits.** Folding is one character to one character: a German sharp s does not match `ss`.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/regex/regex_common.c`](https://github.com/stblake/mathilda/blob/main/src/strings/regex/regex_common.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`IgnoreCase` is an option of the string functions that take a pattern. The default is `False`.

| Value | Meaning |
|---|---|
| `False` | `"a"` and `"A"` are different |
| `True` | a letter matches its other case |

`StringMatchQ`, `StringCases`, `StringCount`, `StringPosition`, `StringReplace`,
`StringReplaceList`, `StringDelete`, `StringSplit`, `StringTrim`, `StringContainsQ`,
`StringFreeQ`, `StringStartsQ` and `StringEndsQ` take it. `Names` and `FileNames` have it as
well; for `FileNames` the default is `Automatic`, which ignores case on macOS and Windows.
