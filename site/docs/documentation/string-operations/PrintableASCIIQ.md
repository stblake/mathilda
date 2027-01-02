# PrintableASCIIQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PrintableASCIIQ[s]`**

gives True if every character of the string s is a printable ASCII character (codes 32 to 126), and False otherwise. Listable.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Letters, punctuation and the space are all printable

```mathematica
In[1]:= PrintableASCIIQ["Hello, world!"]
Out[1]= True
```

A newline is a control character

```mathematica
In[2]:= PrintableASCIIQ["two\nlines"]
Out[2]= False
```

An accented letter is outside ASCII

```mathematica
In[3]:= PrintableASCIIQ["caf\:00e9"]
Out[3]= False
```

Threads over lists

```mathematica
In[4]:= PrintableASCIIQ[{"abc", "a\tb", "x^2 ~ 1"}]
Out[4]= {True, False, True}
```

An empty string has no character that fails

```mathematica
In[5]:= PrintableASCIIQ[""]
Out[5]= True
```

False for anything that is not a string

```mathematica
In[6]:= PrintableASCIIQ[42]
Out[6]= False
```

Exactly the codes 32 to 126

```mathematica
In[7]:= Select[Range[0, 127], PrintableASCIIQ[FromCharacterCode[#]] &] === Range[32, 126]
Out[7]= True
```

Find the characters that need attention

```mathematica
In[8]:= Select[Characters["na\:00efve \[Alpha]"], ! PrintableASCIIQ[#] &] // Length
Out[8]= 2
```

## Implementation notes

**Algorithm.** `builtin_printableasciiq` walks the bytes of the string and stops at the first one
below 32 or above 126, which gives `False`. If none is found the answer is `True`. Strings are held
as UTF-8, where every byte of a character outside ASCII is 128 or more, so testing bytes is the
same as testing characters.

**Data structures.** None; the string is read in place and nothing is copied.

**Complexity / limits.** Linear in the length of the string, with an early exit. As a predicate
it always answers: an argument that is not a string, or a wrong number of arguments, gives
`False` rather than an unevaluated call. Attributes `Listable` and `Protected`, so the evaluator
threads it over a list before the function is called, and the result is a list of truth values.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`PrintableASCIIQ["string"]` is `True` when every character has a code from 32, the space, to
126, the tilde. Tabs, newlines and other control characters give `False`, and so does every
character beyond ASCII. Use it to check text before it goes into a file name, a protocol or a
program that only takes plain ASCII.
