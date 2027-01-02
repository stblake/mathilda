# String

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`String`**

is the head of string objects. As a type specification in Read and ReadList it reads a line, up to a newline.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

String is the head of every string

```mathematica
In[1]:= Head["abc"]
Out[1]= String
```

And _String the pattern for one

```mathematica
In[2]:= {MatchQ["abc", _String], MatchQ[abc, _String]}
Out[2]= {True, False}
```

Pick out the strings

```mathematica
In[3]:= Cases[{1, "two", three, "four"}, _String]
Out[3]= {"two", "four"}
```

Define a function for strings only

```mathematica
In[4]:= greet[name_String] := "Hello, " <> name; {greet["Ann"], greet[5]}
Out[4]= {"Hello, Ann", greet[5]}
```

StringQ makes the same test

```mathematica
In[5]:= StringQ["abc"] === (Head["abc"] === String)
Out[5]= True
```

In Read it means: read one line

```mathematica
In[6]:= Export["/tmp/mathilda_string.txt", "first line\nsecond line"]; Read["/tmp/mathilda_string.txt", String]
Out[6]= "first line"
```

All lines of a file

```mathematica
In[7]:= Close["/tmp/mathilda_string.txt"]; ReadList["/tmp/mathilda_string.txt", String]
Out[7]= {"first line", "second line"}
```

The word itself is an ordinary symbol

```mathematica
In[8]:= Head[String]
Out[8]= Symbol
```

A string has no parts, so String["abc"] is not how one is built

```mathematica
In[9]:= AtomQ["abc"]
Out[9]= True
```

## Implementation notes

**What it is.** An inert, `Protected` symbol with two uses. It has no builtin.

**As a head.** A string is a leaf of type `EXPR_STRING` with its text in UTF-8, not a function
expression with the head `String`. `Head` reports the symbol for such a leaf. The pattern matcher
compares the head of a blank directly with the type of the leaf (`src/match.c`), so `_String` does
not need to build anything.

**As a read type.** `type_from_symbol` in `src/io/read.c` maps the symbol to `RT_STRING`, which
reads from the present position to the next newline. `Read` returns one such line and
`ReadList` all of them. Unlike `Record`, the type ignores the option `RecordSeparators`.

**Limits.** The symbol computes nothing. `String[...]` with arguments stays as it is and is not a
string.

**Attributes:** `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`String` is the head of string objects. It is used in patterns (`_String`, `s_String`) and in
tests. A string is an atom: `Length["abc"]` is 0, and the characters are reached with
`Characters`, `StringTake` or `StringPart`. To turn an expression into a string use `ToString`.

As a type in `Read` and `ReadList`, `String` reads the rest of the current line, without its
newline.
