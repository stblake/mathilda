# TextString

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TextString[expr]`**

gives the plain-text form of expr as a string; a String is returned as is.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A number as text

```mathematica
In[1]:= TextString[1/2]
Out[1]= "1/2"
```

A string is returned unchanged

```mathematica
In[2]:= TextString["already text"]
Out[2]= "already text"
```

Any expression

```mathematica
In[3]:= TextString[x^2 + 3 x]
Out[3]= "3 x + x^2"
```

```mathematica
In[4]:= TextString[{1, 2, 3}]
Out[4]= "{1, 2, 3}"
```

Strings inside an expression keep their quotes

```mathematica
In[5]:= TextString[{"a", "b"}]
Out[5]= "{\"a\", \"b\"}"
```

ToString leaves them out

```mathematica
In[6]:= ToString[{"a", "b"}]
Out[6]= "{a, b}"
```

Count digits

```mathematica
In[7]:= StringLength[TextString[2^64]]
Out[7]= 20
```

Join values of different kinds

```mathematica
In[8]:= StringJoin[Riffle[TextString /@ {1, 2.5, a}, "; "]]
Out[8]= "1; 2.5; a"
```

Templates use it for the values they insert

```mathematica
In[9]:= StringTemplate["Result: `1`"][Sqrt[2]]
Out[9]= "Result: Sqrt[2]"
```

## Implementation notes

**Algorithm.** `builtin_textstring` calls `st_text`. A string is copied as it is. Anything else is
printed into memory by `expr_to_string`, the standard one-line printer that also prints results at
the prompt. Strings inside a larger expression are therefore written with quotes, which is the
difference from `ToString`, whose default is `OutputForm`. Machine reals are shown with the
digits the printer shows, not with all of their digits.

`StringTemplate` uses the same `st_text` for its default `InsertionFunction`, without a call
through the evaluator.

**Data structures.** One string.

**Complexity / limits.** Linear in the size of the printed form. The argument is evaluated first, as
usual. With any other number of arguments the call stays unevaluated. Lists are not threaded
over: the result is one string for the whole list. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`TextString[expr]` gives `expr` as a string, in the one-line form in which it is printed. It takes
exactly one argument and has no options. For control over the form use `ToString`, for example
`ToString[expr, InputForm]` or `ToString[expr, TeXForm]`; for dates use `DateString`.
