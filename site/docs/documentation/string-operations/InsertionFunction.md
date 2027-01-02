# InsertionFunction

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`InsertionFunction`**

is a template option: the function applied to each value inserted.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The default, TextString, writes the value as text

```mathematica
In[1]:= StringTemplate["x = `1`"][1/3]
Out[1]= "x = 1/3"
```

Convert to a decimal number first

```mathematica
In[2]:= StringTemplate["x = `1`", InsertionFunction -> (ToString[N[#]] &)][1/4]
Out[2]= "x = 0.25"
```

Keep the quotes of a string

```mathematica
In[3]:= StringTemplate["say `1`", InsertionFunction -> (ToString[#, InputForm] &)]["hi"]
Out[3]= "say \"hi\""
```

Protect special characters; the literal text is not touched

```mathematica
In[4]:= StringTemplate["<b>`1`</b>", InsertionFunction -> (StringReplace[#, {"&" -> "&amp;", "<" -> "&lt;"}] &)]["a < b & c"]
Out[4]= "<b>a &lt; b &amp; c</b>"
```

Computed values go through it as well

```mathematica
In[5]:= StringTemplate["`1` and <* #1^2 *>", InsertionFunction -> (ToString[#, InputForm] <> "." &)][7]
Out[5]= "7. and 49."
```

## Implementation notes

**What it is.** An option name: an inert, `Protected` symbol. The default `TextString` is put in by
`st_make` when a template string is parsed, and is then visible in the `TemplateObject`.

**Who reads it.** `st_fill` looks for the option in the template and passes it to `st_insert` with
each value. For `TextString` the text is made directly, without a call through the evaluator. For
any other function `f`, `f[value]` is built and evaluated. Without the option the value is used as it
is.

**Limits.** A slot that has no value gives an empty string, and the function is not called for it.
The value of a `TemplateExpression` is evaluated before the function sees it.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`InsertionFunction` is an option of `StringTemplate` and `TemplateObject`. Its value is a function of
one argument. It is applied to each value that fills a slot and to the value of each `<* ... *>`
part, but not to the literal text of the template.

`StringTemplate` uses `TextString` unless told otherwise: a string goes in unchanged, anything else
as it is printed. The function should return a string. If it does not, `StringJoin` cannot join
the pieces and the result stays a `StringJoin` expression. In a `TemplateObject` written without the
option the values are inserted unchanged.
