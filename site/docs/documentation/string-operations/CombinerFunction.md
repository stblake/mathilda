# CombinerFunction

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`CombinerFunction`**

is a template option: the function applied to the list of filled parts.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The default, StringJoin, makes one string

```mathematica
In[1]:= StringTemplate["a`1`b"]["X"]
Out[1]= "aXb"
```

Keep the list of pieces

```mathematica
In[2]:= StringTemplate["a`1`b", CombinerFunction -> Identity]["X"]
Out[2]= {"a", "X", "b"}
```

Put a separator between them

```mathematica
In[3]:= StringTemplate["`1``2``3`", CombinerFunction -> (StringRiffle[#, ", "] &)]["x", "y", "z"]
Out[3]= "x, y, z"
```

Finish the text

```mathematica
In[4]:= StringTemplate["`first` `last`", CombinerFunction -> (ToUpperCase[StringJoin[#]] &)][<|"first" -> "Ann", "last" -> "Lee"|>]
Out[4]= "ANN LEE"
```

Pieces that are not text

```mathematica
In[5]:= TemplateObject[{TemplateSlot[1], TemplateSlot[2]}, CombinerFunction -> Total][3, 4]
Out[5]= 7
```

## Implementation notes

**What it is.** An option name: an inert, `Protected` symbol. `Options[StringTemplate]` is empty; the
default `StringJoin` is put in by `st_make` when a template string is parsed, and is then visible in
the `TemplateObject`.

**Who reads it.** `st_fill`, the function that fills a template. It builds the list of pieces and
looks for the option in the template. When the value is `StringJoin` and all pieces are strings,
they are joined directly. Otherwise `f[{piece, ...}]` is built and evaluated, and its value is the
result. Without the option the list is the result.

**Limits.** The function gets one argument, the list, and not the pieces as separate arguments.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)

## Notes & additional examples

### Notes

`CombinerFunction` is an option of `StringTemplate` and `TemplateObject`. Its value is a function. It
is applied once, to the list of all pieces after the slots have been filled: the literal texts and
the inserted values, in order.

`StringTemplate` uses `StringJoin` unless told otherwise. In a `TemplateObject` written without the
option there is no combiner, and the list itself is returned. What each value looks like is decided
earlier, by `InsertionFunction`.
