# TemplateExpression

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TemplateExpression[expr]`**

in a template, the held expr evaluated with its TemplateSlot parts replaced by the template's arguments.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The text between <* and *> becomes a TemplateExpression

```mathematica
In[1]:= First[StringTemplate["<* #1 + 1 *>"]]
Out[1]= {TemplateExpression[TemplateSlot[1] + 1]}
```

Evaluated when the template is applied

```mathematica
In[2]:= StringTemplate["`1` has <* StringLength[#1] *> letters"]["seven"]
Out[2]= "seven has 5 letters"
```

Until then it is held

```mathematica
In[3]:= TemplateObject[{TemplateExpression[2 + 3]}]
Out[3]= TemplateObject[{TemplateExpression[2 + 3]}]
```

```mathematica
In[4]:= TemplateObject[{TemplateExpression[2 + 3]}][]
Out[4]= {5}
```

Choose the wording

```mathematica
In[5]:= StringTemplate["<* If[#n == 1, \"1 file\", ToString[#n] <> \" files\"] *>"] /@ {<|"n" -> 1|>, <|"n" -> 4|>}
Out[5]= {"1 file", "4 files"}
```

The # of an inner pure function is its own

```mathematica
In[6]:= StringTemplate["<* StringRiffle[Map[#^2 &, {1, 2, 3}], \", \"] *>"][]
Out[6]= "1, 4, 9"
```

```mathematica
In[7]:= Attributes[TemplateExpression]
Out[7]= {HoldAll, Protected}
```

## Implementation notes

**What it is.** An inert head with the attributes `HoldAll` and `Protected`; the hold keeps its
argument unevaluated while the template is stored. `st_parse` creates it from the text between `<*`
and `*>`.

**Who reads it.** `st_fill`, when a template is applied. `st_subst` copies the held expression with
every `TemplateSlot` replaced by its value, and `evaluate` runs on the copy. The result goes through
the `InsertionFunction` of the template. A result with the head `Missing` inserts an empty
string.

**Limits.** A slot without a value is replaced by `Missing["TemplateSlotAbsent", key]`, which then
takes part in the computation. Text between the marks that cannot be parsed is left in the
template as literal text. Outside a template the head does nothing.

**Attributes:** `HoldAll`, `Protected`.

## References

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`TemplateExpression[expr]` is the part of a template that computes something. When the template is
applied, each `TemplateSlot` in `expr` is replaced by its argument, the result is evaluated, and the
value is inserted. In a template string it is written `<* expr *>`, with `#`, `#n` and `#name` for
the arguments.

The values are put in before the evaluation, so a list argument can be used as it is, for example in
`Total[#1]`. Code in a template is run, so do not take templates from a source you do not trust.
