# TemplateApply

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TemplateApply[template, args]`**

fills the slots of a template (a TemplateObject or a template string) from args: a List of positional values, or a single value such as an Association.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A template string and a list of arguments

```mathematica
In[1]:= TemplateApply["Hello, `1`!", {"Ann"}]
Out[1]= "Hello, Ann!"
```

An association fills the named slots

```mathematica
In[2]:= TemplateApply["`a` and `b`", <|"a" -> 1, "b" -> 2|>]
Out[2]= "1 and 2"
```

A ready-made template

```mathematica
In[3]:= t = StringTemplate["`1` squared is <* #1^2 *>"]; TemplateApply[t, {12}]
Out[3]= "12 squared is 144"
```

A single value need not be in a list

```mathematica
In[4]:= TemplateApply[t, 12]
Out[4]= "12 squared is 144"
```

The same as applying the template itself

```mathematica
In[5]:= TemplateApply[t, {12}] === t[12]
Out[5]= True
```

Slots without a value are left empty

```mathematica
In[6]:= TemplateApply["`1`, `2`, `3`", {x, y}]
Out[6]= "x, y, "
```

No arguments are needed when there are no slots

```mathematica
In[7]:= TemplateApply["2 + 2 = <* 2 + 2 *>"]
Out[7]= "2 + 2 = 4"
```

Lines made from rows of data

```mathematica
In[8]:= StringRiffle[TemplateApply["`1`: `2`", #] & /@ {{"a", 1}, {"b", 2}}, "\n"]
Out[8]= "a: 1\nb: 2"
```

Wrap a list once more to pass it as one argument

```mathematica
In[9]:= TemplateApply["Sum of `1` is <* Total[#1] *>", {{1, 2, 3}}]
Out[9]= "Sum of {1, 2, 3} is 6"
```

## Implementation notes

**Algorithm.** `builtin_templateapply` accepts a `TemplateObject`, or a string, for which it makes one
with `st_make`. It turns the second argument into an argument vector, the elements of a `List` or
else the value alone, and calls `st_fill`, the function that also runs when a template is applied as
a head.

`st_fill` goes through the parts. A string is copied. For a `TemplateSlot` the value is found by
`st_slot_value` and passed through the `InsertionFunction`; a missing value becomes `""`. In a
`TemplateExpression` the slots are replaced by their values (`st_subst`), the expression is
evaluated, and the result is inserted in the same way. The list of pieces goes to the
`CombinerFunction`. If that is `StringJoin` and all pieces are strings, they are joined directly.

**Data structures.** One array of pieces and a byte buffer for the result.

**Complexity / limits.** Linear in the number of parts and the size of the inserted text, apart
from the evaluations. Arguments after the second are ignored. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [StringTemplate](../../string-operations/StringTemplate/), [TemplateObject](../../string-operations/TemplateObject/), [TemplateSlot](../../string-operations/TemplateSlot/), [TemplateExpression](../../string-operations/TemplateExpression/), [HoldAll](../../expression-information/HoldAll/), [InsertionFunction](../../string-operations/InsertionFunction/), [TextString](../../string-operations/TextString/), [CombinerFunction](../../string-operations/CombinerFunction/)

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`TemplateApply[template, args]` fills the slots of a template and returns the result, normally a
string. The template is a `TemplateObject`, as made by `StringTemplate`, or a string, which is turned
into one with the default options.

A list as the second argument is spread over the slots `1`, `2`, and so on. Anything else, an
association included, is the single first argument. Named slots read the association; when the
association comes in a list, it must be the first element.

Any other first argument leaves the call unevaluated.
