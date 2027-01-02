# TemplateSlot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TemplateSlot[n]`**

or TemplateSlot\["name"\] in a template, the n-th argument or the value at key "name".

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

What the slots of a template string become

```mathematica
In[1]:= First[StringTemplate["`1` and `name`"]]
Out[1]= {TemplateSlot[1], " and ", TemplateSlot["name"]}
```

Empty slots are numbered in order

```mathematica
In[2]:= First[StringTemplate["`` then ``"]]
Out[2]= {TemplateSlot[1], " then ", TemplateSlot[2]}
```

A number picks an argument

```mathematica
In[3]:= TemplateObject[{TemplateSlot[2], TemplateSlot[1]}][a, b]
Out[3]= {b, a}
```

A string picks a value from an association

```mathematica
In[4]:= TemplateObject[{TemplateSlot["x"]}][<|"x" -> 10|>]
Out[4]= {10}
```

A slot with no value gives an empty string

```mathematica
In[5]:= TemplateObject[{TemplateSlot[1], TemplateSlot[3]}][a]
Out[5]= {a, ""}
```

Inside a computed part

```mathematica
In[6]:= TemplateApply[TemplateObject[{TemplateExpression[TemplateSlot[1] + TemplateSlot[2]]}], {3, 4}]
Out[6]= {7}
```

## Implementation notes

**What it is.** An inert, `Protected` head. `st_parse` creates it from the backquoted slots of a
template string, and `st_slots_to_template` from `#`, `#n` and `#name` inside `<* ... *>`.

**Who reads it.** `st_fill` and `st_subst`, both through `st_slot_value`. A key that is an integer
from 1 to the number of arguments gives that argument. A string key is looked up with
`assoc_lookup_value` in the first argument when that is an association. Anything else has no value.

**Missing values.** As a part of a template a slot without a value gives `""`. Inside a
`TemplateExpression` it is replaced by `Missing["TemplateSlotAbsent", key]`; if the whole expression
then evaluates to a `Missing` object, that part is `""` too.

**Attributes:** `Protected`.

## References

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`TemplateSlot` marks a place in a template that is filled when the template is applied.
`TemplateSlot[n]` is the n-th argument, `TemplateSlot["name"]` the value at the key `"name"` of the
first argument, which must be an association. In a template string the same slots are written
between backquotes, and inside `<* ... *>` as `#n` and `#name`.

Outside a template the expression stays as it is.
