# StringTemplate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StringTemplate["text"]`**

gives a TemplateObject whose slots are filled when it is applied, StringTemplate\[s\]\[args...\] or TemplateApply\[StringTemplate\[s\], args\]: \`name\` is the value at key "name" of an Association argument, \`n\` the n-th argument, \`\` the next one, and \<\* expr \*\> the value of expr with #, #n and #name standing for those arguments. Options: InsertionFunction (TextString), CombinerFunction (StringJoin).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Numbered slots take the arguments in order

```mathematica
In[1]:= StringTemplate["Dear `1`, you owe `2`."]["Ann", 25]
Out[1]= "Dear Ann, you owe 25."
```

Empty slots take the next argument each time

```mathematica
In[2]:= StringTemplate["`` + `` is ``"][2, 3, 5]
Out[2]= "2 + 3 is 5"
```

Named slots are looked up in an association

```mathematica
In[3]:= t = StringTemplate["`name` lives in `city`."]; t[<|"name" -> "Bo", "city" -> "Oslo"|>]
Out[3]= "Bo lives in Oslo."
```

One template, many records

```mathematica
In[4]:= t /@ {<|"name" -> "Cy", "city" -> "Rome"|>, <|"name" -> "Di", "city" -> "Bern"|>}
Out[4]= {"Cy lives in Rome.", "Di lives in Bern."}
```

A piece between <* and *> is evaluated when the template is used

```mathematica
In[5]:= StringTemplate["`1`! = <* #1! *>"][10]
Out[5]= "10! = 3628800"
```

In it #name stands for a named argument

```mathematica
In[6]:= StringTemplate["Area: <* Pi #r^2 *>"][<|"r" -> 3|>]
Out[6]= "Area: 9 Pi"
```

A slot with no value is left empty

```mathematica
In[7]:= StringTemplate["[`1`][`2`]"]["a"]
Out[7]= "[a][]"
```

Choose how values become text

```mathematica
In[8]:= StringTemplate["x = `1`", InsertionFunction -> (ToString[#, InputForm] &)][{"a", 1/2}]
Out[8]= "x = {\"a\", 1/2}"
```

Choose how the pieces are put together

```mathematica
In[9]:= StringTemplate["`1``2`", CombinerFunction -> (StringRiffle[#, "-"] &)]["a", "b"]
Out[9]= "a-b"
```

The value is a TemplateObject, which shows the parts

```mathematica
In[10]:= StringTemplate["a `1` b"]
Out[10]= TemplateObject[{"a ", TemplateSlot[1], " b"}, CombinerFunction -> StringJoin, InsertionFunction -> TextString, MetaInformation -> <||>]
```

Anything but a string stays as it is

```mathematica
In[11]:= Quiet[StringTemplate[5]]
Out[11]= StringTemplate[5]
```

## Implementation notes

**Algorithm.** `builtin_stringtemplate` needs a string as its first argument and passes it to
`st_make`. `st_parse` walks the text once. At a backquote it looks for the next one: digits
between them make `TemplateSlot[n]`, nothing makes `TemplateSlot[k]` with a running count `k`, and
anything else `TemplateSlot["name"]`. At `<*` it takes the text up to `*>` and parses it with
`parse_expression`. `st_slots_to_template` then replaces each `#`, `#n` and `#name` that is not
inside an inner pure function by a `TemplateSlot`, and the result is kept in a held
`TemplateExpression`. Text that does not fit either form is kept as it stands.

The result is `TemplateObject[{parts}, CombinerFunction -> ..., InsertionFunction -> ...,
MetaInformation -> ...]`, with defaults for the options that are not given. Filling is done when
the object is applied; see `TemplateObject`.

**Data structures.** A growing list of parts and a byte buffer for the literal text.

**Complexity / limits.** Linear in the length of the text, apart from the parsing of the embedded
expressions. Numbers and empty slots can be mixed; an empty slot counts only the empty ones before
it. Options that are not known are dropped without a message. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [TemplateApply](../../string-operations/TemplateApply/), [TemplateObject](../../string-operations/TemplateObject/), [TemplateSlot](../../string-operations/TemplateSlot/), [TemplateExpression](../../string-operations/TemplateExpression/), [HoldAll](../../expression-information/HoldAll/), [InsertionFunction](../../string-operations/InsertionFunction/), [TextString](../../string-operations/TextString/), [CombinerFunction](../../string-operations/CombinerFunction/)

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `InsertionFunction` | `TextString` | the function applied to each inserted value; any function of one argument |
| `CombinerFunction` | `StringJoin` | the function applied to the list of finished pieces |
| `MetaInformation` | empty association | any expression; it is stored in the template and not used |

### Notes

The value is a `TemplateObject`. Apply it to arguments, as above, or use `TemplateApply` with a
list of arguments.

- A slot is written between backquotes: `` `2` ``, `` `name` `` or two backquotes with nothing between.
- Named slots need an association as the first argument.
- A backquote without a partner, or a `<*` without `*>`, is ordinary text.
- The result is a string as long as every inserted value is one.
