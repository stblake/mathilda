# TemplateObject

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TemplateObject[{part, ...}, opts]`**

a template: literal strings, TemplateSlot\[...\] and TemplateExpression\[...\] parts, filled by TemplateObject\[...\]\[args...\] or TemplateApply.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

StringTemplate makes one

```mathematica
In[1]:= t = StringTemplate["Hi `1`!"]
Out[1]= TemplateObject[{"Hi ", TemplateSlot[1], "!"}, CombinerFunction -> StringJoin, InsertionFunction -> TextString, MetaInformation -> <||>]
```

Applied to arguments it gives the filled text

```mathematica
In[2]:= t["Ann"]
Out[2]= "Hi Ann!"
```

The parts: strings and slots

```mathematica
In[3]:= First[t]
Out[3]= {"Hi ", TemplateSlot[1], "!"}
```

Find the slots a template needs

```mathematica
In[4]:= Cases[StringTemplate["`a` and `b` <* #c *>"], TemplateSlot[s_] :> s, Infinity]
Out[4]= {"a", "b", "c"}
```

Build one from parts

```mathematica
In[5]:= TemplateObject[{"n = ", TemplateSlot[1]}, InsertionFunction -> TextString, CombinerFunction -> StringJoin][42]
Out[5]= "n = 42"
```

Without options the list of filled parts is returned

```mathematica
In[6]:= TemplateObject[{f, TemplateSlot[1], TemplateSlot[1]^2}][5]
Out[6]= {f, 5, TemplateSlot[1]^2}
```

A computed part

```mathematica
In[7]:= TemplateObject[{TemplateSlot["x"], TemplateExpression[TemplateSlot["x"]^2]}][<|"x" -> 4|>]
Out[7]= {4, 16}
```

The pieces need not be text

```mathematica
In[8]:= TemplateObject[{TemplateSlot[1], TemplateSlot[2]}, CombinerFunction -> Apply[Plus]][3, 4]
Out[8]= 7
```

## Implementation notes

**Algorithm.** `TemplateObject` is an inert, `Protected` head. When an expression of the form
`TemplateObject[...][args]` is evaluated, the evaluator (`src/eval.c`) recognises the head and calls
`stringtemplate_apply`, which hands over to `st_fill`.

`st_fill` needs a `List` as the first element and goes through it once. A `TemplateSlot` is replaced
by the argument found by `st_slot_value`: for an integer `n` the n-th argument, for a string the
value at that key when the first argument is an association. A `TemplateExpression` is evaluated
after its slots have been replaced. Both results go through the `InsertionFunction`, if there is
one. Every other part is copied. The list is then given to the `CombinerFunction`, if there is
one, and is the result otherwise.

**Data structures.** An ordinary expression: the list of parts and the option rules.

**Complexity / limits.** Linear in the number of parts, apart from the evaluations. Only slots that
are direct elements of the list are filled. If the first element is not a list the application
stays unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [StringTemplate](../../string-operations/StringTemplate/), [TemplateApply](../../string-operations/TemplateApply/), [TemplateSlot](../../string-operations/TemplateSlot/), [TemplateExpression](../../string-operations/TemplateExpression/), [HoldAll](../../expression-information/HoldAll/), [InsertionFunction](../../string-operations/InsertionFunction/), [TextString](../../string-operations/TextString/), [CombinerFunction](../../string-operations/CombinerFunction/)

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`TemplateObject[{part, ...}, options]` is a template in its parsed form. The parts are

- `TemplateSlot[n]` or `TemplateSlot["name"]`, replaced by an argument;
- `TemplateExpression[expr]`, evaluated with the arguments put in;
- anything else, which is copied as it is. A slot deeper inside such a part is not filled; use
  `TemplateExpression` for that.

The options are `InsertionFunction` and `CombinerFunction`; a template from `StringTemplate` always
has both. In one you build yourself they have no defaults: without them the values are inserted
unchanged and the list of parts is the result.
