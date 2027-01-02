# PaddedForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PaddedForm[expr, n]`**

in a notebook, displays the numbers in expr with room for n digits, padded with spaces on the left so that columns line up.

**`PaddedForm[expr, {n, f}]`**

displays exactly f digits after the decimal point.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Six places for digits and one for the sign, filled with spaces

```mathematica
In[1]:= ToBoxes[PaddedForm[42, 6]]
Out[1]= TagBox[InterpretationBox[StyleBox["\"     42\"", ShowStringCharacters -> False], 42, Editable -> False], PaddedForm[#1, 6] &]
```

A helper that extracts the formatted text

```mathematica
In[2]:= digits[e_] := Cases[ToBoxes[e], StyleBox[s_String, ___] :> ToExpression[s], Infinity]; digits[PaddedForm[42, 6]]
Out[2]= {"     42"}
```

All numbers get the same width, so that columns line up

```mathematica
In[3]:= digits[PaddedForm[{1, 22, 333}, 4]]
Out[3]= {"    1", "   22", "  333"}
```

Six digits in all, two of them after the point

```mathematica
In[4]:= digits[PaddedForm[3.14159, {6, 2}]]
Out[4]= {"    3.14"}
```

Zeros are added on the right

```mathematica
In[5]:= digits[PaddedForm[2.5, {6, 3}]]
Out[5]= {"   2.500"}
```

The sign uses the extra place

```mathematica
In[6]:= digits[PaddedForm[{5, -5}, 3]]
Out[6]= {"   5", "  -5"}
```

Only the numbers in an expression are formatted

```mathematica
In[7]:= digits[PaddedForm[1.5 + x, {4, 2}]]
Out[7]= {"  1.50"}
```

The displayed number keeps its full value

```mathematica
In[8]:= MakeExpression[ToBoxes[PaddedForm[3.14159, {6, 2}]]]
Out[8]= HoldComplete[3.14159]
```

In a text session NumberForm does the same

```mathematica
In[9]:= NumberForm[2.5, {6, 3}, NumberPadding -> {" ", "0"}]
Out[9]= 2.500
```

## Implementation notes

**Algorithm.** `PaddedForm` has no function; it stays unevaluated and is interpreted by the box builder. `function_box` in `src/boxes.c` calls `number_form`, which reads the digit counts and the options with
`numberform_box_ctx` in `src/numberform.c`. That function is the one used for `NumberForm`; for `PaddedForm` it adds a padding of spaces on the left and zeros on the right if no padding was
given. Every number inside the expression then goes through `number_box`, which formats the digits with `numberform_box_digits` and stores the original number in an
`InterpretationBox`. One extra place is reserved for the sign. The whole is wrapped in a `TagBox` with the form.

**Limits.** Settings that would call a user function while formatting, such as `NumberFormat`, are not applied in boxes. Counts above 1000000 are refused. The text printer does not
format `PaddedForm`.

**Attributes.** `NHoldRest`, so `N` does not change the digit counts, and `Protected`.

**Attributes:** `NHoldRest`, `Protected`.

## References

- Source: [`src/numberform.c`](https://github.com/stblake/mathilda/blob/main/src/numberform.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Options

`PaddedForm` accepts the options of `NumberForm`, among them:

| option | default | meaning |
|---|---|---|
| `NumberPadding` | spaces left, zeros right | the characters that fill the field, as `{"left", "right"}` |
| `NumberSigns` | `{"-", ""}` | the signs of negative and positive numbers |
| `DigitBlock` | `Infinity` | the number of digits between separators |
| `NumberSeparator` | `{",", " "}` | the separators before and after the point |
| `NumberPoint` | `"."` | the decimal point |

### Notes

`PaddedForm[expr, n]` displays the numbers in `expr` with room for `n` digits; `PaddedForm[expr, {n, f}]` gives exactly `f` digits after the point. It is meant for tables and for output that changes while
you look at it, where the width should stay the same.

It works in notebooks, through boxes. In a text session `PaddedForm[...]` is printed as it is; use `NumberForm` with `NumberPadding` there.
