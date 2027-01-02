### Worked examples

```mathematica
In[1]:= ToBoxes[PaddedForm[42, 6]]  (* Six places for digits and one for the sign, filled with spaces *)
In[2]:= digits[e_] := Cases[ToBoxes[e], StyleBox[s_String, ___] :> ToExpression[s], Infinity]; digits[PaddedForm[42, 6]]  (* A helper that extracts the formatted text *)
In[3]:= digits[PaddedForm[{1, 22, 333}, 4]]  (* All numbers get the same width, so that columns line up *)
In[4]:= digits[PaddedForm[3.14159, {6, 2}]]  (* Six digits in all, two of them after the point *)
In[5]:= digits[PaddedForm[2.5, {6, 3}]]  (* Zeros are added on the right *)
In[6]:= digits[PaddedForm[{5, -5}, 3]]  (* The sign uses the extra place *)
In[7]:= digits[PaddedForm[1.5 + x, {4, 2}]]  (* Only the numbers in an expression are formatted *)
In[8]:= MakeExpression[ToBoxes[PaddedForm[3.14159, {6, 2}]]]  (* The displayed number keeps its full value *)
In[9]:= NumberForm[2.5, {6, 3}, NumberPadding -> {" ", "0"}]  (* In a text session NumberForm does the same *)
```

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
