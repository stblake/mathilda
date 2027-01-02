# ToBoxes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ToBoxes[expr, form]`**

evaluates expr and constructs boxes. The default is StandardForm. TraditionalForm returns a FormBox.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

A superscript

```mathematica
In[1]:= ToBoxes[x^2]
Out[1]= SuperscriptBox["x", "2"]
```

A fraction with a row of tokens below

```mathematica
In[2]:= ToBoxes[1/(x + 1)]
Out[2]= FractionBox["1", RowBox[{"1", "+", "x"}]]
```

The argument is evaluated; MakeBoxes does not evaluate

```mathematica
In[3]:= ToBoxes[1 + 1]
Out[3]= "2"
```

Rows, roots and function calls

```mathematica
In[4]:= ToBoxes[{Sqrt[y], f[z]}]
Out[4]= RowBox[{"{", RowBox[{SqrtBox["y"], ",", RowBox[{"f", "[", "z", "]"}]}], "}"}]
```

In StandardForm, the default

```mathematica
In[5]:= ToBoxes[Sin[x]^2]
Out[5]= SuperscriptBox[RowBox[{"Sin", "[", "x", "]"}], "2"]
```

In traditional notation, inside a FormBox

```mathematica
In[6]:= ToBoxes[Sin[x]^2, TraditionalForm]
Out[6]= FormBox[RowBox[{SuperscriptBox["sin", "2"], "(", "x", ")"}], TraditionalForm]
```

A string keeps its quotes

```mathematica
In[7]:= ToBoxes["text"]
Out[7]= "\"text\""
```

Boxes can be read back

```mathematica
In[8]:= ToExpression[ToBoxes[(x + 1)/(y - 2)]]
Out[8]= (1 + x)/(-2 + y)
```

Boxes are ordinary expressions

```mathematica
In[9]:= Cases[ToBoxes[a/b + c/d], _FractionBox, Infinity]
Out[9]= {FractionBox["a", "b"], FractionBox["c", "d"]}
```

Format definitions are used

```mathematica
In[10]:= Format[vector[x_]] := OverVector[x]; ToBoxes[vector[p]]
Out[10]= OverscriptBox["p", "⇀"]
```

Store the value with the boxes, so that nothing is lost in reading

```mathematica
In[11]:= MakeExpression[ToBoxes[1. x, KeepExpression -> True]]
Out[11]= HoldComplete[1.0 x]
```

## Implementation notes

**Algorithm.** `builtin_toboxes` calls `layout`, which reads the form and the option `KeepExpression` and starts the recursive function `walk`. For each
node, `walk` first tries the user's `Format` and `MakeBoxes` definitions, then notation rules, and then `function_box`, which has cases for
operators, powers, fractions, roots, integrals, sums, matrices and display wrappers. Atoms become strings. Parentheses are added by
comparing the precedence of a part with that of its parent. In `TraditionalForm` function names and brackets follow mathematical custom,
and the result is wrapped in a `FormBox`.

With `KeepExpression -> True`, `with_original` adds the expression and a SHA-256 fingerprint of both boxes and expression. The reader uses the stored
expression only if the fingerprint still matches.

**Data structures.** Boxes are ordinary expressions.

**Complexity / limits.** About linear in the size of the expression. A wrong form or option value gives a message and the call stays unevaluated.
Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `KeepExpression` | `False` | `True`: the boxes also carry the evaluated expression, and reading them gives exactly that expression as long as the boxes have not been edited; `False`: boxes only |

### Notes

`ToBoxes[expr]` gives the two-dimensional layout of the value of `expr` as an expression made of `RowBox`, `SuperscriptBox`, `FractionBox`, `GridBox` and
similar heads. A notebook uses boxes to display formulas. The second argument is `StandardForm` or `TraditionalForm`; another form gives the message
`ToBoxes::boxfmt`.

Use `MakeBoxes` for boxes of an unevaluated expression and for defining the layout of your own functions, and `MakeExpression` or `ToExpression`
to go from boxes to expressions.
