# Boxes

Boxes describe the layout of an expression. A string is one token.
A `RowBox` holds an ordered list of tokens or nested boxes. A `FractionBox`
groups its numerator and denominator, and a `SuperscriptBox` groups its base
and exponent. You can inspect these expressions with `FullForm`.

## Constructing boxes

`MakeBoxes[expr, form]` holds its input. `ToBoxes[expr, form]` evaluates it
before formatting. Both default to `StandardForm`. In `TraditionalForm`,
`ToBoxes` also wraps the result in `FormBox` to record the form.
Both functions issue a `boxfmt` message for `InputForm`.

```wl
MakeBoxes[1 + 1]
(* RowBox[{"1", "+", "1"}] *)

ToBoxes[1 + 1]
(* "2" *)

MakeBoxes[(-1)^n]
(* SuperscriptBox[RowBox[{"(", RowBox[{"-", "1"}], ")"}], "n"] *)

ToBoxes[f[x], TraditionalForm]
(* FormBox[RowBox[{"f", "(", "x", ")"}], TraditionalForm] *)
```

A rule for `MakeBoxes`, tagged (`h /: MakeBoxes[h[...], form] := ...`) or
untagged (`MakeBoxes[h[...], form] := ...`), supplies the boxes for a head
even when it occurs inside another expression. Tagged rules and applicable
format rules take precedence over an untagged rule. Call `MakeBoxes` on the arguments to format them in
the same form. See [FormatValues](assignment-and-rules.md#format-formatvalues-makeboxes)
for rule storage and lookup.

```wl
badge /: MakeBoxes[badge[x_], fmt_] := RowBox[{"<", MakeBoxes[x, fmt], ">"}]
MakeBoxes[f[badge[t]]]
(* RowBox[{"f", "[", RowBox[{"<", "t", ">"}], "]"}] *)
```

## Reading boxes

`MakeExpression[boxes, form]` defaults to `StandardForm` and returns the
parsed expression inside `HoldComplete`. `ToExpression[boxes, form]`
evaluates the result. A third argument wraps the expression before evaluation.

```wl
b = RowBox[{"2", "+", "3"}];
MakeExpression[b]
(* HoldComplete[2 + 3] *)

ToExpression[b, StandardForm]
(* 5 *)

ToExpression[b, StandardForm, HoldComplete]
(* HoldComplete[2 + 3] *)
```

`MakeExpression` returns `ErrorBox[ErrorBox[boxes]]` for boxes it cannot
read. `ToExpression` issues `ToExpression::esntx` and returns `$Failed`.
Without a form, `ToExpression[boxes]` reads StandardForm boxes. A string
with `TraditionalForm` is read like a `StandardForm` string.

The reader parses each token separately. Adjacent `"u"` and `"v"` in a row
denote a product, while `"uv"` is a single symbol. Some source expressions
share the same display. For example, reading the square-root box for
`x^(1/2)` gives `HoldComplete[Sqrt[x]]`. A custom display rule does not
automatically define an inverse.

## Grids, rows and styles

`MatrixForm` and `TableForm` are display wrappers. Their boxes read back as
the underlying data. A vector stays one-dimensional. For a ragged matrix,
each row appears as a list in a single column. Higher-dimensional arrays
use nested grids. For vectors and rectangular tables, `TableHeadings`
can supply labels or request automatic numbering. The reader drops
these labels and keeps the data. Use `TableAlignments` and `TableSpacing`
to set alignment and spacing. With `TableDirections -> Row`, a rectangular
table reads back in its displayed, transposed order.

A ragged `Grid` inserts empty cells, which read back as `Null`. `Grid` and
`Column` keep their heads and record their item sizes when read back.

```wl
MakeExpression[MakeBoxes[MatrixForm[{a, b}]]]
(* HoldComplete[{a, b}] *)

MakeExpression[MakeBoxes[TableForm[{{a, b}, {c, d}}, TableDirections -> Row]]]
(* HoldComplete[{{a, c}, {b, d}}] *)

MakeExpression[MakeBoxes[Column[{a, b}]]]
(* HoldComplete[Column[{a, b}, ItemSize -> {Automatic, Automatic}]] *)

MakeBoxes[Row[{x, y}]]
(* TemplateBox[{"x", "y"}, "RowDefault"] *)
```

The grid writer translates common settings for `Alignment`, `Background`,
`Dividers`, `Frame`, `ItemSize`, `ItemStyle` and `Spacings` into grid box
options. `Column[{a, b}, Center]` sets the column alignment. Unrecognized
rules remain on the `GridBox`. The reader restores only recognized settings
and can normalize their values. The span markers `SpanFromLeft`,
`SpanFromAbove` and `SpanFromBoth` survive the round trip.

`Row` accepts an optional separator. A single space displays as a thin
space and reads back as the original separator. An empty row uses a
placeholder.
`Superscript[x, y]` uses a template to distinguish it from a power.
`Invisible[x]` uses a style with `ShowContents -> False`. It reads back
as `Invisible[x]` with `MakeExpression` and as `x` with `ToExpression`.

A `Piecewise` grid keeps the conditions in order and distinguishes a
default value from an explicit `True` condition. In `TraditionalForm`,
the writer omits an exact zero default following two or more branches.

`Style` supports literal directives such as `Bold`, `Italic`, a font size,
`RGBColor`, `Hue`, `CMYKColor`, `Opacity` and `GrayLevel`. Use `ToBoxes` to resolve a named color first.
`MakeExpression` retains styles marked `StripOnInput -> False`.
`ToExpression` removes ordinary style wrappers even when the result is
held. A style inside a `Row` template stays in the row.

```wl
s = MakeBoxes[Style[x, Bold]];
MakeExpression[s]
(* HoldComplete[Style[x, Bold]] *)
ToExpression[s, StandardForm, HoldComplete]
(* HoldComplete[x] *)
```

## Calculus and mathematical notation

Use `MakeBoxes` to display an unevaluated integral, sum, product, limit
or derivative. A definite integral puts its bounds on the integral sign.
For several integration variables, the differentials appear in reverse
order. A factor following a sum needs a visible boundary so that it
stays outside the summand.

```wl
MakeExpression[MakeBoxes[Integrate[f[x], {x, 0, 1}]]]
(* HoldComplete[Integrate[f[x], {x, 0, 1}]] *)

MakeExpression[MakeBoxes[Sum[f[i, j], {i, 1, n}, {j, 1, i}]]]
(* HoldComplete[Sum[f[i, j], {i, 1, n}, {j, 1, i}]] *)
```

The two forms can read back differently. In `StandardForm`, the variables
of a partial derivative appear under the partial derivative sign.
In `TraditionalForm`, the reader takes each differential in the denominator
of the fraction as a separate variable list.

```wl
MakeExpression[MakeBoxes[D[f[x, y], x, y]]]
(* HoldComplete[D[f[x, y], x, y]] *)

MakeExpression[MakeBoxes[D[f[x, y], x, y], TraditionalForm], TraditionalForm]
(* HoldComplete[D[f[x, y], {x}, {y}]] *)
```

The two-argument templates for `Grad`, `Div`, `Curl` and `Laplacian` keep the
variable list with the operator. Other built-in layouts include overmarks
and undermarks, quantifiers, norms, inverses and, in `TraditionalForm`,
determinants, binomial coefficients, Fourier and Laplace transforms and
selected special functions such as `Gamma`, `BesselJ` and `Zeta`.
For a conditional quantifier such as `ForAll[x, x > 0, x < 1]`, the
subscript contains both the variable and its condition. In `TraditionalForm`,
`Log[b, x]^n` puts the base and exponent on the function name, and
`ArcTan[x, y]` keeps both arguments under the inverse tangent notation.

A literal `Quantity` can use a built-in abbreviation for `"Meters"`,
`"Centimeters"`, `"Kilometers"`, `"Seconds"` or `"Kilograms"`.
The reader does not run a template's `InterpretationFunction`.

## Scope

The built-in layouts cover atoms, arithmetic, calls, lists, comparisons,
rules, logical operators, derivatives, factorials, parts, subscripts,
patterns, increments, pure functions and `HoldForm`. Named infix operators
use the parser's character table. Repeated operators can need explicit
parentheses even when their arguments have the same precedence. In
`HoldForm[a+b]^2` the parentheses enclose the entire tagged sum.

`TraditionalForm` can reorder sums and products for display. For example,
`1 + x^2` displays the power before the constant. A rectangular list uses a
parenthesized grid. Ordinary system calls keep square brackets, while
user functions and familiar mathematical functions use parentheses.
Machine numbers use scientific notation when the decimal
exponent is at most −6 or at least 6.

The reader recognizes built-in templates for number domains, `Abs`, `Mod`,
`Subsuperscript`, transposes and conjugation. It keeps unknown named templates
as data. `Put` and `PutAppend` use a held `InterpretationBox` for a non-string
destination. Use `MakeExpression` to inspect such input without writing a
file. `ToExpression` can execute the resulting operation.

General template interpretation, arbitrary styling options and notebook
rendering are outside this interface. Linear box escapes retain their text
input path. `make check-box-operators` compares the layout of every parser
operator, in both forms, with the snapshot in
`tests/data/box_operator_layouts.txt`; `python3 tools/box_operator_checks.py
--nested` reads back every ordered pair of operators.
