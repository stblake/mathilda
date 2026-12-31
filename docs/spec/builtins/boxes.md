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

Spaces around commas, delimiters or infix operators are ignored. A space
between factors denotes a product. An empty call has no arguments, a
missing argument next to a comma is `Null`, and an unfinished operator
still gives an `ErrorBox`. Flat rows can use `[[` and `]]` for parts,
`@` and `//` for function application, and apostrophes for derivatives.
Two apostrophes in one token or two consecutive prime tokens both give
a second derivative. A leading `!` negates a condition. After an operand,
`!` and `!!` denote factorial and double factorial. A trailing `&` wraps
the body of a pure function, including the sum in `# + 1 &`.

In `TraditionalForm`, the grouping of the boxes matters. A function name,
an opening parenthesis, a single argument box and a closing parenthesis
form a call. In a longer flat expression, parentheses group a factor.
Use a nested argument row for a list of arguments, or square brackets
to make a call explicit.

```wl
MakeExpression[RowBox[{"2", "(", "x", "+", "1", ")"}], TraditionalForm]
(* HoldComplete[2 (x + 1)] *)

MakeExpression[RowBox[{"f", "(", RowBox[{"x", "+", "1"}], ")"}], TraditionalForm]
(* HoldComplete[f[x + 1]] *)
```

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

## Display and interpretation

`Interpretation[display, value]` keeps the value held in an
`InterpretationBox`. `MakeBoxes` holds the display too. `ToBoxes` evaluates
the display unless an enclosing hold protects it.

```wl
b = MakeBoxes[Interpretation[1 + 1, 2 + 3]];
MakeExpression[b]                           (* HoldComplete[2 + 3] *)
ToExpression[b, StandardForm, HoldComplete]  (* HoldComplete[2 + 3] *)
ToExpression[b, StandardForm]                (* 5 *)
```

Reading and evaluating are separate operations. Ordinary `ToExpression`
can run the stored expression. Use a holding head for untrusted input.
Constructing a box can itself evaluate arguments, so keep untrusted source
held before construction too.

`RawBoxes` inserts a box tree directly. `DisplayForm` adds a tag.
`Tooltip[x, tip]` displays the first argument and preserves the tip on
input. String tips can acquire a `TooltipStyle` option. The screen renderer
shows the visible content of these wrappers.

The notebook typesets `Subscript`, `Superscript`, `Subsuperscript`,
`Overscript`, `Underscript`, `Underoverscript` and the accents `OverHat`,
`OverTilde`, `OverVector`, `OverDot`, `OverBar` and `UnderBar`. A string in a
script is a label, shown without quotes. It also shows an expression through
your own `MakeBoxes` and `Format` rules, at any depth, using the rules for the
notation on display. Selecting such a part still copies the expression.
A value a rule leaves inside its boxes (not a box itself) is shown in the
built-in notation and is not offered to the rules again, as `ToBoxes` leaves
it: after `MakeBoxes[c, _] := SuperscriptBox[c, 2]`, `c` shows as `c` squared
with a plain `c`, and rules that name their own input or each other show one
step and stop. A rule that returns a value instead of boxes shows that value.
Only a whole number mark in a box string (`` 1.5`20.*^-7 ``) is typeset as a
number; any other string is escaped text. The two notations are separate
renderings, so a display rule for both runs once for each (a rule with a side
effect, `n++`, runs twice per displayed result).
A box tree that is not inside `RawBoxes` or `DisplayForm` is an ordinary
value and is shown as code.

```wl
MakeBoxes[metric[a_, b_], fmt_] :=
  SuperscriptBox["g", RowBox[{MakeBoxes[a, fmt], MakeBoxes[b, fmt]}]]
2 metric[m, n]     (* the notebook shows 2 g with the superscript m n *)
metric[m, n]^2     (* the superscripted g in parentheses, squared *)
```

`NumberForm` and `PaddedForm` retain the underlying number while displaying
rounded digits. Numeric specifications, grouped digits, padding and
scientific notation share the number printer. Formatting callbacks are
outside this subset. For example, reading the boxes for
`NumberForm[1.25, {3, 1}]` recovers 1.25 even though the display says 1.3.

```wl
b = TemplateBox[{"a", "b"}, "pair",
  DisplayFunction -> (RowBox[{"(", #1, ",", #2, ")"}] &),
  InterpretationFunction -> (RowBox[{"pair", "[", #1, ",", #2, "]"}] &)];
MakeExpression[b]  (* HoldComplete[pair[a, b]] *)
```

Unlike a notebook kernel that calls a user template function, Mathilda
only substitutes numbered slots under literal lists and box constructors.
It never executes a template callback to read or display a box. A simple
ASCII symbol tag supplies the head when no interpretation rule is present.
Unsupported functions and non-symbol tags remain template data. Arbitrary
function tags, dynamic content and buttons have no general input handler.
For an unreadable box, `MakeExpression` returns an `ErrorBox`.
`ToExpression` issues `ToExpression::esntx` and returns `$Failed`.

## Preserving an expression

With `KeepExpression -> True`, `ToBoxes` stores the evaluated value and
`MakeBoxes` stores the held input. This Mathilda option defaults to
`False`. Supply the rule after the expression or the form.

```wl
MakeExpression[MakeBoxes[1 + 1, KeepExpression -> True]]  (* HoldComplete[1 + 1] *)
MakeExpression[ToBoxes[1 + 1, StandardForm, KeepExpression -> True]]  (* HoldComplete[2] *)
```

The setting wraps the outer display in a tagged `InterpretationBox`.
A surrounding `FormBox` stays outside the tag. The tag contains a SHA-256
fingerprint of the visible boxes, source and form. It works across sessions
and also catches replacements that affect every occurrence of a string.
The original tree is shared in memory. Serialization adds the source and
a fixed-size fingerprint. Opaque objects without a stable representation
cannot be preserved.

A mismatch discards the stored expression and reads the visible boxes.
Editors should remove the entire preservation wrapper on the first edit,
keeping only the display. Anyone who can edit the boxes can also replace
the fingerprint. Use held input to inspect boxes from elsewhere.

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
`Subsuperscript`, transposes and conjugation. `Put` and `PutAppend` use a held `InterpretationBox` for a non-string
destination. Use `MakeExpression` to inspect such input without writing a
file. `ToExpression` can execute the resulting operation.

General template interpretation and arbitrary styling options are outside
this interface. Linear box escapes retain their text
input path. `make check-box-operators` compares the layout of every parser
operator, in both forms, with the snapshot in
`tests/data/box_operator_layouts.txt`; `python3 tools/box_operator_checks.py
--nested` reads back every ordered pair of operators.

See [Declaring notation](notation.md) for reversible box patterns,
typed input and declared grids.
