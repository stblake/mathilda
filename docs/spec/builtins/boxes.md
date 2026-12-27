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
