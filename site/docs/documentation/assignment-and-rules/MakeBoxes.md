# MakeBoxes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MakeBoxes[expr, form]`**

constructs boxes without evaluating expr. The default form is StandardForm. TraditionalForm is also supported.

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Format[k[x_]] := x + 1; {ToString[k[3]], ToString[k[3], InputForm], k[3] === k[3]}
Out[1]= {"4", "k[3]", True}

In[2]:= Format[q[a_], InputForm] := HoldForm[a qq]; ToString[q[1], InputForm]
Out[2]= "HoldForm[1*qq]"

In[3]:= f /: MakeBoxes[f, TraditionalForm] := "F"; {UpValues[f], FormatValues[f]}
Out[3]= {{}, {HoldPattern[MakeBoxes[f, TraditionalForm]] :> "F"}}
```

### Applications (13)

The layout as nested box expressions; the form is StandardForm

```mathematica
In[4]:= MakeBoxes[x^2 + 1/y]
Out[4]= RowBox[{SuperscriptBox["x", "2"], "+", FractionBox["1", "y"]}]
```

The argument is not evaluated

```mathematica
In[5]:= MakeBoxes[1 + 1]
Out[5]= RowBox[{"1", "+", "1"}]
```

ToBoxes evaluates first

```mathematica
In[6]:= ToBoxes[1 + 1]
Out[6]= "2"
```

```mathematica
In[7]:= MakeBoxes[Sin[x], StandardForm]
Out[7]= RowBox[{"Sin", "[", "x", "]"}]
```

The mathematical notation of the same call

```mathematica
In[8]:= MakeBoxes[Sin[x], TraditionalForm]
Out[8]= RowBox[{"sin", "(", "x", ")"}]
```

The way back, held

```mathematica
In[9]:= MakeExpression[MakeBoxes[x^2 + 1/y]]
Out[9]= HoldComplete[x^2 + 1/y]
```

Boxes show a display, so here the MatrixForm wrapper is lost

```mathematica
In[10]:= MakeExpression[MakeBoxes[MatrixForm[{1, 2}]]]
Out[10]= HoldComplete[{1, 2}]
```

With this option the input itself is stored and comes back

```mathematica
In[11]:= MakeExpression[MakeBoxes[MatrixForm[{1, 2}], KeepExpression -> True]]
Out[11]= HoldComplete[MatrixForm[{1, 2}]]
```

The boxes next to the original expression

```mathematica
In[12]:= First[MakeBoxes[2 + 3, KeepExpression -> True]]
Out[12]= InterpretationBox[RowBox[{"2", "+", "3"}], 2 + 3, AutoDelete -> True]
```

A layout of your own for the head angle

```mathematica
In[13]:= angle /: MakeBoxes[angle[x_], StandardForm] := RowBox[{"<", MakeBoxes[x, StandardForm], ">"}]; MakeBoxes[angle[a]]
Out[13]= RowBox[{"<", "a", ">"}]
```

The rule is used wherever angle occurs

```mathematica
In[14]:= MakeBoxes[f[angle[b]]]
Out[14]= RowBox[{"f", "[", RowBox[{"<", "b", ">"}], "]"}]
```

It is stored with the formatting rules of angle

```mathematica
In[15]:= FormatValues[angle]
Out[15]= {HoldPattern[MakeBoxes[angle[x_], StandardForm]] :> RowBox[{"<", MakeBoxes[x, StandardForm], ">"}]}
```

```mathematica
In[16]:= Attributes[MakeBoxes]
Out[16]= {HoldAllComplete}
```

## Options & behaviour

- A delayed `Format[lhs] := rhs /; test` applies only when the test is `True` (audit Format#1). A tagged `h /: MakeBoxes[h[x_], fmt_] := boxes` is used by `MakeBoxes` (audit MakeBoxes#1).

## Implementation notes

**Algorithm.** `builtin_makeboxes` (`print.c`) calls `boxes_make`, which runs `layout` in `boxes.c`. `layout` splits off a trailing `KeepExpression` rule, or else reads the default from `Options[MakeBoxes]`, and checks that the form is `StandardForm` or `TraditionalForm`. The held expression is then laid out by the recursive function `walk`. At every node it tries, in this order:

1. `user_boxes`: a `MakeBoxes` rule in the `FormatValues` of the head (`print_box_rule`), then a `Format` rule, then a DownValue of `MakeBoxes` itself;
2. a rule declared with `Notation`;
3. the built-in layout: `function_box` for a call, `atom` for a leaf.

The parent's operator and precedence are passed down, and decide where parentheses go.

**Data structures.** The boxes are ordinary expressions. With `KeepExpression -> True`, `with_original` puts them in `TagBox[InterpretationBox[boxes, input, AutoDelete -> True], tag]`, where the tag holds a SHA-256 fingerprint of the boxes, the input and the form. `MakeExpression` uses the stored input only if the fingerprint still fits.

**Complexity / limits.** Linear in the size of the expression, plus the matching of user rules. A chain of `Format` rewrites is cut off at a fixed depth with `Format::forml`. An object without a stable representation cannot be kept and gives `MakeBoxes::boxfmt`. Attribute: `HoldAllComplete`.

- An untagged `Format` is keyed on the symbol of `expr`, or on its innermost
  head; a `HoldPattern` wrapper is looked through (`Format[HoldPattern[f[u_]],
  TraditionalForm] := ...` is keyed on `f`, as in the reference; Rubi's
  `ShowStepFormatting.m` uses it). The stored rules are the reference's:
  `Format[k[x_]] := x + 1` gives `{HoldPattern[MakeBoxes[k[x_], FormatType_]] :>
  Format[x + 1, FormatType], HoldPattern[k[x_]] :> x + 1}`.
  `Format[k[x_], OutputForm] := ...` stores only the plain rule, and other
  forms store only the `MakeBoxes` rule.
- `ToString` (OutputForm) and the REPL's `Out[]` apply the plain rules, inside
  `Hold` and `HoldForm` too, but never inside `HoldPattern`: a held pattern is
  syntax, not a value, so it is shown as written. After
  `Format[ang[t_]] := ToString[t] <> " deg"`, `FormatValues[ang]` lists
  `HoldPattern[ang[t_]] :> ...` (it showed `HoldPattern["t_ deg"]`, the rule
  applied to its own left-hand side), while `ang[30]` still shows `30 deg`. A result is formatted again
  (`Format[a[x_]] := b[x]; Format[b[x_]] := 9` shows `a[1]` as `9`). A rule
  that keeps producing a match stops with `Format::forml`.
- `Format[lhs, InputForm] := rhs` rules apply in InputForm display --
  `ToString[expr, InputForm]` and an `InputForm[...]` in `Out[]` -- and
  `Format[lhs, TeXForm] := rhs` rules in `TeXForm` (which falls back to the
  plain rules). Plain rules never apply inside InputForm. `FullForm`,
  evaluation, and the kernel's own internal printing never see any rule. A
  script's `Print` writes the raw expression.
- `SequenceForm[a, b, ...]` displays its arguments side by side: strings as
  their characters (`ToString[SequenceForm["(", 1, ") dx"]]` is `"(1) dx"`), in
  InputForm with each argument in its input form (`"a"1`), and in `TeXForm`
  with strings as `\text{...}`.
- [MakeBoxes and ToBoxes](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/boxes.md) use matching formatting rules when
  constructing a box tree, including rules for nested arguments. The notebook
  typesets a result through the same `Format` and `MakeBoxes` rules, taking the
  `StandardForm` or `TraditionalForm` ones for the notation it shows.
- `Format` is `Protected`, `FormatValues` is `HoldAll`/`Protected`, and
  `MakeBoxes` is `HoldAllComplete` (a `System` symbol). An untagged
  `MakeBoxes[...] := ...` is a DownValue of `MakeBoxes`. Assigning a format to
  a `Protected` symbol gives `SetDelayed::write`.

**Attributes:** `HoldAllComplete`.

## References

**See also:** [Format](../../assignment-and-rules/Format/), [FormatValues](../../assignment-and-rules/FormatValues/), [HoldPattern](../../pattern-matching/HoldPattern/), [ToString](../../expression-information/ToString/), [Hold](../../expression-information/Hold/), [HoldForm](../../expression-information/HoldForm/), [TeXForm](../../expression-information/TeXForm/), [FullForm](../../expression-information/FullForm/)

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_upvalues.c`](https://github.com/stblake/mathilda/blob/main/tests/test_upvalues.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `KeepExpression` | `False` | `True` wraps the boxes in a tagged `InterpretationBox` that also holds the unevaluated input. `MakeExpression` and `ToExpression` then give back exactly that input, as long as the boxes have not been changed. `False` gives the boxes alone. Any other value issues `MakeBoxes::opttf`. |

The option comes last, after the expression or after the form. `SetOptions[MakeBoxes, KeepExpression -> True]` changes the default.

### Notes

- `MakeBoxes[expr]` uses `StandardForm`. `MakeBoxes[expr, form]` takes `StandardForm` or `TraditionalForm`; another form issues `MakeBoxes::boxfmt` and the call stays unevaluated.
- The result is an ordinary expression made of `RowBox`, `SuperscriptBox`, `FractionBox`, `SqrtBox` and similar heads, with strings as leaves.
- `tag /: MakeBoxes[tag[...], form] := boxes` defines the layout of one head. Inside such a rule, call `MakeBoxes` on the parts, as above. The plain text output of a session does not use these rules.
- The stored input is protected by a fingerprint of the boxes. After an edit of the boxes the fingerprint no longer fits, and the boxes are read instead.
- Attributes: `HoldAllComplete`. See also `ToBoxes`, `MakeExpression`, `Format`.
