# MakeBoxes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MakeBoxes[expr, form]`**

constructs boxes without evaluating expr. The default form is StandardForm. TraditionalForm is also supported. s /: MakeBoxes\[..., form\] := boxes defines a formatting rule for s.

## Examples (8)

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

### Applications (5)

A tagged box rule is used when MakeBoxes is called

```mathematica
In[4]:= h /: MakeBoxes[h[x_], StandardForm] := RowBox[{"h", x}]; MakeBoxes[h[1], StandardForm]
Out[4]= RowBox[{"h", 1}]
```

The rule is kept among the display rules of h

```mathematica
In[5]:= FormatValues[h]
Out[5]= {HoldPattern[MakeBoxes[h[x_], StandardForm]] :> RowBox[{"h", x}]}
```

There is no box typesetting, so the REPL output is not rendered through the box rule

```mathematica
In[6]:= h[1]
Out[6]= h[1]
```

Without a box rule the call stays unevaluated

```mathematica
In[7]:= MakeBoxes[q[1], StandardForm]
Out[7]= RowBox[{"q", "[", "1", "]"}]
```

The argument is held completely

```mathematica
In[8]:= Attributes[MakeBoxes]
Out[8]= {HoldAllComplete}
```

## Options & behaviour

- A delayed `Format[lhs] := rhs /; test` applies only when the test is `True` (audit Format#1). A tagged `h /: MakeBoxes[h[x_], fmt_] := boxes` is used by `MakeBoxes` (audit MakeBoxes#1).

## Implementation notes

**Algorithm.** `builtin_makeboxes` (in `print.c`) handles `MakeBoxes[e, form]` when any format rule exists. It finds the innermost symbol head of `e`, walks that symbol's `FormatValues`, keeps only rules whose pattern is a `MakeBoxes[...]` and whose right-hand side is not a `Format[...]` wrapper (those are the printer's own pairs from a `Format` assignment), and returns the first match's bound right-hand side, evaluated if the rule was delayed. Assignments to `MakeBoxes[lhs, form]` are routed by `is_format_target` in `eval.c`; a tagged `s /: MakeBoxes[...] := boxes` lands in `s`'s `FormatValues`.

**Data structures.** The same `Rule` chain as `FormatValues`, matched with a fresh `MatchEnv` per rule.

**Complexity / limits.** There is no box typesetting: the boxes a rule returns are ordinary expressions, never rendered. Without a matching box rule the call is left unevaluated.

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
- [MakeBoxes and ToBoxes](../boxes/index.md) use matching formatting rules when
  constructing a box tree, including rules for nested arguments.
- `Format` is `Protected`, `FormatValues` is `HoldAll`/`Protected`, and
  `MakeBoxes` is `HoldAllComplete` (a `System` symbol). An untagged
  `MakeBoxes[...] := ...` is a DownValue of `MakeBoxes`. Assigning a format to
  a `Protected` symbol gives `SetDelayed::write`.

**Attributes:** `HoldAllComplete`.

## References

**See also:** [Format](../../assignment-and-rules/Format/), [FormatValues](../../assignment-and-rules/FormatValues/), [HoldPattern](../../pattern-matching/HoldPattern/), [ToString](../../expression-information/ToString/), [Hold](../../expression-information/Hold/), [HoldForm](../../expression-information/HoldForm/), [TeXForm](../../expression-information/TeXForm/), [FullForm](../../expression-information/FullForm/)

- Source: [`src/print.c`](https://github.com/stblake/mathilda/blob/main/src/print.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_upvalues.c`](https://github.com/stblake/mathilda/blob/main/tests/test_upvalues.c)

## Notes & additional examples

### Notes

- `MakeBoxes[expr, form]` evaluates through a box rule stored with `tag /: MakeBoxes[...] := boxes` in the tag's `FormatValues`; otherwise it stays unevaluated.
- There is no box typesetting, so box rules are stored and returned by `MakeBoxes` but never used to render output. The `Format[..., form]` pairs a `Format` assignment installs are the printer's and are skipped here.
- An untagged `MakeBoxes[...] := ...` is an ordinary DownValue of `MakeBoxes`.
- Attributes: `HoldAllComplete`.
