# Format

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Format[expr] := rhs (or Format[expr, form] := rhs) makes expr display as rhs.`**

The rules are FormatValues of expr's symbol; ToString and the REPL apply them, InputForm and FullForm do not.

## Examples (11)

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

### Applications (8)

The display rule applies to the printed result

```mathematica
In[4]:= Format[pt[x_, y_]] := StringForm["<``, ``>", x, y]; pt[1, 2]
Out[4]= <1, 2>
```

It applies inside lists too

```mathematica
In[5]:= {pt[1, 2], pt[a, b]}
Out[5]= {<1, 2>, <a, b>}
```

The underlying expression is unchanged

```mathematica
In[6]:= FullForm[pt[1, 2]]
Out[6]= pt[1, 2]
```

Plain Format rules never apply in InputForm

```mathematica
In[7]:= InputForm[pt[1, 2]]
Out[7]= pt[1, 2]
```

A Row as the display form

```mathematica
In[8]:= Format[ang[t_]] := Row[{t, "°"}]; ang[30]
Out[8]= 30°
```

A delayed rule with a condition applies only where the test is True

```mathematica
In[9]:= Format[sgn[x_]] := "pos" /; x > 0; {sgn[2], sgn[-2]}
Out[9]= {"pos", sgn[-2]}
```

A formatted result is formatted again

```mathematica
In[10]:= Format[z1[x_]] := z2[x]; Format[z2[x_]] := "nine"; z1[1]
Out[10]= "nine"
```

A rule for one form applies only in that form

```mathematica
In[11]:= Format[cc[x_], TeXForm] := x^2; TeXForm[cc[a]]
Out[11]= a^{2}
```

## Options & behaviour

- A delayed `Format[lhs] := rhs /; test` applies only when the test is `True` (audit Format#1). A tagged `h /: MakeBoxes[h[x_], fmt_] := boxes` is used by `MakeBoxes` (audit MakeBoxes#1).

## Implementation notes

**Algorithm.** `Format` has no evaluator of its own. An assignment `Format[lhs] := rhs` or `Format[lhs, form] := rhs` is intercepted in `eval.c` (via `is_format_target`, before the `Protected` guard) and `install_format_rules` stores the rule pair on the tag returned by `format_target_tag`: an untagged `Format[lhs]` stores `MakeBoxes[lhs, FormatType_] :> Format[rhs, FormatType]` plus the plain `lhs :> rhs`; `OutputForm` stores only the plain rule; any other form only the `MakeBoxes` rule. At print time, `format_value_rewrite` in `print.c` walks the subject's `FormatValues`, matches each plain rule's pattern, checks a trailing `/;` guard on delayed rules, evaluates the bound right-hand side, and reformats the result. A rewrite chain that keeps matching stops with `Format::forml`.

**Data structures.** Rules live as a `Rule` linked list in the symbol's `SymbolDef.format_values` (`symtab_add_format_value`). A global `symtab_format_value_count` lets the printer skip the walk entirely when no format rule exists.

**Complexity / limits.** One pattern-match per rule per printed subexpression that has a format-valued head. Rules affect only display (`ToString`, the REPL, and the named form's renderer); evaluation, `FullForm` and plain `InputForm` never see them.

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

**Attributes:** `Protected`.

## References

**See also:** [FormatValues](../../assignment-and-rules/FormatValues/), [MakeBoxes](../../assignment-and-rules/MakeBoxes/), [HoldPattern](../../pattern-matching/HoldPattern/), [ToString](../../expression-information/ToString/), [Hold](../../expression-information/Hold/), [HoldForm](../../expression-information/HoldForm/), [TeXForm](../../expression-information/TeXForm/), [FullForm](../../expression-information/FullForm/)

- Source: [`src/eval.c`](https://github.com/stblake/mathilda/blob/main/src/eval.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_fortran_form.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fortran_form.c)

## Notes & additional examples

### Notes

- `Format[expr] := rhs` and `Format[expr, form] := rhs` store display rules in the `FormatValues` of the symbol `expr` is keyed on; they never change evaluation, and `FullForm` and `InputForm` show the raw expression.
- The REPL output and `ToString` apply plain rules; `Format[lhs, InputForm]` and `Format[lhs, TeXForm]` rules apply only in that form. A rule that keeps producing a match stops with `Format::forml`.
- Formatting a `Protected` symbol gives `SetDelayed::write`. `Clear[s]` removes the rules.
- Attributes: `Protected`.
