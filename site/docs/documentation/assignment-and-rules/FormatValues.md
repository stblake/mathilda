# FormatValues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FormatValues[s]`**

gives the list of display rules for s, defined by Format\[...\] := ... or s /: MakeBoxes\[..., form\] := .... FormatValues\[s\] = {...} replaces them.

## Examples (10)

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

### Applications (7)

An untagged Format installs two rules: a MakeBoxes pair and the plain rule the printer uses

```mathematica
In[4]:= Format[pt[x_]] := "P"; FormatValues[pt] // Length
Out[4]= 2
```

The plain rule in action

```mathematica
In[5]:= pt[1]
Out[5]= "P"
```

Assigning an empty list removes every display rule

```mathematica
In[6]:= FormatValues[pt] = {}; pt[1]
Out[6]= pt[1]
```

A tagged MakeBoxes definition is stored here, never in UpValues

```mathematica
In[7]:= h /: MakeBoxes[h[x_], StandardForm] := RowBox[{"h", x}]; FormatValues[h]
Out[7]= {HoldPattern[MakeBoxes[h[x_], StandardForm]] :> RowBox[{"h", x}]}
```

Nothing went to UpValues

```mathematica
In[8]:= UpValues[h]
Out[8]= {}
```

A symbol with no display rules gives an empty list

```mathematica
In[9]:= FormatValues[Plus]
Out[9]= {}
```

A string naming an existing symbol is accepted

```mathematica
In[10]:= FormatValues["h"]
Out[10]= {HoldPattern[MakeBoxes[h[x_], StandardForm]] :> RowBox[{"h", x}]}
```

## Options & behaviour

- A delayed `Format[lhs] := rhs /; test` applies only when the test is `True` (audit Format#1). A tagged `h /: MakeBoxes[h[x_], fmt_] := boxes` is used by `MakeBoxes` (audit MakeBoxes#1).

## Implementation notes

**Algorithm.** `builtin_format_values` reads `symtab_get_format_values(name)` for a symbol (or `symtab_lookup` for a string naming an existing symbol) and hands the rule chain to `rules_to_list`, which builds `HoldPattern[lhs] :> rhs` for each rule through `symtab_rule_display_parts`. The `HoldPattern` and `RuleDelayed` keep the listing inert. Assigning `FormatValues[s] = {...}` replaces the chain.

**Data structures.** The rules are the `SymbolDef.format_values` linked list populated by `install_format_rules` (in `eval.c`) and by tagged `s /: MakeBoxes[...] := ...` assignments.

**Complexity / limits.** O(number of rules). An unknown string leaves the call unevaluated; a symbol without rules gives `{}`.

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

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Format](../../assignment-and-rules/Format/), [MakeBoxes](../../assignment-and-rules/MakeBoxes/), [HoldPattern](../../pattern-matching/HoldPattern/), [ToString](../../expression-information/ToString/), [Hold](../../expression-information/Hold/), [HoldForm](../../expression-information/HoldForm/), [TeXForm](../../expression-information/TeXForm/), [FullForm](../../expression-information/FullForm/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)
- Tests: [`tests/test_upvalues.c`](https://github.com/stblake/mathilda/blob/main/tests/test_upvalues.c)

## Notes & additional examples

### Notes

- `FormatValues[s]` lists the display rules of `s` as `HoldPattern[lhs] :> rhs`. An untagged `Format[lhs] := rhs` stores two: `MakeBoxes[lhs, FormatType_] :> Format[rhs, FormatType]` and the plain `lhs :> rhs` the printer applies.
- `FormatValues[s] = {...}` replaces the list, and `Clear`/`ClearAll` remove it. `s /: MakeBoxes[...] := ...` and `s /: Format[...] := ...` store here, not in `UpValues`.
- The printer applies format rules inside `HoldPattern` too, so a listing whose plain rule matches its own left-hand side (for example a pattern `f[t_]` against `Format[f[t_]] := ...`) shows that left-hand side in its formatted form.
- Attributes: `HoldAll`, `Protected`.
