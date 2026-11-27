# Dialog

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Dialog[]`**

initiates a dialog: a nested sequence of input and output lines.

**`Dialog[expr]`**

initiates a dialog with expr as the current value of %.

<details>
<summary>Notes</summary>

Exit with Return\[expr\] (the value of Dialog) or Return\[\] or an end of input (the value of the last line). Line numbering continues from $Line and reverts on exit. $Line, $MessageList and $Epilog are localized; a local $Epilog is evaluated on exit. $Pre, $Post and the other session hooks apply to dialog lines. Options: DialogSymbols :\> {x, y = y0, ...} localizes symbols; DialogProlog :\> expr is evaluated after localization, before expr. Attributes: HoldAll, Protected.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= x = 1
Out[1]= 1

In[2]:= r = Dialog[x + 1, DialogSymbols :> {x = 10}] Out[3]= 11 In[4]:= x = 5 Out[4]= 5 In[5]:= Return[x^2]
Out[2]= $Failed

In[3]:= {r, x, $Line}
Out[3]= {$Failed, 1, $Line}
```

### Applications (5)

The two options and their defaults

```mathematica
In[4]:= Options[Dialog]
Out[4]= {DialogProlog -> Null, DialogSymbols -> {}}
```

HoldAll: the argument and options are not evaluated before the dialog opens

```mathematica
In[5]:= Attributes[Dialog]
Out[5]= {HoldAll, Protected}
```

The call shape, with a local x starting at 10

```mathematica
In[6]:= Hold[Dialog[x + 1, DialogSymbols :> {x = 10}]] // FullForm
Out[6]= Hold[Dialog[Plus[x, 1], RuleDelayed[DialogSymbols, List[Set[x, 10]]]]]
```

An end of input ends a dialog by default

```mathematica
In[7]:= $IgnoreEOF
Out[7]= False
```

The usage text documents the exit rules

```mathematica
In[8]:= StringQ[Information[Dialog]]
Out[8]= True
```

## Algorithm

dialog.c -- session history ($Line / In[n] / Out[n]) and Dialog[].

Session history ---------------

```text
`%` is not a REPL feature, it is a KERNEL one. The parser turns it into
```

Out[-1] (parse.c) and builtin_out resolves the negative index against $Line, so a front end that evaluates without recording this bookkeeping leaves `%` sitting in its output unevaluated. The notebook did exactly that -- pipe mode evaluated statements and recorded none of them, so `Integrate[x^5 E^x, x]` followed by `% // Factor` printed a literal `Out[-1]`. Every front end, and Dialog's own input loop, goes through the three mth_session_* helpers below, so the history cannot drift between them again.

Dialog ------ Dialog[] / Dialog[expr] opens a nested session inside an evaluation: a sequence of input and output lines, read through the reader the front end installed (mth_dialog_set_io), until the user enters Return[] / Return[x] or an end of input. In order:

```text
  1. localise $Line (to its current value), $MessageList, $Epilog and the
     DialogSymbols -- through the Block frame stack (mth_block_enter), so a
     TimeConstrained unwind through a dialog restores them like a Block's;
  2. evaluate DialogProlog;
  3. evaluate expr, which becomes the first dialog line's Out (the value
     of `%` for the first input);
  4. read, evaluate and print lines, numbered on from the global $Line;
  5. on exit, evaluate the local $Epilog (if one was set), restore, and
     return Return's argument -- or, for Return[] or an end of input, the
     value of the last line (Null if there was none).
```

A dialog input line is a top-level evaluation even though the Dialog call is itself inside one: an uncaught Throw is reported and made inert, Abort[] gives $Aborted, Break[] is Break::nofwd -- none of them leaves the dialog (eval_report_uncaught). Only an input that IS Return[] or Return[x] exits: a Return produced by evaluation (`Return[2] // Identity`, `Return[4];`) is an ordinary value. A trailing `;` suppresses the Out line but not the value: `8;` stores Out[n] = 8, and a following Return[] returns 8.

## Implementation notes

**Algorithm.** `builtin_dialog` (`HoldAll`) separates the positional argument from trailing option rules or lists of rules. More than one positional argument is `Dialog::nonopt`. For each option, the first setting wins, then `Options[Dialog]` fills the gaps; an unknown name is `Dialog::optx`. `dlg_check_symbols` validates `DialogSymbols` (`::lvlist`, `::lvsym`, `::dup`). `dialog_run` then localises `$Line` (at its current value), `$MessageList`, `$Epilog` and the dialog symbols through the Block frame stack (`mth_block_enter`), evaluates `DialogProlog` and then `expr` (whose value becomes the first `Out`), and loops: it reads a line through the reader the front end installed (`mth_dialog_set_io`) and evaluates it as a top level of its own (`dlg_eval_line`, which applies `$PreRead`/`$Pre`/`$Post` and finishes stray sentinels with `eval_report_uncaught`). The loop exits on an input that is literally `Return[]`/`Return[x]`, on `Quit[]`, or at the end of input. On exit it runs the local `$Epilog` and leaves the Block frame (`mth_block_leave`), which restores everything it localised. The value is `x`, or the last line's value, or `Null`.

**Data structures.** An `MthDialogIO` reader/writer pair installed by the front end, a depth counter registered with the TimeConstrained unwind, and an ordinary Block frame for the localised symbols. `In[n]`/`Out[n]` are stored as DownValues through the shared `mth_session_*` helpers.

**Complexity / limits.** Interactive by design. With no reader installed (the NDJSON pipe protocol, an embedding host), the read returns at once as an end of input: the dialog localises, runs `DialogProlog`, evaluates `expr`, runs its `$Epilog` and returns the value of `expr` without printing or prompting. At a terminal, `$IgnoreEOF = True` makes the loop ignore an end-of-file keystroke.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Out](../../expression-information/Out/), [Return](../../control-flow/Return/), [$MessageList](../../control-flow/$MessageList/), [$Epilog](../../control-flow/$Epilog/), [DialogSymbols](../../control-flow/DialogSymbols/), [DialogProlog](../../control-flow/DialogProlog/), [$PreRead](../../control-flow/$PreRead/), [$Pre](../../control-flow/$Pre/)

- Source: [`src/dialog.c`](https://github.com/stblake/mathilda/blob/main/src/dialog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_dialog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dialog.c)

## Notes & additional examples

### Notes

- `Dialog[]` and `Dialog[expr]` open a nested session inside an evaluation, reading lines from the terminal (or from stdin under `-file`). The input `Return[x]` exits with value `x`. `Return[]`, or an end of input, exits with the value of the last line, which is `Null` if no line ran. Only an input that *is* `Return[...]` exits.
- On entry, `$Line`, `$MessageList`, `$Epilog` and the `DialogSymbols` are localised, then `DialogProlog` runs, then `expr` is evaluated and becomes the first `Out`. Numbering continues from `$Line` and reverts on exit. Each dialog line is its own top level, so an uncaught `Throw`, `Abort[]` or `Break[]` does not leave the dialog.
- With no input source (the notebook pipe protocol that runs these examples, or an embedding host), a dialog sees an end of input at once. It localises, runs `DialogProlog`, evaluates `expr` and returns its value without prompting, which is why no example here calls it.
- Messages: `Dialog::nonopt`, `Dialog::optx`, `Dialog::lvlist`, `Dialog::lvsym`, `Dialog::dup`; each leaves the call unevaluated. Attributes: `HoldAll`, `Protected`.
- See also: `DialogSymbols`, `DialogProlog`, `$IgnoreEOF`, `Return`, `Block`.
