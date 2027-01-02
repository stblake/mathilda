# DialogProlog

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DialogProlog`**

is an option for Dialog: DialogProlog :\> expr evaluates expr after the dialog's symbols are localized and before its argument.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Options[Dialog, DialogSymbols]
Out[1]= {DialogSymbols -> {}}

In[2]:= SetOptions[Dialog, DialogProlog :> Print["entering a dialog"]]
Out[2]= {DialogProlog :> Print["entering a dialog"], DialogSymbols -> {}}

In[3]:= Attributes[{DialogProlog, DialogSymbols}]
Out[3]= {{Protected}, {Protected}}
```

### Options (1)

```mathematica
In[4]:= SetOptions[Dialog, DialogProlog -> Null]
Out[4]= {DialogProlog -> Null, DialogSymbols -> {}}
```

### Applications (6)

The default does nothing

```mathematica
In[5]:= Options[Dialog, DialogProlog]
Out[5]= {DialogProlog -> Null}
```

A session-wide default prolog

```mathematica
In[6]:= SetOptions[Dialog, DialogProlog :> Print["entering a dialog"]]
Out[6]= {DialogProlog :> Print["entering a dialog"], DialogSymbols -> {}}
```

Back to the default

```mathematica
In[7]:= SetOptions[Dialog, DialogProlog -> Null]
Out[7]= {DialogProlog -> Null, DialogSymbols -> {}}
```

A prolog that records when the dialog opened

```mathematica
In[8]:= Hold[Dialog[DialogProlog :> (start = AbsoluteTime[])]] // FullForm
Out[8]= Hold[Dialog[RuleDelayed[DialogProlog, Set[start, AbsoluteTime[]]]]]
```

```mathematica
In[9]:= Attributes[DialogProlog]
Out[9]= {Protected}

In[10]:= Context[DialogProlog]
Out[10]= "System`"
```

## Implementation notes

**Algorithm.** `DialogProlog` is an inert option name of `Dialog`. `dlg_take_option` records the right-hand side of `DialogProlog -> e` or `DialogProlog :> e` (the first setting in the call wins, then `Options[Dialog]`). `dialog_run` evaluates it once, after the Block frame has localised `$Line`, `$MessageList`, `$Epilog` and the `DialogSymbols`, and before `Dialog`'s first argument. The default `Null` is skipped. A `Throw` or abort out of the prolog leaves `Dialog` before any line is read and propagates to the caller.

**Data structures.** A borrowed pointer to the unevaluated option value. `dialog_init` stores the defaults as `Options[Dialog] = {DialogProlog -> Null, DialogSymbols -> {}}`, so `SetOptions[Dialog, DialogProlog :> ...]` changes the default.

**Complexity / limits.** One evaluation per dialog. Because `Dialog` is `HoldAll`, the rule's right-hand side is not evaluated before the dialog starts, whichever of `->` and `:>` is used; `:>` is the idiomatic form. The symbol is `Protected`.

- Both are `Protected` `System`` symbols. `Options[Dialog]` holds their defaults, and `SetOptions[Dialog, ...]` changes them. In a call, the first setting of an option wins.
- `Dialog` is `HoldAll`, so neither value is evaluated before the dialog starts, whether given with `->` or `:>`.

**Attributes:** `Protected`.

## References

**See also:** [DialogSymbols](../../control-flow/DialogSymbols/), [Dialog](../../control-flow/Dialog/), [Null](../../control-flow/Null/), [Throw](../../control-flow/Throw/), [Block](../../scoping-constructs/Block/), [Protected](../../expression-information/Protected/), [HoldAll](../../expression-information/HoldAll/)

- Source: [`src/dialog.c`](https://github.com/stblake/mathilda/blob/main/src/dialog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- `DialogProlog :> expr` is an option of `Dialog`: `expr` is evaluated once, after `$Line`, `$MessageList`, `$Epilog` and the `DialogSymbols` have been localised and before the dialog's argument. A prolog that assigns a `DialogSymbols` variable therefore sets the local value.
- `Dialog` is `HoldAll`, so the prolog is not evaluated before the dialog starts with either `->` or `:>`. If the same option is given twice, the first setting wins, and `Options[Dialog]` supplies the default (`Null`, which is skipped).
- A `Throw` or abort out of the prolog leaves `Dialog` before it prompts and propagates to the caller.
- Attributes: `Protected`.
- See also: `Dialog`, `DialogSymbols`, `$IgnoreEOF`.
