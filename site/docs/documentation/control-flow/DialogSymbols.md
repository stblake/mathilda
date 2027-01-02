# DialogSymbols

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DialogSymbols`**

is an option for Dialog: DialogSymbols :\> {x, y = y0, ...} gives symbols local values (and optional initial values) within the dialog.

## Examples (9)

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

### Applications (5)

The default: no local symbols

```mathematica
In[5]:= Options[Dialog, DialogSymbols]
Out[5]= {DialogSymbols -> {}}
```

X starts at 10, y starts with no value

```mathematica
In[6]:= Hold[Dialog[x + 1, DialogSymbols :> {x = 10, y}]] // FullForm
Out[6]= Hold[Dialog[Plus[x, 1], RuleDelayed[DialogSymbols, List[Set[x, 10], y]]]]
```

Localise tmp in every dialog

```mathematica
In[7]:= SetOptions[Dialog, DialogSymbols :> {tmp}]
Out[7]= {DialogProlog -> Null, DialogSymbols :> {tmp}}
```

Back to the default

```mathematica
In[8]:= SetOptions[Dialog, DialogSymbols -> {}]
Out[8]= {DialogProlog -> Null, DialogSymbols -> {}}
```

```mathematica
In[9]:= Attributes[DialogSymbols]
Out[9]= {Protected}
```

## Implementation notes

**Algorithm.** `DialogSymbols` is an inert option name of `Dialog`. Its value must be a `List` of symbols and `sym = value` assignments, each symbol at most once. `dlg_check_symbols` enforces this and emits `Dialog::lvlist`, `Dialog::lvsym` or `Dialog::dup` otherwise, which leaves the `Dialog` call unevaluated. `dialog_run` appends the entries to the Block specification after `$Line`, `$MessageList` and `$Epilog`, and opens it with `mth_block_enter`. The symbols therefore get `Block` semantics: their global values are hidden for the dialog, the `sym = value` entries start at `value`, and `mth_block_leave` restores everything on exit, including when a `TimeConstrained` timeout unwinds through the dialog.

**Data structures.** The entries are borrowed straight into the Block frame's spec array. Symbol names are interned, so the duplicate check compares pointers.

**Complexity / limits.** O(k²) duplicate check for k symbols, which is negligible in practice. The default, `{}`, is stored in `Options[Dialog]`. The symbol is `Protected`.

- Both are `Protected` `System`` symbols. `Options[Dialog]` holds their defaults, and `SetOptions[Dialog, ...]` changes them. In a call, the first setting of an option wins.
- `Dialog` is `HoldAll`, so neither value is evaluated before the dialog starts, whether given with `->` or `:>`.

**Attributes:** `Protected`.

## References

**See also:** [DialogProlog](../../control-flow/DialogProlog/), [Dialog](../../control-flow/Dialog/), [Null](../../control-flow/Null/), [Throw](../../control-flow/Throw/), [Block](../../scoping-constructs/Block/), [Protected](../../expression-information/Protected/), [HoldAll](../../expression-information/HoldAll/)

- Source: [`src/dialog.c`](https://github.com/stblake/mathilda/blob/main/src/dialog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- `DialogSymbols :> {x, y = y0, ...}` is an option of `Dialog`. The listed symbols get `Block`-style local values for the dialog (`y` starting at `y0`), and their outer values come back on exit, including when a `TimeConstrained` timeout unwinds through the dialog.
- The value must be a list of symbols and `sym = value` assignments, each symbol once. Otherwise `Dialog::lvlist` (not a list), `Dialog::lvsym` (a bad entry) or `Dialog::dup` (a repeated symbol) is emitted, and the `Dialog` call stays unevaluated.
- `$Line`, `$MessageList` and `$Epilog` are always localised, whatever this option says.
- Attributes: `Protected`.
- See also: `Dialog`, `DialogProlog`, `Block`.
