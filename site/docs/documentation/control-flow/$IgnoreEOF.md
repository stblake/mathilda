# $IgnoreEOF

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$IgnoreEOF`**

specifies whether an end-of-file character typed at a terminal is ignored inside a Dialog (True) or ends it (False, the default).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= $IgnoreEOF
Out[1]= False

In[2]:= Block[{$IgnoreEOF = True}, $IgnoreEOF]
Out[2]= True

In[3]:= Attributes[$IgnoreEOF]
Out[3]= {}
```

### Applications (6)

The default

```mathematica
In[4]:= $IgnoreEOF
Out[4]= False
```

A plain Boolean symbol value

```mathematica
In[5]:= Head[$IgnoreEOF]
Out[5]= Symbol
```

It can be scoped

```mathematica
In[6]:= Block[{$IgnoreEOF = True}, $IgnoreEOF]
Out[6]= True
```

The Block restored it

```mathematica
In[7]:= $IgnoreEOF
Out[7]= False
```

Not Protected: it is a user setting

```mathematica
In[8]:= Attributes[$IgnoreEOF]
Out[8]= {}
```

```mathematica
In[9]:= Context[$IgnoreEOF]
Out[9]= "System`"
```

## Implementation notes

**Algorithm.** `$IgnoreEOF` is a plain variable, not a builtin. `dialog_init` gives it the OwnValue `False`. The only reader is `dlg_ignore_eof`, which `dialog_run` calls when its reader returns end of input. The keystroke is ignored, and the dialog prompts again, only when the value is the symbol `True` and the reader is interactive (`g_io.interactive`, a terminal). Any other value, or a non-interactive source, ends the dialog with the value of its last line.

**Data structures.** One OwnValue `Rule` on the `$IgnoreEOF` symbol, read directly with `symtab_get_own_values` (not evaluated).

**Complexity / limits.** O(1) per end-of-input event. It has no effect outside `Dialog`: the top-level REPL's end-of-file handling does not consult it. At the end of a pipe or a `-file` script, the dialog ends whatever its value. It has no attributes, so it can be assigned or `Block`-scoped freely.

- Applies only to a dialog reading from an interactive terminal. At the end of a pipe or a `-file` script the dialog ends anyway, and the top-level REPL does not consult it.
- An ordinary variable with no attributes: only the symbol `True` enables it, and it can be `Block`-scoped.

**Attributes:** none registered.

## References

**See also:** [Dialog](../../control-flow/Dialog/), [Return](../../control-flow/Return/), [True](../../control-flow/True/), [Block](../../scoping-constructs/Block/)

- Source: [`src/dialog.c`](https://github.com/stblake/mathilda/blob/main/src/dialog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- `$IgnoreEOF` controls what an end-of-file character typed at a terminal does inside a `Dialog`. With `False`, the default, it ends the dialog with the value of its last line. With `True`, it is ignored, and the dialog continues until a `Return`.
- It applies only to a dialog reading from an interactive terminal. At the end of a pipe or a `-file` script the dialog ends whatever the value, and the top-level REPL does not consult it.
- Only the symbol `True` enables it; any other value behaves as `False`.
- See also: `Dialog`, `Return`.
