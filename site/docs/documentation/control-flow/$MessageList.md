# $MessageList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MessageList`**

is a list of the messages printed during the current input line, each as HoldForm\[sym::tag\].  Messages silenced by Quiet or Off are not listed.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The messages printed during this input

```mathematica
In[1]:= 1/0; $MessageList
Out[1]= {Power::infy}
```

A new input starts with an empty list

```mathematica
In[2]:= $MessageList
Out[2]= {}
```

In the order they were printed

```mathematica
In[3]:= Sqrt[-1, 2]; 1/0; $MessageList
Out[3]= {Sqrt::argx, Power::infy}
```

A message silenced by Quiet is not listed

```mathematica
In[4]:= Quiet[1/0]; $MessageList
Out[4]= {}
```

Nor is one switched off

```mathematica
In[5]:= Off[Power::infy]; 1/0; $MessageList
Out[5]= {}
```

Each entry is HoldForm[sym::tag]

```mathematica
In[6]:= On[Power::infy]; Head[First[(1/0; $MessageList)]]
Out[6]= HoldForm
```

It is an ordinary variable, so Block scopes it

```mathematica
In[7]:= Block[{$MessageList = {}}, 1/0; Length[$MessageList]]
Out[7]= 1
```

## Implementation notes

**Algorithm.** `$MessageList` is an ordinary OwnValue that the message funnel maintains. `mth_message_list_reset` sets it to `{}`. `mth_session_set_line` (`src/dialog.c`) calls it at the start of every input line, which every front end goes through: REPL lines, pipe requests and notebook statements. `Dialog` calls it again for its own local copy. Each message that will actually be shown is appended by `message_list_append` as `HoldForm[MessageName[head, "tag"]]`. The append happens in the funnel after the `Off` check and after the `Quiet` cover test, so a message that is switched off or silenced is never listed. A message past its third printing in one calculation (`General::stop`) is still listed even though it is no longer printed.

**Data structures.** One `List` of `HoldForm[sym::tag]` values on the `$MessageList` symbol. An append rebuilds the list and stores it with `symtab_set_bookkeeping_value`, which does not bump the evaluation clock, so recording a message does not invalidate memoised fixed points.

**Complexity / limits.** An append is O(m) in the length of the current list, which stays small because it is reset at every input. A `-file` script is one input, so the list accumulates over the whole script. Being an ordinary variable, it can be scoped with `Block[{$MessageList = {}}, ...]`.

**Attributes:** none registered.

## References

**See also:** [Quiet](../../control-flow/Quiet/), [Off](../../control-flow/Off/)

- Source: [`src/message.c`](https://github.com/stblake/mathilda/blob/main/src/message.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)

## Notes & additional examples

### Notes

- `$MessageList` lists the messages printed during the current input, each as `HoldForm[sym::tag]`, in order. The REPL and the pipe protocol reset it to `{}` at every new input. A `-file` script is a single input, so the list accumulates over the whole script.
- A message silenced by `Quiet` or switched off by `Off` is not listed. A message suppressed after its third printing in one calculation (`General::stop`) is still listed.
- Inside a `Dialog`, each dialog line has a fresh list, and the outer one is restored on exit.
- See also: `Message`, `Check`, `Quiet`, `Off`, `On`.
