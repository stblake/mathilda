# On

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`On[sym::tag]`**

switches the message sym::tag back on.  On\[General::tag\], On\[sym\] and

**`On[s1, s2, ...]`**

undo the matching Off.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Off[f::m]; Check[Message[f::m, 1, 2]; ok, caught]
Out[1]= ok
```

### Applications (6)

Switched off

```mathematica
In[2]:= f::m = "message `1`"; Off[f::m]; Check[Message[f::m, 1]; ok, caught]
Out[2]= ok
```

On undoes the Off

```mathematica
In[3]:= On[f::m]; Check[Message[f::m, 1]; ok, caught]
Out[3]= caught
```

Builtin messages too

```mathematica
In[4]:= Off[Power::infy]; On[Power::infy]; Check[1/0, caught]
Out[4]= caught
```

On only undoes the matching spec: Off[f] still applies

```mathematica
In[5]:= Off[f]; On[f::m]; Check[Message[f::m, 1]; ok, caught]
Out[5]= ok
```

```mathematica
In[6]:= On[f]; Check[Message[f::m, 1]; ok, caught]
Out[6]= caught
```

Several specs at once: both are back on, so each Check catches its message

```mathematica
In[7]:= g::a = "a"; Off[f::m, g::a]; On[f::m, g::a]; {Check[Message[f::m, 2]; 1, 0], Check[Message[g::a]; 1, 0]}
Out[7]= {0, 0}
```

## Options & behaviour

**Wave 5 G8.** Besides `Off`, a message is switched off automatically after its third printing in one calculation (`General::stop`, see `Message`).

## Implementation notes

**Algorithm.** `builtin_on` (`HoldAll`) shares `off_on_spec` with `Off` and calls `off_set` with `on = 1`. That removes the matching key from the switched-off set, swapping the last entry into the hole. `On[s::t]` removes `"s::t"`, `On[s]` removes `"s::*"`, a `List` recurses, and an unsupported spec is `On::mgre`. The result is `Null`.

**Data structures.** The same flat array of `"head::tag"` strings that `Off` fills.

**Complexity / limits.** O(k) for k switched-off keys. `On` undoes only the exact key that `Off` added. `On[f::m]` does not re-enable a message that `Off[f]` or `Off[General::m]` switched off, because those are separate keys, and `On[General::tag]` does not undo an `Off[s::tag]`. Turning on a message that was never off does nothing.

- `HoldAll`, `Protected`. Both return `Null`.
- A message-group string such as `Off["Global`*"]` is not supported; it emits
  `Off::mgre` (or `On::mgre`).
- `Off` is session-wide, unlike `Quiet`, which applies only during one
  evaluation.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Off](../../control-flow/Off/), [Check](../../control-flow/Check/), [Message](../../control-flow/Message/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [Null](../../control-flow/Null/), [Quiet](../../control-flow/Quiet/)

- Source: [`src/message.c`](https://github.com/stblake/mathilda/blob/main/src/message.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)

## Notes & additional examples

### Notes

- `On[spec]` removes exactly the setting a matching `Off[spec]` made. Specs are `sym::tag`, `General::tag`, a bare symbol (all its messages), or a list of these.
- `On` does not override a broader `Off`: after `Off[f]`, `On[f::m]` leaves `f::m` off until `On[f]`, and likewise for `Off[General::m]` and `On[General::m]`.
- Turning on a message that was never off does nothing. Message-group strings are not supported (`On::mgre`).
- Attributes: `HoldAll`, `Protected`. Returns `Null`.
- See also: `Off`, `Quiet`, `Check`, `Message`.
