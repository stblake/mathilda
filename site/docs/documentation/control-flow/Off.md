# Off

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Off[sym::tag]`**

switches off the message sym::tag, so it is neither printed nor seen by Check.

**`Off[General::tag]`**

switches tag off for every symbol; Off\[sym\] every message of sym;

**`Off[s1, s2, ...]`**

several at once.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Off[f::m]; Check[Message[f::m, 1, 2]; ok, caught]
Out[1]= ok
```

### Applications (7)

While on, Check sees the message

```mathematica
In[2]:= f::m = "message `1`"; Check[Message[f::m, 1]; ok, caught]
Out[2]= caught
```

Switched off, it is neither printed nor seen by Check

```mathematica
In[3]:= Off[f::m]; Check[Message[f::m, 1]; ok, caught]
Out[3]= ok
```

Works for builtin messages too

```mathematica
In[4]:= Off[Power::infy]; Check[1/0, caught]
Out[4]= ComplexInfinity
```

General::tag switches tag off for every symbol

```mathematica
In[5]:= On[Power::infy]; Off[General::infy]; Check[1/0, caught]
Out[5]= ComplexInfinity
```

A bare symbol switches off all of its messages

```mathematica
In[6]:= On[General::infy]; g::a = "a"; g::b = "b"; Off[g]; Check[Message[g::a]; Message[g::b]; ok, caught]
Out[6]= ok
```

A list of specs

```mathematica
In[7]:= On[g]; Off[{f::m, g::a}]; {Check[Message[f::m, 2]; 1, 0], Check[Message[g::a]; 1, 0]}
Out[7]= {1, 1}
```

Message groups are not supported: Off::mgre

```mathematica
In[8]:= Check[Off["Global`*"], "unsupported"]
Out[8]= "unsupported"
```

## Options & behaviour

**Wave 5 G8.** Besides `Off`, a message is switched off automatically after its third printing in one calculation (`General::stop`, see `Message`).

## Implementation notes

**Algorithm.** `builtin_off` (`HoldAll`) walks its arguments with `off_on_spec`. A message name `s::t` adds the key `"s::t"` to the switched-off set (`off_set`). A bare symbol `s` adds `"s::*"`, which switches off every message of `s`. A `List` recurses into its elements. Anything else, such as a message-group string, is `Off::mgre`. The result is `Null`. The message funnel consults the set with `mth_msg_is_off`, which tries `head::tag`, then `General::tag`, then `head::*`. A match returns before the message is printed, noted for `Check`, or appended to `$MessageList`, so for the rest of the session the message behaves as if it were never generated.

**Data structures.** A flat, growable array of `"head::tag"` C strings. It is usually empty, and the funnel skips the scan entirely when it is.

**Complexity / limits.** The check is O(k) string comparisons for k switched-off keys, and nothing at all when k is 0. The setting is session-wide, unlike `Quiet`, which covers one evaluation. `Off[General::tag]` covers `tag` under every head. Message groups (``"Global`*"``, named groups) are not supported. `Off[General::stop]` also lifts the three-printings-per-calculation limit.

- `HoldAll`, `Protected`. Both return `Null`.
- A message-group string such as `Off["Global`*"]` is not supported; it emits
  `Off::mgre` (or `On::mgre`).
- `Off` is session-wide, unlike `Quiet`, which applies only during one
  evaluation.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [On](../../control-flow/On/), [Check](../../control-flow/Check/), [Message](../../control-flow/Message/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [Null](../../control-flow/Null/), [Quiet](../../control-flow/Quiet/)

- Source: [`src/message.c`](https://github.com/stblake/mathilda/blob/main/src/message.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)

## Notes & additional examples

### Notes

- `Off[sym::tag]` switches a message off for the rest of the session. It is not printed, not seen by `Check`, and not added to `$MessageList`. This applies to messages from builtins as well as from `Message`.
- `Off[General::tag]` switches `tag` off under every symbol, and `Off[sym]` switches off every message of `sym`. `Off[s1, s2, ...]` and `Off[{s1, ...}]` take several specs. Message-group strings are not supported (`Off::mgre`).
- `Off` is session-wide, whereas `Quiet` covers a single evaluation. `Off[General::stop]` lifts the limit of three printings of one message per calculation.
- Attributes: `HoldAll`, `Protected`. Returns `Null`.
- See also: `On`, `Quiet`, `Check`, `Message`, `$MessageList`.
