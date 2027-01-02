# Quiet

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Quiet[expr]`**

evaluates expr with messages suppressed and returns its value.

**`Quiet[expr, {s1::t1, ...}]`**

suppresses only the named messages (General::t names t under every head; All and None also work). A suppressed message is not seen by a Check outside the Quiet, so Check\[Quiet\[1/0\]; 5, 7\] is 5.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Quiet[1/0]
Out[1]= ComplexInfinity

In[2]:= Quiet[Log[0]]
Out[2]= -Infinity
```

### Applications (11)

The value is unchanged; the message Power::infy is not shown

```mathematica
In[3]:= Quiet[1/0]
Out[3]= ComplexInfinity
```

All messages of the evaluation are silenced

```mathematica
In[4]:= Quiet[{1/0, Log[0]}]
Out[4]= {ComplexInfinity, -Infinity}
```

Only the named message

```mathematica
In[5]:= Quiet[1/0, Power::infy]
Out[5]= ComplexInfinity
```

Or a list of names

```mathematica
In[6]:= Quiet[1/0, {Power::infy, Power::indet}]
Out[6]= ComplexInfinity
```

With General the tag is silenced for every function

```mathematica
In[7]:= Quiet[1/0, General::infy]
Out[7]= ComplexInfinity
```

A Check inside still notices the message

```mathematica
In[8]:= Quiet[Check[1/0, "caught"]]
Out[8]= "caught"
```

A Check outside does not

```mathematica
In[9]:= Check[Quiet[1/0]; "fine", "caught"]
Out[9]= "fine"
```

Here another message was silenced, so Check sees this one

```mathematica
In[10]:= Check[Quiet[1/0, Sin::argx]; "fine", "caught"]
Out[10]= "caught"
```

The usual combination: a failure value and no output

```mathematica
In[11]:= safeDiv[a_, b_] := Quiet[Check[a/b, $Failed]]; {safeDiv[6, 3], safeDiv[1, 0]}
Out[11]= {2, $Failed}
```

Without messages it has no effect

```mathematica
In[12]:= Quiet[x + 1]
Out[12]= 1 + x
```

The argument must be held until the messages are switched off

```mathematica
In[13]:= Attributes[Quiet]
Out[13]= {HoldAll, Protected}
```

## Options & behaviour

**Wave 5 G8.** A spec that is not `All`, `None`, a message name, a message group (a string) or a list of names is `Quiet::anmlist` (`Quiet[1/0, Power]`), and the call stays unevaluated.

## Implementation notes

**Algorithm.** `builtin_quiet` reads the second argument first. It accepts `All`, `None`, a message name `f::tag`, a name `General::tag` that stands for that tag under every head, the name of a message group as a string, or a list of these; anything else issues `Quiet::anmlist`. Then it pushes a frame with this specification on the stack of active `Quiet` frames (`quiet_push`), evaluates the held expression, and pops the frame. A `Throw` or `Abort` is passed on after the frame has been removed.

Every message goes through the function `mth_message_v`. It asks `quiet_cover_index` for a frame whose specification covers the message. If there is one the text is not printed.

`Check` and `Quiet` are nested by position: a silenced message is recorded only for the `Check` calls inside the frame that silenced it. So `Quiet[Check[...]]` detects the message, and `Check[Quiet[...]]` does not.

**Data structures.** A stack of frames, each with a pointer to its specification. `TimeConstrained` saves the height of the stack and restores it when a timeout leaves the region.

**Complexity / limits.** O(1) per call, plus a scan of the active frames for each message issued. Attributes: `HoldAll`, `Protected`.

- `HoldAll`, so the argument is evaluated under the suppression, not before it. The `spec` is read as written: a symbol whose value is a list of messages names nothing, as in the reference.
- A suppressed message is hidden from every `Check` *outside* the `Quiet`, and seen by a `Check` *inside* it: `Check[Quiet[1/0]; 5, 7]` is `5`, while `Quiet[Check[1/0; 5, 7]]` is `7`. It is not added to `$MessageList`.
- `Quiet[expr, moff, mon]`: the third argument (messages to switch back on) is ignored.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [All](../../expression-information/All/), [None](../../expression-information/None/), [HoldAll](../../expression-information/HoldAll/), [Check](../../control-flow/Check/), [$MessageList](../../control-flow/$MessageList/)

- Source: [`src/message.c`](https://github.com/stblake/mathilda/blob/main/src/message.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_alg_curves_nf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_nf.c)

## Notes & additional examples

### Notes

- `Quiet[expr]` and `Quiet[expr, All]` evaluate `expr` with all messages silenced. `Quiet[expr, spec]` silences `f::tag`, `General::tag` or a list of such names, and `Quiet[expr, None]` silences nothing.
- A specification that is none of these issues `Quiet::anmlist` and the call stays unevaluated.
- Text written by `Print` is not a message and still appears.
- The effect ends with the evaluation, also when it is left by `Throw` or `Abort`.
- Attributes: `HoldAll`, `Protected`.
