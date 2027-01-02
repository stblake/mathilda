# Message

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Message[sym::tag, e1, e2, ...]`**

prints the message sym::tag as "sym::tag: text", with the slots \`1\`, \`2\`, ... (or \`\`) of its text filled by the ei.  The text is sym::tag's, else General::tag's.  Quiet and Off\[sym::tag\] silence it; Check sees it unless it is switched off.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= f::m = "bad `1` and `2`"; Message[f::m, 7, x^2] f::m: bad 7 and x^2
Out[1]= Optional["bad `1` and `2`" Null, 7 and bad x^2]

In[2]:= Message[f::argx, f, 3] f::argx: f called with 3 arguments; 1 argument is expected.

In[3]:= Quiet[Check[Message[g::x]; 7, flagged]]
Out[3]= flagged
```

### Applications (2)

Message fires, so the enclosing Check takes its failure branch

```mathematica
In[4]:= Quiet[Check[Message[g::x]; 7, flagged]]
Out[4]= flagged
```

On its own a Message just returns Null

```mathematica
In[5]:= Message[myfun::warn]
```

## Options & behaviour

**Wave 4 G8.** `f::m::lang` parses as the single `MessageName[f, "m", "lang"]`; `Message[f::m::lang, ...]` uses the text of `f::m::lang`, else that of `f::m` (then `General::m`).

**Wave 5 G8.**
- `Message[]` is `Message::argm`; a first argument that is not `symbol::tag` is `Message::name` ("Message name 3 is not of the form symbol::name or symbol::name::language.").
- **General::stop.** Within one top-level calculation a message `s::t` prints at most three times. The third is followed by `General::stop: Further output of s::t will be suppressed during this calculation.`, and later ones are not printed, though they are still generated: `Check` sees them and `$MessageList` lists them. The count restarts with each top-level evaluation; `Off[General::stop]` lifts the limit.

## Implementation notes

**Algorithm.** `Message` is `HoldFirst, Protected`: the message name `sym::tag`
(a `MessageName`) is held, so that evaluating it yields the template string the
user defined for it, while the trailing arguments evaluate normally.
`builtin_message` first calls `mth_msg_note_fired()` unconditionally — so an
enclosing `Check` registers the diagnostic whether or not it is displayed — then,
unless messages are suppressed, evaluates the first argument and, when it resolves
to a string, prints it to stderr. It always returns `Null`.

**Data structures.** It shares the message subsystem's single fired-counter and
suppression depth with `Check` and `Quiet`; there is no per-message table beyond
the `MessageName` own-value that holds a template string.

**Complexity / limits.** Argument substitution into the template (the `` `1` ``
slots) is **not** performed: the port uses `Message` only in error branches that
are immediately followed by `Throw`, so the printed text is diagnostic rather than
load-bearing. The firing is what matters — it is the hook that `Check` detects and
`Quiet` silences, both through the same funnel.

- `HoldFirst`. Returns `Null`.
- The message goes through the diagnostic funnel. `Quiet` silences the print,
  but `Check` still sees the message.
- A message switched off with `Off` is neither printed nor seen by `Check`.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [HoldFirst](../../expression-information/HoldFirst/), [Null](../../control-flow/Null/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/), [Off](../../control-flow/Off/), [$MessageList](../../control-flow/$MessageList/)

- Source: [`src/message.c`](https://github.com/stblake/mathilda/blob/main/src/message.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)
- Tests: [`tests/test_parallelmixedtower.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallelmixedtower.c)
- Tests: [`tests/test_term_color.c`](https://github.com/stblake/mathilda/blob/main/tests/test_term_color.c)

## Notes & additional examples

### Notes

`Message[sym::tag, e1, …]` notes that a diagnostic fired — so an enclosing `Check`
registers it — and, unless messages are suppressed, prints the text defined for
`sym::tag`. It is `HoldFirst` (the message name is held, so that evaluating it
yields its template string) and always returns `Null`.

The *firing* is the point: it is the hook that `Check` detects and `Quiet`
silences, both through the same message funnel. The first example shows a bare
`Message` inside a `Quiet[Check[…]]`, where it flips the result to the failure
branch without printing anything.
