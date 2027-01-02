# MessageName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MessageName[sym, "tag"]`**

or sym::tag is the name of a message of the symbol sym; its value is the message text, when one is defined.  sym::usage is the description that ?sym prints.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= f::adhoc = "custom note"; f::adhoc
Out[1]= "custom note"
```

### Applications (8)

Define the description of a function and read it

```mathematica
In[2]:= f::usage = "f[x] gives twice x."; f::usage
Out[2]= "f[x] gives twice x."
```

What the operator :: stands for

```mathematica
In[3]:= FullForm[Hold[f::usage]]
Out[3]= Hold[MessageName[f, "usage"]]
```

A message of your own, suppressed here

```mathematica
In[4]:= f::neg = "The argument `1` is negative."; f[x_] := If[x < 0, Message[f::neg, x]; $Failed, 2 x]; {f[3], Quiet[f[-3]]}
Out[4]= {6, $Failed}
```

React to one particular message

```mathematica
In[5]:= Check[f[-3], "failed", f::neg]
Out[5]= "failed"
```

Suppress one particular message

```mathematica
In[6]:= Quiet[f[-3], {f::neg}]
Out[6]= $Failed
```

Builtin functions have usage messages

```mathematica
In[7]:= StringTake[Sin::usage, 6]
Out[7]= "Sin[z]"
```

A message that has no text stays as it is

```mathematica
In[8]:= f::other
Out[8]= f::other
```

Remove the definition

```mathematica
In[9]:= f::neg =.; f::neg
Out[9]= f::neg
```

## Implementation notes

**Algorithm.** The parser reads `s::tag` as `MessageName[s, "tag"]` (`src/parse.c`). An assignment to it is stored as a rule of
`MessageName`, and evaluating the name applies that rule.

`builtin_messagename` covers one more case. For the tag `usage` of a builtin symbol it returns the documentation string from the
symbol table. For all other names it declines, so the rules are tried, and a name without a rule stays
unevaluated.

**Use by other functions.** `Message` looks up the text with `MessageName[s, "tag"]` and then with `General` as the symbol. `spec_covers` in
`src/message.c` compares message names for `Quiet` and `Check`; `General::tag` covers the tag under every
symbol. `symtab_clear_messages` removes the messages of a symbol when `ClearAll` clears it.

**Complexity / limits.** One rule lookup. Attributes: `HoldFirst`, `Protected`, so the symbol is not
evaluated.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [HoldFirst](../../expression-information/HoldFirst/), [Protected](../../expression-information/Protected/)

- Source: [`src/message.c`](https://github.com/stblake/mathilda/blob/main/src/message.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)
- Tests: [`tests/test_nint_battery.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint_battery.c)

## Notes & additional examples

### Notes

`symbol::tag`, or `MessageName[symbol, "tag"]`, is the name of a message. Its value is the text, in which `` `1` ``,
`` `2` `` and so on stand for the arguments given to `Message`. The tag is written without quotes after
`::`. `usage` is the message that `?symbol` shows.

If a message has no text of its own, `Message` uses the text of `General::tag`. `Off[s::tag]` and `On[s::tag]` switch a message
off and on. `Quiet` and `Check` accept message names or lists of them.
