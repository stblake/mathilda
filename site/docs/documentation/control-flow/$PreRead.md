# $PreRead

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$PreRead`**

is a global variable whose value, if set, is applied to the text of every input expression before it is fed to Mathilda.

<details>
<summary>Notes</summary>

The value of $PreRead must be a function that takes one string argument and returns a string. If unset, the input is parsed without modification. If the hook returns a non-string value the original input is used and a $PreRead::strret diagnostic is emitted.

</details>

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The session passes each input line to the hook as a string

```mathematica
In[1]:= $PreRead = (StringReplace[#, "plus" -> "+"] &); $PreRead["3 plus 4"]
Out[1]= "3 + 4"
```

And then parses and evaluates the text that comes back

```mathematica
In[2]:= ToExpression[$PreRead["3 plus 4"]]
Out[2]= 7
```

String patterns can be used

```mathematica
In[3]:= $PreRead = (StringReplace[#, DigitCharacter ~~ "," ~~ DigitCharacter :> "?"] &); $PreRead["1,5 + 2"]
Out[3]= "? + 2"
```

A private notation

```mathematica
In[4]:= $PreRead = (StringReplace[#, "squared" -> "^2"] &); ToExpression[$PreRead["(1 + 4) squared"]]
Out[4]= 25
```

Without a value it is an inert symbol, and the session skips the step

```mathematica
In[5]:= $PreRead =.; $PreRead["1 + 1"]
Out[5]= $PreRead["1 + 1"]
```

## Implementation notes

**What it is.** A session hook, and the only one that works on text. It is a global symbol with a docstring and no value, registered by `repl_hooks_init`, without a C handler or attributes.

**What reads it.** Only the interactive loop in `repl.c`. Before parsing, the loop passes the input to `repl_apply_pre_read`. If the symbol has no OwnValue the helper returns a copy of the text. Otherwise it wraps the text in a string expression and evaluates `$PreRead["text"]` through `hook_call_eval`. A string result is parsed in place of the input. Any other result issues `$PreRead::strret` through `mth_message`, and the original text is parsed.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.

**Attributes:** none registered.

## References

- Source: [`src/repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/src/repl_hooks.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- If `$PreRead` has a value, an interactive session applies it to the text of each input before parsing. The function gets one string and must return a string.
- If it returns something else, `$PreRead::strret` is issued and the original text is used. So a wrong value does not lock the session.
- The hook acts only in an interactive session. The examples above therefore write out the steps that the session makes:

```text
In[1]:= $PreRead = (StringReplace[#, "plus" -> "+"] &)
Out[1]= StringReplace[#1, "plus" -> "+"] &

In[2]:= 3 plus 4
Out[2]= 7

In[3]:= $PreRead = 5
Out[3]= 5

In[4]:= 1 + 1
$PreRead::strret: $PreRead returned a non-string value; using original input.
Out[4]= 2
```
