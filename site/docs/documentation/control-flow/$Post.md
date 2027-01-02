# $Post

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$Post`**

is a global variable whose value, if set, is applied to every output expression after evaluation.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

For the input 1/3 the session evaluates 1/3 and then applies $Post to the value

```mathematica
In[1]:= $Post = N; $Post[1/3]
Out[1]= 0.333333
```

Any function of one argument will do

```mathematica
In[2]:= $Post = (If[NumberQ[#], #, "not a number"] &); {$Post[2 + 2], $Post[x + 1]}
Out[2]= {4, "not a number"}
```

The hook is an ordinary assignment

```mathematica
In[3]:= OwnValues[$Post]
Out[3]= {HoldPattern[$Post] :> (If[NumberQ[#1], #1, "not a number"] &)}
```

Without a value it is an inert symbol, and the session skips the step

```mathematica
In[4]:= $Post =.; $Post[1/3]
Out[4]= $Post[1/3]
```

## Implementation notes

**What it is.** A session hook: a global symbol with a docstring and no value, registered by `repl_hooks_init`. It has no C handler and no attributes, so it is set and cleared like any variable.

**What reads it.** Only the interactive loop in `repl.c`. After the input has been evaluated the loop calls `repl_apply_post`. That helper checks whether the symbol has an OwnValue; if not, it hands the result back unchanged. Otherwise `hook_call_eval` builds `$Post[result]` and evaluates it with the ordinary evaluator, so rules, attributes and messages work as in any call.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.

**Attributes:** none registered.

## References

- Source: [`src/repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/src/repl_hooks.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repl_hooks.c)

## Notes & additional examples

### Notes

- If `$Post` has a value, an interactive session evaluates `$Post[result]` after each evaluation. What comes out is both displayed and stored in `Out[n]`.
- The hook acts only in an interactive session. The examples above therefore write out the call that the session makes. The session itself looks like this:

```text
In[1]:= $Post = N
Out[1]= N

In[2]:= 1/3
Out[2]= 0.333333

In[3]:= Out[2] + 1
Out[3]= 1.33333

In[4]:= $Post =.

In[5]:= 1/3
Out[5]= 1/3
```

- The assignment passes through the new hook as well: `$Post = f` displays `f[f]` for a symbolic `f`.
- `$PrePrint` changes the display only and leaves `Out[n]` alone.
