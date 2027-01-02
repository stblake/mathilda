# $Pre

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$Pre`**

is a global variable whose value, if set, is applied to every input expression after parsing and before standard evaluation.

<details>
<summary>Notes</summary>

Unless $Pre is assigned to a head with HoldAll, the wrapped expression is evaluated before $Pre sees it -- which makes the effect indistinguishable from $Post.

</details>

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

For the input 2 + 3 the session evaluates this; HoldAll lets the function see the input

```mathematica
In[1]:= $Pre = Function[e, {HoldForm[e], e}, HoldAll]; $Pre[2 + 3]
Out[1]= {2 + 3, 5}
```

Without a Hold attribute the input is evaluated first

```mathematica
In[2]:= $Pre = f; $Pre[2 + 3]
Out[2]= f[5]
```

A filter that refuses some inputs

```mathematica
In[3]:= $Pre = Function[e, If[FreeQ[Unevaluated[e], Integrate], e, "no integrals today"], HoldAll]; {$Pre[D[x^2, x]], $Pre[Integrate[x, x]]}
Out[3]= {2 x, "no integrals today"}
```

Without a value it is an inert symbol, and the session skips the step

```mathematica
In[4]:= $Pre =.; $Pre[2 + 3]
Out[4]= $Pre[5]
```

## Implementation notes

**What it is.** A session hook: a global symbol with a docstring and no value, registered by `repl_hooks_init`. It has no C handler and no attributes.

**What reads it.** Only the interactive loop in `repl.c`. After an input has been parsed the loop calls `repl_apply_pre` with the unevaluated expression. That helper checks whether the symbol has an OwnValue; if not, it hands the expression back unchanged. Otherwise `hook_call_eval` builds `$Pre[input]` and evaluates it with the ordinary evaluator. Whether the function sees the input before or after evaluation is therefore decided by its Hold attributes, as in any call.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.

**Attributes:** none registered.

## References

- Source: [`src/repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/src/repl_hooks.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repl_hooks.c)

## Notes & additional examples

### Notes

- If `$Pre` has a value, an interactive session evaluates `$Pre[input]` in place of each parsed input.
- Use a function with the attribute `HoldAll` to work with the input itself. With any other function the input is evaluated before the function sees it, and the effect is that of `$Post`.
- The hook acts only in an interactive session. The examples above therefore write out the call that the session makes. A session that logs its inputs:

```text
In[1]:= $Pre = Function[e, Print["input: ", HoldForm[e]]; e, HoldAll]
Out[1]= Function[e, Print["input: ", e]; e, HoldAll]

In[2]:= 2 + 3
input: 2 + 3
Out[2]= 5

In[3]:= $Pre =.
input: Unset[$Pre]

In[4]:= 2 + 3
Out[4]= 5
```

- The function must evaluate its argument in the end. After `$Pre = Hold` every input comes back held, including `$Pre =.`, and only a new session helps.
