# $PrePrint

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$PrePrint`**

is a global variable whose value, if set, is applied to every expression just before it is printed. Out\[n\] is assigned the unmodified result, but the printed form reflects the value returned by $PrePrint.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

For a result 3.14159 the session displays the value of this call

```mathematica
In[1]:= $PrePrint = (NumberForm[#, 3] &); $PrePrint[N[Pi]]
Out[1]= 3.14
```

Long lists are only counted

```mathematica
In[2]:= $PrePrint = (If[ListQ[#] && Length[#] > 5, {Length[#], "elements"}, #] &); {$PrePrint[{1, 2}], $PrePrint[Range[100]]}
Out[2]= {{1, 2}, {100, "elements"}}
```

A common choice

```mathematica
In[3]:= $PrePrint = MatrixForm; $PrePrint[{{1, 2}, {3, 4}}]
Out[3]= MatrixForm[{{1, 2}, {3, 4}}]
```

Without a value it is an inert symbol, and the session skips the step

```mathematica
In[4]:= $PrePrint =.; $PrePrint[1/3]
Out[4]= $PrePrint[1/3]
```

## Implementation notes

**What it is.** A session hook: a global symbol with a docstring and no value, registered by `repl_hooks_init`. It has no C handler and no attributes, so it is set and cleared like any variable.

**What reads it.** Only the interactive loop in `repl.c`. When the result has been stored in `Out[n]`, the loop calls `repl_apply_pre_print` with the result that is about to be printed. The helper checks whether the symbol has an OwnValue; if not, the result is printed as it is. Otherwise `hook_call_eval` evaluates `$PrePrint[result]`, and only the printed text comes from that value.

**Order.** `$PreRead`, parsing, `$Pre`, evaluation, `$Post`, the assignment of `Out[n]`, `$PrePrint`, printing. The pipe protocol used by notebooks and a script run with `-file` do not call the hook.

**Attributes:** none registered.

## References

- Source: [`src/repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/src/repl_hooks.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repl_hooks.c)

## Notes & additional examples

### Notes

- If `$PrePrint` has a value, an interactive session evaluates `$PrePrint[result]` just before it displays a result, and shows what comes out.
- `Out[n]` keeps the original result, so the wrapper does not get into later computations. That is the difference from `$Post`.
- The hook acts only in an interactive session. The examples above therefore write out the call that the session makes. In the session below, `%3` still has all its digits:

```text
In[1]:= $PrePrint = (NumberForm[#, 3] &)
Out[1]= #1 &

In[2]:= N[Pi]
Out[2]= 3.14

In[3]:= 2 %
Out[3]= 6.28

In[4]:= $PrePrint =.

In[5]:= %3
Out[5]= 6.28319
```
