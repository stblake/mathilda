# PrintTemporary

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PrintTemporary[expr1, expr2, ...]`**

prints the expri like Print.  Without a notebook front end the output is not removed afterwards.  Returns Null.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The text is printed; the returned value is Null

```mathematica
In[1]:= PrintTemporary["working..."]
```

Several arguments are printed side by side, as with Print

```mathematica
In[2]:= PrintTemporary["a = ", 1 + 1]
```

A progress message inside a loop does not change the result

```mathematica
In[3]:= Table[PrintTemporary["step ", i]; i^2, {i, 3}]
Out[3]= {1, 4, 9}
```

The value is Null

```mathematica
In[4]:= res = PrintTemporary["done"]; res === Null
Out[4]= True
```

Only Protected

```mathematica
In[5]:= Attributes[PrintTemporary]
Out[5]= {Protected}
```

## Implementation notes

**Algorithm.** `core_init` registers `PrintTemporary` with the same C function as `Print`, `builtin_print` (`src/print.c`). It sets `g_print_output_form` and clears `g_apply_formats`, calls `print_standard` on each argument in turn, writes a newline and `fflush`es `stdout`. It returns `Null`.

**Data structures.** None beyond the argument trees. Output goes to `stdout`, or to whatever capture the pipe or `Block` redirection has installed.

**Complexity / limits.** Linear in the size of the printed output. Mathilda has no front end that can delete output, so the "temporary" text is permanent. User `Format` rules are not applied, as with `Print`.

**Attributes:** `Protected`.

## References

**See also:** [Print](../../expression-information/Print/), [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)

## Notes & additional examples

### Notes

- `PrintTemporary` uses the same C routine as `Print` (`builtin_print`). It writes its arguments in sequence, ends with a newline, flushes and returns `Null`.
- With no notebook front end there is nothing to remove the output later, so it stays visible. This differs from a notebook, where the temporary cell disappears once the evaluation finishes.
- Its display rules behave as `Print`'s: user `Format` definitions are not applied.
