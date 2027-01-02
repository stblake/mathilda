# End

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`End[]`**

restores the context that was active before the matching Begin\[\]

<details>
<summary>Notes</summary>

and returns the closed context as a string.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Opens a context; the value is its name

```mathematica
In[1]:= Begin["Work`"]
Out[1]= "Work`"
```

The new symbol width belongs to it

```mathematica
In[2]:= width = 5; $Context
Out[2]= "Work`"
```

Closes it and gives its name

```mathematica
In[3]:= End[]
Out[3]= "Work`"
```

Outside, the short name is another symbol without a value

```mathematica
In[4]:= {$Context, width, Work`width}
Out[4]= {"Global`", width, 5}
```

A name that begins with a backquote is added to the current context

```mathematica
In[5]:= Begin["A1`"]; Begin["`B1`"]; $Context
Out[5]= "A1`B1`"
```

Each End closes the one opened last

```mathematica
In[6]:= {End[], $Context, End[], $Context}
Out[6]= {"A1`B1`", "A1`", "A1`", "Global`"}
```

Without an open context End::noctx is issued

```mathematica
In[7]:= Quiet[Check[End[], "nothing open"]]
Out[7]= "nothing open"
```

```mathematica
In[8]:= Quiet[End[]]
Out[8]= End[]

In[9]:= Attributes[End]
Out[9]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_end` takes no argument and calls `context_end`, which removes the top frame of the context stack with `frame_pop`. The frame contains the context and the search path that were in force when it was opened, and both are restored. The name of the context that was current until then is returned as a string. Then `$Context` and `$ContextPath` are published again as values of these symbols. If the stack is empty, `End::noctx` is issued and `End[]` stays unevaluated.

**Data structures.** A linked stack of `CtxFrame` records, pushed by `Begin` and `BeginPackage`. Each holds the former context, a copy of the former search path, and the kind of the frame.

**Complexity / limits.** Linear in the length of the saved path. No symbol is removed or changed; only the way in which the parser resolves names from the next input on is different. An input is parsed completely before it is evaluated, so the change does not affect the line that contains `End[]`. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

- `End[]` closes the context opened by the last `Begin` and returns its name. `$Context` and `$ContextPath` are what they were before.
- Symbols made in the closed context remain. Outside they are reached by the full name, here ``Work`width``.
- `Begin` does not change `$ContextPath`, so the short names of the closed context are not found afterwards. `EndPackage` is different: it adds the context to the path.
- Symbols are created when an input is read. In ``Begin["Work`"]; width = 5`` on one line, `width` is created before `Begin` is evaluated and so belongs to the outer context.
- Attributes: `Protected`.
