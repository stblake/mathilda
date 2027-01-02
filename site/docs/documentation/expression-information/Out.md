# Out

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Out[n]`**

or %n is the value produced on the nth output line. Out\[\] or % gives the last output, and Out\[-k\] or %%...% (k times) the output k lines back.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= FullForm[Hold[%]]
Out[1]= Hold[Out[-1]]

In[2]:= FullForm[Hold[%%%]]
Out[2]= Hold[Out[-3]]

In[3]:= Hold[%3] === Hold[Out[3]]
Out[3]= True

In[4]:= Attributes[Out]
Out[4]= {Listable, NHoldFirst, Protected}
```

### Applications (6)

The previous output: % is read as Out[-1]

```mathematica
In[5]:= FullForm[Hold[%]]
Out[5]= Hold[Out[-1]]
```

Each extra % reaches one line further back

```mathematica
In[6]:= FullForm[Hold[%%%]]
Out[6]= Hold[Out[-3]]
```

The form %n is the nth output

```mathematica
In[7]:= Hold[%3] === Hold[Out[3]]
Out[7]= True
```

Three attributes, including Listable

```mathematica
In[8]:= Attributes[Out]
Out[8]= {Listable, NHoldFirst, Protected}
```

The call threads over a list of line numbers; this batch session stores no history, so both stay symbolic

```mathematica
In[9]:= Out[{1, 2}]
Out[9]= {Out[1], Out[2]}
```

A non-integer argument stays unevaluated

```mathematica
In[10]:= Out[x]
Out[10]= Out[x]
```

## Implementation notes

**Algorithm.** The parser reads `%` as `Out[-1]`, `%%…%` (k times) as `Out[-k]` and `%n` as `Out[n]`. `builtin_out` (`src/core.c`) treats `Out[]` as `Out[-1]`. A negative argument is converted to `$Line + n`, and the result is looked up with `apply_down_values` on `Out[n]`. A missing line, or a non-integer argument, returns `NULL` and the call stays unevaluated. The values are written by `mth_session_store_out` (`src/dialog.c`), which the interactive REPL and notebook-cell requests (`"cell": true`, `src/repl.c`) call for every statement. That includes one suppressed by `;` or evaluating to `Null`, with `out_value_unwrapped` stripping display wrappers.

**Data structures.** One DownValue `Out[n] -> value` per line on the `Out` symbol, and the `$Line` OwnValue set by `mth_session_set_line`.

**Complexity / limits.** A lookup scans the `Out` DownValues. Every stored result stays alive for the session. That is why batch runs (`-file` scripts and plain NDJSON requests) deliberately keep no history: a sweep would otherwise hold every large result. In those modes `$Line` is unset, so `%` and `Out[n]` stay symbolic. Attributes: `Listable`, `NHoldFirst`, `Protected`.

**Attributes:** `Listable`, `NHoldFirst`, `Protected`.

## References

**See also:** [Null](../../control-flow/Null/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_dialog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dialog.c)
- Tests: [`tests/test_integer_length.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integer_length.c)

## Notes & additional examples

### Notes

- `Out[n]` (`%n`) is the value of output line `n`. `Out[]` and `Out[-1]` (`%`) are the previous output, and `Out[-k]` (`%%...%`, `k` times) is the output `k` lines back. A negative `k` is counted back from `$Line`.
- Values are stored in the interactive REPL and in notebook cells, including a result suppressed by `;` or equal to `Null`. A line number with no stored value leaves `Out[n]` unevaluated.
- Batch evaluation (`-file` scripts and plain pipe requests, which this page's examples use) keeps no history and does not set `$Line`. There `%` and `Out[n]` stay symbolic.
- Attributes: `Listable`, `NHoldFirst`, `Protected`.
