# Echo

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Echo[expr]`**

prints \>\> expr and returns expr.

**`Echo[expr, label]`**

prints \>\> label expr.

**`Echo[expr, label, f]`**

prints \>\> label f\[expr\] and returns expr.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Echo[{1, 2}, "sq:", #^2 &]
Out[1]= {1, 2}
```

### Applications (6)

Prints >> 3 and returns 3

```mathematica
In[2]:= Echo[3]
Out[2]= 3
```

The value passes through, so Echo can be dropped into a computation

```mathematica
In[3]:= Echo[5] + 1
Out[3]= 6
```

A label is printed before the value

```mathematica
In[4]:= Echo[Range[5], "in:"] // Total
Out[4]= 15
```

The third argument changes only what is printed; the list itself is returned

```mathematica
In[5]:= Echo[{1, 2, 3}, "total:", Total]
Out[5]= {1, 2, 3}
```

Useful to print a summary of a large intermediate result

```mathematica
In[6]:= Echo[Expand[(x + 1)^3], "terms:", Length]
Out[6]= 1 + 3 x + 3 x^2 + x^3
```

No hold attributes, so the argument is evaluated first

```mathematica
In[7]:= Attributes[Echo]
Out[7]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_echo` (`src/print.c`) checks for 1 to 3 arguments (otherwise it calls `builtin_arg_error`, which emits `Echo::argb`). With a third argument it evaluates `f[expr]` through `eval_and_free` for display only. It then calls `echo_print_line(label, shown)`. That helper builds `Print[">> ", label, " ", value]` and runs `builtin_print`, so rendering, flushing and output redirection are all `Print`'s. It returns a copy of the unmodified `expr`.

**Data structures.** A temporary `Print` call expression. The returned value is an `expr_copy`, which is a refcount bump.

**Complexity / limits.** The cost of evaluating `f[expr]` plus printing. The argument has already been evaluated by the time `Echo` runs, because `Echo` has no hold attributes. `echo_print_line` is shared with `EchoTiming`.

- `Protected`.
- Printed through `Print`, so the rendering and per-line flush are `Print`'s.
- A call with 0 or more than 3 arguments emits `Echo::argb` and stays
  unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Print](../../expression-information/Print/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_datetime.c`](https://github.com/stblake/mathilda/blob/main/tests/test_datetime.c)

## Notes & additional examples

### Notes

- `Echo[expr]` prints `>> expr` through `Print` and returns `expr`. `Echo[expr, label]` prints `>> label expr`, and `Echo[expr, label, f]` prints `>> label f[expr]` but still returns `expr`.
- The argument is evaluated before `Echo` sees it, so the printed value is the evaluated one.
- A call with no arguments, or with more than three, emits `Echo::argb` and stays unevaluated.
- See also `EchoTiming`, which prints the elapsed time instead of the value.
