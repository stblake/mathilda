# HoldForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HoldForm[expr]`**

prints as the expression expr, with expr maintained in an unevaluated form.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= HoldForm[1 + 1]
Out[1]= 1 + 1
```

### Applications (8)

Kept unevaluated and displayed without the wrapper

```mathematica
In[2]:= HoldForm[1 + 1]
Out[2]= 1 + 1
```

The wrapper is there

```mathematica
In[3]:= FullForm[HoldForm[1 + 1]]
Out[3]= HoldForm[Plus[1, 1]]
```

Remove it and evaluate

```mathematica
In[4]:= ReleaseHold[HoldForm[1 + 1]]
Out[4]= 2
```

A statement whose left side is not computed

```mathematica
In[5]:= HoldForm[Integrate[x^2, x]] == Integrate[x^2, x]
Out[5]= Integrate[x^2, x] == 1/3 x^3
```

Products shown but not multiplied

```mathematica
In[6]:= Table[HoldForm[a b] /. {a -> i, b -> i + 1}, {i, 3}]
Out[6]= {1 2, 2 3, 3 4}
```

With inserts a value into the held form

```mathematica
In[7]:= Table[With[{i = i}, HoldForm[i^2] -> i^2], {i, 3}]
Out[7]= {1^2 -> 1, 2^2 -> 4, 3^2 -> 9}
```

The wrapper stays in a larger expression, so nothing is added

```mathematica
In[8]:= HoldForm[1 + 1] + 1
Out[8]= 1 + 1 + 1
```

As text

```mathematica
In[9]:= ToString[HoldForm[2 + 3]]
Out[9]= "2 + 3"
```

## Implementation notes

**Algorithm.** `HoldForm` has no C function. `core_init` in `src/core.c` gives it the attributes
`HoldAll` and `Protected`, so the evaluator leaves its arguments alone. `Evaluate` and
`Sequence` inside it behave as they do in `Hold`.

**Display.** The printers treat the wrapper as transparent: `HoldForm[expr]` is written as `expr`,
with parentheses where the surrounding expression needs them. This holds for the text output in
`src/print.c`, for the LaTeX writer, and for boxes, where `src/boxes.c` produces a `TagBox`
around the boxes of `expr` so that the wrapper can be read back. `FullForm` writes it out.

**Release.** `is_hold_head` in `src/core.c` lists `HoldForm` among the heads that `ReleaseHold`
strips. `N` does not go inside it.

**Complexity / limits.** No cost beyond that of an ordinary expression.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_bitwise.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)

## Notes & additional examples

### Notes

`HoldForm[expr]` is displayed as `expr` and is not evaluated. Use it to show a formula beside its
value, or to show intermediate steps. Because the wrapper is invisible in output, a result that
looks as if it should simplify further may contain `HoldForm`; `FullForm` shows it and
`ReleaseHold` removes it. Use `Hold` when the wrapper should be seen.
