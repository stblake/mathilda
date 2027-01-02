# HoldComplete

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HoldComplete[expr]`**

shields expr completely from evaluation.

<details>
<summary>Notes</summary>

HoldComplete has attribute HoldAllComplete: it prevents argument evaluation, Sequence flattening, Unevaluated stripping, and Evaluate from firing. Substitution (via ReplaceAll, etc.) still happens inside HoldComplete. HoldComplete is removed by one level of ReleaseHold.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= Attributes[HoldComplete]
Out[1]= {HoldAllComplete, Protected}

In[2]:= HoldComplete[1+1, Evaluate[1+2], Sequence[3, 4]]
Out[2]= HoldComplete[1 + 1, Evaluate[1 + 2], Sequence[3, 4]]

In[3]:= HoldComplete[Sequence[a, b]]
Out[3]= HoldComplete[Sequence[a, b]]

In[4]:= HoldComplete[f[1+2]] /. f[x_] :> g[x]
Out[4]= HoldComplete[g[1 + 2]]

In[5]:= ReleaseHold[HoldComplete[Sequence[1, 2]]]
Out[5]= Sequence[1, 2]
```

### Applications (8)

The argument is kept unevaluated

```mathematica
In[6]:= HoldComplete[1 + 1]
Out[6]= HoldComplete[1 + 1]
```

Evaluate has no effect inside HoldComplete

```mathematica
In[7]:= {Hold[Evaluate[1 + 1]], HoldComplete[Evaluate[1 + 1]]}
Out[7]= {Hold[2], HoldComplete[Evaluate[1 + 1]]}
```

Nor is Sequence spliced

```mathematica
In[8]:= {Hold[Sequence[a, b]], HoldComplete[Sequence[a, b]]}
Out[8]= {Hold[a, b], HoldComplete[Sequence[a, b]]}
```

An upvalue of an argument is used by Hold only

```mathematica
In[9]:= s /: Hold[s] = "upvalue"; s /: HoldComplete[s] = "upvalue"; {Hold[s], HoldComplete[s]}
Out[9]= {"upvalue", HoldComplete[s]}
```

Remove the wrapper and evaluate

```mathematica
In[10]:= ReleaseHold[HoldComplete[1 + 1]]
Out[10]= 2
```

Read input without evaluating any of it

```mathematica
In[11]:= ToExpression["1 + 1", InputForm, HoldComplete]
Out[11]= HoldComplete[1 + 1]
```

Boxes are read into HoldComplete

```mathematica
In[12]:= MakeExpression[RowBox[{"1", "+", "1"}]]
Out[12]= HoldComplete[1 + 1]
```

A part that is taken out evaluates

```mathematica
In[13]:= HoldComplete[a + a, b][[1]]
Out[13]= 2 a
```

## Implementation notes

**Algorithm.** `HoldComplete` has no C function. The table `builtin_attrs` in `src/attr.c` gives
it the attributes `HoldAllComplete` and `Protected`, and the evaluator does the rest. In
`evaluate_step_core` in `src/eval.c` the flag `hold_all_complete` has these effects:

- every argument is copied without evaluation, including `Evaluate[...]`;
- `Sequence[...]` is not spliced;
- the wrapper `Unevaluated` is not removed;
- upvalues attached to symbols in the arguments are not looked up.

`is_hold_head` in `src/core.c` lists it among the wrappers that `ReleaseHold` removes.
`MakeExpression` returns its result inside `HoldComplete`.

**Complexity / limits.** Constant time beyond the walk over the argument list; the arguments
are shared, not copied deeply.

- Attributes: `{HoldAllComplete, Protected}`.
- `HoldComplete` prevents argument evaluation, `Sequence` flattening inside its own arguments, `Unevaluated` wrapper stripping, and `Evaluate` from firing. `Evaluate` cannot override `HoldAllComplete`.
- Structural substitution (via `ReplaceAll`, `Replace`, `ReplacePart`, etc.) still descends into `HoldComplete` because substitution is not part of evaluation.
- `HoldComplete` is removed by one layer of `ReleaseHold`.
- `HoldComplete` is a milder form of `Unevaluated` at top level: `HoldComplete` always keeps the wrapper, while `Unevaluated` is typically stripped by the enclosing function.

**Attributes:** `HoldAllComplete`, `Protected`.

## References

**See also:** [Sequence](../../expression-information/Sequence/), [Unevaluated](../../expression-information/Unevaluated/), [Evaluate](../../expression-information/Evaluate/), [HoldAllComplete](../../expression-information/HoldAllComplete/), [ReplaceAll](../../assignment-and-rules/ReplaceAll/), [Replace](../../assignment-and-rules/Replace/), [ReplacePart](../../assignment-and-rules/ReplacePart/), [ReleaseHold](../../expression-information/ReleaseHold/)

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

`HoldComplete[expr]` keeps `expr` exactly as it is. `Hold` still splices `Sequence`, obeys
`Evaluate` and uses upvalues of its arguments; `HoldComplete` does none of these. Use it when
code must handle arbitrary input as data. `ReleaseHold` removes the wrapper.
