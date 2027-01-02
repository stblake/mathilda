# Hold

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Hold[expr]`**

maintains expr in an unevaluated form.

**`Evaluate[expr]`**

inside Hold overrides the hold and evaluates expr once.

<details>
<summary>Notes</summary>

Hold has attribute HoldAll: its arguments are not evaluated. Sequence expressions inside Hold are flattened; use HoldComplete to prevent this.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The argument is kept as it was typed

```mathematica
In[1]:= Hold[1 + 1]
Out[1]= Hold[1 + 1]
```

Remove the wrapper and evaluate

```mathematica
In[2]:= ReleaseHold[Hold[1 + 1]]
Out[2]= 2
```

Any number of arguments

```mathematica
In[3]:= Hold[1 + 1, 2 + 2]
Out[3]= Hold[1 + 1, 2 + 2]
```

Values of symbols are not used

```mathematica
In[4]:= x = 5; Hold[x + 1]
Out[4]= Hold[x + 1]
```

Evaluate makes an exception for one argument

```mathematica
In[5]:= Hold[Evaluate[x + 1], x + 1]
Out[5]= Hold[6, x + 1]
```

Replacement works inside; HoldPattern stops x from becoming 5 in the rule

```mathematica
In[6]:= Hold[x^2 + x] /. HoldPattern[x] -> y
Out[6]= Hold[y^2 + y]
```

The parts can be counted and taken

```mathematica
In[7]:= Length[Hold[1 + 1, 2 + 2, 3 + 3]]
Out[7]= 3
```

Taking parts in a list keeps the head

```mathematica
In[8]:= Hold[1 + 1, 2 + 2][[{2}]]
Out[8]= Hold[2 + 2]
```

Sequence is still spliced; HoldComplete prevents that

```mathematica
In[9]:= Hold[Sequence[a, b]]
Out[9]= Hold[a, b]
```

The form in which input is stored, before evaluation

```mathematica
In[10]:= Map[FullForm, Hold[a - b, a/b]]
Out[10]= Hold[Plus[a, Times[-1, b]], Times[a, Power[b, -1]]]
```

## Implementation notes

**Algorithm.** `Hold` has no C function. The table `builtin_attrs` in `src/attr.c` gives it the
attributes `HoldAll` and `Protected`, and that is the whole implementation. When
`evaluate_step_core` in `src/eval.c` meets `Hold[...]`, it reads the attribute and copies the
arguments instead of evaluating them. With no function and no rule to apply, the expression is
unchanged and evaluation stops.

Two things still happen to a held argument: `Evaluate[expr]` at the top of an argument is
evaluated, and a `Sequence[...]` is spliced into the argument list. `HoldAllComplete`, the
attribute of `HoldComplete`, switches off both.

**Structural functions.** `Part`, `Length`, `Map`, `ReplaceAll` and others treat `Hold[...]` like
any other expression. The contents stay unevaluated because the result has the head `Hold`
again.

**Complexity / limits.** Arguments are shared by reference, so holding costs nothing that
depends on their size.

**Attributes:** `HoldAll`, `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

### Notes

`Hold[expr]` keeps `expr` unevaluated and displays the wrapper. The related wrappers are
`HoldForm`, which is not displayed, `HoldComplete`, which also stops `Sequence`, `Evaluate`
and upvalues, `HoldPattern` for patterns, and `Unevaluated`, which protects an argument for one
call only. `ReleaseHold` removes any of the first four.
