# Not

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Not[e] (!e) is the logical negation of e: Not[True] is False, !!a is a, a two-argument relation flips (!(x == 0) is x != 0, !(x < 1) is x >= 1) and !Element[x, d] is NotElement[x, d].`**

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A two-argument relation flips to its complement

```mathematica
In[1]:= !(x < 1)
Out[1]= x >= 1
```

Equal and Unequal swap; a double negation cancels

```mathematica
In[2]:= {!(x == 0), !(x != 2), !!a}
Out[2]= {x != 0, x == 2, a}
```

A single element becomes NotElement

```mathematica
In[3]:= !Element[x, Reals]
Out[3]= NotElement[x, Reals]
```

A connective stays under Not

```mathematica
In[4]:= !(a && b)
Out[4]= !(a && b)
```

LogicalExpand applies De Morgan

```mathematica
In[5]:= LogicalExpand[!(a && b)]
Out[5]= !a || !b
```

A relation chain is not flipped

```mathematica
In[6]:= FullForm[!(x < y < z)]
Out[6]= Not[Less[x, y, z]]
```

Not is not Listable, so map it over a list

```mathematica
In[7]:= Not /@ {True, False}
Out[7]= {False, True}
```

Negating a predicate

```mathematica
In[8]:= Select[Range[10], !PrimeQ[#] &]
Out[8]= {1, 4, 6, 8, 9, 10}
```

## Implementation notes

**Algorithm.** `builtin_not` (registered in `boolean_init`) folds the two literal Booleans (`Not[True]` is `False`, `Not[False]` is `True`) and then rewrites the negations that have a direct written form. `Not[Not[a]]` returns the inner argument `a`. A two-argument relation is replaced by its complement: `Equal`/`Unequal` swap, `Less` becomes `GreaterEqual` and back, `Greater` becomes `LessEqual` and back. `Element[x, d]` becomes `NotElement[x, d]` unless the first argument is an `Alternatives` or `List`, because "some xi is not in d" is not the same statement as "no xi is in d". Anything else, including a relation chain (`Inequality[...]`), a connective such as `a && b`, and a non-Boolean atom, returns `NULL` and stays as `Not[e]`.

**Data structures.** None beyond the argument tree. Heads are compared as interned `SYM_*` pointers, and the flipped relation is a fresh two-argument node built from copies of the operands.

**Complexity / limits.** O(1) work per call, plus the copy of the two operands when a relation flips. `Not` has only `Protected`: it is not `Listable`, so `Not[{True, False}]` stays unevaluated (use `Not /@ list`). De Morgan expansion is not done at evaluation time; `LogicalExpand` does it. Inside `Compile[]`, `Not` of a Boolean operand lowers to `OP_NOT` (`src/compile/compile_emit_logic.c`).

- `Protected`.
- `Not[True]` is `False`, `Not[False]` is `True`.
- **Written negations** (v0.6139), as the reference writes them. `!!a` is `a`, and a two-argument relation flips: `!(x == 0)` is `x != 0`, `!(x != 0)` is `x == 0`, `!(x < 1)` is `x >= 1`, `!(x > 1)` is `x <= 1`. `!Element[x, d]` is `NotElement[x, d]`. A chain (`x == y == z`, `x < y < z`) and a connective (`!(a && b)`) stay under `Not`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [False](../../control-flow/False/), [True](../../control-flow/True/)

- Source: [`src/boolean.c`](https://github.com/stblake/mathilda/blob/main/src/boolean.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_boolean.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boolean.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)

## Notes & additional examples

### Notes

- `Not[True]` is `False` and `Not[False]` is `True`. Any other argument is rewritten only when the negation has a direct written form: `!!a` is `a`, `==`/`!=` swap, `<` becomes `>=`, `>` becomes `<=` (and back), and `!Element[x, d]` is `NotElement[x, d]`.
- A connective (`!(a && b)`), a relation chain (`!(x < y < z)`), and `!Element[{x, y}, d]` stay under `Not`. `LogicalExpand` distributes the negation.
- Attributes: `Protected` only. `Not` is not `Listable`, so `Not[{True, False}]` stays unevaluated; use `Not /@ list`.
- Inside `Compile[]`, `!` of a Boolean operand compiles (`CompileDiagnostics` reports `Compiled -> True`).
- See also: `And`, `Or`, `Xor`, `Implies`, `LogicalExpand`.
