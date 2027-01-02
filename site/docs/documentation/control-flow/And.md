# And

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

e1 && e2 && ... (And\[e1, e2, ...\]) is the logical AND function.  It evaluates its arguments in order, giving False immediately if any of them are False, and True if they are all True.  Other arguments are kept (True ones dropped): And\[\] is True and And\[e\] is e.  HoldAll, Flat, OneIdentity.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= x > 0 && True && y
Out[1]= x > 0 && y

In[2]:= i = 0; (i++; False) && (i++; True); i
Out[2]= 1

In[3]:= a || False || b
Out[3]= a || b

In[4]:= {And[], Or[], And[a]}
Out[4]= {True, False, a}

In[5]:= FullForm[a && (b && c)]
Out[5]= And[a, b, c]

In[6]:= Select[Range[20], # < 4 || Divisible[#, 5] &]
Out[6]= {1, 2, 3, 5, 10, 15, 20}
```

### Applications (8)

True arguments are dropped, the rest kept

```mathematica
In[7]:= x > 0 && True && y
Out[7]= x > 0 && y
```

Evaluation stops at the first False

```mathematica
In[8]:= 1 > 0 && 2 > 3 && Print["never printed"]
Out[8]= False
```

The second operand never ran

```mathematica
In[9]:= i = 0; (i++; False) && (i++; True); i
Out[9]= 1
```

The empty conjunction is True; one argument is returned bare

```mathematica
In[10]:= {And[], And[a]}
Out[10]= {True, a}
```

Flat: nested conjunctions merge

```mathematica
In[11]:= FullForm[a && (b && c)]
Out[11]= And[a, b, c]
```

A compound predicate

```mathematica
In[12]:= Select[Range[20], EvenQ[#] && # > 10 &]
Out[12]= {12, 14, 16, 18, 20}
```

Applying And to a list of truth values

```mathematica
In[13]:= And @@ {True, True, False}
Out[13]= False
```

And compiles over Boolean operands

```mathematica
In[14]:= inside = Compile[{{x, _Real}, {y, _Real}}, x^2 + y^2 < 1 && x > 0]; {inside[0.5, 0.5], inside[-0.5, 0.5]}
Out[14]= {True, False}
```

## Implementation notes

**Algorithm.** `builtin_and` runs with `HoldAll`, so it evaluates its arguments itself, left to right. The first argument that evaluates to `False` ends the call: everything evaluated so far is freed, the rest are never evaluated, and the result is `False`. Arguments that evaluate to `True` are dropped, and the others are kept in their evaluated form. `And[]` and an all-`True` call give `True`, `And[e]` evaluates and returns `e`, and a single survivor is returned bare. When nothing changed (no `True` dropped and no argument rewritten, tested with `expr_eq`), the builtin returns `NULL` so the evaluator can reach its fixed point.

**Data structures.** A heap array of the evaluated surviving arguments, rebuilt into a new `And` node. `Flat` and `OneIdentity` (set in `src/attr.c`) make the evaluator flatten nested `And`s before the builtin sees them.

**Complexity / limits.** One evaluation per argument up to the first `False`, so O(n) plus the cost of the arguments. Only the literal symbols `True`/`False` are acted on: duplicates and contradictions (`a && a`, `a && !a`) are kept, and `Simplify` reduces those. In `Compile[]` (`src/compile/compile_emit_logic.c`) `And` over Boolean operands lowers to a chain of `OP_AND`; the compiled form evaluates every operand rather than short-circuiting.

- `Flat`, `HoldAll`, `OneIdentity`, `Protected`. The arguments are evaluated in order, and evaluation stops at the first deciding value (`False` for `And`, `True` for `Or`), so later arguments never run.
- The neutral value is dropped (`True` from `And`, `False` from `Or`), and other arguments are kept in evaluated form. `And[]` is `True`, `Or[]` is `False`, and `And[e]` and `Or[e]` are `e`.
- Only literal Booleans fold: `a && a`, `a && !a` and `a || !a` stay as written until `Simplify` or `LogicalExpand`.
- `Compile[]` lowers both over Boolean operands, evaluating every operand.

**Attributes:** `Flat`, `HoldAll`, `OneIdentity`, `Protected`.

## References

**See also:** [Or](../../control-flow/Or/), [False](../../control-flow/False/), [True](../../control-flow/True/), [Flat](../../expression-information/Flat/), [HoldAll](../../expression-information/HoldAll/), [OneIdentity](../../expression-information/OneIdentity/), [Protected](../../expression-information/Protected/), [Simplify](../../simplification/Simplify/)

- Source: [`src/boolean.c`](https://github.com/stblake/mathilda/blob/main/src/boolean.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_assuming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assuming.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_chinese_remainder.c`](https://github.com/stblake/mathilda/blob/main/tests/test_chinese_remainder.c)

## Notes & additional examples

### Notes

- `And` is `HoldAll` and evaluates its arguments left to right, returning `False` at the first one that evaluates to `False`. Later arguments are never evaluated, so `&&` is safe as a guard.
- Arguments that evaluate to `True` are dropped, and other values are kept in evaluated form. `And[]` is `True`, and `And[e]` is `e`.
- Only literal `True`/`False` are folded: `a && a` and `a && !a` stay as they are. `Simplify` reduces them (to `a` and `False`).
- Attributes: `Flat`, `HoldAll`, `OneIdentity`, `Protected`. In `Compile[]` every operand is evaluated, with no short-circuit, which is harmless because compiled operands have no side effects.
- See also: `Or`, `Not`, `Xor`, `LogicalExpand`, `Boole`.
