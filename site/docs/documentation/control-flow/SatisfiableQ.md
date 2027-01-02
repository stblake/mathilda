# SatisfiableQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SatisfiableQ[bf]`**

gives True if some assignment of True/False to the Boolean variables of bf makes it True, and False otherwise.

**`SatisfiableQ[bf, {a1, a2, ...}]`**

uses the variables ai. Up to 28 variables.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

True if some choice of values makes it True

```mathematica
In[1]:= SatisfiableQ[p && !q]
Out[1]= True
```

```mathematica
In[2]:= SatisfiableQ[p && !p]
Out[2]= False
```

A formula in conjunctive form

```mathematica
In[3]:= SatisfiableQ[(a || b) && (!a || c) && (!b || !c)]
Out[3]= True
```

Each clause excludes one assignment, so none is left

```mathematica
In[4]:= SatisfiableQ[(a || b) && (a || !b) && (!a || b) && (!a || !b)]
Out[4]= False
```

The assignments that satisfy the first formula

```mathematica
In[5]:= Select[Tuples[{True, False}, 3], (#1 || #2) && (!#1 || #3) && (!#2 || !#3) & @@ # &]
Out[5]= {{True, False, True}, {False, True, False}}
```

The comparisons are separate variables here, so the arithmetic is not seen

```mathematica
In[6]:= SatisfiableQ[x > 1 && x < 0]
Out[6]= True
```

Reduce looks at the numbers

```mathematica
In[7]:= Reduce[x > 1 && x < 0, x, Reals]
Out[7]= False
```

Two colours are enough for a path but not for a triangle

```mathematica
In[8]:= differ[u_, v_] := Xor[u, v]; {SatisfiableQ[differ[a, b] && differ[b, c]], SatisfiableQ[differ[a, b] && differ[b, c] && differ[a, c]]}
Out[8]= {True, False}
```

```mathematica
In[9]:= SatisfiableQ[p && q, {p, q}]
Out[9]= True
```

An expression cannot be satisfied exactly when its negation is a tautology

```mathematica
In[10]:= TautologyQ[!(p && !p)]
Out[10]= True
```

```mathematica
In[11]:= Attributes[SatisfiableQ]
Out[11]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_satisfiableq` is an exhaustive search through the truth table, not a clause-based solver. It reads the variables, either from the second argument or with `collect_vars`, and calls `bp_table`. The table is computed 64 rows at a time: each variable is a 64-bit word that holds its value in 64 assignments, and `bp_eval` walks the expression once per block and combines the words with bitwise operations. `visit_any_true` stops at the first block with a row that is true.

The rows are visited with all variables `True` first and the last variable changing fastest. If the expression contains a part that is not one of the named variables, `bp_eval` reports it and the answer is `False`.

**Data structures.** One 64-bit word per variable, and the list of variables, which is searched linearly with `expr_eq`.

**Complexity / limits.** At most 2^n/64 walks of the expression for n variables, and n is limited to 28. An expression that cannot be satisfied needs all of them. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [TautologyQ](../../control-flow/TautologyQ/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- The variables are the largest parts that are not built from `And`, `Or`, `Not`, `Xor`, `Nand`, `Nor`, `Xnor`, `Implies` and `Equivalent`.
- `SatisfiableQ[bf, {a1, a2, ...}]` names the variables. The list should contain every variable of `bf`.
- The function says whether an assignment exists and does not show it. `BooleanTable`, or `Select` over `Tuples` as above, finds the assignments.
- At most 28 variables are accepted; with more the call stays unevaluated.
- Attributes: `Protected`.
