# ReplaceRepeated

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

expr //. rules or ReplaceRepeated\[expr, rules\] repeatedly applies ReplaceAll\[expr, rules\] until the result stops changing, then returns the fixed point.  Useful for chained rewrite systems; subject to the same recursion-limit guard as evaluator fixed-point iteration.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

```mathematica
In[1]:= ReplaceRepeated[x, {x -> y, y -> z}]
Out[1]= z

In[2]:= (1 + 0) + (a*1) //. {x_ + 0 -> x, x_*1 -> x}
Out[2]= 1 + a

In[3]:= Sin[x]^2 + Cos[x]^2 //. Sin[a_]^2 + Cos[a_]^2 -> 1
Out[3]= 1

In[4]:= f[f[f[x]]] //. f[a_] :> a + 1
Out[4]= 3 + x

In[5]:= {10, 5, 3} //. {a___, x_, y_, b___} /; x > y :> {a, y, x, b}
Out[5]= {3, 5, 10}
```

## Implementation notes

**Algorithm.** `builtin_replace_repeated` (`//.`) is a two-argument wrapper over `apply_replace_repeated_nested`. If the rule argument is a list of *lists* of rules (no top-level `Rule`), it threads over them, producing a list of independently-repeated results. Otherwise it iterates a fixed-point loop: each pass applies `apply_replace_all_nested` (the same top-down `ReplaceAll` traversal used by `/.`), then `eval_and_free`s the result, and compares against the previous expression with `expr_eq`. It returns when the expression stops changing, with a hard cap of 65536 iterations as a divergence guard. The input is deep-copied up front so the original is not mutated.

**Attributes:** `Protected`.

## References

**See also:** [ReplaceAll](../../assignment-and-rules/ReplaceAll/), [SetOptions](../../assignment-and-rules/SetOptions/)

- Source: [`src/replace.c`](https://github.com/stblake/mathilda/blob/main/src/replace.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

`ReplaceRepeated` (infix `//.`) reapplies the rules until the expression stops changing, whereas `ReplaceAll` (`/.`) makes a single pass. It is the natural choice for simplification rule sets where one rewrite exposes the next.
