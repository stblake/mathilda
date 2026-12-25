# BooleanMinimize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BooleanMinimize[expr]`**

gives a minimal disjunctive normal form of the Boolean expression expr (fewest terms, then fewest literals): True or False for a constant function.

**`BooleanMinimize[expr, "DNF"]`**

is the same. Up to 16 Boolean variables.

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= BooleanMinimize[(a && b) || (a && !b)]
Out[1]= a

In[2]:= BooleanMinimize[(a && b && c) || (a && b && !c) || (a && !b && c)]
Out[2]= a && b || a && c
```

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
